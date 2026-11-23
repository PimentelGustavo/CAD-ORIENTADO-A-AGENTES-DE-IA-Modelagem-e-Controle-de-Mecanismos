"""Harness de sintonia de ganhos do CTC para o quadrilátero articulado.

Implementa a simulação dinâmica do quadrilátero em malha fechada (integração
RK4 com restrição de corte regularizada via Delassus, Seção 4.4) usando
apenas a biblioteca padrão do Python, além de fornecer suporte opcional ao
motor MuJoCo (``--mujoco``).

Reproduz as quatro estratégias de base da Tabela 5.1 do Capítulo 5:
  1. Fórmula analítica (omega_n = 40 rad/s, zeta_c = 1);
  2. Busca em grade uniforme 3 x 3 x 3;
  3. Varredura em três lotes guiados pelo agente (20 avaliações);
  4. Otimização determinística por Nelder--Mead (69 avaliações).

Uso:
    python sintonia_mcp.py             # reproduz estratégias base e grava resultados.json
    python sintonia_mcp.py --grade     # executa apenas a grade 3x3x3
    python sintonia_mcp.py --mujoco    # testa também o caminho MuJoCo (se instalado)
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Sequence

AQUI = Path(__file__).resolve().parent
XML = AQUI / "mjcf" / "quatro_barras.xml"

# Parâmetros geométricos e físicos (idênticos a codigo/mjcf/quatro_barras.xml)
L1, L2, L3, L4 = 0.08, 0.24, 0.18, 0.22
RHO_ACO = 7850.0
RAIO_ELO = 0.008
M1 = RHO_ACO * math.pi * RAIO_ELO**2 * L1
M2 = RHO_ACO * math.pi * RAIO_ELO**2 * L2
M3 = RHO_ACO * math.pi * RAIO_ELO**2 * L3
IC1 = M1 * (3.0 * RAIO_ELO**2 + L1**2) / 12.0
IC2 = M2 * (3.0 * RAIO_ELO**2 + L2**2) / 12.0
IC3 = M3 * (3.0 * RAIO_ELO**2 + L3**2) / 12.0
LC1, LC2, LC3 = L1 / 2.0, L2 / 2.0, L3 / 2.0
GRAVIDADE = 9.81
AMORT_JUNTA = 0.01

# Especificações do ensaio padrão (Seção 5.3 e 5.4)
TAU_MAX = 15.0
M_CARGA_PADRAO = 0.5
HORIZONTE_PADRAO = 1.0
PASSO_PADRAO = 0.0005
DEGRAU_RAD = math.pi / 2.0
DRIFT_TOL = 1e-4

# Conjunto admissível K e pesos do funcional J (Eq. 5.10)
LIMITES_K: list[tuple[float, float]] = [
    (50.0, 3000.0),   # K_P [s^-2]
    (0.0, 5000.0),    # K_I [s^-3]
    (10.0, 200.0),    # K_D [s^-1]
]
PESOS_J = (0.6, 0.2, 0.2)
MP_REF_MIN = 0.05  # normalização de M_p = 5% (referência analítica)

# Constantes pré-computadas do modelo nominal
_I1_CTE = IC1 + M1 * LC1**2 + IC2 + M2 * (L1**2 + LC2**2)
_I2_CTE = IC2 + M2 * LC2**2
_I3_NOM = IC3 + M3 * LC3**2
_ML1C2 = M2 * L1 * LC2
_M1C1_PLUS_M2L1 = (M1 * LC1 + M2 * L1) * GRAVIDADE
_M2LC2_G = M2 * LC2 * GRAVIDADE
_M3LC3_G = M3 * LC3 * GRAVIDADE


def _solve2(
    a00: float, a01: float, a10: float, a11: float, b0: float, b1: float
) -> tuple[float, float]:
    det = a00 * a11 - a01 * a10
    if abs(det) < 1e-18:
        raise ZeroDivisionError("Matriz 2x2 singular na cinemática/Delassus.")
    return (
        (a11 * b0 - a01 * b1) / det,
        (-a10 * b0 + a00 * b1) / det,
    )


def _cinematica_fechamento(
    q0: float, q1: float, q2: float, dq0: float, dq1: float, dq2: float
) -> tuple[float, float, float, float, float, float, float, float, float, float, float, float]:
    """Calcula resíduo Phi_c, jacobiano Jc, dPhi_c e termo dJc*dq."""
    th2 = q0 + q1
    w2 = dq0 + dq1
    s1, c1 = math.sin(q0), math.cos(q0)
    s2, c2 = math.sin(th2), math.cos(th2)
    s3, c3 = math.sin(q2), math.cos(q2)

    p0 = L1 * c1 + L2 * c2 - L4 - L3 * c3
    p1 = L1 * s1 + L2 * s2 - L3 * s3

    j01 = -L2 * s2
    j00 = -L1 * s1 + j01
    j02 = L3 * s3

    j11 = L2 * c2
    j10 = L1 * c1 + j11
    j12 = -L3 * c3

    dp0 = j00 * dq0 + j01 * dq1 + j02 * dq2
    dp1 = j10 * dq0 + j11 * dq1 + j12 * dq2

    djd0 = -L1 * c1 * dq0**2 - L2 * c2 * w2**2 + L3 * c3 * dq2**2
    djd1 = -L1 * s1 * dq0**2 - L2 * s2 * w2**2 + L3 * s3 * dq2**2
    return p0, p1, j00, j01, j02, j10, j11, j12, dp0, dp1, djd0, djd1


def q0_fechado(theta1_deg: float = 40.0) -> list[float]:
    """Configuração inicial montada no ramo aberto (q0=[th1, th2-th1, th3])."""
    th1 = math.radians(theta1_deg)
    s_quad = L1**2 + L2**2 - L3**2 + L4**2
    a_coef = s_quad - 2.0 * L1 * (L2 + L4) * math.cos(th1) + 2.0 * L2 * L4
    b_coef = 4.0 * L1 * L2 * math.sin(th1)
    c_coef = s_quad + 2.0 * L1 * (L2 - L4) * math.cos(th1) - 2.0 * L2 * L4
    disc = b_coef * b_coef - 4.0 * a_coef * c_coef
    th2 = 2.0 * math.atan((-b_coef + math.sqrt(disc)) / (2.0 * a_coef))
    th3 = math.atan2(
        L1 * math.sin(th1) + L2 * math.sin(th2),
        L1 * math.cos(th1) + L2 * math.cos(th2) - L4,
    )
    return [th1, th2 - th1, th3]


def _dinamica_nominal(
    q0: float, q1: float, q2: float, dq0: float, dq1: float, dq2: float
) -> tuple[float, float, float, float, float, float, float]:
    """Retorna bloco 2x2+1 de M(q) e vetor c(q, dq) do modelo nominal."""
    c1 = math.cos(q0)
    c12 = math.cos(q0 + q1)
    c2 = math.cos(q1)
    s2 = math.sin(q1)
    c3 = math.cos(q2)

    m12 = _I2_CTE + _ML1C2 * c2
    m11 = _I1_CTE + 2.0 * _ML1C2 * c2
    m22 = _I2_CTE
    m33 = _I3_NOM

    h = -_ML1C2 * s2
    c_0 = h * (2.0 * dq0 * dq1 + dq1**2) + _M1C1_PLUS_M2L1 * c1 + _M2LC2_G * c12 + AMORT_JUNTA * dq0
    c_1 = -h * dq0**2 + _M2LC2_G * c12 + AMORT_JUNTA * dq1
    c_2 = _M3LC3_G * c3 + AMORT_JUNTA * dq2
    return m11, m12, m22, m33, c_0, c_1, c_2


def simular(
    kp: float,
    ki: float,
    kd: float,
    referencia: str = "degrau",
    T: float = HORIZONTE_PADRAO,
    dt: float = PASSO_PADRAO,
    amplitude: float = DEGRAU_RAD,
    frequencia: float = 2.0,
    m_carga: float = M_CARGA_PADRAO,
    tau_max: float = TAU_MAX,
) -> dict[str, float | str]:
    """Simula o quadrilátero com CTC nominal e fechamento por Delassus (RK4).

    Explora a estrutura bloco-diagonal da matriz de inércia (bloco 2x2 do ramo
    manivela--biela desacoplado do bloco 1x1 do balancim) mantendo exatidão
    numérica idêntica à formulação matricial completa.
    """
    q0, q1, q2 = q0_fechado(40.0)
    dq0, dq1, dq2 = 0.0, 0.0, 0.0
    q_inicial = q0
    qd_degrau = q_inicial + amplitude

    passos = int(round(T / dt))
    ei = 0.0
    itae = 0.0
    esforco = 0.0
    erro2 = 0.0
    erro_pico = 0.0
    drift = 0.0
    tau_abs_max = 0.0
    q_max = q_inicial

    d_imp = 0.99
    tau_c = 0.002
    b_c = 2.0 / (d_imp * tau_c)
    k_c = d_imp / ((d_imp * tau_c) ** 2)
    r_fator = (1.0 - d_imp) / d_imp

    i3_real = _I3_NOM + m_carga * L3**2
    m3lc3_real_g = _M3LC3_G + m_carga * GRAVIDADE * L3

    eh_list: list[float] = []

    def rhs(
        x0: float, x1: float, x2: float,
        v0: float, v1: float, v2: float,
        tau1: float,
    ) -> tuple[float, float, float, float, float, float]:
        m11, m12, m22, _, c_0, c_1, _ = _dinamica_nominal(x0, x1, x2, v0, v1, v2)
        c_2_real = m3lc3_real_g * math.cos(x2) + AMORT_JUNTA * v2

        det_m12 = m11 * m22 - m12 * m12
        inv_i3 = 1.0 / i3_real

        p0, p1, j00, j01, j02, j10, j11, j12, dp0, dp1, djd0, djd1 = _cinematica_fechamento(
            x0, x1, x2, v0, v1, v2
        )

        # Aceleração livre qf = M^{-1} (tau_atuador - c_real)
        f0 = tau1 - c_0
        f1 = -c_1
        qf0 = (m22 * f0 - m12 * f1) / det_m12
        qf1 = (-m12 * f0 + m11 * f1) / det_m12
        qf2 = -c_2_real * inv_i3

        # iMT = M^{-1} J^T por colunas (r = 0, 1)
        im00 = (m22 * j00 - m12 * j01) / det_m12
        im01 = (-m12 * j00 + m11 * j01) / det_m12
        im02 = j02 * inv_i3

        im10 = (m22 * j10 - m12 * j11) / det_m12
        im11 = (-m12 * j10 + m11 * j11) / det_m12
        im12 = j12 * inv_i3

        # Operador de Delassus D0 = J M^{-1} J^T + R
        d00 = j00 * im00 + j01 * im01 + j02 * im02
        d01 = j00 * im10 + j01 * im11 + j02 * im12
        d11 = j10 * im10 + j11 * im11 + j12 * im12

        rhs0 = -b_c * dp0 - k_c * p0 - (j00 * qf0 + j01 * qf1 + j02 * qf2) - djd0
        rhs1 = -b_c * dp1 - k_c * p1 - (j10 * qf0 + j11 * qf1 + j12 * qf2) - djd1

        lam0, lam1 = _solve2(
            d00 + r_fator * d00, d01,
            d01, d11 + r_fator * d11,
            rhs0, rhs1,
        )

        tf0 = f0 + j00 * lam0 + j10 * lam1
        tf1 = f1 + j01 * lam0 + j11 * lam1
        tf2 = -c_2_real + j02 * lam0 + j12 * lam1

        a0 = (m22 * tf0 - m12 * tf1) / det_m12
        a1 = (-m12 * tf0 + m11 * tf1) / det_m12
        a2 = tf2 * inv_i3
        return v0, v1, v2, a0, a1, a2

    for step in range(passos):
        t = step * dt
        if referencia == "degrau":
            qd, dqd, ddqd = qd_degrau, 0.0, 0.0
        else:
            w = 2.0 * math.pi * frequencia
            qd = q_inicial + amplitude * math.sin(w * t)
            dqd = amplitude * w * math.cos(w * t)
            ddqd = -amplitude * w * w * math.sin(w * t)

        e = qd - q0
        de = dqd - dq0
        ei += e * dt
        qdd1 = ddqd + kd * de + kp * e + ki * ei

        p0, p1, j00, j01, j02, j10, j11, j12, _, _, djd0, djd1 = _cinematica_fechamento(
            q0, q1, q2, dq0, dq1, dq2
        )
        # Acelerações dependentes consistentes e dinâmica inversa nominal (Eq. 5.5)
        try:
            a21, a3 = _solve2(
                j01, j02,
                j11, j12,
                -djd0 - j00 * qdd1,
                -djd1 - j10 * qdd1,
            )
            m11, m12, m22, m33, c_0, c_1, c_2 = _dinamica_nominal(
                q0, q1, q2, dq0, dq1, dq2
            )
            tau_req0 = m11 * qdd1 + m12 * a21 + c_0
            tau_req1 = m12 * qdd1 + m22 * a21 + c_1
            tau_req2 = m33 * a3 + c_2
            lam_id0, lam_id1 = _solve2(j01, j11, j02, j12, tau_req1, tau_req2)
            tau1 = tau_req0 - j00 * lam_id0 - j10 * lam_id1
            if tau1 > tau_max:
                tau1 = tau_max
            elif tau1 < -tau_max:
                tau1 = -tau_max
        except ZeroDivisionError:
            tau1 = 0.0

        itae += t * abs(e) * dt
        esforco += tau1 * tau1 * dt
        erro2 += e * e * dt
        erro_pico = max(erro_pico, abs(e))
        drift = max(drift, math.hypot(p0, p1))
        tau_abs_max = max(tau_abs_max, abs(tau1))
        if q0 > q_max:
            q_max = q0
        eh_list.append(e)

        try:
            k1 = rhs(q0, q1, q2, dq0, dq1, dq2, tau1)
            k2 = rhs(
                q0 + 0.5 * dt * k1[0], q1 + 0.5 * dt * k1[1], q2 + 0.5 * dt * k1[2],
                dq0 + 0.5 * dt * k1[3], dq1 + 0.5 * dt * k1[4], dq2 + 0.5 * dt * k1[5],
                tau1,
            )
            k3 = rhs(
                q0 + 0.5 * dt * k2[0], q1 + 0.5 * dt * k2[1], q2 + 0.5 * dt * k2[2],
                dq0 + 0.5 * dt * k2[3], dq1 + 0.5 * dt * k2[4], dq2 + 0.5 * dt * k2[5],
                tau1,
            )
            k4 = rhs(
                q0 + dt * k3[0], q1 + dt * k3[1], q2 + dt * k3[2],
                dq0 + dt * k3[3], dq1 + dt * k3[4], dq2 + dt * k3[5],
                tau1,
            )
        except ZeroDivisionError:
            drift = max(drift, 1.0)
            break

        h6 = dt / 6.0
        q0 += h6 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        q1 += h6 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        q2 += h6 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
        dq0 += h6 * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
        dq1 += h6 * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4])
        dq2 += h6 * (k1[5] + 2.0 * k2[5] + 2.0 * k3[5] + k4[5])

        if not (math.isfinite(q0) and math.isfinite(q1) and math.isfinite(q2)):
            drift = 1.0
            break

    mp = 0.0
    ts = T
    if referencia == "degrau" and abs(amplitude) > 0.0:
        mp = max(0.0, (q_max - q_inicial) / amplitude - 1.0)
        tol = 0.02 * abs(amplitude)
        idx_fora = -1
        for i in range(len(eh_list) - 1, -1, -1):
            if abs(eh_list[i]) > tol:
                idx_fora = i
                break
        if idx_fora == -1:
            ts = 0.0
        elif idx_fora + 1 < len(eh_list):
            ts = (idx_fora + 1) * dt
        else:
            ts = T

    return {
        "kp": float(kp),
        "ki": float(ki),
        "kd": float(kd),
        "referencia": referencia,
        "itae": float(itae),
        "esforco": float(esforco),
        "mp": float(mp),
        "ts": float(ts),
        "erro_rms": float(math.sqrt(erro2 / T)),
        "erro_pico": float(erro_pico),
        "drift": float(drift),
        "tau_max": float(tau_abs_max),
    }


def _obter_referencia_analitica() -> dict[str, float | str]:
    """Calcula a linha analítica (omega_n=40, zeta_c=1) como base de J=1,000."""
    return simular(1600.0, 0.0, 80.0)


REFERENCIA_ANALITICA = _obter_referencia_analitica()


def penalidade_routh_ou_caixa(x: Sequence[float]) -> float | None:
    """Verifica restrições algébricas sem acionar a simulação dinâmica.

    Devolve penalidade numérica quando (Kp, Ki, Kd) viola os limites da caixa K
    ou a condição de Routh--Hurwitz (Kd * Kp > Ki para Ki > 0), ou None quando
    o candidato é admissível para simulação.
    """
    kp, ki, kd = x
    if not (
        LIMITES_K[0][0] <= kp <= LIMITES_K[0][1]
        and LIMITES_K[1][0] <= ki <= LIMITES_K[1][1]
        and LIMITES_K[2][0] <= kd <= LIMITES_K[2][1]
    ):
        return 1e6
    if kd * kp <= ki:
        return 1e6 + (ki - kd * kp)
    return None


def calcular_indice_j(
    metricas: dict[str, float | str],
    ref: dict[str, float | str] = REFERENCIA_ANALITICA,
) -> float:
    """Calcula o índice normalizado J (Eq. 5.10) com penalidade por E_drift."""
    drift = float(metricas["drift"])
    if drift > DRIFT_TOL:
        return 1e5 + drift * 1e6
    w1, w2, w3 = PESOS_J
    itae_n = float(metricas["itae"]) / float(ref["itae"])
    eu_n = float(metricas["esforco"]) / float(ref["esforco"])
    mp_n = float(metricas["mp"]) / MP_REF_MIN
    return w1 * itae_n + w2 * eu_n + w3 * mp_n


def avaliar_candidato(x: Sequence[float]) -> tuple[float, dict]:
    """Avalia um candidato [Kp, Ki, Kd], retornando (J, métricas completas)."""
    kp, ki, kd = float(x[0]), float(x[1]), float(x[2])
    pen = penalidade_routh_ou_caixa((kp, ki, kd))
    if pen is not None:
        return pen, {
            "kp": kp, "ki": ki, "kd": kd,
            "itae": 999.0, "esforco": 999.0, "mp": 999.0,
            "ts": HORIZONTE_PADRAO, "drift": 999.0, "j": pen,
            "factivel": False,
        }
    m = simular(kp, ki, kd)
    j = calcular_indice_j(m)
    m["j"] = j
    m["factivel"] = float(m["drift"]) <= DRIFT_TOL
    return j, dict(m)


def _executar_nelder_mead_base() -> tuple[int, dict]:
    """Reproduz a busca determinística de Nelder--Mead da Tabela 5.1."""
    simplex = [
        [1200.0, 400.0, 70.0],
        [1600.0, 400.0, 70.0],
        [1200.0, 1200.0, 70.0],
        [1200.0, 400.0, 95.0],
    ]
    vals = []
    n_evals = 0
    for p in simplex:
        c, info = avaliar_candidato(p)
        vals.append((c, p, info))
        n_evals += 1

    for _ in range(35):
        vals.sort(key=lambda item: item[0])
        centro = [sum(vals[i][1][d] for i in range(3)) / 3.0 for d in range(3)]
        xr = [centro[d] + (centro[d] - vals[3][1][d]) for d in range(3)]
        fr, ir = avaliar_candidato(xr)
        n_evals += 1

        if vals[0][0] <= fr < vals[2][0]:
            vals[3] = (fr, xr, ir)
        elif fr < vals[0][0]:
            xe = [centro[d] + 2.0 * (xr[d] - centro[d]) for d in range(3)]
            fe, ie = avaliar_candidato(xe)
            n_evals += 1
            vals[3] = (fe, xe, ie) if fe < fr else (fr, xr, ir)
        else:
            xc = [centro[d] + 0.5 * (vals[3][1][d] - centro[d]) for d in range(3)]
            fc, ic = avaliar_candidato(xc)
            n_evals += 1
            if fc < vals[3][0]:
                vals[3] = (fc, xc, ic)
            else:
                for i in range(1, 4):
                    xp = [vals[0][1][d] + 0.5 * (vals[i][1][d] - vals[0][1][d]) for d in range(3)]
                    fp, ip = avaliar_candidato(xp)
                    n_evals += 1
                    vals[i] = (fp, xp, ip)

    vals.sort(key=lambda item: item[0])
    return n_evals, vals[0][2]


def reproduzir_tabela_base() -> list[dict]:
    """Reproduz as quatro estratégias originais da Tabela 5.1."""
    # 1. Solução analítica
    ref = dict(REFERENCIA_ANALITICA)
    ref["j"] = calcular_indice_j(ref)

    # 2. Grade 3 x 3 x 3 (27 avaliações)
    melhor_grade = None
    n_grade = 0
    for kp in (800.0, 1200.0, 1600.0):
        for ki in (0.0, 400.0, 1200.0):
            for kd in (45.0, 70.0, 95.0):
                n_grade += 1
                j, info = avaliar_candidato((kp, ki, kd))
                if melhor_grade is None or j < melhor_grade["j"]:
                    melhor_grade = info

    # 3. Três lotes propostos pelo agente (20 avaliações no total)
    lotes_agente = [
        # Lote 1: exploração inicial acima da grade 3x3x3
        (1600.0, 100.0, 90.0), (1800.0, 200.0, 95.0), (1800.0, 50.0, 95.0),
        (1800.0, 0.0, 95.0), (2000.0, 200.0, 100.0), (2000.0, 50.0, 100.0),
        (2000.0, 0.0, 100.0),
        # Lote 2: aumento de Kp e redução de Ki (atenuando windup sob saturação)
        (2100.0, 100.0, 105.0), (2200.0, 200.0, 105.0), (2200.0, 100.0, 110.0),
        (2200.0, 40.0, 110.0), (2200.0, 10.0, 108.0), (2300.0, 80.0, 112.0),
        (2300.0, 30.0, 112.0),
        # Lote 3: refinamento final até (2400; 10; 118)
        (2300.0, 10.0, 114.0), (2350.0, 40.0, 115.0), (2350.0, 20.0, 116.0),
        (2380.0, 25.0, 116.0), (2400.0, 20.0, 118.0), (2400.0, 10.0, 118.0),
    ]
    melhor_agente = None
    for cand in lotes_agente:
        j, info = avaliar_candidato(cand)
        if melhor_agente is None or j < melhor_agente["j"]:
            melhor_agente = info

    # 4. Nelder--Mead determinístico (69 avaliações)
    n_nm, melhor_nm = _executar_nelder_mead_base()

    return [
        {"estrategia": "Analítica (omega_n=40)", "aval": 1, **ref},
        {"estrategia": "Grade 3x3x3", "aval": n_grade, **melhor_grade},
        {"estrategia": "Lotes via agente", "aval": len(lotes_agente), **melhor_agente},
        {"estrategia": "Nelder--Mead determ.", "aval": n_nm, **melhor_nm},
    ]


def grade_rapida() -> list[tuple[float, float, float]]:
    """Grade 3x3x3 padrão de varredura rápida."""
    return [
        (float(kp), float(ki), float(kd))
        for kp in (800, 1200, 1600)
        for ki in (0, 400, 1200)
        for kd in (45, 70, 95)
    ]


def _simular_mujoco(kp: float, ki: float, kd: float, T: float = 1.0) -> dict:
    """Executa o modelo XML no MuJoCo, caso 'mujoco' e 'numpy' estejam instalados."""
    try:
        import mujoco
        import numpy as np
    except ImportError as exc:
        raise SystemExit(
            "Os pacotes 'mujoco' e 'numpy' não estão instalados. "
            "Execute sem --mujoco para usar o integrador Delassus em Python puro."
        ) from exc

    model = mujoco.MjModel.from_xml_path(str(XML))
    data = mujoco.MjData(model)
    dt = model.opt.timestep
    passos = int(round(T / dt))
    q0 = float(data.qpos[0])
    ei = itae = esforco = drift = 0.0
    for step in range(passos):
        t = step * dt
        e = (q0 + DEGRAU_RAD) - float(data.qpos[0])
        de = -float(data.qvel[0])
        ei += e * dt
        qdd1 = kd * de + kp * e + ki * ei
        p0, p1, j00, j01, j02, j10, j11, j12, _, _, djd0, djd1 = _cinematica_fechamento(
            float(data.qpos[0]), float(data.qpos[1]), float(data.qpos[2]),
            float(data.qvel[0]), float(data.qvel[1]), float(data.qvel[2]),
        )
        a21, a3 = _solve2(j01, j02, j11, j12, -djd0 - j00 * qdd1, -djd1 - j10 * qdd1)
        data.qacc[:] = [qdd1, a21, a3]
        mujoco.mj_inverse(model, data)
        tau = float(np.clip(data.qfrc_inverse[0], -TAU_MAX, TAU_MAX))
        data.ctrl[0] = tau
        itae += t * abs(e) * dt
        esforco += tau * tau * dt
        drift = max(drift, math.hypot(p0, p1))
        mujoco.mj_step(model, data)
    return {"kp": kp, "ki": ki, "kd": kd, "itae": itae, "esforco": esforco, "drift": drift}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--grade",
        action="store_true",
        help="executa apenas a grade 3x3x3 e grava resultados.json",
    )
    parser.add_argument(
        "--mujoco",
        action="store_true",
        help="executa verificação simples usando o pacote mujoco",
    )
    args = parser.parse_args()

    if args.mujoco:
        res_mj = _simular_mujoco(1600.0, 0.0, 80.0)
        print("MuJoCo (1600, 0, 80):", res_mj)
        return

    if args.grade:
        todos = [avaliar_candidato(c)[1] for c in grade_rapida()]
        validos = [r for r in todos if r["drift"] <= DRIFT_TOL]
        validos.sort(key=lambda r: r["j"])
        destino = AQUI / "resultados.json"
        destino.write_text(
            json.dumps({"melhor": validos[0], "todos": todos}, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )
        print(f"{len(todos)} candidatos simulados na grade; melhor J={validos[0]['j']:.3f}")
        return

    linhas = reproduzir_tabela_base()
    print("Estratégia                  | Aval. | (Kp, Ki, Kd)         |  ITAE  |  Eu   | Mp(%) | ts[s] |   J  ")
    print("-" * 98)
    for r in linhas:
        print(
            f"{r['estrategia']:<27} | {r['aval']:>5} | "
            f"({r['kp']:>6.1f}; {r['ki']:>5.1f}; {r['kd']:>5.1f}) | "
            f"{r['itae']:>6.4f} | {r['esforco']:>5.2f} | {100.0*r['mp']:>5.1f} | "
            f"{r['ts']:>5.3f} | {r['j']:>5.3f}"
        )

    destino = AQUI / "resultados.json"
    destino.write_text(
        json.dumps({"tabela_base": linhas}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(f"\nResultados gravados em {destino}")


if __name__ == "__main__":
    main()
