"""Prótese ativa de joelho: impedância agendada e compensação residual na marcha.

Simula um ciclo de marcha de 1,2 s (100 passos por minuto) de um segmento
perna+pé de 1 grau de liberdade em torno do joelho, com fase de apoio de 60%
e fase de balanço de 40% (pico de flexão de 62 graus em p = 73%, segundo dados
normativos de Winter).

A comparação isola três leis com a mesma compensação gravitacional e a mesma
média temporal ponderada de rigidez (K_bar = 120 N.m/rad) e amortecimento
(B_bar = 3,0 N.m.s/rad):

    fixos      impedância fixa (K = 120, B = 3,0)
    agendada   impedância agendada em 4 subfases (média ponderada idêntica)
    agendada+R agendada + resíduo radial aprendido em ciclos prévios sob carga
               de treino distinta (12 N.m, I_0 = 0,13 kg.m^2 vs 14 N.m, 0,14)

Reproduz a Tabela 9.5 do livro. Usa apenas a biblioteca padrão.

Uso:
    python protese_joelho.py
"""

from __future__ import annotations

import math

from modelo_2r import least_squares

# ---------------------------------------------------------------------------
# Parâmetros físicos do segmento e do ensaio (fisicamente consistentes: I >= m*c^2)
# ---------------------------------------------------------------------------

T_CICLO = 1.2        # duração do ciclo de marcha [s]
DT = 5e-4            # passo de integração [s]
N_CICLOS = 5         # ciclos simulados; o último é reportado
M = 3.5              # massa do segmento (perna + pé) [kg]
G = 9.81             # gravidade [m/s^2]
C_COM = 0.18         # distância do joelho ao centro de massa [m]
# m*c^2 = 3.5 * 0.18^2 = 0.1134 kg.m^2; I_cm = 0.0266 kg.m^2 -> I_joelho = 0.14
I_JOELHO = 0.14      # momento de inércia em relação ao joelho [kg.m^2]
B_PASSIVO = 0.06     # amortecimento passivo do joelho [N.m.s/rad]
TAU_MAX = 45.0       # saturação do atuador [N.m]
CARGA_MAX = 14.0     # pico do esforço externo no apoio [N.m]

# Referência representativa da marcha humana normal (Winter, 2009):
# apoio de 0 a 60% do ciclo; balanço de 60 a 100%, pico em p = 0,73.
REFERENCIA = [
    (0.00, 5.0),
    (0.15, 18.0),
    (0.40, 5.0),
    (0.60, 36.0),
    (0.73, 62.0),
    (1.00, 5.0),
]

# Máquina de estados: (início, fim, K [N.m/rad], B [N.m.s/rad], nome)
# Média temporal ponderada:
#   K_bar = 0.15*175 + 0.25*135 + 0.20*100 + 0.40*100 = 120.0 N.m/rad
#   B_bar = 0.15*4.2 + 0.25*3.3 + 0.20*2.5 + 0.40*2.6125 = 3.0 N.m.s/rad
ESTADOS = [
    (0.00, 0.15, 175.0, 4.2, "apoio inicial"),
    (0.15, 0.40, 135.0, 3.3, "apoio médio/term."),
    (0.40, 0.60, 100.0, 2.5, "pré-balanço"),
    (0.60, 1.00, 100.0, 2.6125, "balanço"),
]

# Impedância de referência com ganhos fixos iguais à média temporal ponderada.
K_FIXO, B_FIXO = 120.0, 3.0

CENTROS_RBF = [0.06 * i for i in range(17)]
SIGMA_RBF = 0.06
F_MAX_RES = 18.0


def referencia(p):
    """Posição e velocidade de referência para a fase p em [0, 1]."""
    for (p0, a0), (p1, a1) in zip(REFERENCIA, REFERENCIA[1:]):
        if p <= p1:
            u = (p - p0) / (p1 - p0)
            s = 0.5 - 0.5 * math.cos(math.pi * u)
            theta = math.radians(a0 + (a1 - a0) * s)
            dtheta = (math.radians(a1 - a0) * 0.5 * math.pi
                      * math.sin(math.pi * u) / (p1 - p0) / T_CICLO)
            return theta, dtheta
    return math.radians(REFERENCIA[-1][1]), 0.0


def esforco_externo(p, carga_max=CARGA_MAX):
    """Esforço externo no apoio (0 <= p < 0,60), nulo no balanço."""
    if p < 0.60:
        return -carga_max * math.sin(math.pi * p / 0.60)
    return 0.0


def fase_marcha(p):
    """Nome da fase de marcha, independente da lei de controle."""
    for p0, p1, _, _, nome in ESTADOS:
        if p0 <= p < p1:
            return nome
    return ESTADOS[-1][4]


def ganhos(p, agendado):
    if not agendado:
        return K_FIXO, B_FIXO
    for p0, p1, k, b, _ in ESTADOS:
        if p0 <= p < p1:
            return k, b
    return ESTADOS[-1][2], ESTADOS[-1][3]


def rbf(p):
    return [math.exp(-0.5 * ((p - c) / SIGMA_RBF) ** 2) for c in CENTROS_RBF]


def treinar_residuo():
    """Treina compensador RBF em ciclos prévios com carga (12 N.m) e I0 (0,13) distintos."""
    q, dq = referencia(0.0)[0], 0.0
    X_tr, y_tr = [], []
    n = int(round(2 * T_CICLO / DT))
    n_ciclo = int(round(T_CICLO / DT))
    for k in range(n):
        t = k * DT
        p = (t % T_CICLO) / T_CICLO
        qr, dqr = referencia(p)
        kp, bd = ganhos(p, True)
        fb = kp * (qr - q) + bd * (dqr - dq)
        tau = M * G * C_COM * math.sin(q) + fb
        if k >= n_ciclo and k % 10 == 0:
            X_tr.append(rbf(p))
            y_tr.append(fb)
        ddq = (tau + esforco_externo(p, 12.0) - B_PASSIVO * dq
               - M * G * C_COM * math.sin(q)) / 0.13
        q += DT * dq
        dq += DT * ddq
    w, _ = least_squares(X_tr, y_tr, lam=1e-3)
    return w


def compensador_aprendido(w, p):
    r = sum(wi * fi for wi, fi in zip(w, rbf(p)))
    return max(-F_MAX_RES, min(F_MAX_RES, r))


def simular(agendado=True, w_res=None):
    """Integra a dinâmica e devolve o registro do último ciclo."""
    q = referencia(0.0)[0]
    dq = 0.0
    n = int(round(N_CICLOS * T_CICLO / DT))
    log = []
    for k in range(n):
        t = k * DT
        p = (t % T_CICLO) / T_CICLO
        qr, dqr = referencia(p)
        kp, bd = ganhos(p, agendado)

        tau = (M * G * C_COM * math.sin(q)
               + kp * (qr - q) + bd * (dqr - dq))
        if w_res is not None:
            tau += compensador_aprendido(w_res, p)
        tau = max(-TAU_MAX, min(TAU_MAX, tau))

        def f(qq, vv):
            return vv, (tau + esforco_externo(p) - B_PASSIVO * vv
                        - M * G * C_COM * math.sin(qq)) / I_JOELHO

        k1q, k1v = f(q, dq)
        k2q, k2v = f(q + DT / 2 * k1q, dq + DT / 2 * k1v)
        k3q, k3v = f(q + DT / 2 * k2q, dq + DT / 2 * k2v)
        k4q, k4v = f(q + DT * k3q, dq + DT * k3v)
        q += DT / 6 * (k1q + 2 * k2q + 2 * k3q + k4q)
        dq += DT / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)

        log.append((t, p, q, dq, tau, fase_marcha(p), qr))
    return log


def metricas(log):
    """RMS e pico do erro e RMS do torque, por fase e no total."""
    erro2, torque2, pico, n = {}, {}, {}, {}
    for t, _, q, _, tau, nome, qr in log:
        if t < (N_CICLOS - 1) * T_CICLO:
            continue
        e = math.degrees(abs(qr - q))
        erro2[nome] = erro2.get(nome, 0.0) + e * e
        torque2[nome] = torque2.get(nome, 0.0) + tau * tau
        pico[nome] = max(pico.get(nome, 0.0), e)
        n[nome] = n.get(nome, 0) + 1
    res = {}
    for nome in n:
        res[nome] = (math.sqrt(erro2[nome] / n[nome]), pico[nome],
                     math.sqrt(torque2[nome] / n[nome]))
    total = (math.sqrt(sum(erro2.values()) / sum(n.values())),
             max(pico.values()),
             math.sqrt(sum(torque2.values()) / sum(n.values())))
    return res, total


def imprimir(nome, res, total):
    print(f"\n{nome}")
    print(f"{'fase':20s} {'RMS erro [graus]':>17s} {'pico [graus]':>13s} "
          f"{'RMS torque [N.m]':>17s}")
    for fase in [e[4] for e in ESTADOS]:
        r, p, u = res[fase]
        print(f"{fase:20s} {r:17.2f} {p:13.2f} {u:17.1f}")
    print(f"{'total':20s} {total[0]:17.2f} {total[1]:13.2f} {total[2]:17.1f}")


def main():
    print("Prótese ativa de joelho -- impedância e resíduo na marcha")
    print(f"I_joelho = {I_JOELHO:.2f} kg.m^2 (m*c^2 = {M*C_COM**2:.4f} kg.m^2), "
          f"ciclo = {T_CICLO:.2f} s, apoio = 60%, pico ext = {CARGA_MAX:.0f} N.m")
    print("\nFases (média ponderada K_bar = 120.0 N.m/rad, B_bar = 3.0 N.m.s/rad):")
    for p0, p1, k, b, nome in ESTADOS:
        print(f"  {p0:4.0%}--{p1:4.0%}  {nome:20s} K = {k:5.1f} N.m/rad, "
              f"B = {b:6.4f} N.m.s/rad")

    res_fixo, total_fixo = metricas(simular(agendado=False))
    imprimir("Impedância com ganhos fixos (K = 120, B = 3,0)",
             res_fixo, total_fixo)

    res_ag, total_ag = metricas(simular(agendado=True))
    imprimir("Impedância agendada (média ponderada equivalente)", res_ag, total_ag)

    w_res = treinar_residuo()
    res_ia, total_ia = metricas(simular(agendado=True, w_res=w_res))
    imprimir("Impedância agendada + resíduo aprendido (RBF limitado)",
             res_ia, total_ia)

    print("\nResumo (RMS total, pico, RMS de torque):")
    print(f"  ganhos fixos: {total_fixo[0]:.2f} graus, "
          f"{total_fixo[1]:.2f} graus, {total_fixo[2]:.1f} N.m")
    print(f"  agendada:     {total_ag[0]:.2f} graus, "
          f"{total_ag[1]:.2f} graus, {total_ag[2]:.1f} N.m")
    print(f"  agendada+R:   {total_ia[0]:.2f} graus, "
          f"{total_ia[1]:.2f} graus, {total_ia[2]:.1f} N.m")


if __name__ == "__main__":
    main()
