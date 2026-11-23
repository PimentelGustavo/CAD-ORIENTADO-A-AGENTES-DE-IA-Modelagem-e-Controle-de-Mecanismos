"""Estudo de caso: manipulador 2R com carga variável (Capítulos 7 e 9).

Compara leis de controle no rastreamento de uma trajetória periódica, com
carga agarrada em t = 5 s e atrito não modelado:

    PD+g     PD com compensação de gravidade nominal
    CTC      torque computado com modelo nominal (wn = 10 rad/s)
    CTC-eq   torque computado com rigidez efetiva M0*KP igual ao PD+g
    ADP      controle adaptativo de Slotine-Li
    CTC+R    CTC (wn = 10) com resíduo aprendido offline e limitado
    CTC-eq+R CTC-eq com resíduo aprendido offline e limitado

Produz duas tabelas:
  - Tabela 9.2: ensaio nominal (carga 1,5 kg, atrito viscoso, sem ruído)
  - Tabela 9.3: ensaio Monte Carlo fora da carga de treino (1,3 a 2,1 kg),
                com atrito de Coulomb, ruído de medição e saturação ativa.

Uso:
    python estudo_caso_2r.py
"""

from __future__ import annotations

import math
import random

from modelo_2r import (Robo2R, aceleracao, least_squares, matrizes,
                       regressor_ref, torque)

DT = 1e-3          # passo de integração [s]
T_FINAL = 10.0     # duração [s]
T_CARGA = 5.0      # instante em que a carga é agarrada [s]
CARGA = 1.5        # massa da carga nominal [kg]
ATRITO = (0.4, 0.2)  # atrito viscoso real, não modelado [N.m.s/rad]
TAU_MAX = 40.0     # saturação do atuador no ensaio nominal [N.m]

WN, ZETA = 10.0, 1.0
KP, KD = WN**2, 2 * ZETA * WN

# Ganhos do CTC equivalentes em rigidez efetiva ao PD+g no centro (pi/4, pi/3):
# diag(M0(q_c)) = (0.4817, 0.0450) kg.m^2 -> M0*KP_eq ~ (60.2, 12.0) N.m/rad
KP_EQ = (125.0, 267.0)
KD_EQ = (25.0, 53.3)

# Limiar do observador de esforço e constante do filtro passa-baixas.
LIMIAR_DIST = 0.8  # [N.m]
ALPHA_OBS = 0.02


def referencia(t):
    a = (0.6, 0.5)
    w = (1.5, 2.0)
    c = (math.pi / 4, math.pi / 3)
    q = [c[i] + a[i] * math.sin(w[i] * t) for i in range(2)]
    dq = [a[i] * w[i] * math.cos(w[i] * t) for i in range(2)]
    ddq = [-a[i] * w[i] ** 2 * math.sin(w[i] * t) for i in range(2)]
    return q, dq, ddq


def referencia_treino(t):
    """Trajetória diferente da de teste, usada para coletar dados."""
    a = (0.7, 0.6)
    w = (1.1, 1.7)
    c = (0.6, 1.2)
    q = [c[i] + a[i] * math.sin(w[i] * t + 0.4 * i) for i in range(2)]
    dq = [a[i] * w[i] * math.cos(w[i] * t + 0.4 * i) for i in range(2)]
    ddq = [-a[i] * w[i] ** 2 * math.sin(w[i] * t + 0.4 * i) for i in range(2)]
    return q, dq, ddq


def sat(v, lim):
    return max(-lim, min(lim, v))


def aceleracao_completa(pi, q, dq, tau, atrito=ATRITO, fc=(0.0, 0.0)):
    """Dinâmica direta com atrito viscoso e atrito seco regularizado."""
    M, c = matrizes(pi, q, dq)
    r = [tau[i] - c[i] - atrito[i] * dq[i] - fc[i] * math.tanh(20.0 * dq[i])
         for i in range(2)]
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    return [(M[1][1] * r[0] - M[0][1] * r[1]) / det,
            (-M[1][0] * r[0] + M[0][0] * r[1]) / det]


# ---------------------------------------------------------------------------
# Resíduo aprendido: biblioteca de termos físicos
# ---------------------------------------------------------------------------


def atributos(q, dq, a):
    """Biblioteca de oito termos para o resíduo de carga e atrito."""
    c1, c2 = math.cos(q[0]), math.cos(q[1])
    s2 = math.sin(q[1])
    c12 = math.cos(q[0] + q[1])
    return [
        a[0],
        a[0] + a[1],
        c2 * (2 * a[0] + a[1]) - s2 * (2 * dq[0] * dq[1] + dq[1] ** 2),
        c2 * a[0] + s2 * dq[0] ** 2,
        9.81 * c1,
        9.81 * c12,
        dq[0],
        dq[1],
    ]


class Residuo:
    """Compensador aprendido com saída limitada em norma (Teorema 7.2)."""

    def __init__(self, f_max=20.0):
        self.w = None
        self.f_max = f_max

    def treinar(self, X, Y):
        self.w = [least_squares(X, [y[i] for y in Y], lam=1e-8)[0]
                  for i in range(2)]

    def __call__(self, q, dq, a):
        f = atributos(q, dq, a)
        r = [sum(fi * wi for fi, wi in zip(f, self.w[i])) for i in range(2)]
        n = math.hypot(*r)
        if n > self.f_max:
            r = [ri * self.f_max / n for ri in r]
        return r


# ---------------------------------------------------------------------------
# Controladores (notação unificada: e = qd - q)
# ---------------------------------------------------------------------------


class Controlador:
    nome = ""

    def __init__(self, pi_nom):
        self.pi = pi_nom[:]

    def reset(self):
        pass

    def __call__(self, t, q, dq, dt):
        raise NotImplementedError


class PDg(Controlador):
    nome = "PD+g"
    Kp = (60.0, 12.0)
    Kd = (12.0, 2.4)

    def __call__(self, t, q, dq, dt):
        qd, dqd, _ = referencia(t)
        _, c = matrizes(self.pi, q, [0.0, 0.0])
        return [self.Kp[i] * (qd[i] - q[i]) + self.Kd[i] * (dqd[i] - dq[i])
                + c[i] for i in range(2)]


class CTC(Controlador):
    nome = "CTC"
    kp_v = (KP, KP)
    kd_v = (KD, KD)

    def aceleracao_virtual(self, t, q, dq):
        qd, dqd, ddqd = referencia(t)
        return [ddqd[i] + self.kd_v[i] * (dqd[i] - dq[i])
                + self.kp_v[i] * (qd[i] - q[i]) for i in range(2)]

    def __call__(self, t, q, dq, dt):
        a = self.aceleracao_virtual(t, q, dq)
        return torque(self.pi, q, dq, a)


class CTCEq(CTC):
    nome = "CTC-eq"
    kp_v = KP_EQ
    kd_v = KD_EQ


class CTCResiduo(CTC):
    """CTC com resíduo aprendido e observador discreto de esforço."""

    nome = "CTC+R"

    def __init__(self, pi_nom, residuo, limiar=LIMIAR_DIST, alpha=ALPHA_OBS):
        super().__init__(pi_nom)
        self.res = residuo
        self.limiar = limiar
        self.alpha = alpha

    def reset(self):
        super().reset()
        self.ativo = False
        self.dhat = [0.0, 0.0]
        self.prev = None
        self.t_ativ = None

    def __call__(self, t, q, dq, dt):
        a = self.aceleracao_virtual(t, q, dq)
        tau = torque(self.pi, q, dq, a)

        if self.prev is not None:
            qp, dp, taup = self.prev
            ddq = [(dq[i] - dp[i]) / dt for i in range(2)]
            bruto = [taup[i] - torque(self.pi, qp, dp, ddq)[i]
                     for i in range(2)]
            self.dhat = [(1 - self.alpha) * self.dhat[i]
                         + self.alpha * bruto[i] for i in range(2)]
            if not self.ativo and math.hypot(*self.dhat) > self.limiar:
                self.ativo = True
                self.t_ativ = t

        if self.ativo:
            r = self.res(q, dq, a)
            tau = [tau[i] + r[i] for i in range(2)]

        self.prev = (q[:], dq[:], tau[:])
        return tau


class CTCResiduoEq(CTCResiduo):
    nome = "CTC-eq+R"
    kp_v = KP_EQ
    kd_v = KD_EQ


class Adaptativo(Controlador):
    """Slotine-Li: tau = Y(q,dq,dqr,ddqr) pi_hat + K_D s, dot(pi_hat) = Gamma Y^T s."""

    nome = "ADP"
    Lam = 10.0
    KDs = (6.0, 1.2)
    Gam = (0.5, 0.2, 0.2, 2.0, 1.0)

    def reset(self):
        self.pih = self.pi[:]

    def __call__(self, t, q, dq, dt):
        qd, dqd, ddqd = referencia(t)
        e = [qd[i] - q[i] for i in range(2)]
        de = [dqd[i] - dq[i] for i in range(2)]
        dqr = [dqd[i] + self.Lam * e[i] for i in range(2)]
        ddqr = [ddqd[i] + self.Lam * de[i] for i in range(2)]
        s = [de[i] + self.Lam * e[i] for i in range(2)]
        Y = regressor_ref(q, dq, dqr, ddqr)
        tau = [sum(Y[i][j] * self.pih[j] for j in range(5)) + self.KDs[i] * s[i]
               for i in range(2)]
        for j in range(5):
            self.pih[j] += dt * self.Gam[j] * (Y[0][j] * s[0] + Y[1][j] * s[1])
        return tau


# ---------------------------------------------------------------------------
# Simulação
# ---------------------------------------------------------------------------


def simular(ctrl, robo, ref=referencia, t_final=T_FINAL, carga_t=T_CARGA,
            carga_val=CARGA, atrito=ATRITO, fc=(0.0, 0.0),
            tau_max=TAU_MAX, sigma_q=0.0, sigma_dq=0.0, registrar=False):
    ctrl.reset()
    q, dq = ref(0.0)[0][:], ref(0.0)[1][:]
    n = int(round(t_final / DT))
    log = []
    fases = ("a", "d", "r")
    m = {}
    for f in fases:
        m.update({f"e2_{f}": 0.0, f"u2_{f}": 0.0, f"emax_{f}": 0.0,
                  f"n_{f}": 0, f"umax_{f}": 0.0})
    for k in range(n):
        t = k * DT
        carga = carga_val if t >= carga_t else 0.0
        pi_real = robo.parametros(carga)
        q_med = ([q[i] + random.gauss(0.0, sigma_q) for i in range(2)]
                 if sigma_q > 0 else q)
        dq_med = ([dq[i] + random.gauss(0.0, sigma_dq) for i in range(2)]
                  if sigma_dq > 0 else dq)
        tau = [sat(u, tau_max) for u in ctrl(t, q_med, dq_med, DT)]
        qd = ref(t)[0]
        e = math.hypot(qd[0] - q[0], qd[1] - q[1])
        u2 = tau[0] ** 2 + tau[1] ** 2
        ativas = ["a"] if t < carga_t else ["d"]
        if t >= 6.0:
            ativas.append("r")
        for f in ativas:
            m[f"e2_{f}"] += e * e
            m[f"u2_{f}"] += u2
            m[f"emax_{f}"] = max(m[f"emax_{f}"], e)
            m[f"n_{f}"] += 1
            m[f"umax_{f}"] = max(m[f"umax_{f}"], abs(tau[0]), abs(tau[1]))
        if registrar:
            log.append((t, q[:], dq[:], tau[:]))

        def f(qq, vv):
            return vv, aceleracao_completa(pi_real, qq, vv, tau, atrito, fc)

        k1q, k1v = f(q, dq)
        k2q, k2v = f([q[i] + DT / 2 * k1q[i] for i in range(2)],
                     [dq[i] + DT / 2 * k1v[i] for i in range(2)])
        k3q, k3v = f([q[i] + DT / 2 * k2q[i] for i in range(2)],
                     [dq[i] + DT / 2 * k2v[i] for i in range(2)])
        k4q, k4v = f([q[i] + DT * k3q[i] for i in range(2)],
                     [dq[i] + DT * k3v[i] for i in range(2)])
        q = [q[i] + DT / 6 * (k1q[i] + 2 * k2q[i] + 2 * k3q[i] + k4q[i])
             for i in range(2)]
        dq = [dq[i] + DT / 6 * (k1v[i] + 2 * k2v[i] + 2 * k3v[i] + k4v[i])
              for i in range(2)]
    res = {}
    for f in fases:
        nn = max(m[f"n_{f}"], 1)
        res["rms_" + f] = math.degrees(math.sqrt(m[f"e2_{f}"] / nn))
        res["max_" + f] = math.degrees(m[f"emax_{f}"])
        res["u_" + f] = math.sqrt(m[f"u2_{f}"] / nn)
        res["umax_" + f] = m[f"umax_{f}"]
    return res, log


def coletar_dados_residuo(robo, pi_nom, carga_treino=CARGA,
                          fc=(0.0, 0.0), tau_max=TAU_MAX, sigma_tau=0.0):
    """Coleta dados offline em trajetória de treino sob CTC nominal."""
    class CTCTreino(CTC):
        def aceleracao_virtual(self, t, q, dq):
            qd, dqd, ddqd = referencia_treino(t)
            return [ddqd[i] + KD * (dqd[i] - dq[i]) + KP * (qd[i] - q[i])
                    for i in range(2)]

    ctrl = CTCTreino(pi_nom)
    _, log = simular(ctrl, robo, ref=referencia_treino, t_final=12.0,
                     carga_t=0.0, carga_val=carga_treino, fc=fc,
                     tau_max=tau_max, registrar=True)
    X, Y = [], []
    pi_real = robo.parametros(carga_treino)
    for idx in range(0, len(log) - 1, 10):
        _, q, dq, tau = log[idx]
        a = aceleracao_completa(pi_real, q, dq, tau, ATRITO, fc)
        tau_nom = torque(pi_nom, q, dq, a)
        ruido = [random.gauss(0.0, sigma_tau) if sigma_tau > 0 else 0.0
                 for _ in range(2)]
        X.append(atributos(q, dq, a))
        Y.append([tau[i] - tau_nom[i] + ruido[i] for i in range(2)])
    return X, Y


def main():
    robo = Robo2R()
    pi_nom = robo.parametros(0.0)
    residuo = Residuo()
    X, Y = coletar_dados_residuo(robo, pi_nom)
    residuo.treinar(X, Y)
    print(f"Resíduo nominal treinado com {len(X)} amostras e {len(X[0])} atributos")

    ctrls = [PDg(pi_nom), CTC(pi_nom), CTCEq(pi_nom), Adaptativo(pi_nom),
             CTCResiduo(pi_nom, residuo), CTCResiduoEq(pi_nom, residuo)]
    print("\nTabela 9.2 -- ensaio nominal (erro em graus, torque em N.m)")
    print(f"{'lei':9s} | {'RMS<5s':>7s} {'max<5s':>7s} {'u<5s':>6s} | "
          f"{'RMS>5s':>7s} {'max>5s':>7s} {'u>5s':>6s} | "
          f"{'RMS 6-10':>8s} {'|u|max':>6s}")
    for c in ctrls:
        r, _ = simular(c, robo)
        print(f"{c.nome:9s} | {r['rms_a']:7.3f} {r['max_a']:7.3f} "
              f"{r['u_a']:6.2f} | {r['rms_d']:7.3f} {r['max_d']:7.3f} "
              f"{r['u_d']:6.2f} | {r['rms_r']:8.3f} {r['umax_d']:6.2f}")
        if c.nome == "CTC+R":
            print(f"          observador ativado em t = {c.t_ativ:.3f} s; "
                  f"pesos (junta 1): {[round(x, 3) for x in residuo.w[0]]}")
        if isinstance(c, Adaptativo):
            pi_real_c = robo.parametros(CARGA)
            errs = [round(100 * (h - tr) / tr, 1)
                    for h, tr in zip(c.pih, pi_real_c)]
            print("          pi_hat final:", [round(x, 4) for x in c.pih],
                  "erros (%):", errs)
    print("          pi real c/ carga:", [round(x, 4) for x in robo.parametros(CARGA)])

    r_nofric, _ = simular(CTC(pi_nom), robo, atrito=(0.0, 0.0))
    print(f"\nVerificação pré-carga sem atrito (CTC): RMS<5s = {r_nofric['rms_a']:.3f} graus")

    # Tabela 9.3: ensaio Monte Carlo fora da carga de treino + Coulomb + ruído + saturação
    random.seed(2026)
    fc_real = (0.35, 0.18)
    tau_max_r = 20.0
    X_ood, Y_ood = coletar_dados_residuo(
        robo, pi_nom, carga_treino=1.0, fc=fc_real, tau_max=tau_max_r, sigma_tau=0.10
    )
    res_ood = Residuo(f_max=20.0)
    res_ood.treinar(X_ood, Y_ood)

    print("\nTabela 9.3 -- Monte Carlo OOD (N=10, mp_treino=1.0 kg, mp_teste in [1.3, 2.1] kg, "
          "Coulomb, ruido, tau_max=20 N.m)")
    ctrls_mc = [PDg(pi_nom), CTCEq(pi_nom), Adaptativo(pi_nom),
                CTCResiduoEq(pi_nom, res_ood)]
    for c in ctrls_mc:
        runs = []
        for s in range(10):
            random.seed(2026 + s)
            mp_test = random.uniform(1.3, 2.1)
            rr, _ = simular(c, robo, carga_val=mp_test, fc=fc_real,
                            tau_max=tau_max_r, sigma_q=0.002, sigma_dq=0.02)
            runs.append((rr["rms_d"], rr["rms_r"], rr["max_d"],
                         rr["u_d"], rr["umax_d"]))
        means = [sum(x[i] for x in runs) / 10.0 for i in range(5)]
        stds = [math.sqrt(sum((x[i] - means[i]) ** 2 for x in runs) / 10.0)
                for i in range(5)]
        print(f"{c.nome:9s} | RMS>5s = {means[0]:5.2f} +- {stds[0]:5.2f} | "
              f"RMS 6-10 = {means[1]:5.2f} +- {stds[1]:5.2f} | "
              f"pico = {means[2]:5.2f} | u_RMS = {means[3]:5.2f} | |u|max = {means[4]:5.2f}")


if __name__ == "__main__":
    main()
