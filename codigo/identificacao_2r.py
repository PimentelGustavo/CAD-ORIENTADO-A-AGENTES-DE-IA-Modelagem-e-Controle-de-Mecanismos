"""Identificação de parâmetros do mecanismo 2R (Capítulo 6).

Reproduz os números das Tabelas 6.2 e 6.3:

1. estimação dos 5 parâmetros-base por mínimos quadrados, com trajetória
   excitante (série de Fourier) e com trajetória pobre;
2. validação em uma terceira trajetória, não usada no ajuste;
3. comparação de extrapolação entre modelo estruturado, polinômio e
   processo gaussiano para o torque gravitacional da junta 2.

Uso:
    python identificacao_2r.py
"""

from __future__ import annotations

import math
import random

from modelo_2r import (Robo2R, least_squares, regressor, semente, solve,
                       torque, trajetoria_fourier)

FS = 200.0          # taxa de amostragem [Hz]
T = 10.0            # duração de cada ensaio [s]
SIGMA_TAU = 0.05    # desvio-padrão do ruído de torque [N.m]
WF = 2 * math.pi * 0.1


def ensaio(coefs, q0, robo, ruido=True):
    """Gera linhas do regressor e torques medidos ao longo de um ensaio."""
    pi = robo.parametros()
    linhas, medidas, verdade = [], [], []
    n = int(T * FS)
    for k in range(n):
        t = k / FS
        q, dq, ddq = trajetoria_fourier(t, coefs, q0, WF)
        tau = torque(pi, q, dq, ddq)
        Y = regressor(q, dq, ddq)
        for i in range(2):
            linhas.append(Y[i])
            verdade.append(tau[i])
            medidas.append(tau[i] + (random.gauss(0, SIGMA_TAU) if ruido else 0))
    return linhas, medidas, verdade


def rms(v):
    return math.sqrt(sum(x * x for x in v) / len(v))


def identificacao():
    robo = Robo2R()
    pi_real = robo.parametros()

    rica = ([(0.6, 0.2), (-0.3, 0.4), (0.25, -0.2), (0.15, 0.1), (-0.1, 0.12)],
            [(0.5, -0.3), (0.4, 0.3), (-0.3, 0.2), (0.2, -0.15), (0.1, 0.1)])
    pobre = ([(0.05, 0.0)], [(0.04, 0.0)])
    valid = ([(0.4, -0.3), (0.3, 0.2), (-0.2, 0.25)],
             [(-0.4, 0.3), (0.35, -0.2), (0.2, 0.2)])
    q0 = (0.3, 0.8)

    resultados = {}
    Lv, _, Tv = ensaio(valid, (0.1, 1.0), robo, ruido=False)
    Tg_real = [r[3] * pi_real[3] + r[4] * pi_real[4] for r in Lv]
    Td_real = [r[0] * pi_real[0] + r[1] * pi_real[1] + r[2] * pi_real[2] for r in Lv]
    for nome, traj in (("rica", rica), ("pobre", pobre)):
        L, y, _ = ensaio(traj, q0, robo)
        est, cond = least_squares(L, y)
        pred = [sum(r[i] * est[i] for i in range(5)) for r in Lv]
        erro_val = rms([p - t for p, t in zip(pred, Tv)])
        err_g = rms([r[3] * est[3] + r[4] * est[4] - tg for r, tg in zip(Lv, Tg_real)])
        err_d = rms([r[0] * est[0] + r[1] * est[1] + r[2] * est[2] - td
                     for r, td in zip(Lv, Td_real)])
        resultados[nome] = (est, cond, erro_val, err_g, err_d)

    print("Parâmetros-base do 2R (Tabela 6.2)")
    print(f"{'param':>6} {'real':>9} {'rica':>9} {'err%':>7} {'pobre':>9} {'err%':>8}")
    for i in range(5):
        r = pi_real[i]
        a = resultados["rica"][0][i]
        b = resultados["pobre"][0][i]
        print(f"  pi{i+1:<3} {r:9.4f} {a:9.4f} {100*(a-r)/r:7.2f} "
              f"{b:9.4f} {100*(b-r)/r:8.1f}")
    rms_tg, rms_td = rms(Tg_real), rms(Td_real)
    for nome in ("rica", "pobre"):
        _, cond, ev, eg, ed = resultados[nome]
        print(f"  trajetória {nome}: cond(Phi) = {math.sqrt(cond):.3g}, "
              f"cond(Phi^T Phi) = {cond:.3g}; RMS total = {ev:.4f} N.m, "
              f"grav = {eg:.4f} N.m, din = {ed:.4f} N.m ({100*ed/rms_td:.1f}%)")
    print(f"  RMS validação total = {rms(Tv):.3f} N.m "
          f"(grav = {rms_tg:.3f} N.m, din = {rms_td:.4f} N.m)")
    return resultados


# ---------------------------------------------------------------------------
# Comparação de extrapolação: modelo estruturado x polinômio x GP
# ---------------------------------------------------------------------------


def gp_predict(xs, ys, xq, ell=0.5, sf=1.0, sn=0.02):
    n = len(xs)
    K = [[sf**2 * math.exp(-0.5 * ((xs[i] - xs[j]) / ell) ** 2)
          + (sn**2 if i == j else 0.0) for j in range(n)] for i in range(n)]
    alpha = solve(K, ys)
    out = []
    for x in xq:
        k = [sf**2 * math.exp(-0.5 * ((x - xi) / ell) ** 2) for xi in xs]
        out.append(sum(ki * ai for ki, ai in zip(k, alpha)))
    return out


def extrapolacao():
    robo = Robo2R()
    pi5 = robo.parametros()[4]
    g = 9.81

    def f(q2):  # torque gravitacional da junta 2 com q1 = 0
        return pi5 * g * math.cos(q2)

    xs = [-0.8 + 1.6 * i / 29 for i in range(30)]
    ys = [f(x) + random.gauss(0, 0.02) for x in xs]
    dentro = [-0.8 + 1.6 * i / 99 for i in range(100)]
    fora = [0.8 + 1.2 * i / 99 for i in range(100)]

    # (i) modelo estruturado: tau = theta * cos(q2)
    th, _ = least_squares([[math.cos(x)] for x in xs], ys)
    estr = lambda x: th[0] * math.cos(x)
    # (ii) polinômio de grau 5
    cp, _ = least_squares([[x**k for k in range(6)] for x in xs], ys, lam=1e-9)
    poli = lambda x: sum(c * x**k for k, c in enumerate(cp))

    def erro(modelo_vals, xsq):
        return rms([m - f(x) for m, x in zip(modelo_vals, xsq)])

    tabela = {
        "estruturado": (erro([estr(x) for x in dentro], dentro),
                        erro([estr(x) for x in fora], fora)),
        "polinomio5": (erro([poli(x) for x in dentro], dentro),
                       erro([poli(x) for x in fora], fora)),
        "gp_rbf": (erro(gp_predict(xs, ys, dentro), dentro),
                   erro(gp_predict(xs, ys, fora), fora)),
    }
    print("\nExtrapolação do torque gravitacional da junta 2 (Tabela 6.3)")
    print(f"  amplitude do sinal: {pi5*g:.3f} N.m; treino em q2 in [-0.8, 0.8] rad")
    for k, (a, b) in tabela.items():
        print(f"  {k:12s} RMS dentro = {a:.4f} N.m   RMS fora [0.8, 2.0] = {b:.4f} N.m")
    return tabela


if __name__ == "__main__":
    semente()
    identificacao()
    extrapolacao()
