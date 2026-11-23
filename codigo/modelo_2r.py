"""Modelo dinâmico do mecanismo planar 2R em plano vertical.

Módulo compartilhado pelos scripts dos Capítulos 6 e 9. Usa apenas a
biblioteca padrão do Python (sem NumPy), para que os resultados do livro
possam ser reproduzidos em qualquer instalação.

Parâmetros-base (forma linear nos parâmetros, Seção 6.3):

    pi1 = I1 + m1*lc1**2 + m2*l1**2
    pi2 = I2 + m2*lc2**2
    pi3 = m2*l1*lc2
    pi4 = m1*lc1 + m2*l1
    pi5 = m2*lc2

Uma carga pontual mp na extremidade do elo 2 soma
(mp*l1**2, mp*l2**2, mp*l1*l2, mp*l1, mp*l2) a esses parâmetros.
"""

from __future__ import annotations

import math
import random

G = 9.81

# ---------------------------------------------------------------------------
# Álgebra linear mínima
# ---------------------------------------------------------------------------


def solve(A: list[list[float]], b: list[float]) -> list[float]:
    """Resolve A x = b por eliminação de Gauss com pivotamento parcial."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        if abs(M[k][k]) < 1e-300:
            raise ZeroDivisionError("matriz singular")
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def eig_sym(A: list[list[float]], tol: float = 1e-14) -> list[float]:
    """Autovalores de uma matriz simétrica pelo método de Jacobi."""
    n = len(A)
    a = [row[:] for row in A]
    for _ in range(100 * n * n):
        p, q, big = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(a[i][j]) > big:
                    p, q, big = i, j, abs(a[i][j])
        if big < tol:
            break
        th = 0.5 * math.atan2(2 * a[p][q], a[q][q] - a[p][p])
        c, s = math.cos(th), math.sin(th)
        for k in range(n):
            akp, akq = a[k][p], a[k][q]
            a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
        for k in range(n):
            apk, aqk = a[p][k], a[q][k]
            a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
    return sorted(a[i][i] for i in range(n))


def least_squares(rows: list[list[float]], y: list[float],
                  lam: float = 0.0) -> tuple[list[float], float]:
    """Mínimos quadrados (com regularização de Tikhonov opcional).

    Retorna o vetor estimado e o número de condição de Phi^T Phi.
    """
    n = len(rows[0])
    A = [[0.0] * n for _ in range(n)]
    b = [0.0] * n
    for r, yi in zip(rows, y):
        for i in range(n):
            b[i] += r[i] * yi
            for j in range(n):
                A[i][j] += r[i] * r[j]
    ev = eig_sym(A)
    cond = ev[-1] / ev[0] if ev[0] > 0 else float("inf")
    for i in range(n):
        A[i][i] += lam
    return solve(A, b), cond


# ---------------------------------------------------------------------------
# Modelo 2R
# ---------------------------------------------------------------------------


class Robo2R:
    """Mecanismo 2R em plano vertical, com carga pontual opcional."""

    def __init__(self, m1=2.0, l1=0.4, m2=1.5, l2=0.3, carga=0.0,
                 atrito=(0.0, 0.0)):
        self.m1, self.l1, self.m2, self.l2 = m1, l1, m2, l2
        self.lc1, self.lc2 = l1 / 2, l2 / 2
        self.I1, self.I2 = m1 * l1**2 / 12, m2 * l2**2 / 12
        self.carga = carga
        self.atrito = atrito  # coeficientes de atrito viscoso [N.m.s/rad]

    # ------------------------------------------------------------------
    def parametros(self, carga: float | None = None) -> list[float]:
        """Vetor de parâmetros-base pi (5 componentes)."""
        mp = self.carga if carga is None else carga
        m1, l1, m2, l2 = self.m1, self.l1, self.m2, self.l2
        lc1, lc2, I1, I2 = self.lc1, self.lc2, self.I1, self.I2
        return [
            I1 + m1 * lc1**2 + m2 * l1**2 + mp * l1**2,
            I2 + m2 * lc2**2 + mp * l2**2,
            m2 * l1 * lc2 + mp * l1 * l2,
            m1 * lc1 + m2 * l1 + mp * l1,
            m2 * lc2 + mp * l2,
        ]


def matrizes(pi, q, dq):
    """Retorna M (2x2), vetor c = C dq + g (2) para parâmetros pi."""
    c2, s2 = math.cos(q[1]), math.sin(q[1])
    c1, c12 = math.cos(q[0]), math.cos(q[0] + q[1])
    M11 = pi[0] + pi[1] + 2 * pi[2] * c2
    M12 = pi[1] + pi[2] * c2
    M22 = pi[1]
    h = -pi[2] * s2
    cv1 = h * (2 * dq[0] * dq[1] + dq[1] ** 2)
    cv2 = -h * dq[0] ** 2
    g1 = (pi[3] * c1 + pi[4] * c12) * G
    g2 = pi[4] * c12 * G
    return [[M11, M12], [M12, M22]], [cv1 + g1, cv2 + g2]


def regressor(q, dq, ddq):
    """Matriz regressora Y (2x5) tal que tau = Y pi."""
    c2, s2 = math.cos(q[1]), math.sin(q[1])
    c1, c12 = math.cos(q[0]), math.cos(q[0] + q[1])
    a1, a2 = ddq
    return [
        [a1, a1 + a2,
         c2 * (2 * a1 + a2) - s2 * (2 * dq[0] * dq[1] + dq[1] ** 2),
         G * c1, G * c12],
        [0.0, a1 + a2, c2 * a1 + s2 * dq[0] ** 2, 0.0, G * c12],
    ]


def regressor_ref(q, dq, v, a):
    """Regressor de Slotine-Li: M(q) a + C(q,dq) v + g(q) = Y pi."""
    c2, s2 = math.cos(q[1]), math.sin(q[1])
    c1, c12 = math.cos(q[0]), math.cos(q[0] + q[1])
    return [
        [a[0], a[0] + a[1],
         c2 * (2 * a[0] + a[1]) - s2 * (dq[1] * v[0] + (dq[0] + dq[1]) * v[1]),
         G * c1, G * c12],
        [0.0, a[0] + a[1], c2 * a[0] + s2 * dq[0] * v[0], 0.0, G * c12],
    ]


def torque(pi, q, dq, ddq):
    M, c = matrizes(pi, q, dq)
    return [M[0][0] * ddq[0] + M[0][1] * ddq[1] + c[0],
            M[1][0] * ddq[0] + M[1][1] * ddq[1] + c[1]]


def aceleracao(pi, q, dq, tau, atrito=(0.0, 0.0)):
    """Dinâmica direta: resolve M ddq = tau - c - f."""
    M, c = matrizes(pi, q, dq)
    r = [tau[i] - c[i] - atrito[i] * dq[i] for i in range(2)]
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    return [(M[1][1] * r[0] - M[0][1] * r[1]) / det,
            (-M[1][0] * r[0] + M[0][0] * r[1]) / det]


def trajetoria_fourier(t, coefs, q0, wf):
    """Série de Fourier finita: q, dq, ddq para cada junta.

    coefs[j] = [(a_l, b_l), ...] para a junta j, frequência fundamental wf.
    """
    q, dq, ddq = [], [], []
    for j in range(2):
        s0 = s1 = s2 = 0.0
        for l, (a, b) in enumerate(coefs[j], start=1):
            w = l * wf
            s0 += a / w * math.sin(w * t) - b / w * math.cos(w * t)
            s1 += a * math.cos(w * t) + b * math.sin(w * t)
            s2 += -a * w * math.sin(w * t) + b * w * math.cos(w * t)
        q.append(q0[j] + s0)
        dq.append(s1)
        ddq.append(s2)
    return q, dq, ddq


def semente(s: int = 2026) -> None:
    random.seed(s)
