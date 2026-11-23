"""Cinemática do quadrilátero articulado planar.

Implementa as equações do Capítulo 3 (Seção 3.6) e do Apêndice C:
posição por Freudenstein--Weierstrass, velocidade por Cramer e
aceleração pela matriz de restrição.

Convenção: l1 é a manivela, l2 a biela, l3 o balancim e l4 o chassi,
com J1 em (0,0) e J4 em (l4, 0).

Uso:
    python cinematica_quatro_barras.py
"""

from __future__ import annotations

import numpy as np

try:
    import matplotlib.pyplot as plt
except ImportError:  # pragma: no cover
    plt = None


class QuatroBarras:
    def __init__(self, l1: float = 0.08, l2: float = 0.24,
                 l3: float = 0.18, l4: float = 0.22, ramo: int = 1) -> None:
        self.l1, self.l2, self.l3, self.l4 = l1, l2, l3, l4
        self.ramo = 1 if ramo >= 0 else -1

    # ------------------------------------------------------------------
    def grashof(self) -> tuple[str, str]:
        """Classifica o mecanismo e a inversão (para o chassi l4)."""
        elos = {"l1": self.l1, "l2": self.l2, "l3": self.l3, "l4": self.l4}
        curto = min(elos, key=elos.get)
        s = elos[curto]
        l = max(elos.values())
        intermediarios = sorted(v for k, v in elos.items() if k != curto)
        soma_outros = intermediarios[0] + intermediarios[1]

        if s + l < soma_outros:
            classe = "classe I (Grashof)"
            if curto == "l4":
                inversao = "dupla manivela (chassi é o elo mais curto)"
            elif curto == "l2":
                inversao = "duplo seguidor (chassi oposto ao elo mais curto)"
            else:
                inversao = "manivela-seguidor (chassi adjacente ao elo mais curto)"
        elif s + l > soma_outros:
            classe = "classe II (não-Grashof)"
            inversao = "triplo seguidor"
        else:
            classe = "classe III (caso especial)"
            inversao = "posições de mudança; verificar a montagem"
        return classe, inversao

    # ------------------------------------------------------------------
    def coeficientes(self, th1: float) -> tuple[float, float, float]:
        S = self.l1**2 + self.l2**2 - self.l3**2 + self.l4**2
        A = S - 2 * self.l1 * (self.l2 + self.l4) * np.cos(th1) + 2 * self.l2 * self.l4
        B = 4 * self.l1 * self.l2 * np.sin(th1)
        C = S + 2 * self.l1 * (self.l2 - self.l4) * np.cos(th1) - 2 * self.l2 * self.l4
        return A, B, C

    # ------------------------------------------------------------------
    def posicao(self, th1: float) -> dict[str, float]:
        A, B, C = self.coeficientes(th1)
        disc = B * B - 4 * A * C
        if disc < 0:
            raise ValueError(f"posição inatingível em th1 = {np.rad2deg(th1):.2f} deg")
        u = (-B + self.ramo * np.sqrt(disc)) / (2 * A)
        th2 = 2 * np.arctan(u)
        x2 = self.l1 * np.cos(th1)
        y2 = self.l1 * np.sin(th1)
        x3 = x2 + self.l2 * np.cos(th2)
        y3 = y2 + self.l2 * np.sin(th2)
        th3 = np.arctan2(y3, x3 - self.l4)
        return {"th2": th2, "th3": th3, "x2": x2, "y2": y2,
                "x3": x3, "y3": y3, "disc": disc}

    # ------------------------------------------------------------------
    def velocidade(self, th1: float, w1: float) -> dict[str, float]:
        p = self.posicao(th1)
        th2, th3 = p["th2"], p["th3"]
        det = self.l2 * self.l3 * np.sin(th2 - th3)
        if abs(det) < 1e-14:
            raise ZeroDivisionError("configuração singular: sin(th2 - th3) = 0")
        w2 = self.l1 * self.l3 * np.sin(th3 - th1) / det * w1
        w3 = self.l1 * self.l2 * np.sin(th2 - th1) / det * w1
        return {"dth2": w2, "dth3": w3, "det": det}

    # ------------------------------------------------------------------
    def aceleracao(self, th1: float, w1: float, a1: float = 0.0) -> dict[str, float]:
        p = self.posicao(th1)
        v = self.velocidade(th1, w1)
        th2, th3, w2, w3 = p["th2"], p["th3"], v["dth2"], v["dth3"]
        J = np.array([[-self.l2 * np.sin(th2), self.l3 * np.sin(th3)],
                      [self.l2 * np.cos(th2), -self.l3 * np.cos(th3)]])
        rhs = np.array([
            self.l1 * a1 * np.sin(th1) + self.l1 * w1**2 * np.cos(th1)
            + self.l2 * w2**2 * np.cos(th2) - self.l3 * w3**2 * np.cos(th3),
            -self.l1 * a1 * np.cos(th1) + self.l1 * w1**2 * np.sin(th1)
            + self.l2 * w2**2 * np.sin(th2) - self.l3 * w3**2 * np.sin(th3),
        ])
        dd = np.linalg.solve(J, rhs)
        return {"ddth2": dd[0], "ddth3": dd[1]}

    # ------------------------------------------------------------------
    def angulo_transmissao(self, th1: float) -> float:
        """Ângulo entre biela e balancim, em [0, pi]."""
        p = self.posicao(th1)
        mu = abs(p["th3"] - p["th2"]) % (2.0 * np.pi)
        if mu > np.pi:
            mu = 2.0 * np.pi - mu
        return mu

    # ------------------------------------------------------------------
    def varredura(self, n: int = 361, w1: float = 1.0, a1: float = 0.0):
        th1 = np.linspace(0.0, 2.0 * np.pi, n)
        th2 = np.full(n, np.nan)
        th3 = np.full(n, np.nan)
        w2 = np.full(n, np.nan)
        w3 = np.full(n, np.nan)
        dd2 = np.full(n, np.nan)
        dd3 = np.full(n, np.nan)
        mu = np.full(n, np.nan)
        for i, t in enumerate(th1):
            try:
                p = self.posicao(t)
                v = self.velocidade(t, w1)
                a = self.aceleracao(t, w1, a1)
                th2[i], th3[i] = p["th2"], p["th3"]
                w2[i], w3[i] = v["dth2"], v["dth3"]
                dd2[i], dd3[i] = a["ddth2"], a["ddth3"]
                mu[i] = np.rad2deg(self.angulo_transmissao(t))
            except (ValueError, ZeroDivisionError):
                continue
        return th1, th2, th3, w2, w3, dd2, dd3, mu


def main() -> None:
    m = QuatroBarras(l1=0.08, l2=0.24, l3=0.18, l4=0.22)
    print("Classificação:", m.grashof())
    th1 = np.deg2rad(40.0)
    p = m.posicao(th1)
    v = m.velocidade(th1, 1.0)
    a = m.aceleracao(th1, 1.0, 0.0)
    print("Exemplo do Capítulo 3 (theta1 = 40 deg, w1 = 1 rad/s)")
    print(f"  th2   = {np.rad2deg(p['th2']):.4f} deg")
    print(f"  th3   = {np.rad2deg(p['th3']):.4f} deg")
    print(f"  dth2  = {v['dth2']:.4f} rad/s")
    print(f"  dth3  = {v['dth3']:.4f} rad/s")
    print(f"  ddth2 = {a['ddth2']:.4f} rad/s^2")
    print(f"  ddth3 = {a['ddth3']:.4f} rad/s^2")
    print(f"  mu    = {np.rad2deg(m.angulo_transmissao(th1)):.2f} deg")

    if plt is None:
        return
    th1, th2, th3, w2, w3, dd2, dd3, mu = m.varredura()
    fig, ax = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    ax[0, 0].plot(np.rad2deg(th1), np.rad2deg(th2), label=r"$\theta_2$")
    ax[0, 0].plot(np.rad2deg(th1), np.rad2deg(th3), label=r"$\theta_3$")
    ax[0, 0].legend()
    ax[0, 0].set_ylabel("ângulos [deg]")
    ax[0, 1].plot(np.rad2deg(th1), mu)
    ax[0, 1].set_ylabel(r"$\mu$ [deg]")
    ax[1, 0].plot(np.rad2deg(th1), w2, label=r"$\dot\theta_2$")
    ax[1, 0].plot(np.rad2deg(th1), w3, label=r"$\dot\theta_3$")
    ax[1, 0].legend()
    ax[1, 0].set_ylabel("vel. angular [rad/s]")
    ax[1, 1].plot(np.rad2deg(th1), dd2, label=r"$\ddot\theta_2$")
    ax[1, 1].plot(np.rad2deg(th1), dd3, label=r"$\ddot\theta_3$")
    ax[1, 1].legend()
    ax[1, 1].set_ylabel("acel. angular [rad/s$^2$]")
    for a_ in ax[1]:
        a_.set_xlabel(r"$\theta_1$ [deg]")
    fig.tight_layout()
    fig.savefig("quatro_barras.png", dpi=150)
    print("Figura salva em quatro_barras.png")


if __name__ == "__main__":
    main()
