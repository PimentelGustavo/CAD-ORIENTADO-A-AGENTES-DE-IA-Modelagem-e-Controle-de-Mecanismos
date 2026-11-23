"""Cinemática do mecanismo biela-manivela deslocado.

Implementa as equações do Capítulo 3 (Seção 3.5) e do Apêndice C:
posição, velocidade e aceleração do cursor e da biela.

Uso:
    python cinematica_biela_manivela.py
"""

from __future__ import annotations

import numpy as np

try:
    import matplotlib.pyplot as plt
except ImportError:  # pragma: no cover
    plt = None


class BielaManivela:
    """Biela-manivela deslocado com cursor em y3 = d.

    Parâmetros
    ----------
    lA : float
        Comprimento da manivela [m].
    lB : float
        Comprimento da biela [m].
    d : float
        Excentricidade da guia em relação ao eixo da manivela [m].
    ramo : +1 ou -1
        Ramo de montagem: +1 para o cursor à direita do eixo.
    """

    def __init__(self, lA: float = 0.12, lB: float = 0.36,
                 d: float = 0.05, ramo: int = 1) -> None:
        if lB <= lA + abs(d):
            raise ValueError("lB deve ser maior que lA + |d| para o mecanismo operar")
        self.lA, self.lB, self.d = lA, lB, d
        self.ramo = 1 if ramo >= 0 else -1

    # ------------------------------------------------------------------
    def posicao(self, th1: float) -> dict[str, float]:
        """Posições para um ângulo de manivela th1 [rad]."""
        x2 = self.lA * np.cos(th1)
        y2 = self.lA * np.sin(th1)
        y3 = self.d
        delta = self.lB**2 - (y3 - y2) ** 2
        x3 = x2 + self.ramo * np.sqrt(delta)
        th2 = np.arctan2(y3 - y2, x3 - x2)
        return {"x2": x2, "y2": y2, "x3": x3, "y3": y3,
                "th2": th2, "delta": delta}

    # ------------------------------------------------------------------
    def velocidade(self, th1: float, w1: float) -> dict[str, float]:
        """Velocidades para th1 [rad] e w1 = dth1/dt [rad/s]."""
        p = self.posicao(th1)
        x2, y2, y3, delta = p["x2"], p["y2"], p["y3"], p["delta"]
        th2 = p["th2"]
        dx2 = -self.lA * w1 * np.sin(th1)
        dy2 = self.lA * w1 * np.cos(th1)
        dx3 = dx2 + self.ramo * (x2 * dx2 + dy2 * y3) / np.sqrt(delta)
        dth2 = -dy2 / (self.lB * np.cos(th2))
        return {"dx2": dx2, "dy2": dy2, "dx3": dx3, "dth2": dth2}

    # ------------------------------------------------------------------
    def aceleracao(self, th1: float, w1: float, a1: float = 0.0) -> dict[str, float]:
        """Acelerações para th1, w1 = dth1/dt e a1 = d2th1/dt2."""
        p = self.posicao(th1)
        v = self.velocidade(th1, w1)
        x2, y2, y3, delta, th2 = p["x2"], p["y2"], p["y3"], p["delta"], p["th2"]
        dx2, dy2, dx3, dth2 = v["dx2"], v["dy2"], v["dx3"], v["dth2"]
        ddx2 = -self.lA * w1**2 * np.cos(th1) - self.lA * a1 * np.sin(th1)
        ddy2 = -self.lA * w1**2 * np.sin(th1) + self.lA * a1 * np.cos(th1)
        ddx3 = (ddx2
                - self.ramo * (x2 * dx2 + dy2 * y3) ** 2 / delta**1.5
                + self.ramo * (dx2**2 + x2 * ddx2 + ddy2 * y3) / np.sqrt(delta))
        ddth2 = (-ddy2 / self.lB + dth2**2 * np.sin(th2)) / np.cos(th2)
        return {"ddx2": ddx2, "ddy2": ddy2, "ddx3": ddx3, "ddth2": ddth2}

    # ------------------------------------------------------------------
    def varredura(self, n: int = 361, w1: float = 1.0, a1: float = 0.0):
        """Varredura de th1 em [0, 2*pi] com n amostras."""
        th1 = np.linspace(0.0, 2.0 * np.pi, n)
        pos = np.array([self.posicao(t)["x3"] for t in th1])
        th2 = np.array([self.posicao(t)["th2"] for t in th1])
        dx3 = np.array([self.velocidade(t, w1)["dx3"] for t in th1])
        dth2 = np.array([self.velocidade(t, w1)["dth2"] for t in th1])
        ddx3 = np.array([self.aceleracao(t, w1, a1)["ddx3"] for t in th1])
        ddth2 = np.array([self.aceleracao(t, w1, a1)["ddth2"] for t in th1])
        return th1, pos, th2, dx3, dth2, ddx3, ddth2


def main() -> None:
    m = BielaManivela(lA=0.12, lB=0.36, d=0.05)
    th1 = np.deg2rad(60.0)
    w1 = 1200.0 * 2.0 * np.pi / 60.0  # 1200 rpm

    p = m.posicao(th1)
    v = m.velocidade(th1, w1)
    a = m.aceleracao(th1, w1, 0.0)

    print("Exemplo do Capítulo 3 (theta1 = 60 deg, 1200 rpm)")
    print(f"  x3    = {p['x3']:.6f} m")
    print(f"  th2   = {np.rad2deg(p['th2']):.4f} deg")
    print(f"  dx3   = {v['dx3']:.4f} m/s")
    print(f"  dth2  = {v['dth2']:.4f} rad/s")
    print(f"  ddx3  = {a['ddx3']:.2f} m/s^2")
    print(f"  ddth2 = {a['ddth2']:.2f} rad/s^2")

    # conferência por diferenças finitas
    h = 1e-7
    dx3_fd = (m.posicao(th1 + h)["x3"] - m.posicao(th1 - h)["x3"]) / (2 * h) * w1
    ddx3_fd = ((m.velocidade(th1 + h, w1)["dx3"]
                - m.velocidade(th1 - h, w1)["dx3"]) / (2 * h) * w1)
    print(f"  conferência: dx3_fd = {dx3_fd:.4f}, ddx3_fd = {ddx3_fd:.2f}")

    if plt is None:
        return
    th1, x3, th2, dx3, dth2, ddx3, ddth2 = m.varredura(w1=w1)
    fig, ax = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    ax[0, 0].plot(np.rad2deg(th1), x3)
    ax[0, 0].set_ylabel("x3 [m]")
    ax[0, 1].plot(np.rad2deg(th1), np.rad2deg(th2))
    ax[0, 1].set_ylabel(r"$\theta_2$ [deg]")
    ax[1, 0].plot(np.rad2deg(th1), dx3)
    ax[1, 0].set_ylabel(r"$\dot{x}_3$ [m/s]")
    ax[1, 1].plot(np.rad2deg(th1), ddx3)
    ax[1, 1].set_ylabel(r"$\ddot{x}_3$ [m/s$^2$]")
    for a_ in ax[1]:
        a_.set_xlabel(r"$\theta_1$ [deg]")
    fig.tight_layout()
    fig.savefig("biela_manivela.png", dpi=150)
    print("Figura salva em biela_manivela.png")


if __name__ == "__main__":
    main()
