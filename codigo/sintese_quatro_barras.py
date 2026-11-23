"""Síntese dimensional do quadrilátero articulado (Capítulo 5, Seção 5.3.3).

Exemplo em que a fronteira de factibilidade é descontínua (condição de Grashof
manivela--balancim, Seção 3.6, e ângulo de transmissão em [40, 140] graus,
Seção 3.7), ocupando cerca de 19% da caixa de busca [100, 350]^3 mm.

Objetivo (geração de função theta_3(theta_1)):
    minimizar o erro RMSE em theta_3 sobre 13 ângulos de entrada theta_1
    entre 20 e 140 graus, com manivela fixa l_1 = 80 mm e variáveis de projeto
    x = (l_2, l_3, l_4) em [100, 350]^3 mm.

Compara Busca Aleatória, Nelder--Mead com 5 reinícios e Algoritmo Genético
com o mesmo orçamento de 150 avaliações em 20 sementes (2026..2045).

Uso:
    python sintese_quatro_barras.py
"""

from __future__ import annotations

import argparse
import json
import math
import random
import statistics
from pathlib import Path
from typing import Sequence

from ga import otimizar_ga

AQUI = Path(__file__).resolve().parent
L1_MM = 80.0
LIMITES_MM: list[tuple[float, float]] = [
    (100.0, 350.0),  # biela l_2 [mm]
    (100.0, 350.0),  # balancim l_3 [mm]
    (100.0, 350.0),  # chassi l_4 [mm]
]
MU_MIN_DEG = 40.0
MU_MAX_DEG = 140.0
PENALIDADE_INFACTIVEL = 1000.0
SEMENTES_PADRAO = tuple(range(2026, 2046))

TH1_GRADE_RAD = [math.radians(20.0 + 10.0 * k) for k in range(13)]


def resolver_theta3(
    l1: float, l2: float, l3: float, l4: float, th1: float
) -> float | None:
    """Resolve o ângulo do balancim theta_3 (ramo aberto, Eq. 3.12--3.14)."""
    s_quad = l1 * l1 + l2 * l2 - l3 * l3 + l4 * l4
    a_coef = s_quad - 2.0 * l1 * (l2 + l4) * math.cos(th1) + 2.0 * l2 * l4
    b_coef = 4.0 * l1 * l2 * math.sin(th1)
    c_coef = s_quad + 2.0 * l1 * (l2 - l4) * math.cos(th1) - 2.0 * l2 * l4
    disc = b_coef * b_coef - 4.0 * a_coef * c_coef
    if disc < 0.0 or abs(a_coef) < 1e-12:
        return None
    u = (-b_coef + math.sqrt(disc)) / (2.0 * a_coef)
    th2 = 2.0 * math.atan(u)
    x3 = l1 * math.cos(th1) + l2 * math.cos(th2)
    y3 = l1 * math.sin(th1) + l2 * math.sin(th2)
    return math.atan2(y3, x3 - l4)


def desenrolar_angulos(angulos: Sequence[float]) -> list[float]:
    """Remove saltos de +-2*pi ao longo de uma varredura contínua."""
    if not angulos:
        return []
    saida = [angulos[0]]
    for a in angulos[1:]:
        diff = (a - saida[-1] + math.pi) % (2.0 * math.pi) - math.pi
        saida.append(saida[-1] + diff)
    return saida


def _construir_curva_alvo() -> list[float]:
    """Gera a trajetória-alvo theta_{3,alvo}(theta_1) em radianos."""
    th3_bruto = [
        resolver_theta3(L1_MM, 220.0, 240.0, 250.0, th1)
        for th1 in TH1_GRADE_RAD
    ]
    if any(v is None for v in th3_bruto):
        raise RuntimeError("Curva de referência inválida.")
    th3_base = desenrolar_angulos([float(v) for v in th3_bruto])
    th1_0 = TH1_GRADE_RAD[0]
    amp_pert = math.radians(0.5)
    return [
        base + amp_pert * math.sin(2.5 * (th1 - th1_0))
        for base, th1 in zip(th3_base, TH1_GRADE_RAD)
    ]


TH3_ALVO_RAD = _construir_curva_alvo()


def verificar_grashof_e_transmissao(
    l2: float, l3: float, l4: float
) -> tuple[bool, float, float]:
    """Verifica Grashof manivela--balancim (Eq. 3.6) e mu em [40, 140] graus."""
    if not (
        LIMITES_MM[0][0] <= l2 <= LIMITES_MM[0][1]
        and LIMITES_MM[1][0] <= l3 <= LIMITES_MM[1][1]
        and LIMITES_MM[2][0] <= l4 <= LIMITES_MM[2][1]
    ):
        return False, 0.0, 180.0

    elos = sorted([L1_MM, l2, l3, l4])
    # Manivela l1 precisa ser o elo mais curto e satisfazer s + l < r + t (Classe I)
    if L1_MM > elos[0] + 1e-9 or elos[0] + elos[3] >= elos[1] + elos[2]:
        return False, 0.0, 180.0

    # Ângulos de transmissão extremos ocorrem quando manivela e chassi se alinham
    mus_deg: list[float] = []
    denom = 2.0 * l2 * l3
    for dist in (abs(l4 - L1_MM), l4 + L1_MM):
        cos_mu = (l2 * l2 + l3 * l3 - dist * dist) / denom
        if cos_mu <= -1.0 or cos_mu >= 1.0:
            return False, 0.0, 180.0
        mus_deg.append(math.degrees(math.acos(cos_mu)))

    mu_min = min(mus_deg)
    mu_max = max(mus_deg)
    valido = mu_min >= MU_MIN_DEG and mu_max <= MU_MAX_DEG
    return valido, mu_min, mu_max


def avaliar_sintese(x: Sequence[float]) -> tuple[float, dict]:
    """Avalia RMSE [graus] da curva theta_3(theta_1), com penalidade de 1000 deg."""
    l2, l3, l4 = float(x[0]), float(x[1]), float(x[2])
    ok, mu_min, mu_max = verificar_grashof_e_transmissao(l2, l3, l4)
    if not ok:
        return PENALIDADE_INFACTIVEL, {
            "l2": l2, "l3": l3, "l4": l4,
            "rmse_deg": PENALIDADE_INFACTIVEL,
            "factivel": False,
            "mu_min": mu_min,
            "mu_max": mu_max,
        }

    brutos: list[float] = []
    for th1 in TH1_GRADE_RAD:
        val = resolver_theta3(L1_MM, l2, l3, l4, th1)
        if val is None:
            return PENALIDADE_INFACTIVEL, {
                "l2": l2, "l3": l3, "l4": l4,
                "rmse_deg": PENALIDADE_INFACTIVEL,
                "factivel": False,
                "mu_min": mu_min,
                "mu_max": mu_max,
            }
        brutos.append(val)

    obtidos = desenrolar_angulos(brutos)
    # Permite ajuste de montagem por múltiplo inteiro de 2*pi caso haja deslocamento global
    desloc = round((TH3_ALVO_RAD[0] - obtidos[0]) / (2.0 * math.pi)) * (2.0 * math.pi)
    erros2 = [
        math.degrees((obt + desloc) - alvo) ** 2
        for obt, alvo in zip(obtidos, TH3_ALVO_RAD)
    ]
    rmse_deg = math.sqrt(sum(erros2) / len(erros2))
    return rmse_deg, {
        "l2": l2, "l3": l3, "l4": l4,
        "rmse_deg": rmse_deg,
        "factivel": True,
        "mu_min": mu_min,
        "mu_max": mu_max,
    }


def busca_aleatoria(max_evals: int, seed: int) -> dict:
    """Amostragem uniforme na caixa [100, 350]^3 mm."""
    rng = random.Random(seed)
    melhor_c = float("inf")
    melhor_info: dict = {}
    for _ in range(max_evals):
        x = [rng.uniform(a, b) for a, b in LIMITES_MM]
        c, info = avaliar_sintese(x)
        if c < melhor_c:
            melhor_c, melhor_info = c, info
    return {"seed": seed, "n_evals": max_evals, "custo": melhor_c, "info": melhor_info}


def nelder_mead_reinicios(
    n_reinicios: int, evals_por_reinicio: int, seed: int
) -> dict:
    """Nelder--Mead com múltiplos reinícios dentro do mesmo orçamento total."""
    rng = random.Random(seed)
    melhor_c = float("inf")
    melhor_info: dict = {}
    evals_totais = 0

    for _ in range(n_reinicios):
        orcamento_local = evals_por_reinicio
        x0 = [rng.uniform(a, b) for a, b in LIMITES_MM]
        passo = 30.0
        simplex = [x0]
        for d in range(3):
            v = list(x0)
            v[d] = min(LIMITES_MM[d][1], v[d] + passo)
            if abs(v[d] - x0[d]) < 1.0:
                v[d] = max(LIMITES_MM[d][0], v[d] - passo)
            simplex.append(v)

        vals = []
        usadas = 0
        for p in simplex:
            if usadas >= orcamento_local:
                break
            c, info = avaliar_sintese(p)
            vals.append((c, p, info))
            usadas += 1
            evals_totais += 1
            if c < melhor_c:
                melhor_c, melhor_info = c, info

        while usadas < orcamento_local and len(vals) == 4:
            vals.sort(key=lambda item: item[0])
            centro = [sum(vals[i][1][d] for i in range(3)) / 3.0 for d in range(3)]
            xr = [centro[d] + (centro[d] - vals[3][1][d]) for d in range(3)]
            fr, ir = avaliar_sintese(xr)
            usadas += 1
            evals_totais += 1
            if fr < melhor_c:
                melhor_c, melhor_info = fr, ir

            if vals[0][0] <= fr < vals[2][0]:
                vals[3] = (fr, xr, ir)
            elif fr < vals[0][0]:
                if usadas < orcamento_local:
                    xe = [centro[d] + 2.0 * (xr[d] - centro[d]) for d in range(3)]
                    fe, ie = avaliar_sintese(xe)
                    usadas += 1
                    evals_totais += 1
                    if fe < melhor_c:
                        melhor_c, melhor_info = fe, ie
                    vals[3] = (fe, xe, ie) if fe < fr else (fr, xr, ir)
                else:
                    vals[3] = (fr, xr, ir)
            else:
                if usadas < orcamento_local:
                    xc = [centro[d] + 0.5 * (vals[3][1][d] - centro[d]) for d in range(3)]
                    fc, ic = avaliar_sintese(xc)
                    usadas += 1
                    evals_totais += 1
                    if fc < melhor_c:
                        melhor_c, melhor_info = fc, ic
                    if fc < vals[3][0]:
                        vals[3] = (fc, xc, ic)
                    else:
                        for i in range(1, 4):
                            if usadas >= orcamento_local:
                                break
                            xp = [
                                vals[0][1][d] + 0.5 * (vals[i][1][d] - vals[0][1][d])
                                for d in range(3)
                            ]
                            fp, ip = avaliar_sintese(xp)
                            usadas += 1
                            evals_totais += 1
                            if fp < melhor_c:
                                melhor_c, melhor_info = fp, ip
                            vals[i] = (fp, xp, ip)

    return {"seed": seed, "n_evals": evals_totais, "custo": melhor_c, "info": melhor_info}


def algoritmo_genetico_sintese(max_evals: int, seed: int) -> dict:
    """Executa o GA de codificação linear em [100, 350]^3 mm."""
    res = otimizar_ga(
        avaliar_sintese,
        LIMITES_MM,
        ("linear", "linear", "linear"),
        max_evals=max_evals,
        seed=seed,
        pop_size=18,
        k_torneio=3,
        p_cruzamento=0.85,
        p_mutacao=0.60,
        sigma_inicial=0.20,
        sigma_final=0.03,
        n_elite=2,
    )
    return {
        "seed": seed,
        "n_evals": res["n_evals"],
        "custo": res["melhor_custo"],
        "info": res["melhor_info"],
    }


def _resumir(nome: str, execucoes: Sequence[dict]) -> dict:
    factiveis = [e for e in execucoes if e["info"].get("factivel", False)]
    custos_fact = [float(e["custo"]) for e in factiveis]
    custos_totais = [float(e["custo"]) for e in execucoes]
    melhor = min(execucoes, key=lambda e: e["custo"])
    return {
        "metodo": nome,
        "aval": execucoes[0]["n_evals"] if execucoes else 0,
        "n_sementes": len(execucoes),
        "factiveis": len(factiveis),
        "melhor_rmse_deg": float(melhor["custo"]),
        "mediana_factiveis_deg": statistics.median(custos_fact) if custos_fact else None,
        "media_factiveis_deg": statistics.mean(custos_fact) if custos_fact else None,
        "dp_factiveis_deg": statistics.stdev(custos_fact) if len(custos_fact) > 1 else 0.0,
        "media_global_deg": statistics.mean(custos_totais),
        "melhor_projeto": melhor["info"],
        "execucoes": list(execucoes),
    }


def estimar_fracao_factivel(n_amostras: int = 20000, seed: int = 42) -> float:
    """Estima por Monte Carlo a fração factível da caixa [100, 350]^3 mm."""
    rng = random.Random(seed)
    ok_count = 0
    for _ in range(n_amostras):
        l2 = rng.uniform(*LIMITES_MM[0])
        l3 = rng.uniform(*LIMITES_MM[1])
        l4 = rng.uniform(*LIMITES_MM[2])
        ok, _, _ = verificar_grashof_e_transmissao(l2, l3, l4)
        if ok:
            ok_count += 1
    return ok_count / n_amostras


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sementes", type=int, default=20, help="número de sementes")
    parser.add_argument("--orcamento", type=int, default=150, help="orçamento de avaliações")
    args = parser.parse_args()

    sementes = list(range(2026, 2026 + args.sementes))
    frac_factivel = estimar_fracao_factivel()

    exec_rand = [busca_aleatoria(args.orcamento, s) for s in sementes]
    exec_nm = [nelder_mead_reinicios(5, args.orcamento // 5, s) for s in sementes]
    exec_ga = [algoritmo_genetico_sintese(args.orcamento, s) for s in sementes]

    resumos = [
        _resumir("Busca aleatória", exec_rand),
        _resumir("Nelder--Mead (5 reinícios)", exec_nm),
        _resumir("Algoritmo genético (pop=18)", exec_ga),
    ]

    print(f"Fração factível na caixa [100, 350]^3 mm: {100.0 * frac_factivel:.1f}%\n")
    print("=== TABELA 5.2 (Síntese dimensional do quadrilátero, 150 aval., 20 sementes) ===")
    print("Método                        | Aval. | Factíveis | Melhor | Mediana | Média +- DP (factíveis)")
    print("-" * 92)
    for r in resumos:
        m_info = r["melhor_projeto"]
        print(
            f"{r['metodo']:<29} | {r['aval']:>5} | "
            f"{r['factiveis']:>2}/{r['n_sementes']:<6} | "
            f"{r['melhor_rmse_deg']:>5.2f}° | "
            f"{r['mediana_factiveis_deg']:>6.2f}° | "
            f"{r['media_factiveis_deg']:>5.2f}° +- {r['dp_factiveis_deg']:>4.2f}° "
            f"(l=({m_info['l2']:.1f}, {m_info['l3']:.1f}, {m_info['l4']:.1f}) mm, "
            f"mu_min={m_info['mu_min']:.1f}°)"
        )

    saida = {
        "l1_mm": L1_MM,
        "limites_mm": LIMITES_MM,
        "fracao_factivel_caixa": frac_factivel,
        "orcamento": args.orcamento,
        "sementes": sementes,
        "resumos": resumos,
    }
    destino = AQUI / "resultados_sintese_4barras.json"
    destino.write_text(json.dumps(saida, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nResultados gravados em {destino}")


if __name__ == "__main__":
    main()
