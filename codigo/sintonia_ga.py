"""Experimentos de sintonia de ganhos do CTC com algoritmo genético (Capítulo 5).

Reutiliza exatamente a função de simulação, a normalização do funcional J e as
restrições de ``sintonia_mcp.py``, além do algoritmo genético de ``ga.py``.

Reproduz:
  - As 4 linhas originais da Tabela 5.1;
  - As 2 novas linhas do GA na Tabela 5.1 (70 e 200 avaliações em 20 sementes);
  - As comparações numéricas usadas nos Exercícios 5 e 6 (Apêndice D.5).

Uso:
    python sintonia_ga.py                 # suíte completa (20 sementes)
    python sintonia_ga.py --apenas-tabela # apenas Tabela 5.1 (70 e 200 aval.)
    python sintonia_ga.py --sementes 5    # execução reduzida para teste
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
from pathlib import Path
from typing import Sequence

from ga import otimizar_ga
from sintonia_mcp import (
    DRIFT_TOL,
    LIMITES_K,
    avaliar_candidato,
    penalidade_routh_ou_caixa,
    reproduzir_tabela_base,
)

AQUI = Path(__file__).resolve().parent
ESCALAS_PADRAO = ("log", "log1p", "log")
ESCALAS_KI_LINEAR = ("log", "linear", "log")
SEMENTES_PADRAO = tuple(range(2026, 2046))


def reparar_routh(x: Sequence[float]) -> list[float]:
    """Projeta Ki para o interior viável de Routh--Hurwitz (Ki <= 0,95 * Kd * Kp)."""
    kp, ki, kd = float(x[0]), float(x[1]), float(x[2])
    limite = 0.95 * kd * kp
    if ki >= kd * kp:
        ki = min(LIMITES_K[1][1], max(0.0, limite))
    return [kp, ki, kd]


def _avaliar_objetivo(x: Sequence[float]) -> tuple[float, dict]:
    return avaliar_candidato(x)


def rodar_lote_ga(
    nome: str,
    max_evals: int,
    pop_size: int,
    sementes: Sequence[int],
    *,
    escalas: Sequence[str] = ESCALAS_PADRAO,
    sigma_inicial: float = 0.20,
    sigma_final: float = 0.03,
    usar_reparo: bool = False,
) -> dict:
    """Executa múltiplas sementes independentes do GA e consolida estatísticas."""
    execucoes: list[dict] = []
    custos: list[float] = []
    melhor_exec: dict | None = None

    for semente in sementes:
        res = otimizar_ga(
            _avaliar_objetivo,
            LIMITES_K,
            escalas,
            max_evals=max_evals,
            seed=semente,
            pop_size=pop_size,
            k_torneio=3,
            p_cruzamento=0.85,
            p_mutacao=0.60,
            sigma_inicial=sigma_inicial,
            sigma_final=sigma_final,
            n_elite=2,
            restricao_rapida=None if usar_reparo else penalidade_routh_ou_caixa,
            reparo_rapido=reparar_routh if usar_reparo else None,
        )
        info = dict(res["melhor_info"])
        custo = float(res["melhor_custo"])
        custos.append(custo)
        reg = {
            "seed": semente,
            "n_evals": res["n_evals"],
            "cache_hits": res["cache_hits"],
            "violacoes_rapidas": res["violacoes_rapidas"],
            "custo": custo,
            "kp": info["kp"],
            "ki": info["ki"],
            "kd": info["kd"],
            "itae": info["itae"],
            "esforco": info["esforco"],
            "mp": info["mp"],
            "ts": info["ts"],
            "drift": info["drift"],
        }
        execucoes.append(reg)
        if melhor_exec is None or custo < melhor_exec["custo"]:
            melhor_exec = reg

    dp = statistics.stdev(custos) if len(custos) > 1 else 0.0
    return {
        "nome": nome,
        "max_evals": max_evals,
        "pop_size": pop_size,
        "escalas": list(escalas),
        "sigma_inicial": sigma_inicial,
        "sigma_final": sigma_final,
        "usar_reparo": usar_reparo,
        "n_sementes": len(sementes),
        "melhor_custo": min(custos),
        "mediana": statistics.median(custos),
        "media": statistics.mean(custos),
        "dp": dp,
        "pior_custo": max(custos),
        "violacoes_rapidas_totais": sum(e["violacoes_rapidas"] for e in execucoes),
        "cache_hits_totais": sum(e["cache_hits"] for e in execucoes),
        "factiveis": sum(1 for e in execucoes if e["drift"] <= DRIFT_TOL and e["custo"] < 1e4),
        "melhor_execucao": melhor_exec,
        "execucoes": execucoes,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sementes",
        type=int,
        default=20,
        help="número de sementes consecutivas a partir de 2026 (padrão: 20)",
    )
    parser.add_argument(
        "--apenas-tabela",
        action="store_true",
        help="executa apenas GA-70 e GA-200 da Tabela 5.1 (pula Exercícios 5 e 6)",
    )
    args = parser.parse_args()

    sementes = list(range(2026, 2026 + args.sementes))
    print(f"Executando suíte com {len(sementes)} sementes ({sementes[0]}..{sementes[-1]})...\n")

    tabela_base = reproduzir_tabela_base()
    ga_70 = rodar_lote_ga("GA (70 aval., pop=14)", max_evals=70, pop_size=14, sementes=sementes)
    ga_200 = rodar_lote_ga("GA (200 aval., pop=20)", max_evals=200, pop_size=20, sementes=sementes)

    print("=== TABELA 5.1 COMPLETA ===")
    print("Estratégia                  | Aval. | (Kp, Ki, Kd)         |  ITAE  |  Eu   | Mp(%) | ts[s] |   J  ")
    print("-" * 98)
    for r in tabela_base:
        print(
            f"{r['estrategia']:<27} | {r['aval']:>5} | "
            f"({r['kp']:>6.1f}; {r['ki']:>5.1f}; {r['kd']:>5.1f}) | "
            f"{r['itae']:>6.4f} | {r['esforco']:>5.2f} | {100.0*r['mp']:>5.1f} | "
            f"{r['ts']:>5.3f} | {r['j']:>5.3f}"
        )
    for tag, resumo in (("GA (melhor de 20 sem.)", ga_70), ("GA (melhor de 20 sem.)", ga_200)):
        m = resumo["melhor_execucao"]
        print(
            f"{tag:<27} | {m['n_evals']:>5} | "
            f"({m['kp']:>6.1f}; {m['ki']:>5.1f}; {m['kd']:>5.1f}) | "
            f"{m['itae']:>6.4f} | {m['esforco']:>5.2f} | {100.0*m['mp']:>5.1f} | "
            f"{m['ts']:>5.3f} | {m['custo']:>5.3f}"
        )

    print("\n=== ESTATÍSTICAS NAS SEMENTES (Tabela 5.1) ===")
    for resumo in (ga_70, ga_200):
        print(
            f"{resumo['nome']:<24}: melhor={resumo['melhor_custo']:.3f}, "
            f"mediana={resumo['mediana']:.3f}, media={resumo['media']:.3f} +- {resumo['dp']:.3f}, "
            f"pior={resumo['pior_custo']:.3f}, viol={resumo['violacoes_rapidas_totais']}, "
            f"cache_hits={resumo['cache_hits_totais']}"
        )

    variantes: dict[str, dict] = {}
    if not args.apenas_tabela:
        variantes["ex5_sigma_alto_020"] = rodar_lote_ga(
            "Ex5: sigma fixo alto (0.20)",
            max_evals=70, pop_size=14, sementes=sementes,
            sigma_inicial=0.20, sigma_final=0.20,
        )
        variantes["ex5_sigma_baixo_003"] = rodar_lote_ga(
            "Ex5: sigma fixo baixo (0.03)",
            max_evals=70, pop_size=14, sementes=sementes,
            sigma_inicial=0.03, sigma_final=0.03,
        )
        variantes["ex6_reparo_log1p"] = rodar_lote_ga(
            "Ex6: reparo Routh (log1p)",
            max_evals=70, pop_size=14, sementes=sementes,
            escalas=ESCALAS_PADRAO, usar_reparo=True,
        )
        variantes["ex6_penalidade_ki_linear"] = rodar_lote_ga(
            "Ex6: penalidade Routh (Ki linear)",
            max_evals=70, pop_size=14, sementes=sementes,
            escalas=ESCALAS_KI_LINEAR, usar_reparo=False,
        )
        variantes["ex6_reparo_ki_linear"] = rodar_lote_ga(
            "Ex6: reparo Routh (Ki linear)",
            max_evals=70, pop_size=14, sementes=sementes,
            escalas=ESCALAS_KI_LINEAR, usar_reparo=True,
        )

        print("\n=== VARIANTES DOS EXERCÍCIOS 5 E 6 ===")
        print(
            f"{'Base decrescente (0.20->0.03)':<33}: melhor={ga_70['melhor_custo']:.3f}, "
            f"mediana={ga_70['mediana']:.3f}, media={ga_70['media']:.3f} +- {ga_70['dp']:.3f}, "
            f"viol={ga_70['violacoes_rapidas_totais']}"
        )
        for v in variantes.values():
            print(
                f"{v['nome']:<33}: melhor={v['melhor_custo']:.3f}, "
                f"mediana={v['mediana']:.3f}, media={v['media']:.3f} +- {v['dp']:.3f}, "
                f"viol={v['violacoes_rapidas_totais']}"
            )

    saida = {
        "sementes": sementes,
        "tabela_base": tabela_base,
        "ga_70": ga_70,
        "ga_200": ga_200,
        "variantes_exercicios": variantes,
    }
    destino = AQUI / "resultados_ga.json"
    destino.write_text(json.dumps(saida, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nResultados gravados em {destino}")


if __name__ == "__main__":
    main()
