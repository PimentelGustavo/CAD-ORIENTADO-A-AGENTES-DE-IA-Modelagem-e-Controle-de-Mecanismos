"""Algoritmo genético de codificação real usando apenas a biblioteca padrão.

Projetado para otimização caixa-preta determinística em mecânica e controle,
com codificação mista (linear, logarítmica ou log(1+x)), cache de avaliações
efetivas, gancho opcional para restrições algébricas rápidas e semente explícita.
"""

from __future__ import annotations

import math
import random
from typing import Callable, Sequence


def _limitar(v: float, minimo: float = 0.0, maximo: float = 1.0) -> float:
    return min(maximo, max(minimo, v))


def decodificar_cromossomo(
    z: Sequence[float],
    limites: Sequence[tuple[float, float]],
    escalas: Sequence[str],
) -> list[float]:
    """Converte cromossomo normalizado z em [0, 1]^d para o espaço físico."""
    x: list[float] = []
    for zi, (a, b), escala in zip(z, limites, escalas):
        zc = _limitar(zi)
        if escala == "log":
            la, lb = math.log(a), math.log(b)
            x.append(math.exp(la + zc * (lb - la)))
        elif escala == "log1p":
            if a != 0.0:
                raise ValueError("Escala 'log1p' exige limite inferior igual a 0.")
            x.append(math.expm1(zc * math.log1p(b)))
        elif escala == "linear":
            x.append(a + zc * (b - a))
        else:
            raise ValueError(f"Escala desconhecida: {escala!r}")
    return x


def codificar_cromossomo(
    x: Sequence[float],
    limites: Sequence[tuple[float, float]],
    escalas: Sequence[str],
) -> list[float]:
    """Converte vetor físico x para o espaço normalizado z em [0, 1]^d."""
    z: list[float] = []
    for xi, (a, b), escala in zip(x, limites, escalas):
        xc = min(b, max(a, xi))
        if escala == "log":
            la, lb = math.log(a), math.log(b)
            z.append(_limitar((math.log(xc) - la) / (lb - la)))
        elif escala == "log1p":
            z.append(_limitar(math.log1p(xc) / math.log1p(b)))
        elif escala == "linear":
            z.append(_limitar((xc - a) / (b - a)))
        else:
            raise ValueError(f"Escala desconhecida: {escala!r}")
    return z


def _selecao_torneio(
    populacao: Sequence[tuple[list[float], float]],
    k: int,
    rng: random.Random,
) -> list[float]:
    """Seleciona um indivíduo por torneio de tamanho k (minimização)."""
    sorteados = rng.sample(populacao, min(k, len(populacao)))
    vencedor = min(sorteados, key=lambda ind: ind[1])
    return list(vencedor[0])


def _cruzamento_blx(
    p1: Sequence[float],
    p2: Sequence[float],
    p_cruz: float,
    rng: random.Random,
    extensao: float = 0.1,
) -> tuple[list[float], list[float]]:
    """Cruzamento aritmético estendido (alfa uniforme em [-extensao, 1+extensao])."""
    if rng.random() >= p_cruz:
        return list(p1), list(p2)
    f1, f2 = [], []
    for a, b in zip(p1, p2):
        alfa = rng.uniform(-extensao, 1.0 + extensao)
        f1.append(_limitar(alfa * a + (1.0 - alfa) * b))
        f2.append(_limitar((1.0 - alfa) * a + alfa * b))
    return f1, f2


def _mutacao_gaussiana(
    z: list[float],
    p_mut: float,
    sigma: float,
    rng: random.Random,
) -> list[float]:
    """Aplica perturbação gaussiana gene a gene em [0, 1]^d."""
    return [
        _limitar(zi + rng.gauss(0.0, sigma)) if rng.random() < p_mut else zi
        for zi in z
    ]


def otimizar_ga(
    func_objetivo: Callable[[list[float]], tuple[float, dict]],
    limites: Sequence[tuple[float, float]],
    escalas: Sequence[str],
    max_evals: int,
    *,
    seed: int = 2026,
    pop_size: int = 14,
    k_torneio: int = 3,
    p_cruzamento: float = 0.85,
    p_mutacao: float = 0.60,
    sigma_inicial: float = 0.20,
    sigma_final: float = 0.03,
    n_elite: int = 2,
    restricao_rapida: Callable[[Sequence[float]], float | None] | None = None,
    reparo_rapido: Callable[[Sequence[float]], list[float]] | None = None,
    arredondamento_cache: int = 6,
) -> dict:
    """Executa algoritmo genético de codificação real para minimização.

    Args:
        func_objetivo: recebe vetor físico ``x`` e devolve ``(custo, info)``.
        limites: lista de pares ``(minimo, maximo)`` por variável.
        escalas: lista com ``'linear'``, ``'log'`` ou ``'log1p'`` por variável.
        max_evals: orçamento máximo de simulações efetivas (não em cache).
        seed: semente explícita para ``random.Random``.
        pop_size: tamanho da população.
        k_torneio: tamanho do torneio de seleção.
        p_cruzamento: probabilidade de cruzamento por par de pais.
        p_mutacao: probabilidade de mutação por gene.
        sigma_inicial: desvio-padrão inicial da mutação no espaço normalizado.
        sigma_final: desvio-padrão final da mutação ao esgotar o orçamento.
        n_elite: número de elites preservados por geração.
        restricao_rapida: função opcional que, sem chamar ``func_objetivo``,
            devolve penalidade numérica quando há violação algébrica prévia,
            ou ``None`` se o candidato deve ser simulado.
        reparo_rapido: função opcional que projeta ``x`` no conjunto viável
            antes da avaliação.
        arredondamento_cache: casas decimais da chave do cache.
    """
    dim = len(limites)
    if len(escalas) != dim:
        raise ValueError("Comprimentos de 'limites' e 'escalas' devem coincidir.")

    rng = random.Random(seed)
    cache: dict[tuple[float, ...], tuple[float, dict]] = {}
    stats = {"n_evals": 0, "cache_hits": 0, "violacoes_rapidas": 0, "tentativas": 0}
    melhor: dict | None = None
    historico: list[dict] = []
    max_tentativas = max(100, 20 * max_evals)

    def avaliar(z: list[float]) -> tuple[list[float], float] | None:
        nonlocal melhor
        stats["tentativas"] += 1
        x = decodificar_cromossomo(z, limites, escalas)
        if reparo_rapido is not None:
            x_rep = reparo_rapido(x)
            if x_rep != x:
                x = x_rep
                z = codificar_cromossomo(x, limites, escalas)

        if restricao_rapida is not None:
            pen = restricao_rapida(x)
            if pen is not None:
                stats["violacoes_rapidas"] += 1
                info_viol = {"x": list(x), "custo": float(pen), "violacao_rapida": True}
                if melhor is None or pen < melhor["custo"]:
                    melhor = {"z": list(z), "x": list(x), "custo": float(pen), "info": info_viol}
                return z, float(pen)

        chave = tuple(round(v, arredondamento_cache) for v in x)
        if chave in cache:
            stats["cache_hits"] += 1
            custo, _ = cache[chave]
            return z, custo

        if stats["n_evals"] >= max_evals:
            return None

        custo, info = func_objetivo(x)
        stats["n_evals"] += 1
        cache[chave] = (float(custo), info)
        if melhor is None or custo < melhor["custo"]:
            melhor = {"z": list(z), "x": list(x), "custo": float(custo), "info": info}
        historico.append({"eval": stats["n_evals"], "x": list(x), "custo": float(custo)})
        return z, float(custo)

    # População inicial uniforme no espaço normalizado [0, 1]^d
    populacao: list[tuple[list[float], float]] = []
    while len(populacao) < pop_size and stats["n_evals"] < max_evals and stats["tentativas"] < max_tentativas:
        z0 = [rng.random() for _ in range(dim)]
        res = avaliar(z0)
        if res is None:
            break
        populacao.append(res)

    if not populacao or melhor is None:
        raise RuntimeError("Nenhuma avaliação pôde ser concluída com o orçamento dado.")

    populacao.sort(key=lambda ind: ind[1])

    # Laço evolucionário limitado pelo orçamento efetivo e por segurança
    while stats["n_evals"] < max_evals and stats["tentativas"] < max_tentativas:
        progresso = min(1.0, stats["n_evals"] / max(1, max_evals))
        sigma = sigma_inicial + progresso * (sigma_final - sigma_inicial)

        # Elitismo
        nova_pop: list[tuple[list[float], float]] = [
            (list(z), c) for z, c in populacao[: min(n_elite, len(populacao))]
        ]

        # Geração de filhos
        while (
            len(nova_pop) < pop_size
            and stats["n_evals"] < max_evals
            and stats["tentativas"] < max_tentativas
        ):
            p1 = _selecao_torneio(populacao, k_torneio, rng)
            p2 = _selecao_torneio(populacao, k_torneio, rng)
            f1, f2 = _cruzamento_blx(p1, p2, p_cruzamento, rng)
            for filho in (f1, f2):
                if len(nova_pop) >= pop_size:
                    break
                filho_mut = _mutacao_gaussiana(filho, p_mutacao, sigma, rng)
                res = avaliar(filho_mut)
                if res is None:
                    break
                nova_pop.append(res)

        if len(nova_pop) > n_elite:
            populacao = sorted(nova_pop, key=lambda ind: ind[1])
        else:
            break

    return {
        "melhor_x": melhor["x"],
        "melhor_custo": melhor["custo"],
        "melhor_info": melhor["info"],
        "n_evals": stats["n_evals"],
        "cache_hits": stats["cache_hits"],
        "violacoes_rapidas": stats["violacoes_rapidas"],
        "historico": historico,
    }
