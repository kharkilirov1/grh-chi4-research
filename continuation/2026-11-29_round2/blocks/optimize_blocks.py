"""Exact finite blocking optimization on the canonical supplied decimal data.

Fraction arithmetic is exact for the stored decimal tokens, not a certification
of the underlying transcendental integrals or floating-point projection solve.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path


OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[2]
PACKAGED_INPUT = OUT.parent / "inputs/high_k13_results.json"
CANONICAL_FALLBACK = PROJECT / (
    "continuation/2026-11-28_qwen_validation/inputs/antigravity/research/"
    "2026-11-29/spectral_and_blaschke_sync/high_k13_results.json"
)
INPUT = PACKAGED_INPUT if PACKAGED_INPUT.is_file() else CANONICAL_FALLBACK
EXPECTED_INPUT_SHA256 = "9176ac03575d3876a92a92dd14d4c42456cc118327b3c5dfe2a1feff72653cdd"


def number(value: Fraction) -> dict:
    with localcontext() as ctx:
        ctx.prec = 55
        decimal = str(Decimal(value.numerator) / Decimal(value.denominator))
    return {"numerator": str(value.numerator), "denominator": str(value.denominator), "decimal": decimal}


def decimal(value: Fraction, places: int = 12) -> str:
    with localcontext() as ctx:
        ctx.prec = 60
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.{places}f}"


def update(store: dict, key, score: Fraction, paths: list[tuple[int, ...]]) -> None:
    previous = store.get(key)
    if previous is None or score > previous[0]:
        store[key] = (score, list(paths))
    elif score == previous[0]:
        previous[1].extend(paths)


def main() -> None:
    raw = INPUT.read_bytes()
    source_sha = hashlib.sha256(raw).hexdigest()
    assert source_sha == EXPECTED_INPUT_SHA256
    data = json.loads(raw, parse_float=Decimal)
    levels = data["levels"]
    assert [row["k"] for row in levels] == list(range(14))
    n = len(levels) - 1
    delta = [Fraction(row["delta"]) for row in levels]
    eps = [Fraction(row["eps"]) for row in levels]
    eta = [Fraction(row["eta"]) for row in levels]
    assert all(x > 0 for x in delta)
    assert all(eps[k] > eps[k + 1] for k in range(n))
    gamma = [(eta[k] - eta[k + 1])**2 / (delta[k] * (eps[k] - eps[k + 1])) for k in range(n)]
    total = sum(gamma, Fraction(0))
    c = {(k, m): (eta[k] - eta[m])**2 / (delta[k] * (eps[k] - eps[m]))
         for k in range(n) for m in range(k + 1, n + 1)}
    assert len(c) == 91
    assert all(c[k, m] <= sum(gamma[k:m], Fraction(0)) for k, m in c)
    assert all(c[k, k + 1] == gamma[k] for k in range(n))
    assert all(c[k, m] < sum(gamma[k:m], Fraction(0)) for k, m in c if m > k + 1)

    dynamic = {}
    for min_length in (1, 2, 3):
        states = {(0, 0): (Fraction(0), [(0,)])}
        for end in range(1, n + 1):
            for blocks in range(1, end // min_length + 1):
                for start in range(0, end - min_length + 1):
                    previous = states.get((start, blocks - 1))
                    if previous is not None:
                        value, paths = previous
                        update(states, (end, blocks), value + c[start, end],
                               [path + (end,) for path in paths])
        dynamic[min_length] = {m: states[n, m] for m in range(1, n + 1) if (n, m) in states}

    brute = {min_length: {} for min_length in (1, 2, 3)}
    enumerated = 0
    for mask in range(1 << (n - 1)):
        cuts = (0,) + tuple(k for k in range(1, n) if mask & (1 << (k - 1))) + (n,)
        segments = list(zip(cuts, cuts[1:]))
        score = sum((c[k, m] for k, m in segments), Fraction(0))
        count = len(segments)
        smallest = min(m - k for k, m in segments)
        for min_length in (1, 2, 3):
            if smallest >= min_length:
                update(brute[min_length], count, score, [cuts])
        enumerated += 1
    assert enumerated == 4096
    for min_length in (1, 2, 3):
        assert set(dynamic[min_length]) == set(brute[min_length])
        for count in dynamic[min_length]:
            value, paths = dynamic[min_length][count]
            brute_value, brute_paths = brute[min_length][count]
            assert value == brute_value
            assert sorted(paths) == sorted(brute_paths)
            assert len(paths) == len(set(paths))

    constraints = []
    for min_length in (1, 2, 3):
        exact_counts = []
        for count, (value, paths) in sorted(dynamic[min_length].items()):
            exact_counts.append({
                "number_of_blocks": count,
                "maximum_sum_c": number(value),
                "loss_from_sum_gamma": number(total - value),
                "retained_fraction": number(value / total),
                "optimal_partitions": [list(path) for path in sorted(paths)],
                "tie_count": len(paths),
                "brute_force_match": True,
            })
        best = max(value for value, paths in dynamic[min_length].values())
        best_paths = sorted(path for value, paths in dynamic[min_length].values() if value == best for path in paths)
        constraints.append({
            "minimum_block_length": min_length,
            "is_original_unconstrained_request": min_length == 1,
            "constraint_scope": "Original request" if min_length == 1 else "Supplementary sensitivity calculation; not an imposed mathematical requirement",
            "global_maximum_sum_c": number(best),
            "global_loss_from_sum_gamma": number(total - best),
            "global_retained_fraction": number(best / total),
            "optimal_partitions": [list(path) for path in best_paths],
            "tie_count": len(best_paths),
            "exact_block_count_optima": exact_counts,
        })
    assert constraints[0]["optimal_partitions"] == [list(range(14))]
    assert constraints[0]["global_loss_from_sum_gamma"]["numerator"] == "0"

    result = {
        "schema": "round2-block-partition-optimization/v1",
        "assertion_status": "вычислено",
        "grh_proved": False,
        "input_file": str(INPUT),
        "input_sha256": source_sha,
        "input_unchanged": hashlib.sha256(INPUT.read_bytes()).hexdigest() == source_sha,
        "arithmetic": "Exact Fraction operations on canonical decimal tokens; source projection data remain diagnostic",
        "partition_definition": "All nonempty contiguous blocks form a complete partition of [0,13); endpoints are integer level indices",
        "levels": 14,
        "steps": 13,
        "blocks_evaluated": 91,
        "all_tail_bounds_hold_on_decimal_input": True,
        "single_step_identities": 13,
        "strict_multistep_bounds": 78,
        "partitions_exhaustively_enumerated": enumerated,
        "all_dp_scores_and_all_ties_match_brute_force": True,
        "total_sum_gamma": number(total),
        "gamma": [{"k": k, "value": number(value)} for k, value in enumerate(gamma)],
        "block_values": [{"K": k, "M": m, "c": number(value)} for (k, m), value in sorted(c.items())],
        "constraint_results": constraints,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "implementation_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (OUT / "BLOCK_PARTITION_OPTIMA.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# Оптимизация суммы конечных блочных оценок",
        "",
        "**[вычислено]** Все 91 значения c(K,M) пересчитаны из исходных десятичных δ, ε, η точной арифметикой Fraction. Проверены все 4096 разбиений [0,13); динамическое программирование совпало с полным перебором по значениям и всем равным оптимумам.",
        "",
        "**[доказано]** Если разрешены одношаговые блоки, то для любой допустимой системы c(K,M)≤Σγ на блоке, поэтому Σc≤Σγ на разбиении. Разбиение на 13 одношаговых блоков достигает равенства, поскольку c(k,k+1)=γ_k. Следовательно, без дополнительного ограничения оптимизация не даёт потери или усиления исходной суммы.",
        "",
        f"**[вычислено]** В данных все 78 многошаговых неравенств строгие, поэтому единственный безусловный оптимум — границы 0,1,…,13. Его значение **{decimal(total, 16)}**, потеря **0**. Это конечная арифметика над приближёнными входами, не интервальный сертификат и не вывод о бесконечном ряде.",
        "",
        "## Ровно m блоков; одношаговые разрешены",
        "",
        "| m | max Σc | Потеря от Σγ | Оптимальные границы | Число равных оптимумов |",
        "|---:|---:|---:|---|---:|",
    ]
    for row in constraints[0]["exact_block_count_optima"]:
        value = Fraction(int(row["maximum_sum_c"]["numerator"]), int(row["maximum_sum_c"]["denominator"]))
        paths = "; ".join(",".join(map(str, path)) for path in row["optimal_partitions"])
        lines.append(f"| {row['number_of_blocks']} | {decimal(value)} | {decimal(total-value)} | {paths} | {row['tie_count']} |")
    for case in constraints[1:]:
        minimum = case["minimum_block_length"]
        best = Fraction(int(case["global_maximum_sum_c"]["numerator"]), int(case["global_maximum_sum_c"]["denominator"]))
        lines.extend([
            "", f"## Дополнительный расчёт: минимальная длина блока {minimum}", "",
            "Это отдельно указанное ограничение показывает цену объединения шагов. Оно не входит в исходный запрос и не объявляется необходимым условием математического доказательства.", "",
            f"**[вычислено]** Оптимум **{decimal(best,16)}**; потеря **{decimal(total-best,16)}**; сохранено **{decimal(100*best/total,8)}%** исходной суммы.", "",
            "| m | max Σc | Потеря от Σγ | Оптимальные границы | Число равных оптимумов |",
            "|---:|---:|---:|---|---:|",
        ])
        for row in case["exact_block_count_optima"]:
            value = Fraction(int(row["maximum_sum_c"]["numerator"]), int(row["maximum_sum_c"]["denominator"]))
            paths = "; ".join(",".join(map(str, path)) for path in row["optimal_partitions"])
            lines.append(f"| {row['number_of_blocks']} | {decimal(value)} | {decimal(total-value)} | {paths} | {row['tie_count']} |")
    lines.extend([
        "", "## Формулы, проверка и область действия", "",
        "Использованы c(K,M)=(η_K−η_M)²/[δ_K(ε_K−ε_M)] и γ_k=c(k,k+1). Все знаменатели положительны на переданных уровнях. DP: D(m,M)=max_{K≤M−L}(D(m−1,K)+c(K,M)), D(0,0)=0, где L — явно выбранная минимальная длина блока. Каждое состояние сохраняет все достигающие максимума разбиения; сравнения выполняются точно, без допуска и без выбора близкого float-оптимума.",
        "", "Полный перебор независимо перечисляет подмножества 12 внутренних границ; проверяются все точные m и оба дополнительных ограничения длины. Все найденные максимумы здесь единственны; полный список границ и точные числители/знаменатели сохранены в JSON.",
        "", f"Вход: `{INPUT}`. SHA256: `{source_sha}`. Исходник не изменён. Воспроизведение: `python optimize_blocks.py` из этого каталога. Полные 91 значения, точные оптимумы и все равенства: `BLOCK_PARTITION_OPTIMA.json`. `grh_proved=false`.",
    ])
    (OUT / "BLOCK_PARTITION_OPTIMA.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    short = [{"minimum_length": x["minimum_block_length"], "optimum": x["global_maximum_sum_c"]["decimal"], "loss": x["global_loss_from_sum_gamma"]["decimal"], "partitions": x["optimal_partitions"]} for x in constraints]
    print(json.dumps({"partitions_checked": enumerated, "dp_matches_brute_force": True, "optima": short}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
