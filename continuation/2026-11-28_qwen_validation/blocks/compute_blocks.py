#!/usr/bin/env python3
"""All finite block checks on the exact decimal values of a diagnostic input.

Rational arithmetic makes the comparisons reproducible without a tolerance.
The underlying projection data are floating point, not certified intervals.
No finite result here proves a statement at unbounded scales or GRH.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_INPUT = HERE.parent / 'inputs/antigravity/research/2026-11-29/spectral_and_blaschke_sync/high_k13_results.json'


def decimal_string(q: Fraction, digits: int = 50) -> str:
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def measured(q: Fraction) -> dict:
    return {'value': float(q), 'decimal': decimal_string(q)}


def read_levels(path: Path):
    data = json.loads(path.read_text(encoding='utf-8-sig'), parse_float=Decimal)
    rows = data['levels']
    if [r['k'] for r in rows] != list(range(14)):
        raise ValueError('Expected exactly k=0,...,13')
    for k, r in enumerate(rows):
        if r['N'] != 3 * 2**k:
            raise ValueError('Unexpected N at k=' + str(k))
    d = [Fraction(r['delta']) for r in rows]
    e = [Fraction(r.get('eps', r.get('epsilon'))) for r in rows]
    h = [Fraction(r['eta']) for r in rows]
    if not all(v > 0 for v in d):
        raise ValueError('Nonpositive delta')
    if not all(e[k] > e[k+1] for k in range(13)):
        raise ValueError('These data require strictly decreasing epsilon')
    if not all(d[k] >= d[k+1] for k in range(13)):
        raise ValueError('Delta monotonicity failed')
    return data, rows, d, e, h


def make_table(rows, title: str) -> str:
    lines = ['# ' + title, '', '**[вычислено]** Диагностические данные; не интервальный сертификат.', '',
             '| Блок [K,M) | c(K,M) | Σ γₖ | Запас Σ γₖ − c | Проверка |',
             '|---|---:|---:|---:|---|']
    for r in rows:
        verdict = ('равенство' if r['exact_equality_on_decimal_input'] else
                   'верно' if r['tail_inequality_holds_on_decimal_input'] else 'НАРУШЕНИЕ')
        lines.append(f"| [{r['K']},{r['M']}) | {r['c']['value']:.10f} | {r['sum_gamma']['value']:.10f} | {r['margin']['value']:.10f} | {verdict} |")
    return '\n'.join(lines) + '\n'


def run(input_path: Path, out: Path) -> dict:
    data, levels, d, e, h = read_levels(input_path)
    gamma = [(h[k]-h[k+1])**2 / (d[k]*(e[k]-e[k+1])) for k in range(13)]
    given = {s['k']: Fraction(s['gamma_k']) for s in data['steps']}
    if sorted(given) != list(range(13)):
        raise ValueError('Expected 13 input gamma entries')
    blocks = []
    for K in range(13):
        for M in range(K+1, 14):
            c = (h[K]-h[M])**2 / (d[K]*(e[K]-e[M]))
            total = sum(gamma[K:M], Fraction(0))
            source_total = sum((given[k] for k in range(K,M)), Fraction(0))
            margin = total-c
            blocks.append({
                'assertion_status': 'вычислено', 'K': K, 'M': M,
                'N_K': levels[K]['N'], 'N_M': levels[M]['N'],
                'c': measured(c), 'sum_gamma': measured(total), 'margin': measured(margin),
                'c_over_sum_gamma': measured(c/total),
                'tail_inequality_holds_on_decimal_input': margin >= 0,
                'exact_equality_on_decimal_input': margin == 0,
                'sum_gamma_as_stored_in_source': measured(source_total),
                'source_gamma_rounding_difference': measured(source_total-total),
                'source_gamma_margin': measured(source_total-c),
                'source_gamma_comparison_tolerance': 1e-13,
                'source_gamma_inequality_holds_with_tolerance': source_total-c >= -Fraction(1,10**13),
            })
    nontrivial = [r for r in blocks if r['M']-r['K']>1]
    result = {
        'schema_version': 1, 'assertion_status': 'вычислено', 'grh_proved': False,
        'input_file': str(input_path.resolve()),
        'input_sha256': hashlib.sha256(input_path.read_bytes()).hexdigest(),
        'arithmetic': 'Exact rational operations on decimal literals parsed from input JSON; decimal display 50 significant digits.',
        'numeric_status': 'diagnostic: source data have no certified error bounds',
        'gamma_policy': 'Recompute gamma from the same delta, eps, eta. Compare separately with rounded gamma_k in source.',
        'denominator_policy': 'All requested denominators strictly positive. No zero convention invoked.',
        'scope': '91 finite blocks; no assertion about M>13, infinite sums, or GRH. gamma_13 unavailable and not used.',
        'summary': {
            'blocks': len(blocks),
            'passed': sum(r['tail_inequality_holds_on_decimal_input'] for r in blocks),
            'failed': sum(not r['tail_inequality_holds_on_decimal_input'] for r in blocks),
            'source_gamma_comparisons_passed_with_tolerance': sum(r['source_gamma_inequality_holds_with_tolerance'] for r in blocks),
            'single_step_equalities': sum(r['exact_equality_on_decimal_input'] for r in blocks),
            'multistep_strict_inequalities': sum(r['margin']['value']>0 for r in nontrivial),
            'minimum_multistep_margin': min(nontrivial, key=lambda r:r['margin']['value']),
            'maximum_multistep_c_over_sum': max(nontrivial, key=lambda r:r['c_over_sum_gamma']['value']),
            'maximum_abs_stored_gamma_difference': float(max(abs(gamma[k]-given[k]) for k in range(13))),
            'sum_gamma_0_13': measured(sum(gamma, Fraction(0))),
        },
        'steps': [{'k':k,'gamma':measured(gamma[k]),'source_gamma':measured(given[k]),
                   'difference':measured(gamma[k]-given[k])} for k in range(13)],
        'blocks': blocks,
    }
    out.mkdir(parents=True,exist_ok=True)
    (out/'BLOCK_TARGET_ALL.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    all_md=make_table(blocks,'Все 91 блока до k=13')
    (out/'BLOCK_TABLE_ALL.md').write_text(all_md,encoding='utf-8')
    short=make_table([r for r in blocks if r['M']==13],'Краткая таблица блоков [K,13)')
    stats = result['summary']
    short += (f"\n**[вычислено]** Проверено {stats['blocks']} блоков; прошли {stats['passed']}, "
              f"нарушений {stats['failed']}; одношаговых равенств {stats['single_step_equalities']}, "
              f"строгих многошаговых неравенств {stats['multistep_strict_inequalities']}.\n")
    short += '\nγ пересчитаны из тех же δ, ε, η точной рациональной арифметикой над десятичными числами JSON. '
    short += 'Это не повышает точность исходных приближённых величин. Отдельно сверены округлённые γₖ из входного файла с допуском 10⁻¹³.\n'
    short += '\nВходной SHA256: `'+result['input_sha256']+'`. `grh_proved=false`.\n'
    (out/'BLOCK_TABLE_SHORT.md').write_text(short,encoding='utf-8')
    return result


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=DEFAULT_INPUT)
    parser.add_argument('--output-dir',type=Path,default=HERE)
    args=parser.parse_args()
    result=run(args.input,args.output_dir)
    print(json.dumps(result['summary'],ensure_ascii=False,indent=2))
    return int(result['summary']['failed']>0)


if __name__=='__main__':
    raise SystemExit(main())
