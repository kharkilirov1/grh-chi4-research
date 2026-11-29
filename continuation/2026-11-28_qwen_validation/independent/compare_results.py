#!/usr/bin/env python3
"""Compare the four newly computed states and their three transitions."""
from datetime import datetime,timezone
from decimal import Decimal,localcontext
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import numpy as np
import scipy
import mpmath
import threadpoolctl

HERE=Path(__file__).resolve().parent
INPUTS=HERE.parent/'inputs'
SOURCES=[INPUTS/'antigravity/research/2026-11-29/spectral_and_blaschke_sync/high_k13_results.json',
         INPUTS/'scratch_version/high_k13_results.json']

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    raw=[json.loads(p.read_text(),parse_float=Decimal) for p in SOURCES]
    target={r['N']:r for r in raw[0]['levels']}
    target_steps={r['k']:r for r in raw[0]['steps']}
    same_states=raw[0]['levels']==raw[1]['levels']
    same_steps=raw[0]['steps']==raw[1]['steps']
    assert same_states and same_steps
    own={N:json.loads((HERE/f'independent_N{N}.json').read_text()) for N in (3072,6144,12288,24576)}
    exact={N:{k:Decimal(v) for k,v in row['extended_strings'].items()} for N,row in own.items()}
    states=[]
    attempt2=json.loads((HERE/'attempt2_failure.json').read_text())
    for N,row in own.items():
        assert not row['grh_proved'] and row['in_place_factor_pointer_verified']
        errors={k:float(abs(exact[N][k]-target[N][tk])) for k,tk in
                [('delta','delta'),('epsilon','eps'),('eta','eta')]}
        states.append({'k':int(np.log2(N//3)),'N':N,
                       'values':{k:float(v) for k,v in exact[N].items()},
                       'extended_values':{k:str(v) for k,v in exact[N].items()},
                       'absolute_differences_from_input':errors,
                       'runtime_seconds':row['total_seconds'],
                       'runtime_definition':row.get('timing_definition','single successful process total'),
                       'matrix_GiB':row['generator']['matrix_bytes']/2**30,
                       'peak_parent_RSS_MiB':row['peak_parent_rss_kib']/1024,
                       'maximum_recorded_parent_RSS_MiB_across_attempts':max(row['peak_parent_rss_kib'],
                           attempt2['VmHWM_kib_before_dpotrf'] if N==24576 else 0)/1024,
                       'last_max_abs_residual':row['residual_checks'][-1]['max_abs_residual'],
                       'source_sha256':row['source_sha256']})
    transitions=[]
    with localcontext() as ctx:
        ctx.prec=50
        for k,N in [(10,3072),(11,6144),(12,12288)]:
            a,b=exact[N],exact[2*N]
            dd=a['delta']-b['delta'];de=a['epsilon']-b['epsilon'];dh=a['eta']-b['eta']
            assert dd>0 and de>0
            alpha=dd/a['delta'];zeta=dh*dh/(dd*de);gamma=alpha*zeta
            assert 0<zeta<1 and 0<gamma<alpha<1
            values={'alpha':alpha,'zeta':zeta,'gamma':gamma}
            errors={key:float(abs(v-target_steps[k][tk])) for key,v,tk in
                    [('alpha',alpha,'tot_rel_drop'),('zeta',zeta,'share_of_step'),('gamma',gamma,'gamma_k')]}
            transitions.append({'k':k,'N':N,'next_N':2*N,
                                'values':{key:float(v) for key,v in values.items()},
                                'extended_values':{key:str(v) for key,v in values.items()},
                                'absolute_differences_from_input':errors})
    max_state=max(v for row in states for v in row['absolute_differences_from_input'].values())
    max_gamma=max(row['absolute_differences_from_input']['gamma'] for row in transitions)
    hashes={p.name:sha(p) for p in [HERE/'fft_gram_solver.py',HERE/'independent_kernels.cpp',
                                  HERE/'independent_kernels.so',HERE/'checkpointed_solver.py',HERE/'blocked_native.py',
                                  Path(__file__),HERE/'validate_controls.py']}
    for row in states:
        for name,digest in row['source_sha256'].items():assert hashes[name]==digest
    result={'computed_at_utc':datetime.now(timezone.utc).isoformat(),
            'status':'independent finite diagnostic verification; not an interval certificate',
            'grh_proved':False,'maximum_state_index':13,'maximum_transition_index':12,
            'gamma13_computed':False,
            'input_files':[{'relative_path':str(p.relative_to(HERE.parent)),'sha256':sha(p)} for p in SOURCES],
            'both_inputs_have_identical_states':same_states,'both_inputs_have_identical_steps':same_steps,
            'states':states,'transitions':transitions,
            'maximum_absolute_state_difference':max_state,
            'maximum_absolute_gamma_difference':max_gamma,
            'N24576_recovery':{'failed_attempt_receipts':['attempt1_failure.json','attempt2_failure.json'],
                              'localized_failed_call':'scipy.linalg.lapack.dpotrf',
                              'underlying_failure_cause':'unresolved',
                              'successful_method':'native tiled Cholesky, block 512, no explicit inverse',
                              'strict_upper_sha256':own[24576]['strict_upper_sha256_after']},
            'sum_of_three_new_gammas':sum(r['values']['gamma'] for r in transitions),
            'source_sha256':hashes,
            'environment':{'python':sys.version,'platform':platform.platform(),
                           'compiler':subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
                           'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mpmath.__version__,
                           'threadpoolctl':threadpoolctl.__version__,
                           'numpy_longdouble_itemsize':np.dtype(np.longdouble).itemsize,
                           'numpy_longdouble_mantissa_bits':np.finfo(np.longdouble).nmant,
                           'lapack_small_levels':['dpotrf','dpotrs'],
                           'lapack_N24576':own[24576]['lapack_functions'],
                           'native_blas_N24576':own[24576]['native_blas_functions'],
                           'blas_threads':4,'fft_processes':4,
                           'explicit_openmp_threads':4,
                           'blas_libraries':own[24576]['blas_libraries_during_factorization']}}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    lines=['# Независимый пересчёт состояний k=10…13','',
           '**Вычислено:** четыре состояния N=3072, 6144, 12288, 24576 и три перехода γ₁₀, γ₁₁, γ₁₂.',
           '**Статус:** конечная численная диагностика. Интервального сертификата и доказательства GRH нет.','',
           f'Максимальное абсолютное отличие δ, ε, η от исходного JSON: **{max_state:.3e}**. '
           f'Для трёх новых γ: **{max_gamma:.3e}**. '
           'Обе предоставленные версии JSON содержат одинаковые массивы состояний и переходов; различаются метаданные.','',
           '## Состояния','',
           '| k | N | δ | ε | η | Максимальное отличие состояния |',
           '|---:|---:|---:|---:|---:|---:|']
    for row in states:
        v=row['values'];err=max(row['absolute_differences_from_input'].values())
        lines.append(f"| {row['k']} | {row['N']} | {v['delta']:.17g} | {v['epsilon']:.17g} | {v['eta']:.17g} | {err:.3e} |")
    lines+=['','## Переходы','',
            'Здесь α=(δ_N−δ_2N)/δ_N, ζ=(η_N−η_2N)²/[(δ_N−δ_2N)(ε_N−ε_2N)], γ=αζ.','',
            '| k | N → 2N | α | ζ | γ | Отличие γ от входа |',
            '|---:|:---|---:|---:|---:|---:|']
    for row in transitions:
        v=row['values'];err=row['absolute_differences_from_input']['gamma']
        lines.append(f"| {row['k']} | {row['N']} → {row['next_N']} | {v['alpha']:.16g} | {v['zeta']:.16g} | {v['gamma']:.16g} | {err:.3e} |")
    lines+=['','γ₁₃ не вычислена: для неё необходимо состояние N=49152. '
            'Новые три значения не устанавливают расходимость бесконечной суммы γ.','',
            '## Время и память','',
            '| N | Успешный вычислительный путь, с | Матрица, GiB | Макс. зафиксированный parent RSS, MiB | Финальная max-невязка |',
            '|---:|---:|---:|---:|---:|']
    for row in states:
        lines.append(f"| {row['N']} | {row['runtime_seconds']:.3f} | {row['matrix_GiB']:.4f} | {row['maximum_recorded_parent_RSS_MiB_across_attempts']:.1f} | {row['last_max_abs_residual']:.3e} |")
    lines+=['',
            'Невязка относится к построенной матрице float64 и правым частям, вычисленным в long double. '
            'Она не ограничивает ошибки точных интегралов. Пик RSS измерен для основного процесса; '
            'RUSAGE_CHILDREN в JSON — отдельный максимум дочернего процесса, не сумма одновременного потребления. '
            'FFT-процессы созданы до выделения матрицы. Полная копия матрицы в больших расчётах не создавалась.','',
            'Для N=24576 время в таблице — сумма генерации сохранённого checkpoint, вычисления правых частей, '
            'успешной факторизации и уточнения. Оно исключает I/O checkpoint, SHA-проверки и неудачные попытки. '
            'Журналы содержат реальные фазовые времена всех попыток; полный расход времени был больше. '
            'Пик RSS для этого N взят как максимум записей успешного восстановления и предыдущей генерации.','',
            'В каждом расчёте проверен неизменный указатель матрицы при факторизации. '
            'Отдельный малый контроль проверяет побитную сохранность верхнего треугольника, '
            'восстановление LLᵀ и C++ matvec по сохранённым коэффициентам (verification_controls.json).','',
            '## Восстановление последнего уровня','',
            'Две первые попытки N=24576 завершились SIGSEGV. Во второй попытке faulthandler локализовал '
            'сбой внутри полного вызова scipy.linalg.lapack.dpotrf; Gram-матрица и смешанный вектор к этому '
            'моменту были готовы. Внутренняя причина сбоя не установлена; OOM или переполнение не заявляются. '
            'Backtrace, исходник второй попытки и receipts сохранены.','',
            'Успешное восстановление загрузило сохранённую матрицу и применило независимый блочный решатель '
            'с dpotrf на диагональных блоках 512×512, native CBLAS dtrsm/dsyrk/dgemm и явным leading dimension N. '
            'Обратные матрицы и полные копии trailing submatrix не формировались. '
            'До и после факторизации SHA256 всего строгого верхнего треугольника совпали. '
            'Контроль на N=96, block=17 записан в blocked_native_control.json.','',
            '## Воспроизводимость и границы','',
            'Реализация, формулы, команды и проверенная платформа описаны в README.md. '
            'Поуровневые JSON содержат SHA256 вычислительных исходников, фактические версии OpenBLAS, '
            'число BLAS-потоков, LAPACK-функции, итерационные невязки и измеренное время. '
            'Общие вычислительные модули на всех уровнях одинаковы; восстановление N=24576 '
            'использует отдельный инструментированный driver с собственным SHA.','',
            'Общие точные тождества конечных периодических сумм выведены в README.md. '
            'Переход от этих тождеств к представленным десятичным числам выполнен с округлением. '
            'Проверка не является слепой: исходные численные цели были прочитаны заранее. '
            'GRH, утверждение Альпёге, нули L-функций и асимптотическая модель не используются как входы.','']
    (HERE/'RESULTS.md').write_text('\n'.join(lines))
    print(json.dumps({'maximum_absolute_state_difference':max_state,'maximum_absolute_gamma_difference':max_gamma,
                      'states':states,'transitions':transitions},indent=2))

if __name__=='__main__':main()
