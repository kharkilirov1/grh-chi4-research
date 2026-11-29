#!/usr/bin/env python3
"""Assemble the round report from the completed receipts and scalar summaries."""
from pathlib import Path
from fractions import Fraction
import json

R = Path(__file__).resolve().parent
def read(name): return json.loads((R/name).read_text(encoding='utf-8'))
def decimal(item): return float(item['decimal'])
def table(headers, rows):
    return '\n'.join(['| '+' | '.join(headers)+' |', '| '+' | '.join('---' for _ in headers)+' |'] +
                     ['| '+' | '.join(str(v) for v in row)+' |' for row in rows])

def main():
    blocks = read('blocks/BLOCK_PARTITION_OPTIMA.json')
    triples = read('numerics/ratio3_summary.json')
    coeff = read('numerics/coefficient_summary.json')['increments']
    twins = read('numerics/scaling_twins_summary.json')
    numeric = read('numerics/verification.json')
    phase = read('phases/PHASE_PERIODS.json')
    integrity = read('INTEGRITY_PC.json')
    gl = read('lean_geometry/receipt.json')
    gw = read('verification/windows_geometry/receipt.json')
    al = read('arithmetic/verification/linux/receipt.json')
    aw = read('arithmetic/verification/windows/receipt.json')
    assert all(d['status']=='PASSED' for d in (gl,gw,al,aw,integrity))
    q = []
    q.append(r'''# GRH_Chi4_Research — раунд 2

Дата: **29 ноября 2026 года, Asia/Almaty**. Роль: вычисление, проверка и формализация предоставленных предложений Квена. Состояние исследования: **`grh_proved=false`**.

**[вычислено]** Завершены пункты 1–4; завершённые результаты пункта 5 перенесены из предыдущего раунда с проверкой SHA. **[доказано, Lean]** Пункт 6 завершён: 15 геометрических и 13 арифметических теорем проверены в Lean 4.19.0 и в Linux, и на Windows-ПК. Их выводы имеют явно указанные условия. GRH и результат Альпёге не используются как входы новых доказательств.

Численные значения ниже имеют статус **«вычислено»**, без интервальной сертификации. Метка **«доказано»** относится к точным алгебраическим утверждениям и проверенным Lean-теоремам. Фазовые законы и их асимптотическое применение имеют статус **«предположение»**.

## 1. Проверка двойника фактической подстановкой правой части

**[доказано]** Для обратимой матрицы G, b=ℓ и решения Gx=b линейность даёт G⁻¹(λb)=λG⁻¹b, откуда

\[
\delta_N(\lambda)=1-(\lambda b)^\mathsf T G^{-1}(\lambda b)
=1-\lambda^2(1-\delta_N).
\]

**[вычислено]** На каждом из 14 уровней N=3·2^k, k=0…13, действительно решены системы с шестью правыми частями: b, смешанный вектор h для H₁₂, два λb для λ=9/10 и 1/3, округлённых в long double, и два дополнительных λb для binary64-представлений тех же чисел. Масштабирование уже готового решения использовалось только для последующей проверки, а не вместо solve. Сохранены все решения, невязки и hexadecimal-представления сравниваемых скаляров.

### Что именно совпало «до последнего знака»

**[вычислено]** Для формулы и фактического solve в одной рабочей арифметике long double получены следующие результаты. Столбец float64 означает однократное округление обеих сторон после вычисления; 17 значащих цифр относятся к этим float64-числам.
''')
    twinrows=[]
    for label, name in [('9/10','lambda_9_10_longdouble'),('1/3','lambda_1_3_longdouble')]:
        row=twins['counts'][name+'/working_longdouble_identity']
        twinrows.append([label,f"{row['same_binary64_bits']}/14",f"{row['same_print17']}/14",
                         f"{row['raw_longdouble_zero_differences']}/14",
                         f"{float(row['maximum_abs_raw_longdouble_difference']):.6g}"])
    q.append(table(['λ','Совпали float64 bits','Совпали 17 цифр','Совпали raw LD','Макс. абсолютная разность LD'],twinrows))
    q.append(r'''
**[вычислено]** Основной тест дал **28/28 совпадений float64**. С учётом четырёх представлений λ и двух long-double форм записи — 112/112. Это не утверждение о побитовом равенстве long double или коэффициентов решений. При вычислении самой правой формулы целиком в binary64 совпадение с основным solve составило лишь 2/14 для 9/10 и 12/14 для 1/3. Здесь дополнительно округляются λ, δ и промежуточные операции. Максимальное расхождение основного solve с такой binary64-формулой — около 1.15·10⁻¹⁶; все несовпадения сохранены, а не скрыты допуском.

**[вычислено]** Независимые прямые проверки на N=3,9,27 выполнены при 80 и 120 десятичных знаках. Максимальное отличие FFT Gram-элемента от прямой формулы — 2.37·10⁻¹⁶, смешанного интеграла от полного периодического расчёта — 2.38·10⁻¹⁹. Эти проверки контролируют реализацию, не превращая весь большой расчёт в интервальный сертификат.

Файлы: `numerics/scaling_twins_summary.json`, `SCALING_IDENTITY.md`, `high_precision_results.json`, все поуровневые JSON в `numerics/dyadic/`. Независимый обзор метода и счётчиков — `lean_geometry/NUMERICS_REVIEW.md`.

## 2. Все блочные коэффициенты и оптимальное непересекающееся разбиение

**[вычислено]** Пересчитаны все 91 коэффициент

\[
c(K,M)=\frac{(\eta_K-\eta_M)^2}{\delta_K(\epsilon_K-\epsilon_M)},
\qquad 0\le K<M\le13.
\]

Десятичные значения канонического high_k13_results.json обработаны точно как рациональные числа; γ_k=c(k,k+1). Все знаменатели положительны. Это точная конечная арифметика над сохранёнными приближёнными входами. Исходный SHA: `9176ac03575d3876a92a92dd14d4c42456cc118327b3c5dfe2a1feff72653cdd`.

**[вычислено]** Динамика проверена независимым перебором всех 4096 разбиений [0,13). Проверялись и значения максимумов, и полный набор равноправных оптимумов. Без ограничения на длину блока единственный оптимум — границы **0,1,2,…,13**:

\[
\max\sum_j c_j=\sum_{k=0}^{12}\gamma_k
=0.49783969679653874888278257216688539076\ldots
\]

Потеря равна **нулю**. Все оптимумы для фиксированного числа блоков:
''')
    q.append(table(['Число блоков','Макс. Σc','Потеря от Σγ','Оптимальные границы'],
                   [[x['number_of_blocks'],f"{decimal(x['maximum_sum_c']):.12f}",
                     f"{decimal(x['loss_from_sum_gamma']):.12f}",','.join(map(str,x['optimal_partitions'][0]))]
                    for x in blocks['constraint_results'][0]['exact_block_count_optima']]))
    q.append('''
**[вычислено]** Чтобы отдельно показать цену укрупнения, добавлены два явно дополнительных ограничения:
''')
    q.append(table(['Минимальная длина','Макс. Σc','Потеря','Потеря, %','Границы'],
                   [[x['minimum_block_length'],f"{decimal(x['global_maximum_sum_c']):.15f}",
                     f"{decimal(x['global_loss_from_sum_gamma']):.15f}",
                     f"{100*(1-decimal(x['global_retained_fraction'])):.8f}",
                     ','.join(map(str,x['optimal_partitions'][0]))]
                    for x in blocks['constraint_results'][1:]]))
    q.append(r'''
Эти ограничения не объявляются необходимыми условиями математического подхода. Полная таблица 91 блока — `blocks/BLOCK_VALUES_ALL.md` и `BLOCK_PARTITION_OPTIMA.json`; динамика, перебор и точные дроби — `blocks/optimize_blocks.py`.

## 3. Сетка N_k=3^{k+1}, k=0…8

**[вычислено]** Полные Gram-интегралы рассчитаны без отсечения около x=0. Ниже γ_k относится к переходу из строки k в строку k+1.
''')
    bystep={x['k']:x for x in triples['steps']}
    q.append(table(['k','N','δ','ε','η','γ_k'],
                   [[x['k'],x['N'],f"{x['delta']:.15f}",f"{x['eps']:.15f}",f"{x['eta']:.15f}",
                     f"{bystep[x['k']]['gamma_k']:.15f}" if x['k'] in bystep else '—']
                    for x in triples['levels']]))
    q.append(f"\n**[вычислено]** Сумма восьми переходов: **{triples['steps'][-1]['partial_sum_gamma']:.16f}**. γ₈ отсутствует: для неё нужно состояние N=59049, выходящее за заданный диапазон.\n")
    q.append(r'''
### Фазовые модели и дискретизация

**[вычислено]** Использовано t₁=6.020948904697596654902511521612085868864…; численный корень в этой окрестности воспроизведён при 80/120 знаках. При дискретном индексе k наблюдаемая частота определяется по модулю целого числа циклов:

\[
T_{r,m}=\left|\frac{m t_1\log r}{2\pi}
-\operatorname{nint}\!\left(\frac{m t_1\log r}{2\pi}\right)\right|^{-1}.
\]
''')
    q.append(table(['Отношение r','Множитель фазы m','Период, шагов'],
                   [[x['ratio'],x['phase_multiplier'],f"{float(x['sampled_period_steps']):.12f}"] for x in phase['rows']]))
    q.append(r'''
**[предположение]** Каждая из двух фазовых формул как модель реальных γ_k остаётся гипотезой. Получены восемь значений γ₀…γ₇; расстояние по индексу между первым и последним — семь шагов, меньше полного периода обеих тройных моделей. В этом раунде параметры модели не подгонялись и победитель моделей не объявлялся.

Файлы: `numerics/ratio3_summary.json`, поуровневые JSON в `numerics/ratio3/`, `phases/PHASE_PERIODS.json`, график `phases/gamma_grids.png` и его SVG.

## 4. Данные для подхода B: коэффициенты приращений

**[доказано]** При N=N_{k+1}=2N_k старый базис вкладывается в новый по чётным индексам. Поэтому из двух проекционных решений x^fine и x^coarse коэффициенты в базисе G_{i/N} имеют вид

\[
c_i=x^{\rm fine}_i-\mathbf1_{2\mid i}x^{\rm coarse}_{i/2},
\qquad
\langle1,w\rangle=\frac\pi4\sum_{i=1}^N c_i\frac iN.
\]

**[вычислено]** Сохранены все **12 240 коэффициентов** восьми приращений k=3…10. В JSON индекс позиции 0 соответствует математическому i=1. Все векторы точно восстановились из сохранённых fine/coarse строк в той же рабочей арифметике. Ниже приведены только описательные данные.

Под массой понимается сумма абсолютных коэффициентов ∑|c_i|. Базис не ортонормирован; эта масса не является разложением гильбертовой нормы. Координата q₅₀ — минимальное i/N, на котором накоплена половина ∑|c_i|.
''')
    q.append(table(['k','N fine','Доля c>0, %','Доля c<0, %','Масса i/N≤0.1, %','q₅₀','⟨1,w⟩'],
                   [[x['k'],x['N_fine'],f"{100*x['signs']['positive_fraction']:.4f}",
                     f"{100*x['signs']['negative_fraction']:.4f}",
                     f"{100*float(x['coordinate_bins'][0]['absolute_L1_fraction']):.4f}",
                     f"{float(x['absolute_mass_coordinate_quantiles']['0.5']):.8f}",
                     f"{float(x['checks']['b_dot_c']):.15f}"] for x in coeff]))
    q.append(r'''
**[вычислено]** Знаки подсчитаны с явно записанным порогом τ=max(10⁻¹²,10⁻¹⁰max|c_i|); коэффициентов с |c_i|≤τ в этих восьми векторах нет. Также сохранены raw-подсчёты без порога, положительная и отрицательная L1-масса, десять координатных корзин и квантили.

Независимо вычислены bᵀc, (π/4)∑c_i(i/N), Δη, cᵀGc, hᵀc и Δε. Максимальные расхождения:
''')
    checks=[('bᵀc − Δη','b_dot_c_minus_eta_drop'),
            ('(π/4)∑c_i(i/N) − bᵀc','weighted_sum_minus_b_dot_c'),
            ('cᵀGc − Δε','norm2_minus_epsilon_drop'),
            ('hᵀc − Δε','h_dot_c_minus_epsilon_drop'),
            ('Спаривание w со старым базисом','max_coarse_basis_orthogonality')]
    q.append(table(['Проверка','Максимум абсолютной разности'],
                   [[label,f"{max(abs(float(x['checks'][key])) for x in coeff):.6g}"] for label,key in checks]))
    q.append(r'''
**[вычислено]** Дополнительное 80-значное суммирование экспортированных коэффициентов даёт расхождение с записанным bᵀc не более 1.84·10⁻²⁰. Для первого приращения N24→48 полное прямое 120-значное решение отличается от основного в коэффициентах не более 2.55·10⁻¹⁵. Для больших векторов интервальные границы ошибок не построены.

Все коэффициенты: `numerics/coefficients/increment_k03.json` … `increment_k10.json`. Сводка: `numerics/coefficient_summary.json`. График координатных масс: `phases/coefficient_mass.png` и SVG. Аналитических выводов из знаковой структуры здесь не делается.

## 5. Завершённые хвосты прошлого раунда

**[вычислено]** Независимый пересчёт k=10…13 ранее завершён другой реализацией: FFT на группах единиц вместо исходных cot-сумм, другой расчёт смешанного вектора и отдельное решение систем. Максимальное расхождение δ/ε/η с каноническим high_k13_results.json — 3.048724·10⁻¹⁵, γ — 4.09712644·10⁻¹⁴. В текущем раунде четыре больших состояния вычислены снова для фактического теста двойника; отличие от предыдущего независимого расчёта не превышает 1.464·10⁻¹⁸. Последнее число — повторяемость одной независимой реализации, а не новый сертификат точных интегралов.

**[вычислено]** Пошаговый аудит UNIFORM_GRID_DISCRETIZATION.md завершён ранее: **78 пунктов — 50 «верен», 15 «ошибка», 13 «пробел»**. Полные записи, формулы исправлений и ссылки на первоисточники сохранены без изменения. Копии и SHA доступны в `carry_forward/RECEIPT.json`; исходный документ включён в `inputs/`.

В частности, аудит различает истинность нижней оценки и ошибки её предъявленного самостоятельного доказательства; фиксирует ошибочный путь B, пропущенные условия асимптотики и неверное направление нормировки оконного критерия. Эти выводы не заменяются новым утверждением о GRH. Полный разбор: `carry_forward/audit/UNIFORM_GRID_DISCRETIZATION_AUDIT.{md,json}`.

## 6. Формализация в Lean и аудит аксиом

### 6a. Прямой блочный шаг

**[доказано, Lean]** U⊆V — настоящие полные подпространства вещественного пространства со скалярным произведением, P_U,P_V — Mathlib orthogonalProjection. Для w=(P_V−P_U)v доказано

\[
\langle u,w\rangle=\langle u-P_Uu,w\rangle,
\qquad
|\langle u,w\rangle|^2\le(\delta_U-\delta_V)\|w\|^2.
\]

Следовательно, при w≠0 и |⟨u,w⟩|²≥cδ_U‖w‖² получается δ_V≤δ_U(1−c). Разрешён и отдельный случай c=0. Доказательство использует Коши–Буняковского, ортогональность и точную разность проекционных энергий; хвостовая лемма не импортируется.

**[доказано, Lean]** Условие о ненулевом w необходимо: при U=V={0}, u=1, w=0, c=1/2 сырая предпосылка равна 0≥0, но заключение 1≤1/2 неверно. Этот контрпример также проверен ядром.

### 6b. Непересекающиеся блоки и положительный предел

**[доказано, Lean]** Для K_j≤M_j≤K_{j+1} из блочных рекурсий и антитонности δ выводится точная конечная оценка

\[
\sum_{j=0}^{n}c_j\le\log\frac{\delta_{K_0}}{\delta_{M_n}}.
\]

Для бесконечной версии явно требуются c_j≥0 и фактическая сходимость δ_k→δ_∞>0. Тогда Lean доказывает Summable(c) и

\[
\sum_{j=0}^{\infty}c_j\le\log\frac{\delta_{K_0}}{\delta_\infty}.
\]

Антитонность проекционных остатков и нижняя граница δ_∞≤δ_k выводятся внутри итоговой теоремы. Непересечение входит как явная предпосылка M_j≤K_{j+1}. При δ_∞=0 конечная оценка остаётся отдельным утверждением с положительным конечным знаменателем; обычный total Real.log с делением на ноль не представляет +∞. В Lean отдельно проверено Real.log(1/0)=0, поэтому нулевой предел не спрятан в положительной версии.

Ключевые теоремы: `nested_projection_drop_of_target_star`, `block_sum_le_log_terminal`, `nested_projection_target_block_budget_of_positive_limit` в `lean_geometry/BlockProjectionGeometry.lean`.

### 6c. Конкретная арифметическая формула

**[доказано, Lean]** Характеры χ₄ и χ₃ заданы конкретными таблицами остатков modulo4 и modulo3. Их мультипликативность доказана конечным разбором; таблица χ₁₂=χ₄χ₃ проверена modulo12. Коэффициент a определён настоящей свёрткой Дирихле (μχ₄)*χ₁₂. Из мультипликативности доказано

\[
\operatorname{Squarefree}(d)\Longrightarrow
a(d)=\mu(d)\chi_4(d)\prod_{p\mid d}(1-\chi_3(p)).
\]

Это конкретная теорема, не предположение о мультипликативности искомого a. Дополнительно доказаны μ(25)=0, a(25)=2 и неравенство с произведением при d=25. Аналитическое представление через отношение L-функций, сходимость бесконечных рядов и перенос их через проектор не входят в эту арифметическую формализацию.

Ключевые теоремы: `arithmeticCoefficient_squarefree`, `arithmeticCoefficient_twentyFive`, `arithmeticCoefficient_twentyFive_ne_unrestricted_product` в `arithmetic/ArithmeticConvolution.lean`.

### Проверка формальных артефактов

**[вычислено: аудит]** Lean 4.19.0, закреплённый Mathlib `c44e0c8ee63ca166450922a373c7409c5d26b00b`. Проверены все **28 новых теорем**: **15 геометрических + 13 арифметических**, отдельно в Linux и Windows. Compile/audit exit0. У каждой декларации аудит показывает только `propext`, `Classical.choice`, `Quot.sound`; новых аксиом и незакрытых доказательств нет. Общая прежняя сборка проекта, аудит 42 старых теорем и пять старых численных контролей также повторно прошли на обеих платформах.

Новые исходники и Audit остаются в новом каталоге продолжения. Старые `lean/Audit.lean`, исходники, реестр тикетов и SOURCE-манифесты не менялись. Скрипты `lean_geometry/check_geometry.py` и `arithmetic/check_arithmetic.py` используют закреплённые зависимости основного проекта.

## Воспроизводимость, ресурсы и сохранность

**[вычислено]** Основные большие численные вычисления выполнены в Linux и переданы в проект на Windows. Полная Gram-матрица строится FFT-генератором, смешанные интегралы учитывают весь периодический хвост. Решение выполняется блочным Cholesky с двумя итерациями уточнения; исходный верхний треугольник матрицы сохраняется и проверяется по SHA. Четыре потока, последовательный запуск больших уровней. В этом раунде native-сбоев не было.
''')
    q.append(f"\n**[вычислено]** Сохранены {numeric['level_count']} уровня, {numeric['projection_vector_count']} проекционных вектора и {numeric['projection_coefficient_count']} их коэффициентов; отдельно — восемь приращений. Максимальная финальная невязка **{numeric['maximum_final_system_residual']:.6g}** относится к построенной float64-матрице. Зафиксированный пик RSS основного процесса — **{numeric['maximum_parent_RSS_GiB']:.3f} GiB**. Малые невязки не являются границами ошибок точных интегралов.\n")
    q.append(f"\n**[вычислено]** До начала работы зафиксированы отдельные baseline: 1526 ранее существовавших файлов локальной копии и {integrity['protected_files_checked']} файлов двух копий проекта на ПК. Итоговое сравнение не обнаружило изменённых или пропавших файлов. Оба исходных SHA-манифеста и `grh_proved=false` сохранены. Новый `DELIVERABLE_MANIFEST.json` относится только к этому раунду и не заменяет исходный манифест.\n")
    q.append(r'''
Папка на ПК: `C:\Users\Kharki\Desktop\GRH_Chi4_Research\continuation\2026-11-29_round2`.

Для повторения малых проверок и сборки нужны указанные в README зависимости. Приложенный `independent_kernels.so` — Linux ELF; на Windows он не является DLL. Для повторения больших вычислений подходит соответствующая Linux-среда; Lean-проверки повторены нативно на Windows. Исторический SHA-аудит использует предыдущие файлы проекта, которые на ПК сохранены.

Полные численные данные, код, Lean-исходники, журналы и свидетельства проверки входят в архив этого раунда. Конечные вычисления и абстрактные формальные леммы не объявляются доказательством арифметической нижней оценки (★) для бесконечной последовательности блоков.
''')
    (R/'ROUND2_REPORT_RU.md').write_text('\n\n'.join(q).strip()+'\n',encoding='utf-8')
    costs={(x['K'],x['M']):Fraction(int(x['c']['numerator']),int(x['c']['denominator'])) for x in blocks['block_values']}
    rows=[]
    for (K,M),value in sorted(costs.items()):
        total=sum((costs[k,k+1] for k in range(K,M)),Fraction(0))
        rows.append([K,M,f'{float(value):.15f}',f'{float(total):.15f}',f'{float(total-value):.15f}'])
    (R/'blocks/BLOCK_VALUES_ALL.md').write_text('# Все 91 блочных коэффициента\n\n**[вычислено]** Точная рациональная обработка исходных десятичных данных; ниже округлённый показ. `grh_proved=false`.\n\n'+table(['K','M','c(K,M)','Σγ по блоку','Σγ − c'],rows)+'\n',encoding='utf-8')
    status={'assertion_status':'вычислено','grh_proved':False,'date_local':'2026-11-29','timezone':'Asia/Almaty',
            'tasks':{'1':'COMPLETED; 28/28 binary64 matches after working-longdouble computation; raw LD differences retained',
                     '2':'COMPLETED; all91 blocks; exact DP and4096 partitions; unconstrained loss0',
                     '3':'COMPLETED; 9 ratio3 states and8 transitions; gamma8 requiresN59049',
                     '4':'COMPLETED;12240 increment coefficients; descriptive statistics only',
                     '5':'COMPLETED_PREVIOUS_ROUND; verified copies included',
                     '6':'COMPLETED;28 new Lean theorems; Linux andWindows; standard axiom audit'},
            'lean_theorems':{'geometry':len(gl['exported_theorems']),'arithmetic':al['theorem_count'],
                             'linux':'PASSED','windows':'PASSED'},
            'numerics':numeric,'integrity_pc':integrity['status'],
            'scope':'Finite diagnostics and exact conditional/arithmetical theorems; no GRH or Alpoge result used as an input.'}
    (R/'ROUND2_STATUS.json').write_text(json.dumps(status,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'report':'ROUND2_REPORT_RU.md','blocks':len(rows),'new_theorems':28,'all_tasks_complete':True}))

if __name__=='__main__':main()
