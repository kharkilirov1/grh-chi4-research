# Лагерр: квадратичный дефект положительности

**TARGET открыта.** Новый результат — строгий контроль конечного дефекта, а не доказательство GRH. Предыдущий исторический корпус и его хеши сохранены.

| Файл | Содержание |
|---|---|
| [THEOREM_RU.md](THEOREM_RU.md) | Проверенное разложение (19)–(27), численный бюджет и дополнительная граница (29), точный барьер мажоранты (30) |
| [PREVIOUS_ROUNDS_RU.md](PREVIOUS_ROUNDS_RU.md) | Промежуточные раунды после предыдущей публикации: глубокий хвост, высокие группы, положительная свёртка, гамма-моменты, переход Лагерра |
| [INPUT_TASK_RU.md](INPUT_TASK_RU.md) | Доступное исходное самодостаточное ТЗ (375 строк) |
| [NEXT_TASK_RU.md](NEXT_TASK_RU.md) | Неизменённый TARGET и совместный радиальный дефект; запреты на уже проверенные ложные переходы |
| [QuadraticDefect.lean](QuadraticDefect.lean) | 26 новых теорем в изолированном Lean-модуле |
| [check_constants.py](check_constants.py), [NUMERICAL_DIAGNOSTIC.json](NUMERICAL_DIAGNOSTIC.json) | Независимая диагностика при 55 и 75 десятичных знаках, без координат нулей |
| [REVIEW_STATUS.json](REVIEW_STATUS.json) | Явная область результата, открытые задачи и список деклараций |

## Область формализации

Проверяются конкретные комплексные веса на всей центрированной критической полосе (включая сектор 4/7 и нижнюю оценку 35/(52D)), алгебра Кэли, точное разложение пары на квадраты, отрицательное направление отдельной пары, глобальная квадратичная оценка фазовой ошибки через экспоненциальный ряд, конечная положительная мажоранта, строковая оценка матрицы и отдельные скалярные переходы. Формальные входы имеют явные типы; не используются sorry или дополнительные аксиомы.

- GRHChi4.defect_sector_numerator
- GRHChi4.defect_sector_lower
- GRHChi4.laguerre_weight_factor
- GRHChi4.probe_exp_small
- GRHChi4.probe_exp_strip_small
- GRHChi4.probe_weight_numerator_bounds
- GRHChi4.probe_weight_denominator_bounds
- GRHChi4.laguerre_weight_sector
- GRHChi4.cayley_normSq_formula
- GRHChi4.cayley_radial_log_bound
- GRHChi4.cayley_mirror_identity
- GRHChi4.laguerre_pair_square
- GRHChi4.laguerre_pair_negative
- GRHChi4.radial_phase_linear_jet
- GRHChi4.pair_lower_from_radial_bound
- GRHChi4.finite_unitary_moment_bound
- GRHChi4.finite_defect_budget
- GRHChi4.toeplitz_two_minor
- GRHChi4.exp_tail_term
- GRHChi4.real_exp_linear_remainder
- GRHChi4.complex_exp_linear_remainder
- GRHChi4.radial_phase_remainders
- GRHChi4.radial_phase_quadratic_bound
- GRHChi4.defect_row_sum_budget
- GRHChi4.sign_balance_from_positive_kernel
- GRHChi4.positive_radial_term_lower

Не формализованы полностью: теория нулей L, явная формула, интегральные и бесконечномерные спектральные переходы, производная соседнего дефекта (она доказана на бумаге), весь предыдущий анализ и самосопряжённый оператор. Никакая условная лемма не удостоверяет TARGET.

## Воспроизведение

Из корня: python scripts/verify_quadratic_defect.py --output verification/laguerre_defect_fresh (в закреплённом окружении Lean 4.19.0 / Mathlib v4.19.0, с mpmath из requirements-verification.txt). Проверяются хеши, #check, #print axioms и численная диагностика, не интерпретируемая как интервальный сертификат. Общий runner и все ранее удостоверенные Lean-исходники не меняются.

H=3000 — прежний сертификат проекта, не пересертифицирован в этом раунде. Положительная вспомогательная мера использует спектральные координаты и не является построенным оператором Гильберта — Пойи. Исходная Toeplitz-форма, TARGET Лагерра и старая полная совместная норма остаются открытыми. Литературный приоритет не исследован.
