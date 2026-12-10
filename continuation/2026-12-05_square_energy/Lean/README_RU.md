# Проверка Lean 4

Требуется Lean 4.19.0. Версии всех пакетов зафиксированы в `lake-manifest.json`. Выполнить в каталоге с `lakefile.toml`.

```bash
lake exe cache get Mathlib/Algebra/BigOperators/Group/Finset/Sigma.lean Mathlib/Algebra/BigOperators/Ring/Finset.lean Mathlib/Algebra/Order/BigOperators/Ring/Finset.lean Mathlib/Data/Nat/Choose/Basic.lean Mathlib/Data/Real/Sqrt.lean Mathlib/Analysis/SpecialFunctions/Exponential.lean Mathlib/Analysis/SpecialFunctions/Exp.lean Mathlib/Tactic/LinearCombination.lean Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Linarith.lean Mathlib/Tactic/Ring.lean Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Positivity.lean
lake build
```

`Algebra.lean` доказывает обращение с внешним суммированием по делителям и точное тождество для коэффициентов двух степеней. `Recurrence.lean` доказывает относительную оценку для всех знаковых списков с константой 12 при `4 m² N / D² ≤ 1`. `EvenSigns.lean` доказывает нижнюю оценку `−(18 k N)^k` для чётной элементарной симметрической функции. `Energy.lean` доказывает неравенство Коши по слоям, тождество о встречных парах знаков и диагональную оценку для явно определённого гауссова ядра.

Протокол `build.log` получен сборкой в отдельной копии проекта без его предшествующих объектных файлов, с кэшем зависимостей. В конце модулей `#print axioms` выводит зависимости основных теорем. Для них используются стандартные `propext`, `Classical.choice`, `Quot.sound`.
