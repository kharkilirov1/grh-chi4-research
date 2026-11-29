# Анатомия сокращённого доказательства Альпёге (grh-compact)

Nov 27, 2026 · @Kharki  
Редакция после разбора Б1–Б8 и В1–В7.

## Итог

Доказательство сопоставляет две оценки квадрата коволюма тета-подъёмов. Главный член `mainHeight` сокращается. Остаётся неравенство

$$
(\star)\qquad m\,\mathrm{rem}\le (\log b)^2\mathcal B,\qquad
\mathcal B=fa(\log b)^3.
$$

После выбора второй шкалы $x_1$ и деления на $m\asymp\sqrt{x}$ это даёт одностороннюю оценку ошибки суммы по простым. Критерий Ландау переводит её в отсутствие нулей справа от критической прямой.

- **Сверху (теоремы A, B):** принудительная локальная делимость, точный архимедов размер, достаточно много независимых коротких форм с контролируемым индексом.
- **Снизу (теорема C):** две знаковые оценки `HeightLe` для семейства взаимно обратных отношений квадратов объёмов. Формула произведения замыкает сравнение.
- **Два ядра нижней стороны:** (i) контроль знаменателей определителей спариваний специально отобранных tested forms, (ii) точное возвращение стоимости направления $\mathsf U$ через отношения значений Гекке. Первое сохраняет выигрыш второго, а не создаёт его.

**Главная поправка к раунду 14.** Нужен не глобальный знаменатель спектрального проектора на всех целых формах. Достаточно подобрать локальные подкрутки и ограничить определители спариваний после проекции на истинные подъёмы. Для каждого шага цепочки достаточен суммарный бюджет

$$
B_0=\frac{fa(\log b)^3}{mk}.
$$

При фиксированном $A$ оценка $O((\log N)^A)$ могла бы служить достаточным способом контроля при соответствующих масштабах, но не является требованием исходного доказательства.

### Статус источников и границы аудита

Основной источник — [фиксированный коммит 72fead102f663d5c7a407964a13dc0cf9d977207](https://github.com/lsernau/grh-lean/tree/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact), папка `src/New`. Дополнительный — [grh-condensed-summary.tex](https://github.com/nasqret/riemann-rev/blob/main/summary/grh-condensed-summary.tex) (ветка `main`, не отдельный зафиксированный коммит).

Ниже метки **[проверено по коду]** и **[из docstring]** обозначают статус сведений из предшествующего разбора агента, перенесённого в этот документ; **[выведено]** — математическую интерпретацию. При редактировании Markdown повторного независимого чтения Lean и запуска Lean не проводилось. Номера строк — навигационные указатели из предыдущего разбора. Формулы лемм, кроме явно выделенных Lean-фрагментов, являются математическим изложением интерфейсов, не дословными сигнатурами со всеми неявными аргументами.

Разобраны Б1–Б8 на уровне архитектуры. Не завершён аудит всех транзитивных зависимостей, всех 219 файлов, точного ограничения роста $m$, внутренних результатов Бесселевых систем и полной теории Breuil–Kisin. Это исследовательская карта, не самостоятельная сертификация доказательства GRH.

---

## Б1. Сквозная цепочка, аналитический финал и масштабы

**[проверено по коду]** [`Main.lean:106`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L106) `star_inequality`:

```lean
lemma star_inequality {P} {D : Data P} :
    D.m * D.remainder ≤ D.logB ^ 2 * D.budget
```

Вход — допустимые данные `D`; выход — логарифмическое неравенство (⋆). Далее `eventually_primeError_le_rpow → grh`.

### Ошибка суммы по простым

**[проверено по коду]** [`Endgame/PrimeError.lean:18-33`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/PrimeError.lean#L18-L33), `lambdaClass`, `lambdaSum`, `logDerivMean`, `primeError`. Для мнимого квадратичного $K$ и модуля $M$ используются

$$
\lambda_{K,M}(\nu)=\Lambda(\nu)(1-\chi_K(\nu))\mathbf1_{\nu\equiv1\bmod M},
$$

$$
R_M(x)=\sum_{\nu\le x}\lambda_{K,M}(\nu)(1/\nu-1/x)
-\frac{\log x}{\varphi(M)}-c_{K,M}.
$$

Это не непосредственно знакопеременная сумма с $\chi_4$. Константа задаётся средним логарифмических производных. Положительность коэффициентов $\lambda_{K,M}$ и выбор квадратичной подкрутки используются в аналитическом переходе к общей GRH.

Обозначим $T=\#\mathrm{tops}$, $H=\#\mathrm{thick}$. Лемма `remainder_eq` ([`Endgame/ShortAndEnough.lean:81-104`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L81-L104)) даёт точное тождество

$$
\mathrm{rem}=a\{H[R_{N_0}(x)-R_{N_0}(x_1)]+T R_1(x_1)\}.
$$

В [`Endgame/OneSidedCriterion.lean:65-91`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/OneSidedCriterion.lean#L65-L91) `IsPolar.exists_window_sub_mul_le` подбирает вторую шкалу: при достаточно большом $t$ и $X\in[0,e^t]$ существует $u\in[t,t^2]$ с $E(u)-XE'(u)\le e^{-t}$ (здесь $E,E'$ — две функции ошибки, штрих не означает дифференцирование). Используются моменты преобразования Лапласа с ядром $v^k e^{-3v}$, $k=\lceil t^2/9\rceil$.

В [`Main.lean:133-151`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L133-L151) `eventually_primeError_le_rpow` выбираются $t=10^6\log x$, $X=T/H$, $x_1=e^u$. Из (⋆):

$$
R_{N_0}(x)\le \frac{f(\log b)^5}{mH}+x^{-10^6}.
$$

Поскольку $f=\varphi(N_0)T$ и $H\ge T/\log b$, для фиксированного $N_0$:

$$
R_{N_0}(x)\ll_{N_0}\frac{(\log b)^6}{m}+x^{-10^6}.
$$

При $\log b=x^\varepsilon$, $m\ge\sqrt{x}$ финальная заявленная оценка — $R_{N_0}(x)\le x^{-1/2+8\varepsilon}$ для всех достаточно больших $x$.

`entireL_ne_zero_of_primeError_le` ([`Endgame/OneSidedCriterion.lean:23-31`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/OneSidedCriterion.lean#L23-L31)) использует `exists_entireL_quadTwist_ne_zero`, `isPolar_primeError`, `IsPolar.landau`: выбирается подкрутка, предотвращающая сокращение нужного полюса логарифмической производной, затем полюс исключается односторонней оценкой. Библиотечные входы — `Lib/Analytic/QuadraticTwist/ZeroFreeTwist` и `Lib/Analytic/Landau/PolarLandau`.

### Масштабы

| Параметр | Смысл | Величина |
| --- | --- | --- |
| $m$ | число подъёмов, выигрыш $1/m$ | $[\sqrt{x},2\sqrt{x}]$ |
| $r,k$ | ранги, $r+1=k+m$ | $r\in[x^5,3x^5]$ |
| $\log b$ | основной большой масштаб | $x^\varepsilon$ |
| $a$ | порядок джета в вершинах | $[xb,xb+N_1]$ |
| $x_1$ | второй масштаб | $\log x_1\in[t,t^2]$, $t=10^6\log x$ |
| $f$ | число бесконечных мест $E$ | $f=\varphi(N_0)T$ |
| $T$ | число tops | $[x^{11},x^{11}(\log b)^{1/5}]$ |
| $H$ | число thick | $H\ge T/\log b$ |
| $\mathcal B$ | общий бюджет | $fa(\log b)^3$ |
| $L$ | ошибка в верхней/нижней оценке | $(\log b)\mathcal B$ |
| $B_0$ | бюджет знаменателей на шаг | $\mathcal B/(mk)$ |

**[проверено по коду]** [`Data/AdmissibleData.lean:28-31`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/AdmissibleData.lean#L28-L31), `m_mem`, `m_pow`; [`Data/DataExist.lean:55-58`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/DataExist.lean#L55-L58), `exists_data`; `Data/Magnitudes.lean`. Число $m$ выбирается степенью двойки; с ним связаны $s=22(e+1)$, $m=2^{e+1}$, ранги, локальные коллизии и вспомогательные уровни.

**[выведено]** Показатель $1/2$ возникает именно из деления на $m$, а не из квадратного корня нормы. Первая лемма, которая перестала бы действовать при $m=x^{1/2+\eta}$, не установлена. Условие `m_mem` фиксирует масштаб, но само по себе не доказывает его оптимальность. Аналитический Б1 потенциально заменим специализированным критерием для $\chi_4$, если сохраняются нужный знак и контроль действительных нулей.

---

## Б2. Объекты и единицы измерения

**[проверено по коду]** [`Data/AdmissibleData.lean:57-138`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/AdmissibleData.lean#L57-L138), [`Columns/ColumnDefs.lean:63`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/ColumnDefs.lean#L63), [`Rows/RowVolume.lean:20-26`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/RowVolume.lean#L20-L26).

| Объект | Смысл |
| --- | --- |
| $K$ | мнимое квадратичное поле |
| $E=K(\zeta_{N_1})$ | поле коэффициентов и сопряжений; $N_1=3^c2^sN_0$ |
| `tops`, `thick` | места класса 1 по модулю $N_0$ и выделенное множество большого веса; thick не следует трактовать как дополнение tops |
| `Data` | совместные условия на уровни, веса, масштабы и ранги |
| `Column` | пространство форм на дефинитной унитарной группе |
| `rows` | пространство хороших каспидальных форм на индефинитной группе |
| $\Theta_\vartheta$ | композиция $m$ подъёмов с подкруткой |
| $\lambda_j(\vartheta)$ | квадрат объёма отдельного подъёма |
| $\mathfrak z(\vartheta)$ | квадрат объёма всей композиции |
| $d_R$ | `rowDim`, размерность пространства строк |

В `RowVolume.lean:26`:

```lean
noncomputable def Data.𝔷 ϑ :=
    ((D.Θ ϑ).normDet : ℂ) ^ 2
```

То есть $\mathfrak z(\vartheta)=\det(\Theta_\vartheta^*\Theta_\vartheta)$ при соответствующем спаривании. Не путать эту величину с квадратом коволюма конкретного семейства строк: последнее может не быть полным базисом.

### Функционалы

**[проверено по коду]** `AdmissibleData.lean:124–138`, [`Endgame/ShortAndEnough.lean:26-37`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L26-L37). В математической записи:

$$
w(\sigma)=\begin{cases}a/x,&\sigma\in\mathrm{thick},\\a/x_1,&\text{иначе},\end{cases}
$$

$$
\mathrm{Ask}(y,\sigma)=\sum_{\nu=1}^{a}\Lambda(\nu)(1-\chi_K(\nu))
\left(\frac y\nu-w(-\nu\sigma)\right)_+,
$$

$$
\mathrm{st}(j)=\log(j!)-j\log(\Omega/g),
$$

$$
\mathsf U=\mathrm{dirCost}=\sum_\sigma[\mathrm{st}(w_0(\sigma))-\mathrm{Ask}(w(\sigma),\sigma)],
\qquad h_{\rm main}=mk\mathsf U.
$$

Здесь $w_0$ — целочисленная версия веса для порядка джета. При работе с кодом различать номинальный и целочисленный вес.

$$
\mathrm{mainAsk}=a(\log a-1-\ell-\overline w),\quad
\ell=\mathrm{chowlaSelbergConst}(d),\quad
\overline w=f^{-1}\sum_\sigma\log w(\sigma),
$$

$$
\mathrm{rem}=\sum_{\tau\in\mathrm{tops}}[\mathrm{Ask}(a,\tau)-\mathrm{mainAsk}].
$$

Сумма по простым входит в высоту как запись локальных показателей делимости, а не как предположительно малая аналитическая ошибка: [`Columns/LocalStatement.lean:263-266`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/LocalStatement.lean#L263-L266), `exists_indexDvd_Bmu_divisible`, и [`Columns/SizeEstimates.lean:25-35`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/SizeEstimates.lean#L25-L35), `primeSum_eq_sum_localAsk`.

Тяжёлый вход: `Curve/ConjugateGenerator.lean:22–28`, `exists_isJetConjugate_generator`, использует `complex_multiplication_theta` для согласованности сопряжений и нормировок. **[выведено]** Один CM-элемент с большой делимостью не заменяет пространство независимых объектов с контролируемым размером и индексом во всех сопряжениях.

---

## Б3. Верхняя сторона: теоремы A и B

### A. Короткие формы

**[проверено по коду]** [`Endgame/ShortAndEnough.lean:125-132`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L125-L132), `Data.short_forms`.

Вход: допустимые данные, пространство интегральных столбцов и проектированные ряды Пуанкаре. Выход: рациональное $q>0$, операторы $B_s=q\,\mathrm{projectedPoincare}(s)$ и порождающее семейство интегральных столбцов с оценкой

$$
\|\Theta_1B_s\phi\|_\sigma^2\le \exp(h_{\rm main}-m\,\mathrm{rem}+L),
$$

где $L=\mathcal B\log b$. Для конечного набора переводов $T_{\rm tr}$ логарифмический индекс контролируется величиной $|T_{\rm tr}|\dim(\mathrm{Column})\mathcal B$.

Нормировка $q$ выбирается через локальные показатели

$$
v_p(q)=\left\lfloor\mathrm{allowedLoss}(p)-\mathbf1_{p\in\mathrm{nonsplitPrimes}}\mathrm{gain}(p)\right\rfloor.
$$

**[проверено по коду]** [`Columns/LocalStatement.lean:188-213`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/LocalStatement.lean#L188-L213), `weylNormSq_Bmu_le`: для столбца исходной логарифмической нормы $B$ используется оценка

$$
\log\|B_\mu\phi\|_\sigma^2\le B+\mathrm{heightPerRow}
+2\sum_p\mathrm{gain}(p)\log p+\mathcal B.
$$

Локальная делимость позволяет убрать член с `gain` рациональной нормировкой. Внутренние входы: `exists_chain_eq_sum`, `norm_jet_le_of_isAdmissibleComb`, `weylNormSq_restrictToY_le`, `card_stdClasses_le_exp`, `diagramWeight_le_by_index`.

### Где платит уровень

**[проверено по коду]** [`Columns/SizeEstimates.lean:18-19`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/SizeEstimates.lean#L18-L19), `heightPerRow`, [`Endgame/ShortAndEnough.lean:42-64`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L42-L64), `heightPerRow_le`:

$$
h_0=mk\mathsf U+m\sum_{\tau\in\mathrm{tops}}[\mathrm{st}(a)-\mathrm{Ask}(a,\tau)]-Ta\log N.
$$

Точный период и Стирлинг дают $\mathrm{st}(a)-\mathrm{mainAsk}\le a(\overline w+G)+1+\tfrac12\log a$, где $G=\log(g\,\mathrm{rd}_E/(2\pi))$. Уровень выбирается с нижней границей

$$
\log N\ge m(\overline w+G)-G-\tfrac{15}{2}\log b.
$$

Поэтому стоимость длинного направления, повторённого $m$ раз, поглощается отрицательным вкладом уровня. Это не последующая произвольная перенормировка: уровень задаёт само пространство и его интегральную структуру.

### B. Достаточно много форм

**[проверено по коду]** [`Endgame/ShortAndEnough.lean:159-164`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L159-L164), `Data.enough_forms`. Существует набор переводов с

$$
|T_{\rm tr}|\dim(\mathrm{Column})\le5d_R\log(1+b^2)
$$

и размерностью образов не ниже $(1-4/b^2)d_R$.

Вход — [`Filling/FillingTheorem.lean:18`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Filling/FillingTheorem.lean#L18), `ramifiedColumns_fill_rows`. Для подпространства $F$ доли $\varphi=\dim F/d_R$ находится перевод, прообраз $F$ при котором имеет размерность не более $((1+\varphi)/2+b^{-2})\dim(\mathrm{Column})$. Затем `exists_few_translates` реализует жадное заполнение.

**[из docstring]** Ряды Пуанкаре, оценки второго момента, Бесселевы системы (`RealPlace`, `DiscreteSeries`, `Filling`) и seesaw (`Seesaw/SeesawTheorem.lean`) дают количественную распределённость образов. Полный вывод всех этих оценок пока не прослежен.

### Объединение A и B

**[проверено по коду]** `Endgame/LongForms.lean`, `exists_family_covolumeSq_le`: существуют $n$ независимых строк с $n\ge(1-4/b^2)d_R$, для которых в используемых единицах

$$
V\le n(h_{\rm main}-m\,\mathrm{rem}+L),\qquad
\delta\le5d_R\log(1+b^2)\mathcal B.
$$

Здесь $V$ — логарифмическая верхняя граница квадрата коволюма их подъёмов, $\delta$ — индексный бюджет; это не сама величина $\mathfrak z$.

**[выведено]** Наши прежние результаты по формальной группе высоты 2 и периоду Чоулы–Сельберга моделируют два входа этой стороны. Они не воспроизводят автоматически теорему A для автоморфных пространств, теорему B и глобальный индекс. Поэтому прежнюю фразу «вся верхняя сторона уже воспроизведена» следует считать слишком сильной.

---

## Б4. Делимость: от CM-формальной группы к нечётным степеням

**[проверено по коду]** [`Curve/FormalParameter.lean:119-127`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Curve/FormalParameter.lean#L119-L127), `CMLattice.exists_formal_parameter`. На входе CM-решётка и локальное место. Выход — интегральный формальный параметр $S$ с соотношением типа

$$
S-S^{p^e}=X+\pi E,\qquad S(0)=0.
$$

Для нерасщеплённых $p\ge13$ тета-ряд после нормировки имеет форму $[\exp(\kappa\psi(X))V(X)](NX)$, где $V$ интегрален, $|N|_p=1$ и

$$
|\kappa|_p=p^{(1-\chi_K(p))/2-1/(p-1)}.
$$

При инертном $p$: $e=2$, $u_0=0$, $|u_1|_p=1$, $\psi=u_1S^{p+1}+u_2S^{p+p^2}+\pi R$. Здесь действует квадрат Фробениуса. `Curve/ThetaProducts.lean:26–35`, `coeff_sum_frob_ne_zero_iff`, и `Curve/DepthPairs.lean`, `exists_isFrobPacking`, переводят эту структуру в упаковку допустимых пар джетов.

### Локальная сумма и её вес

**[проверено по коду]** [`Curve/LiveSum.lean:17-25`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Curve/LiveSum.lean#L17-L25), `localAsk`, `forcedPart`, `gain`:

$$
A_p(y,\sigma)=\frac{1-\chi_K(p)}2
\sum_{\substack{e\ge1\\e\;\text{нечётно или }p=d}}
\left(\frac y{p^e}-w(-p^e\sigma)\right)_+.
$$

В расщеплённом случае множитель равен нулю; в инертном — единице, учитываются только нечётные степени; в разветвлённом — $1/2$, учитываются все степени. Точное арифметическое тождество:

$$
1-\chi_K(p^e)=\begin{cases}0,&\chi_K(p)=1,\\2\mathbf1_{e\text{ нечётно}},&\chi_K(p)=-1,\\1,&\chi_K(p)=0.\end{cases}
$$

`primeSum_eq_sum_localAsk` ([`Columns/SizeEstimates.lean:25-35`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/SizeEstimates.lean#L25-L35)) собирает показатели: $\mathrm{Ask}(y,\sigma)=2\sum_p A_p(y,\sigma)\log p$.

### Делимость и её цена

**[проверено по коду]** `Curve/LiveSum.lean:27–58`:

$$
F(p)=\sum_\sigma A_p(w(\sigma),\sigma),\qquad
\mathrm{gain}(p)=m\left(\sum_{\tau\in\mathrm{tops}}A_p(a,\tau)+kF(p)\right).
$$

Допустимые потери включают

$$
\mathrm{loss}(p)=fa(\log b)^2p^{-1}
\begin{cases}m,&p\equiv\pm1\pmod m,\\1,&\text{иначе}.
\end{cases}
$$

`IsServed`, `IsCollision`, `collisionSum` учитывают обслуженные направления и совпадения. `Columns/MarkedPrimeType.lean`, `markOperator`, строит нужные локальные операторы. [`Columns/LocalStatement.lean:237-266`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/LocalStatement.lean#L237-L266), `exists_indexDvd_Bmu_divisible`, получает делимость порядка `gain − allowedLoss` (с целочисленной поправкой) на интегральном подмодуле контролируемого индекса. [`Columns/SizeEstimates.lean:73-92`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/SizeEstimates.lean#L73-L92) суммирует потери.

**[из docstring]** Входы: CM-формальные группы, интегральность тета-дифференциальных произведений в духе Каца (`jet_theta_prod_integral`, `Lib/CM/FormalGroup/FormalHeight`). **[выведено]** Для собственной замены нужна не только локальная делимость одного объекта, но одновременно большая независимая система и малая стоимость потерянного индекса. Именно здесь доказанная локальная делимость, а не предположение о простых, создаёт `primeSum`.

---

## Б5. Нижняя сторона: теорема C и формула произведения

**[проверено по коду]** [`Endgame/LongForms.lean:57-65`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/LongForms.lean#L57-L65), `Data.integral_forms_long`. Выход (математическое изложение заключения):

$$
\boxed{d_R(h_{\rm main}-3L)\le V+2\delta.}
$$

Вход — независимое семейство строк из Б3 и верхние оценки его квадрата коволюма и индекса. Для каждого $\ell$-адического вложения $\iota$ выбирается подкрутка $\vartheta_\iota$, а не одна общая подкрутка для всех мест.

### Что такое `HeightLe`

**[проверено по коду]** [`Heights/Heights.lean:17-19`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/Heights.lean#L17-L19), `HeightLe`. Это знаковая оценка высоты семейства, а не обычная неотрицательная абсолютная высота единственного числа. Схематически имеется общий ненулевой нормировочный элемент $H_0$, архимедов бюджет $\alpha$ и локальные бюджеты $e_\ell$, такие что

$$
|\sigma H_0|\le e^\alpha,\qquad |\iota(H_0y_\iota)|_\ell\le e^{e_\ell},\qquad
\alpha+\sum_\ell e_\ell\le c.
$$

В Lean последний контроль оформлен через конечные суммы. Правая сторона `HeightLe c y` может быть отрицательной. Для единицы отрицательный бюджет невозможен по формуле произведения.

### Две оценки одной величины

Положим $z_\iota=\mathfrak z(\vartheta_\iota)/\mathfrak z(1)$.

1. **[проверено по коду]** [`Endgame/LongForms.lean:34-53`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/LongForms.lean#L34-L53), `heightLe_volume_rows`:

   $$\operatorname{HeightLe}(V+2\delta+d_Rb,z).$$

   `Exchange/CrudeRows.lean`, `crude_rows`, дополняет недостающие $\le4d_R/b^2$ строки более дорогими интегральными формами. [`Heights/OneDeterminant.lean:118-138`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/OneDeterminant.lean#L118-L138), `one_determinant`, переводит оценки полного базиса, индексов и спаривания в высоту отношения объёмов.

2. **[проверено по коду]** [`Rows/RowVolume.lean:32-53`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/RowVolume.lean#L32-L53), `volume_iota_eq_prod_liftVolume`, разлагает объём композиции в произведение объёмов отдельных подъёмов с нормировочным множителем. [`Rows/LiftVolumeHeight.lean:92-116`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/LiftVolumeHeight.lean#L92-L116), `heightLe_liftVolume_ratio`, даёт на шаге $j$

   $$\operatorname{HeightLe}\left(d_Rk((\log b)B_0-\mathsf U),\frac{\lambda_j(1)}{\lambda_j(\vartheta_\iota)}\right).$$

   После умножения по $j$ и учёта множителей: [`Endgame/LongForms.lean:16-29`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/LongForms.lean#L16-L29), `heightLe_volume_ratio_sq`,

   $$\operatorname{HeightLe}(2d_R(2L-h_{\rm main}),z^{-2}).$$

3. В `integral_forms_long` перемножаются $z^2$ и $z^{-2}$. [`Heights/Heights.lean:54`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/Heights.lean#L54), `HeightLe.nonneg`:

   ```lean
   lemma HeightLe.nonneg (h : HeightLe c 1) : 0 ≤ c
   ```

   Получаем

   $$0\le V+2\delta+d_Rb+2d_RL-d_Rh_{\rm main}.$$

   Так как $b\le L$, следует теорема C.

**[выведено]** Тождество $z^2z^{-2}=1$ не создаёт выигрыша. Содержательная часть — независимость и точность обеих оценок. `rfl` при перестановке множителей $mk\mathsf U=h_{\rm main}$ не заменяет их доказательства.

---

## Б6. Ядро: от когомологических длин к сжатому определителю

### Б6.1. Какой знаменатель действительно нужен

**[проверено по коду]** [`Selmer/FitTwists.lean:31-45`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwists.lean#L31-L45), `AuxPair.IsTested`, `DenominatorLe`.

Пусть $Z$ — пространство истинных подъёмов, $e_0$ — идемпотент локальных меток в групповой алгебре, $H_w(X_w)$ — оператор тестового значения многочлена Гекке. Опасные компоненты при допустимом расщеплённом месте $w$ имеют вид

$$
I_w=\operatorname{im}e_0\cap\ker H_w(X_w)\cap Z^\perp.
$$

Это и есть «non-lifts resembling lifts»: формы вне истинных подъёмов, но с допустимыми локальными метками и тестовым условием Гекке. Tested form ортогональна каждому соответствующему $I_w$. В самом `AuxPair.IsTested` аргумент подпространства общий; для знаменателя используется $Z^\perp$.

Для $s_Z=\dim Z$ и двух интегральных семейств $y_a,y'_b$, второе из которых tested, требуется

$$
\boxed{\left|\iota\det(\langle y_a,\operatorname{pr}_Z y'_b\rangle)\right|_\ell
\le\exp(s_Zr\beta_\ell).}\tag{D}
$$

Первое семейство удовлетворяет интегральности по всем соответствующим вложениям над $\ell$, второе — при рассматриваемом $\iota$. $\beta_\ell$ уже логарифмическая величина; не следует брать её логарифм повторно.

| Прежняя постановка раунда 14 | Фактический интерфейс |
| --- | --- |
| весь проектор на целой решётке | определитель специального спаривания |
| произвольные входные векторы | интегральные tested families |
| одна собственная прямая | пространство настоящих подъёмов |
| фиксированный неподкрученный подъём | разрешён выбор подкрутки для каждого вложения |
| один общий знаменатель | суммируемые локальные логарифмические бюджеты |

**[выведено]** Ограничение полного проектора может быть достаточным, но не необходимым условием (D). Отсюда следует, что отрицательные результаты для общего проектора не исключают специальную оценку.

### Б6.2. Мост к объёму: сжатый оператор Грама

**[проверено по коду]** [`Rows/LiftVolumeHeight.lean:22-31`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/LiftVolumeHeight.lean#L22-L31), `compressedGramOp`, `det_compressedGramOp`.

Для подъёма $u$, $Z=\operatorname{im}u$, оператора сравнения $g$ и нормировочного `smallHookNumber` $\kappa$:

$$
C=\kappa\operatorname{pr}_Zgg^*|_Z,\qquad
\operatorname{normDet}(u)^2\det C
=\kappa^{\dim Z}\operatorname{normDet}(g^*u)^2.
$$

[`Rows/ComparisonForms.lean:185-212`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/ComparisonForms.lean#L185-L212), `exists_comparison_forms`, строит сюръективное $A:\mathrm{Tables}\to\mathrm{goodForms}$, $g_\vartheta:\mathrm{Tables}\to\mathrm{FormV}_\vartheta$ и ненулевой $\gamma_\vartheta$ с $u_\vartheta^*g_\vartheta=\gamma_\vartheta A$. Нужные образы $g_\vartheta A^*y$ являются tested forms; контролируются интегральность и архимедова норма $g_1$.

Из (D) в [`Rows/LiftVolumeHeight.lean:39-62`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/LiftVolumeHeight.lean#L39-L62), `norm_det_compressedGramOp_padic_le`, получается

$$
|\iota\det C_\vartheta|_\ell\le \exp(d_Rr\beta_\ell).
$$

Архимедов определитель ограничивается отдельно: `norm_det_compressedGramOp_arch_le` (строки 67–86). Математическая схема отношения объёмов (с нормированными множителями $\Gamma$):

$$
\frac{\lambda_j(1)}{\lambda_j(\vartheta)}=
\frac{\det C_\vartheta}{\det C_1}\left(\frac{\Gamma(1)}{\Gamma(\vartheta)}\right)^{d_R}.
$$

[`Rows/HeckeValueHeight.lean:209-224`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/HeckeValueHeight.lean#L209-L224), `heightLe_inv_heckeValueProd_div`, даёт

$$
\operatorname{HeightLe}\left(10mx^{999}+k(6B_0-\mathsf U),
\frac{\Gamma(1)}{\Gamma(\vartheta)}\right).
$$

**[выведено]** Конгруэнционный контроль нужен для первой части. Главный отрицательный член $-k\mathsf U$ создаётся второй частью. Нельзя заменять вторую оценку простым утверждением о малом знаменателе.

### Б6.3. Выбор подкруток и длины Зельмера

**[проверено по коду]** [`Selmer/TwistForRows.lean:11-16`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TwistForRows.lean#L11-L16), `exists_mFoldTwist_selmerLengthLe`. Для конечного набора представлений строк и заданной глубины $M$ выбирается подкрутка $\tau$; её первые $m$ степеней одновременно удовлетворяют `SelmerLengthLe`. В изложении бюджетов из разбора:

$$
\operatorname{length}\mathrm{Sel}_M(R_i\otimes\psi_j)
\le(10f\operatorname{rank}R_i+1)\mathrm{cr}_\ell.
$$

Дополнительно обратные разветвлённые факторы имеют локальную оценку $\exp(9\mathrm{cr}_\ell\log\ell)$.

[`Selmer/TwistTheorem.lean:25-30`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TwistTheorem.lean#L25-L30), `exists_isPencil`, выбирает вспомогательные места и линейные ограничения для коциклов на инерции и Фробениусе (схема $c(\tau_v)=\lambda_v c(\operatorname{Frob}_v)$). Это управляемое уменьшение длин, а не универсальная малая длина Зельмера неподкрученной формы.

### Б6.4. Кристаллические классы и Кисин

**[из docstring]** [`Lift/ExponentTheorems.lean:3-22`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Lift/ExponentTheorems.lean#L3-L22). Количественно контролируются: (i) множитель, обеспечивающий ортогональность классов Блоха–Като к классам конгруэнтных двойственных решёток при cup-произведении, (ii) длина дефекта этой ортогональности через веса Ходжа–Тейта и ширины окон. Важна равномерность относительно разветвления кольца коэффициентов. Библиотечный вход — `Lib/PadicHodge/Crystalline/GoodCriterion`.

**[выведено]** Одна оценка размерности пространства автоморфных форм здесь недостаточна: необходимо контролировать интегральные длины коциклов и переходы между конгруэнтными представлениями. Полный аудит доказательств Breuil–Kisin не завершён.

### Б6.5. Элемент Рибе: как когомология становится оператором Гекке

**[проверено по коду]**

| Файл и лемма | Вход | Выход |
| --- | --- | --- |
| [`Selmer/RibetCramer.lean:34-40`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetCramer.lean#L34-L40), `exists_ribet_element_cramer` | семейство представлений групповой алгебры, следовой идеал $\mathcal J$, блочное матричное соотношение | элемент $f$ с $f\beta_{\rm Ribet}\in\mathcal J$, значение через определитель и след |
| [`Selmer/RibetFirstOrder.lean:68-96`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetFirstOrder.lean#L68-L96), `IsRibetElement`, `ribet_first_order` | блочная структура, локальные бюджеты | исчезновение младших коэффициентов, ненулевой полный коэффициент $c$, оценка $v_\ell(c)$ |
| [`Selmer/RibetElement.lean:111-122`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetElement.lean#L111-L122), `ribet_columns` | `IsLabelledColumn`, большой блок строки и циклотомические блоки | элемент Рибе с $v_\ell(A_{\rm aut}^3c)\le r\,\mathrm{rowBudget}(D,\ell)$ |
| [`Patching/OnePrimeTie.lean:177-188`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Patching/OnePrimeTie.lean#L177-L188), `BaseLevel.exists_diagOp_mem_ellIntegralForms` | элемент Рибе на вспомогательном уровне | интегральный диагональный оператор Гекке с контролируемой оценкой собственного значения |
| [`Selmer/DenominatorBound.lean:41-46`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/DenominatorBound.lean#L41-L46), `denominatorLe_rowBudget` | `SelmerLengthLe` на глубине $M=\lfloor r\,\mathrm{rowBudget}(D,\ell)\rfloor+1$, локальные метки, подъёмы | `DenominatorLe` с бюджетом $\mathrm{rowBudget}(D,\ell)\log\ell$ |

В `IsRibetElement` коэффициент при полном мономе $\prod_{j\in J}X_j$ равен $c$, соответствующие коэффициенты при собственных делителях исчезают, а $\beta_{\rm Ribet}$ обращается в нуль на истинных подъёмах. Структура представления имеет вид большого блока $\psi R$ и последовательности циклотомических характеров (с точными скрутками согласно `IsLabelledColumn`).

`DenominatorBound.lean:137–156` использует tested condition: оставшиеся похожие не-подъёмы относятся к ядрам тестовых операторов, ортогональным tested-вектору. Поэтому не нужно отделять все нежелательные компоненты хорошим универсальным проектором.

**[выведено]** Крамер в доказательстве не запрещён. Он применяется к малым структурным блокам, а не к матрице полного автоморфного пространства. Описание Б6 как простого применения равенства $R=\mathbb T$ неточно: прослеженная цепочка использует специальный элемент Рибе, следовые идеалы и вспомогательные уровни. Наличие теорем типа $R=\mathbb T$ в иных транзитивных зависимостях отдельно не проверено.

### Б6.6. Чётные классы (Вандивер) и глобальный бюджет

**[проверено по коду]** [`Selmer/RibetElement.lean:31-32`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetElement.lean#L31-L32), `rowBudget`:

$$
\mathrm{rowBudget}(D,\ell)=h_2^{27}(\mathrm{cr}_\ell+v_\ell(X))+4f\,\mathrm{loss}_\ell.
$$

[`Lib/Cyclotomic/OddSha/OddShaBound.lean:62-65`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Cyclotomic/OddSha/OddShaBound.lean#L62-L65), `exists_length_shaOdd_le`, предоставляет глобальный целый мажорант $X$ нечётной части скрученной группы Шафаревича. В записи предыдущего разбора: $X\le2^{4(N+t+3)^{27}}h_E$ и $\operatorname{length}\Sha_{\rm odd}\le v_{\mathcal O}(X)$, в диапазоне скруток и коэффициентов из сигнатуры леммы. Здесь $N,t$ — локальные параметры этой библиотечной теоремы, их нельзя автоматически отождествлять с автоморфным уровнем $N$.

[`Selmer/TrianglePrimes.lean:19-25`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TrianglePrimes.lean#L19-L25), `exists_isPrimeTriangle`, строит треугольную систему вспомогательных простых Тейлора–Уайлса для произвольной глубины. [`Selmer/TateTwistSteps.lean:25-57`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TateTwistSteps.lean#L25-L57), `hasTriangleCost_tateTwist`, получает бюджет из кристаллических дефектов и нечётной части, используя треугольные отношения и комплексное сопряжение.

**[выведено]** «Even classes cost nothing» не означает, что чётная часть равна нулю или доказана гипотеза Вандивера. Она не входит отдельным неконтролируемым членом в конечный бюджет: её вклад обрабатывается вспомогательными условиями.

**[проверено по коду]** [`Selmer/FitTwistsExist.lean:29-62`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwistsExist.lean#L29-L62), `exists_isFitFamily`, выбирает подкрутки, кладёт $\beta_\ell=\mathrm{rowBudget}(D,\ell)\log\ell$ и суммирует потери. Глобальная факторизация даёт $\sum_{\ell\in T'}v_\ell(X)\log\ell\le\log X$ для конечного множества простых $T'$. После остальных оценок:

$$
\sum_{\ell\in T'}\beta_\ell\le B_0,\qquad
\sum_{\ell\in T'}9\mathrm{cr}_\ell\log\ell\le x^{999}.
$$

### Б6.7. Формула масс и ранги 3–4: почему раунд 14 не закрывает ядро

**[проверено по коду]** [`Selmer/RankOneDenominator.lean:36-46`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RankOneDenominator.lean#L36-L46), `DenominatorLe.rank_one_bound`, выводит оценку спаривания для одномерного подъёма из $U(1)$ после усреднения по классам, но `DenominatorLe` уже присутствует среди входов. Одномерный источник не гарантирует простого интегрального положения тета-образа в другом пространстве.

**[выведено]** В раунде 14 для примитивной целой функции $f$ на дефинитном роде с весами $w_i=C/|\operatorname{Aut}(L_i)|$, $C=\operatorname{lcm}_i|\operatorname{Aut}(L_i)|$, получена точная элементарная формула

$$
D_f=\frac{\sum_iw_if_i^2}{\gcd_i(w_if_i)}.
$$

Предыдущий вычислительный отчёт давал знаменатели $8,8$ в роде ранга 3 и $40,56,35$ в роде ранга 4. Это исторические результаты раунда 14, не новый прогон в этой редакции. В двумерном роде равенство знаменателей вынуждено $e_C=I-e_E$; в ранге 4 отдельные каспидальные знаменатели уже не определяются массовым знаменателем. Такие модели не проверяют tested condition (D) и не являются контрпримером к `IsFitFamily`.

Для тета-нормированной функции $\theta=c_\theta f$ формула нормы оставляет член $-2\log|c_\theta|$ в логарифме знаменателя. Поэтому точная формула Рэллиса не решает автоматически проблему интегральной нормировки. Можно искать малую интегральную порождающую систему вместо вычисления канонических периодов, но это пока не даёт (D) для реальной цепочки.

### Б6.8. Минимальная лемма X — интерфейс замены

**[проверено по коду]** [`Selmer/FitTwists.lean:217-230`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwists.lean#L217-L230), `Data.IsFitFamily`; [`Selmer/FitTwistsExist.lean:20-33`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwistsExist.lean#L20-L33), `exists_isFitFamily`.

```lean
∃ θ, D.IsFitFamily θ
```

**[выведено]** Для любых допустимых данных $D$ достаточно построить семейство подкруток $\vartheta_\iota$ со следующими свойствами (математическая запись интерфейса, точные типы и дополнительные условия — в Lean):

- **X1.** Уровень $\vartheta_\iota$ взаимно прост с соответствующим $\ell$; соблюдены условия допустимых подкруток.
- **X2.** Для каждого $1\le j\le m$ существуют локальные бюджеты $\beta_{j,\ell}$, общие для соответствующих вложений над $\ell$, с $\sum_{\ell\in T'}\beta_{j,\ell}\le B_0$ для каждого конечного $T'$. Пространство $Z_j=\operatorname{im}(\mathrm{goodLift}(\vartheta_\iota^j,j))$ удовлетворяет (D) для интегральных tested families.
- **X3.** Аналогичные условия `DenominatorLe` действуют для предусмотренных одномерных подъёмов `Pair.IsRankOne`, с требуемым общим бюджетом.
- **X4.** Для разветвлённых пар обратные отношения локальных значений Гекке удовлетворяют $\operatorname{HeightLe}(x^{999},\rho_p(\vartheta_\iota^j)^{-1})$.

Доказательство X заменяет получение `exists_isFitFamily`, сохраняя остальную цепочку доказательства при неизменных остальных леммах. Это достаточный интерфейс, не доказательство необходимости Зельмера для любого альтернативного метода.

**Масштаб.** При $a\asymp xb$, $m\asymp\sqrt{x}$, $k\asymp x^5$:

$$
B_0\asymp fb\,x^{-9/2}(\log b)^3.
$$

Это существенно больше прежней полилогарифмической цели. Однако данный бюджет относится к специальному нормированному определителю; нельзя без проверки переносить его на любой индекс или знаменатель.

---

## Б7. Что сокращается и где

**[из docstring]** [`Main.lean:67-75`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L67-L75), «What cancels, and where». **[проверено по коду]** Следующие четыре сокращения относятся к разным уровням доказательства.

| Что | Первая сторона | Вторая сторона | Место замыкания |
| --- | --- | --- | --- |
| $mk\mathsf U$ | `short_forms`, $V\le n(h_{\rm main}-m\,\mathrm{rem}+L)$ | `integral_forms_long`, $V+2\delta\ge d_R(h_{\rm main}-3L)$ | [`Main.lean:117-130`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L117-L130), `star_inequality` |
| $\ell$ (Чоула–Сельберг) | $\mathrm{st}(a)=\log(a!)-a\log(\Omega/g)$ | $\mathrm{mainAsk}=a(\log a-1-\ell-\bar w)$ | [`Endgame/ShortAndEnough.lean:45-52`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L45-L52), `heightPerRow_le` |
| $ma(\bar w+G)$ | избыток стоимости длинной строки | отрицательный вклад $-a\log N$ на tops | [`Endgame/ShortAndEnough.lean:54-64`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L54-L64) |
| главные члены сумм по простым | точная сумма `Ask(a,τ)` | $T\mathrm{mainAsk}$ | [`Endgame/ShortAndEnough.lean:89-104`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean#L89-L104), `remainder_eq` |

Для периода используется точное равенство в соответствующей нормировке $-\log\Omega+\ell=\log(\mathrm{rd}_E/(2\pi))$. Ошибка порядка единицы здесь умножилась бы на $ma$.

Главный член суммы по простым равен

$$
a\left[\frac H{\varphi(N_0)}(\log x-\log x_1)+T(\log x_1-1-\ell)\right].
$$

Он сокращается с $T\mathrm{mainAsk}$, оставляя точное выражение `remainder_eq` из Б1. В `star_inequality` после поправки на недостающую размерность получается промежуточная оценка

$$
m\,\mathrm{rem}\le4L+4x^{99}+10\log(1+b^2)\mathcal B,
$$

затем (⋆). Это и есть точка, где знак остатка становится количественным следствием независимых верхней и нижней сторон.

---

## Б8. Аналог над функциональным полем

**[из docstring]** [`Main.lean:3-17`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L3-L17) связывает конструкцию с подходом Вейля и Бомбьери, *Counting points on curves over finite fields* (1973). Формальной эквивалентности методов в прочитанном коде не установлено.

**[выведено]** У Степанова–Бомбьери вспомогательная ненулевая функция имеет контролируемую степень полюсов и принудительные нули заданной кратности в рациональных точках. Схематически:

$$
t\,\#C(\mathbb F_q)\le\deg\operatorname{div}_0(F)=\deg\operatorname{div}_\infty(F)\le B.
$$

| Блок Альпёге | Концептуальное соответствие |
| --- | --- |
| Б1 | переход от подсчёта точек к нулям дзета-функции |
| Б2 | пространства функций ограниченного дивизора полюсов |
| Б3 | вспомогательные функции и число свободных коэффициентов (Риман–Рох) |
| Б4 | принудительная кратность нулей, производные, Фробениус |
| Б5 | нулевая степень главного дивизора |
| Б6 | контроль потерь выделения нужного подпространства; прямой аналог не найден |
| Б7 | компенсация главных степеней и оптимизация параметров |

Над конечным полем геометрический Фробениус действует на самих функциях. В характеристике ноль необходимо согласовывать множество локальных интегральных структур. Это объясняет структурную роль подкруток и конгруэнций, но не доказывает перенос селмеровского блока в метод Бомбьери–Степанова.

---

## В1. Схема всего доказательства

```mermaid
flowchart TD
    A[1. exists_data: допустимые данные] --> B[2. Локальная делимость gain p]
    B --> C[3. short_forms: размер и индекс]
    C --> D[4. enough_forms: почти полный базис]
    D --> E[5. Верхний бюджет коволюма V]
    A --> F[6. exists_isFitFamily: подкрутки и знаменатели]
    F --> G[7. Отношения объёмов и возврат dirCost]
    E --> H[8. integral_forms_long: формула произведения]
    G --> H
    H --> I[9. star_inequality: сокращение mainHeight]
    I --> J[10. Выбор x1, деление на m, Ландау, GRH]
```

**[выведено]** Граф — компактное представление Б1–Б7, а не полный граф импортов Lean.

## В2. Где нетавтологичная сила

| Содержательный вход | Что он даёт | Источник |
| --- | --- | --- |
| Принудительная делимость | независимое появление веса по простым | `Columns/LocalStatement.lean`, `exists_indexDvd_Bmu_divisible` |
| Точный архимедов размер | главный член с верной константой периода | `ShortAndEnough.lean`, `heightPerRow_le` |
| Почти полная независимость | много коротких объектов малого индекса | `FillingTheorem.lean`, `ramifiedColumns_fill_rows` |
| Малые конгруэнционные потери | сохранение выигрыша при проекции | `FitTwistsExist.lean`, `exists_isFitFamily` |
| Возвращение стоимости направления | отрицательный главный член $-k\mathsf U$ | `HeckeValueHeight.lean`, `heightLe_inv_heckeValueProd_div` |

Формула произведения `HeightLe.nonneg` замыкает эти входы. Она не является самостоятельной оценкой распределения простых. **[выведено]** Замена знака или введение пары взаимно обратных величин без независимых количественных оценок снова приведёт к тавтологии.

## В3. Где показатель 1/2 и почему не лучше

[`Data/AdmissibleData.lean:28-31`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/AdmissibleData.lean#L28-L31) `m_mem` задаёт $m\asymp\sqrt{x}$. [`Main.lean:145-151`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L145-L151) делит бюджет на $maH$, после чего $R_{N_0}(x)\ll(\log b)^6/m$. Формализованная граница — $x^{-1/2+8\varepsilon}$.

**[выведено]** Первая количественная лемма, запрещающая больший $m$, остаётся открытым вопросом настоящего аудита; оптимальность масштаба не доказана. Нужен аудит зависимости локальных коллизий, циклотомических уровней, рангов и бюджета от изменения $m$.

## В4. Минимальное ядро

**Уровень X:** доказать `∃ θ, D.IsFitFamily θ` с X1–X4 из Б6.8. Это заменяет селмеровский механизм, а не весь нижний аргумент.

**Уровень Y [выведено]:** напрямую доказать для подходящего семейства подкруток

$$
\operatorname{HeightLe}\left(d_Rk((\log b)B_0-\mathsf U),
\lambda_j(1)/\lambda_j(\vartheta_\iota)\right),\qquad 1\le j\le m,
$$

сохранив требуемые условия для множителей композиции. Интерфейс — `Rows/LiftVolumeHeight.lean`, `heightLe_liftVolume_ratio`. Тогда `heightLe_volume_ratio_sq → integral_forms_long → star_inequality → grh` остаётся действующим при сохранении всех остальных гипотез. Y заменяет и конгруэнционный контроль, и механизм отношений значений Гекке.

## В5. Тяжёлые входы и самодостаточные участки

| Инструмент | Файлы | Роль |
| --- | --- | --- |
| Комплексное умножение | `Curve/ConjugateGenerator.lean` | сопряжения и нормировки |
| Формальная группа, интегральность Каца | `Curve/FormalParameter.lean`, `ThetaProducts.lean` | делимость джетов |
| Зигель–Вейль, seesaw | `Seesaw/SeesawTheorem.lean`, `SiegelWeil/*` | связь двух конструкций |
| Формула Рэллиса и отношения подъёмов | `Rows/RowVolume.lean`, `Rows/HeckeValueHeight.lean` | точный размер и возврат стоимости |
| Бесселевы системы, Пуанкаре | `Filling/FillingTheorem.lean`, `RealPlace/*`, `DiscreteSeries/*` | заполнение пространства |
| Представления Галуа и следы | `GaloisRep/*`, `Trace/*`, `Selmer/RowsExist.lean` | структура представлений |
| Кисин, кристаллические условия | `Lift/ExponentTheorems.lean` | локальный интегральный дефект |
| Рибе, вспомогательные простые | `Selmer/RibetFirstOrder.lean`, `TrianglePrimes.lean`, `Patching/OnePrimeTie.lean` | конгруэнционный оператор |
| Нечётная Ша | `Lib/Cyclotomic/OddSha/OddShaBound.lean` | глобально суммируемый бюджет |
| Формула произведения | `Heights/Heights.lean` | знак бюджета единицы |
| Ландау и квадратичная подкрутка | `Endgame/OneSidedCriterion.lean` | отсутствие полюсов/нулей |

**[выведено]** После предоставления входов самодостаточны локальное суммирование `localAsk`, матричная часть `RibetCramer`, сжатый определитель, арифметика высот, заключительное сокращение. Таблица показывает назначение теории, но не является полным транзитивным аудитом аксиом и библиотечных зависимостей.

## В6. Где искать собственный эквивалент

Три приоритета, а не доказанные новые механизмы.

### 1. Прямой контроль сжатого определителя вместо универсального проектора

**[выведено]** Заменить `DenominatorBound.lean → norm_det_compressedGramOp_padic_le`. Использовать специальный оператор сравнения $g_\vartheta$ и tested forms, чтобы получить

$$
|\iota\det(\kappa\operatorname{pr}_{Z_\vartheta}g_\vartheta g_\vartheta^*|_{Z_\vartheta})|_\ell
\le e^{d_Rr\beta_\ell},\qquad\sum_\ell\beta_\ell\le B_0.
$$

Это наиболее узкая цель. Если заменяется только основной определитель, отдельно остаются одномерные оценки и разветвлённые факторы из X3–X4.

### 2. Заполнение пространства через вспомогательные объекты

**[выведено]** Заменить `FillingTheorem.lean → enough_forms` построением большого пространства целых объектов с

$$
n\ge(1-4/b^2)d_R,\qquad\delta\le5d_R\log(1+b^2)\mathcal B.
$$

Это естественный интерфейс для аналогии со Степановым–Бомбьери. Просто один короткий ненулевой объект или размерность без индексной оценки недостаточны.

### 3. Непосредственный возврат стоимости направления

**[выведено]** Заменить `Rows/HeckeValueHeight.lean`, `heightLe_inv_heckeValueProd_div`, либо целиком уровень Y из В4. Нужно получить отрицательный главный член $-k\mathsf U$ с допустимым бюджетом, а не только малый знаменатель.

Если собственный объект даст обе независимые высотные оценки с правильными коэффициентами, возможно изменение всей архитектуры Б6. Пока такого объекта не построено.

### Что упускали прошлые ТЗ

- Раунды 11–11c: делимость одного CM-объекта не даёт большой независимой системы, необходимой в Б3–Б4.
- Раунды 12–13: квадрат нормы даёт формальную положительность, но не обе независимые количественные оценки требуемого размера. Это ограничение исследованных схем, не универсальная теорема против всех применений Коши–Буняковского.
- Раунд 14: общий знаменатель проектора и массовая модель не учитывали tested forms и свободу выбора подкрутки.
- Старое требование полилогарифмического знаменателя не совпадает с реальным бюджетом $B_0$. Нужна согласованность единиц: локальный логарифмический бюджет, множители $d_Rr$, сумма по простым и повторение по $m$ шагам.

## В7. Аудит формулировок и границы проверки

**[проверено по коду в предыдущем разборе]** [`Statements.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Statements.lean) задаёт `RiemannZetaZerosOnLine`, `DirichletLNonvanishingRightOfHalf`, `DirichletLZerosOnLine`, `PrimitiveDirichletLZerosOnLine`. Главное утверждение имеет вид:

```lean
def DirichletLNonvanishingRightOfHalf : Prop :=
  ∀ (N : ℕ) [NeZero N]
    (χ : DirichletCharacter ℂ N) (s : ℂ),
    1 / 2 < s.re →
    (χ ≠ 1 ∨ s ≠ 1) →
    DirichletCharacter.LFunction χ s ≠ 0
```

[`Main.lean:3-11`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean#L3-L11) содержит финальные теоремы, в том числе `riemannHypothesis := New.zeta_zeros_on_line New.grh` и `LFunction_ne_zero_of_half_lt_re := New.grh`. Формулировка соответствует заявленной цели; отдельной гипотезы GRH в ней нет.

[`Data/DataExist.lean:43-45`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/DataExist.lean#L43-L45), `exists_data`, отдельно устанавливает существование допустимых данных для достаточно больших $x$. В предыдущем чтении не обнаружено непосредственного предположения GRH в структуре `Data`. Полный транзитивный аудит `exists_data` не сделан.

**[по внешней сводке, не собственный прогон]** В `summary/grh-condensed-summary.tex` сообщается об отсутствии дополнительных собственных аксиом и `sorry` вне предусмотренного проверочного файла, а также о стандартном списке аксиом финальных утверждений: `propext`, `Classical.choice`, `Quot.sound`. Это необходимо проверять на точном коммите отдельно. В данном исследовании Lean не собирался, глобальный скан `src` самостоятельно не выполнялся. Поэтому исходную категорическую фразу «в src нет sorry и собственных axiom» заменяем атрибуцией внешней проверки.

Для воспроизводимого независимого аудита при наличии локального checkout (команды здесь приведены как задание, не как выполненный прогон):

```bash
git checkout 72fead102f663d5c7a407964a13dc0cf9d977207
git rev-parse HEAD
find grh-compact/src/New -name '*.lean' | wc -l
rg -n '\b(sorry|admit|axiom|sorryAx|unsafe)\b' grh-compact/src --glob '*.lean'
```

Текстовый поиск необходимо затем отделить от совпадений в комментариях. Проверка аксиом финальных теорем — отдельный запуск `#print axioms`; один grep не заменяет проверку ядра Lean.

---

## Карта файлов

Все ссылки относятся к фиксированному коммиту основного репозитория.

| Блок | Главные файлы и леммы |
| --- | --- |
| Б1 | [`Main.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean): `star_inequality`, `eventually_primeError_le_rpow`, `grh`; [`Endgame/OneSidedCriterion.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/OneSidedCriterion.lean) |
| Б2 | [`Data/AdmissibleData.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/AdmissibleData.lean), [`Data/DataExist.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/DataExist.lean), [`Data/Magnitudes.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Data/Magnitudes.lean), [`Rows/RowVolume.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/RowVolume.lean) |
| Б3 | [`Endgame/ShortAndEnough.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean): `short_forms`, `enough_forms`, `heightPerRow_le`; [`Filling/FillingTheorem.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Filling/FillingTheorem.lean) |
| Б4 | [`Curve/FormalParameter.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Curve/FormalParameter.lean), [`Curve/LiveSum.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Curve/LiveSum.lean), [`Columns/LocalStatement.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/LocalStatement.lean), [`Columns/SizeEstimates.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Columns/SizeEstimates.lean) |
| Б5 | [`Endgame/LongForms.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/LongForms.lean), [`Heights/Heights.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/Heights.lean), [`Heights/OneDeterminant.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Heights/OneDeterminant.lean), [`Exchange/CrudeRows.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Exchange/CrudeRows.lean) |
| Б6, интерфейс | [`Selmer/FitTwists.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwists.lean), [`Selmer/FitTwistsExist.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/FitTwistsExist.lean), [`Selmer/DenominatorBound.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/DenominatorBound.lean), [`Selmer/RankOneDenominator.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RankOneDenominator.lean) |
| Б6, внутренняя цепочка | [`Selmer/TwistForRows.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TwistForRows.lean), [`Selmer/TwistTheorem.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TwistTheorem.lean), [`Selmer/RibetCramer.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetCramer.lean), [`Selmer/RibetFirstOrder.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetFirstOrder.lean), [`Selmer/RibetElement.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/RibetElement.lean), [`Patching/OnePrimeTie.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Patching/OnePrimeTie.lean) |
| Б6, локальные и глобальные потери | [`Lift/ExponentTheorems.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Lift/ExponentTheorems.lean), [`Selmer/TrianglePrimes.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TrianglePrimes.lean), [`Selmer/TateTwistSteps.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Selmer/TateTwistSteps.lean), [`Lib/Cyclotomic/OddSha/OddShaBound.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Cyclotomic/OddSha/OddShaBound.lean) |
| Б6, объёмы | [`Rows/ComparisonForms.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/ComparisonForms.lean), [`Rows/LiftVolumeHeight.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/LiftVolumeHeight.lean), [`Rows/HeckeValueHeight.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Rows/HeckeValueHeight.lean) |
| Б7–Б8 | [`Main.lean:3-75`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Main.lean#L3-L75), [`Endgame/ShortAndEnough.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/New/Endgame/ShortAndEnough.lean) |
| В7 | [`Statements.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Statements.lean), [`Main.lean`](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean) |

## Результат для следующего исследовательского раунда

**Приоритет:** специальный сжатый определитель или точное возвращение стоимости направления, а не абстрактная оценка полного спектрального проектора.

Зафиксировать три интерфейса: `DenominatorLe`, `IsFitFamily`, `heightLe_inv_heckeValueProd_div`. При разработке собственного механизма требовать явные аналоги независимой локальной делимости, точного размера, заполнения пространства, суммируемого бюджета и отрицательного главного члена. Не считать одну норму, одну делимость или один знак достаточным результатом.

Открытые вопросы самого разбора: первый барьер для $m>\sqrt{x}$; полный аудит оценок заполнения; транзитивные зависимости Кисина, Галуа и следов; независимый глобальный аудит Lean; прямой аналог Б6 над функциональным полем. До их решения документ остаётся технической картой с явно отмеченными границами проверки.
