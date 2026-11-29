# Изометрическое препятствие Вольтерра–Бляшке для методов матрицы Грама и очистки знаменателей

Дата: 29.11.2026. Связанные задачи: `GRH-003`, `GRH-004`, `GRH-009`, `GRH-019`. Статус: **[доказано]** (абстрактная гильбертова часть формально проверена в `lean/GRHChi4/BlaschkeObstruction.lean`).

---

## 1. Назначение результата

В `docs/MISSING_LINK_SPEC.md` (§2.4–2.5 и §4) поставлен вопрос, можно ли вывести расходимость $\sum_k \gamma_k = \infty$ (или оценку $g_k \ge c'\delta_k/\log N_k$) из конечных матриц Грама $M^{(N_k)}$, ненулевого ранга или цены целочисленного оператора очистки знаменателей. Ниже строится явное семейство вещественных линейных изометрий $T_{\rho_0}:L^2(0,1)\to L^2(0,1)$ ($\frac12<\rho_0<1$), которое доказывает **принципиальную невозможность** такого вывода без использования точной с точностью до $1+o(1)$ архимедовой нормировки $L(1,\chi_4)=\pi/4$ и поточечной структуры $G_a(x)=S(a/x)$ в $x$-пространстве.

---

## 2. Явный оператор Вольтерра–Бляшке в $L^2(0,1)$

**[доказано]** Зафиксируем $\rho_0\in(\frac12,1)$ и зададим на $H=L^2((0,1),dx)$ вещественный оператор
$$(T_{\rho_0}f)(x) = f(x) - (2\rho_0-1)x^{\rho_0-1}\int_x^1 y^{-\rho_0}f(y)\,dy.$$

**Теорема 2.1.**
1. Для любой $f\in L^2(0,1)$ интеграл сходится почти всюду, $T_{\rho_0}f\in L^2(0,1)$, а при $\Re s > 1-\rho_0$ (в частности, при $\Re s \ge \frac12$) по теореме Фубини
   $$\int_0^1 (T_{\rho_0}f)(x)x^{s-1}\,dx = \left(1 - \frac{2\rho_0-1}{s+\rho_0-1}\right)\widehat f(s) = \frac{s-\rho_0}{s+\rho_0-1}\,\widehat f(s) =: b_{\rho_0}(s)\widehat f(s).$$
2. Поскольку $|b_{\rho_0}(\frac12+it)| = \left|\frac{(\frac12-\rho_0)+it}{(\rho_0-\frac12)+it}\right| = 1$ при всех $t\in\mathbb R$, по равенству Планшереля для преобразования Меллина $T_{\rho_0}$ является **линейной изометрией**:
   $$\langle T_{\rho_0}f, T_{\rho_0}g\rangle_{L^2(0,1)} = \langle f,g\rangle_{L^2(0,1)} \qquad \forall f,g\in L^2(0,1).$$
3. Положим $\phi_{\rho_0}(x)=\sqrt{2\rho_0-1}\,x^{\rho_0-1}$. Тогда $\|\phi_{\rho_0}\|_2 = 1$ и $\langle T_{\rho_0}f,\phi_{\rho_0}\rangle = \sqrt{2\rho_0-1}\,\widehat{T_{\rho_0}f}(\rho_0) = 0$, причём $\operatorname{im}T_{\rho_0} = \{\phi_{\rho_0}\}^\perp$.
4. Для постоянной функции $1\in L^2(0,1)$ спаривание совпадает со значением Меллина в $s=1$:
   $$\langle 1, T_{\rho_0}f\rangle_{L^2(0,1)} = \widehat{T_{\rho_0}f}(1) = b_{\rho_0}(1)\widehat f(1) = \lambda_0\,\langle 1,f\rangle_{L^2(0,1)}, \qquad \lambda_0 := \frac{1-\rho_0}{\rho_0}\in(0,1).$$

---

## 3. Точные формулы для возмущённой последовательности проекций

**[доказано; формализовано в `lean/GRHChi4/BlaschkeObstruction.lean`]** Пусть в вещественном гильбертовом пространстве $E$ заданы единичный целевой вектор $u_0$ ($\|u_0\|=1$), линейная изометрия $T:E\to E$ со свойством $\langle u_0, Tf\rangle = \lambda_0\langle u_0,f\rangle$ ($0\le\lambda_0<1$), последовательность аппроксимантов $p_k\in E$ с остатками $q_k = u_0 - p_k$, удовлетворяющая условию ортогональности проекции $\langle q_k, p_k\rangle = 0$, и допустимые шаговые направления $h_k\in E$ с $\langle p_k, h_k\rangle = 0$.

Определим возмущённые аппроксиманты $\widetilde p_k = \lambda_0 T p_k \in T(\operatorname{span}\{p_k\})$, остатки $\widetilde q_k = u_0 - \widetilde p_k$ и направления $\widetilde h_k = T h_k$. Тогда:

1. **Точность ортогональной проекции:** для любого $v\in E$ с $\langle q_k, v\rangle = 0$ выполнено
   $$\langle \widetilde q_k, Tv\rangle = \langle u_0, Tv\rangle - \lambda_0\langle Tp_k, Tv\rangle = \lambda_0\langle u_0 - p_k, v\rangle = 0.$$
   В частности, если $p_k = P_{V_k}u_0$, то $\widetilde p_k = P_{T(V_k)}u_0$ — **точная** ортогональная проекция $u_0$ на возмущённое подпространство $\widetilde V_k = T(V_k)$.
2. **Неизменность матрицы Грама и ошибок затравки:** $\langle Tg_i, Tg_j\rangle = \langle g_i, g_j\rangle$, $\|\widetilde h_k\|^2 = \|h_k\|^2$, а для возмущённой затравки $\widetilde H_{12} = T H_{12}$ остаток равен $\widetilde r_k = T r_k$, так что $\widetilde\epsilon_k = \epsilon_k$.
3. **Масштабирование шагового выигрыша:** так как $\langle p_k, h_k\rangle = 0$, имеем $\langle \widetilde q_k, \widetilde h_k\rangle = \lambda_0\langle q_k, h_k\rangle$ и
   $$\widetilde g_k := \operatorname{capturedGain}(\widetilde q_k, \widetilde h_k) = \lambda_0^2\,\operatorname{capturedGain}(q_k, h_k) = \lambda_0^2 g_k.$$
4. **Отделённость остатка от нуля и сходимость ряда $\sum \widetilde\gamma_k$:** из $\|u_0\|=1$ и $\langle q_k,p_k\rangle=0$ следует $\|p_k\|^2 = 1 - \|q_k\|^2$, откуда
   $$\widetilde\delta_k := \|\widetilde q_k\|^2 = (1-\lambda_0^2) + \lambda_0^2\|q_k\|^2 \ge 1-\lambda_0^2 > 0.$$
   Поэтому $\widetilde\delta_k \not\to 0$, и при условии $\sum_{k<n} g_k \le \delta_0$ при всех $n$ выполнено
   $$\sum_{k=0}^{n-1}\widetilde\gamma_k = \sum_{k=0}^{n-1}\frac{\lambda_0^2 g_k}{(1-\lambda_0^2)+\lambda_0^2\delta_k} \le \frac{\lambda_0^2}{1-\lambda_0^2}\,\delta_0 < \infty.$$

---

## 4. Три вывода для открытых тикетов проекта

1. **Для `GRH-003` (оценка (5) / (7.1)).** Так как при $\operatorname{GRH}(\chi_4)$ истинный порядок $g_k$ равен $\Theta((\log N_k)^{-2})$, в модели Бляшке $\widetilde g_k = \lambda_0^2 g_k$ имеет **тот же самый порядок** $\Theta((\log N_k)^{-2})$, тогда как $\widetilde\delta_k \to 1-\lambda_0^2 > 0$. Следовательно, нельзя доказать $g_k \ge c'\delta_k/\log N_k$, оценивая $g_k$ снизу через $\epsilon_k,\eta_k$ независимо от малости $\delta_k$.
2. **Для `GRH-004` (блочные затравки).** Так как $\widetilde V_{N_k} \subset \{\phi_{\rho_0}\}^\perp$, для **любого** конечного или бесконечного набора затравок $H_\psi\in L^2(0,1)$ (возмущённых или невозмущённых) сумма $\sum_k \|P_{\widetilde W_k}\widetilde q_k\|_2^2 / \widetilde\delta_k$ не превосходит $\frac{\lambda_0^2}{1-\lambda_0^2} < \infty$. Переход от одной затравки $H_{12}$ к конечному блоку $H_\psi$ снимает риск случайного обнуления числителя $\eta_k-\eta_{k+1}$, но **не снимает** барьер Бляшке.
3. **Для `GRH-009` (`ClearsProjection`).** В матричной формулировке $\delta_k = 1 - (\frac{\pi}{4})^2 u^T (M^{(N_k)})^{-1} u$ ($u_j=j/N_k$). Подмена $(\frac{\pi}{4})^2$ на сколь угодно близкое $\lambda_0^2(\frac{\pi}{4})^2$ ($\lambda_0 < 1$) геометрически реализуется в $L^2(0,1)$ оператором $T_{\rho_0}$ без изменения $M^{(N_k)}$. Любой перенос арифметической очистки знаменателей к $(\mathcal C)$ или $(\mathcal M)$ обязан использовать свойство $G_a(x)=S(a/x)$, нарушаемое у $T_{\rho_0}G_a$ (например, бинарность $G_a(x)\in\{0,1\}$ почти всюду на $(0,1)$ или глобальное тождество высот с точным коэффициентом $1$).
