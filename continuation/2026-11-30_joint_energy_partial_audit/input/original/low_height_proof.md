# Равномерный бюджет малой приведённой высоты полного приращения

**TARGET не доказана.** Ниже доказаны безусловные оценки с постоянными, не зависящими от масштаба: суммируемость скалярных приращений, ограниченная диагональ групп настоящего приращения, усиленная диагональ с условием делимости, бюджет \(O(R)\) для взаимодействий \(J\!-\!J\) и старо-новых взаимодействий \(B\!-\!J\) приведённой высоты не больше \(R\). Из полного подписанного баланса эти части удаляются с накопленной ошибкой \(O(1/\log T_N)\). Верхняя оценка оставшейся совместной суммы большой высоты не установлена.

Все оценки ниже относятся к исходным коэффициентам \(a(n)=\mu(n)\chi_4(n)\). Смешанные члены сохраняются до группировки по общему множителю и приведённой паре знаменателей. Конечные вычисления или численные гипотезы не используются.

## 1. Объекты и используемые входные леммы

Пусть \(\chi=\chi_4\), \(a(n)=\mu(n)\chi(n)\), \(h=\log 2\), \(D\ge2\) — целое, \(T=\log D\), \(L=T+h\). Для нечётного квадратсвободного \(q\) положим
\[
S_q(y)=\sum_{\substack{1\le \alpha\le y\\(\alpha,q)=1}}\chi(\alpha),
\qquad
\Xi_q(t)=-2a(q)S_q(qt).
\]
Для остальных \(q\) все соответствующие группы считаются нулевыми.

Для положительного целого \(V\) определим
\[
\mathsf H_V(X)=
\sum_{\substack{n\le X\\(n,V)=1}}
\frac{\mu(n)}n\log(X/n)\quad(X\ge1),
\qquad
\mathsf H_V(X)=0\quad(0<X<1).
\]
Положим
\[
d(X)=\mathsf H_1(2X)-\mathsf H_1(X),
\qquad
b_q(X)=\mathsf H_{2q}(2X)-\mathsf H_{2q}(X).
\]
Старые ненормированные группы и группы настоящего приращения:
\[
B_{q,D}(t)=\frac{\mathsf H_{2q}(D/q)}q\,\Xi_q(t),
\qquad
J_{q,D}(t)=\frac{b_q(D/q)}q\,\Xi_q(t).
\tag{1.1}
\]
Автоматически \(B_{q,D}=0\) при \(q>D\), \(J_{q,D}=0\) при \(q>2D\).

Используются исходные точные группировки
\[
TF_D=\sum_{q\le D}B_{q,D},
\qquad
\Delta_D=\sum_{q\le2D}J_{q,D},
\qquad
LF_{2D}=TF_D+\Delta_D,
\tag{1.2}
\]
где \(\Delta_D=P_{2D}-P_D-[P_{2D}(0)-P_D(0)]\).

Полная норма:
\[
\|U\|_{\rm full}^2
=\frac14\int_0^\infty |U(t)|^2\frac{dt}{t^2}.
\]
При \(T\ge10\) локальное скалярное произведение приращения:
\[
\langle U,V\rangle_{\rm inc,D}
=\frac14\int_{1/(2D)}^{\delta_{2D}}
U(t)V(t)\frac{dt}{t^2},
\qquad
\delta_E=\frac{\sqrt{\log\log E}}{(\log E)^2}.
\tag{1.3}
\]
В частности,
\[
\mathcal D(D)=\left\|\sum_qJ_{q,D}\right\|_{\rm inc,D}^2.
\]

Используются доказанные входные оценки
\[
|\mathsf H_{2q}(X)|\le8q/\varphi(q),
\tag{1.4}
\]
\[
K(q):=\int_0^\infty S_q(y)^2\frac{dy}{y^2}
\le\frac\pi4\prod_{p\mid q}(1+p^{-1/2})^2.
\tag{1.5}
\]
Условия \(X<1\) в (1.4) не создают исключений: там левая часть равна нулю.

Приведённая высота пары:
\[
\operatorname{ht}(q,r)=\frac{\max(q,r)}{(q,r)}.
\]
Для исходной энергии
\[
\mathcal I(D)=\frac14\int_{1/D}^{\delta_D}
F_D(t)^2\frac{dt}{t^2}
\]
подписанный баланс удобно записать так:
\[
L^2\mathcal I(2D)-T^2\mathcal I(D)
=2\langle TF_D,\Delta_D\rangle_{\rm inc,D}
+\|\Delta_D\|_{\rm inc,D}^2-\mathcal O(D),
\tag{1.6}
\]
где
\[
\mathcal O(D)=\frac{T^2}{4}
\int_{\delta_{2D}}^{\delta_D}F_D(t)^2\frac{dt}{t^2}\ge0.
\]
Это та же исходная формула баланса. Каждая старая группа \(B_{q,D}\), \(q\le D\), равна нулю при \(t<1/D\): там \(qt<1\), поэтому \(S_q(qt)=0\). Таким образом, использование общего интервала (1.3) в старо-новом члене не добавляет слагаемых.

## 2. Безусловная суммируемость скалярных приращений

Положим
\[
M(x)=\sum_{n\le x}\mu(n),
\qquad
m(x)=\sum_{n\le x}\frac{\mu(n)}n.
\]
Стандартная количественная PNT для обычной функции Мёбиуса даёт абсолютные \(C,c>0\), после увеличения \(C\) пригодные для всех \(x\ge1\), такие, что
\[
|M(x)|\le Cx e^{-c\sqrt{\log x}}.
\tag{2.1}
\]
Источник: [NIST DLMF, формула 27.11.12](https://dlmf.nist.gov/27.11#E12). В том же разделе [формула 27.11.14](https://dlmf.nist.gov/27.11#E14) фиксирует \(\sum_{n\le x}\mu(n)/n\to0\). Здесь не используется PNT для \(\mu\chi_4\), GRH или гипотеза о нулях на критической прямой.

Частичное суммирование и предел \(m(x)\to0\) дают
\[
m(x)=\frac{M(x)}x-\int_x^\infty\frac{M(u)}{u^2}\,du.
\tag{2.2}
\]
Интеграл абсолютно сходится по (2.1). Следовательно,
\[
|m(x)|
\le C e^{-c\sqrt{\log x}}
\left(1+\frac{2\sqrt{\log x}}c+\frac2{c^2}\right).
\tag{2.3}
\]
Для вычисления хвоста используется подстановка \(v=\sqrt{\log u}\):
\[
\int_x^\infty e^{-c\sqrt{\log u}}\frac{du}{u}
=2e^{-c\sqrt{\log x}}
\left(\frac{\sqrt{\log x}}c+\frac1{c^2}\right).
\]
Правая часть (2.3) убывает по \(x\). Действительно,
\[
\frac{d}{dv}
\left[e^{-cv}\left(1+\frac{2v}c+\frac2{c^2}\right)\right]
=-e^{-cv}(c+2v)<0.
\tag{2.4}
\]

Функция \(\mathsf H_1\) непрерывна: при появлении нового слагаемого его логарифмический вес равен нулю. На каждом компактном интервале она абсолютно непрерывна, и
\[
d(X)=\int_X^{2X}m(u)\frac{du}{u}\qquad(X\ge1).
\tag{2.5}
\]
При малых аргументах:
\[
d(X)=0\quad(0<X<1/2),\qquad
d(X)=\log(2X)\quad(1/2\le X\le1).
\tag{2.6}
\]
Последнее верно и в концах: \(\mathsf H_1(1)=0\), \(\mathsf H_1(2)=\log2\).

Для \(r=1,2\) определим
\[
\mathcal S_r=
\sum_{j=-1}^\infty
\sup_{2^j\le X\le2^{j+1}}|d(X)|^r.
\tag{2.7}
\]
Из (2.3)–(2.5), для \(j\ge0\),
\[
\sup_{2^j\le X\le2^{j+1}}|d(X)|
\le hC e^{-c\sqrt{jh}}
\left(1+\frac{2\sqrt{jh}}c+\frac2{c^2}\right).
\tag{2.8}
\]
Блок \(j=-1\) даёт ровно \(h^r\).

Положим \(A=1+2/c^2\). Монотонность (2.4) и интегральное сравнение дают явные конечные мажоранты
\[
\boxed{
\mathcal S_1
\le h(1+CA)+C\left(\frac2{c^2}+\frac{12}{c^4}\right).
}
\tag{2.9}
\]
\[
\boxed{
\mathcal S_2
\le h^2\left[
1+C^2A^2+
\frac{C^2}{h}
\left(\frac1{2c^2}+\frac4{c^4}+\frac9{c^6}\right)
\right].
}
\tag{2.10}
\]
Использованные точные интегралы:
\[
\int_0^\infty e^{-c\sqrt u}
\left(A+\frac{2\sqrt u}c\right)du
=\frac2{c^2}+\frac{12}{c^4},
\]
\[
\int_0^\infty e^{-2c\sqrt u}
\left(A+\frac{2\sqrt u}c\right)^2du
=\frac1{2c^2}+\frac4{c^4}+\frac9{c^6}.
\]
Таким образом, доказано не только условие (9.4) исходной постановки, но и его вариант с первой степенью.

## 3. Положительные мультипликативные веса и их средние

Для нечётного простого \(p\) положим
\[
\theta_p=1+p^{-1/2},\qquad
\eta_p=(1-p^{-1/2})^{-1},\qquad
\kappa_p=\theta_p\eta_p
=\frac{1+p^{-1/2}}{1-p^{-1/2}}.
\]
Для всех натуральных \(n\) определим
\[
\theta(n)=\prod_{\substack{p\mid n\\p>2}}\theta_p,\qquad
\eta(n)=\prod_{\substack{p\mid n\\p>2}}\eta_p,\qquad
\kappa(n)=\prod_{\substack{p\mid n\\p>2}}\kappa_p.
\tag{3.1}
\]
Пустое произведение равно 1; степени простых не меняют вес.

Используем конечные константы
\[
\mathcal B
=\frac\pi2\prod_{p>2}
\left(1+\frac{\kappa_p-1}{p}\right)
=\frac\pi2\prod_{p>2}
\left(1+\frac{2}{p(\sqrt p-1)}\right),
\tag{3.2}
\]
\[
\mathcal B_{1/2}
=\prod_{p>2}
\left(1+\frac{\sqrt{\kappa_p}-1}{p}\right),
\tag{3.3}
\]
\[
\mathcal B_\eta
=\prod_{p>2}
\left(1+\frac1{p(\sqrt p-1)}\right),
\qquad
\mathcal B_\theta
=\prod_{p>2}(1+p^{-3/2}).
\tag{3.4}
\]
Все простые добавки имеют порядок \(O(p^{-3/2})\), поэтому произведения сходятся абсолютно.

Общий факт для любого веса
\[
v(n)=\prod_{\substack{p\mid n\\p>2}}v_p,\qquad v_p\ge1:
\]
если \(\mathcal B_v=\prod_{p>2}(1+(v_p-1)/p)<\infty\), то
\[
\sum_{n\le Y}v(n)\le\mathcal B_vY\qquad(Y>0).
\tag{3.5}
\]
Доказательство: раскрыть
\[
v(n)=
\sum_{\substack{d\mid n\\d\ {\rm нечётное\ квадратсвободное}}}
\prod_{p\mid d}(v_p-1)
\]
и применить \(\lfloor Y/d\rfloor\le Y/d\). Все слагаемые неотрицательны; переход к бесконечному произведению оправдан монотонной сходимостью и его конечностью.

Частичное суммирование даёт, для \(R\ge1\),
\[
\sum_{n\le R}\frac{v(n)}{\sqrt n}
\le\mathcal B_v(2\sqrt R-1)
\le2\mathcal B_v\sqrt R.
\tag{3.6}
\]
Ниже (3.5)–(3.6) применяются к \(\kappa,\sqrt\kappa,\eta,\theta\).

## 4. Точная конечная свёртка для групп приращения

Чтобы не смешивать общий делитель знаменателей с множеством гладких чисел, определим
\[
\mathscr U(2q)
=\{\ell\ge1:\ p\mid\ell\Longrightarrow p\mid2q\}.
\]
Из тождества коэффициентов
\[
\mu(n)\mathbf1_{(n,2q)=1}
=\sum_{\substack{\ell\mid n\\\ell\in\mathscr U(2q)}}
\mu(n/\ell)
\]
следует конечная свёртка
\[
\mathsf H_{2q}(X)
=\sum_{\ell\in\mathscr U(2q)}
\frac1\ell\,\mathsf H_1(X/\ell).
\]
Здесь ненулевые слагаемые имеют \(\ell\le X\). Вычитая два конечных выражения:
\[
\boxed{
b_q(X)=\sum_{\ell\in\mathscr U(2q)}
\frac1\ell\,d(X/\ell).
}
\tag{4.1}
\]
В (4.1) ненулевые слагаемые имеют \(\ell\le2X\) по (2.6).

Для нечётного квадратсвободного \(q\), заменой \(y=qt\),
\[
\|\Xi_q\|_{\rm full}^2=qK(q),
\]
поэтому
\[
\|J_{q,D}\|_{\rm full}^2
=\frac{K(q)}q\,b_q(D/q)^2,\qquad
\|B_{q,D}\|_{\rm full}^2
=\frac{K(q)}q\,\mathsf H_{2q}(D/q)^2.
\tag{4.2}
\]

## 5. Ограниченная диагональ и усиление с условием делимости

Коши применяется к уже объединённой группе (4.1):
\[
|b_q(D/q)|^2
\le
\left(\sum_{\ell\in\mathscr U(2q)}\frac1\ell\right)
\left(\sum_{\ell\in\mathscr U(2q)}
\frac{|d(D/(q\ell))|^2}{\ell}\right).
\tag{5.1}
\]
Первый множитель — конечное эйлерово произведение:
\[
\sum_{\ell\in\mathscr U(2q)}\frac1\ell
=\prod_{p\mid2q}(1-1/p)^{-1}
=\frac{2q}{\varphi(q)}.
\tag{5.2}
\]
Второй имеет лишь конечное число ненулевых членов. При \(m=q\ell\) условие \(\ell\in\mathscr U(2q)\) в точности означает
\(\operatorname{rad}_{\rm odd}m=q\). Следовательно,
\[
\|J_{q,D}\|_{\rm full}^2
\le
\sum_{\substack{m\le2D\\\operatorname{rad}_{\rm odd}m=q}}
\frac{w(m)}m\,|d(D/m)|^2,
\tag{5.3}
\]
где
\[
w(m)=K(\operatorname{rad}_{\rm odd}m)
\frac{2\operatorname{rad}_{\rm odd}m}
{\varphi(\operatorname{rad}_{\rm odd}m)}
\le\frac\pi2\kappa(m).
\tag{5.4}
\]
Последнее неравенство следует из (1.5) и
\[
(1+p^{-1/2})^2(1-p^{-1})^{-1}=\kappa_p.
\]

Пусть \(a\) — нечётное квадратсвободное число. Суммируя (5.3) только по \(q\), кратным \(a\), получаем
\[
\sum_{q:\,a\mid q}\|J_{q,D}\|_{\rm full}^2
\le
\sum_{\substack{m\le2D\\a\mid m}}
\frac{w(m)}m\,|d(D/m)|^2.
\tag{5.5}
\]
Это точный перенос условия делимости: для такого \(a\) условия \(a\mid\operatorname{rad}_{\rm odd}m\) и \(a\mid m\) равносильны.

По \(\kappa(ak)\le\kappa(a)\kappa(k)\), (3.5) и (5.4),
\[
\sum_{\substack{m\le Y\\a\mid m}}w(m)
\le\mathcal B\frac{\kappa(a)}a\,Y
\qquad(Y>0).
\tag{5.6}
\]
Поэтому при любом \(A_*>0\)
\[
\sum_{\substack{A_*<m\le2A_*\\a\mid m}}\frac{w(m)}m
\le2\mathcal B\frac{\kappa(a)}a.
\tag{5.7}
\]
Доказательство (5.7) использует \(1/m\le1/A_*\) и (5.6); оно остаётся верным при \(A_*<1\).

Разбиваем правую часть (5.5) по
\[
2^j\le D/m<2^{j+1}
\quad\Longleftrightarrow\quad
D/2^{j+1}<m\le D/2^j,\qquad j\ge-1.
\]
Эти полуоткрытые блоки не пересекаются и покрывают все \(1\le m\le2D\). Из (5.7):
\[
\boxed{
\sum_{q:\,a\mid q}\|J_{q,D}\|_{\rm full}^2
\le C_{\rm diag}\frac{\kappa(a)}a,\qquad
C_{\rm diag}:=2\mathcal B\mathcal S_2<\infty.
}
\tag{5.8}
\]
В частности, при \(a=1\),
\[
\sum_q\|J_{q,D}\|_{\rm full}^2\le C_{\rm diag}
\]
равномерно по всем целым \(D\ge2\). Область \(D/m<1\) уже включена посредством блока \(j=-1\).

## 6. Все малые высоты внутри квадрата приращения: \(O(R)\)

Каждая пара нечётных квадратсвободных \(q,r\) имеет единственное представление
\[
q=ga,\qquad r=gb,\qquad
g=(q,r),\qquad(a,b)=1.
\tag{6.1}
\]
Числа \(g,a,b\) нечётные, квадратсвободные и попарно взаимно простые. Условие высоты \(\le R\) означает \(\max(a,b)\le R\).

Для фиксированных допустимых \(a,b\), после объединения пар с одинаковым \(g\), Коши и (5.8) дают
\[
\begin{aligned}
\sum_g
\|J_{ga,D}\|_{\rm full}\|J_{gb,D}\|_{\rm full}
&\le
\left(\sum_{q:\,a\mid q}\|J_{q,D}\|_{\rm full}^2\right)^{1/2}
\left(\sum_{r:\,b\mid r}\|J_{r,D}\|_{\rm full}^2\right)^{1/2}\\
&\le C_{\rm diag}
\frac{\sqrt{\kappa(a)\kappa(b)}}{\sqrt{ab}}.
\end{aligned}
\tag{6.2}
\]
Ограничения на допустимый \(g\) сняты только после перехода к неотрицательным суммам норм.

Обозначим \(u_a=\sqrt{\kappa(a)}/\sqrt a\). Из (3.6):
\[
\sum_{a\le R}u_a\le2\mathcal B_{1/2}\sqrt R.
\tag{6.3}
\]
Локальные нормы не превосходят полных, поэтому
\[
\begin{aligned}
&\sum_q\|J_{q,D}\|_{\rm inc,D}^2
+2\sum_{\substack{q<r\\\operatorname{ht}(q,r)\le R}}
|\langle J_{q,D},J_{r,D}\rangle_{\rm inc,D}|\\
&\quad\le
C_{\rm diag}\left(1+2\sum_{1\le a<b\le R}u_au_b\right)\\
&\quad\le
C_{\rm diag}\left(\sum_{a\le R}u_a\right)^2.
\end{aligned}
\tag{6.4}
\]
В последнем переходе использовано \(\sum_{a\le R}u_a^2\ge u_1^2=1\). При увеличении множества пар удалены условия нечётности, квадратсвободности и \((a,b)=1\); все величины после мажорирования неотрицательны.

Получена равномерная оценка
\[
\boxed{
\sum_q\|J_{q,D}\|_{\rm inc,D}^2
+2\sum_{\substack{q<r\\\operatorname{ht}(q,r)\le R}}
|\langle J_{q,D},J_{r,D}\rangle_{\rm inc,D}|
\le8\mathcal B\mathcal S_2\mathcal B_{1/2}^2R.
}
\tag{6.5}
\]
Для локальной нормы предполагается \(T\ge10\); та же оценка на любом подинтервале \((0,\infty)\) следует из того же доказательства.

## 7. Старо-новые взаимодействия малой высоты: \(O(R)\)

Для этой части не применяется общий Коши между всей старой и всей новой диагоналями: он дал бы лишний множитель порядка \(\sqrt T\). Вместо этого используется конечная свёртка (4.1).

Из (1.5), (4.2) и попарной взаимной простоты \(g,a,b\):
\[
\sqrt{K(ga)K(gb)}
\le\frac\pi4\,\theta(g)^2\theta(a)\theta(b).
\]
По (1.4),
\[
|\mathsf H_{2ga}(D/(ga))|
\le8\frac{ga}{\varphi(ga)}.
\]
Тождества
\[
\theta(g)^2\frac g{\varphi(g)}=\kappa(g),
\qquad
\theta(a)\frac a{\varphi(a)}=\eta(a)
\]
приводят к
\[
\|B_{ga,D}\|_{\rm full}\|J_{gb,D}\|_{\rm full}
\le
\frac{2\pi\eta(a)\theta(b)}{\sqrt{ab}}
\frac{\kappa(g)}g\,|b_{gb}(D/(gb))|.
\tag{7.1}
\]

Используя (4.1) только после группировки по \(g,a,b\), получаем
\[
\sum_g\frac{\kappa(g)}g
|b_{gb}(D/(gb))|
\le
\sum_g\frac{\kappa(g)}g
\sum_{\ell\in\mathscr U(2gb)}
\frac{|d(D/(gb\ell))|}{\ell}.
\tag{7.2}
\]
Здесь суммы ненулевых слагаемых конечны: \(gb\ell\le2D\).
Условие \((g,a)=1\) можно удалить в положительной правой части. Условия квадратсвободности, нечётности и \((g,b)=1\) сохраняем для точной замены переменных.

Положим \(m=gb\ell\). Тогда
\[
\operatorname{rad}_{\rm odd}m=gb,\qquad
g=\operatorname{rad}_{\rm odd}m/b.
\]
Для каждого \(m\), кратного нечётному квадратсвободному \(b\), это определяет \(g\) и \(\ell=m/(gb)\) однозначно. Поэтому из (7.2):
\[
\sum_g\frac{\kappa(g)}g
|b_{gb}(D/(gb))|
\le
b\sum_{\substack{m\le2D\\b\mid m}}
\frac{\kappa(\operatorname{rad}_{\rm odd}m/b)}m
|d(D/m)|.
\tag{7.3}
\]

При \(m=bk\) вес в (7.3) равен
\[
\kappa(\operatorname{rad}_{\rm odd}(bk)/b)
=\prod_{\substack{p\mid k\\p>2,\ p\nmid b}}\kappa_p
\le\kappa(k).
\]
Из (3.5) следует
\[
\sum_{\substack{m\le Y\\b\mid m}}
\kappa(\operatorname{rad}_{\rm odd}m/b)
\le \frac{2\mathcal B}{\pi}\frac Yb.
\tag{7.4}
\]
На блоке \(A_*<m\le2A_*\) соответствующая сумма с весом \(1/m\) не превосходит \(4\mathcal B/(\pi b)\), в том числе при \(A_*<1\). Двоичное разбиение по \(D/m\) даёт
\[
\sum_g\frac{\kappa(g)}g
|b_{gb}(D/(gb))|
\le\frac{4\mathcal B}{\pi}\mathcal S_1.
\tag{7.5}
\]
Множитель \(b\) в (7.3) сократился с плотностью \(1/b\) в (7.4).

Вместе с (7.1):
\[
\boxed{
\sum_g
\|B_{ga,D}\|_{\rm full}\|J_{gb,D}\|_{\rm full}
\le8\mathcal B\mathcal S_1
\frac{\eta(a)\theta(b)}{\sqrt{ab}}.
}
\tag{7.6}
\]
Ориентация пары здесь существенна: \(\eta(a)\) относится к старой группе, \(\theta(b)\) — к приращению.

По (3.6),
\[
\sum_{a\le R}\frac{\eta(a)}{\sqrt a}
\le2\mathcal B_\eta\sqrt R,
\qquad
\sum_{b\le R}\frac{\theta(b)}{\sqrt b}
\le2\mathcal B_\theta\sqrt R.
\]
Суммируя все упорядоченные пары \(q,r\) малой высоты, включая \(q=r\), получаем
\[
\boxed{
2\sum_{\substack{q\le D,\ r\le2D\\
\operatorname{ht}(q,r)\le R}}
|\langle B_{q,D},J_{r,D}\rangle_{\rm inc,D}|
\le
64\mathcal B\mathcal S_1
\mathcal B_\eta\mathcal B_\theta R.
}
\tag{7.7}
\]
При \(q=r\) единственная приведённая пара — \(a=b=1\), поэтому диагональ старо-новых взаимодействий включена без повторного счёта.

## 8. Полный подписанный баланс после удаления малой высоты

Определим оставшуюся совместную подписанную сумму
\[
\begin{aligned}
\mathcal Q_{>R}(D)
={}&
2\sum_{\substack{q\le D,\ r\le2D\\
\operatorname{ht}(q,r)>R}}
\langle B_{q,D},J_{r,D}\rangle_{\rm inc,D}\\
&+
2\sum_{\substack{q<r\le2D\\
\operatorname{ht}(q,r)>R}}
\langle J_{q,D},J_{r,D}\rangle_{\rm inc,D}.
\end{aligned}
\tag{8.1}
\]
Первая сумма упорядоченная, поскольку её аргументы относятся к разным функциям; вторая сумма неупорядоченная, как при раскрытии квадрата.

Положим
\[
\boxed{
K_{\rm low}
=8\mathcal B\mathcal S_2\mathcal B_{1/2}^2
+64\mathcal B\mathcal S_1
\mathcal B_\eta\mathcal B_\theta<\infty.
}
\tag{8.2}
\]
Из (1.6), (6.5) и (7.7) для всех целых \(R\ge1\):
\[
\boxed{
L^2\mathcal I(2D)-T^2\mathcal I(D)
=\mathcal Q_{>R}(D)-\mathcal O(D)+\epsilon_R(D),
\qquad
|\epsilon_R(D)|\le K_{\rm low}R.
}
\tag{8.3}
\]
Здесь \(\epsilon_R(D)\) — фактическая подписанная сумма диагонали \(J\!-\!J\), низких \(J\!-\!J\) и низких \(B\!-\!J\). Она не заменяется положительным объектом до применения доказанных мажорант.

## 9. Накопление по удвоениям и равномерный контроль ошибки

Выберем целое \(D_0\) с \(T_0=\log D_0\ge10\), положим
\[
D_n=2^nD_0,\qquad T_n=T_0+nh,\qquad
R_n=\left\lfloor\frac{T_{n+1}}{\log T_{n+1}}\right\rfloor.
\]
Суммирование конечных точных равенств (8.3) даёт
\[
\boxed{
\mathcal I(D_N)
=\frac{T_0^2\mathcal I(D_0)}{T_N^2}
+\frac1{T_N^2}
\sum_{n<N}
\bigl[\mathcal Q_{>R_n}(D_n)-\mathcal O(D_n)\bigr]
+E_N,
}
\tag{9.1}
\]
где
\[
|E_N|\le\frac{K_{\rm low}}{T_N^2}\sum_{n<N}R_n.
\tag{9.2}
\]
Нет перестановки бесконечных сумм и нет выбора отсечения после предельного перехода: каждое \(R_n\) фиксировано до суммирования, а (8.3) равномерно по \(D,R\).

Для явной оценки положим \(f(u)=u/\log u\), \(G(u)=u^2/\log u\). При \(u\ge e\) функция \(f\) возрастает, а
\[
G'(u)=f(u)\left(2-\frac1{\log u}\right)\ge f(u).
\]
Поэтому
\[
\begin{aligned}
h\sum_{n<N}R_n
&\le h\sum_{n<N}f(T_{n+1})\\
&\le\sum_{n<N}\int_{T_{n+1}}^{T_{n+1}+h}f(u)\,du\\
&\le G(T_N+h)-G(T_0+h)
\le\frac{(T_N+h)^2}{\log(T_N+h)}.
\end{aligned}
\tag{9.3}
\]
Следовательно,
\[
\boxed{
|E_N|
\le\frac{K_{\rm low}}h
\frac{(1+h/T_N)^2}{\log(T_N+h)}
\longrightarrow0.
}
\tag{9.4}
\]
Это устраняет с контролируемой исчезающей ошибкой все взаимодействия малой приведённой высоты полного приращения, включая старо-новые смешанные члены.

## 10. Точная оставшаяся задача и граница результата

Оценки (6.5) и (7.7) являются новыми равномерными верхними оценками для совместных частей исходного выражения. В частности, в старо-новой части устранена потеря \(\sqrt T\), возникающая при общем Коши между старой диагональю и диагональю приращения.

Однако для TARGET ещё требуется верхний бюджет оставшегося выражения, например ограниченная сверху подпоследовательность
\[
\frac1{T_N^2}
\sum_{n<N}
\bigl[\mathcal Q_{>R_n}(D_n)-\mathcal O(D_n)\bigr].
\tag{10.1}
\]
Оценка (10.1) здесь **не доказана**. Из положительности \(\mathcal I(D_N)\), ограниченности диагонали и доказанных малых высот она не следует. Большая приведённая высота включает близкие сравнимые знаменатели с малым общим делителем, поэтому её нельзя заменить геометрической разнесённостью групп.

Формула (9.1) предъявляется вместе с доказанными оценками (6.5), (7.7), (9.4); сама по себе она не считается доказательством TARGET.
