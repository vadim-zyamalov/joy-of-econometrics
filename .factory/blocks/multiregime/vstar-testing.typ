#set document(title: [VSTAR: тестирование])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

В работе #cite(<terasvirta2014linearity>) авторы приводят ряд тестов на адекватность оцененной LVSTAR модели.
Рассмотрим их поподробнее.

В основе этих тестов лежит функция правдоподобия
$
  ln L(theta vert Vect(Y)) & = - frac(T p, 2) ln 2 pi - T/2ln abs(Omega) - \
  & wide - 1/2sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_t Vect(B)'Vect(x)_t)'Vect(Omega)^(- 1) (Vect(y)_t - Vect(Psi)'_t Vect(B)'Vect(x)_t)
$

= Тест на линейность

Является многомерным обобщением теста #cite(<terasvirta2014specification>).
В основе лежит LVSTAR модель с одним переходом
$ Vect(y)_t = Vect(B)'_1 Vect(x)_t + Vect(G)_t Vect(B)'_2 Vect(x)_t + Vect(epsilon)_t $

+ Оцените линейную модель регрессии $Vect(Y)$ на $Vect(X)$.
  Получите остатки $overline(Vect(E))$ и рассчитайте $RSS_0 = overline(Vect(E))' overline(Vect(E))$.

+ Постройте матрицу $Vect(Z)_n$
  $
    Vect(Z)_n = mat(
      delim: "[", Vect(x)'_(1)s_1, Vect(x)'_(1)s^2_1, dots.h.c, Vect(x)'_(1)s^n_(1);
      Vect(x)'_(2)s_2, Vect(x)'_(2)s^2_2, dots.h.c, Vect(x)'_(2)s^n_(2);
      dots.v, dots.v, dots.down, dots.v;
      Vect(x)'_(t)s_T, Vect(x)'_(t)s^2_T, dots.h.c, Vect(x)'_(t)s^n_T
    )
  $

+ Оцените регрессию $overline(Vect(E))$ на $(Vect(X),Vect(Z)_n)$.
  Получите остатки $overline(Vect(Xi))$ и рассчитайте $RSS_1 = overline(Vect(Xi))' overline(Vect(Xi))$.
+ Рассчитайте статистику
$
  italic("LM")_n & = T tr {RSS^(- 1)_0 (RSS_0 - RSS_1)} = \
                 & = T(p - tr {RSS^(- 1)_0 RSS_1}) tilde chi^2 (n p(k p + q))
$
где $k$ — размер $Vect(y)_t$, $p$ — порядок авторегрессии, $q$ — число детерминированных компонент.

Если для разных уравнений используются разные $s_(i t)$, формирующие матрицы $Vect(S)_t = op("diag") (s_(1,t),...,s_(p,t))$, то тот же тест можно провести с использованием матрицы
$
  Vect(Z)^s_n = mat(
    delim: "[", op("vec")(Vect(S)_1 times.o Vect(x)_1)', op("vec")(Vect(S)^2_1 times.o Vect(x)_1)', dots.h.c, op("vec")(Vect(S)^n_1 times.o Vect(x)_1)';
    op("vec")(Vect(S)_2 times.o Vect(x)_2)', op("vec")(Vect(S)^2_2 times.o Vect(x)_2)', dots.h.c, op("vec")(Vect(S)^n_2 times.o Vect(x)_2)';
    dots.v, dots.v, dots.down, dots.v;
    op("vec")(Vect(S)_T times.o Vect(x)_T)', op("vec")(Vect(S)^2_T times.o Vect(x)_T)', dots.h.c, op("vec")(Vect(S)^n_T times.o Vect(x)_T)'
  )
$
Единственный минус — для этого варианта теста неизвестно распределение статистики.

== Улучшение размера теста

/ Перемасштабированная LM-статистика:
  $ F = frac(p T - K, q times p T) italic("LM") sim F(q,p T - K) $
  где $q$ — число ограничений, $K$ — число оцениваемых параметров.

/ Аппроксимация Бартлетта статистики Уилкса:
  $
    Lambda & = frac(abs(RSS_1), abs(RSS_0)) tilde cal(L) (p,m,n) \
    lambda & = { 1/2[ p + op("cd") (Vect(Z)) + 1 ] + op("cd") (Vect(X)) - T } ln Lambda tilde chi^2 (op("cd") (Vect(Z)) p)
  $
  где $op("cd") (...)$ — число столбцов матрицы.

/ Статистика Рао:
  $
    F_(R a o) & = [ (frac(abs(RSS_0), abs(RSS_1)))^(1 slash s) - 1 ] frac(N s - 1/2op("cd") (Vect(Z)) p + 1, op("cd") (Vect(Z)) p) sim \
    & wide sim F(op("cd") (Vect(Z)) p, N s - 1/2op("cd") (Vect(Z)) p + 1) \
    N & = T - op("cd") (Vect(X)) - 1/2(p + op("cd") (Vect(Z)) + 1) \
    s & = sqrt(frac(p^2 op("cd")^2 (Vect(Z)) - 4, p^2 + op("cd")^2 (Vect(Z)) - 5))
  $

= Тест на остаточную автокорреляцию

+ Оцените LVSTAR модель без ограничений и соберите векторы остатков.
  Выберите глубину запаздываний $J$.
  Постойте матрицу $overline(Vect(U)) = (overline(Vect(u))_(J + 1),...,overline(Vect(u))_T)'$ и рассчитайте#footnote[#cite(<eitrheim1996testing>) предлагают использовать вместо $overline(Vect(U))$
    остатки регрессии $overline(Vect(U))$ на $overline(Vect(K))$.] $RSS_0 = overline(Vect(U))' overline(Vect(U))$.
  Также сформируйте матрицу $overline(Vect(Z)) = (overline(Vect(z))_(J + 1),...,overline(Vect(z))_T)'$, где $overline(Vect(z))_t = (overline(Vect(u))'_(t - 1),...,overline(Vect(u))'_(t - J))'$.
  Рассчитайте матрицу
  $
    overline(Vect(K)) = mat(
      delim: "[", op("vec") [ partial (overline(Vect(Psi))'_(J + 1) overline(Vect(B))' Vect(x)_(J + 1)) slash partial theta ]';
      op("vec") [ partial (overline(Vect(Psi))'_(J + 2) overline(Vect(B))' Vect(x)_(J + 2)) slash partial theta ]';
      dots.v;
      op("vec") [ partial (overline(Vect(Psi))'_T overline(Vect(B))' Vect(x)_T) slash partial theta ]'
    )
  $

+ Оцените регрессию $overline(Vect(U))$ на $(overline(Vect(K)),overline(Vect(Z)))$.
  Получите остатки $overline(Vect(Xi))$ и рассчитайте $RSS_1 = overline(Vect(Xi))' overline(Vect(Xi))$.

+ Рассчитайте статистику#footnote[К этой и последующим статистикам можно применить методы увеличения размера.]
  $
    italic("LM")_n & = (T - J) tr { RSS^(- 1)_0 (RSS_0 - RSS_1) } = \
                   & = (T - J) (p - tr { RSS^(- 1)_0 RSS_1 }) tilde chi^2 (J p^2)
  $

= Аддитивная нелинейность

По-другому, тест на остаточную нелинейность.
+ Оцените LVSTAR модель без ограничений и соберите векторы остатков $overline(Vect(E))$.
  Оцените регрессию остатков $overline(Vect(E))$ на $overline(Vect(K))$ и соберите остатки $overline(Vect(V))$.
  Рассчитайте $RSS_0 = overline(Vect(V))' overline(Vect(V))$.

+ Оцените регрессию $overline(Vect(V))$ на $(overline(Vect(K)),overline(Vect(Z))_N)$, где $N$ — степень разложения $g$ в ряд Тейлора.
  Получите остатки $overline(Vect(Xi))$ и рассчитайте $RSS_1 = overline(Vect(Xi))' overline(Vect(Xi))$.

+ Рассчитайте статистику
  $
    italic("LM")_n & = T tr {RSS^(- 1)_0 (RSS_0 - RSS_1)} = \
                   & = T(p - tr {RSS^(- 1)_0 RSS_1}) tilde chi^2 (p N(k p + q))
  $

= Тест на постоянство параметров

+ Оцените LVSTAR модель без ограничений и соберите векторы остатков $overline(Vect(E))$.
  Оцените регрессию остатков $overline(Vect(E))$ на $overline(Vect(K))$ и соберите остатки $overline(Vect(V))$.
  Рассчитайте $RSS_0 = overline(Vect(V))' overline(Vect(V))$.
  Также постойте матрицы
  $
    overline(Vect(Z)) = mat(
      delim: "[", op("vec")(overline(Vect(Psi))_1 times.o Vect(x)_1 tau_1)';
      op("vec")(overline(Vect(Psi))_2 times.o Vect(x)_2 tau_2)';
      dots.v;
      op("vec")(overline(Vect(Psi))_T times.o Vect(x)_T tau_T)'
    )
  $
  где $tau_t = t slash T$, и
  $
    overline(Vect(K)) = mat(
      delim: "[", op("vec")[partial (overline(Vect(Psi))'_1 overline(Vect(B))' Vect(x)_1) slash partial theta ]';
      op("vec")[partial (overline(Vect(Psi))'_2 overline(Vect(B))' Vect(x)_2) slash partial theta ]';
      dots.v;
      op("vec")[partial (overline(Vect(Psi))'_T overline(Vect(B))' Vect(x)_T) slash partial theta ]'
    )
  $

  Оцените регрессию $overline(Vect(V))$ на $(overline(Vect(K)),overline(Vect(Z)))$, где $N$ — степень разложения $g$ в ряд Тейлора.
  Получите остатки
  $overline(Vect(Xi))$ и рассчитайте $RSS_1 = overline(Vect(Xi))' overline(Vect(Xi))$.

+ Рассчитайте статистику
  $
    italic("LM")_n & = T tr {RSS^(- 1)_0 (RSS_0 - RSS_1)} = \
                   & = T(p - tr {RSS^(- 1)_0 RSS_1}) tilde chi^2 (m p^2 (k p + q))
  $

// END
#bibliography("/bibliography.bib")
