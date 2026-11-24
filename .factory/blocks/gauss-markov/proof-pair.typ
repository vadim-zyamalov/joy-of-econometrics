#set document(title: [Парная регрессия: теорема Гаусса-Маркова])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Ранее мы рассмотрели три предпосылки МНК для парной линейной регрессии.
Напомним:
+ $Ex (u_i vert X_i) = 0$;
+ $(Y_i, X_i) tilde.op "iid"$;
+ $Y_i$ и $X_i$ имеют конечные четвертые моменты --- большие выбросы маловероятны.

При выполнении этих предпосылок МНК оценки коэффициентов регрессии на больших выборках имеют асимптотическое нормальное распределение.
На маленьких выборках для нормального распределения оценок коэффициентов требуется нормальность распределения случайных ошибок.

Следующая теорема дает нам условия, при выполнении которых полученные оценки коэффициентов парной линейной регрессии будут "хорошими".

#theorem[Гаусса-Маркова][
  Рассмотрим уравнение $Y_i = beta_0 + beta_1 X_i + u_i$.
  Если для всех $i, j = 1, dots, n$ выполняются *условия Гаусса-Маркова*:
  + $Ex [u_i vert X_1, dots, X_n] = 0$,
  + $Var [u_i vert X_1, dots, X_n] = sigma_u^2 < oo$,
  + $Cov [u_i, u_j vert X_1, dots, X_n] = 0, quad i eq.not j$,\
  то МНК оценка $hat(beta)_1$ вляется наилучшей (эффективной) линейной несмещенной оценкой (*BLUE*).
]

Перечисленные выше условия Гаусса-Маркова вытекают из предположений МНК:
+ Первое условие Гаусса-Маркова следует из первых двух предположений МНК.
  Действительно, второе условие влечет независимость $u_i$ от $X_1,dots, X_n$, поскольку $ u_i = Y_i - beta_0 - beta_1 X_i $ и все наблюдения независимы.
  Поэтому
  $ Ex [u_i vert X_i] = Ex [u_i vert X_1, dots, X_n] = 0 $
+ Второе условие Гаусса-Маркова следует из второго предположения МНК и _дополнительного_ предположения о *гомоскедастичности* ошибок.

  Случайная ошибка $u_i$ называется *гомоскедастичной*, если $forall i, med Var[u_i vert X_i] = "const"$.
  В противном случае ошибка называется *гетероскедастичной*.
+ Третье условие Гаусса-Маркова следует из второго предположения МНК.

#proof[
  Для доказательства теоремы необходимо определить, какие оценки мы будем называть линейными.

  / Линейная оценка: оценка, имеющая вид $sum_(i=1)^n a_i Y_i$, где $a_i$ --- коэффициенты, *не зависящие* от $Y_i$.

  Вспомним, что
  $ hat(beta)_1 = frac(sum_(i = 1)^n (Y_i - macron(Y))(X_i - macron(X)), sum_(i = 1)^n (X_i - macron(X))^2) = bigast $
  Раскроем первую скобку в числителе и получим, что
  $
    bigast = frac(sum_(i = 1)^n (X_i - macron(X))Y_i - macron(Y) sum_(i = 1)^n (X_i - macron(X)), sum_(i = 1)^n (X_i - macron(X))^2) = bigast
  $
  Так как $sum_(i=1)^n (X_i - macron(X)) = 0$, то
  $
    bigast = frac(sum_(i = 1)^n (X_i - macron(X))Y_i, sum_(i = 1)^n (X_i - macron(X))^2) = sum_(i = 1)^n frac(X_i - macron(X), sum_(i = 1)^n (X_i - macron(X))^2) Y_i = sum_(i = 1)^n hat(a)_i Y_i
  $
  где $hat(a)_i = frac(X_i - macron(X), sum_(i = 1)^n (X_i - macron(X))^2)$.
  Тем самым мы показали, что $hat(beta)_1$ --- линейная оценка.

  Докажем условную несмещенность $hat(beta)_1$.
  Требуется показать, что $Ex (hat(beta)_1 vert X_1, dots.h, X_n) = beta_1$.
  $
    Ex [hat(beta)_1 vert X_1, dots.h, X_n) & = Ex [beta_1 + frac(sum_(i = 1)^n (X_i - macron(X))u_i, sum_(i = 1)^n (X_i - macron(X))^2) vert X_1, dots.h, X_n] =\
    & = beta_1 + Ex [frac(sum_(i = 1)^n (X_i - macron(X)) u_i, sum_(i = 1)^n (X_i - macron(X))^2) vert X_1, dots.h, X_n] =\
    & = beta_1 + frac(sum_(i = 1)^n (X_i - macron(X)) Ex [u_i vert X_1, dots.h, X_n], sum_(i = 1)^n (X_i - macron(X))^2) =\
    & = beta_1 quad "по 1 условию Г.-М."
  $

  Покажем, что МНК оценка $hat(beta)_1$ является самой эффективной среди всех линейных условно насмещенных оценок.
  Рассмотрим $tilde(beta)_1 = sum_(i=1)^n tilde(a)_i Y_i$ --- *произвольную* линейную условно несмещенную оценку $beta_1$.
  Имеем
  $
    tilde(beta)_1 & = beta_0 sum_(i = 1)^n tilde(a)_i + beta_1 sum_(i = 1)^n tilde(a)_i X_i + sum_(i = 1)^n tilde(a)_i u_i arrow.r.double\
    Ex [tilde(beta)_1 vert X_1, dots.h] & = beta_0 underbrace(sum_(i = 1)^n tilde(a)_i, = 0) + beta_1 underbrace(sum_(i = 1)^n tilde(a)_i X_i, = 1) = beta_1
  $
  В общем случае, для выполнения последнего равенства необходимо выполнение $sum_(i=1)^n tilde(a)_i = 0$ и $sum_(i=1)^n tilde(a)_i X_i = 1$.
  В силу произвольности выбранной оценки данные равенства справедливы для любой линейной условно несмещенной оценки, в том числе и МНК оценки $hat(beta)_1$.

  Найдем дисперсию $tilde(beta)_1$:
  $
    tilde(beta)_1 - beta_1 & = sum_(i = 1)^n tilde(a)_i u_i\
    Var [tilde(beta)_1 vert X_1, dots.h] & = Var [sum_(i = 1)^n tilde(a)_i u_i vert X_1, dots.h] =\
    & = sum_(i = 1)^n sum_(j = 1)^n tilde(a)_i tilde(a)_j Cov [u_i, u_j vert X_1, dots.h] =\
    & = sigma_u^2 sum_(i = 1)^n tilde(a)_i^2 quad "по 2 и 3 условиям Г.-М."
  $

  Предположим, что $tilde(a)_i = hat(a)_i + d_i$, где $hat(a)_i$ --- линейные веса МНК оценки $hat(beta)_1 = sum_(i=1)^n hat(a)_i Y_i$.
  Тогда
  $
    sum_(i = 1)^n tilde(a)_i^2 & = sum_(i = 1)^n hat(a)_i + sum_(i = 1)^n d_i^2 + 2 sum_(i = 1)^n hat(a)_i d_i\
    sum_(i = 1)^n hat(a)_i d_i & = sum_(i = 1)^n frac((X_i - macron(X)) d_i, sum_(i = 1)^n (X_i - macron(X))^2) =\
    & = frac(sum_(i = 1)^n X_i d_i - macron(X) sum_(i = 1)^n d_i, sum_(i = 1)^n (X_i - macron(X))^2) =\
    & = frac(sum_(i = 1)^n tilde(a)_i X_i - sum_(i = 1)^n hat(a)_i X_i - macron(X) (sum_(i = 1)^n tilde(a)_i - sum_(i = 1)^n hat(a)_i), sum_(i = 1)^n (X_i - macron(X))^2) = 0\
    Var [tilde(beta)_1 vert X_1, dots.h] & = sigma_u^2 sum_(i = 1)^n tilde(a)_i^2 = sigma_u^2 sum_(i = 1)^n hat(a)_i^2 + sigma_u^2 sum_(i = 1)^n d_i =\
    & = Var[hat(beta)_1 vert X_1, dots.h] + sigma_u^2 sum_(i = 1)^n d_i > Var[hat(beta)_1 vert X_1, dots.h] quad upright("если") thick tilde(beta)_1 eq.not hat(beta)_1
  $
  Последнее неравенство следует из того, что если $tilde(beta)_1 eq.not hat(beta)_1$ и $tilde(a)_i = hat(a)_i + d_i$, то $exists i : d_i eq.not 0 arrow.l.r.double sum_(i = 1)^n d_i^2 > 0$.
]

// END
