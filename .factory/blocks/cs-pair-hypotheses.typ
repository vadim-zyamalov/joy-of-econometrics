#set document(title: [Парная регрессия: тестирование гипотез])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

После оценивания модели и проверки того, что получаемые оценки *BLUE*, нам бы хотелось бы протестировать некоторые гипотезы относительно *истинных* значений параметров генеральной совокупности.

Допустим, мы хотим проверить утверждение, что истинное значение $beta_1$ равно некоторому значению $beta_(1,0)$;
то есть протестировать нулевую гипотезу $ H_0 : beta_1 = beta_(1, 0) $ против
- двухсторонней альтернативы $H_a : beta_1 eq.not beta_(1, 0)$ или
- левосторонней альтернативы $H_a : beta_1 < beta_(1, 0)$ или
- правосторонней альтернативы $H_a : beta_1 > beta_(1, 0)$.

Тестирование данной гипотезы проводится при помощи t-теста, о котором вы можете почитать в ликбезе про тестирование гипотез.
Для проведения теста нам нужно получить оценки стандартных ошибок оценок коэффициентов.
Их можно получить при помощи следующих формул:
$
  hat(italic("Var"))(hat(beta)_1 vert X_1\,dots.h) & = underbrace(frac(s_u^2, sum_(i = 1)^n (X_i - macron(X))^2), sigma_u^2 = upright("const")) = underbrace(1 / n times frac(frac(1, n - 2) sum_(i = 1)^n (X_i - macron(X))^2 hat(u)_i^2, [1 / n sum_(i = 1)^n (X_i - macron(X))^2]^2), sigma_u^2 eq.not upright("const"))
$
#proof[$
    hat(beta)_1 - beta_1 & = sum_i hat(a)_i u_i\
    Var [hat(beta)_1 vert X_1, dots.h] & = Ex [(hat(beta)_1 - beta_1)^2 vert X_1, dots.h] = E [sum_i hat(a)_i u_i] =\
    & = sigma_u^2 sum_i hat(a)_i^2 = sigma_u^2 sum frac((X_i - macron(X))^2, sum (X_i - macron(X))^2) = frac(sigma_u^2, sum (X_i - macron(X))^2)
  $ #qedhere]

$
  hat(italic("Var"))(hat(beta)_0 vert X_1, dots.h) & = underbrace(frac((1 / n sum_(i = 1)^n X_i^2) s_u^2, sum_(i = 1)^n (X_i - macron(X))^2), sigma_u^2 = upright("const")) = underbrace(1 / n times frac(frac(1, n - 2) sum_(i = 1)^n hat(H)_i^2 hat(u)_i^2, [1 / n sum_(i = 1)^n hat(H)_i^2]^2), sigma_u^2 eq.not upright("const"))\
  hat(H)_i & = 1 - frac(macron(X), 1 / n sum_(i = 1)^n X_i^2) X_i
$
#proof[$
    Var [hat(beta)_0 vert X_1 \, dots.h] & = Var [macron(Y) - hat(beta)_1 macron(X) vert X_1, dots.h] =\
    & = Var_X macron(Y) + macron(X) Var_X hat(beta)_1 + 2 Cov_X (macron(Y) \, macron(beta)_1) = bigast \
    Var_X macron(Y) & = Var_X [1 / n sum (beta_0 + beta_1 X_i + u_i)] = 1 / n^2 Var_X (sum u_i) = 1 / n sigma_u^2\
    Cov_X (macron(Y) \, macron(beta)_1) & = 1 / n Cov_X [sum Y_i \, sum hat(a)_i Y_i] =\
    & = 1 / n sum sum hat(a)_i underbrace(Cov_X [Y_i, Y_j], =0\, med i eq.not j) = sigma_Y^2 sum hat(a)_i = 0\
    bigast & = sigma_u^2 [1 / n + frac(macron(X), sum (X_i - macron(X))^2)] = sigma_u^2 frac(sum (X_i - macron(X))^2 + n macron(X), n sum (X_i - macron(X))^2) =\
    & = sigma_u^2 frac(sum X_i^2, n sum (X_i - macron(X))^2)
  $ #qedhere]

= Доверительный интервал для $Delta Y$

В соответствии с интерпретацией коэффициента наклона регрессии, при изменении $X$ на $Delta X$ $Y$ изменяется на $beta_1 Delta X$.
Доверительный интервал для изменения $Delta Y$ равен
$ [(hat(beta)_1 - SE hat(beta)_1 times t^"crit") Delta X; (hat(beta)_1 + SE hat(beta)_1 times t^"crit") Delta X] $

// END
