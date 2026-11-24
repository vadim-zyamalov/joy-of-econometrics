#set document(title: [Регрессия с бинарной объясняющей переменной])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим вопрос интерпретации коэффициента при бинарной переменной, то есть принимающей два значения: 0 и 1.
Для этого предположим, что в нашей выборке размера $n$ переменная $X_i in {0, 1}$, причем число единиц равно $n_1$.

Рассмотрим модель следующего вида
$ Y_i = beta_0 + beta_1 X_i + u_i $

Нетрудно увидеть, что $sum_(i=1)^n X_i = n_1$, и $macron(X) = n_1 / n$.
Также очевидно, что $sum_(i=1)^n X^2_i = n_1$.
Тогда
$
  sum_(i = 1)^n (X_i - macron(X))^2 & = sum_(i = 1)^n X_i^2 - n macron(X) =\
  & = n_1 - n n_1^2 / n^2 = frac(n_1 (n - n_1), n) = frac(n_0 n_1, n) \
  sum_(i = 1)^n (X_i - macron(X))^2 & = sum_(i = 1)^n X_i^2 - n macron(X) =\
  & = n_1 - n n_1^2 / n^2 = frac(n_1 (n - n_1), n) = frac(n_0 n_1, n) \
  sum_(i = 1)^n (X - macron(X))(Y_i - macron(Y)) & = sum_(i = 1)^n X_i (Y_i - macron(Y)) =\
  & = sum_(i = 1)^n X_i Y_i - macron(Y) sum_(i = 1)^n X_i = sum_(i = 1)^n X_i Y_i - n_1 macron(Y) =\
  & = n_1 macron(Y)_1 - n_1 macron(Y)
$
где $macron(Y)_1$ --- выборочное среднее $Y_i$, соответствующих $X_i = 1$.

Тогда имеем
$
  hat(beta)_1 & = frac(n_1 (macron(Y)_1 - macron(Y)), n_0 n_1\/n) = n / n_0 (macron(Y)_1 - macron(Y)) =\
  & = n / n_0 autolr(macron(Y)_1 underbrace(- n_1 / n macron(Y)_1 - n_0 / n macron(Y)_0, macron(Y) = 1 / n (sum_(X_i = 1) Y_i + sum_(X_i = 0) Y_i))) = macron(Y)_1 - macron(Y)_0 \
  hat(beta)_0 & = macron(Y) - hat(beta)_1 macron(X) = macron(Y) - (macron(Y)_1 - macron(Y)_0) n_1 / n =\
  & = n_1 / n macron(Y)_1 + n_0 / n macron(Y)_0 - n_1 / n macron(Y)_1 + n_1 / n macron(Y)_0 = macron(Y)_0
$

То есть в такой модели оценка свободного члена равна выборочному среднему $Y_i$ для $X_i = 0$;
это значение можно интерпретировать как "базовый" случай.
Оценка коэффициента при $X_i$ равна разнице выборочных средних $Y_i$ для "небазового" и "базового" уровней.

// END
