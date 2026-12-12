#set document(title: [Модели бинарного выбора: меры качества])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Для рассмотрения мер качества подгонки введем, для начала, способ расчета подобранных значений.
Носко отмечает #cite(<nosko2021ekonometrikaa>), что наиболее естественным является
$
  hat(y_i) = cases(
    1\, & F(vv(x)^prime_i vv(beta)) > 1/2\,,
    0\, & F(vv(x)^prime_i vv(beta)) lt.eq.slant 1/2
  )
$

Рассмотрим классическую формулу для коэффициента детерминации
$ R^2 = 1 - frac(sum^N_(i = 1)(y_i - hat(y)_i)^2, sum^N_(i = 1)(y_i - macron(y))^2) $
В рамках рассматриваемой нами модели нетрудно увидеть, что $macron(y) = display(frac(n_1, N))$, где $n_1$ — число наблюдений, для которых $y_i = 1$.
Если раскрыть в знаменателе скобки, то мы получим
$
  sum^N_(i = 1)(y_i - macron(y))^2 & = sum^N_(i = 1)y^2_i - 2 sum^N_(i = 1)y_i macron(y) + sum^N_(i = 1)macron(y)^2 = \
                                   & = n_1 - 2 macron(y) sum^N_(i = 1)y_i + N(frac(n_1, N))^2 = \
                                   & = n_1 - 2 frac(n^2_1, N) + frac(n^2_1, N) = frac(n_0 n_1, N)
$

Подставив это значение в формулу для $R^2$, получим коэффициент детерминации Эфрона #cite(<efron1978regression>)
$ R^2 = 1 - frac(N, n_0 n_1)sum^N_(i = 1)(y_i - hat(y)_i)^2 $

С другой стороны, вспомним, что рассматриваемые модели оцениваются при помощи метода максимального правдоподобия, поэтому хотелось бы как-то использовать этот факт.
В стандартной линейной регрессии @baguley2012online@pierse2021limited
#eqnum[$ R^2 = 1 - (frac(L_0, L))^(2 slash N) $] <eq-ch5-R2>
где $L$ — максимум функции правдоподобия для модели, а $L_0$ — максимум функции правдоподобия для модели, в которой единственным регрессором является константа.

Однако в моделях бинарного выбора
$L_0 lt.eq.slant L lt.eq.slant 1$, поэтому $R^2 lt.eq.slant 1 - L^(2 slash N)_0$,
и нам необходимо как-то перемасштабировать эту меру.

Крэгг и Улер #cite(<cragg1970demand>) предложили следующую меру
$ R^2_"pseudo" = frac(L^(2 slash N) - L^(2 slash N)_0, (1 - L^(2 slash N)_0) L^(2 slash N)), $
которая, на самом деле, представляет собой формулу @eq-ch5-R2, деленную на $1 - L^(2 slash N)_0$.

МакФадден #cite(<mcfadden1974measurement>) предложил другую меру
$ R^2_"McFadden" = 1 - frac(ln L, ln L_0) $

Разумеется, что можно использовать информационные критерии
$
   italic("AIC") & = - frac(2 L, N) + frac(2 p, N) \
   italic("BIC") & = - frac(2 L, N) + frac(p ln p, N) \
  italic("HQIC") & = - frac(2 L, N) + frac(2 p ln ln N, N)
$

// END
#bibliography("/bibliography.bib")
