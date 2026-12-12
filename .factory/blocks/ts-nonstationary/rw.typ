#set document(title: [Нестационарные процессы])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

/ RW: Рассмотрим процесс *случайного блуждания*
  $ y_t = y_(t - 1) + epsilon_t #<rw> $
  который очевидным образом можно переписать в виде
  $ y_t = y_0 + limits(sum)^t_(i = 1) epsilon_i $

  #align(center)[#image("/fig/RW.pdf", width: 95%)]

  Данный процесс не является слабостационарным:
  + $Ex y_t = Ex (y_0 + limits(sum)^t_(i = 1)epsilon_i) = y_0 + limits(sum)^t_(i = 1)Ex epsilon_i = y_0$,
  + $Var y_t = Var [ limits(sum)^t_(i = 1)epsilon_i ] = t sigma^2_(epsilon)$,
  + $Cov (y_t,y_(t - s)) = Ex [ limits(sum)^t_(i = 1)epsilon_i limits(sum)^(t - s)_(j = 1)epsilon_j ] = (t - s) sigma^2_(epsilon)$.

  Из последнего пункта видно, что
  $
    rho_(s,t) = frac(Cov (y_t,y_(t - s)), sqrt(Var y_t Var y_(t - s))) = frac(t - s, sqrt(t(t - s))) = sqrt(frac(t - s, t)) = sqrt(1 - s/t)
  $
  то есть при увеличении размера выборки до бесконечности автокорреляции стремятся к единице.

/ RWD: Рассмотрим процесс *случайного блуждания с дрейфом*
  $ y_t = a_0 + y_(t - 1) + epsilon_t $
  который очевидным образом можно переписать в виде
  $ y_t = y_0 + a_0 t + limits(sum)^t_(i = 1) epsilon_i #<rwd> $

  Данный процесс не является слабостационарным:
  + $Ex y_t = Ex (y_0 + a_0 t + limits(sum)^t_(i = 1)epsilon_i) = y_0 + a_0 t + a_0 t + limits(sum)^t_(i = 1)Ex epsilon_i = y_0 + a_0 t$,
  + $Var y_t = Var [ limits(sum)^t_(i = 1)epsilon_i ] = t sigma^2_(epsilon)$,
  + $Cov (y_t,y_(t - s)) = Ex [ limits(sum)^t_(i = 1)epsilon_i limits(sum)^(t - s)_(j = 1)epsilon_j ] = (t - s) sigma^2_(epsilon)$.

/ TS: Рассмотрим процесс *стационарный вокруг детерминированного тренда*
  $ y_t = d(t) + epsilon_t #<ts> $
  где $d(t)$ --- детерминированный тренд.

  Данный процесс не является слабостационарным:
  + $Ex y_t = Ex (d(t) + epsilon_t) = d(t)$,
  + $Var y_t = Ex [ y_t - d(t) ] = sigma^2_(epsilon)$,
  + $Cov (y_t, y_(t - s)) = Ex [ epsilon_t epsilon(t-s) ] = 0$.

Процессы типа случайного блуждания, имеющие характеристический корень, равный 1, называются *DS*-рядами#footnote[Стационарными в разностях.], так как для того, чтобы привести их в слабостационарное состояние нужно взять *первую разность*
$ Delta y_t := y_t - y_(t-1) $
Действительно, если взять, для примера, процесс @rw
$
            y_t & = y_(t-1) + epsilon_t \
  y_t - y_(t-1) & = (1 - L) y_t = Delta y_t = epsilon_t
$
то видно, что приведя его к первым разностям мы получим слабостационарный процесс $epsilon_t$.

Процессы, подобные @ts, называются *TS*-рядом#footnote[Стационарным вокруг тренда]; для приведения его к слабостационарному виду достаточно вычесть из него тренд:
$ y_t - d(t) = epsilon_t $

Важно использовать правильный метод приведения ряда к стационарному виду.
Пусть мы имеем DS-ряд с ярко выраженным линейным трендом, например RWD, и пытаемся детрендировать его.
RWD, как уже было показано в @rwd, имеет вид
$ y_t = y_0 + a_0 t + limits(sum)^t_(i = 1) epsilon_i $
где легко увидеть линейный тренд $y_0 + a_0 t$ и *стохастический тренд* $limits(sum)^t_(i = 1) epsilon_i$.
Вычтя из ряда линейный тренд мы получим
$ tilde(y)_t = y_t - y_0 - a_0 t = limits(sum)^t_(i = 1) epsilon_i $
то есть случайное блуждание.

С другой стороны, пусть мы имеем TS-ряд
$ y_t = alpha + beta t + epsilon_t $
где $epsilon_t sim "WN"$.
Если взять первую разность этого процесса, то мы получим
$
  Delta y_t & = alpha + beta t + epsilon_t - alpha - beta (t - 1) epsilon_(t-1) = \
            & = beta + epsilon_t - epsilon_(t-1)
$
Данный процесс, конечно, будет слабостационарным, однако он также будет необратимым.
Более того, при *передифференцировании* возможно появление ложной сезонности в полученном ряде.
