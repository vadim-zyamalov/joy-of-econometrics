#set document(title: [Модели бинарного выбора: порядковые])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Предположим, что
$
  y_i = cases(
    1\, & quad y^(*)_i lt.eq.slant gamma_(i\,1)\,,
    dots.v & quad dots.v,
    k\, & quad gamma_(i\,k - 1)< y^(*)_i lt.eq.slant gamma_(i\,k)\,,
    dots.v & quad dots.v,
    K\, & quad gamma_(i\,K - 1)< y^(*)_i
  )
$
где $gamma_(i,1) < ... < gamma_(i,k) < ... < gamma_(i,K - 1)$ — пороговые значения, в общем случае ненаблюдаемые.

Для простоты предположим, что пороговые значения одинаковы для всех наблюдений, то есть $gamma_(i,k) = gamma_k, forall i$.
Для возможности идентификации всех параметров модели обычно также вводится нормализация $Var[u_i] = 1$, а также $gamma_1 = 0$.

В этом случае имеем вероятности
$
  Pr (y_i = 1) & = Pr (y^(*)_i lt.eq.slant 0) = F(- vv(x)^prime_i vv(beta)), \
  Pr (y_i = 2) & = Pr (0 < y^(*)_i lt.eq.slant gamma_2) = F(gamma_2 - vv(x)^prime_i vv(beta)) - F(- vv(x)^prime_i vv(beta)), \
  Pr (y_i = 3) & = Pr (gamma_2< y^(*)_i lt.eq.slant gamma_3) = F(gamma_3 - vv(x)^prime_i vv(beta)) - F(gamma_2 - vv(x)^prime_i vv(beta)), \
  ...
$
на основе которых можно записать функцию правдоподобия
$
  L = product_(y_i = 1) Pr (y_i = 1)... product_(y_i = K) Pr (y_i = K)
$
