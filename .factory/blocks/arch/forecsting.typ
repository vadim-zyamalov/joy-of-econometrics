#set document(title: [Прогнозирование])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Прогноз условной дисперсии на один шаг вперед получить легко (рассмотрим пример GARCH(1,1)) :
$ h_(t + 1) = omega + alpha_1 epsilon^2_t + beta_1 h_t $

Прогноз на $j$ шагов вперед построить несклько сложнее.
Для начала отметим, что
$
  Ex_t epsilon^2_(t + j) = Ex_t (h_(t + j) nu^2_(t + j)) = Ex_t (h_(t + j)) Ex_t (nu^2_(t + j)) = Ex_t (h_(t + j))
$
При этом
$ Ex_t h_(t + j) = omega + Ex_t epsilon^2_(t + j - 1) + beta_1 Ex_t h_(t + j - 1) $

Если совместить эти два выражения, то получим
$
  Ex_t h_(t + j) = omega + (alpha_1 + beta_1) Ex_t h_(t + j - 1) limits(->)_(j -> infinity) frac(omega, 1 - alpha_1 - beta_1) #<GARCH-1-1-F>
$

Аналогично можно показать, что для ARCH($q$)
$ Ex_t h_(t + j) limits(->)_(j -> infinity) frac(omega, 1 - sum^q_(i = 1) alpha_i) = frac(omega, 1 - alpha (1)) $
а для GARCH(p,q) #cite(<bollerslev1986generalized>)
$
  Ex_t h_(t + j) limits(->)_(j -> infinity) frac(omega, 1 - sum^q_(i = 1) alpha_i - sum^p_(i = 1) beta_i) = frac(omega, 1 - alpha (1) - beta (1)) #<eq-GARCH-LR>
$

// END
#bibliography("/bibliography.bib")
