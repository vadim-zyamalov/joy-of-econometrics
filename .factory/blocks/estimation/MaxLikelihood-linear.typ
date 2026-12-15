#set document(title: [ММП: линейная регрессия])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим пример оценивания линейной регрессии #cite(<magnus2021ekonometrika>).

Допустим, что мы ищем оценку параметров модели
$ y_t = beta_0 + beta_1 x_t + epsilon_t $

Предположим, что выполняются все предпосылки МНК, а также дополнительное предположение гауссовости случайных ошибок
$ epsilon_t sim "iid" N(0, sigma^2) $
что эквивалентно#footnote[В примере подразумевается детерминированность $x_t$, которую можно обойти применением условного метода максимального правдоподобия.]
$ y_t sim N(beta_0 + beta_1 x_t, sigma^2) $

Для решения данной задачи имеет смысл рассмотреть так называемый *условный метод максимального правдоподобия* #cite(<hamilton1994time>, supplement: [стр. 122]). Смысл метода заключается в том, что исходный набор наблюдений разбивается на две части, причем исследователя  интересует влияние одной части данных — в нашем случае $x_t$ — на условное матожидание других — $y_t$.
Плотность можно разложить следующим образом
$ f(y_t, x_t; Vect(theta), Vect(psi)) = f(y_t vert x_(t); Vect(theta)) f(x_(t); Vect(psi)) $
где $Vect(psi)$ — параметры распределения $x_t$.

В итоге функция правдоподобия примет вид
$
  L(Vect(theta) vert y_t, x_t) = 1/T sum^T_(t = 1) ln f(y_t vert x_(t); Vect(theta)) + 1/T sum^T_(t = 1) f(x_(t); Vect(psi))
$
Очевидно, что при поиске оптимального значения $hat(Vect(theta))$ максимизироваться будет только первая часть; вторая часть игнорируется.

Вернемся к примеру.
Запишем функцию правдоподобия
$
  L(beta_0, beta_1, sigma^2 vert y_1,...,y_T) = Pr(y_1, ..., y_T vert x_1, ..., x_T; beta_0, beta_1, sigma^2) = \
  = (2 pi)^(- T slash 2) (sigma^2)^(- T slash 2) exp (- frac(1, 2 sigma^2) sum^T_(t = 1) (y_t - beta_0 - beta_1 x_t)^2)
$
или
$
  & cal(L)(beta_0, beta_1, sigma^2) = \
  & = - T/2 ln (2 pi) - T/2 ln (sigma^2) - frac(1, 2 sigma^2) sum^T_(t = 1) (y_t - beta_0 - beta_1 x_t)^2
$

Найдем необходимые условия первого порядка максимизации функции
$
  lr(frac(partial cal(L), partial beta_0)|)_(Vect(theta) = hat(Vect(theta))) & = frac(1, hat(sigma)^2) sum^T_(t = 1) (y_t - hat(beta)_0 - hat(beta)_1 x_t) = 0 \
  lr(frac(partial cal(L), partial beta_1)|)_(Vect(theta) = hat(Vect(theta))) & = frac(1, hat(sigma)^2) sum^T_(t = 1) x_t (y_t - hat(beta)_0 - hat(beta)_1 x_t) = 0 \
  lr(frac(partial cal(L), partial sigma^2)|)_(Vect(theta) = hat(Vect(theta))) & = - T/2 frac(1, hat(sigma)^2) + frac(1, 2 hat(sigma)^4) sum^T_(t = 1) (y_t - hat(beta)_0 - hat(beta)_1 x_t)^2 = 0
$
Нетрудно заметить, что данные уравнения дают нам оценки
$
   hat(beta)_0 & = overline(y) - hat(beta)_1 overline(x) \
   hat(beta)_1 & = frac(sum (x_t - overline(x)) (y_t - overline(y)), sum (x_t - overline(x))^2) \
  hat(sigma)^2 & = 1/T sum e^2_t
$
То есть полученные оценки коэффициентов совпадают с МНК оценками.
При этом оценка $sigma^2$ оказывается состоятельной, но смещенной.

// END
#bibliography("/bibliography.bib")
