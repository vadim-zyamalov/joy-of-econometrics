#set document(title: [Цензурированные модели])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим задачу, которую решал Тобин #cite(<tobin1958estimation>): он исследовал расходы домохозяйств на покупку автомобиля.
Для некоторых семей эти расходы были равны 0, то есть был отказ от покупки автомобиля.
$ p_i = cases(p^(*)_i &" если семья имеет автомобиль", 0 &" иначе") $
#align(center)[#image("/fig/tobit_censored.pdf")]

В этом случае оценки регрессий расходов на доходы будут смещенными и несостоятельными: подобранное значение в модели регрессии показывает цену, которую семья готова заплатить на своем уровне доходов, однако нулевое значение может означать, что на рынке просто _нет_ автомобилей по такой цене.

Предположим, что i-я семья покупает автомобиль по цене $p^(*)_i$ если последняя превышает минимально возможную стоимость $gamma$ автомобиля на рынке (первичном и вторичном), т.е. если $p^(*)_i > gamma$. Для остальных семей известно, что $p^(*)_i <= gamma$. Такие данные называют "цензурированными" на уровне $gamma$, причем наблюдаемой является переменная
$ p^c_i = cases(p^(*)_i &" если " p^(*)_i > gamma, gamma &" если " p^(*)_i <= gamma) $
Данную переменную можно скорректировать на значение $gamma$ и получить
$
  y_t = cases(p^(*)_i - gamma &" если " p^(*)_i > gamma, 0 &" если " p^(*)_i <= gamma) = cases(y^(*)_i &" если " y^(*)_i > 0, 0 &" если " y^(*)_i <= 0)
$
где $y^(*)_i$ --- латентная переменная, для которой можно построить *стандартную тобит-модель*

$
                  vv(y)^(*) & = vv(X) vv(beta) + vv(u) #<eq-ch5-ystar.reg> \
  Ex (y^(*)_i vert vv(x)_i) & = vv(x)^prime_i vv(beta) \
                      y^*_i & tilde.op N (vv(x)^prime_i vv(beta), sigma^2)
$

= Усеченная регрессия

Предположим, что для расчетов используются только те наблюдения, для которых $y_i > 0$
$ vv(y) = vv(X) vv(beta) + vv(u) $

В такой модели для $w>0$ имеем
$
  Pr (y_i <= w) & = Pr (y^*_i <= w vert y^*_i > 0) = (Pr (0 < y^*_i <= w)) / (Pr (y^*_i > 0)) \
  Pr (0 < y^*_i <= w) & = Pr ((-vv(x)^prime_i vv(beta))/sigma < (y^*_i - vv(x)^prime_i vv(beta))/sigma <= (w - vv(x)^prime_i vv(beta))/sigma) = \
  & = Phi ((w-vv(x)^prime_i vv(beta))/sigma) - Phi ((-vv(x)^prime_i vv(beta))/sigma) \
  Pr (y^*_i > 0) & = 1 - Pr ((y^*_i - vv(x)^prime_i vv(beta))/sigma <= (-vv(x)^prime_i vv(beta))/sigma) = 1 - Phi ((-vv(x)^prime_i vv(beta))/sigma) = Phi ((vv(x)^prime_i vv(beta))/sigma)
$

Отсюда можно найти, что @nosko2021ekonometrikaa @magnus2021ekonometrika
$
  p_y (w) = (dif Pr (y_i <= w)) / (dif w) = 1/sigma frac(phi((w - vv(x)^prime_i vv(beta))/sigma), Phi ((vv(x)^prime_i vv(beta))/sigma))
$
$
  Ex (y_i vert vv(x)_i) & = integral_0^oo w p_y (w) dif w = \
  & = 1/(sigma Phi ((vv(x)^prime_i vv(beta))/sigma)) integral_0^oo w phi((w - vv(x)^prime_i vv(beta))/sigma) dif w
$
#text(size: 10pt)[
  $
    integral_0^oo w phi((w - vv(x)^prime_i vv(beta))/sigma) dif w & = vv(x)^prime_i vv(beta) integral_0^oo phi((w - vv(x)^prime_i vv(beta))/sigma) dif w + sigma integral_0^oo (w - vv(x)^prime_i vv(beta))/sigma phi((w - vv(x)^prime_i vv(beta))/sigma) dif w = \
    & = sigma vv(x)^prime_i vv(beta) integral_(-vv(x)^prime_i vv(beta) slash sigma)^oo phi(t) dif t + sigma^2 integral_(-vv(x)^prime_i vv(beta) slash sigma)^oo t phi(t) dif t = \
    & = sigma vv(x)^prime_i vv(beta) [1 - Phi(-(vv(x)^prime_i vv(beta))/sigma)] + sigma^2/sqrt(2 pi) integral_(-vv(x)^prime_i vv(beta) slash sigma)^oo t exp{-t^2/2} dif t \
    & = vv(x)^prime_i vv(beta) sigma Phi((vv(x)^prime_i vv(beta))/sigma) - sigma^2/(sqrt(2 pi)) lr(exp{-t^2/2}|)^oo_(-vv(x)^prime_i vv(beta) slash sigma) = \
    & = vv(x)^prime_i vv(beta) sigma Phi((vv(x)^prime_i vv(beta))/sigma) + sigma^2/sqrt(2 pi) exp{-(-vv(x)^prime_i vv(beta) slash sigma)^2/2} = \
    & = vv(x)^prime_i vv(beta) sigma Phi((vv(x)^prime_i vv(beta))/sigma) + sigma^2 phi(-(vv(x)^prime_i vv(beta))/sigma)
  $
]
Откуда
$
  Ex (y_i vert vv(x)_i) = vv(x)^prime_i vv(beta) + sigma frac(phi((vv(x)^prime_i vv(beta))/sigma), Phi((vv(x)^prime_i vv(beta))/sigma)) > vv(x)^prime_i vv(beta) #<eq-ch5-EYt>
$

= Учет нулевых значений

Ту же модель можно оценить и иным способом, учитывая неполные наблюдения.
Объясняемой переменной в рамках данного подхода будет
$
  y_t = cases(
    vv(x)^prime_i vv(beta) & " если " vv(x)^prime_i vv(beta) + u_i > 0,
    0 & " если " vv(x)^prime_i vv(beta) + u_i <= 0,
  )
$

В этом случае имеем, что
$
  Pr (y_i = 0 vert vv(x)_i) & = Pr (u_i <= -vv(x)^prime_i vv(beta)) = Phi (-(vv(x)^prime_i vv(beta))/sigma) = 1 - Phi ((vv(x)^prime_i vv(beta))/sigma) \
  Pr (y_i > 0 vert vv(x)_i) & = Phi ((vv(x)^prime_i vv(beta))/sigma) \
  Pr (y_i <= w vert vv(x)_i) & = Pr ((y_i - vv(x)^prime_i vv(beta))/sigma <= (w - vv(x)^prime_i vv(beta))/sigma) = Phi((w - vv(x)^prime_i vv(beta))/sigma)
$

Отсюда мы можем найти математическое ожидание $y_i$:
$
  Ex (y_i vert vv(x)_i) & = 0 times Pr (y_i = 0 vert vv(x)_i) + integral_0^oo w phi((w - vv(x)^prime_i vv(beta))/sigma) dif w times Pr (y_i > 0 vert vv(x)_i) = \
  & = integral_0^oo w phi((w - vv(x)^prime_i vv(beta))/sigma) dif w times Phi((vv(x)^prime_i vv(beta))/sigma) = \
  & = [vv(x)^prime_i vv(beta) + sigma frac(phi((vv(x)^prime_i vv(beta))/sigma), Phi((vv(x)^prime_i vv(beta))/sigma))] times Phi((vv(x)^prime_i vv(beta))/sigma) #<eq-ch5-EY>
$

Из полученного выражения понятно, что оценка модели
#eqnum[$ vv(y) = vv(x)^prime_i vv(beta) + vv(u) $] <eq-ch5-y.reg>
будет смещена и несостоятельна, так как $Ex (vv(u)) != 0$.

На следующем рисунке это наглядно показано.
Черные и серые закрашенные кружки обозначают наблюдения $(x_i,y^(*)_i)$, незакрашенные кружки показывают цензурированные наблюдения $(x_i,0)$ для $y^(*)_i< 0$.
Черная штриховая линия показывает "истинную" линию регрессии @eq-ch5-ystar.reg, красная линия — подобранную линию регрессии @eq-ch5-y.reg, а синяя — график $Ex (y_i vert vv(x)_i)$, построенный по формуле @eq-ch5-EY.
Видно, что красная линия смещена относительно истинной линии.
Синяя линия, в свою очередь, по мере удаления от области с цензурированными значениями стремится к истинной линии.
#align(center)[#image("/fig/tobit.pdf")]

Для получения оценок следует воспользоваться методом максимального правдоподобия.
Функция правдоподобия имеет вид
$
  L= product_(y_i = 0)[ 1 - Phi (frac(vv(x)^prime_i vv(beta), sigma)) ] product_(y_i> 0)frac(1, sqrt(2 pi sigma^2))exp { - frac((y_i - vv(x)^prime_i vv(beta))^2, 2 sigma^2) }
$

Предельный эффект объясняющих факторов будет равен
$
  frac(partial Ex (y_i vert vv(x)_i), partial vv(x)_i) = Phi (frac(vv(x)^prime_i vv(beta), sigma)) vv(beta)
$

Усеченные модели

Рассмотрим еще один вариант: ситуацию, когда при определенных условиях наблюдения вообще недоступны.
Представим себе обычную модель
$ vv(y) = vv(X) vv(beta) + vv(u), vv(u) tilde.op N (vv(0),sigma^2 vv(I)) $
и пусть нам доступны только те наблюдения, для которых $y_i> a$.
Тогда из @eq-ch5-EYt следует
$
  Ex (y_i vert y_i > a) & = vv(x)^prime_i vv(beta) + sigma frac(
                            phi (frac(a - vv(x)^prime_i vv(beta), sigma)),
                            Phi (frac(a - vv(x)^prime_i vv(beta), sigma))
                          ) = \
                        & = vv(x)^prime_i vv(beta) + sigma lambda (frac(a - vv(x)^prime_i vv(beta), sigma))
$
то есть если для данной урезанной выборки оценить модель при помощи МНК, то оценки будут смещены, поскольку мы получим, что $Ex (u_i vert vv(x)_i) = sigma lambda (...)$.
Поэтому состоятельные оценки можно получить при помощи метода максимального правдоподобия
$
  Pr (y_i vert y_i> a) & = 1/sigma frac(phi (frac(y_i - vv(x)^prime_i vv(beta), sigma)), 1 - Phi (frac(a - vv(x)^prime_i vv(beta), sigma))) \
  L & = frac(1, sigma^N)[ 1 - Phi (frac(a - vv(x)^prime_i vv(beta), sigma)) ]^N product_i frac(1, sqrt(2 pi sigma^2))exp { - frac((y_i - vv(x)^prime_i vv(beta))^2, 2 sigma^2) }
$

// END
#bibliography("/bibliography.bib")
