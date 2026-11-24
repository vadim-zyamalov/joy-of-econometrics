#set document(title: [ADF: альтернативный вывод])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим лаговый полином $A(L)$ порядка $p$
$ 1 - a_1 L - ...- a_p L^p $
Найдем его разложение на элементарные полиномы
$
  A (L) = (1 - pi_1 L) ... (1 - pi_p L) = bigast
$

Пусть $abs(pi_i) < 1, i in { 2,...,p }$.
Тогда разложение выше представимо в виде
$
  bigast & = (1 - pi_1 L) (1 - xi_1 L - ...- xi_(p - 1)L^(p - 1)) = \
         & = (1 - pi_1 L) - xi_1 L(1 - pi_1 L) - ...- xi_(p - 1)L^(p - 1)(1 - pi_1 L) = bigast
$

Воспользуемся "методом Тараса Бульбы", прибавив и вычтя $L$ из выражения выше,
$ bigast= (1 - L) - (pi_1 - 1) L - xi_1 L(1 - pi_1 L) - ...- xi_(p - 1)L^(p - 1)(1 - pi_1 L) $
Подставив полученное выражение в исходный процесс, получим
$
  Delta y_t = underbrace((pi_1 - 1), rho) y_(t - 1) + xi_1 (1 - pi_1 L) y_(t - 1) + ...+ xi_(p - 1)(1 - pi_1 L) y_(t - p + 1) + epsilon_t
$

Если процесс имеет единичный корень, то $pi_1 = 1$, и
$ Delta y_t = limits(rho)_(= 0) y_(t - 1) + xi_1 Delta y_(t - 1) + ...+ xi_(p - 1)Delta y_(t - p) + epsilon_t $
