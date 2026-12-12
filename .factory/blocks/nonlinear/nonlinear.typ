#set document(title: [Нелинейные модели])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Нелинейность в регрессионных моделях обычно появляется двумя путями:
+ $Y$ является нелинейной функцией от $X$.
+ $X$ по-разному влияет на $Y$ в зависимости от третьей переменной $Z$.

#align(center)[#image("/fig/nonlinear.pdf")]

Предположим, что кривая имеет больший наклон при небольших значениях доходов, и меньший — при более высоких; например, квадратичная зависимость:
#eqnum[$italic("TestScore")_(i)= beta_(0)+ beta_1 italic("Income")_(i)+ beta_2 italic("Income")^2_(i)+ u_i$] <eq-10.1>
Здесь $Ex (italic("TestScore") vert italic("Income"))= beta_(0)+ beta_1 italic("Income")_(i)+ beta_2 italic("Income")^2_i$ --- квадратичная функция, а @eq-10.1 --- обычная множественная регрессия!

Для тестирования нелинейности, то есть для тестирования следующего набора гипотез
$
  H_0 & : #text[линейная модель] \
  H_a & : #text[нелинейная модель]
$
достаточно представить их в виде
$
  H_0 & : beta_(2)= 0 \
  H_a & : beta_(2)!= 0
$

= Общий вид функции нелинейной теоретической регрессии

$ Y_(i)= f(X_(1 i),...,X_(k i))+ u_i, i = 1,...,n $
где
$f(X_(1 i),...,X_(k i))$ — *теоретическая функция нелинейной регрессии*.

Например:
$ f(italic("Income")_i)= beta_(0)+ beta_1 italic("Income")_(i)+ beta_2 italic("Income")^2_i $

== Величина изменения $Y$

$ Delta Y = f(X_(1) + Delta X_1,X_2,...,X_k)- f(X_1,X_2,...,X_k) $

Пусть $hat(f) (X_1,X_2,...,X_k)$ — предсказанное значение $Y$, полученное на основе оценки $hat(f)$ функции теоретической регрессии.
Тогда
$ Delta hat(Y) = hat(f) (X_(1)+ Delta X_1,X_2,...,X_k)- hat(f) (X_1,X_2,...,X_k) $

#example[
  $
    hat(italic("TestScore")) = limits(607.3)_((2.9)) + limits(3.85)_((0.27)) italic("Income")_(i)- limits(0.0423)_((0.0048)) italic("Income")^2_i, R^(2)= 0.554
  $

  $
    Delta hat(Y) & = (hat(beta)_(0)+ hat(beta)_1 times 11 + hat(beta)_2 times 11^2)- (hat(beta)_(0)+ hat(beta)_1 times 10 + hat(beta)_2 times 10^2)= \
    & = (607.3 + 3.85 times 11 - 0.0423 times 11^2)- (607.3 + 3.85 times 10 - 0.0423 times 10^2)= \
    & = 644.53 - 641.57 = 2.96
  $

  $
    Delta hat(Y) & = (hat(beta)_(0)+ hat(beta)_1 times 41 + hat(beta)_2 times 41^2)- (hat(beta)_(0)+ hat(beta)_1 times 40 + hat(beta)_2 times 40^2)= \
    & = (607.3 + 3.85 times 41 - 0.0423 times 41^2)- (607.3 + 3.85 times 40 - 0.0423 times 40^2)= \
    & = 694.04 - 693.62 = 0.42
  $

  #align(center)[#image(width: 60%, "/fig/nonlinear_sq.pdf")]
]

== Стандартная ошибка ожидаемого изменения

$
  Delta hat(Y) = (hat(beta)_(0)+ hat(beta)_1 times 11 + hat(beta)_2 times 11^2)- (hat(beta)_(0)+ hat(beta)_1 times 10 + hat(beta)_2 times 10^2)= hat(beta)_(1)+ 21 hat(beta)_2
$

$ SE[Delta hat(Y)] = SE[hat(beta)_(1)+ 21 hat(beta)_2] $

Как вычислить?
/ Подход 1: Вычислить $F$-статистику для проверки гипотезы $beta_(1)+ 21 beta_(2)= 0$.
  Тогда
  $ SE[Delta hat(Y)] = frac(abs(Delta hat(Y)), sqrt(F)) $

  #example[
    для регрессии //(#ref(<eq-10.2>, supplement: none))
    $F = 299.94$, $Delta hat(Y) = 2.96$
    $=>$ $SE[Delta hat(Y)] = frac(2.96, sqrt(299.94))= 0.17$
  ]

/ Подход 2: Преобразовать модель так, чтобы один из коэффициентов был равен $beta_(1)+ 21 beta_2$, оценить преобразованную регрессию, использовать $t$-статистику для проверки гипотезы $beta_(1)+ 21 beta_(2)= 0$.

== Интерпретация коэффициентов

$ italic("TestScore")_(i)= beta_(0)+ beta_1 italic("Income")_(i)+ beta_2 italic("Income")^2_(i)+ u_i $

Можно ли интерпретировать коэффициент $beta_1$ стандартным образом?
*Очевидно, нет!*

В нелинейных моделях лучше вычислять $Delta hat(Y)$ в зависимости от изменения одной или нескольких объясняющих переменных.

= Общий подход к моделированию нелинейности

+ Идентифицируйте возможное нелинейное соотношение.
+ Специфицируйте нелинейную функцию и оцените ее параметры при помощи МНК.
+ Определите, улучшает ли нелинейная модель линейную.
+ Изобразите графически оцененную функцию.
+ Оцените изменение $Y$ в зависимости от изменения $X$.

= Модели, нелинейные по параметрам

#example[
  Модель Михаэлиса-Ментон
  $ italic("Inf") = frac(theta_1 italic("UnJob"), theta_(2)+ italic("UnJob")) $
  $ Y= frac(1, italic("Inf"))= frac(1, theta_1)+ frac(theta_2 slash theta_1, italic("UnJob"))= alpha + beta X $

  Общий вид:
  $ Y_(i)= f(X_(1 i),X_(2 i),...,X_(k i);beta_0,...,beta_m)+ u_i, i = 1,...,n $

  Как оценивать? *Нелинейный МНК*:
  $ min_(b_0,...,b_m)sum^n_(i = 1)[ Y_(i)- f(X_(1 i),X_(2 i),...,X_(k i);b_0,...,b_m) ]^2 $
]

// END
