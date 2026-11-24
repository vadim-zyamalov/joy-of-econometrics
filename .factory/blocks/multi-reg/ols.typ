#set document(title: [Множественная регрессия])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Модель множественной регрессии имеет следующий вид
$ Y_i = beta_0 + beta_1 X_(1 i) + beta_2 X_(2 i) + dots + beta_k X_(k i) + u_i $
где все обозначения аналогичны таковым для парной регрессии.

= Оценивание МНК

Решается следующая задача:
$
  min_(hat(beta)_0, hat(beta)_1, dots, hat(beta)_k)sum_(i = 1)^n (Y_i - hat(beta)_0 - hat(beta)_1 X_(1 i) - dots- hat(beta)_k X_(k i))^2
$

Принцип решения не изменяется:
- Находим частные производные целевой функции по переменным минимизации;
- Приравниваем полученные частные производные 0 и решаем получившуюся систему уравнений.

Не составляет труда понять, что работа с моделями множественой регрессии в терминах сумм становится, мягко говоря, неудобной уже при двух-трех объясняющих переменных.

#example[
  Если рассмотреть модель с двумя регрессорами
  $ Y_i = beta_0 + beta_1 X_(1i) + beta_2 X_(2i) + u_i $
  и попытаться ее честно решить руками по аналогии с парной регрессией, то мы упремся в систему уравнений
  $
    cases(
      sum_(i=1)^N (Y_i - hat(beta)_0 - hat(beta)_1 X_(1i) - hat(beta)_2 X_(2i)) = 0,
      sum_(i=1)^N (Y_i - hat(beta)_0 - hat(beta)_1 X_(1i) - hat(beta)_2 X_(2i)) X_(1i) = 0,
      sum_(i=1)^N (Y_i - hat(beta)_0 - hat(beta)_1 X_(1i) - hat(beta)_2 X_(2i)) X_(2i) = 0
    )
  $
  которая, подстановкой $hat(beta)_0 = macron(Y) - hat(beta)_1 macron(X)_1 - hat(beta)_2 macron(X)_2$ приводится к виду
  $
    cases(
      sum_(i=1)^N (Y_i - macron(Y))(X_(1i) - macron(X)_1) - hat(beta)_1 sum_(i=1)^N (X_(1i) - macron(X)_1)^2 - hat(beta)_2 sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2) = 0,
      sum_(i=1)^N (Y_i - macron(Y))(X_(2i) - macron(X)_2) - hat(beta)_1 sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2) - hat(beta)_2 sum_(i=1)^N (X_(2i) - macron(X)_2)^2 = 0
    )
  $
  Откуда относительно "легко" можно получить ответ
  $
    hat(beta)_1 & = frac(
                    sum_(i=1)^N (Y_i - macron(Y))(X_(1i) - macron(X)_1) sum_(i=1)^N (X_(2i) - macron(X)_2)^2 - sum_(i=1)^N (Y_i - macron(Y))(X_(2i) - macron(X)_2) sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2),
                    sum_(i=1)^N (X_(1i) - macron(X)_1)^2 sum_(i=1)^N (X_(2i) - macron(X)_2)^2 - [sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2)]^2
                  ) \
    hat(beta)_2 & = frac(
                    sum_(i=1)^N (Y_i - macron(Y))(X_(2i) - macron(X)_2) sum_(i=1)^N (X_(1i) - macron(X)_1)^2 - sum_(i=1)^N (Y_i - macron(Y))(X_(1i) - macron(X)_1) sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2),
                    sum_(i=1)^N (X_(1i) - macron(X)_1)^2 sum_(i=1)^N (X_(2i) - macron(X)_2)^2 - [sum_(i=1)^N (X_(1i) - macron(X)_1)(X_(2i) - macron(X)_2)]^2
                  )
  $
]

Поэтому общепринятой является матрично-векторное представление модели
$ Vect(Y) & = Vect(X) Vect(beta) + Vect(u) $
где
$
  Vect(Y) & = (Y_1, Y_2, dots, Y_n)' \
  Vect(X)_(n times (k + 1)) & = mat(delim: "(", 1, X_(1,1), X_(2,1), dots, X_(k,1); 1, X_(1,2), X_(2,2), dots, X_(k,2); dots.v, dots.v, dots.v, dots.down, dots.v; 1, X_(1,n), X_(2,n), dots, X_(k,n)) \
  Vect(beta) & = (beta_0, beta_1, dots, beta_k)' \
  Vect(u) & = (u_1, u_2 dots, u_n)'
$

Первый столбец матрицы $Vect(X)$, состоящий из единиц, отвечает за свободный член.
Разумеется, в зависимости от задачи, его может и не быть.
Однако рекомендуем его оставлять в модели по той же самой причине, что и в парной регрессии: наличие свободного члена в модели способствует работе большого количества формул, таких как $R^2$.

МНК-оценки получаются решением следующей задачи:
$ min_(Vect(beta))(Vect(Y) - Vect(X) hat(Vect(beta)))' (Vect(Y) - Vect(X) hat(Vect(beta))) $

Дифференцируя по $Vect(beta)$, получим
$
  dif Vect(Q) & = dif [ (Vect(Y) - Vect(X) Vect(beta))' ] (Vect(Y) - Vect(X) Vect(beta)) + (Vect(Y) - Vect(X) Vect(beta))' dif (Vect(Y) - Vect(X) Vect(beta)) = \
  & = [ dif (Vect(Y) - Vect(X) Vect(beta)) ]' (Vect(Y) - Vect(X) Vect(beta)) + (Vect(Y) - Vect(X) Vect(beta))' dif (Vect(Y) - Vect(X) Vect(beta)) = \
  & = (Vect(Y) - Vect(X) Vect(beta))' dif (Vect(Y) - Vect(X) Vect(beta)) + (Vect(Y) - Vect(X) Vect(beta))' dif (Vect(Y) - Vect(X) Vect(beta)) = \
  & = - 2(Vect(Y) - Vect(X) Vect(beta))' Vect(X) dif Vect(beta)
$
При выводе мы воспользовались тем, что $Vect(Q)$ --- скаляр, а, значит, скалярами являются оба слагаемых в первом равенстве.
А для скаляра, очевидно, справедливо $x' = x$.

То есть в точке оптимума
$ nabla Vect(Q) prop (Vect(Y) - Vect(X) Vect(beta))' Vect(X) = Vect(0) $
откуда элементарными преобразованиями получаем
$ hat(Vect(beta)) = (Vect(X)' Vect(X))^(-1) Vect(X)' Vect(Y) $

== Предположения МНК в модели множественной регрессии

+ $Ex[u_i vert X_(1 i), dots, X_(k i)] = 0$.
+ $(X_(1 i), dots, X_(k i), Y_i) tilde #text[iid]$.
+ $(X_(1 i), dots, X_(k i), Y_i)$ имеют конечные четвертые моменты --- большие выбросы маловероятны.
+ *Отсутствует совершенная мультиколлинеарность*.

// END
