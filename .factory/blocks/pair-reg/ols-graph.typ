#set document(title: [МНК: Графическая интерпретация])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Представим @eq1 в следующем виде
$
  underbrace(vec(y_1, dots.v, y_N), Vect(y)) = beta_0 underbrace(vec(1, dots.v, 1), Vect(1)) + beta_1 underbrace(vec(x_1, dots.v, x_N), Vect(x)) + underbrace(vec(u_1, dots.v, u_N), Vect(u))
$
то есть в виде линейной комбинации векторов.
Аналогично
$ hat(Vect(y)) = hat(beta)_0 Vect(1) + hat(beta)_1 Vect(x) $

#grid(columns: 2, column-gutter: 0.5em)[
  Так как в задаче поиска МНК оценок мы минимизируем суммарное квадратичное отклонение $y_i - hat(y)_i$, равное квадрату длины вектора $Vect(y) - hat(Vect(y))$, причем вектор $hat(Vect(y))$ лежит в плоскости, определяемой векторами $Vect(1)$ и $Vect(x)$, то можно увидеть, что задача эквивалентна задаче поиска ортогональной проекции $Vect(y)$ на данную плоскость.
  При этом $hat(Vect(y))$ --- проекция $Vect(y)$, $hat(Vect(u)) = Vect(y) - hat(Vect(y))$.
  Нетрудно показать, что $macron(y)$ является длиной проекции векторов $Vect(y)$ и $hat(Vect(y))$ на $Vect(1)$.
][
  #align(center)[#image("/fig/OLS.pdf")]
]

Отобразив все приведенные выше факты на графике, мы получим то, что $italic("TSS") = italic("ESS") + italic("RSS")$ является теоремой Пифагора.


// END
