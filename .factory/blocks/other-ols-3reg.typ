#set document(title: [Регрессия с 3-мя регрессорами])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим модель линейной множественной регрессии с 3-мя регрессорами
$ y_i = beta_0 + beta_1 x_(1i) + beta_2 x_(2i) + beta_3 x_(3i) + u_i $

Целевая функция МНК примет вид
$ Q = sum_(i=1)^N (y_i - beta_0 - beta_1 x_(1i) - beta_2 x_(2i) - beta_3 x_(3i))^2 $

Минимизируем эту функцию по $beta_0, beta_1, beta_2, beta_3$.
Найдем условия первого порядка:
$
  lr(frac(partial Q, partial beta_0)|)_(hat(hat(beta))_0, dots, hat(hat(beta))_3) & = -2 sum_(i=1)^N (y_i - hat(beta)_0 - hat(beta)_1 x_(1i) - hat(beta)_2 x_(2i) - hat(beta)_3 x_(3i)) && = 0 #<FOC0> \
  lr(frac(partial Q, partial beta_1)|)_(hat(hat(beta))_0, dots, hat(hat(beta))_3) & = -2 sum_(i=1)^N (y_i - hat(beta)_0 - hat(beta)_1 x_(1i) - hat(beta)_2 x_(2i) - hat(beta)_3 x_(3i)) x_(1i) && = 0 #<FOC1> \
  lr(frac(partial Q, partial beta_2)|)_(hat(hat(beta))_0, dots, hat(hat(beta))_3) & = -2 sum_(i=1)^N (y_i - hat(beta)_0 - hat(beta)_1 x_(1i) - hat(beta)_2 x_(2i) - hat(beta)_3 x_(3i)) x_(2i) && = 0 #<FOC2> \
  lr(frac(partial Q, partial beta_3)|)_(hat(hat(beta))_0, dots, hat(hat(beta))_3) & = -2 sum_(i=1)^N (y_i - hat(beta)_0 - hat(beta)_1 x_(1i) - hat(beta)_2 x_(2i) - hat(beta)_3 x_(3i)) x_(3i) && = 0 #<FOC3> \
$

Из @FOC0 следует, что
$
  overline(y) & = hat(beta)_0 + hat(beta)_1 overline(x)_1 + hat(beta)_2 overline(x)_2 + hat(beta)_3 overline(x)_3 \
  hat(beta)_0 & = overline(y) - hat(beta)_1 overline(x)_1 - hat(beta)_2 overline(x)_2 - hat(beta)_3 overline(x)_3 #<beta0>
$

Подставив @beta0 в @FOC0 получим
$
  -2 sum_(i=1)^N [(y_i - overline(y)) - hat(beta)_1 (x_(1i) - overline(x)_1) - hat(beta)_2 (x_(2i) - overline(x)_2) - hat(beta)_3 (x_(3i) - overline(x)_3)] = 0 #<FOC0a>
$

Подставив @beta0 в @FOC1 получим
$
  -2 sum_(i=1)^N [(y_i - overline(y)) - hat(beta)_1 (x_(1i) - overline(x)_1) - hat(beta)_2 (x_(2i) - overline(x)_2) - hat(beta)_3 (x_(3i) - overline(x)_3)] x_(1i) = 0 #<FOC1a>
$
Если домножить @FOC0a на $overline(x)_1$ и вычесть результат из @FOC1a, то получим
$
  -2 sum_(i=1)^N [(y_i - overline(y)) - hat(beta)_1 (x_(1i) - overline(x)_1) - hat(beta)_2 (x_(2i) - overline(x)_2) - hat(beta)_3 (x_(3i) - overline(x)_3)] (x_(1i) - overline(x)_1) = 0
$
Анаогично можно поступить с @FOC2 и @FOC3.

Таким образом мы получили систему с теми же значениями $hat(beta)_1, hat(beta)_2, hat(beta)_3$, но без свободного члена и построенную вокруг центрированных регрессоров и регрессанда.
Это несколько упрощает работу, сокращая количество выражений.
Далее, для экономии и снижения визуального шума, будем считать все переменные уже центрированными.

Отбросив общий множитель $-2$, раскрыв скобки и воспользовавшись свойством дистрибутивности, получим
$
  hat(beta)_1 sum_(i=1)^N x^2_(1i) + hat(beta)_2 sum_(i=1)^N x_(1i) x_(2i) + hat(beta)_3 sum_(i=1)^N x_(1i) x_(3i) & = sum_(i=1)^N x_(1i) y_i \
  hat(beta)_1 sum_(i=1)^N x_(1i) x_(2i) + hat(beta)_2 sum_(i=1)^N x^2_(1i) + hat(beta)_3 sum_(i=1)^N x_(2i) x_(3i) & = sum_(i=1)^N x_(2i) y_i \
  hat(beta)_1 sum_(i=1)^N x_(1i) x_(3i) + hat(beta)_2 sum_(i=1)^N x_(2i) x_(3i) + hat(beta)_3 sum_(i=1)^N x^2_(3i) & = sum_(i=1)^N x_(3i) y_i
$
или
$
  mat(
    delim: "[",
    sum_(i=1)^N x^2_(1i), sum_(i=1)^N x_(1i) x_(2i), sum_(i=1)^N x_(1i) x_(3i);
    sum_(i=1)^N x_(1i) x_(2i), sum_(i=1)^N x^2_(1i), sum_(i=1)^N x_(2i) x_(3i);
    sum_(i=1)^N x_(1i) x_(3i), sum_(i=1)^N x_(2i) x_(3i), sum_(i=1)^N x^2_(3i)
  )
  vec(delim: "[", hat(beta)_1, hat(beta)_2, hat(beta)_3) =
  vec(delim: "[", sum_(i=1)^N x_(1i) y_i, sum_(i=1)^N x_(2i) y_i, sum_(i=1)^N x_(3i) y_i) #<FOCsys>
$
или же, обозначив $X = mat(delim: "[", x_(11), x_(21), x_(31); dots.v, dots.v, dots.v; x_(1N), x_(2N), x_(3N))$,
$ vv(X)'vv(X) hat(vv(beta)) = vv(X)'vv(y) $

Введем дополнительные обозначения $xi_(a b) = sum_(i=1)^N x_(a i) x_(b i)$ и $psi_a = sum_(i=1)^N x_(a i) y_i$.
Тогда @FOCsys примет вид
$
  #let XX = ((0, 0, 0), (0, 0, 0), (0, 0, 0))
  #let Xy = (0, 0, 0)
  #for i in (1, 2, 3) {
    Xy.at(i - 1) = [$psi_#i$]
    for j in (1, 2, 3) {
      let a = calc.min(i, j)
      let b = calc.max(i, j)
      XX.at(i - 1).at(j - 1) = [$xi_(#a #b)$]
      XX.at(j - 1).at(i - 1) = [$xi_(#a #b)$]
    }
  }
  mat(delim: "[", ..XX) hat(vv(beta)) = vec(delim: "[", ..Xy)
$

Определитель матрицы $vv(X)'vv(X)$ равен
$ det vv(X)'vv(X) = xi_11 xi_22 xi_33 + 2 xi_12 xi_23 xi_13 - xi^2_13 xi_22 - xi_11 xi^2_23 - xi^2_12 xi_33 $
Сопутствующая матрица матрицы $vv(X)'vv(X)$ равна
$
  op("adj") vv(X)'vv(X) = mat(
    delim: "[", xi_22 xi_33 - xi^2_23, -xi_12 xi_33 + xi_13 xi_23, xi_12 xi_23 - xi_12 xi_22;
    -xi_12 xi_33 + xi_13 xi_23, xi_11 xi_33 - xi^2_13, -xi_11 xi_23 + xi_12 xi_13;
    xi_12 xi_23 - xi_12 xi_22, -xi_11 xi_23 + xi_12 xi_13, xi_11 xi_22 - x^2_12
  )
$
Обратная матрица, по определению, равна
$(vv(X)'vv(X))^(-1) = display(frac((op("adj") vv(X)'vv(X))', det vv(X)'vv(X)))$

Тогда формула для, допустим, $hat(beta)_1$ будет иметь вид
$
  hat(beta)_1 = frac(
    (xi_22 xi_33 - xi^2_23) psi_1 - (xi_12 xi_33 - xi_13 xi_23) psi_2 + (xi_12 xi_23 - xi_12 xi_22) psi_3,
    xi_11 xi_22 xi_33 + 2 xi_12 xi_23 xi_13 - xi^2_13 xi_22 - xi_11 xi^2_23 - xi^2_12 xi_33
  )
$
или, после обратных замен переменных,
#fill-width-with-text[$
  hat(beta)_1 = frac(
    #[$ &{sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(3i) - overline(x)_3)(x_(3i) - overline(x)_3) - [sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(3i) - overline(x)_3)]^2} sum_(i-1)^N (x_(1i) - overline(x)_1)(y_i - overline(y)) - \
    & - [sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(3i) - overline(x)_3)(x_(3i) - overline(x)_3) - sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(3i) - overline(x)_3) sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(3i) - overline(x)_3)] sum_(i-1)^N (x_(2i) - overline(x)_2)(y_i - overline(y)) + \
    & + [sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(3i) - overline(x)_3) - sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(2i) - overline(x)_2)] sum_(i-1)^N (x_(3i) - overline(x)_3)(y_i - overline(y)) $],
    #[$ &sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(1i) - overline(x)_1) sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(3i) - overline(x)_3)(x_(3i) - overline(x)_3) + \
    & + 2 sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(2i) - overline(x)_2) sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(3i) - overline(x)_3) sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(3i) - overline(x)_3) - \
    &- [sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(3i) - overline(x)_3)]^2 sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(2i) - overline(x)_2) - \
    &- sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(1i) - overline(x)_1) [sum_(i=1)^N (x_(2i) - overline(x)_2)(x_(3i) - overline(x)_3)]^2 - \
    &- [sum_(i=1)^N (x_(1i) - overline(x)_1)(x_(2i) - overline(x)_2)]^2 sum_(i=1)^N (x_(3i) - overline(x)_3)(x_(3i) - overline(x)_3) $]
  )
$]

// END
