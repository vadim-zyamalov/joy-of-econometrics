#set document(title: [ММП: AR(p)])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим функцию правдоподобия для процесса AR($p$)
$ Y_t = c + alpha_1 Y_(t - 1) + ...+ alpha_p Y_(t - p) + epsilon_t $
где $epsilon sim WN(0, sigma^2)$.
Оцениваемый вектор параметров
$Vect(theta) = (c, alpha_1, ..., alpha_p, sigma^2)$.

Очевидно, что с описанием данного процесса есть сложность, связанная с первыми $p$ наблюдениями.
Гамильтон #cite(<hamilton1994time>) использует способ разделения функции на две части при помощи условного метода максимального правдоподобия.

Первая часть определяет первые $p$ наблюдений как реализацию $p$-мерной Гауссовой случайной величины с математическим ожиданием
$ mu = frac(c, 1 - sum^p_(i = 1) alpha_i) $
Очевидно, что для нормальной работы такого подхода требуется слабая стационарность процесса.
Как отмечает Гамильтон, это связано именно с отдельным рассмотрением первых $p$ наблюдений.

Ковариационная матрица $(y_1,...,y_p)$ равна
$
  sigma^2 Vect(V)_p & = mat(
                        delim: "[", Ex (Y_1 - mu)^2, Ex (Y_1 - mu) (Y_2 - mu), dots.h.c, Ex (Y_1 - mu) (Y_p - mu);
                        Ex (Y_2 - mu) (Y_1 - mu), Ex (Y_2 - mu)^2, dots.h.c, Ex (Y_2 - mu) (Y_p - mu);
                        dots.v, dots.v, dots.down, dots.v;
                        Ex (Y_p - mu) (Y_1 - mu), Ex (Y_p - mu) (Y_2 - mu), dots.h.c, Ex (Y_p - mu)^2
                      ) = \
                    & = mat(
                        delim: "[", gamma_0, gamma_1, dots.h.c, gamma_(p - 1);
                        gamma_1, gamma_0, dots.h.c, gamma_(p - 2);
                        dots.v, dots.v, dots.down, dots.v;
                        gamma_(p - 1), gamma_(p - 2), dots.h.c, gamma_0
                      )
$
Отсюда совместная плотность первых $p$ наблюдений равна
$
  & f_(Y_p,Y_(p - 1),...,Y_1) (y_p,...,y_(1); Vect(theta)) = \
  & wide = (2 pi)^(- p slash 2) abs(sigma^(-2) Vect(V)^(- 1)_(p))^(1 slash 2) exp [ - frac(1, 2 sigma^2) (Vect(y)_p - Vect(mu)_p)'Vect(V)^(- 1)_p (Vect(y)_p - Vect(mu)_p) ] = \
  & wide = (2 pi sigma^2)^(-p slash 2) abs(Vect(V)^(- 1)_(p))^(1 slash 2) exp [ - frac(1, 2 sigma^2) (Vect(y)_p - Vect(mu)_p)'Vect(V)^(- 1)_p (Vect(y)_p - Vect(mu)_p) ]
$
#cite(<galbraith1974inverses>) показали, что элемент $i j$ матрицы $Vect(V)^(- 1)_p$ равен
$
  v^(i j) = v^(j i) = [ sum^(i - 1)_(k = 0) alpha_k alpha_(k + j - i) - sum^(p + i - j)_(k = p + 1 - j) alpha_k alpha_(k + j - i) ]
$
причем $alpha_0 = - 1$#footnote[В исходном тексте свободный член в модели обозначается как $c$, чтобы избежать коллизии с $v^(i j)$.].

Для оставшейся части выборки поступают следующим образом.
Для наблюдения $t$ математическое ожидание зависит *только* от предыдущих $p$ наблюдений, то есть
$
  Ex (Y_t vert Y_(t - 1),...,Y_1) = Ex (Y_t vert Y_(t - 1),...,Y_(t - p)) = alpha_0 + sum^p_(i = 1) alpha_i y_(t - i)
$
При этом дисперсия равна $sigma^2$.
Поэтому для второй части плотность $Y_t$ имеет вид
$
  & f_(Y_t vert Y_(t - 1),...,Y_(t - p)) (y_t vert y_(t - 1),...,y_(t - p); Vect(theta)) = \
  & wide = frac(1, sqrt(2 pi sigma^2)) exp [ - frac((y_t - alpha_0 - sum^p_(i = 1) alpha_i y_(t - i))^2, 2 sigma^2) ]
$
А совокупная плотность *всей* выборки равна
$
  & f_(Y_T,...,Y_1) (y_T,...,y_(1); Vect(theta)) = \
  & = f_(Y_p,Y_(p - 1),...,Y_1) (y_p,...,y_(1); Vect(theta)) times product^T_(t = p + 1) f_(Y_t vert Y_(t - 1),...,Y_(t - p)) (y_t vert y_(t - 1),...,y_(t - p);theta)
$
А функция правдоподобия
$
  cal(L)(Vect(theta)) & = - T/2 ln (2 pi) - T/2 ln (sigma^2) + 1/2 ln abs(Vect(V)^(- 1)_(p)) - \
                      & wide - frac(1, 2 sigma^2) (Vect(y)_p - Vect(mu)_p)'Vect(V)^(- 1)_p (Vect(y)_p - Vect(mu)_p) - \
                      & wide - sum^T_(t = p + 1) frac((y_t - alpha_0 - sum^p_(i = 1) alpha_i y_(t - i))^2, 2 sigma^2)
$

Если проигнорировать первые $p$ наблюдений, то есть сделать $cal(L)$ условной на эти наблюдения, то функция правдоподобия примет вид
$
  cal(L)(Vect(theta)) = - frac(T - p, 2) ln (2 pi) - frac(T - p, 2) ln (sigma^2) - sum^T_(t = p + 1) frac((y_t - alpha_0 - sum^p_(i = 1) alpha_i y_(t - i))^2, 2 sigma^2)
$
Эта функция дает нам в итоге оценки, численно и функционально идентичные МНК-оценкам коэффициентов.
Более того, на *больших* выборках эти оценки имеют те же асимптотические свойства, что и оценки, полученные безусловным ММП, то есть учитывающим первые наблюдения.
Однако последний, как уже было сказано, плохо работает в случае нестационарных процессов, тогда как условные оценки от этого не зависят.

Оценка $sigma^2$ равна
$ hat(sigma)^2 = frac(1, T - p) sum^T_(t = p + 1) e^2_t $

// END
#bibliography("/bibliography.bib")
