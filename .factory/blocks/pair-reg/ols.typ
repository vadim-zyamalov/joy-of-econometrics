#set document(title: [Парная регрессия: МНК])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Как же нам оценить параметры модели?

Рассмотрим модель связи.
В *идеале* все точки из нашей выборки должны удовлетворять этой модели, то есть должно выполняться
$ Y_i = beta_0 + beta_1 X_i, quad forall i $
Тем самым мы получаем систему $n$ уравнений c *двумя* неизвестными.
В общем случае такая система не имеет точного решения, однако возможно найти решение _приблизительное_.

Для этого посмотрим на невязку, равную $Y_i - beta_0 - beta_1 X_i, quad forall i$.
Попробуем подобрать значения параметров $beta_0$ и $beta_1$ так, чтобы некое агрегированное значение этих невязок было минимальным.
На практике часто используют сумму квадратов, получая следующую задачу
$
  hat(beta)_0, hat(beta)_1 = arg min_(hat(beta)_0, hat(beta)_1) sum_(i = 1)^n (Y_i - hat(beta)_0 - hat(beta)_1 X_i)^2 eq.colon arg min_(hat(beta)_0, hat(beta)_1) Q
$
Данная задача решается элементарно: достаточно взять частные производные по неизвестным параметрам, приравнять их нулю и решить полученную систему
$
  frac(partial Q, partial hat(beta)_0) & = - 2 sum_(i = 1)^n (Y_i - hat(beta)_0 - hat(beta)_1 X_i)     & = 0 \
  frac(partial Q, partial hat(beta)_1) & = - 2 sum_(i = 1)^n X_i (Y_i - hat(beta)_0 - hat(beta)_1 X_i) & = 0
$
Нетрудно получить, что
$
  hat(beta)_0 & = macron(Y) - hat(beta)_1 macron(X)\
  hat(beta)_1 & = frac(sum_(i = 1)^n (Y_i - macron(Y))(X_i - macron(X)), sum_(i = 1)^n (X_i - macron(X))^2) = s_(Y X) / s_X^2 = beta_1 + frac(sum_(i = 1)^n (X_i - macron(X))u_i, sum_(i = 1)^n (X_i - macron(X))^2)
$

После оценивания модели получим *линию выборочной регрессии*
$ Y_i = hat(beta)_0 + hat(beta)_1 X_i + hat(u)_i $
где $hat(u)_i$ --- *остаток* регрессии.

= Предпосылки МНК

Полученные выше оценки являются <<хорошими>> при выполнении следующих предпосылок.

0. Мы *действительно* имеем дело с линейной моделью!
1. $Ex (u_i vert X_i) = 0$.
  Данная предпосылка говорит о том, что наблюдения могут отклоняться от линии регрессии в моменте, но в среднем эти отклонения должны быть нулевыми.
  #align(center)[#image(height: 15%, "/fig/OLS_homo_errors.pdf")]
2. $(Y_i, X_i) tilde.op "iid"$.
  Данная предпосылка означает, что выборка должны быть случайной и независимой.
3. $Y_i$ и $X_i$ должны иметь конечные четвертые моменты.
  Иначе это формулируется как отсутствие сильных выбросов.
  #align(center)[#image(height: 25%, "/fig/OLS_outliers.pdf")]

При выполнении этих предпосылок,
+ $sqrt(n)(hat(beta)_1 - beta_1) tilde.op_"asy" N(0, sigma_(hat(beta)_1)^2)$ где
  $ sigma^2_(hat(beta)_1) = 1/n (Var [(X_i - Ex(X)] u_i]) / ([Var(X_i)]^2) $
+ $sqrt(n) (hat(beta)_0 - beta_0) tilde.op_"asy" N(0, sigma_(hat(beta)_0)^2)$ где
  $
    sigma^2_(hat(beta)_0) & = 1/n (Var(H_i u_i))/((Ex[H^2_i])^2) \
                      H_i & = 1 - (Ex(X))/(Ex(X_i^2)) X_i
  $

= Свойства МНК-оценок

+ $sum_(i = 1)^n hat(u)_i = 0$
  Данное свойство следует из условия первого порядка для $frac(partial Q, partial hat(beta)_0)$.
  Иначе его справедливость можно показать следующим образом:
  $
    sum_(i = 1)^n hat(u)_i & = sum_(i = 1)^n (Y_i - hat(beta)_0 - hat(beta)_1 X_i) = \
                           & = n macron(Y) - n hat(beta)_0 - n hat(beta)_1 macron(X) = \
                           & = n [macron(Y) - (macron(Y) - hat(beta)_1 macron(X)) - hat(beta)_1 macron(X)] = 0
  $

+ $sum_(i = 1)^n hat(u)_i X_i = 0$.
  Отсюда, а также из первого свойства, следует, что $s_(hat(u)X) = 0$.
  Само это свойство является вторым условием первого порядка для $frac(partial Q, partial hat(beta)_1)$.

+ $1 / n sum_(i = 1)^n hat(Y) = macron(Y)$.
  $
    1 / n sum_(i = 1)^n hat(Y) & = 1 / n sum_(i = 1)^n (hat(beta)_0 + hat(beta)_1 X_i) = \
                               & = hat(beta)_0 + hat(beta)_1 macron(X) = \
                               & = macron(Y) - hat(beta)_1 macron(X) + hat(beta)_1 macron(X) = macron(Y)
  $

+ $(macron(Y), macron(X)) in hat(Y) = hat(beta)_0 + hat(beta)_1 X$.

+ $italic("TSS") =italic("ESS") + italic("RSS")$, где
  - $italic("TSS") = sum_(i = 1)^n (Y_i - macron(Y))^2$ --- полная сумма квадратов (total sum of squares);
  - $italic("ESS") = sum_(i = 1)^n (hat(Y)_i - macron(Y))^2$ --- объясненная сумма квадратов (explained sum of squares);
  - $italic("RSS") = sum_(i = 1)^n (Y_i - hat(Y)_i)^2 = sum_(i = 1)^n hat(u)_i^2$ --- остаточная сумма квадратов или кумма квадратов остатков (residual sum of squares).
  $
    italic("TSS") = sum_(i = 1)^n (Y_i - macron(Y))^2 & = sum_(i = 1)^n [(Y_i - hat(Y)) + (hat(Y) - macron(Y))]^2 = \
    & = underbrace(sum_(i = 1)^n (Y_i - hat(Y))^2, italic("RSS")) + underbrace(sum_(i = 1)^n (hat(Y) - macron(Y))^2, italic("ESS")) + 2 sum_(i = 1)^n (Y_i - hat(Y))(hat(Y) - macron(Y)) = bigast \
    hat(Y)_i - macron(Y) & = hat(beta)_0 + hat(beta)_1 X_i - macron(Y) = \
    & = macron(Y) - hat(beta)_1 macron(X) + hat(beta)_1 X_i - macron(Y) = \
    & = hat(beta)_1 (X_i - macron(X)) \
    bigast & = italic("RSS") + italic("ESS") + 2 hat(beta)_1 sum_(i = 1)^n hat(u)_i (X_i - macron(X)) = \
    & = italic("RSS") + italic("ESS") + 2 hat(beta)_1 autolr(underbrace(sum_(i = 1)^n hat(u)_i X_i, = 0) - macron(X) underbrace(sum_(i = 1)^n hat(u)_i, = 0)) =\
    & = italic("RSS") + italic("ESS")
  $

// END
