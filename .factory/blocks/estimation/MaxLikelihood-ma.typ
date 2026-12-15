#set document(title: [ММП: MA(1)])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим процесс
$ Y_t = mu + epsilon_t + theta epsilon_(t - 1) $
где $Vect(epsilon) sim WN(0, sigma^2)$.
Оцениваемый вектор параметров $Vect(theta) = (mu, theta, sigma^2)$.

Если бы мы точно знали $epsilon_(t - 1)$, то
$
  Y_t vert epsilon_(t - 1) & sim N(mu + theta epsilon_(t - 1), sigma^2) \ f_(Y_t vert epsilon_(t - 1)) & = frac(1, sqrt(2 pi sigma^2)) exp [ - frac((y_t - mu - theta epsilon_(t - 1))^2, 2 sigma^2) ]
$

Далее следим за руками.
Предположим, что мы *знаем*, что $epsilon_0 = 0$.
Тогда
$ Y_1 vert epsilon_0 sim N(mu, sigma^2) $
Более того, мы *достоверно*#footnote[С точностью до *неизвестного* параметра $mu$.] знаем $epsilon_1 = y_1 - mu$; это позволяет нам записать
$ f_(Y_2 vert Y_1,epsilon_0) = frac(1, sqrt(2 pi sigma^2)) exp [ - frac((y_2 - mu - theta epsilon_1)^2, 2 sigma^2) ] $

Вообще, знание $epsilon_0 = 0$ позволяет нам достоверно рассчитать
${epsilon_t}$.
Так как $epsilon_t = y_t - mu - theta epsilon_(t - 1)$, то итоговая функция правдоподобия имеет вид
$ cal(L)(Vect(theta)) = - T/2 ln (2 pi) - T/2 ln (sigma^2) - sum^T_(t = 1) frac(epsilon^2_t, 2 sigma^2) $

Кстати, именно на данном этапе проявляется роль обратимости MA-процесса: если $abs(theta) lt.double 1$, то эффект весьма произвольного выбора $epsilon_0$
крайне быстро затухает.

Если при численном решении задачи получается значение $hat(theta)$ больше 1, то оно должно быть отброшено, а процесс подбора начат заново с $1 slash hat(theta)$ в качестве начального значения #cite(<hamilton1994time>, supplement: [стр. 65, 128]).

С другой стороны мы можем записать точное значение функции правдоподобия *без* волюнтаристических предположений.
Ковариационная матрица выборки из процесса MA(1)
$ Vect(Omega) = Ex (Vect(Y) - Vect(mu)) (Vect(Y) - Vect(mu))' $
имеет вид
$
  Vect(Omega) = sigma^2 mat(
    delim: "[", (1 + theta^2), theta, 0, dots.h.c, 0 ;
    theta, (1 + theta^2), theta, dots.h.c, 0 ;
    0, theta, (1 + theta^2), dots.h.c, 0 ;
    dots.v, dots.v, dots.v, dots.down, dots.v;
    0, 0, 0, dots.h.c, (1 + theta^2)
  )
$
А функция правдоподобия
$
  cal(L)(Vect(theta)) = - T/2ln (2 pi) - 1/2 ln abs(Vect(Omega)) - 1/2(Vect(y) - Vect(mu))'Vect(Omega)^(- 1) (Vect(y) - Vect(mu)) #<eq-ma-mle>
$

= Треугольное разложение

Гамильтон #cite(<hamilton1994time>) рассматривает следующую модификацию
@eq-ma-mle.
Известно#footnote[См. #cite(<hamilton1994time>, supplement: [стр.~87]).], что любая симметрическая положительно определенная матрица $Vect(Omega)$ единственным образом раскладывается следующим образом
$ Vect(Omega) = Vect(A) Vect(D) Vect(A)' $
где $Vect(A)$ — нижняя унитреугольная матрица#footnote[Треугольная матрица с единицами на главной диагонали.], $Vect(D)$ — диагональная матрица.

Из этого разложения следует, что
$ bar(Vect(Omega)) = bar(Vect(A)) times bar(Vect(D)) times bar(Vect(A)') = bar(Vect(D)) $
Также можно ввести следующие переменные
$ overline(Vect(y)) = Vect(A)^(- 1) (Vect(y) - Vect(mu)) $

С учетом этого @eq-ma-mle примет вид
$ cal(L)(Vect(theta)) = - T/2 ln (2 pi) - 1/2 ln abs(Vect(D)) - 1/2 overline(Vect(y))' Vect(D)^(- 1) overline(Vect(y)) $

Если обратить внимание на то, что
$
  Vect(A) Vect(D) Vect(A)'= underbrace(Vect(A) Vect(D)^(1 slash 2), Vect(L)) underbrace(Vect(D)^(1 slash 2) Vect(A)', Vect(L)')
$
где $Vect(L)$ — матрица разложения Холецкого, $Vect(D)^(1 slash 2)$ —
матрица, состоящая из корней элементов матрицы $Vect(D)$, и ввести переменную
$ tilde(Vect(y)) = Vect(L)^(- 1) (Vect(y) - Vect(mu)) $
то @eq-ma-mle примет вид
$ cal(L)(Vect(theta)) = - T/2 ln (2 pi) - ln abs(Vect(L)) - 1/2 tilde(Vect(y))' tilde(Vect(y)) $

= ARMA(p, q)

Как ни странно, но ARMA(p, q) по построению функции правдоподобия ближе к процессам скользящего среднего.
Если взять начальные значения $Vect(y)_0 = (y_0,y_(- 1),...,y_(- p + 1))'$ и $Vect(epsilon)_0 = (epsilon_0,epsilon_(- 1),...,epsilon_(- q + 1))'$, то последовательность ${epsilon_t}$ может быть "достоверно" рассчитана
$ epsilon_t = y_t - alpha_0 - sum^p_(i = 1) alpha_i y_(t - i) - sum^q_(j = 1) theta_j epsilon_(t - j) $
что дает нам
$
  cal(L)(Vect(theta)) & = ln f_(Y_T,Y_(T - 1),...,Y_1 vert Y_0, epsilon_0) (y_t,...,y_1 vert Vect(y)_0,Vect(epsilon)_(0); Vect(theta)) = \
  & = - T/2 ln (2 pi) - T/2 ln (sigma^2) - sum^T_(t = 1) frac(epsilon^2_t, 2 sigma^2)
$

В качестве начальных значений можно взять:
- математические ожидания, то есть
  $
          y_t & = frac(alpha_0, 1 - sum^p_(i = 1) alpha_i), & t & = 0,- 1,...,- p + 1 \
    epsilon_t & = 0                                         & t & = 0,- 1,...,- q + 1
  $
- Бокс и Дженкинс #cite(<box2016time>) предложили брать в качестве $Vect(y)_0$ первые $p$ значений $y_t$, а в качестве $Vect(epsilon)_0$ — $epsilon_t = 0, t = p,...,p - q + 1$.
  Понятно, что расчет последовательности ${epsilon_t}$ будет проходить на наблюдениях $p + 1,...,T$; соответствующим образом меняется функция правдоподобия
  $
    cal(L)(Vect(theta)) & = ln f_(Y_T,Y_(T - 1),...,Y_(p + 1) vert Y_0, epsilon_0) (y_t,...,y_(p + 1) vert Vect(y)_0,Vect(epsilon)_(0); Vect(theta)) = \
    & = - frac(T - p, 2) ln (2 pi) - frac(T - p, 2) ln (sigma^2) - sum^T_(t = p + 1) frac(epsilon^2_t, 2 sigma^2)
  $

// END
#bibliography("/bibliography.bib")
