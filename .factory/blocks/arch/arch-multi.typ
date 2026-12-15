#set document(title: [ARCH: многомерные модели])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Для упрощения рассмотрим двумерный случай
$
                                   y_(1,t) & = mu_(1,t) + epsilon_(1,t) \
                                   y_(2,t) & = mu_(2,t) + epsilon_(2,t) \
                             epsilon_(1,t) & = nu_(1,t) sqrt(h_(11,t)) \
                             epsilon_(2,t) & = nu_(2,t) sqrt(h_(22,t)) \
  Ex_(t - 1) (epsilon_(1,t) epsilon_(2,t)) & = h_(12,t) \
                                  nu_(i,t) & sim "WN" (0,1), i = 1,2
$

= VECH-модель

$
  mat(delim: "(", h_(1,t); h_(12,t); h_(2,t)) = A_0 + A_1 mat(
    delim: "(", epsilon^2_(1,t - 1);
    epsilon_(1,t - 1) epsilon_(2,t - 1);
    epsilon^2_(2,t - 1)
  ) + B_1 mat(delim: "(", h_(1,t - 1); h_(12,t - 1); h_(2,t))
$
где $A_0 = (3 times 1)$, $A_1 = (3 times 3)$, $B_1 = (3 times 3)$.
Итого $3 + 9 + 9 = 21$ коэффициент#footnote[Если бы мы рассматривали трехмерный случай, то число коэффициентов
  было бы равно $6 + 36 + 36 = 78$.]!
Как сократить число коэффициентов? Один из путей — диагонализация VECH-модели.
$
  mat(delim: "(", h_(1,t); h_(12,t); h_(2,t)) = mat(
    delim: "(", alpha_(1,0);
    alpha_(2,0);
    alpha_(3,0)
  ) + mat(
    delim: "(", alpha_(11), 0, 0 ;
    0, alpha_(22), 0 ;
    0, 0, alpha_(33)
  ) mat(
    delim: "(", epsilon^2_(1,t - 1);
    epsilon_(1,t - 1) epsilon_(2,t - 1);
    epsilon^2_(2,t - 1)
  ) + \
  mat(
    delim: "(", beta_(11), 0, 0 ;
    0, beta_(22), 0 ;
    0, 0, beta_(33)
  ) mat(delim: "(", h_(1,t - 1); h_(12,t - 1); h_(2,t))
$
Однако данная постановка модели теряет возможность моделирования "перелива"
волатильности.

= BEKK-модель

Энгл и Кронер #cite(<engle1995multivariate>) предложили *BEKK*-модель следующего вида
$
  H_t & = A^(prime)_0 A_0 + A^(prime)_1 epsilon^(prime)_(t - 1) epsilon_(t - 1) A_1 + B^(prime)_1 H_(t - 1) B_1 \
  H_t & = mat(delim: "(", h_(1,t), h_(12,t); h_(21,t), h_(2,t))
$
где $A_0 = (2 times 2)$ — треугольная, $A_1 = (2 times 2)$, $B_1 = (2 times 2)$.

Простое условие $A^(11)_(0) > 0$, $A^(22)_(0) > 0$, $A^(11)_(1) > 0$,
$B^(11)_(1) > 0$ делает эту модель оцениваемой однозначно.

= CCC/DCC-модели

Боллерслев #cite(<bollerslev1990modelling>) рассмотрел *модель постоянных корреляций (CCC) *.
Суть модели в том, что
$ h_(i j,t) = rho_(i j) sqrt(h_(i,t) h_(j,t)), forall i eq.not j $
то есть условная ковариация всегда пропорциональна условным дисперсиям.
Один параметр вместо семи!

Теоретическая формула для матрицы корреляций имеет вид
$ R= 1/T sum^T_(t = 1) nu_t nu'_t $

Энгл #cite(<engle2002dynamic>) обобщил данную модель, сняв предположение о постоянстве корреляции $rho_(i j)$. Модель описывается следующим образом
$
  r_t := y_t - mu_t & = epsilon_t \
  epsilon_t & sim N (0,H^(1 slash 2)_t R_t H^(1 slash 2)_t) \ H^(1 slash 2)_t & = op("diag") { h^(1 slash 2)_(1 t),...,h^(1 slash 2)_(k t) } \
  nu_t & = H^(- 1 slash 2)_t r_t \ H_t & = op("diag") { omega_i } + op("diag") { alpha_(1 i) } dot.o r_(t - 1) r_(t - 1)'+ op("diag") { beta_(1 i) } dot.o H_(t - 1) \ Q_t & = R(iota iota' - A - B) + A dot.o nu_(t - 1) nu_(t - 1)'+ B dot.o Q_(t - 1) \ R_t & = op("diag") { Q_t }^(- 1 slash 2) Q_t op("diag") { Q_t }^(- 1 slash 2)
$
где $iota$ — вектор из единиц, $dot.o$ — произведение Адамара (поэлементное).

Импульсные отклики

Хафнер и Херварц #cite(<hafner2006volatility>) предложили простой алгоритм построения функций импульсных откликов условной дисперсии на шоки:

+ В момент $T$ постройте набор прогнозов $Ex_(t) [ h_(T + j) vert Omega_T ]$ интересующей протяженности.
+ Вручную введите в момент времени $T$ нужный набор шоков $Delta epsilon_T$ и постройте второй набор прогнозов $Ex [ h_(T + j) vert Delta epsilon_T,Omega_T ]$.
+ Интересующие нас отклики равны
  $ V(Delta epsilon_T) = Ex [ h_(T + j) vert Delta epsilon_T,Omega_T ] - Ex [ h_(T + j) vert Omega_T ] $

// END
#bibliography("/bibliography.bib")
