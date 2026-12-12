#set document(title: [ARCH])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

В обычных эконометрических моделях дисперсия случайной компоненты считается постоянной.
Однако @fig-1 показывает, что многие экономические временные ряды имеют периоды с необычно высокой волатильностью, за которыми следуют периоды относительного спокойствия.

#figure(
  [#image("/fig/fig_3_3.png", width: 75%)],
  caption: [Процентное изменение индекса NYSE U.S. 100 (4 января 2000 — 16 июля2012)],
) <fig-1>

Данный факт можно смоделировать при помощи дополнительной переменной.
Например,
$ y_(t + 1) = epsilon_(t + 1) x_t $
где: $y_(t + 1)$ — интересующая нас переменная, $epsilon_(t + 1)$ — белый шум с дисперсией $sigma^2$, $x_t$ — независимая переменная, наблюдаемая в момент $t$.

Если $x_t = x_(t - 1) = x_(t - 2) = ...= "const"$, то последовательность ${y_t}$ является знакомым нам процессом белого шума с постоянной дисперсией.
Однако, когда реализации процесса ${x_t}$ не равны друг другу, условная дисперсия $y_(t + 1)$ при наблюдаемом значении $x_t$ равна
$ Var (y_(t + 1) vert x_t) = x^2_t sigma^2 $

Энгл #cite(<engle1982autoregressive>) показал, что возможно одновременное моделирование среднего значения и дисперсии временного ряда.
Модель может быть описана как
$
        y_t & = mu_t + epsilon_t \
  epsilon_t & = sqrt(h_t) nu_t \
       nu_t & sim WN(0,1)
$

Простым способом является моделирование условной дисперсии как процесса AR(q) с использованием *квадратов* ошибок
$ h_t = omega + alpha_1 epsilon^2_(t - 1) + alpha_2 epsilon^2_(t - 2) + ...+ alpha_q epsilon^2_(t - q) $
Данная модель описывает условную дисперсию $Var (epsilon_t vert Omega_(t - 1))$.
При этом безусловная дисперсия равна
$
  Var epsilon_t = Ex epsilon^2_t & = Ex h_t = nonumber \
                                 & = omega + alpha_1 Ex epsilon^2_(t - 1) + ...+ alpha_q Ex epsilon^2_(t - q) = nonumber \
                                 & = omega + alpha_1 Var epsilon_(t - 1) + ...+ alpha_q Var epsilon_(t - q) nonumber \
                   Var epsilon_t & = frac(omega, 1 - sum^q_(i = 1) alpha_i) #<eq-ARCH-2>
$
Выражение @eq-ARCH-2 показывает, что для стационарности $y_t$ необходимо, чтобы $sum^q_(i = 1) alpha_(i) < 1$.
Также не стоит забывать, что $sigma^2_t gt.eq.slant 0$, для чего $omega > 0$, $alpha_(i) > 0, forall i$.

// END
#bibliography("/bibliography.bib")
