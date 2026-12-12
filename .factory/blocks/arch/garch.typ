#set document(title: [GARCH])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Условие $alpha_(i) > 0, forall i$ может быть проблемой, если $q$ достаточно большое.
По аналогии с AR/ARMA хотелось бы как-то сократить число оцениваемых параметров.

Боллерслев #cite(<bollerslev1986generalized>) разработал методику, позволяющую условной дисперсии быть ARMA процессом.

Рассмотрим процесс
$
        y_t & = mu_t + epsilon_t \
  epsilon_t & = sqrt(h_t) nu_t \
       nu_t & sim "WN" (0,1)
$
где
$ h_t = omega + limits(sum)^q_(i = 1) alpha_i epsilon^2_(t - i) + limits(sum)^p_(i = 1) beta_i h_(t - i) #<eq-GARCH-1> $
Очевидно, что более краткая модель влечет за собой меньшее число ограничений.
Кроме того, для гарантии конечности дисперсии, все характеристические корни уравнения @eq-GARCH-1 должны лежать вне единичного круга для обеспечения стабильности ARMA процесса.

= Свойства процессов GARCH(1, 1)

- Матожидание: $Ex epsilon_t = Ex [ sqrt(h_t) nu_t ] = Ex (sqrt(h_t)) Ex nu_t = 0$
- Дисперсия: $epsilon^2_t = nu^2_t (omega + alpha_1 epsilon^2_(t - 1) + beta_1 h_(t - 1))$ откуда следует
  $ Ex epsilon^2_t = Ex nu^2_t times (omega + alpha_1 Ex epsilon^2_(t - 1) + beta_1 Ex h_(t - 1)) $
  Так как $Ex epsilon^2_t = Ex (Ex_(t - 1) epsilon^2_t) = Ex h_t$ и $Ex epsilon^2_t = Ex epsilon^2_(t - 1)$, то
  $ Ex epsilon^2_t = frac(omega, 1 - alpha_1 - beta_1) $
- Автоковариации: рассмотрим
  $ Ex epsilon_t epsilon_(t - j) = Ex [ nu_t sqrt(h_t) nu_(t - j) sqrt(h_(t - j)) ] $
  Так как $h_t$, $nu_(t - j)$ и $h_(t - j)$ не зависят от значений $nu_t$ и $E nu_t$ = 0, из этого следует, что все автокорреляции равны нулю для $j != 0$.
- Условная дисперсия: $Ex_(t - 1) epsilon^2_t = Ex_(t - 1) nu^2_t h_t = Ex_(t - 1) nu^2_t Ex_(t - 1) h_t = h_t$

// END
#bibliography("/bibliography.bib")
