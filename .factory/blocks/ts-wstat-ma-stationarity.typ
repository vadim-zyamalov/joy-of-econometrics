#set document(title: [Слабая стационарность и обратимость MA процессов])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

*Процессом скользящего среднего* порядка $q$, или *процессом с ошибкой в форме скользящего среднего*, называется процесс вида
$ y_t = a_0 + epsilon_t + beta_1 epsilon_(t - 1) + beta_2 epsilon_(t - 2) + dots.h.c+ beta_q epsilon_(t - q) $
где $epsilon tilde.op "WN"(0,sigma^2)$.

Краткое обозначение:
$y_t tilde.op "MA"(q)$.

Случайный процесс называется *обратимым*, если его можно представить в виде процесса AR($oo$)
$ y_t = alpha_0 + sum^oo_(i = 1) alpha_i y_(t - i) + epsilon_t $
с абсолютно сходящимися весами $sum^oo_(i = 0) abs(alpha_i) < oo$.

Обычно определение обратимого процесса рассматривается применительно к процессам скользящего среднего.
Рассматривать его в отношении процесса авторегрессии *конечного* порядка нет особого смысла, так как процесс AR(p) является частным случаем процесса AR($oo$) : достаточно принять $alpha_i = 0, forall i > p$.

= MA(1)

Рассмотрим условия слабой стационарности процесса MA(1)
$ y_t = a_0 + epsilon_t + beta_1 epsilon_(t - 1) $

Найдем математическое ожидание процесса:
$
  Ex y_t & = Ex (a_0 + epsilon_t + beta_1 epsilon_(t - 1) ) = \
         & = a_0 + underbrace(Ex epsilon_t, = 0) + beta_1 underbrace(Ex epsilon_(t - 1), = 0) = \
         & = a_0 = #text[const]
$

Найдем дисперсию процесса:
$
  Var y_t & = Ex (a_0 + epsilon_t + beta_1 epsilon_(t - 1) - a_0)^2 = \
  & = underbrace(Ex epsilon^2_t, = sigma^2) + 2 beta_1 underbrace(Ex (epsilon_t epsilon_(t - 1) ), = 0) + beta^2_1 underbrace(Ex epsilon^2_(t - 1), = sigma^2) = \
  & = (1 + beta^2_1) sigma^2 = #text[const]
$
Конечно, можно воспользоваться свойством дисперсии суммы независимых
случайных величин:
$
  Var y_t & = Var [ a_0 + epsilon_t + beta_1 epsilon_(t - 1) ] = \
          & = Var [ epsilon_t + beta_1 epsilon_(t - 1) ] = \
          & = Var epsilon_t + beta^2_1 Var epsilon_(t - 1) = \
          & = (1 + beta^2_1) sigma^(2)
$

Найдем автоковариации процесса.
$
  gamma_1 & = Cov (y_t,y_(t - 1) ) = Ex [ (epsilon_t + beta_1 epsilon_(t - 1) ) (epsilon_(t - 1) + beta_1 epsilon_(t - 2) ) ] = \
  & = underbrace(Ex (epsilon_t epsilon_(t - 1) ), = 0) + beta_1 underbrace(Ex (epsilon_t epsilon_(t - 2) ), = 0) + beta_1 underbrace(Ex epsilon^2_(t - 1), = sigma^2) + beta^2_1 underbrace(Ex (epsilon_(t - 1) epsilon_(t - 2) ), = 0) = \
  & = beta_1 sigma^(2)
$
$
  gamma_2 & = Cov (y_t,y_(t - 2) ) = Ex [ (epsilon_t + beta_1 epsilon_(t - 1) ) (epsilon_(t - 2) + beta_1 epsilon_(t - 3) ) ] = \
  & = underbrace(Ex (epsilon_t epsilon_(t - 2) ), = 0) + beta_1 underbrace(Ex (epsilon_t epsilon_(t - 3) ), = 0) + beta_1 underbrace(Ex (epsilon_(t - 1) epsilon_(t - 2) ), = 0) + beta^2_1 underbrace(Ex (epsilon_(t - 1) epsilon_(t - 3) ), = 0) = \
  & = 0
$
Нетрудно показать, что $gamma_s = 0, forall s > 1$.

Для получения представления в форме AR($oo$) нужно к обеим частям процесса применить оператор, обратный к $(1 + beta_1 L)$:
$ (1 + beta_1 L)^(- 1) y_t = (1 + beta_1 L)^(- 1) a_0 + epsilon_t $

Для того, чтобы такой оператор существовал, необходимо выполнение условия $|beta_1| < 1$; тогда, воспользовавшись пятым свойством лагового оператора, получим
$
  (1 + beta_1 L)^(- 1) y_t & = (1 - beta_1 L + beta^2_1 L^2 - beta^3_1 L^3 + beta^4_1 L^4 ...) y_t = \
                           & = y_t - beta_1 y_(t - 1) + beta^2_1 y_(t - 2) + dots.h.c= \
                           & = y_t + sum^oo_(i = 1) (- 1)^i beta^i_1 y_(t - i) \
  (1 + beta_1 L)^(- 1) a_0 & = (1 - beta_1 L + beta^2_1 L^2 + dots.h.c) a_0 = \
                           & = a_0 - beta_1 a_0 + beta^2_1 a_0 + dots.h.c= \
                           & = a_0 (1 + sum^oo_(i = 1) (- 1)^i beta^i_1) = \
                           & = frac(a_0, 1 + beta_1)
$

Отсюда искомое представление имеет вид
$ y_t = frac(a_0, 1 + beta_1) - sum^oo_(i = 1) beta^i_1 y_(t - i) + epsilon_t $

= MA(q)

Рассмотрим условия слабой стационарности процесса MA(q)
$ y_t = a_0 + epsilon_t + beta_1 epsilon_(t - 1) + beta_2 epsilon_(t - 2) + dots.h.c+ beta_q epsilon_(t - q) $

Математическое ожидание процесса равно:
$
  Ex y_t = Ex (a_0 + epsilon_t + sum^q_(i = 1) beta_i epsilon_(t - i) ) = a_0 + Ex epsilon_t + sum^q_(i = 1) beta_i Ex epsilon_(t - i) = a_0 = #text[const]
$

Дисперсия процесса равна:
$
  Var y_t & = Var [ a_0 + epsilon_t + sum^q_(i = 1) beta_i epsilon_(t - i) ] = \
          & = Var epsilon_t + sum^q_(i = 1) beta^2_q Var epsilon_(t - i) = (1 + sum^q_(i = 1) beta^2_i) sigma^(2)
$

Авторегрессии процесса равны:
$
  gamma_s = cases(
    (sum^(q - s)_(i = 0) beta_i beta_(i + s)) sigma^2 \, & s = overline(1\,q - 1),
    beta_q sigma^2 \, & s = q,
    0\, & s > q
  )
$

Для получения представления в форме AR($oo$) нужно к обеим частям процесса применить оператор, обратный к $(1 + beta_1 L + beta_2 L^2 + ...+ beta_q L^q)$.
Отметим, что лаговый полином порядка $q$, который нам следует обратить, можно разложить на полиномы первого порядка следующим образом:
$
  1 + beta_1 L + beta_2 L^2 + ...+ beta_q L^q = (1 - pi_1 L) (1 - pi_2 L) ...
  (1 - pi_q L)
$
где $pi_1,..., pi_q in CC$.
Такое разложение всегда существует согласно Основной теореме алгебры; более того, оно единственно.

С учетом этого обращение полинома сводится к обращению $q$ полиномов первой степени.
Условие существования обратных полиномов такое же:
$abs(pi_i) < 1, i = overline(#[$1, q$])$.

Выражение для свободного члена получается аналогично процессу MA(1) путем последовательного применения к $a_0$ всех обратных операторов.

= MA(#sym.infinity)

Рассмотрим условия слабой стационарности процесса $"MA"(oo)$
$ y_t = a_0 + epsilon_t + beta_1 epsilon_(t - 1) + beta_2 epsilon_(t - 2) + ... $

Математическое ожидание процесса равно:
$ Ex y_t = a_0 $

Дисперсия процесса равна:
$ Var y_t = sigma^2 sum^oo_(i = 0) beta^2_i $

Авторегрессии процесса равны:
$ gamma_s = sigma^2 sum^oo_(i = 0) beta_i beta_(i + s) $

Как можно понять из предыдущих результатов, процесс скользящего среднего *конечного* порядка *всегда* слабо стационарен.
Для бесконечного MA процесса это не так: для существования вторых моментов процесса необходимо выполнение следующего условия
$ sum^oo_(i = 0) abs(beta_i) < oo $
