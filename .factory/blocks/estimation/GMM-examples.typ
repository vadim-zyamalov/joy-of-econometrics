#set document(title: [GMM: примеры])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

= Линейная регрессия

Рассмотрим пример линейной регрессии
$ y_t = beta_0 + beta_1 x_(1,t) + beta_2 x_(2,t) + ...+ beta_k x_(k,t) + epsilon_t $
где выполняются все предпосылки МНК и условия теоремы Гаусса-Маркова.

Из курса эконометрики известно, что для МНК оценок модели#footnote[В том числе *без* свободного члена.]
выполняется
$
  sum^T_(t = 1) x_(j,t) e_t = sum^T_(t = 1) x_(j,t) (y_t - hat(beta)_0 - sum^k_(i = 1) beta_i x_(i,t)) = 0, j = 1,..., k
$
Очевидно, что в качестве моментных функций можно взять
$ x_(j,t) (y_t - hat(beta)_0 - sum^k_(i = 1) beta_i x_(i,t)) $

= Инструментальные переменные

Из теории метода инструментальных переменных известно, что инструменты должны удовлетворять двум свойствам:

+ релевантности, то есть $Cov(z_t, x_t) != 0$,
+ экзогенности, то есть $Cov(z_t, epsilon_t) = 0$.

Выборочный аналог второго свойства принимает вид
$ sum^T_(t = 1) z_t (y_t - beta_0 - beta_1 x_t) = 0 $
То есть в качестве моментных функций можно взять
$ z_t (y_t - beta_0 - beta_1 x_t) $

= ARMA(2, 1)

Взято из блога #link("https://allenfrostline.com/blog/gmm-estimation/")[_Янга (Аллена) Вонга_].
Рассмотрим модель ARMA(2,1)
$ y_t = alpha_1 y_(t - 1) + alpha_2 y_(t - 2) + underbrace(epsilon_t + theta_1 epsilon_t, nu_t) $
где $epsilon_t sim "WN"(0, 1)$.

Данная модель дает нам следующие кандидаты в моментные функции:
+ $Ex (nu_t) = 0$;
+ $Var(nu_t) = (1 + theta^2_1)$;
+ $Cov(nu_t, nu_(t - 1)) = theta_1$;
+ $Cov(nu_t, nu_(t - j)) = 0, j >= 2$.

Если ограничиться этими условиями, то $f(y_(t);beta)$ можно записать в виде
$
  f(y_(t); beta) = mat(
    delim: "[", y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2);
    (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2))^2 - (1 + theta^2_1);
    (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2)) (y_(t - 1) - alpha_1 y_(t - 2) - alpha_2 y_(t - 3)) - theta_(1);
    (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2)) (y_(t - 2) - alpha_1 y_(t - 3) - alpha_2 y_(t - 4))
  )
$
Откуда
$ Ex f(y_t, hat(beta)) = 0 $

Для расчета ковариационной матрицы и для целей процедуры оценивания рассчитаем частные производные $f(y_(t);beta)$:
$ frac(partial f, partial theta') = mat(delim: "[", cal(E)_1, cal(E)_2, cal(E)_3) $
$
  cal(E)_1 = mat(
    delim: "[", - y_(t - 1);
    - 2 y_(t - 1) (y_t - alpha_1 y_(t - 1) - alpha_2 x_(t - 2));
    - y_(t - 1) (y_(t - 1) - alpha_1 y_(t - 2) - alpha_2 y_(t - 3)) - y_(t - 2) (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2));
    - y_(t - 1) (y_(t - 2) - alpha_1 y_(t - 3) - alpha_2 y_(t - 4)) - y_(t - 3) (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2))
  )
$
$
  cal(E)_2 = mat(
    delim: "[", - y_(t - 2);
    - 2 y_(t - 2) (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2));
    - y_(t - 2) (y_(t - 1) - alpha_1 y_(t - 2) - alpha_2 y_(t - 3)) - y_(t - 3) (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2));
    - y_(t - 2) (y_(t - 2) - alpha_1 y_(t - 3) - alpha_2 y_(t - 4)) - y_(t - 4) (y_t - alpha_1 y_(t - 1) - alpha_2 y_(t - 2))
  )
$
$
  cal(E)_3 = mat(
    delim: "[", 0 ;
    - 2 theta_(1);
    - 1;
    0
  )
$

// END
#bibliography("/bibliography.bib")
