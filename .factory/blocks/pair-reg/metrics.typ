#set document(title: [Парная регрессия: критерии качества])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Для сравнения качества приближения реальных данных моделью введем два показателя: коэффициент детерминации $R^2$ и стандартную ошибку регрессии $italic("SER")$.

*Коэффициент детерминации* --- доля выборочной дисперсии $Y$, которая объясняется оцененной моделью.
$ R^2 = frac(italic("ESS"), italic("TSS")) = 1 - frac(italic("RSS"), italic("TSS")) $
Несложно показать, что
- $0 lt.eq R^2 lt.eq 1$;
- $R^2 = hat(beta)_1^2 s_X^2 / s_Y^2 = frac(s_(Y X)^2, s_X^2 s_Y^2) = r_(Y X)^2$;
- $R^2 = 0 arrow.l.r.double hat(beta)_1 = 0$.

*Стандартная ошибка регрессии* --- оценка стандартного отклонения случайных ошибок регрессии $u_i$.
$ italic("SER") = s_(hat(u)_i) = sqrt(frac(1, n - 2) sum_(i = 1)^n hat(u)_i^2) $

// END
