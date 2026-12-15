#set document(title: [STAR: тестирование])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Вы уже должны догадаться, что LM-тесты нам не подходят.
Терясвирта #cite(<terasvirta2014specification>) предложил простой тест, позволяющий не только выявить STAR, но и определить
его тип: LSTAR или ESTAR.

Для описания общей идеи обозначим $x = - gamma (s_t - c)$.
Тогда
$ G (s_(t); gamma,c) = G(x) approx G(0) + G'(0) x + frac(G''(0), 2 !) x^2 + frac(G'''(0), 3 !) x^3 $
Можно показать, что
$
  #text[LSTAR] & : & G(x) & approx x/4- frac(x^3, 48) \
  #text[ESTAR] & : & G(x) & approx x^2
$

LSTAR-модель примет вид
$ y_t = alpha_0 + alpha_1 y_(t - 1) + ...+ (beta_0 + beta_1 y_(t - 1) + ...) (x/4- frac(x^3, 48)) + epsilon_t $
ESTAR-модель примет вид
$ y_t = alpha_0 + alpha_1 y_(t - 1) + ...+ (beta_0 + beta_1 y_(t - 1) + ...) x^2 + epsilon_t $

После обратной подстановки $x$ получим для LSTAR
$ y_t = a' x_t + beta'_(1)s_t x_t + beta'_(2)s^2_t x_t + beta'_(3)s^3_t x_t + epsilon_t $
и для ESTAR
$ y_t = a' x_t + beta'_(1)s_t x_t + beta'_(2)s^2_t x_t + epsilon_t $
то есть аппроксимация ESTAR входит в LSTAR.

#cite(<escribano1999improved>) предлагают раскладывать $G$ для ESTAR до 4 степени, тогда имеем
$ y_t = a' x_t + beta'_(1)s_t x_t + beta'_(2)s^2_t x_t + beta'_(3) s^3_t x_t + beta'_(4)s^4_t x_t + epsilon_t $

Для тестирования LSTAR нужно оценить полученную приближенную модель и протестировать $H_(0) : beta_1 = beta_2 = beta_3 = 0$:
- $T R^2 tilde chi^2 (3(p + 1))$
- $F sim F (3(p + 1) ;T - 4(p + 1))$

Для ESTAR:
- $T R^2 tilde chi^2 (4(p + 1))$
- $F sim F (4(p + 1); T - 5(p + 1))$

// END
#bibliography("/bibliography.bib")
