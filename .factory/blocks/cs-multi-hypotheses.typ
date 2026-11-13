#set document(title: [Множественная регрессия: тестирование гипотез])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Тестирование гипотез для одного коэффициента *ничем* не отличается от парной регрессии.

Формула для коинтеграционной матрицы вектора коэффициентов $hat(beta)$ в условиях гомоскедастичности ошибок имеет вид
$
       Sigma_(hat(Vect(beta))) & = sigma^2_u (Vect(X)' Vect(X))^(-1) \
  hat(Sigma)_(hat(Vect(beta))) & = s^2_hat(u) (Vect(X)' Vect(X))^(-1)
$

#proof[
  $
    hat(Vect(beta)) & = (Vect(X)' Vect(X))^(-1) Vect(X)' Vect(Y) = \
                    & = (Vect(X)' Vect(X))^(-1) Vect(X)' (Vect(X)Vect(beta) + Vect(u)) = \
                    & = Vect(beta) + (Vect(X)' Vect(X))^(-1) Vect(X)' Vect(u)
  $

  По определению
  $
    Sigma_hat(Vect(beta)) & = Ex[(hat(Vect(beta)) - Vect(beta))(hat(Vect(beta)) - Vect(beta))' vert Vect(X)] =\
    & = Ex[(Vect(X)' Vect(X))^(-1) Vect(X)' Vect(u) Vect(u)' Vect(X) (Vect(X)' Vect(X))^(-1) vert Vect(X)] =\
    & = (Vect(X)' Vect(X))^(-1) Vect(X)' Ex[Vect(u) Vect(u)' vert Vect(X)] Vect(X) (Vect(X)' Vect(X))^(-1) =\
    & = sigma^2_u (Vect(X)' Vect(X))^(-1) Vect(X)' Vect(I) Vect(X) (Vect(X)' Vect(X))^(-1) =\
    & = sigma^2_u (Vect(X)' Vect(X))^(-1)
  $
]

Проверим справедливость этой формулы на примере парной регрессии.
Посмотрим на матрицу
$ X = mat(delim: "(", 1, x_1; 1, x_2; dots.v, dots.v; 1, x_n) $
Первый столбец отвечает за свободный член, а второй --- за $X$.

Легко показать, что
$
  Vect(X)' Vect(X) & = mat(delim: "(", n, sum_(i = 1)^n x_i; sum_(i = 1)^n x_i, sum_(i = 1)^n x_i^2) \
  det (Vect(X)' Vect(X)) & = n sum_(i = 1)^n x_i^2 - (sum_(i = 1)^n x_i)^2 = n sum_(i = 1)^n (x_i - macron(x))^2 \
  (Vect(X)' Vect(X))^(-1) & = 1/n frac(1, sum_(i = 1)^n (x_i - macron(x))^2) mat(delim: "(", sum_(i = 1)^n x_i^2, - sum_(i = 1)^n x_i; - sum_(i = 1)^n x_i, n)
$

Если внимательно посмотреть на главную диагональ, то мы увидим знакомые формулы.

В случае гетероскедастичности ковариационная матрица имеет вид
$
  Sigma_(hat(Vect(beta))) & = (Vect(X)' Vect(X))^(-1)(Vect(X)' Sigma_u Vect(X))(Vect(X)' Vect(X))^(-1) \
  hat(Sigma)^(H C)_(hat(Vect(beta))) & = (Vect(X)' Vect(X))^(-1)(Vect(X)' op("diag") {hat(u)^2_1, dots, hat(u)^2_n}Vect(X))(Vect(X)' Vect(X))^(-1)
$
Последняя формула --- стандартные ошибки Уайта.

= Тестирование множественных гипотез

Под множественной гипотезой мы понимаем гипотезу, в рамках которой *одновременно* тестируется несколько ограничений.
Тут c тестированием не все так однозначно. Хочется упростить себе жизнь и тестровать такую гипотезу с использованием отдельных $t$-статистик.

Это неправильно, так как мы будем слишком часто отвергать нулевую гипотезу.

Пусть $t_1$ и $t_2$ --- независимые (для простоты) $t$-статистики для двух коэффициентов регрессии.
Мы решили отвергать $H_(0): beta_1 = beta_2 = 0$ на уровне значимости $0.05$ если хотя бы одна статистика по абсолютному значению превышает критический уровень $1.96$.

Получим
$
  P_(H_0) & (bar(t_1) > 1.96 thin #text[и/или] thin bar(t_2) > 1.96) = \
          & = 1 - P_(H_0)(bar(t_1) <= 1.96 thin #text[и] thin bar(t_2) <= 1.96) = \
          & = 1 - P_(H_0)(bar(t_1) <= 1.96) times P_(H_0)(bar(t_2) <= 1.96) = \
          & = 1 - 0.95 times 0.95 = 0.0975 = 9.75 % != 5 %
$

Если очень нужно использовать для тестирования значения $t$-статистик, то следует применить поправку Бонферрони: нужно для каждого отдельной $t$-статистики использовать критическое значение не для уровня значимости $alpha$, а $alpha slash q$, где $q$ --- число ограничений.

Но лучше пользоваться $F$-тестом.
Для данного примера $F$-статистика имеет вид
$ F = 1/n (frac(t_1^2 + t_2^2 - 2 hat(rho)_(t_1,t_2)t_1 t_2, 1 - hat(rho)^2_(t_1,t_2))) $

В больших выборках $F limits(tilde)^(#text[asy.]) chi^2_q slash q$.

Если ошибки гомоскедастичны, то
$
  F = frac((R_("UR")^2 - R_("R")^2) slash q, (1 - R_("UR")^2) slash (n - k - 1)) = frac((italic("RSS")_("R") - italic("RSS")_("UR")) slash q, italic("RSS")_("UR") slash (n - k - 1))
$
где $R_R^2, italic("RSS")_R$ --- $R^2$ и $italic("RSS")$ в модели с ограничениями,
$R^2_(U R), italic("RSS")_(U R)$ --- $R^2$ и $italic("RSS")$ в модели без ограничений,
$k$ --- число переменных в модели без ограничений.
На малых выборках $F tilde F(q, n - k - 1)$.

Если ошибки гетероскедастичны, то $F tilde.not chi^2_q slash q$;
нужно использовать статистику Вальда, устойчивую к гетероскедастичности
$
  F = frac((Vect(R) hat(Vect(beta)) - Vect(r))' (Vect(R) hat(Sigma)^(H C)_(hat(Vect(beta))) Vect(R)' )^(-1) (Vect(R) hat(Vect(beta)) - Vect(r)), q)
$
где $Vect(R)$ и $Vect(r)$ задают линейные ограничения на коэффициенты модели $ Vect(R) hat(Vect(beta)) = Vect(r) $

// END
