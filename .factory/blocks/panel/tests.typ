#set document(title: [Панельные модели: тесты])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

= Тест на правомочность использования модели пула

В данном тесте проводится сравнение оценок модели пула
$ Vect(y)_i = Vect(X)_i Vect(beta) + Vect(epsilon)_i $
против более общей модели
$ Vect(y)_i = Vect(X)_i Vect(beta)_i + Vect(epsilon)_i $

Нулевой гипотезой теста является $H_(0): Vect(beta)_i = Vect(beta), forall i$ @pierse2021panel.
При справедливости нулевой гипотезы $Vect(epsilon) tilde.op N (Vect(0),sigma^2_(epsilon) Vect(I)_(N T))$,
и для тестирования гипотезы может использоваться F-статистика
$ frac(N(T - K), (N - 1) K) frac(SSR_r - SSR_u, SSR_u) tilde.op F ((N - 1) K,N(T - K)), $
где $SSR_r$ — сумма квадратов остатков регрессии пула, а $SSR_u$
— сумма квадратов остатков общей модели.
Аналогичное тестирование можно провести с использованием введенной
выше оценки $hat(theta)$ @ratnikova2006vvedenieb: если
ошибка $Vect(u)$ имеет нормальное распределение, то
#math.equation(block: true, numbering: none)[
  $
    hat(sigma)^2_W & tilde frac(sigma^2_(epsilon), N T - N - K) chi^2_(N T - N - K), \
    hat(sigma)^2_B & tilde frac(sigma^2_(epsilon) + T sigma^2_(mu), N - K) chi^2_(N - K), \
    frac(hat(sigma)^2_(B)/ (sigma^2_(epsilon) + T sigma^2_(mu)), hat(sigma)^2_(W)/ sigma^2_(epsilon)) & tilde frac(chi^2_(N - K)/ (N - K), chi^2_(N T - N - K)/ (N T - N - K)) = F(N - K,N T - N - K),
  $
]
то есть при справедливости нулевой гипотезы $sigma^2_(mu) = 0$
$ display(frac(1, hat(theta)^2)) = frac(hat(sigma)^2_W, hat(sigma)^2_B) tilde.op F (N - K,N T - N - K) $

= Тест Хаусмана

Рассмотрим следующие гипотезы
$
  H_(0): & Corr (mu_i,Vect(X)_i) = 0 \
  H_(a): & Corr (mu_i,Vect(X)_i) != 0
$

Если справедлива нулевая гипотеза, то $hat(Vect(beta))_(R E)$ — состоятельная и асимптотически эффективная, а если альтернативная, то она — асимптотически смещенная; $hat(Vect(beta))_(F E)$ является состоятельной при обеих альтернативах.

В работе Мундлака @mundlak1978pooling предлагается рассматривать и FE, и RE модель как модели со случайным эффектом.
Однако в случае FE модели данный эффект коррелирован с регрессорами, что делает ОМНК оценки несостоятельными; при этом внутри-оценка, являющаяся оценкой, _условной_ относительно реализации случайных эффектов, остается состоятельной.

Введем три величины @ratnikova2006vvedenieb
$
  q_1 & = hat(Vect(beta))_W - hat(Vect(beta))_(R E), \
  q_2 & = hat(Vect(beta))_W - hat(Vect(beta))_B, \
  q_3 & = hat(Vect(beta))_(R E) - hat(Vect(beta))_(B)
$

С учетом разложения
$
  hat(Vect(beta))_(R E) = Vect(omega) hat(Vect(beta))_W + Vect(lambda) hat(Vect(beta))_B
$
можно показать, что
$
  q_1 & = (Vect(I) - Vect(omega)) (hat(Vect(beta))_W - hat(Vect(beta))_B) = (Vect(I) - Vect(omega)) q_2, \
  q_3 & = Vect(omega) (hat(Vect(beta))_W - hat(Vect(beta))_B) = Vect(omega) q_(2)
$

В силу данной пропорциональности статистика
$ H = q^(prime)(Var q)^(-1) q tilde chi^2_K $
будет иметь одно и то же значение для всех трех значений $q$.

Проще всего использовать внутри- и между-оценки, так как для них, в силу ортогональности $Vect(W)$ и $Vect(B)$ @ratnikova2006vvedenieb@pierse2021panel
$
  Var (hat(Vect(beta))_W - hat(Vect(beta))_B) & = Var hat(Vect(beta))_W + Var hat(Vect(beta))_B \
  Var hat(Vect(beta))_W & = sigma^2_W (Vect(X)^(prime) Vect(W) Vect(X))^(- 1) = sigma^2_(epsilon)(Vect(X)^(prime) Vect(W) Vect(X))^(- 1) \
  Var hat(Vect(beta))_B & = sigma^2_B (Vect(X)^(prime) Vect(B) Vect(X))^(- 1) = (sigma^2_(epsilon) + T sigma^2_(mu)) (Vect(X)^(prime) Vect(B) Vect(X))^(- 1)
$

В оригинальной статье Хаусмана @hausman1978specification приводится следующая формула, основанная на $q_1$:
$
  H = (hat(Vect(beta))_W - hat(Vect(beta))_(R E))^(prime)(Var hat(Vect(beta))_W - Var hat(Vect(beta))_(R E))^(- 1)(hat(Vect(beta))_W - hat(Vect(beta))_(R E))
$

// END
#bibliography("/bibliography.bib")
