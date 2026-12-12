#set document(title: [Модель со случайными эффектами])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Предположим теперь, что индивидуальные эффекты в
$
  y_(i t) = Vect(x)^(prime)_(i t) Vect(beta) + mu_i + u_(i j),
  #<eq-ch7-FE>
$
теперь не константы, а случайные величины, некоррелированные с регрессорами и ошибками $Vect(epsilon)$.

Перепишем модель в виде
$
  Vect(y) & = Vect(X) Vect(beta) + Vect(u) \
  u_(i t) & = mu_i + epsilon_(i t)
$

Исходя из предположений относительно ошибок и случайных эффектов
$
  Ex (Vect(epsilon) Vect(epsilon)^(prime)) & = sigma^2_(epsilon)Vect(I)_(N T), \
            Ex (Vect(mu) Vect(mu)^(prime)) & = sigma^2_(mu)Vect(I)_N, \
       Ex (Vect(mu) Vect(epsilon)^(prime)) & = Vect(0),
$
ковариационная матрица для $Vect(u)_i$ имеет вид
$
  Vect(Sigma) = Ex (Vect(u)_i Vect(u)^(prime)_i) = mat(
    delim: "(", sigma^2_(mu) + sigma^2_(epsilon), sigma^2_(mu), dots.h.c, sigma^2_(mu);
    sigma^2_(mu), sigma^2_(mu) + sigma^2_(epsilon), dots.h.c, sigma^2_(mu);
    dots.v, dots.v, dots.down, dots.v;
    sigma^2_(mu), sigma^2_(mu), dots.h.c, sigma^2_(mu) + sigma^2_(epsilon)
  ) = sigma^2_(mu)Vect(J)_T + sigma^2_(epsilon)Vect(I)_T,
$
а ковариационная матрица $Vect(u)$
$
  Vect(Omega) = mat(
    delim: "(", Vect(Sigma), Vect(0), dots.h.c, Vect(0);
    Vect(0), Vect(Sigma), dots.h.c, Vect(0);
    dots.v, dots.v, dots.down, dots.v;
    Vect(0), Vect(0), dots.h.c, Vect(Sigma)
  ) = Vect(I)_N times.o Vect(Sigma)
$
Данные матрицы можно переписать через введенные выше операторы:
$
  Vect(Sigma) & = sigma^2_(mu)Vect(J)_T + sigma^2_(epsilon)Vect(I)_T = \
  & = T sigma^2_(mu)frac(Vect(J)_T, T) + sigma^2_(epsilon)(Vect(I)_T + frac(Vect(J)_T, T) - frac(Vect(J)_T, T)) = \
  & = (T sigma^2_(mu) + sigma^2_(epsilon)) frac(Vect(J)_T, T) + sigma^2_(epsilon)(Vect(I)_T - frac(Vect(J)_T, T)), \
  Vect(Omega) & = Vect(I)_N times.o Vect(Sigma) = \
  & = (T sigma^2_(mu) + sigma^2_(epsilon)) (Vect(I)_N times.o frac(Vect(J)_T, T)) + sigma^2_(epsilon)[ Vect(I)_n times.o(Vect(I)_T - frac(Vect(J)_T, T)) ] = \
  & = (T sigma^2_(mu) + sigma^2_(epsilon)) Vect(B) + sigma^2_(epsilon)Vect(W) = \
  & = sigma^2_(epsilon)(Vect(W) + frac(1, frac(sigma^2_(epsilon), T sigma^2_(mu) + sigma^2_(epsilon)))Vect(B)) = sigma^2_(epsilon)(Vect(W) + frac(1, theta^2)Vect(B)), \
  Vect(Omega)^(- 1) & = frac(1, sigma^2_(epsilon))(Vect(W) + theta^2 Vect(B))
  #<eq-ch7-omega.inv>
$
Данные формулы показывают, что ошибки модели со случайными эффектами
автокоррелированы, то есть FE-МНК оценки будут неэффективными; для
эффективных оценок следует воспользоваться обобщенным МНК
$
  hat(Vect(beta))_(R E) = (Vect(X)^(prime)Vect(Omega)^(- 1)Vect(X))^(- 1)Vect(X)^(prime)Vect(Omega)^(- 1)Vect(y),
  #<eq-ch7-RE>
$
заменив все неизвестные параметры генеральной совокупности выборочными
аналогами.
Кстати, из формул @eq-ch7-omega.inv и @eq-ch7-RE можно получить следующее представление
$
  hat(Vect(beta))_(R E) & = [ Vect(X)^(prime)(Vect(W) + theta^2 Vect(B)) Vect(X) ]^(- 1)Vect(X)^(prime)(Vect(W) + theta^2 Vect(B)) Vect(y) = \
  & = (Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime)Vect(W) Vect(y) + (Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)theta^2 Vect(X)^(prime)Vect(B) Vect(y) = \
  & = underbrace((Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)(Vect(X)^(prime)Vect(W) Vect(X)), Vect(omega)) (Vect(X)^(prime)Vect(W) Vect(X))^(- 1)Vect(X)^(prime)Vect(W) Vect(y) + zws \
  & wide + underbrace((Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)theta^2 (Vect(X)^(prime)Vect(B) Vect(X)), Vect(lambda)) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime)Vect(B) Vect(y) = \
  & = Vect(omega) hat(Vect(beta))_W + Vect(lambda) hat(Vect(beta))_B,
  #<eq-ch7-decomp>
$
причем
$
  Vect(omega) + Vect(lambda) & = (Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)(Vect(X)^(prime)Vect(W) Vect(X)) + (Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)theta^2 (Vect(X)^(prime)Vect(B) Vect(X)) = \
  & = (Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X))^(- 1)(Vect(X)^(prime)Vect(W) Vect(X) + theta^2 Vect(X)^(prime)Vect(B) Vect(X)) = Vect(I)
$
То есть ОМНК оценка коэффициентов является взвешенным средним внутри- и между-оценок.

= Интерпретация параметра тета

Дисперсия within-компоненты ошибки $u_(i t)$ равна
$
  op("Var")_W u_(i t) = op("Var") (u_(i t) - macron(u)_i) = op("Var") (epsilon_(i t) - overline(epsilon)_i) = sigma^2_(epsilon)(1 - 1/T)
$
Дисперсия between-компоненты ошибки $u_(i t)$ равна
$
  op("Var")_B u_(i t) = op("Var") macron(u)_i = op("Var") mu_i + op("Var") overline(epsilon)_i = sigma^2_(mu) + frac(sigma^2_(epsilon), T)
  #<eq-ch7-Var.B>
$
Отсюда
$ theta^2 = frac(1, T - 1)frac(op("Var")_W u_(i t), op("Var")_B u_(i t)), $
то есть $theta^2$ с точностью до множителя $display(frac(1, T - 1))$ является отношением дисперсий внутри- и между-компонент дисперсии ошибок.

= Оценивание параметра тета

Если взять остатки между-регрессии @ratnikova2006vvedenieb
$
  hat(Vect(u))_B & = Vect(B) Vect(y) - Vect(B) Vect(X) hat(Vect(beta))_B = \
  & = Vect(B) Vect(y) - Vect(B) Vect(X) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime)Vect(B) Vect(y) = \
  & = [ Vect(I) - Vect(B) Vect(X) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime) ] Vect(B) (Vect(X) Vect(beta) + Vect(u)) = \
  & = [ Vect(I) - Vect(B) Vect(X) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime) ] Vect(B) Vect(u) = \
  & = Vect(B) Vect(u) - Vect(B) Vect(X) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime)Vect(B) Vect(u) = \
  & = [ Vect(I) - underbrace(Vect(B) Vect(X) (Vect(X)^(prime)Vect(B) Vect(X))^(- 1)Vect(X)^(prime)Vect(B), Vect(P)_(B X)) ] Vect(B) Vect(u)
$
$
  Ex [ hat(Vect(u))^(prime)_B hat(Vect(u))_B ] & = Ex tr [ Vect(u)^(prime)Vect(B) (Vect(I) - Vect(P)_(B X)) Vect(B) Vect(u) ] = \
  & = tr [ Vect(B) (Vect(I) - Vect(P)_(B X)) Vect(B) Ex (Vect(u) Vect(u)^(prime)) ] = \
  & = tr [ Vect(B) (Vect(I) - Vect(P)_(B X)) Vect(B) Vect(Omega) ] = \
  & = tr [ Vect(B) (Vect(I) - Vect(P)_(B X)) Vect(B) sigma^2_(epsilon)(Vect(W) + frac(1, theta^2)Vect(B)) ] = \
  & = tr [ frac(sigma^2_(epsilon), theta^2)Vect(B) (Vect(I) - Vect(P)_(B X)) Vect(B) ] = frac(sigma^2_(epsilon), theta^2)tr [ (Vect(I) - Vect(P)_(B X)) Vect(B) ] = \
  & = frac(sigma^2_(epsilon), theta^2)op("rank") (Vect(B) - Vect(P)_(B X)) = (sigma^2_(epsilon) + T sigma^2_(mu)) (N - K)
$
Здесь мы пользуемся свойством следа матрицы $tr (A B) = tr (B A)$ и свойством $B = B B$.

То есть
$
  Ex [ display(frac(hat(Vect(u))^prime_B hat(Vect(u))_B, N - K)) ] & = sigma^2_B = sigma^2_(epsilon) + T sigma^2_(mu) \
  hat(sigma)^2_B & = display(frac(hat(Vect(u))^prime_B hat(Vect(u))_B, N - K))
$

Данная формула отличается от @eq-ch7-Var.B на множитель $T$, так как она рассчитывалась для вектора $hat(Vect(u))_B$ длиной $N T$, а @eq-ch7-Var.B — для вектора средних длиной $N$.

Аналогично
$ hat(sigma)^2_W = hat(sigma)^2_(epsilon) = frac(hat(Vect(u))^prime_W hat(Vect(u))_W, N T - N - K) $

В качестве оценки $theta^2$ можно использовать отношение
$ hat(theta)^2 = frac(hat(sigma)^2_W, hat(sigma)^2_B), $
поскольку
$
  plim_(N -> infinity)hat(theta)^2 = frac(plim_(N -> infinity)hat(sigma)^2_W, plim_(N -> infinity)hat(sigma)^2_B) = theta^(2)
$

// END
#bibliography("/bibliography.bib")
