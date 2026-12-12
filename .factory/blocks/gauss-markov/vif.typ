#set document(title: [Вывод формулы для VIF])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

На прошлой лекции мы увидели, что при выполнении условий теоремы Гаусса-Маркова
$ Var (hat(Vect(beta)) vert thin Vect(X)) = sigma^2_u (Vect(X)^(prime)Vect(X))^(- 1) $
откуда $Var (hat(Vect(beta))_k vert thin Vect(X)) = sigma^2_(u)[ (Vect(X)'Vect(X))^(- 1) ]_(k k)$.

Перестановкой столбцов матрицы $Vect(X)$ поставим $k$-й регрессор на первое место.
Предположим также, что он центрирован.
Воспользовавшись
формулами для регрессии по частям, получим #cite(<taboga2021variance>)
$ [ (Vect(X)^(prime)Vect(X))^(- 1) ]_(11) = (Vect(X)^(prime)_1 Vect(M)_(- 1)Vect(X)_1)^(- 1) = bigast $

Так как $Vect(X)_1$ — вектор-столбец, то $[ (Vect(X)^(prime)Vect(X))^(- 1) ]_(11)$ — скаляр, то есть
$
  bigast & = frac(1, Vect(X)^(prime)_1 Vect(M)_(- 1)Vect(X)_1) = \
         & = frac(1, Vect(X)^(prime)_1 Vect(M)_(- 1)Vect(M)_(- 1)Vect(X)_1) = \
         & = frac(1, (Vect(M)_(- 1)Vect(X)_1)^(prime)Vect(M)_(- 1)Vect(X)_1) = frac(1, eta' eta)
$
где $eta$ — остатки регрессии $Vect(X)_1$ на $Vect(X)_(- 1)$ (все остальные регрессоры).

Тогда, помня, что $Vect(X)_1$ центрирован, получим, что коэффициент детерминации в регрессии $Vect(X)_1$ на $Vect(X)_(- 1)$ равен
$
  R^2_1 = 1 - frac(eta^(prime) eta, Vect(X)'_(1)Vect(X)_1) \
  eta^(prime) eta = Vect(X)^(prime)_1 Vect(X)_1 (1 - R^2_1) \
  frac(1, eta^(prime) eta) = (Vect(X)^(prime)_1 Vect(X)_1)^(- 1)frac(1, 1 - R^2_1)
$

То есть
$ Var (hat(Vect(beta))_1 vert thin Vect(X)) = sigma^2_u (Vect(X)^(prime)_1 Vect(X)_1)^(- 1)frac(1, 1 - R^2_1) $
При этом, если $Vect(X)_1$ ортогонален $Vect(X)_(- 1)$, то есть
$Vect(X)_(1)'Vect(X)_(- 1 = 0$, то
$ Var (hat(Vect(beta))_1 vert thin Vect(X)) = sigma^2_u (Vect(X)^(prime)_1 Vect(X)_1)^(- 1) $

То есть VIF равен отношению дисперсии оценки коэффициента при интересующей нас переменной к гипотетической дисперсии, если бы переменная была
бы ортогональной другим регрессорам.

Для практических расчетов удобно использовать эквивалентную формулу
$
  italic("VIF")_k = frac(Var (hat(Vect(beta))_k vert Vect(X)), sigma^2_u (Vect(X)^(prime)_k Vect(X)_k)^(-1)) = frac(sigma^2_(u)[ (Vect(X)^(prime)Vect(X))^(- 1) ]_(k k), sigma^2_u (Vect(X)^(prime)_k Vect(X)_k)^(- 1)) = frac([ (Vect(X)^(prime)Vect(X))^(- 1) ]_(k k), (Vect(X)^(prime)_k Vect(X)_k)^(- 1))
$

// END
#bibliography("/bibliography.bib")
