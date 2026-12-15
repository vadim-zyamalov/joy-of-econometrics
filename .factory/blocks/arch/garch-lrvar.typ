#set document(title: [GARCH: формула долгосрочной дисперсии])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим вывод формулы @eq-GARCH-LR, приведенный в статье #cite(<bollerslev1986generalized>, supplement: [прил. A1])#footnote[Данное доказательство основано на доказательстве аналогичного факта для ARCH модели, приведенного в статье #cite(<milhoj1985moment>).].

По построению имеем
$
  epsilon_t & = sqrt(h_t) nu_t \
       nu_t & tilde italic("WN") (0,1)
$

Воспользуемся этим для проведения последовательной подстановки
#fill-width-with-text[$
  h_t & = omega + sum^q_(i = 1) alpha_i epsilon^2_(t - i) + sum^p_(i = 1) beta_i h_(t - i) = \
  & = omega + sum^q_(i = 1) alpha_i h_(t - i) nu^2_(t - i) + sum^p_(i = 1) beta_i h_(t - i) = \
  & = omega + sum^q_(i = 1) alpha_i nu^2_(t - i) (omega + sum^q_(j = 1) alpha_j epsilon^2_(t - i - j) + sum^p_(j = 1) beta_j h_(t - i - j)) + sum^p_(i = 1) beta_i (#text[---\"---]) = \
  & = omega + omega (sum^q_(i = 1) alpha_i nu^2_(t - i) + sum^p_(i = 1) beta_i) + sum^q_(i = 1) alpha_i nu^2_(t - i) underbrace((sum^q_(j = 1) alpha_j epsilon^2_(t - i - j) + sum^p_(j = 1) beta_j h_(t - i - j)), Psi (t - i)) + sum^p_(i = 1) beta_i (#text[---\"---]) = bigast
$]
Если ввести обозначения
$
  M (t,0) & = 1, forall t \ M (t,1) & = sum^q_(i = 1) alpha_i nu^2_(t - i) + sum^p_(i = 1) beta_i = sum^q_(i = 1) alpha_i nu^2_(t - i) M(t - i,0) + sum^p_(i = 1) beta_i M(t - i,0)
$
то можно увидеть, что
$
  bigast& = omega M (t,0) + omega M (t,1) + underbrace(sum^q_(i = 1) alpha_i nu^2_(t - i) Psi (t - i) + sum^p_(i = 1) beta_i Psi (t - i), Phi (t)) = bigast
$

Рассмотрим последнее слагаемое
#fill-width-with-text[$
  Psi (t - i) & = sum^q_(j = 1) alpha_i epsilon^2_(t - i - j) + sum^p_(j = 1 j) beta_i h_(t - i - j) = \
  & = sum^q_(j = 1) alpha_j h_(t - i - j) nu^2_(t - i - j) + sum^p_(j = 1) beta_j h_(t - i - j) = \
  & = sum^q_(j = 1) alpha_j nu^2_(t - i - j) (omega + sum^q_(k = 1) alpha_k epsilon^2_(t - i - j - k) + sum^p_(k = 1) beta_k h_(t - i - j - k)) + sum^p_(j = 1) beta_j (#text[---\"---]) = \
  & = omega sum^q_(j = 1) alpha_j nu^2_(t - i - j) + \
  & wide + sum^q_(j = 1) alpha_j nu^2_(t - i - j) (sum^q_(k = 1) alpha_k epsilon^2_(t - i - j - k) + sum^p_(k = 1) beta_k h_(t - i - j - k)) + omega sum^p_(j = 1) beta_j + sum^p_(j = 1) beta_j (#text[---\"---]) = \
  & = omega M (t - i,1) + sum^q_(j = 1) alpha_j nu^2_(t - i - j) Psi (t - i - j) + sum^p_(j = 1) beta_j Psi (t - i - j)
$]
Получим отсюда
#fill-width-with-text[$
  Phi (t) = omega underbrace((sum^q_(i = 1) alpha_i nu^2_(t - i) M (t - i,1) + sum^q_(i = 1) beta_i M (t - i,1)), M (t,2)) + \
  + sum^q_(i = 1) alpha_i nu^2_(t - i) (sum^q_(j = 1) alpha_j nu^2_(t - i - j) Psi (t - i - j) + sum^p_(j = 1) beta_j Psi (t - i - j)) + sum^q_(i = 1) beta_i (#text[---\"---])
$]

Итого
$
  bigast= omega M (t,0) + omega M (t,1) + omega M (t,2) + sum^q_(i = 1) alpha_i nu^2_(t - i) Phi (t - i) + sum^q_(i = 1) beta_i Phi (t - i)
$
Очевидно, что выражение для $Phi$ описывается следующим рекуррентным
выражением
$
  Phi (tau) = omega M (tau,2) + sum^q_(i = 1) alpha_i nu^2_(t - i) Phi (tau - i) + sum^q_(i = 1) beta_i Phi (tau - i), #<eq-Phi-rec>
$
которое, если ввести соотношение $M(t,k) = sum^q_(i = 1) alpha_i nu^2_(t - i) M(t - i,k - 1) + sum^p_(i = 1) beta_i M(t - i,k - 1)$,
приводит к тому, что при бесконечном повторении таких подстановок
$ h_t = omega sum^(infinity)_(i = 0) M(t,i) $
Действительно, при первой подстановке @eq-Phi-rec в @eq-Phi-rec мы получим *два* значения $M(tau - i,2)$, которые
сольются в $M(tau,3)$;
помимо этого в выражении появятся *четыре* слагаемых с $Phi (tau - i - j)$, обернутых в такие суммы, что *четыре* значения $M(tau - i - j,2)$ сначала сольются в *два* значения $M(tau - i,3)$, которые дадут нам $M(tau,4)$.
При этом в выражении появятся *восемь* слагаемых с $Phi (tau - i - j - k)$, дающих *восемь* значений $M(tau - i - j - k,2) => M (tau,5)$ и *шестнадцать* слагаемых с $Phi (tau - i - j - k - l)$, и так далее.

На каждом шаге циклической подстановки мы будем получать $2^(lambda)$ значения $M(t - S,2) => M (t,lambda + 2)$ и $2^(lambda + 1)$ слагаемое с $Phi (t - S - i)$.
В силу того, что $nu_t$ — белый шум,
$ Ex M (t,k) = Ex M (s,k), forall t,s, $
то есть
$
  Ex M (t,k) & = (sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_i) Ex M (t,k - 1) = \
             & = (sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_i)^2 Ex M (t,k - 2) = \
             & = (sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_i)^3 Ex M (t,k - 3) = \
             & dots.v \
             & = (sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_i)^k
$
Отсюда
$
  Ex epsilon^2_t = Ex h_t & = omega sum^(infinity)_(i = 0) Ex M (t,i) = \
                          & = omega sum^(infinity)_(i = 0) (sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_i)^i = \
                          & = frac(omega, 1 - sum^q_(i = 1) alpha_i - sum^p_(i = 1) beta_i)
$
если $sum^q_(i = 1) alpha_i + sum^p_(i = 1) beta_(i) < 1$.

// END
#bibliography("/bibliography.bib")
