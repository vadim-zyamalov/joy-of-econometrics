#set document(title: [Векторные STAR модели])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

= TAR модели

Подробно останавливаться на TAR модели не стоит, так как принципиально ничего в их отношении не меняется.
$
  Vect(y)_t & = I_(t) [ A_(10) + sum^p_(i = 1) A_(1 i) Vect(y)_(t - i) ] + (1 - I_t) [ A_(20) + sum^r_(i = 1) A_(2 i) Vect(y)_(t - i) ] + Vect(epsilon)_t \ I_t & = cases(
    1 & s_(t - 1) > tau,
    0 & s_(t - 1) <= tau
  ) \ A_(i 0) & tilde (k times 1), i = 1,2 \ A_(i j) & tilde (k times k), i = 1,2, j = 1,...,{p,r }
$

= VSTAR модели

VSTAR модель — многомерное обобщение одномерной STAR модели, простейшая форма которой имеет вид #cite(<terasvirta2014specification>) #cite(<vandijk2000smooth>)
$ Vect(y)_t = phi.alt'_(1)Vect(x)_t + (phi.alt_2 - phi.alt_1)' Vect(x)_t g(s_t vert gamma,c) + epsilon_t $
где $Vect(x)_t$ — вектор *всех* регрессоров, включая лаги $Vect(y)_t$, экзогенные.
Согласно #cite(<rothman1999multivariate>), коинтеграционное отношение также может быть включено в список экзогенных переменных.

Очевидным обобщением является многорежимная STAR модель
$
  Vect(y)_t = phi.alt'_1 Vect(y)_t + tilde(phi.alt)'_2 Vect(y)_t g(s_t vert gamma_1,c_1) + tilde(phi.alt)'_3 Vect(y)_t g(s_t vert gamma_2,c_2) + ...+ epsilon_t
$
где подразумевается, что $c_(1) < c_(2) < c_(3) < ...$.

Если пойти дальше, то следующим очевидным обобщением STAR будет многомерная, или векторная STAR #cite(<camacho2004vector>).
Начнем с модели VAR(p) с одним режимом
$
  Vect(y)_t = A'_(1)Vect(y)_(t - 1) + A'_(2)Vect(y)_(t - 2) + ...+ A'_(p)Vect(y)_(t - p) + Phi' d_t + epsilon_t
$ <eq-vstar-1>
где $Vect(y)_t tilde (k times 1)$ — вектор эндогенных переменных, $d_t tilde (q times 1)$ — вектор всех детерминированных компонентов, $A_i tilde (k times k),Phi tilde (q times k)$ — матрицы соответствующих коэффициентов.

Модель @eq-vstar-1 можно записать в более компактной форме.
Если принять
$
          F & = (A'_(1),A'_(2),...,A'_(p), Phi' )'                              & { (p k + q) times k } \
  Vect(x)_t & = (Vect(y)'_(t - 1),Vect(y)'_(t - 2),...,Vect(y)'_(t - p),d'_(t)) & { (p k + 1) times 1 }
$
тогда @eq-vstar-1 примет следующий вид
$ Vect(y)_t = F' Vect(x)_t + epsilon_t #<eq-vstar-2> $

При помощи модели @eq-vstar-2 многомерная STAR модель может быть записана как
$
    Vect(y)_t & = [ sum^M_(i = 1) (G^i_t - G^(i + 1)_t) F'_(i) ] Vect(x)_t + epsilon_t #<eq-vstar-3> \
    epsilon_t & sim "WN"(0, Omega) nonumber \
        G^i_t & = op("diag") { g(s_(1 i t) vert gamma_(i 1),c_(i 1)),...,g(s_(k i t) vert gamma_(i k),c_(i k)) } nonumber \
        G^1_t & = I_k nonumber \
  G^(M + 1)_t & = 0 nonumber
$

@eq-vstar-3 можно перепараметризовать в виде
$
  Vect(y)_t & = (Vect(B)'_(1)+ G^1_t Vect(B)'_(2)+ ...+ G^(m - 1)_t Vect(B)'_(m)) Vect(x)_t + epsilon_t #<eq-vstar-4> \
  epsilon_t & sim "WN"(0, Omega) nonumber \
      G^i_t & = op("diag") { g(s_(1 i t) vert gamma_(i 1),c_(i 1)),...,g(s_(k i t) vert gamma_(i k),c_(i k)) } nonumber \
  Vect(B)_1 & = F_1 nonumber \
  Vect(B)_i & = F_i - F_(i - 1) nonumber
$
Если принять $Vect(Psi)_t = (I_k,G^1_t,...,G^(m - 1)_t)'$ и $Vect(B) = (Vect(B)_1,Vect(B)_2,...,Vect(B)_m)$, то @eq-vstar-4
примет вид
$ Vect(y)_t = Vect(Psi)'_(t)Vect(B)'Vect(x)_t + epsilon_t #<eq-vstar-5> $

Мы должны сделать важное замечание.
В самом общем случае *каждая* функция перехода $g$ для *каждого* режима имеет свои собственные $gamma_(i j)$ и $c_(i j)$ для *каждого* уравнения в системе!
Хотя это самая общая и гибкая спецификация, ее может быть трудно оценить из-за того, что $gamma_(i j)$ и $c_(i j)$ обычно оцениваются с помощью нелинейного МНК, а соответствующие начальные значения получаются с помощью поиска по сетке.

Поэтому было бы лучше уменьшить количество $gamma_(i j)$ и $c_(i j)$ настолько, насколько это возможно.
Самый простой, но подходящий в большинстве случаев способ — принять $gamma_(m 1) = gamma_(m 2) = ...= gamma_(m k) = gamma_m$ и $c_(m 1) = c_(m 2) = ...= c_(m k) = c_m$ для любого заданного режима $m$.
Это означает, что все уравнения системы будут иметь одну и ту же функцию перехода для любого заданного режима $m$.

Другими словами, матрица $G^m_t$ примет следующий вид
$ G^m_t = I_k g(s_t vert gamma_m,c_m) $

// END
#bibliography("/bibliography.bib")
