#set document(title: [VSTAR: IRF])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим "обычную" однорежимную VAR модель
$ Vect(y)_t = A_0 + A_1 Vect(y)_(t - 1) + ...+ A_p Vect(y)_(t - p) + epsilon_t $

Как показано, например, в #cite(<lutkepohl2005New>), эту модель можно переписать в виде
$ Vect(y)_t = A_0 + sum^(infinity)_(i = 0) Phi_i epsilon_(t - i) $
или
$ Vect(y)_t = A_0 + sum^(infinity)_(i = 0) Theta_i w_(t - i) $
где $Theta_i = Phi_i P$, $w_t = epsilon_t P$, $Phi_0 = I$,
$Phi_i = sum^i_(j = 1) Phi_(i - j) A_j$.
$Phi_i$ и $Theta_i$ интерпретируют как импульсные отклики.

В силу того, что в нелинейных моделях *возможна* смена режимов и, соответственно, коэффициентов, то подобный фокус в них неприменим.
Для построения графиков функций импульсных откликов была предложена методология *обобщенных* IRF #cite(<koop1996impulse>).
Основная формула
$
  italic("GI")_(Vect(y)) (n,v_t,omega_(t - 1)) = Ex [ Vect(y)_(t + n) vert v_t,omega_(t - 1) ] - Ex [ Vect(y)_(t + n) vert omega_(t - 1) ]
$
или, если предположить, что $italic("GI")_Y$ порождается тем же процессом, что и $Vect(y)_t$,
$
  italic("GI")_(Vect(y)) (n,V_t,Omega_(t - 1)) = Ex [ Vect(y)_(t + n) vert V_t,Omega_(t - 1) ] - Ex [ Vect(y)_(t + n) vert Omega_(t - 1) ]
$

Свойства $italic("GI")_Y$:
+ $Ex [ italic("GI")_(Vect(y)) (n,V_t,Omega_(t - 1)) ] = Vect(0)$ — безусловное матожидание;
+ $Ex [ italic("GI")_(Vect(y)) (n,V_t,omega_(t - 1)) ] = Vect(0)$ — матожидание, условное относительно истории;
+ $Ex [ italic("GI")_(Vect(y)) (n,v_t,Omega_(t - 1)) ] = Ex [ Vect(y)_(t + n) vert v_t ] - Ex [ Vect(y)_(t + n) ]$ — матожидание, условное относительно шока.

// END
#bibliography("/bibliography.bib")
