#set document(title: [VSTAR: оценивание])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Если мы соберем все параметры из @eq-vstar-5, которые мы должны оценить, то получим
$ theta = { Vect(B),Omega,Gamma,C } $
где $Vect(B) = (Vect(B)_1,Vect(B)_2,...,Vect(B)_m)$, $Gamma = {gamma_(i j)}$, $C = {c_(i j)}$.

В работе #cite(<camacho2004vector>) предлагается оценивать параметры при помощи метода максимального правдоподобия.
#cite(<terasvirta1994specification>) #cite(<terasvirta2014specification>) #cite(<terasvirta2014linearity>) для этой цели используют нелинейный МНК.
$
  hat(theta) = arg min_(theta) sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) #<eq-nls-1>
$

Однако #cite(<terasvirta2014specification>) отмечают, что если зафиксировать значения $Gamma$ и $C$, то есть значения параметров
функции перехода, то система @eq-vstar-5 превращается в линейную VAR-модель, которую можно оценить обычным МНК.

Поэтому стратегия оценки следующая:
+ Построить сетку значений $Gamma$ и $C$, используя адекватные границы и плотность сетки.
+ В каждой точке сетки оценить систему по уравнениям МНК, используя соответствующие значения параметров переходной функции.
  Получить $hat(beta)_j$, то есть оценки коэффициентов для каждого уравнения, и вычислить SSR системы.
+ Взять точку сетки с минимальным значением SSR.
+ Использовать полученные оценки в качестве начальных значений для NLM.

Мы можем легко показать, что условие первого порядка для @eq-nls-1 — это
$ sum^T_(t = 1) Vect(x)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' Vect(Psi)'_(t)= 0 #<eq-nls-2> $
или
$
  sum^T_(t = 1) Vect(x)_t Vect(y)'_(t)Vect(Psi)'_(t)= sum^T_(t = 1) Vect(x)_t Vect(x)'_(t)Vect(B) Vect(Psi)_t Vect(Psi)'_(t)
$
Тогда для фиксированных $Gamma$ и $C$ мы получим
$
  op("vec") hat(Vect(B)) = [ T^(- 1) sum^T_(t = 1) (Vect(Psi)_t Vect(Psi)'_(t)) times.o(Vect(x)_t Vect(x)'_(t)) ]^(- 1) [ T^(- 1) sum^T_(t = 1) op("vec") (Vect(x)_t Vect(y)'_(t)Vect(Psi)'_(t)) ]
$
что можно упростить до
$
  op("vec") hat(Vect(B)) & = (M' M)^(- 1) M' op("vec") (Y') #<eq-nls-3> \
                       M & = (Upsilon_1,...,Upsilon_t)'                 & { T k times m k (p k + q) } nonumber \
               Upsilon_t & = Vect(Psi)_t times.o Vect(x)_t              &    { m k(p k + q) times k } nonumber
$

Ковариационная матрица $Omega$ оценивается следующим образом
$
      hat(Omega) & = T^(- 1) hat(E)' hat(E) \
          hat(E) & = (hat(epsilon)_1,...,hat(epsilon)_t)' \
  hat(epsilon)_t & = Vect(y)_t - Vect(Psi)'_(t)hat(Vect(B))' Vect(x)_t
$

После того, как мы получим начальные значения, мы можем получить окончательные оценки с помощью следующего итерационного процесса:
+ При заданной оценке $hat(Vect(B))$ оцените $Gamma$ и $C$ при помощи NLS.
+ Используя эти вновь полученные $Gamma$ и $C$, переоцените $hat(Vect(B))$.
+ Продолжайте, пока не будет достигнута сходимость.

// END
#bibliography("/bibliography.bib")
