#set document(title: [Векторные авторегрессии: импульсные отклики])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Последовательность $psi^((s))_(i j), s = 0,1,2,...$ называется *функцией импульсных откликов* переменной $y_(i t)$ в момент времени $t_0,t_0 + 1,...$ на шок в переменной $y_(j t)$, где $psi^((s))_(i j)$ — последовательность коэффициентов VMA($oo$) представления стационарной VAR(p)
$
  Vect(y)_t & = Vect(mu) + (I_n - Phi_1 L - dots.h.c - Phi_p L^p)^(-1) Vect(v)_t = \
            & = Vect(mu) + Psi_0 Vect(v)_t + Psi_1 Vect(v)_(t - 1) + Psi_2 Vect(v)_(t - 2) + dots.h.c
$
Под шоком мы понимаем величину, равную 1 стандартному отклонению ошибки $v_(j t)$ в момент времени $t_0$.

Если принять во внимание структурную матрицу $B$, то можно получить _ортогонализированные_ импульсные отклики
$
  Vect(y)_t & = Vect(mu) + (I_n - Phi_1 L - dots.h.c - Phi_p L^p)^(-1) B^(-1) Vect(epsilon)_t = \
  & = Vect(mu) + underbrace(Psi_0 B^(-1), Xi_0) Vect(epsilon)_t + underbrace(Psi_1 B^(-1), Xi_1) Vect(epsilon)_(t - 1) + underbrace(Psi_2 B^(-1), Xi_2) Vect(epsilon)_(t - 2) + dots.h.c
$
