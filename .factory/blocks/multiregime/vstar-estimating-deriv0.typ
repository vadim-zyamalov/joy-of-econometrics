#set document(title: [VSTAR: вывод FOC])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

The equation @eq-nls-2 derivation is pretty straightforward#footnote[Текст оставлен на английском, но он понятен и так.].
First, from #cite(<gentle2017matrix>) #cite(<magnus2019matrix>) we know, that
$
  dif f= tr [ (frac(d f, d A))' dif A ] \
  dif f= dif (tr f) = tr (dif f)
$
where $tr$ is the trace function, i.e. the sum of the diagonal elements of a matrix, $A$ is a matrix, $f$ is a scalar function.
We have
$ f = sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) $

Using the following properties of differential and trace
$
  dif A= (dif a_(i j)) \
  dif (A B) = dif A thin B + A thin dif B \
  dif tr A = tr (dif A) \
  dif A'= (dif A)' \
  tr A= tr A' \
  tr (A B) = tr (B A)) \
  tr (A + B) = tr A + tr B
$
we get the following chain of expressions
$
  dif f & = tr (dif sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)) = \
  & = tr sum^T_(t = 1) dif [ (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = \
  & = sum^T_(t = 1) tr dif [ (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = \
  & = sum^T_(t = 1) tr [ dif (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) + (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = \
  & = - sum^T_(t = 1) tr [ dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) + (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = \
  & = - sum^T_(t = 1) { tr [ dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] + tr [ (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] } = \
  & = - sum^T_(t = 1) { tr [ (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] + tr [ (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] } = \
  & = - 2 tr [ sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = bigast
$
Here we use $bigast$ to mark the break in the expression chain.
To proceed, let's simplify the differential inside the sum
$
  dif (Vect(Psi)'_(t)Vect(B)'Vect(x)_t) & = dif Vect(Psi'_(t)) (Vect(B)'Vect(x)_t) + Vect(Psi)'_(t)dif (Vect(B)'Vect(x)_t) = \
  & = Vect(Psi)'_(t)(dif Vect(B)' Vect(x)_t + Vect(B)'dif Vect(x)_t) = \
  & = Vect(Psi)'_(t)dif Vect(B)' thin Vect(x)_(t).
$
For every $t$ we can consider $Vect(Psi)_t$ and $Vect(x)_t$ as constants, hence their differentials are zero. With that, we get
$
  bigast& = - 2 tr [ sum^T_(t = 1) (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' Vect(Psi)'_(t)dif Vect(B)' Vect(x)_t ] = \
  & = - 2 tr [ sum^T_(t = 1) Vect(x)'_(t)dif Vect(B)_t med Vect(Psi)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) ] = bigast
$

From $tr (A B) = tr (B A)$ it follows that $tr (A_1 A_2 dots A_n) = tr (A_n A_1 dots A_(n - 1))$.
Then we have
$
  bigast& = - 2 tr [ sum^T_(t = 1) Vect(Psi)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) Vect(x)'_(t)dif Vect(B) ] = \
  & = tr { [ - 2 sum^T_(t = 1) Vect(Psi)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) Vect(x)'_(t) ] dif Vect(B) } .
$

Hence, we get
$
  frac(dif f, dif Vect(B)) = [ - 2 sum^T_(t = 1) Vect(Psi)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t) Vect(x)'_(t) ]' = - 2 sum^T_(t = 1) Vect(x)_t (Vect(y)_t - Vect(Psi)'_(t)Vect(B)'Vect(x)_t)' Vect(Psi)'_(t)
$

// END
