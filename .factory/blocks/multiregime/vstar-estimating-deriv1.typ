#set document(title: [VSTAR: вывод формулы МНК])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Let's go back to
$
  op("vec") hat(Vect(B)) = [ T^(-1) sum_(t = 1)^T (Vect(Psi)_t Vect(Psi)'_(t)) times.o (Vect(x)_t Vect(x)'_(t)) ]^(-1) [ T^(- 1) sum^T_(t = 1) op("vec") (Vect(x)_t Vect(y)'_(t)Vect(Psi)'_(t)) ] = bigast
$
From #cite(<gentle2017matrix>) we can get the following properties of Kronecker product
$
  (A times.o B)' = A' times.o B' \
  (A times.o B) (C times.o D) = (A C) times.o (B D) \
  op("vec") (A B C) = (C' times.o A) op("vec") B
$
The corresponding matrix products should exist.
Then we have
$
  bigast= [ T^(- 1) sum^T_(t = 1) (Vect(Psi)_t times.o Vect(x)_t) (Vect(Psi)'_(t)times.o Vect(x)'_(t)) ]^(- 1) [ T^(- 1) sum^T_(t = 1) (Vect(Psi)_t times.o Vect(x)_t) op("vec") Vect(x)'_(t) ] = bigast
$

As $Vect(y)_t$ is already a vector then $op("vec") Vect(y)'_(t)= op("vec") Vect(y)_t$.
Hence we have
$
  bigast& = [ sum^T_(t = 1) (Vect(Psi)_t times.o Vect(x)_t) (Vect(Psi)'_(t)times.o Vect(x)'_(t)) ]^(- 1) [ sum^T_(t = 1) (Vect(Psi)_t times.o Vect(x)_t) op("vec") Vect(y)_t ] = \
  & = [ sum^T_(t = 1) Upsilon_t Upsilon'_(t) ]^(- 1) [ sum^T_(t = 1) Upsilon_t op("vec") Vect(y)_t ]
$

Setting $M = (Upsilon_1,Upsilon_2,...,Upsilon_T)'$ we can see that
$ sum^T_(t = 1) Upsilon_t Upsilon'_(t)= M' M $

Setting $Vect(Y) = (Vect(y)'_(1),..., Vect(y)'_(T))'$ we can get
$ sum^T_(t = 1) Upsilon_t op("vec") Vect(y)_t = M' op("vec") (Vect(Y)') $

Hence, we get @eq-nls-3.
In the package#footnote[Данный текст взят из виньетки пакета, который лектор писал для своих нужд при написании своей диссертации.
  Лектору хотелось разобраться в формулах из статьи #cite(<terasvirta2014specification>).
  На сегодняшний день этот пакет уже не нужен, так как в феврале 2024 был опубликован более адекватно написанный пакет...]
the matrix $M$ is built in more vectorized form to avoid loops as much as possible.
The matrix $M$ is defined as follows
$ M= [ mat(
    delim: "(", 1, g_1 (s_1), ..., g_(m - 1) (s_1);
    dots.v, dots.v, , dots.v;
    1, g_1 (s_T), ..., g_(m - 1) (s_T)
  ) times.o I_k times.o e'_(k p + q) ] dot.o [ e'_(k m) times.o Vect(X) times.o e_k ] $ where $g_k (s) = g(s vert gamma_k,c_k)$, $e_N = autolr(underbrace(#[$1,...,1$], N))'$.
$dot.o$ denotes Hadamard (element-wize) product.

// END
#bibliography("/bibliography.bib")
