#set document(title: [Распределение хи-квадрат])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим вектор $Vect(x)$ длины $p$ такой, что $Vect(x) tilde.op N (Vect(0),Vect(I)_p)$.
Тогда случайная величина $Vect(x)'Vect(x)$ будет иметь распределение хи-квадрат с $p$ степенями свободы $chi^2_p$.

Более того, если $Vect(x) tilde.op N (Vect(0),q^2 Vect(I)_p)$, то
$ frac(Vect(x)^(prime)Vect(x), q^2)tilde chi^2_p $

Пусть $Vect(A)$ — симметричная идемпотентная матрица ранга $r$.
Тогда #cite(<pierse2021gls>)
$ frac(Vect(x)^(prime)Vect(A) Vect(x), q^2)tilde chi^2_r $

#proof[
  Матрица $Vect(A)$ может быть спектрально разложена:
  $ Vect(A) = Vect(V) Vect(Lambda) Vect(V)^(prime) $
  где $Vect(V)$ — матрица собственных векторов такая, что $Vect(V)^(prime)Vect(V) = Vect(I)_p$, $Vect(Lambda)$ — диагональная матрица с собственными значениями на главной диагонали.

  Отсюда
  $
    Vect(x)^(prime)Vect(A) Vect(x) = Vect(x)^(prime)Vect(V) Vect(Lambda) Vect(V)^(prime)Vect(x) = Vect(z)^(prime)Vect(Lambda) Vect(z)
  $
  причем $Vect(z) tilde.op N (Vect(0),q^2 Vect(V)^(prime)Vect(V)) = N(Vect(0),q^2 Vect(I)_p)$.
  С другой стороны, так как $Vect(A)$ симметрична и идемпотентна, то ее собственные значения могут принимать значения только $0$ или $1$, причем число значений, равных $1$, равно рангу матрицы.

  Таким образом
  $
    Vect(z)^(prime)Vect(Lambda) Vect(z) = sum^p_(i = 1)lambda_i z^2_i = sum^r_(i = 1)z^2_i = Vect(z)^(prime)_1 Vect(z)_1
  $
  откуда следует
  $ frac(Vect(x)^(prime)Vect(A) Vect(x), q^2) = frac(Vect(z)^(prime)_1 Vect(z)_1, q^2)tilde chi^2_r $
]

// END
#bibliography("/bibliography.bib")
