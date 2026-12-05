#set document(title: [Коэффициенты детерминации])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим ситуацию, когда данные могут быть взвешены с весами $w_(i t)$.

/ #[Совокупный $R^2$]: данный коэффициент детерминации считается на основе результатов оценивания модели сквозной регрессии.
  $ R^2_"overall" = Corr^2 (y_(i t), Vect(x)_(i t) hat(Vect(beta))) $

  В случае взвешенных данных можно воспользоваться следующей формулой
  $
          R^2_"overall" & = 1 - frac(sum_i sum_t epsilon^2_(i t, w), sum_i sum_t tilde(y)^2_(i t, w)) \
     epsilon^2_(i t, w) & = sqrt(w_(i t)) (y_(i t) - Vect(x)_(i t) hat(Vect(beta))) \
    tilde(y)^2_(i t, w) & = sqrt(w_(i t)) (y_(i t) - overline(y)_w) \
          overline(y)_w & = frac(sum_i sum_t w_(i t) y_(i t), sum_i sum_t w_(i t))
  $

/ #["Внутри" $R^2$]: данный коэффициент детерминации считается на основе результатов оценивания FE-модели.
  $ R^2_"within" = Corr^2 [(y_(i t) - overline(y)_i), (Vect(x)_(i t) - overline(Vect(x))_i) hat(Vect(beta))] $

  В случае взвешенных данных можно воспользоваться следующей формулой
  $
         R^2_"within" & = 1 - frac(sum_i sum_t epsilon^2_(i t, w), sum_i sum_t tilde(y)^2_(i t, w)) \
     epsilon_(i t, w) & = sqrt(w_(i t)) (y_(i t) - Vect(x)_(i t) hat(Vect(beta))) \
    tilde(y)_(i t, w) & = sqrt(w_(i t)) (y_(i t) - overline(y)_(i w)) \
    overline(y)_(i w) & = frac(sum_t w_(i t) y_(i t), sum_t w_(i t))
  $

/ #["Между" $R^2$]: данный коэффициент детерминации считается на основе результатов оценивания between-модели.
  $ R^2_"between" = Corr^2 [overline(y)_i, overline(Vect(x))_i hat(Vect(beta))] $

  В случае взвешенных данных можно воспользоваться следующей формулой
  $
              R^2_"between" & = 1 - frac(sum_i epsilon^2_(i, w), sum_i tilde(y)^2_(i, w)) \
             epsilon_(i, w) & = sqrt(w_i) (overline(y)_(i, w) - overline(Vect(x))_(i, w) hat(Vect(beta))) \
            tilde(y)_(i, w) & = sqrt(w_(i)) (overline(y)_(i, w) - overline(overline(y))_w) \
    overline(overline(y))_w & = frac(sum_i w_i overline(y)_(i, w), sum_i w_i) \
                        w_i & = frac(sum_t w_(i t), sum_i sum_t w_(i t))
  $

// END
