#set document(title: [Модели бинарного выбора: линейная модель])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Простейшая модель, имеющая вид
$ vv(y) = vv(X) vv(beta) + vv(u) $
где $vv(y)$ принимает значения $0$ или $1$, и $Ex (vv(u)) = vv(0)$.

Условное математическое ожидание $i$-го наблюдения равно
$ Ex (vv(y)_i vert vv(x)_i) = vv(x)^prime_i vv(beta) $
Данное математическое ожидание следует интерпретировать как вероятность $Pr (y_i = 1)$ #cite(<pierse2021limited>).

В этом месте возникает первая проблема линейной модели:
#box(width: 100%, inset: 0.5em, stroke: 0.2em)[
  Линейная модель вероятности не может гарантировать того, что условное математическое ожидание будет ограничено между $0$ и $1$!
]

Более того, так как $y_i$ принимает только два значения: $0$ и $1$ — то ошибка $u_i$ также принимает только два значения
$
  u_i = cases(
    -vv(x)^prime_i vv(beta) & " если " y_i = 0,
    1 - vv(x)^prime_i vv(beta) & " если " y_i = 1
  )
$

Из условия $Ex (u_i) = 0$ следует, что
$
  Pr (- vv(x)^prime_i vv(beta)) + (1 - p) (1 - vv(x)^prime_i vv(beta)) = 0 \
  1 - p - vv(x)^prime_i vv(beta) = 0 \ Pr= 1 - vv(x)^prime_i vv(beta)
$
то есть $Pr (- vv(x)_i^prime vv(beta)) = 1 - vv(x)_i^prime vv(beta)$ и $Pr (1 - vv(x)_i^prime vv(beta)) = vv(x)_i^prime vv(beta)$.
Отсюда легко увидеть, что
$
  Var[u_i] & = sum u^2_i Pr (u_i) = \
  & = (- vv(x)^prime_i vv(beta))^2 (1 - vv(x)^prime_i vv(beta)) + (1 - vv(x)^prime_i vv(beta))^2 vv(x)^prime_i vv(beta) = \
  & = vv(x)^prime_i vv(beta) (1 - vv(x)^prime_i vv(beta))
$
то есть дисперсия ошибки _гетероскедастична_, и МНК оценки будут неэффективными.

Если рассмотреть подобранные значения
$ hat(y)_i = vv(x)^prime_i hat(vv(beta)) $
то оценкой дисперсии $Var[u_i]$ будет $hat(sigma)^2_i = hat(y)_i (1 - hat(y)_i)$.
Используя эти оценки, можно построить матрицу
$
  vv(L) = mat(
    delim: "(", frac(1, hat(sigma)_1);
    , dots.down;
    , , frac(1, hat(sigma)_N)
  )
$
которую следует использовать для доступного ВМНК.
#box(width: 100%, inset: 0.5em, stroke: 0.2em)[
  Как уже было сказано ранее, линейная модель вероятности не может гарантировать того, что условное математическое ожидание будет ограничено между $0$ и $1$.
  Нетрудно убедиться, что в этом случае $hat(sigma)^2_i< 0$.
]

// END
#bibliography("/bibliography.bib")
