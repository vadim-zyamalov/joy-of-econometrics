#set document(title: [ARCH: критерии качества])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Так как "чистые" инновации в модели GARCH задаются последовательностью ${nu_t}$, то разумно использовать в качеcтве простейшей меры
$ italic("RSS")' = sum^T_(t = 1) hat(nu)^2_t = sum^T_(t = 1) frac(hat(epsilon)^2_t, hat(h)_t) $

Также в качестве меры качества модели можно рассматривать значение функции првдободобия
$
  2 ln L= - sum^T_(t = 1) [ ln hat(h)_t + frac(hat(epsilon)^2_t, hat(h)_t) ] - underbrace(T ln (2 pi), #text[часто опускается])
$

Если вас интересует получение максимально экономной модели, то можно построить информационные критерии
$
  italic("AIC") & = - 2 ln L+ 2 n \
  italic("SBC") & = - 2 ln L+ n ln (t)
$

// END
