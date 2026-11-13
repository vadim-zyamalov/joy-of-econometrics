#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Пусть $y^* tilde.op N(mu, sigma^2)$.
Тогда случайная величина
$
  y = cases(
    y^* & " если " y_t in [a, b],
    0 & " иначе"
  )
$
будет иметь усеченное нормальное распределение.

Из определения плотности следует, что
$
  f(x) = cases(
    display(1/sigma frac(phi((x-mu)/sigma), Phi((b-mu)/sigma) - Phi((a-mu)/sigma))) & " если " x in [a, b],
    0 & " иначе"
  )
$

Отсюда
$
  Ex y & = integral_(-oo)^oo x f(x) dif x = integral_a^b x f(x) dif x = \
  & = 1/sigma frac(1, Phi((b-mu)/sigma) - Phi((a-mu)/sigma)) underbrace(integral_a^b x phi((x-mu)/sigma) dif x, Q) = bigast
$
Рассмотрим интеграл $Q$
$
  Q & = integral_a^b (x #text(fill: red)[$plus.minus mu$]) phi((x-mu)/sigma) dif x = \
  & = mu integral_a^b phi((x-mu)/sigma) dif x + #text(fill: blue)[$sigma$] integral_a^b (x-mu)/#text(fill: blue)[$sigma$] phi((x-mu)/sigma) dif x = \
  & = mat(delim: bar.v, t = display((x-mu)/sigma), x = mu + sigma t, dif x = sigma dif t) = \
  & = sigma mu integral_((a-mu)/sigma)^((b-mu)/sigma) phi(t) dif t + sigma^2 integral_((a-mu)/sigma)^((b-mu)/sigma) t phi(t) dif t = \
  & = sigma mu integral_((a-mu)/sigma)^((b-mu)/sigma) dif Phi(t) - sigma^2/sqrt(2 pi) integral_((a-mu)/sigma)^((b-mu)/sigma) dif exp{-t^2/2} = \
  & = sigma mu [Phi((b-mu)/sigma) - Phi((a-mu)/sigma)] + sigma^2 [exp{-((b-mu)\/sigma)^2/2}/sqrt(2 pi) - exp{-((a-mu)\/sigma)^2/2}/sqrt(2 pi)] = \
  & = sigma mu [Phi((b-mu)/sigma) - Phi((a-mu)/sigma)] + sigma^2 [phi((b-mu)/sigma) - phi((a-mu)/sigma)]
$
Здесь мы воспользовались тем, что $dif e^(-t^2/2) = -t e^(-t^2/2) dif t$.
Откуда получим
$
  bigast = mu + sigma frac(phi((b-mu)/sigma) - phi((a-mu)/sigma), Phi((b-mu)/sigma) - Phi((a-mu)/sigma))
$
