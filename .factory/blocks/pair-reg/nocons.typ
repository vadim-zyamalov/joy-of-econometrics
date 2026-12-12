#set document(title: [Регрессия без свободного члена])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Если в регрессии нет свободного члена, то есть она имеет вид
$ Y_i = beta_1 X_i + u_i $ то:
#grid(columns: (2fr, 1fr))[
  - $hat(beta)_1 eq.not s_(Y X) / s_X^2$;
  - $sum_(i = 1)^n hat(u)_i eq.not 0$;
  - $(macron(Y), macron(X)) in.not hat(Y) = hat(beta)_1 X$;
  - $italic("TSS") eq.not italic("ESS") + italic("RSS")$, то есть $R^2$ не работает!
    В этом случае используем нецентрированный $R^2$ $ R_u^2 = 1 - frac(italic("RSS"), sum_(i = 1)^n Y_i^2) $
][
  #align(center)[#image(height: 30%, "/fig/OLS_nocons.pdf")]
]

// END
