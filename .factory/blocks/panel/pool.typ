#set document(title: [Модель сквозной регрессии])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Простейшей моделью панельных данных является модель пула, которая в покомпонентной записи имеет вид
$ y_(i t) = Vect(x)^(prime)_(i t)Vect(beta) + mu + epsilon_(i j), $
а в матричном
$
  underbrace(
    mat(
      delim: "(", Vect(y)_(1);
      Vect(y)_(2);
      dots.v;
      Vect(y)_(N)
    ), Vect(y)
  ) = underbrace(
    mat(
      delim: "(", Vect(X)_(1);
      Vect(X)_(2);
      dots.v;
      Vect(X)_(N)
    ), Vect(X)
  ) Vect(beta) + mu Vect(1)_(N T) + underbrace(
    mat(
      delim: "(", Vect(epsilon)_(1);
      Vect(epsilon)_(2);
      dots.v;
      Vect(epsilon)_(N)
    ), Vect(epsilon)
  ) = underbrace(
    mat(
      delim: "(", Vect(1)_T, Vect(X)_(1);
      Vect(1)_T, Vect(X)_(2);
      dots.v, dots.v;
      Vect(1)_T, Vect(X)_(N)
    ), tilde(Vect(X))
  ) mat(
    delim: "(", mu ;
    Vect(beta)
  ) + Vect(epsilon),
$
где $Vect(y)_i = mat(delim: "(", y_(i 1), y_(i 2), ..., y_(i T))^(prime)$,
$Vect(X)_i = mat(delim: "(", Vect(x)_(i 1), Vect(x)_(i 2), ..., Vect(x)_(i T))^(prime)$.

Оценка коэффициентов сквозной регрессии получается при помощи МНК по обычной формуле
$
  mat(
    delim: "(", hat(mu);
    hat(Vect(beta))
  ) = (tilde(Vect(X))^(prime)tilde(Vect(X)))^(- 1)tilde(Vect(X))^(prime)Vect(y)
$

Данная модель, будучи самой простой, является самой ограниченной, так как она предполагает, что все объекты в выборке являются гомогенными, не обладающими индивидуальными особенностями.
#align(center)[#image("/fig/panel-pool.pdf", width: 10cm)]

В случае, когда объекты являются гетерогенными, то есть обладающими набором индивидуальных особенностей, оценка модели пула, в общем случае, будет смещенной.
#align(center)[#image("/fig/panel-FE.pdf", width: 10cm)]
