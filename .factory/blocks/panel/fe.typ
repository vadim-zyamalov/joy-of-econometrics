#set document(title: [Модель с фиксированными эффектами])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Попытаемся учесть данную гетерогенность, разрешив свободному члену принимать различные значения для разных объектов, что в покомпонентной записи будет иметь вид
$
  y_(i t) = Vect(x)^(prime)_(i t) Vect(beta) + mu_i + epsilon_(i j),
  #<eq-ch7-FE>
$
а в матричной
$
  Vect(y) & = Vect(X) Vect(beta) + overbrace(
              mat(
                delim: "(", Vect(1)_T, Vect(0)_T, dots.h.c, Vect(0)_(T);
                Vect(0)_T, Vect(1)_T, dots.h.c, Vect(0)_(T);
                dots.v, dots.v, dots.down, dots.v;
                Vect(0)_T, Vect(0)_T, dots.h.c, Vect(1)_(T)
              ), N
            ) Vect(mu) + Vect(epsilon) = \
          & = Vect(X) Vect(beta) + (Vect(I)_N times.o Vect(1)_T) Vect(mu) + Vect(epsilon)
$
где $Vect(1)_T = underbrace(mat(delim: "(", 1, ..., 1)^(prime), T)$,
$Vect(0)_T = underbrace(mat(delim: "(", 0, ..., 0)^(prime), T)$,
$Vect(mu) = mat(delim: "(", mu_1, ..., mu_N)^(prime)$.

Условимся при этом, что $Vect(X)$ не включает в себя свободный член, дабы избежать ловушки дамми переменных#footnote[Разумеется, можно включить константу в $Vect(X)$ и наложить ограничения на $Vect(mu)$, однако, как мы увидим далее, это приведет к проблемам с вычислениями.].
Данная модель оценивается при помощи обычного МНК и в литературе называется LSDV—МНК с фиктивными переменными.

Очевидным слабым местом данной модели является потенциально большое количество оцениваемых параметров, что приводит к необходимости обращения матрицы очень большой размерности.
С другой стороны можно воспользоваться подходом частичной регрессии для получения оценок коэффициентов $Vect(beta)$ @ratnikova2006vvedenieb@pierse2021panel:
$
  hat(Vect(beta)) = (Vect(X)^(prime) Vect(M)_(mu) Vect(X))^(-1) Vect(X)^(prime) Vect(M)_(mu) Vect(y),
  #<eq-ch7-FE.estimator>
$
где
$
  Vect(M)_(mu) & = Vect(I)_(N T) - (Vect(I)_N times.o Vect(1)_T) [ (Vect(I)_N times.o Vect(1)_T)^(prime)(Vect(I)_N times.o Vect(1)_T) ]^(-1)(Vect(I)_N times.o Vect(1)_T)^(prime) = \
  & = Vect(I)_(N T) - (Vect(I)_N times.o Vect(1)_T) [ (Vect(I)_N times.o Vect(1)^(prime)_T) (Vect(I)_N times.o Vect(1)_T) ]^(-1)(Vect(I)_N times.o Vect(1)_T)^(prime) = \
  & = Vect(I)_(N T) - (Vect(I)_N times.o Vect(1)_T) [ Vect(I)_N times.o Vect(1)^(prime)_T Vect(1)_T ]^(-1)(Vect(I)_N times.o Vect(1)_T)^(prime) = \
  & = Vect(I)_(N T) - 1/T (Vect(I)_N times.o Vect(1)_T) (Vect(I)_N times.o Vect(1)_T)^(prime) = \
  & = Vect(I)_(N T) - 1/T (Vect(I)_N times.o Vect(1)_T Vect(1)^(prime)_T) = \
  & = Vect(I)_N times.o(Vect(I)_T - frac(Vect(J)_T, T)) = Vect(W)
$
где $Vect(J)_T$ — матрица $T times T$, полностью заполненная единицами.
При выводе этой формулы использовались свойства произведения Кронеккера.

Разберем оператор $Vect(W)$ подробнее:
+ $frac(Vect(J)_T, T)$, будучи примененной к подходящему по размеру вектору $Vect(v)$, дает нам вектор аналогичной длины, заполненный выборочными средними значений исходного вектора, то есть $macron(v) Vect(1)_T$.
+ $Vect(I)_T - frac(Vect(J)_T, T)$, будучи примененной к подходящему по размеру вектору $Vect(v)$, дает нам вектор аналогичной длины, заполненный отклонениями значений элементов вектора от их выборочного среднего.
+ Кронеккерово произведение создает блочную матрицу, применение которой, например, к $Vect(y)$ дает нам вектор центрированных значений, причем для каждого объекта значения центрируются относительного своего выборочного среднего.

Нетрудно увидеть, что данная процедура аналогична таковой, приведенной, например, в @nosko2021ekonometrikaa.
Полученная оценка $hat(Vect(beta))$ будет несмещенной и состоятельной во времени; ее называют "внутри"-оценкой, или _within_-оценкой#footnote[Поэтому мы и назвали оператор $Vect(W)$.], или FE-оценкой.

Индивидуальные эффекты оцениваются по формуле
$ mu_i = overline(Vect(y))_i - overline(Vect(X))_i hat(Vect(beta))_(F E) $

Для дальнейшего нам будет удобно ввести оператор
$ Vect(B) = Vect(I)_N times.o frac(Vect(J)_T, T), $
который, будучи подставлен в @eq-ch7-FE.estimator даст нам несмещенную и состоятельную во времени "между"-оценку (или _between_-оценку).
Нетрудно убедиться в том, что операторы $Vect(W)$ и $Vect(B)$ симметричны и идемпотентны; более того, они являются ортогональными
$ Vect(W) Vect(B) = Vect(B) Vect(W) = Vect(0), $
а также $Vect(W) + Vect(B) = Vect(I)_(N T)$.

// END
#bibliography("/bibliography.bib")
