#set document(title: [Динамические панельные регрессии])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Предположим теперь, что перед нами стоит задача оценить следующую модель
$ y_(i t) = Vect(x)^(prime)_(i t)Vect(beta) + gamma y_(i,t - 1) + alpha_i + epsilon_(i t), $
где $epsilon_(i t)tilde #text[iid] (0,sigma^2_(epsilon))$.

Добавление динамики в модель существенно влияет на интерпретацию коэффициентов, поскольку текущее наблюдение определяется не только текущими значениями регрессоров, но и всей предыдущей историей значений @ratnikova2006vvedenie.
Более того, лагированная переменная коррелирует со случайной ошибкой.

Рассмотрим случай детерминированных $alpha_i$; обычная внутри-оценка на конечных выборках будет смещенной и несостоятельной, так как из-за использования усредненных во времени значений
$
  y_(i t) - macron(y)_i = (Vect(x)_(i t) - overline(Vect(x))_i)^(prime)Vect(beta) + gamma (y_(i,t - 1) - macron(y)_i) + (epsilon_(i t) - overline(epsilon)_t)
$
регрессор $y_(i,t - 1) - macron(y)_i$ и ошибка $epsilon_(i t) - overline(epsilon)_t$ коррелированы.
Более того, оценки исходной регрессии также будут смещенными из-за корреляции между $y_(i,t - 1)$ и $alpha_i$.

@anderson1981estimation предложили устранять индивидуальные эффекты при помощи взятия первых разностей
$
  y_(i t) - y_(i,t - 1)eq.colon Delta y_(i t) = Delta Vect(x)^(prime)_(i t)Vect(beta) + gamma Delta y_(t,t - 1) + Delta epsilon_(i,t)
$

Прямая оценка данной модели также будет смещенной; однако в данном случае можно воспользоваться IV, взяв $y_(i,t - 2)$ в качестве инструмента
для $Delta y_(t,t - 1)$: действительно, $y_(i,t - 2)$ коррелирует с $Delta y_(t,t - 1)$, но не коррелирует с $Delta epsilon_(i,t)$.

= Модель _без_ экзогенных регрессоров

Андерсон и Сяо предложили два варианта состоятельных оценок для $gamma$ в модели без экзогенных регрессоров $Vect(X)$
$ y_(i t) = gamma y_(i,t - 1) + alpha_i + epsilon_(i t) $
с необходимыми условиями состоятельности
$
  plim_(N -> infinity,T -> infinity)frac(1, N (T - 1))sum^N_(i = 1)sum^T_(t = 2) Delta epsilon_(i,t)y_(i,t - 2) = 0
  #<eq-ch7-AB.cond1>
$
$
  plim_(N -> infinity,T -> infinity)frac(1, N (T - 2))sum^N_(i = 1)sum^T_(t = 3) Delta epsilon_(i,t)Delta y_(i,t - 2) = 0
  #<eq-ch7-AB.cond2>
$
Можно заметить, что данные равенства можно переписать как
$
  EE (Delta epsilon_(i,t)y_(i,t - 2)) = 0, \
  EE (Delta epsilon_(i,t)Delta y_(i,t - 2)) = 0,
$
то есть их можно рассматривать как моментные условия в рамках _метода моментов_.

@arellano1991tests предложили расширить количество инструментов другими лагами $y_(i t)$.
Например, для $T = 4$ @ratnikova2006vvedenie
$
  t & = 2 : & Ex (Delta epsilon_(i,2)y_(i 0)) & = 0, \
  t & = 3 : & Ex (Delta epsilon_(i,3)y_(i 0)) & = 0, \
    &       & Ex (Delta epsilon_(i,3)y_(i 1)) & = 0, \
  t & = 4 : & Ex (Delta epsilon_(i,4)y_(i 0)) & = 0, \
    &       & Ex (Delta epsilon_(i,4)y_(i 1)) & = 0, \
    &       & Ex (Delta epsilon_(i,4)y_(i 2)) & = 0
$

Если ввести обозначения
$
  Delta Vect(epsilon)_i & = mat(
                            delim: "(", Delta epsilon_(i 2);
                            Delta epsilon_(i 2);
                            dots.v;
                            Delta epsilon_(i T)
                          ) = Delta Vect(y)_i - gamma Delta Vect(y)_(i,- 1), \
              Vect(Z)_i & = mat(
                            delim: "(", [ y_(i 0) ], 0, dots.h.c, 0 ;
                            0, [ y_(i 0),y_(i 1) ], dots.h.c, 0 ;
                            dots.v, dots.v, dots.down, dots.v;
                            0, 0, dots.h.c, [ y_(i 0),y_(i 1),...,y_(i,T - 2) ]
                          ),
$
то набор моментных условий вида @eq-ch7-AB.cond1 можно кратко записать как
$
  Ex (Vect(Z)^(prime)_i Delta Vect(epsilon)_i) = Ex [ Vect(Z)^(prime)_i (Delta Vect(y)_i - gamma Delta Vect(y)_(i,- 1)) ] = Vect(0)
$

Для получения оценки $gamma$ производится решение следующей задачи
$
  min_(gamma)[ 1/N sum^N_(i = 1)Vect(Z)^(prime)_i (Delta Vect(y)_i - gamma Delta Vect(y)_(i,- 1)) ]^(prime)Vect(W)_(N)[ 1/N sum^N_(i = 1)Vect(Z)^(prime)_i (Delta Vect(y)_i - gamma Delta Vect(y)_(i,- 1)) ] \
  hat(gamma)_(G M M) = [ (sum^N_(i = 1) Delta Vect(y)^(prime)_(i,- 1)Vect(Z)_i)^(prime)Vect(W)_N (sum^N_(i = 1)Vect(Z)^(prime)_i Delta Vect(y)_(i,- 1)) ]^(- 1)(sum^N_(i = 1) Delta Vect(y)^(prime)_(i,- 1)Vect(Z)_i)^(prime)Vect(W)_N (sum^N_(i = 1)Vect(Z)^(prime)_i Delta Vect(y)_i)
$

Если $Vect(W)_N$ положительно определена, то $hat(gamma)_(G M M)$ является состоятельной оценкой.
Для того, чтобы эта оценка была эффективной, матрица $Vect(W)_N$ должна быть асимптотически пропорциональной обратной ковариационной матрице выборочных моментных условий; оптимальной оценкой будет
$
  hat(Vect(W))^(o p t)_N = (1/N sum^N_(i = 1)Vect(Z)^(prime)_i Delta hat(epsilon)_i Delta hat(epsilon)^(prime)_i Vect(Z)_i)^(- 1),
$
где $hat(epsilon)_i$ — остатки модели с $Vect(W)_N = Vect(I)$.

Если постулировать гомоскедастичность и отсутствие автокорреляции, то
$
  Ex (Delta epsilon_i Delta epsilon_(i)') = sigma^2_(epsilon)Vect(G)& = sigma^2_(epsilon)mat(
    delim: "(", 2, - 1, 0, dots.h.c, 0 ;
    - 1, 2, - 1, dots.h.c, 0 ;
    0, - 1, 2, dots.h.c, 0 ;
    dots.v, dots.v, dots.v, dots.down, dots.v;
    0, 0, 0, dots.h.c, 2
  ), \
  hat(Vect(W))^(o p t)_N & = (1/N sum^N_(i = 1)Vect(Z)^(prime)_i Vect(G) Vect(Z)_i)^(- 1),
$
то есть оценка может быть получена без предварительного этапа.

= Модель с экзогенными регрессорами

Модель с экзогенными переменными оценивается в целом аналогично модели без таковых.

Набор дополнительных инструментов зависит от природы добавляемых регрессоров.
Если регрессоры являются _строго экзогенными_, то есть $Ex (Vect(x)_(i s)epsilon_(k t)) = 0, forall i,j,s,t$, то
$ Ex (Vect(x)_(i s)Delta epsilon_(i t)) = 0, forall s,t ; $
это означает, что $Vect(x)_(i t)$ являются хорошими инструментами для _любого_ момента времени.

Однако добавление всех $Vect(x)_(i t)$ для всех $t$ приведет к очень большой матрице инструментов.
Поэтому в качестве инструментов рассматриваются первые разности экзогенных регрессоров, что дает следующие условия
$ Ex (Delta Vect(x)_(i t)Delta epsilon_(i t)) = 0, forall t $

Если регрессоры являются _предопределенными_, то есть некоррелированными с текущим и будущими значениями случайной ошибки, то $Vect(x)_(i,t - 1),...,Vect(x)_(i,1)$
будут подходящими инструментами для момента времени $t$ с моментными условиями
$ Ex (Vect(x)_(i,t - j)Delta epsilon_(i t)) = 0, j in { 1,...,t - 1 } $

Разумеется, что на практике часть экзогенных регрессоров будет строго экзогенными, а часть предопределенными, что потребует соответствующей
корректировки матриц $Vect(Z)_i$.

// END
#bibliography("/bibliography.bib")
