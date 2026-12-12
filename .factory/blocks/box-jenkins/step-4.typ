#set document(title: [Процедура Бокса-Дженкинса: прогнозирование])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим временной ряд $y_t$, $t$ обозначает момент времени, $t = overline(#[$1, T$])$.
Важно понимать, что *текущий* момент не обязан совпадать с моментом *прогнозирования* $T$!

= Историческая справка

/ @morgenstern1928wirtschaftsprognose: Прогнозы строить нельзя, так как у данных могут быть плохие статистические свойства, а также в силу реакции агентов на прогноз.
/ @marget1929morgenstern: Так как объективно существуют причинно-следственные связи между показателями, то их можно использовать в целях построения государственной политики и прогнозирования.
/ @tinbergen1939statistical: Основоположник применения эконометрических моделей в целях прогнозирования.
/ @haavelmo1944probability: Макропрогнозы для Норвегии.
/ @theil1961economic: Макропрогнозы для Нидерландов.
/ @lucas1976econometric: Критика недостаточной микроэкономической обоснованности макроэкономических моделей. Отход от больших систем макроуравнений.
/ Модели временных рядов: @box1970time — ARIMA, @sims1980macroeconomics — VAR и SVAR, @engle1987cointegration и @johansen1988statistical@johansen1990maximum@johansen1992testing — VECM.
/ DSGE-модели: Объединение эконометрических моделей в рамках построения моделей общего равновесия.

= Цели прогнозов

+ Прогнозирование в "реальном времени": сегодня прогнозируем завтра, имея данные на вчера.
+ Наукастинг: построение прогнозных значений для *прошлых* моментов времени, для которых еще *нет* реальных наблюдений.
  #align(center)[#image("/fig/F.nowcasting.pdf", width: 90%)]
+ Псевдовневыборочный прогноз: построение прогнозных значений для *прошлых* моментов времени, для которых *есть* реальные наблюдения.
  #align(center)[#image("/fig/F.pseudo.pdf", width: 90%)]

== Горизонты прогнозирования

/ Краткосрочный: до 1–3 лет.
/ Среднесрочный: 1–3 (3–5) лет.
/ Долгосрочный: от 3 (5) лет.
/ Супердолгосрочный: более 15 лет.

== Схемы прогнозирования #cite(<west2006chapter>)

/ Рекурсивная схема:
  Принцип рекурсивной схемы показан на рисунке:
  #align(center)[#image("/fig/F.recursive.pdf", width: 90%)]
  + Сначала на периоде времени $1,...,T$ оценивается модель.
  + При помощи оцененной модели строятся прогнозы на $h$ шагов вперед: $f_(T,1),...,f_(T,h)$.
    Здесь $f_(T,h)colon.eq Ex (y_(T + h)divides Omega_T)$.
  + На следующем шаге добавляем точку $T + 1$ к базовому периоду и повторяем шаги (a)–(b).

  В результате получим последовательности одно-, двух- и более-шаговых прогнозов для различных конечных моментов базового периода.

  *Плюсом* схемы является то, что в базовом периоде _всегда_ используется вся имеющаяся на момент прогнозирования информация.
  *Минусом* является то, что данная схема крайне чувствительна к наличию в данных структурных сдвигов: появившись, они остаются в базовом периоде навсегда.

/ Скользящая схема:
  #align(center)[#image("/fig/F.moving.pdf", width: 90%)]

  Данная схема идейно совпадает с рекурсивной за исключением того, что при добавлении к концу базового периода нового/новых наблюдения/наблюдений мы должны убрать такое же количество наблюдений в начале базового периода.
  Другими словами ширина базового периода должна быть неизменной!

  *Плюсом* данной схемы является то, что она менее подвержена влиянию структурных сдвигов, так как они рано или поздно покинут базовый период.
  *Минусом* является то, что выбор ширины окна, в общем случае, не очевиден.

/ Фиксированная схема:
  #align(center)[#image("/fig/F.fixed.pdf", width: 90%)]

  Данная схема является самой простой, так как не предусматривает изменений в базовом периоде — поэтому она и называется "фиксированной".

  *Плюсом* данной схемы является то, что именно она используется для прогнозирования в реальном времени, особенно если прогнозы "нужны вчера".
  *Минусом*, очевидно, является ее примитивность.

= Примеры прогнозов для различных процессов

== MA(1)

Рассмотрим процесс $y_t = alpha_0 + epsilon_t + beta_1 epsilon_(t - 1)$.

Если $h = 1$, то
$
  f_(T,1) & = Ex_T (alpha_0 + epsilon_(T + 1)+ beta_1 epsilon_T) = \
  & = alpha_0 + underbrace(Ex_T epsilon_(T + 1), = 0) + beta_1 underbrace(Ex_T epsilon_T, = epsilon_T) = alpha_0 + beta_1 epsilon_T \
  e_(T,1) & = y_(T + 1)- f_(T,1) = \
  & = alpha_0 + epsilon_(T + 1)+ beta_1 epsilon_T - (alpha_0 + beta_1 epsilon_T) = epsilon_(T + 1) \
  Var e_(T,1) & = Ex epsilon^2_(T + 1) = sigma^2
$

Тогда как $forall h >= 2$
$
  f_(T,h) & = Ex_T [ alpha_0 + epsilon_(T + h)+ beta_1 epsilon_(T + h - 1) ] = \
  & = alpha_0 + underbrace(Ex_T epsilon_(T + h), = 0) + beta_1 underbrace(Ex_T epsilon_(T + h - 1), = 0) = alpha_0 \
  e_(T,h) & = y_(T + h)- f_(T,h) = \
  & = alpha_0 + epsilon_(T + h)+ beta_1 epsilon_(T + h - 1)- alpha_0 = epsilon_(T + h)+ beta_1 epsilon_(T + h - 1) \
  Var e_(T,h) & = Ex (epsilon_(T + h)+ beta_1 epsilon_(T + h - 1))^2 = (1 + beta_1)^2 sigma^2
$

== MA(2)

Рассмотрим процесс $y_t = alpha_0 + epsilon_t + beta_1 epsilon_(t - 1) + beta_2 epsilon_(t - 2)$.

Если $h = 1$, то
$
  f_(T,1) & = Ex_T (alpha_0 + epsilon_(T + 1)+ beta_1 epsilon_T + beta_2 epsilon_(T - 1)) = \
  & = alpha_0 + underbrace(Ex_T epsilon_(T + 1), = 0) + beta_1 underbrace(Ex_T epsilon_T, = epsilon_T) + beta_2 underbrace(Ex_T epsilon_(T - 1), = epsilon_(T - 1)) = alpha_0 + beta_1 epsilon_T + beta_1 epsilon_(T - 1) \
  e_(T,1) & = y_(T + 1)- f_(T,1) = \
  & = alpha_0 + epsilon_(T + 1) + beta_1 epsilon_T + beta_2 epsilon_(T-1) - (alpha_0 + beta_1 epsilon_T + beta_2 epsilon_(T-1)) = epsilon_(T + 1) \
  Var e_(T,1) & = Ex epsilon^2_(T + 1) = sigma^2
$

Если $h = 2$, то
$
  f_(T,2) & = Ex_T (alpha_0 + epsilon_(T + 2)+ beta_1 epsilon_(T + 1) + beta_2 epsilon_T) = \
  & = alpha_0 + underbrace(Ex_T epsilon_(T + 2), = 0) + beta_1 underbrace(Ex_T epsilon_(T+1), = 0) + beta_2 underbrace(Ex_T epsilon_T, = epsilon_T) = alpha_0 + beta_2 epsilon_T \
  e_(T,2) & = y_(T + 2)- f_(T,2) = \
  & = alpha_0 + epsilon_(T + 2) + beta_1 epsilon_(T+1) + beta_2 epsilon_T - (alpha_0 + beta_2 epsilon_T) = epsilon_(T + 2) + beta_1 epsilon_(T+1) \
  Var e_(T,1) & = sigma^2 (1 + beta_1^2)
$

Тогда как $forall h >= 3$
$
  f_(T,h) & = Ex_T [ alpha_0 + epsilon_(T + h)+ beta_1 epsilon_(T + h - 1) + beta_2 epsilon_(T + h - 2) ] = \
  & = alpha_0 + underbrace(Ex_T epsilon_(T + h), = 0) + beta_1 underbrace(Ex_T epsilon_(T + h - 1), = 0) + beta_2 underbrace(Ex_T epsilon_(T + h - 2), = 0) = alpha_0 \
  e_(T,h) & = y_(T + h)- f_(T,h) = \
  & = alpha_0 + epsilon_(T + h) + beta_1 epsilon_(T + h - 1) + beta_2 epsilon_(T + h - 2) - alpha_0 = epsilon_(T + h) + beta_1 epsilon_(T + h - 1) + beta_2 epsilon_(T + h - 2) \
  Var e_(T,h) & = (1 + beta_1^2 + beta_2^2) sigma^2
$

== MA(q)

Для MA(q) рассуждения в целом аналогичны. Важно понимать, что *все* значения $epsilon_t$ вплоть до $t = T$ нам *известны*; они перестают быть случайными величинами и становятся _de facto_ константами. Таким образом
$
      f_(T,h) & = cases(
                  ... != alpha_0 & h <=,
                  alpha_0 & h > q
                ) \
      e_(T,h) & = sum^(min {q,h })_(i = 0)beta_i epsilon_(T + h - i), & beta_0 & = 1 \
  Var e_(T,h) & = sigma^2 sum^(min {q,h })_(i = 0)beta^2_i,           & beta_0 & = 1
$

В общем случае $f_(T,h) limits(arrow.r.long)_(h -> infinity) alpha_0 = Ex y_t$

== AR(1)

Рассмотрим процесс $y_t = alpha_0 + alpha_1 y_(t - 1)+ epsilon_t$.

Если $h = 1$, то
$
  f_(T,1) & = Ex_T [ alpha_0 + alpha_1 y_T + epsilon_(T + 1) ] = \
  & = alpha_0 + alpha_1 underbrace(Ex_T y_T, = y_T) + underbrace(Ex_T epsilon_(T + 1), = 0) = alpha_0 + alpha_1 y_T \
  e_(T,1) & = y_(T + 1)- f_(T,1) = \
  & = alpha_0 + alpha_1 y_T + epsilon_(T + 1)- (alpha_0 + alpha_1 y_T) = epsilon_(T + 1) \
  Var e_(T,1) & = Ex epsilon^2_(T + 1) = sigma^2
$

Если $h = 2$, то
$
      f_(T,2) & = Ex_T [ alpha_0 + alpha_1 y_(T + 1)+ epsilon_(T + 2) ] = \
              & = alpha_0 + alpha_1 underbrace(Ex_T y_(T + 1), = f_(T,1)) + underbrace(Ex_T epsilon_(T + 2), = 0) = \
              & = alpha_0 + alpha_1 f_(T,1) = alpha_0 (1 + alpha_1) + alpha^2_1 y_T \
      e_(T,2) & = y_(T + 1)- f_(T,1) = \
              & = alpha_0 + alpha_1 y_(T + 1)+ epsilon_(T + 2)- (alpha_0 + alpha_1 f_(T,1)) = \
              & = epsilon_(T + 2)+ alpha_1 (y_(T + 1)- f_(T,1)) = \
              & = epsilon_(T + 2)+ alpha_1 e_(T,1) = epsilon_(T + 2)+ alpha_1 epsilon_(T + 1) \
  Var e_(T,2) & = Ex (epsilon_(T + 2)+ alpha_1 epsilon_(T + 1))^2 = (1 + alpha^2_1) sigma^2
$

Если $h = 3$, то
$
      f_(T,3) & = alpha_0 + alpha_1 f_(T,2) = alpha_0 (1 + alpha_1 + alpha^2_1) + alpha^(3)_1 y_T \
      e_(T,3) & = epsilon_(T + 3)- alpha_1 e_(T,2) = epsilon_(T + 3)+ alpha_1 epsilon_(T + 2)+ alpha^2_1 epsilon_(T + 1) \
  Var e_(T,3) & = (1 + alpha^2_1 + alpha^4_1) sigma^2
$

В общем случае
$
      f_(T,h) & = alpha_0 + alpha_1 f_(T,h - 1) = \
              & = alpha_0 (1 + alpha_1 + alpha^2_1 + ...+ alpha^(h - 1)_1) + alpha^(h)_1 y_T \
      e_(T,h) & = epsilon_(T + h)- alpha_1 e_(T,h - 1) = \
              & = epsilon_(T + h)+ alpha_1 epsilon_(T + h - 1)+ ...+ alpha^(h - 1)_1 epsilon_(T + 1) \
  Var e_(T,h) & = (1 + alpha^2_1 + alpha^4_1 + ...+ alpha^(2(h - 1))_1) sigma^2
$

Очевидно, что если процесс слабостационарен, то при $h -> infinity$
$
      f_(T,h) & -> Ex y_t  && = frac(alpha_0, 1 - alpha_1) \
  Var e_(T,h) & -> Var y_t && = frac(sigma^2, 1 - alpha^2_1)
$

== AR(2)

Рассмотрим процесс $y_t = alpha_0 + alpha_1 y_(t - 1) alpha_2 y_(t - 2) + epsilon_t$.

Если $h = 1$, то
$
  f_(T,1) & = Ex_T [ alpha_0 + alpha_1 y_T + alpha_2 y_(T-1) + epsilon_(T + 1) ] = \
  & = alpha_0 + alpha_1 underbrace(Ex_T y_T, = y_T) + alpha_2 underbrace(Ex_T y_(T-1), = y_(T-1)) + underbrace(Ex_T epsilon_(T + 1), = 0) = alpha_0 + alpha_1 y_T + alpha_2 y_(T-1) \
  e_(T,1) & = y_(T + 1)- f_(T,1) = \
  & = alpha_0 + alpha_1 y_T + alpha_2 y_(T-1) + epsilon_(T + 1)- (alpha_0 + alpha_1 y_T + alpha_2 y_(T-1)) = epsilon_(T + 1) \
  Var e_(T,1) & = Ex epsilon^2_(T + 1) = sigma^2
$

Если $h = 2$, то
$
  f_(T,2) & = Ex_T [ alpha_0 + alpha_1 y_(T + 1) alpha_2 y_T + epsilon_(T + 2) ] = \
  & = alpha_0 + alpha_1 underbrace(Ex_T y_(T + 1), = f_(T,1)) + alpha_2 underbrace(Ex_T y_T, = y_T) + underbrace(Ex_T epsilon_(T + 2), = 0) = \
  & = alpha_0 + alpha_1 f_(T,1) + alpha_2 y_T \
  e_(T,2) & = y_(T + 1)- f_(T,1) = \
  & = alpha_0 + alpha_1 y_(T + 1) + alpha_2 y_T + epsilon_(T + 2) - (alpha_0 + alpha_1 f_(T,1) + alpha_2 y_T) = \
  & = epsilon_(T + 2) + alpha_1 (y_(T + 1) - f_(T,1)) = \
  & = epsilon_(T + 2) + alpha_1 e_(T,1) = epsilon_(T + 2) + alpha_1 epsilon_(T + 1) \
  Var e_(T,2) & = Ex (epsilon_(T + 2)+ alpha_1 epsilon_(T + 1))^2 = (1 + alpha^2_1) sigma^2
$

Если $h = 3$, то
$
  f_(T,3) & = alpha_0 + alpha_1 f_(T,2) + alpha_1 f_(T,1) \
  e_(T,3) & = epsilon_(T + 3) + alpha_1 e_(T,2) + alpha_2 e_(T,1)
$

В общем случае
$
  f_(T,h) & = alpha_0 + alpha_1 f_(T,h - 1) + alpha_2 f(T, h - 2) #<ar-2-f> \
  e_(T,h) & = epsilon_(T + h) + alpha_1 e_(T,h - 1) + alpha_2 e_(T,h - 2) #<ar-2-e>
$

Очевидно, что если процесс слабостационарен, то при $h -> infinity$
$
      f_(T,h) & -> Ex y_t  && = frac(alpha_0, 1 - alpha_1) \
  Var e_(T,h) & -> Var y_t && = frac(sigma^2, 1 - alpha^2_1)
$
Действительно, нетрудно увидеть, что @ar-2-f и @ar-2-e с точностью до неоднородной части идентичны самому процессу.
Это означает, что соответствующие однородные части имеют идентичные характеристические корни и, значит, поведение.
Решив неоднородное уравнение можно показать справедливость данных пределов.

== AR(p)

Для AR(p) все аналогично: при построении прогнозов неизвестные $y_(T + h)$ заменяются на $f_(T,h)$. Можно показать, что
$
      f_(T,h) & -> Ex y_t  && = frac(alpha_0, 1 - alpha_1 - ...- alpha_p) \
  Var e_(T,h) & -> Var y_t
$

== RW/RWD

Рассмотрим $y_t = y_(t - 1)+ epsilon_t$.
$
  f_(T,1) & = Ex_t [ y_T + epsilon_(T + 1) ] = y_T \
  f_(T,2) & = Ex_t [ y_(T + 1)+ epsilon_(T + 2) ] = f_(T,1) = y_T \
          & dots.v \
  f_(T,h) & = Ex_t [ y_(T + h - 1)+ epsilon_(T + h) ] = f_(T,h - 1)= f_(T,h - 2)= ...= f_(T,1) = y_T
$
$
      e_(T,1) & = y_(T + 1)- f_(T,1) = \
              & = y_T + epsilon_(T + 1)- y_T = epsilon_(T + 1) \
      e_(T,2) & = y_(T + 2)- f_(T,2) = \
              & = epsilon_(T + 2)+ underbrace(y_(T + 1)- f_(T,1), e_(T,1)) = epsilon_(T + 2)+ epsilon_(T + 1) \
              & dots.v \
      e_(T,h) & = y_(T + h)- f_(T,h) = \
              & = epsilon_(T + h)+ e_(T,h + 1) = epsilon_(T + h)+ epsilon_(T + h - 1)+ ...+ epsilon_(T + 1) \
  Var e_(T,h) & = h sigma^2 limits(arrow.r.long)_(h -> infinity) infinity
$

Для RWD модели $y_t = alpha_0 + y_(t - 1)+ epsilon_t$ будет отличаться лишь определение прогнозов:

$
  f_(T,1) & = Ex_T [ alpha_0 + y_T + epsilon_(T + 1) ] = alpha_0 + y_T \
  f_(T,2) & = Ex_T [ alpha_0 + y_(T + 1)+ epsilon_(T + 2) ] = \
          & = alpha_0 + f_(T,1) = 2 alpha_0 + y_T \
          & dots.v \
  f_(T,h) & = Ex_T [ alpha_0 + y_(T + h - 1)+ epsilon_(T + h) ] = \
          & = alpha_0 + f_(T,h - 1) = h alpha_0 + y_T limits(arrow.r.long)_(h -> infinity) infinity
$

== TS

Рассмотрим модель $y_t = d(t)+ epsilon_t$, где $d(t)$ — *детерминированная* компонента#footnote[Детерминированную компоненту можно рассчитать для произвольного момента времени хоть в прошлом, хоть в будущем.].
$
      f_(T,1) & = Ex_T [ d(T + 1)+ epsilon_(T + 1) ] = d(T + 1) \
      f_(T,2) & = Ex_T [ d(T + 2)+ epsilon_(T + 2) ] = d(T + 2) \
              & dots.v \
      f_(T,h) & = Ex_T [ d(T + h)+ epsilon_(T + h) ] = d(T + h) \
      e_(T,h) & = y_(T + h)- f_(T,h) = epsilon_(T + h) \
  Var e_(T,h) & = sigma^2
$

// END
#bibliography("/bibliography.bib")
