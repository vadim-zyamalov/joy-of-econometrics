#set document(title: [Модели с плавной сменой режимов])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Вернемся к TAR модели
$ y_t = a_1 I_t y_(t - 1) + a_2 (1 - I_t) y_(t - 1) + epsilon_t $
Если заменить $I_t$ на некую непрерывную функцию $G(s_(t);gamma,c)$, то получим простейшую STAR-модель
$
  y_t & = a_1 y_(t - 1) G(s_(t);gamma,c) + a_(2) [ 1 - G(s_(t);gamma,c) ] y_(t - 1) + epsilon_t \
  y_t & = underbrace((a_(10) + sum^p_(i = 1) a_(1 i) y_(t - i)), a'_(1)x_t) G(s_(t);gamma,c) + (a_(20) + sum^p_(i = 1) a_(2 i) y_(t - i)) [ 1 - G(s_(t);gamma,c) ] + epsilon_t
$
где $gamma$ — крутизна перехода, $c$ — пороговое значение.

Функция $G(...)$ должна быть ограничена между 0 и 1.
На практике используются две:
- $G(s_(t);gamma,c) = frac(1, 1 + exp [ - gamma (s_t - c) ]),quad gamma > 0$ — LSTAR-модель;
- $G(s_(t);gamma,c) = 1 - exp [ - gamma (s_t - c)^2 ],quad gamma > 0$ — ESTAR-модель.

#figure(
  [#image("/fig/fig_7_2.pdf", width: 60%)],
  caption: [LSTAR],
)

#figure(
  [#image("/fig/fig_7_3.pdf", width: 60%)],
  caption: [ESTAR],
)

Нетрудно заметить, что
- при $gamma -> infinity$, LSTAR превращается в TAR,
- при $gamma -> 0$, LSTAR превращается в линейную модель,
- ESTAR в обоих случаях превращается в линейную модель.

В качестве определяющей переменной $s_t$ можно использовать практически что угодно: лаги $y_t$, экзогенную переменную, тренд...

Многорежимные STAR-модели имеют вид #cite(<vandijk2000smooth>)
$
  y_t & = sum^M_(i = 1) [ G_i (s_t) - G_(i + 1) (s_t) ] underbrace((a_(i 0) + sum^p_(j = 1) a_(i j) y_(t - j)), a'_(i)x_t) + epsilon_t #<star-multi> \
  G_i (s_t) & := G (s_(t);gamma,c) nonumber \
  G_1 & = 1 <=> c_1 -> - infinity nonumber \
  G_(M + 1) & = 0 <=> c_(M + 1) -> infinity nonumber \
  a_i & = (a_(i 0),a_(i 1),a_(i 2),...)' nonumber \
  x_t & = (1,y_(t - 1),y_(t - 2),...)' nonumber
$
или
$
  y_t & = a'_1 x_t + \
      & wide + (a'_2 - a'_1) x_t G(s_(t);gamma_2,c_2) + ... + \
      & wide + (a'_M - a'_(M - 1)) x_t G(s_(t);gamma_M,c_M) + epsilon_t #<star-multi-2>
$

На рисунке @fig-STAR-M на примере трехрежимной модели показано, почему многорежимная STAR-модель задается выражением @star-multi.
Для каждого значения $s_t$ можно рассчитать значения $G^0,G^1,G^2,G^3$.
Данные значения в совокупности должны определить веса, с которыми отдельные авторегрессионные модели входят в общую модель при заданном значении $s_t$.
Очевидно, что в сумме эти веса должны составлять единицу.
Именно это и отражено на рисунке.
Фигурные скобки показывают интервалы, равные по своей длине весу соответствующего режима: от первого до последнего сверху вниз.
Длины интервалов рассчитываются в полном соответствии с формулой @star-multi #footnote[Вспомните эконометрику межобъектных данных.
  На ней вам должны были рассказывать об особенностях интерпретации коэффициентов в модели с бинарными объясняющими переменными.
  Данный материал поможет вам понять, как связаны между собой @star-multi и @star-multi-2.].

#figure(
  [#image("/fig/STAR.pdf", width: 95%)],
  caption: [Интерпретация формулы~{star-multi}],
) <fig-STAR-M>

// END
#bibliography("/bibliography.bib")
