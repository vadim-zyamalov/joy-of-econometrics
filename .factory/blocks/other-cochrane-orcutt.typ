#set document(title: [Вывод формул для процедуры Кохрейна-Оркатта])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

= Вывод формул преобразования Кохрейна-Оркатта

Для начала найдем формулу для определителя матрицы $limits(Vect(R))_(T times T)$.
Заметим, что если мы отсечем первый столбец и строку, то мы получим аналогичную матрицу, но на единицу меньшего размера.

Обозначим искомый определитель $abs(Vect(R)) = D_T$.
Воспользуемся разложением определителя по первой строке:
$ D_T = sum^T_(i = 1)(- 1)^(1 + i)rho^(i - 1)M_(1,i) $
где $M_(1,i)$ — минор, полученный исключением 1 строки и $i$-го столбца.
Нетрудно заметить, что единственные ненулевые миноры — это
$
  M_(1,1) & = D_(T - 1) \
  M_(1,2) & = rho D_(T - 1)
$

Таким образом
$ D_T = (1 - rho^2) D_(T - 1) $
Так как $D_1 = 1$, то рекурсивной подстановкой получим
#eqnum[$ D_T = (1 - rho^2)^(T - 1) $] <eq-ch3-det.R>

Перейдем к расчету обратной матрицы.
Согласно формуле для обратной матрицы нам нужно рассчитать все алгебраические дополнения для элементов матрицы $Vect(R)$.
Так как матрица симметрична, то будем рассматривать элементы не ниже главной диагонали.
Рассмотрим дополнения для элементов главной диагонали, равные $M_(j,j)$
$
  M_(1,1) = D_(T - 1) = (1 - rho^2)^(T - 2)
$
$
  M_(j,j) = mat(
    delim: "|",
    augment: #(hline: 4, vline: 4, stroke: (dash: "dashed")),
    1, rho, dots.h.c, rho^(j - 2), rho^j, rho^(j + 1), dots.h.c;
    rho, 1, dots.h.c, rho^(j - 3), rho^(j - 1), rho^j, dots.h.c;
    dots.v, dots.v, dots.down, dots.v, dots.v, dots.v, dots.down;
    rho^(j - 2), rho^(j - 3), dots.h.c, 1, rho^2, rho^3, dots.h.c;
    rho^j, rho^(j - 1), dots.h.c, rho^(2);
    rho^(j + 1), rho^j, dots.h.c, rho^3, , D_(T - j);
    dots.v, dots.v, dots.down, dots.v
  )
$

Данный минор проще всего искать разложением по первой строке.
Нетрудно увидеть, что удалением первой строки и столбца мы получим структурно аналогичный минор; обозначим его $M^(*)_(j,j)$.
Удалив первую строку и второй столбец мы получим тот же минор, но домноженный на $rho$.

Удаление последующих столбцов будет давать нам миноры, у которых первые два столбца будут линейно зависимы, то есть равные нулю.

Итого
$ M_(j,j) = (1-rho^2) M^(*)_(j,j) $
Так как минор $M^(*)_(j,j)$ структурно аналогичен $M_(j,j)$, то к нему можно применить то же преобразование.

Нетрудно увидеть, что
$
  M_(j,j) = (1 - rho^2)^(j - 2)M^(*...*)_(j,j)
$
$
  M^(*...*)_(j,j) = mat(
    delim: "|",
    augment: #(hline: 1, vline: 1, stroke: (dash: "dashed")),
    1, rho^2, rho^3, dots.h.c;
    rho^(2);
    rho^3, , D_(T - j);
    dots.v
  )
$
и что $M^(*...*)_(j,j) = (1 - rho^4) D_(T - j)$.

Итого
$ M_(j,j) = (1 - rho^2)^(j - 2)(1 - rho^4) (1 - rho^2)^(T - j - 1) = (1 + rho^2) (1 - rho^2)^(T - 2) $
откуда получим, что
$
  [ Vect(R)^(- 1) ]_(1,1) & = frac(1, 1 - rho^2) \
  [ Vect(R)^(- 1) ]_(j,j) & = display(frac(M_(j,j), D_T)) = frac(1 + rho^2, 1 - rho^2) \
  [ Vect(R)^(- 1) ]_(T,T) & = frac(1, 1 - rho^2)
$

Рассмотрим дополнения для элементов первой субдиагонали, равные $-M_(j,j + 1)$
$
  M_(j,j + 1) = mat(
    delim: "|",
    augment: #(vline: 5, hline: 4, stroke: (dash: "dashed")),
    1, rho, rho^2, dots.h.c, rho^j, rho^(j + 1), rho^(j + 2), dots.h.c;
    rho, 1, rho, dots.h.c, rho^(j - 1), rho^j, rho^(j + 1), dots.h.c;
    dots.v, dots.v, dots.down, dots.v, dots.v, dots.v, dots.v, dots.down;
    rho^(j - 2), rho^(j - 3), dots.h.c, 1, rho, rho^3, rho^4, dots.h.c;
    rho^j, rho^(j - 1), rho^(j - 2), dots.h.c, rho, rho, rho^2, dots.h.c;
    rho^(j + 1), rho^j, rho^(j - 1), dots.h.c, rho^2, , D_(T - j - 1);
    dots.v, dots.v, dots.v, dots.down, dots.v
  )
$

Данный минор проще всего искать разложением по первой строке.
Нетрудно увидеть, что удалением первой строки и столбца мы получим структурно аналогичный минор; обозначим его $M^(*)_(j,j + 1)$.

Удалив первую строку и второй столбец мы получим тот же минор, но домноженный на $rho$.

Удаление последующих столбцов будет давать нам миноры, у которых первые два столбца будут линейно зависимы, то есть равные нулю.

Итого
$ M_(j,j + 1) = (1 - rho^2) M^(*)_(j,j + 1) $

Повторяя это $j - 2$ раза получим
$
  M_(j,j + 1) = (1 - rho^2)^(j - 2)M^(*...*)_(j,j + 1)
$
$
  M^(*...*)_(j,j + 1) = mat(
    delim: "|",
    augment: #(vline: 1, stroke: (dash: "dashed")),
    rho, rho, rho^2, dots.h.c;
    rho^2, , D_(T - j - 1);
    dots.v
  ) = rho D_(T - j)
$

Итого
$ M_(j,j + 1) = rho (1 - rho^2)^(j - 2)D_(T - j) = rho (1 - rho^2)^(T - 2) $
откуда имеем
$ [ Vect(R)^(- 1) ]_(j,j + 1) = - frac(M_(j,j + 1), D_T) = - frac(rho, 1 - rho^2),quad j in [ 1,T - 1 ] $
Рассмотрим дополнения для элементов прочих субдиагоналей, равных $(- 1)^(2 j + k)M_(j,j + k)$
$
  M_(j,j + k) = mat(
    delim: "|",
    augment: #(hline: 4, vline: 7, stroke: (dash: "dashed")),
    1, rho, dots.h.c, rho^(j - 1), rho^j, dots.h.c, rho^(j + k - 2), rho^(j + k), rho^(j + k + 1), dots.h.c;
    rho, 1, dots.h.c, rho^(j - 2), rho^(j - 1), dots.h.c, rho^(j + k - 3), rho^(j + k - 1), rho^(j + k), dots.h.c;
    dots.v, dots.v, dots.down, dots.v, dots.v, dots.down, dots.v, dots.v, dots.v, dots.down;
    rho^(j - 2), rho^(j - 3), dots.h.c, 1, rho, dots.h.c, rho^k, rho^(k + 2), rho^(k + 3), dots.h.c;
    rho^j, rho^(j - 1), dots.h.c, rho^2, rho, dots.h.c, rho^(k - 2), rho^k, rho^(k + 1), dots.h.c;
    rho^(j + 1), rho^j, dots.h.c, rho^3, rho^2, dots.h.c, rho^(k - 3), rho^(k - 1), rho^k, dots.h.c;
    dots.v, dots.v, dots.v, dots.v, dots.down, dots.h.c, dots.down, dots.v, dots.v, dots.down
  )
$
Для этого минора справедлива та же логика, что и для предыдущих случаев.

В итоге мы придем к минору
$
  M^(*...*)_(j,j + k) = mat(
    delim: "|",
    rho, 1, dots.h.c, rho^(k - 2), rho^k, rho^(k + 1), dots.h.c;
    rho^2, rho, dots.h.c, rho^(k - 3), rho^(k - 1), rho^k, dots.h.c;
    dots.v, dots.v, dots.v, dots.v, dots.v, dots.v, dots.down
  ) = 0
$
поскольку первые два столбца линейно зависимы.

Итого, объединив все результаты, получим матрицу $Vect(R)^(-1)$.

= Вывод формул поправки Прайса-Уинстена

Обозначим элементы матрицы $Vect(L)$ как $l_(i,j)$.
Очевидно, что по определению $l_(i,j) = 0$ для $i < j$.

Перемножим $Vect(L)'$ и $Vect(L)$ и приравняем соответствующие элементы.
Получим
$
  l^2_(T,T) & = frac(1, 1 - rho^2) & l_(T,T) & = frac(1, sqrt(1 - rho^2)) \
  l_(T,T)l_(T,T - 1) & = - frac(rho, 1 - rho^2) & l_(T,T - 1) & = - frac(rho, sqrt(1 - rho^2)) \
  l_(T,T)l_(T,T - 2) & = 0 & l_(T,T - 2) & = 0 \
  & dots.v & & dots.v \
  l^2_(T - 1,T - 1) + l^2_(T,T - 1) & = frac(1 + rho^2, 1 - rho^2) & l_(T - 1,T - 1) & = frac(1, sqrt(1 - rho^2)) \
  l_(T - 1,T - 1)l_(T - 1,T - 2) + l_(T,T - 1)l_(T,T - 2) & = - frac(rho, 1 - rho^2) & l_(T - 1,T - 2) & = - frac(rho, sqrt(1 - rho^2)) \
  l_(T - 1,T - 1)l_(T - 1,T - 3) + l_(T,T - 1)l_(T,T - 3) & = 0 & l_(T - 1,T - 3) & = 0 \
  & dots.v & & dots.v \
  l^2_(1,1) + l^2_(2,1) & = frac(1, 1 - rho^2) & l_(1,1) & = 1
$

// END
