#set document(title: [Регрессия по частям])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

// BEGIN

Рассмотрим модель
$
  Vect(y)= Vect(X) Vect(beta) + Vect(u) = Vect(X)_(1)Vect(beta)_(1)+ Vect(X)_(2)Vect(beta)_(2)+ Vect(u)= mat(delim: "(", Vect(X)_1, Vect(X)_2) vec(Vect(beta)_1, Vect(beta)_2) + Vect(u)
$
где $Vect(X)_1$ и $Vect(X)_2$ представляют собой разбиение матрицы $Vect(X)$ по столбцам, причем столбцы в этих матрицах (а) не пересекаются, и (б) включают в себя все столбцы исходной матрицы.

Для дальнейшего повествования нам понадобятся формулы для матрицы, обратной к блочной:
$
  mat(delim: "(", Vect(A), Vect(B); Vect(C), Vect(D))^(-1) & = mat(delim: "(", tilde(Vect(A)), - tilde(Vect(A)) Vect(B) Vect(D)^(-1); -Vect(D)^(-1)Vect(C) tilde(Vect(A)), Vect(D)^(-1)+ Vect(D)^(-1)Vect(C) tilde(Vect(A)) Vect(B) Vect(D)^(-1)) =\
  & = mat(delim: "(", Vect(A)^(-1)+ Vect(A)^(-1)Vect(B) tilde(Vect(D)) Vect(C) Vect(A)^(-1), - Vect(A)^(-1)Vect(B) tilde(Vect(D)); -tilde(Vect(D)) Vect(C) Vect(A)^(-1), tilde(Vect(D)))
$
где $tilde(Vect(A)) = (Vect(A) - Vect(B) Vect(D)^(-1)Vect(C))^(-1)$,
$tilde(Vect(D)) = (Vect(D)- Vect(C) Vect(A)^(-1)Vect(B))^(-1)$.

Оценка $hat(Vect(beta))$ равна
$
  mat(delim: "(", hat(Vect(beta))_(1); hat(Vect(beta))_2) = (Vect(X)'Vect(X))^(-1)mat(delim: "(", Vect(X)_(1)Vect(y); Vect(X)_(2)Vect(y))
$

Найдем $hat(Vect(beta))_1$. Так как
$
  Vect(X)'Vect(X)= mat(delim: "(", Vect(X)'_(1)Vect(X)_1, Vect(X)'_(1)Vect(X)_(2); Vect(X)'_(2)Vect(X)_1, Vect(X)'_(2)Vect(X)_2)
$
то
$
  (Vect(X)'Vect(X))^(-1)= mat(delim: "(", tilde(Vect(X)), - tilde(Vect(X)) Vect(X)'_(1)Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1); - (Vect(X)'_(2)Vect(X)_2) Vect(X)'_(2)Vect(X)_(1)tilde(Vect(X)), (Vect(X)'_(2)Vect(X)_2)^(-1)+ (Vect(X)'_(2)Vect(X)_2)^(-1)Vect(X)'_(2)Vect(X)_(1)tilde(Vect(X)) Vect(X)'_(1)Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1))
$
где
$
  tilde(Vect(X)) & = [Vect(X)'_(1)Vect(X)_(1)- Vect(X)'_(1)Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1)Vect(X)'_(2)Vect(X)_1]^(-1)= \
  & = autolr(Vect(X)'_1 underbrace([Vect(I)_(N)- Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1)Vect(X)'_2], Vect(M)_2) Vect(X)'_1, delim: #("{", "}"))^(-1)
$

Таким образом
$
  hat(Vect(beta))_1 & = tilde(Vect(X)) Vect(X)'_(1)Vect(y)- tilde(Vect(X)) Vect(X)'_(1)Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1)Vect(X)'_(2)Vect(y)= \
  & = tilde(Vect(X)) Vect(X)'_(1)[ Vect(I)_(N)- Vect(X)_2 (Vect(X)'_(2)Vect(X)_2)^(-1)Vect(X)'_2 ] Vect(y)= \
  & = (Vect(X)'_(1)Vect(M)_(2)Vect(X)_1)^(-1)Vect(X)'_(1)Vect(M)_(2)Vect(y)= \
  & = (Vect(X)'_(1)Vect(M)_(2)Vect(M)_(2)Vect(X)_1)^(-1)Vect(X)'_(1)Vect(M)_(2)Vect(M)_(2)Vect(y)= \
  & = (hat(Vect(X))'_(1)hat(Vect(X))_1)^(-1)hat(Vect(X))'_(1)hat(Vect(y))
$
где $hat(Vect(X))_1$ и $hat(Vect(y))$ — остатки регрессий $Vect(X)_1$ и $Vect(y)$ на $Vect(X)_2$, соответственно. Аналогично показывается,
что
$ hat(Vect(beta))_(2)= (Vect(X)'_(2)Vect(M)_(1)Vect(X)_2)^(-1)Vect(X)'_(2)Vect(M)_(1)Vect(y) $

// END
