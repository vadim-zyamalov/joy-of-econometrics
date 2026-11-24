#set document(title: [Множественная регрессия: теорема Гаусса-Маркова])
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#show: neat-document
#show: show-theorion

Ранее мы рассмотрели три предпосылки МНК для парной линейной регрессии.
Напомним:
+ $Ex (u_i vert X_i) = 0$;
+ $(Y_i, X_i) tilde.op "iid"$;
+ $Y_i$ и $X_i$ имеют конечные четвертые моменты --- большие выбросы маловероятны.
+ В модели нет совершенной мультиколлинеарности.

При выполнении этих предпосылок МНК оценки коэффициентов регрессии на больших выборках имеют асимптотическое нормальное распределение.
На маленьких выборках для нормального распределения оценок коэффициентов требуется нормальность распределения случайных ошибок.

Следующая теорема дает нам условия, при выполнении которых полученные оценки коэффициентов парной линейной регрессии будут "хорошими".

// BEGIN

#theorem[Гаусса-Маркова][
  Если для модели
  #math.equation(block: true, numbering: "(1)", [$Vect(Y) = Vect(X) Vect(beta) + Vect(u)$]) <eq0>
  выполняются следующие условия
  + $Ex [Vect(u) vert Vect(X)] = 0$;
  + $Sigma_u := Ex[Vect(u)Vect(u)' vert Vect(X)] = sigma^2_u Vect(I)_n$;
  + $rank (Vect(X)'Vect(X)) = k + 1$.
  то МНК оценка $hat(Vect(beta))$ вляется наилучшей (эффективной) линейной несмещенной оценкой (*BLUE*).
]

#proof[
  Линейность $hat(Vect(beta))$ очевидна.
  Действительно, так как
  $ hat(Vect(beta)) = (Vect(X)'Vect(X))^(-1) Vect(X)' Vect(Y) $
  то несложно увидеть, что каждый компонент $hat(Vect(beta))$ представляет собой линейную комбинацию $Y_i$ с весами, определяемыми матрицей $Vect(X)$.
  Также отметим, что
  $
    hat(Vect(beta)) = (Vect(X)'Vect(X))^(-1) Vect(X)' (Vect(X)Vect(beta) + Vect(u)) = Vect(beta) + (Vect(X)'Vect(X))^(-1) Vect(X)' Vect(u)
  $

  Несмещенность также несложно показать:
  $
    Ex[hat(Vect(beta)) vert Vect(X)] & = Ex [(Vect(X)'Vect(X))^(-1) Vect(X)' Vect(Y) vert Vect(X)] = \
    & = Ex [(Vect(X)'Vect(X))^(-1) Vect(X)' (Vect(X)Vect(beta) + Vect(u)) vert Vect(X)] =\
    & = Vect(beta) + (Vect(X)'Vect(X))^(-1) Vect(X)' underbrace(Ex[Vect(u) vert Vect(X)], =0) = Vect(beta) quad "по 1-му условию"
  $

  Перейдем к эффективности#footnote[См. Магнус, Катышев, Пересецкий "Эконометрика. Начальный курс".].
  Пусть $tilde(Vect(beta))$ --- *произвольная* линейная условно насмещенная оценка $Vect(beta)$.
  Ее можно представить в виде
  $ tilde(Vect(beta)) = (Vect(B) + Vect(C))Vect(Y) $
  где $Vect(B) = (Vect(X)'Vect(X))^(-1) Vect(X)'$.

  Из несмещенности $tilde(Vect(beta))$
  $
    Vect(beta) = Ex[tilde(Vect(beta)) vert Vect(X)] = (Vect(B) + Vect(C)) Ex[Vect(Y) vert Vect(X)] = (Vect(B) + Vect(C)) Vect(X) Vect(beta) = (Vect(I)_(k+1) + Vect(C)Vect(X)) Vect(beta)
  $
  следует, что $Vect(C)Vect(X) = Vect(0)$.

  Также отметим, что
  $
    tilde(Vect(beta)) & = (Vect(B) + Vect(C)) Vect(Y) = (Vect(B) + Vect(C)) (Vect(X)Vect(beta) + Vect(u)) =\
    & = underbrace(Vect(B)Vect(X), =Vect(I)_(k+1)) Vect(beta) + underbrace(Vect(C)Vect(X), =Vect(0)) Vect(beta) + (Vect(B) + Vect(C)) Vect(u) =\
    & = Vect(beta) + (Vect(B) + Vect(C)) Vect(u)
  $

  Ковариационная матрица $hat(Vect(beta))$ равна
  $
    Sigma_hat(Vect(beta)) = Ex[(hat(Vect(beta)) - Vect(beta))(hat(Vect(beta)) - Vect(beta))' vert Vect(X)] & = Ex[(Vect(X)'Vect(X))^(-1) Vect(X)'Vect(u)Vect(u)'Vect(X)(Vect(X)'Vect(X))^(-1) vert Vect(X)] =\
    & = (Vect(X)'Vect(X))^(-1) Vect(X)' underbrace(Ex[Vect(u)Vect(u)' vert Vect(X)], Sigma_u = sigma^2_u Vect(I)_n) Vect(X) (Vect(X)'Vect(X))^(-1) =\
    & = sigma^2_u (Vect(X)'Vect(X))^(-1) Vect(X)' Vect(I)_n Vect(X) (Vect(X)'Vect(X))^(-1) =\
    & = sigma^2_u (Vect(X)'Vect(X))^(-1)
  $

  Ковариационная матрица $tilde(Vect(beta))$ равна
  $
    Sigma_tilde(Vect(beta)) = Ex[(tilde(Vect(beta)) - Vect(beta))(tilde(Vect(beta)) - Vect(beta))' vert Vect(X)] & = (Vect(B) - Vect(C)) underbrace(Ex[Vect(u)Vect(u)' vert Vect(X)], Sigma_u = sigma^2_u Vect(I)_n) (Vect(B)' - Vect(C)') =\
    & = sigma^2_u autolr(Vect(B)Vect(B)' + underbrace(Vect(B)Vect(C)' + Vect(C)Vect(B)', =Vect(0) arrow.l Vect(C)Vect(X) = Vect(0)) + Vect(C)Vect(C)') = \
    & = Sigma_hat(Vect(beta)) + sigma^2_u Vect(C)Vect(C)'
  $

  Матрица $Vect(C)Vect(C)'$ --- симметрична и положительно полуопределена (или неотрицательно определена), то есть $forall Vect(x)$
  $ Vect(x)'Vect(C)Vect(C)'Vect(x) >= 0 $
  Это означает, что диагональные элементы матрицы неотрицательны.
  А так как на главных диагоналях ковариационных матриц располагаются дисперсии оценок отдельных коэффициентов, то это означает, что
  $ forall i in {0, 1,dots, k} med Var[tilde(beta)_i] gt.eq Var[hat(beta)_i] $
]

// END
