#import "@preview/fletcher:0.6.0" as fletcher: diagram, edge, node
#set page(height: auto, width: auto, margin: 0.5cm)
#set text(size: 14pt)

#let bent-edge(from, to, ..args) = {
  if not args.named().keys().contains("corner") or args.named().at("corner").len() != 3 {
    return edge(from, to, ..args)
  }
  let pos_args = args.pos()
  let named_args = args.named()
  let corner = named_args.remove("corner")
  let midpoint = (from, 50%, to)
  let vertices = (
    from,
    (from, corner.slice(0, -1), midpoint),
    (midpoint, corner.slice(1), to),
    to,
  )
  edge(..vertices, ..pos_args, ..named_args)
}

#diagram(
  node-stroke: 1pt,
  node(
    (2.5, 0),
    [Сформулируйте гипотезы\ #grid(columns: 3, column-gutter: 1em)[
        #circle(inset: 1pt)[1]
        $ H_0: mu_1 - mu_2 & = 0 \
        H_1: mu_1 - mu_2 & != 0 $
      ][
        #circle(inset: 1pt)[2]
        $ H_0: mu_1 - mu_2 & gt.eq.slant 0 \
        H_1: mu_1 - mu_2 & < 0 $
      ][
        #circle(inset: 1pt)[3]
        $ H_0: mu_1 - mu_2 & lt.eq.slant 0 \
        H_1: mu_1 - mu_2 & > 0 $
      ]],
    <beg>,
  ),
  node((2.5, 1), [Задайте $alpha$], <alpha>),
  node(
    (2.5, 2),
    [Известны ли\ $sigma^2_1$ и $sigma^2_2$?],
    <known>,
    shape: "diamond",
  ),
  // ДА!
  node(
    (1, 3),
    [Выборки\ независимы?],
    <ind-y>,
    shape: "diamond",
  ),
  node(
    (0, 4),
    [$sigma^2_(Delta overline(x)) = sigma^2_1/n_1 + sigma^2_2/n_2$],
    <sigma-yy>,
    align: center,
  ),
  node(
    (2, 4),
    [$sigma^2_(Delta overline(x)) = sigma^2_1/n_1 + sigma^2_2/n_2 - 2 rho (sigma_1 sigma_2) / sqrt(n_1 n_2)$],
    <sigma-yn>,
  ),
  node((1, 7), [Гипотеза], <hypo-y>, shape: "diamond"),
  node(
    (0, 8.5),
    [
      $ z^"crit" = plus.minus z_(1-alpha slash 2) $
      Отвергаем $H_0$, если
      $ abs(frac(Delta x, sigma_(Delta overline(x)))) > z^"crit" $
    ],
    <hypo-y1>,
  ),
  node(
    (1, 8.5),
    [
      $ z^"crit" = z_(alpha slash 2) $
      Отвергаем $H_0$, если
      $ frac(Delta x, sigma_(Delta overline(x))) < z^"crit" $
    ],
    <hypo-y2>,
  ),
  node(
    (2, 8.5),
    [
      $ z^"crit" = z_(1-alpha slash 2) $
      Отвергаем $H_0$, если
      $ frac(Delta x, sigma_(Delta overline(x))) > z^"crit" $
    ],
    <hypo-y3>,
  ),

  // НЕТ
  node(
    (4.5, 3),
    [Выборки\ независимы?],
    <ind-n>,
    shape: "diamond",
  ),
  node(
    (3.5, 4),
    $sigma^2_1 = sigma^2_2$,
    <eq-ny>,
    shape: "diamond",
  ),
  node(
    (3, 5),
    [
      $
                          s^2_p & = frac((n_1 - 1) s^2_1 + (n_2 - 1) s^2_2, n_1 + n_2 -2) \
        s^2_(Delta overline(x)) & = s^2_p / n_1 + s^2_p / n_2 \
                         "d.f." & = n_1 + n_2 - 2
      $
    ],
    <sigma-nyy>,
  ),
  node(
    (4, 5),
    [
      $
        s^2_(Delta overline(x)) & = s^2_1 / n_1 + s^2_2 / n_2 \
                         "d.f." & = frac(
                                    [s^2_1 / n_1 + s^2_2 / n_2]^2,
                                    (s^2_1 / n_1)^2 slash (n_1 - 1) + (s^2_2 / n_2)^2 slash (n_2 - 1)
                                  )
      $
    ],
    <sigma-nyn>,
  ),
  node(
    (5, 5),
    [
      $
        #text(fill: red, weight: "bold")[$n_1 & = n_2 = n$] \
                                                  Delta x_i & = x_(1 i) - x_(2 i) \
                                    s^2_(Delta overline(x)) & = s^2_(Delta x) / n \
                                                     "d.f." & = n - 1
      $
    ],
    <sigma-nnn>,
  ),
  node((4, 7), [Гипотеза], <hypo-n>, shape: "diamond"),
  node(
    (3.15, 8.5),
    [
      $ t^"crit" = plus.minus t_(1-alpha slash 2)("d.f") $
      Отвергаем $H_0$, если
      $ abs(frac(Delta x, s_(Delta overline(x)))) > t^"crit" $
    ],
    <hypo-n1>,
  ),
  node(
    (4, 8.5),
    [
      $ t^"crit" = t_(alpha slash 2)("d.f") $
      Отвергаем $H_0$, если
      $ frac(Delta x, s_(Delta overline(x))) < t^"crit" $
    ],
    <hypo-n2>,
  ),
  node(
    (5, 8.5),
    [
      $ t^"crit" = t_(1-alpha slash 2)("d.f") $
      Отвергаем $H_0$, если
      $ frac(Delta x, s_(Delta overline(x))) > t^"crit" $
    ],
    <hypo-n3>,
  ),

  bent-edge(<beg>, <alpha>, "-|>"),
  bent-edge(<alpha>, <known>, "-|>"),
  bent-edge(<known>, <ind-y>, "-|>", [Да], corner: "-|", label-pos: 15%),

  bent-edge(<ind-y>, <sigma-yy>, "-|>", [Да], corner: "-|", label-pos: 15%),
  bent-edge(<ind-y>, <sigma-yn>, "-|>", [Нет], corner: "-|", label-pos: 15%),

  bent-edge(<sigma-yy>, <hypo-y>, "-|>", corner: "|-|"),
  bent-edge(<sigma-yn>, <hypo-y>, "-|>", corner: "|-|"),

  bent-edge(<hypo-y>, <hypo-y1>, "-|>", [#circle(inset: 1pt)[1]], corner: "-|", label-pos: 15%),
  bent-edge(<hypo-y>, <hypo-y2>, "-|>", [#circle(inset: 1pt)[2]]),
  bent-edge(<hypo-y>, <hypo-y3>, "-|>", [#circle(inset: 1pt)[3]], corner: "-|", label-pos: 15%),

  bent-edge(<known>, <ind-n>, "-|>", [Нет], corner: "-|", label-pos: 15%),
  bent-edge(<ind-n>, <eq-ny>, "-|>", [Да], corner: "-|", label-pos: 15%),

  bent-edge(<eq-ny>, <sigma-nyy>, "-|>", [Да], corner: "-|", label-pos: 15%),
  bent-edge(<eq-ny>, <sigma-nyn>, "-|>", [Нет], corner: "-|", label-pos: 15%),
  bent-edge(<ind-n>, <sigma-nnn>, "-|>", [Нет], corner: "-|", label-pos: 15%),

  bent-edge(<sigma-nyy>, <hypo-n>, "-|>", corner: "|-|"),
  bent-edge(<sigma-nyn>, <hypo-n>, "-|>", corner: "|-|"),
  bent-edge(<sigma-nnn>, <hypo-n>, "-|>", corner: "|-|"),

  bent-edge(<hypo-n>, <hypo-n1>, "-|>", [#circle(inset: 1pt)[1]], corner: "-|", label-pos: 15%),
  bent-edge(<hypo-n>, <hypo-n2>, "-|>", [#circle(inset: 1pt)[2]]),
  bent-edge(<hypo-n>, <hypo-n3>, "-|>", [#circle(inset: 1pt)[3]], corner: "-|", label-pos: 15%),
)
