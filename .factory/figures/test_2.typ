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
    (2, 0),
    [Сформулируйте гипотезы\ #grid(columns: 3, column-gutter: 1em)[
        #circle(inset: 1pt)[1]
        $ H_0: P_1 - P_2 & = 0 \
        H_1: P_1 - P_2 & != 0 $
      ][
        #circle(inset: 1pt)[2]
        $ H_0: P_1 - P_2 & gt.eq.slant 0 \
        H_1: P_1 - P_2 & < 0 $
      ][
        #circle(inset: 1pt)[3]
        $ H_0: P_1 - P_2 & lt.eq.slant 0 \
        H_1: P_1 - P_2 & > 0 $
      ]],
    <beg>,
  ),
  node((2, 1), [Задайте $alpha$], <alpha>),
  node(
    (2, 2),
    [$
          Delta hat(p) & = hat(p)_1 - hat(p)_2 \
      s_(Delta hat(p)) & = sqrt(frac(hat(p)_1 (1-hat(p)_1), n_1) + frac(hat(p)_2 (1-hat(p)_2), n_2))
    $],
    <stats>,
  ),
  node((2, 3), [Гипотеза], <hypo>, shape: "diamond"),
  node(
    (1, 5),
    [
      $ z^"crit" = plus.minus z_(1-alpha slash 2) $
      Отвергаем $H_0$, если
      $ abs(frac(Delta hat(p), s_(Delta hat(p)))) > z^"crit" $
    ],
    <hypo-1>,
  ),
  node(
    (2, 5),
    [
      $ z^"crit" = z_(alpha slash 2) $
      Отвергаем $H_0$, если
      $ frac(Delta hat(p), s_(Delta hat(p))) < z^"crit" $
    ],
    <hypo-2>,
  ),
  node(
    (3, 5),
    [
      $ z^"crit" = z_(1-alpha slash 2) $
      Отвергаем $H_0$, если
      $ frac(Delta hat(p), s_(Delta hat(p))) > z^"crit" $
    ],
    <hypo-3>,
  ),

  bent-edge(<beg>, <alpha>, "-|>"),
  bent-edge(<alpha>, <stats>, "-|>"),
  bent-edge(<stats>, <hypo>, "-|>"),

  bent-edge(<hypo>, <hypo-1>, "-|>", [#circle(inset: 1pt)[1]], corner: "-|", label-pos: 15%),
  bent-edge(<hypo>, <hypo-2>, "-|>", [#circle(inset: 1pt)[2]]),
  bent-edge(<hypo>, <hypo-3>, "-|>", [#circle(inset: 1pt)[3]], corner: "-|", label-pos: 15%),
)
