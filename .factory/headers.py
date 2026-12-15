DOCUMENT = "#set document(title: [{}])"

LECTURE_HEADER = """
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#import "@preview/tschich:0.2.0": *
#show: neat-document.with(margin: tschich-var(210mm, 297mm, 1 / 10), leading: 1em, size: 12pt)
#show: show-theorion
"""

BOOKLY_HEADER = """
#import "@local/bookly:5.3.2": *
#import "@local/bookly-fan:0.1.0": *
#import "@local/trinkets:0.1.0": *
#import "@preview/equate:0.3.4": equate
#import "@preview/theorion:0.6.0": *
#set document(
  title: "{}",
  author: "{}",
)
#show: bookly.with(
  title: "{}",
  author: "{}",
  theme: fancy-x,
  lang: "ru",
  fonts: (
    size: 12pt,
    body: "Noto Serif",
    math: "Noto Sans Math",
  ),
  title-page: book-title-page(
    subtitle: "{}",
    series: none,
    institution: none,
    edition: none,
    year: {},
    version-usage: "",
  ),
  config-options: (
    open-right: true,
    alt-margins: false,
  ),
)
#show: bookly-fan
#show: show-theorion
#show: equate.with(breakable: true, sub-numbering: false, number-mode: "label")
#set cite(style: "chicago-author-date")
#show: front-matter
#tableofcontents
#show: main-matter
"""

BOOK_HEADER = """
#import "@preview/beautitled:0.5.1": *
#import "@preview/theorion:0.6.0": *
#import "@preview/parize:0.2.1": par-indent
#import "@preview/breather:0.1.0": breathe
#import "@preview/equate:0.3.4": equate
#import "@preview/tschich:0.2.0": *
#import "@local/trinkets:0.1.0": *
#set document(
  title: "{}",
  author: "{}",
)
#set page(
  margin: tschich-var(210mm, 297mm, 1 / 10),
  footer: context align(center)[#counter(page).display("1", both: false)],
)
#set par(justify: true)
#set text(lang: "ru", size: 12pt, font: "Noto Serif", hyphenate: true)
#show heading: set par(justify: false)
#show heading: set text(hyphenate: false)
#show heading: set align(left)
#show math.equation: set text(font: "Noto Sans Math")
#set math.equation(supplement: none, numbering: (..nums) => numbering("(1)", ..nums))
#set cite(style: "chicago-author-date")
#beautitled-setup(
  style: "anchor",
  heading-font: "Noto Sans",
  primary-color: rgb("#A00F33"),
  secondary-color: rgb("#C81240"),
  accent-color: rgb("#002b5b"),
  part-size: 1.6em,
  chapter-size: 1.4em,
  section-size: 1.2em,
  subsection-size: 1em,
  subsubsection-size: 1em,
  part-prefix: "Часть",
  chapter-prefix: "Глава",
  section-prefix: "Раздел",
  subsection-prefix: "Подраздел",
  subsubsection-prefix: sym.section,
  appendix-prefix: "Приложение",
  appendix-numbering: asbuk.with(lower: false),
  chapter-pagebreak: true,
  sticky-headings: true,
)
#show: par-indent
#show: equate.with(breakable: true, number-mode: "label")
#show: breathe
#show: show-theorion
#show: beautitled-init
#beautitled-toc(title: "Содержание", depth: 2)
#pagebreak(weak: true, to: "odd")
"""

BOOK_BIBLIO = """
#chapter(numbered: false)[Список литературы]
#bibliography("{}", title: none)
"""

BOOKLY_BIBLIO = """
#bibliography("{}")
"""

BOOK_APPENDIX = """
#beautitled-appendix()
"""

BOOKLY_APPENDIX = """
#show: appendix
"""

HEADERS = {
    "bookly": {
        "init": BOOKLY_HEADER,
        "appendix": BOOKLY_APPENDIX,
        "biblio": BOOKLY_BIBLIO,
    },
    "beautitled": {
        "init": BOOK_HEADER,
        "appendix": BOOK_APPENDIX,
        "biblio": BOOK_BIBLIO,
    },
    "lecture": {
        "init": LECTURE_HEADER,
        "appendix": "",
        "biblio": "",
    },
}
