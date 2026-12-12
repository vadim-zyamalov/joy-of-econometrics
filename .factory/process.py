import argparse
import os
import pathlib
import subprocess
import sys
import tempfile
from datetime import datetime
from typing import Any

import tomlkit

parser = argparse.ArgumentParser(
    description="TOML to Typst to PDF converter",
    epilog="Use at your own risk!",
)

parser.add_argument("filename", help="TOML-файл со спецификациями лекций")

parser.add_argument(
    "-l",
    "--lecture",
    type=str,
    action="append",
    default=[],
    help="""
    Номер лекции, если нет желания пересобирать все.
    Если указать эту опцию несколько раз, то будут обработаны все указанные лекции.
    """,
)
parser.add_argument(
    "-b",
    "--book",
    action="store_true",
    help="""
    Создание единой книги с лекциями.
    """,
)
parser.add_argument(
    "-p",
    "--path",
    type=pathlib.Path,
    default="./blocks",
    help="Папка, содержащая все составные части",
)
parser.add_argument(
    "-o",
    "--outpath",
    type=pathlib.Path,
    default=".",
    help="Папка для сохранения pdf-файла",
)
parser.add_argument(
    "-n",
    "--outname",
    type=str,
    default=None,
    help="Опциональное имя выходного файла",
)
parser.add_argument(
    "--skip",
    action="store_true",
    help="Пропускать отсутствующие файлы",
)

DOCUMENT = "#set document(title: [{}])"

LECTURE_HEADER = """
#import "@local/neat-document:0.1.0": *
#import "@preview/theorion:0.6.0": *
#import "@preview/tschich:0.2.0": *
#show: neat-document.with(margin: tschich-var(210mm, 297mm, 1 / 10), leading: 1em, size: 12pt)
#show: show-theorion
"""

# BOOK_HEADER = """
# #import "@local/bookly:5.3.2": *
# #import "@local/trinkets:0.1.0": *
# #import "@preview/theorion:0.6.0": *
# #set document(
#   title: "{}",
#   author: "{}",
# )
# #show: bookly.with(
#   title: "{}",
#   author: "{}",
#   theme: fancy,
#   lang: "ru",
#   fonts: (
#     size: 12pt,
#     body: "Noto Serif",
#     math: "Noto Sans Math",
#   ),
#   title-page: book-title-page(
#     series: none,
#     institution: none,
#     edition: none,
#     subtitle: none,
#     year: {},
#     version-usage: "",
#   ),
#   config-options: (
#     open-right: true,
#     alt-margins: false,
#   ),
# )
# #show: show-theorion
# #show: front-matter
# #tableofcontents
# #show: main-matter
# """

BOOK_HEADER = """
#import "@local/beautitled:0.5.0": *
#import "@preview/theorion:0.6.0": *
#import "@preview/parize:0.2.1": par-indent
#import "@preview/breather:0.1.0": breathe
#import "@preview/equate:0.3.3": equate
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

BOOK_APPENDIX = """
#beautitled-appendix()
"""


def get_toml_content(fname: str) -> dict[str, Any]:
    try:
        with open(fname, "r", encoding="utf8") as f:
            content = "\n".join([l.strip("\n") for l in f])
            return tomlkit.loads(content)
    except FileNotFoundError:
        print("Не указан обязательный TOML-файл")
        sys.exit(1)


def get_block_content(fname: str, *, args, shift: int = 0) -> list[str]:
    res = []
    try:
        with open(fname, "r", encoding="utf8") as f:
            body = False
            for l in f:
                l = l.strip("\n")
                match l:
                    case "// BEGIN":
                        body = True
                        continue
                    case "// END":
                        body = False
                    case _:
                        if not body:
                            continue
                        if l.startswith("=") and (shift > 0):
                            l = "=" * shift + l
                        res.append(l)
    except FileNotFoundError:
        print(f"Файл '{fname}' недоступен")
        if not args.skip:
            sys.exit(1)
    return res


def get_blocks_recursive(blocks, *, args, shift: int = 0):
    res = []
    for block in blocks:
        if isinstance(block, str):
            if not block.endswith(".typ"):
                if shift == 0:
                    print("""
                            Заголовки на нулевом уровне не поддерживаются.
                            Если Вы хотите добавить заголовок вручную,
                            создайте вложенный список блоков.
                            """)
                    sys.exit(1)
                res.append(f"{'=' * shift} {block}")
            else:
                res += get_block_content(args.path / block, args=args, shift=shift)
        elif isinstance(block, list):
            res += get_blocks_recursive(block, args=args, shift=shift + 1)
        else:
            raise TypeError("Получен блок несовместимого типа")
    return res


def lecture_file_name(
    lect: int | str | None,
    specs: dict[str, Any],
    args: argparse.Namespace,
) -> tuple[str, str]:
    key = f"Lecture-{lect}"
    newname = (
        specs.get(key, {}).get("name", "") if args.outname is None else args.outname
    )
    return key, f"Лекция {lecture}. {newname}".strip(". ")


def lecture_final_typ_file(
    spec: dict,
    args: argparse.Namespace,
) -> list[str]:
    newfile = []

    if "name" in spec:
        newfile.append(DOCUMENT.format(spec["name"]))

    newfile += LECTURE_HEADER.split("\n")

    newfile += get_blocks_recursive(spec.get("blocks", []), args=args)

    if "bibliography" in spec:
        newfile.append('#bibliography("{}")'.format(spec["bibliography"]))

    if "appendix" in spec:
        newfile.append("#show: appendix\n")
        newfile += get_blocks_recursive(spec.get("appendix", []), args=args)

    return newfile


def book_final_typ_file(
    specs: dict,
    lectures: list[str],
    args: argparse.Namespace,
) -> list[str]:
    newfile = []
    appendix = []

    title = specs.get("name", "???")
    author = specs.get("author", "???")
    year = specs.get("year", datetime.now().year)
    bibliography = []

    newfile += BOOK_HEADER.format(title, author, title, author, year).split("\n")

    for lecture in lectures:
        key = f"Lecture-{lecture}"
        spec = specs.get(key, {})

        if ("bibliography" in spec) and (bibliography == []):
            bibliography = BOOK_BIBLIO.format(spec["bibliography"]).split("\n")

        newfile.append(f"= {spec.get('name', key)}")
        newfile += get_blocks_recursive(spec.get("blocks", []), args=args, shift=1)

        appendix += get_blocks_recursive(spec.get("appendix", []), args=args)

    return (
        newfile
        + bibliography
        + (BOOK_APPENDIX.split("\n") if appendix != [] else [])
        + appendix
    )


def process_book(
    specs: dict,
    lectures: list[str],
    args: argparse.Namespace,
):
    newname = specs.get("name", "total_book")
    newfile = book_final_typ_file(specs, lectures, args)

    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf8",
        suffix=".typ",
        dir=args.path,
    ) as tmp_file:
        tmp_file.writelines("\n".join(newfile))
        tmp_file.flush()

        tmp_path = tmp_file.name

        result = subprocess.run(
            [
                "typst",
                "c",
                tmp_path,
                str(args.outpath / f"{newname}.pdf"),
            ],
            check=False,
            capture_output=True,
        )

    if not result.returncode:
        print("OK")
    else:
        print("FAILED")
        with open(
            args.outpath / f"{newname}.log",
            mode="w",
            encoding="utf8",
        ) as log_file:
            log_file.write(result.stderr.decode("utf8"))

    try:
        os.unlink(tmp_path)
    except FileNotFoundError:
        pass


def process_lecture(
    spec: dict,
    newname: str,
    args: argparse.Namespace,
):
    print(f" => {newname}: ", end="")
    newfile = lecture_final_typ_file(specs.get(key, {}), args)

    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf8",
        suffix=".typ",
        dir=args.path,
    ) as tmp_file:
        tmp_file.writelines("\n".join(newfile))
        tmp_file.flush()

        tmp_path = tmp_file.name

        result = subprocess.run(
            [
                "typst",
                "c",
                tmp_path,
                str(args.outpath / f"{newname}.pdf"),
            ],
            check=False,
            capture_output=True,
        )

    if not result.returncode:
        print("OK")
    else:
        print("FAILED")
        with open(
            args.outpath / f"{newname}.log",
            mode="w",
            encoding="utf8",
        ) as log_file:
            log_file.write(result.stderr.decode("utf8"))

    try:
        os.unlink(tmp_path)
    except FileNotFoundError:
        pass


if __name__ == "__main__":
    args = parser.parse_args()

    specs = get_toml_content(args.filename)

    if args.outpath != ".":
        os.makedirs(args.outpath, exist_ok=True)

    lectures = (
        args.lecture
        if args.lecture != []
        else [k.replace("Lecture-", "") for k in specs if k.startswith("Lecture")]
    )

    if not args.book:
        for lecture in lectures:
            key, newname = lecture_file_name(lecture, specs, args)
            if key not in specs:
                continue
            process_lecture(specs.get(key, {}), newname, args)
    else:
        process_book(specs, lectures, args)
