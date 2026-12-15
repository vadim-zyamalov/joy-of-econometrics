import argparse
import os
import pathlib
import subprocess
import sys
import tempfile
from datetime import datetime
from typing import Any

import tomlkit
from headers import DOCUMENT, HEADERS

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

group = parser.add_mutually_exclusive_group(required=False)
group.add_argument(
    "-bl",
    "--bookly",
    action="store_true",
    help="""
    Создание единой книги с лекциями при помощи Bookly.
    """,
)
group.add_argument(
    "-bt",
    "--beautitled",
    action="store_true",
    help="""
    Создание единой книги с лекциями при помощи Beautitled.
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
    heads = HEADERS.get("lecture", {})

    if "name" in spec:
        newfile.append(DOCUMENT.format(spec["name"]))

    newfile += heads.get("init", "").split("\n")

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

    heads = HEADERS.get("bookly" if args.bookly else "beautitled", {})

    title = specs.get("title", "???")
    subtitle = specs.get("subtitle", "")
    author = specs.get("author", "???")
    year = specs.get("year", datetime.now().year)
    bibliography = []

    newfile += (
        heads.get("init", "")
        .format(title, author, title, author, subtitle, year)
        .split("\n")
    )

    for lecture in lectures:
        key = f"Lecture-{lecture}"
        spec = specs.get(key, {})

        if ("bibliography" in spec) and (bibliography == []):
            bibliography = (
                heads.get("biblio", "").format(spec["bibliography"]).split("\n")
            )

        newfile.append(f"= {spec.get('name', key)}")
        newfile += get_blocks_recursive(spec.get("blocks", []), args=args, shift=1)

        appendix += get_blocks_recursive(spec.get("appendix", []), args=args)

    return (
        newfile
        + bibliography
        + (heads.get("appendix", "").split("\n") if appendix != [] else [])
        + appendix
    )


def process_book(
    specs: dict,
    lectures: list[str],
    args: argparse.Namespace,
):
    title = specs.get("title", "total_book")
    subtitle = specs.get("subtitle", "")
    newname = f"{title} ({subtitle})" if subtitle != "" else title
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
    newfile = lecture_final_typ_file(spec, args)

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

    if not (args.bookly or args.beautitled):
        for lecture in lectures:
            key, newname = lecture_file_name(lecture, specs, args)
            if key not in specs:
                continue
            process_lecture(specs.get(key, {}), newname, args)
    else:
        process_book(specs, lectures, args)
