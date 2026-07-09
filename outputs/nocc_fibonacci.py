#!/usr/bin/env python3
"""Compute net occurrences (NOcc) for finite Fibonacci words.

NOcc follows the definition in "R-enum Revisited": an occurrence of a
repeat x is a net occurrence if it is not covered by an occurrence of
another, longer repeat.  NF(x) is |NOcc(x)|.  The empty string is handled
by the paper's exception: an occurrence b of epsilon is net iff the
characters immediately around b are both unique.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from typing import Iterable


SENTINEL = "$"
LEFT_BOUNDARY = "\0"


@dataclass(frozen=True)
class RepeatInfo:
    substring: str
    occurrences: list[int]
    net_occurrences: list[int]

    @property
    def occ(self) -> int:
        return len(self.occurrences)

    @property
    def nf(self) -> int:
        return len(self.net_occurrences)


def fibonacci_word(index: int, alphabet: str = "ab", convention: str = "concat") -> str:
    """Return a finite Fibonacci word."""

    if len(alphabet) != 2 or alphabet[0] == alphabet[1]:
        raise ValueError("alphabet must contain exactly two different characters")

    a, b = alphabet[0], alphabet[1]
    if index < 1:
        raise ValueError("index must be >= 1")

    if convention == "concat":
        if index == 1:
            return a
        if index == 2:
            return a + b
        prev2, prev1 = a, a + b
        for _ in range(3, index + 1):
            prev2, prev1 = prev1, prev1 + prev2
        return prev1

    if convention == "morphism":
        word = a
        trans = str.maketrans({a: a + b, b: a})
        for _ in range(index - 1):
            word = word.translate(trans)
        return word

    raise ValueError(f"unknown convention: {convention}")


def bwt(text: str, sentinel: bool) -> str:
    """Return the Burrows-Wheeler transform using cyclic rotations."""

    if SENTINEL in text:
        raise ValueError("input text must not contain '$'")
    source = text + SENTINEL if sentinel else text
    if not source:
        return ""

    rotations = [source[i:] + source[:i] for i in range(len(source))]
    rotations.sort()
    return "".join(rotation[-1] for rotation in rotations)


def run_count(text: str) -> int:
    if not text:
        return 0
    return 1 + sum(text[i] != text[i - 1] for i in range(1, len(text)))


def all_occurrences(text: str) -> dict[str, list[int]]:
    """Return 0-based occurrence positions for all non-empty substrings."""

    occurrences: dict[str, list[int]] = {}
    n = len(text)
    for start in range(n):
        piece = []
        for end in range(start, n):
            piece.append(text[end])
            substring = "".join(piece)
            if SENTINEL in substring:
                continue
            occurrences.setdefault(substring, []).append(start)
    return occurrences


def empty_net_occurrences(text: str, position_base: int) -> list[int]:
    """Paper's epsilon exception: T[b-1] and T[b] are both unique."""

    counts: dict[str, int] = {}
    for ch in text:
        counts[ch] = counts.get(ch, 0) + 1

    result = []
    for zero_pos in range(len(text)):
        left = LEFT_BOUNDARY if zero_pos == 0 else text[zero_pos - 1]
        right = text[zero_pos]
        left_unique = True if left == LEFT_BOUNDARY else counts[left] == 1
        right_unique = counts[right] == 1
        if left_unique and right_unique:
            result.append(zero_pos + position_base)
    return result


def net_occurrences(text: str, position_base: int = 1, include_empty: bool = True) -> list[RepeatInfo]:
    """Compute repeats and their net occurrences by direct enumeration.

    This is intentionally simple and exact for experiments on finite
    Fibonacci words.  It is not the compressed O(r)-space algorithm from
    the paper.
    """

    occurrences = all_occurrences(text)
    repeats = {s: pos for s, pos in occurrences.items() if len(pos) >= 2}
    repeat_items = sorted(repeats.items(), key=lambda item: len(item[0]), reverse=True)
    intervals = [
        (start, start + len(substring), substring)
        for substring, positions in repeat_items
        for start in positions
    ]

    infos: list[RepeatInfo] = []
    if include_empty:
        empty_occ = list(range(position_base, position_base + len(text)))
        empty_nocc = empty_net_occurrences(text, position_base)
        infos.append(RepeatInfo("", empty_occ, empty_nocc))

    for substring, positions in sorted(repeats.items(), key=lambda item: (len(item[0]), item[0])):
        length = len(substring)
        nocc = []
        for start in positions:
            end = start + length
            covered = any(
                covering_substring != substring
                and covering_start <= start
                and end <= covering_end
                and (covering_end - covering_start) > length
                for covering_start, covering_end, covering_substring in intervals
            )
            if not covered:
                nocc.append(start + position_base)
        infos.append(
            RepeatInfo(
                substring=substring,
                occurrences=[p + position_base for p in positions],
                net_occurrences=nocc,
            )
        )

    return infos


def filter_infos(
    infos: Iterable[RepeatInfo],
    pattern: str | None,
    only_positive_nf: bool,
    min_nf: int | None,
    max_nf: int | None,
) -> list[RepeatInfo]:
    selected = []
    for info in infos:
        if pattern is not None and info.substring != pattern:
            continue
        if only_positive_nf and info.nf == 0:
            continue
        if min_nf is not None and info.nf < min_nf:
            continue
        if max_nf is not None and info.nf > max_nf:
            continue
        selected.append(info)
    return selected


def write_csv(path: str, infos: Iterable[RepeatInfo]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["substring", "display", "Occ", "occurrences", "NF", "NOcc"])
        for info in infos:
            writer.writerow([
                info.substring,
                "<EMPTY>" if info.substring == "" else info.substring,
                info.occ,
                " ".join(map(str, info.occurrences)),
                info.nf,
                " ".join(map(str, info.net_occurrences)),
            ])


def make_summary(word: str, text: str, infos: list[RepeatInfo], bwt_with: str, bwt_without: str) -> dict:
    empty = next((info for info in infos if info.substring == ""), RepeatInfo("", [], []))
    positive = [info for info in infos if info.nf > 0]
    non_empty_positive = [info for info in positive if info.substring != ""]

    return {
        "word": word,
        "word_length": len(word),
        "nocc_text": text,
        "nocc_text_length": len(text),
        "repeat_count_including_empty": len(infos),
        "strings_with_positive_NF_including_empty": len(positive),
        "strings_with_positive_NF_excluding_empty": len(non_empty_positive),
        "total_NOcc_including_empty": sum(info.nf for info in infos),
        "total_NOcc_excluding_empty": sum(info.nf for info in infos if info.substring != ""),
        "empty_string_occurrences": empty.occurrences,
        "empty_string_NOcc": empty.net_occurrences,
        "empty_string_NF": empty.nf,
        "bwt_with_sentinel": bwt_with,
        "bwt_runs_with_sentinel": run_count(bwt_with),
        "bwt_without_sentinel": bwt_without,
        "bwt_runs_without_sentinel": run_count(bwt_without),
    }


def positive_nocc_display(infos: Iterable[RepeatInfo]) -> str:
    parts = []
    for info in infos:
        if info.nf == 0 or info.substring == "":
            continue
        parts.append(f"{info.substring}:{info.net_occurrences}")
    return "; ".join(parts)


def range_table_rows(args: argparse.Namespace) -> list[dict]:
    rows = []
    for index in range(1, args.index + 1):
        word = fibonacci_word(index, args.alphabet, args.convention)
        if SENTINEL in word:
            raise ValueError("generated word must not contain '$'")

        text_for_nocc = word + SENTINEL if args.nocc_sentinel else word
        infos = net_occurrences(text_for_nocc, args.position_base, include_empty=True)
        summary = make_summary(
            word=word,
            text=text_for_nocc,
            infos=infos,
            bwt_with=bwt(word, sentinel=True),
            bwt_without=bwt(word, sentinel=False),
        )

        row = {
            "n": index,
            "length": len(word),
            "bwt_runs_with_sentinel": summary["bwt_runs_with_sentinel"],
            "bwt_runs_without_sentinel": summary["bwt_runs_without_sentinel"],
            "repeat_count_including_empty": summary["repeat_count_including_empty"],
            "positive_NF_strings_including_empty": summary["strings_with_positive_NF_including_empty"],
            "positive_NF_strings_excluding_empty": summary["strings_with_positive_NF_excluding_empty"],
            "total_NOcc_including_empty": summary["total_NOcc_including_empty"],
            "total_NOcc_excluding_empty": summary["total_NOcc_excluding_empty"],
            "empty_NF": summary["empty_string_NF"],
            "empty_NOcc": summary["empty_string_NOcc"],
        }
        if args.show_strings:
            row["positive_NOcc_strings"] = positive_nocc_display(infos)
        rows.append(row)
    return rows


def write_range_csv(path: str, rows: Iterable[dict]) -> None:
    rows = list(rows)
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def print_range_table(rows: list[dict], show_strings: bool) -> None:
    headers = [
        "n",
        "len",
        "BWT+$ runs",
        "BWT runs",
        "repeats",
        "NF>0 incl empty",
        "NF>0 excl empty",
        "NOcc total incl empty",
        "NOcc total excl empty",
        "empty NF",
        "empty NOcc",
    ]
    keys = [
        "n",
        "length",
        "bwt_runs_with_sentinel",
        "bwt_runs_without_sentinel",
        "repeat_count_including_empty",
        "positive_NF_strings_including_empty",
        "positive_NF_strings_excluding_empty",
        "total_NOcc_including_empty",
        "total_NOcc_excluding_empty",
        "empty_NF",
        "empty_NOcc",
    ]
    if show_strings:
        headers.append("positive NOcc strings")
        keys.append("positive_NOcc_strings")

    string_rows = [[str(row[key]) for key in keys] for row in rows]
    widths = [
        max(len(headers[i]), *(len(row[i]) for row in string_rows))
        for i in range(len(headers))
    ]

    print(" | ".join(headers[i].ljust(widths[i]) for i in range(len(headers))))
    print("-+-".join("-" * width for width in widths))
    for row in string_rows:
        print(" | ".join(row[i].ljust(widths[i]) for i in range(len(headers))))


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Compute NOcc/NF and BWT run counts for a finite Fibonacci word."
    )
    parser.add_argument("index", type=int, help="1-based Fibonacci word number")
    parser.add_argument("--alphabet", default="ab", help="two-character alphabet, default: ab")
    parser.add_argument(
        "--convention",
        choices=["concat", "morphism"],
        default="concat",
        help="concat: F1=a,F2=ab,Fn=F(n-1)F(n-2); morphism: a->ab,b->a repeated index-1 times",
    )
    parser.add_argument(
        "--nocc-sentinel",
        action="store_true",
        help="append '$' before computing NOcc, matching the paper's terminated-string setting",
    )
    parser.add_argument(
        "--position-base",
        type=int,
        choices=[0, 1],
        default=1,
        help="position base for Occ/NOcc output; default: 1",
    )
    parser.add_argument(
        "--pattern",
        help="show one exact repeat; use --pattern '' for the empty string",
    )
    parser.add_argument("--positive-nf", action="store_true", help="print only strings with NF > 0")
    parser.add_argument("--min-nf", type=int, help="only print strings with NF >= this value")
    parser.add_argument("--max-nf", type=int, help="only print strings with NF <= this value")
    parser.add_argument("--json", action="store_true", help="print JSON instead of a text report")
    parser.add_argument("--csv", help="write selected rows to this CSV file")
    parser.add_argument("--limit", type=int, default=200, help="max text rows; use 0 for all")
    parser.add_argument(
        "--single",
        action="store_true",
        help="show the detailed report for only the n-th Fibonacci word",
    )
    parser.add_argument(
        "--show-strings",
        action="store_true",
        help="in range-table mode, include strings whose NF is positive and their NOcc positions",
    )

    args = parser.parse_args()

    if not args.single and not any([args.pattern, args.positive_nf, args.min_nf, args.max_nf]):
        rows = range_table_rows(args)
        if args.csv:
            write_range_csv(args.csv, rows)
        if args.json:
            print(json.dumps({"rows": rows}, ensure_ascii=False, indent=2))
        else:
            print_range_table(rows, args.show_strings)
            if args.csv:
                print()
                print(f"CSV written: {args.csv}")
        return 0

    word = fibonacci_word(args.index, args.alphabet, args.convention)
    if SENTINEL in word:
        raise ValueError("generated word must not contain '$'")

    text_for_nocc = word + SENTINEL if args.nocc_sentinel else word
    infos = net_occurrences(text_for_nocc, args.position_base, include_empty=True)
    bwt_with = bwt(word, sentinel=True)
    bwt_without = bwt(word, sentinel=False)
    summary = make_summary(word, text_for_nocc, infos, bwt_with, bwt_without)

    selected = filter_infos(infos, args.pattern, args.positive_nf, args.min_nf, args.max_nf)
    if args.csv:
        write_csv(args.csv, selected)

    if args.json:
        print(json.dumps({
            "summary": summary,
            "rows": [
                {
                    "substring": info.substring,
                    "display": "<EMPTY>" if info.substring == "" else info.substring,
                    "Occ": info.occ,
                    "occurrences": info.occurrences,
                    "NF": info.nf,
                    "NOcc": info.net_occurrences,
                }
                for info in selected
            ],
        }, ensure_ascii=False, indent=2))
        return 0

    print("Fibonacci word")
    print(f"  index: {args.index}")
    print(f"  convention: {args.convention}")
    print(f"  word: {summary['word']}")
    print(f"  word length: {summary['word_length']}")
    print(f"  NOcc text: {summary['nocc_text']}")
    print(f"  NOcc text length: {summary['nocc_text_length']}")
    print()
    print("BWT")
    print(f"  with '$': {summary['bwt_with_sentinel']}")
    print(f"  runs with '$': {summary['bwt_runs_with_sentinel']}")
    print(f"  without '$': {summary['bwt_without_sentinel']}")
    print(f"  runs without '$': {summary['bwt_runs_without_sentinel']}")
    print()
    print("NOcc / NF summary")
    print(f"  repeats including empty: {summary['repeat_count_including_empty']}")
    print(f"  strings with NF > 0 including empty: {summary['strings_with_positive_NF_including_empty']}")
    print(f"  strings with NF > 0 excluding empty: {summary['strings_with_positive_NF_excluding_empty']}")
    print(f"  total NOcc including empty: {summary['total_NOcc_including_empty']}")
    print(f"  total NOcc excluding empty: {summary['total_NOcc_excluding_empty']}")
    print(f"  empty Occ: {summary['empty_string_occurrences']}")
    print(f"  empty NOcc: {summary['empty_string_NOcc']}")
    print(f"  empty NF: {summary['empty_string_NF']}")
    print()
    print("Rows")
    print("  display\tOcc\toccurrences\tNF\tNOcc")

    rows = selected if args.limit == 0 else selected[: args.limit]
    for info in rows:
        display = "<EMPTY>" if info.substring == "" else info.substring
        print(f"  {display}\t{info.occ}\t{info.occurrences}\t{info.nf}\t{info.net_occurrences}")

    hidden = len(selected) - len(rows)
    if hidden > 0:
        print(f"  ... {hidden} more rows hidden; use --limit 0 or --csv PATH")

    if args.csv:
        print()
        print(f"CSV written: {args.csv}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
