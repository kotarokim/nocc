#!/usr/bin/env python3
"""Enumerate de Bruijn sequences and compute BWT runs and NOcc.

Two modes are supported:
  circular: treat each de Bruijn sequence as a circular string, without '$'.
  linear: append the first m-1 characters and then '$'.

By default, rotations of the same circular de Bruijn sequence are represented
by every rotation.  Use --canonical-only to output only the lexicographically
smallest rotation for each circular sequence.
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


def make_alphabet(size: int, alphabet: str | None) -> str:
    if alphabet is not None:
        if len(set(alphabet)) != len(alphabet):
            raise ValueError("alphabet characters must be distinct")
        if SENTINEL in alphabet:
            raise ValueError("alphabet must not contain '$'")
        return alphabet
    if size < 1:
        raise ValueError("alphabet size must be >= 1")
    base = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
    if size > len(base):
        raise ValueError(f"alphabet size must be <= {len(base)} unless --alphabet is given")
    return base[:size]


def canonical_rotation(text: str) -> str:
    if not text:
        return text
    return min(text[i:] + text[:i] for i in range(len(text)))


def rotations(text: str) -> list[str]:
    return [text[i:] + text[:i] for i in range(len(text))]


def enumerate_debruijn_cycles(alphabet: str, order: int, max_cycles: int) -> list[str]:
    """Enumerate canonical de Bruijn cycles B(k, order)."""

    if order < 1:
        raise ValueError("order must be >= 1")

    k = len(alphabet)
    edge_count = k ** order
    start = "" if order == 1 else alphabet[0] * (order - 1)
    seen_edges: set[str] = set()
    canonical_cycles: set[str] = set()

    def dfs(node: str, labels: list[str]) -> None:
        if len(canonical_cycles) >= max_cycles:
            return
        if len(labels) == edge_count:
            if node == start:
                canonical_cycles.add(canonical_rotation("".join(labels)))
            return

        for ch in alphabet:
            edge = node + ch if order > 1 else ch
            if edge in seen_edges:
                continue
            seen_edges.add(edge)
            next_node = edge[1:] if order > 1 else ""
            labels.append(ch)
            dfs(next_node, labels)
            labels.pop()
            seen_edges.remove(edge)

    dfs(start, [])
    if len(canonical_cycles) >= max_cycles:
        print(f"warning: stopped after --max-cycles={max_cycles}", flush=True)
    return sorted(canonical_cycles)


def bwt(text: str, sentinel: bool) -> str:
    if SENTINEL in text:
        raise ValueError("input text must not contain '$'")
    source = text + SENTINEL if sentinel else text
    if not source:
        return ""
    sorted_rotations = sorted(source[i:] + source[:i] for i in range(len(source)))
    return "".join(rotation[-1] for rotation in sorted_rotations)


def bwt_complete_text(text: str) -> str:
    """Return BWT for text that already contains its sentinel if needed."""

    if text.count(SENTINEL) > 1:
        raise ValueError("input text must contain at most one '$'")
    if not text:
        return ""
    sorted_rotations = sorted(text[i:] + text[:i] for i in range(len(text)))
    return "".join(rotation[-1] for rotation in sorted_rotations)


def run_count(text: str) -> int:
    if not text:
        return 0
    return 1 + sum(text[i] != text[i - 1] for i in range(1, len(text)))


def all_linear_occurrences(text: str) -> dict[str, list[int]]:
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


def all_circular_occurrences(text: str) -> dict[str, list[int]]:
    occurrences: dict[str, list[int]] = {}
    n = len(text)
    for start in range(n):
        piece = []
        for length in range(1, n + 1):
            piece.append(text[(start + length - 1) % n])
            occurrences.setdefault("".join(piece), []).append(start)
    return occurrences


def empty_linear_net_occurrences(text: str, position_base: int) -> list[int]:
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


def empty_circular_net_occurrences(text: str, position_base: int) -> list[int]:
    counts: dict[str, int] = {}
    for ch in text:
        counts[ch] = counts.get(ch, 0) + 1

    result = []
    n = len(text)
    for zero_pos in range(n):
        left = text[(zero_pos - 1) % n]
        right = text[zero_pos]
        if counts[left] == 1 and counts[right] == 1:
            result.append(zero_pos + position_base)
    return result


def circular_interval_contains(
    outer_start: int,
    outer_length: int,
    inner_start: int,
    inner_length: int,
    text_length: int,
) -> bool:
    if outer_length >= text_length:
        return True
    offset = (inner_start - outer_start) % text_length
    return offset + inner_length <= outer_length


def net_occurrences_linear(text: str, position_base: int = 1) -> list[RepeatInfo]:
    occurrences = all_linear_occurrences(text)
    repeats = {s: pos for s, pos in occurrences.items() if len(pos) >= 2}
    intervals = [
        (start, start + len(substring), substring)
        for substring, positions in repeats.items()
        for start in positions
    ]

    infos = [
        RepeatInfo(
            "",
            list(range(position_base, position_base + len(text))),
            empty_linear_net_occurrences(text, position_base),
        )
    ]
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
        infos.append(RepeatInfo(substring, [p + position_base for p in positions], nocc))
    return infos


def net_occurrences_circular(text: str, position_base: int = 1) -> list[RepeatInfo]:
    occurrences = all_circular_occurrences(text)
    repeats = {s: pos for s, pos in occurrences.items() if len(pos) >= 2}
    text_length = len(text)
    intervals = [
        (start, len(substring), substring)
        for substring, positions in repeats.items()
        for start in positions
    ]

    infos = [
        RepeatInfo(
            "",
            list(range(position_base, position_base + text_length)),
            empty_circular_net_occurrences(text, position_base),
        )
    ]
    for substring, positions in sorted(repeats.items(), key=lambda item: (len(item[0]), item[0])):
        length = len(substring)
        nocc = []
        for start in positions:
            covered = any(
                covering_substring != substring
                and covering_length > length
                and circular_interval_contains(
                    covering_start,
                    covering_length,
                    start,
                    length,
                    text_length,
                )
                for covering_start, covering_length, covering_substring in intervals
            )
            if not covered:
                nocc.append(start + position_base)
        infos.append(RepeatInfo(substring, [p + position_base for p in positions], nocc))
    return infos


def nocc_positions(infos: Iterable[RepeatInfo], include_empty: bool) -> list[int]:
    positions = set()
    for info in infos:
        if info.nf == 0:
            continue
        if info.substring == "" and not include_empty:
            continue
        positions.update(info.net_occurrences)
    return sorted(positions)


def summarize_infos(infos: list[RepeatInfo]) -> dict:
    empty = next((info for info in infos if info.substring == ""), RepeatInfo("", [], []))
    positive = [info for info in infos if info.nf > 0]
    non_empty_positive = [info for info in positive if info.substring != ""]
    return {
        "repeat_count_including_empty": len(infos),
        "strings_with_positive_NF_including_empty": len(positive),
        "strings_with_positive_NF_excluding_empty": len(non_empty_positive),
        "total_NOcc_including_empty": sum(info.nf for info in infos),
        "total_NOcc_excluding_empty": sum(info.nf for info in infos if info.substring != ""),
        "empty_NF": empty.nf,
        "empty_NOcc": empty.net_occurrences,
    }


def build_rows(args: argparse.Namespace) -> list[dict]:
    alphabet = make_alphabet(args.alphabet_size, args.alphabet)
    cycles = enumerate_debruijn_cycles(alphabet, args.order, args.max_cycles)
    sequences = []
    include_rotations = args.include_rotations or not args.canonical_only
    for cycle in cycles:
        if include_rotations:
            sequences.extend(rotations(cycle))
        else:
            sequences.append(cycle)
    sequences = sorted(dict.fromkeys(sequences))

    modes = ["circular", "linear"] if args.mode == "both" else [args.mode]
    rows = []
    for mode in modes:
        for seq_id, sequence in enumerate(sequences, start=1):
            if mode == "circular":
                text = sequence
                transform = bwt(text, sentinel=False)
                infos = net_occurrences_circular(text, args.position_base)
            else:
                text = sequence + sequence[: max(args.order - 1, 0)] + SENTINEL
                transform = bwt_complete_text(text)
                infos = net_occurrences_linear(text, args.position_base)
            summary = summarize_infos(infos)
            rows.append({
                "mode": mode,
                "id": seq_id,
                "sequence": sequence,
                "text": text,
                "length": len(sequence),
                "text_length": len(text),
                "BWT": transform,
                "runs": run_count(transform),
                "repeats": summary["repeat_count_including_empty"],
                "NOcc_total_including_empty": summary["total_NOcc_including_empty"],
                "NOcc_total_excluding_empty": summary["total_NOcc_excluding_empty"],
                "empty_NF": summary["empty_NF"],
                "empty_NOcc": summary["empty_NOcc"],
                "NOcc_positions": nocc_positions(infos, args.include_empty),
            })
    return rows


def write_csv(path: str, rows: Iterable[dict]) -> None:
    rows = list(rows)
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    for row in rows[1:]:
        for key in row.keys():
            if key not in fieldnames:
                fieldnames.append(key)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def select_extreme_run_rows(rows: list[dict]) -> list[dict]:
    selected = []
    modes = []
    for row in rows:
        if row["mode"] not in modes:
            modes.append(row["mode"])

    for mode in modes:
        mode_rows = [row for row in rows if row["mode"] == mode]
        if not mode_rows:
            continue
        min_runs = min(row["runs"] for row in mode_rows)
        max_runs = max(row["runs"] for row in mode_rows)
        for run_case, target_runs in [("min", min_runs), ("max", max_runs)]:
            for row in mode_rows:
                if row["runs"] == target_runs:
                    copied = dict(row)
                    copied["run_case"] = run_case
                    selected.append(copied)
    return selected


def select_extreme_representative_rows(rows: list[dict]) -> list[dict]:
    selected = []
    modes = []
    for row in rows:
        if row["mode"] not in modes:
            modes.append(row["mode"])

    for mode in modes:
        mode_rows = [row for row in rows if row["mode"] == mode]
        if not mode_rows:
            continue

        min_runs = min(row["runs"] for row in mode_rows)
        max_runs = max(row["runs"] for row in mode_rows)
        min_rows = [row for row in mode_rows if row["runs"] == min_runs]
        max_rows = [row for row in mode_rows if row["runs"] == max_runs]

        min_representative = dict(min_rows[0])
        min_representative["run_case"] = "min"
        min_representative["run_case_count"] = len(min_rows)
        selected.append(min_representative)

        max_representative = dict(max_rows[0])
        max_representative["run_case"] = "max"
        max_representative["run_case_count"] = len(max_rows)
        selected.append(max_representative)
    return selected


def print_one_table(rows: list[dict], hide_sequence: bool) -> None:
    headers = [
        "run case",
        "case count",
        "mode",
        "id",
        "sequence",
        "text",
        "len",
        "text len",
        "BWT",
        "runs",
        "repeats",
        "NOcc total incl empty",
        "NOcc total excl empty",
        "empty NF",
        "empty NOcc",
        "NOcc positions",
    ]
    keys = [
        "run_case",
        "run_case_count",
        "mode",
        "id",
        "sequence",
        "text",
        "length",
        "text_length",
        "BWT",
        "runs",
        "repeats",
        "NOcc_total_including_empty",
        "NOcc_total_excluding_empty",
        "empty_NF",
        "empty_NOcc",
        "NOcc_positions",
    ]
    if not any("run_case" in row for row in rows):
        idx = keys.index("run_case")
        del keys[idx]
        del headers[idx]
    if not any("run_case_count" in row for row in rows):
        idx = keys.index("run_case_count")
        del keys[idx]
        del headers[idx]
    if hide_sequence:
        idx = keys.index("sequence")
        del keys[idx]
        del headers[idx]

    string_rows = [[str(row.get(key, "")) for key in keys] for row in rows]
    widths = [
        max(len(headers[i]), *(len(row[i]) for row in string_rows))
        for i in range(len(headers))
    ]
    print(" | ".join(headers[i].ljust(widths[i]) for i in range(len(headers))))
    print("-+-".join("-" * width for width in widths))
    for row in string_rows:
        print(" | ".join(row[i].ljust(widths[i]) for i in range(len(headers))))


def print_table(rows: list[dict], hide_sequence: bool, split_cases: bool = False) -> None:
    modes = []
    for row in rows:
        if row["mode"] not in modes:
            modes.append(row["mode"])

    if split_cases:
        first = True
        for mode in modes:
            mode_rows = [row for row in rows if row["mode"] == mode]
            cases = []
            for row in mode_rows:
                if row.get("run_case") not in cases:
                    cases.append(row.get("run_case"))
            for case in cases:
                if not first:
                    print()
                first = False
                case_rows = [row for row in mode_rows if row.get("run_case") == case]
                print(f"{mode} {case}")
                print_one_table(case_rows, hide_sequence)
        return

    for index, mode in enumerate(modes):
        if index > 0:
            print()
        mode_rows = [row for row in rows if row["mode"] == mode]
        print(mode)
        print_one_table(mode_rows, hide_sequence)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Enumerate de Bruijn sequences and show BWT runs and NOcc."
    )
    parser.add_argument("alphabet_size", type=int, help="alphabet size k")
    parser.add_argument("order", type=int, help="de Bruijn order m")
    parser.add_argument("--alphabet", help="explicit alphabet, e.g. 01 or abc")
    parser.add_argument(
        "--mode",
        choices=["circular", "linear", "both"],
        default="both",
        help="circular: no '$'; linear: append first m-1 characters and '$'; default: both",
    )
    parser.add_argument(
        "--include-rotations",
        action="store_true",
        help="output every rotation; this is already the default",
    )
    parser.add_argument(
        "--canonical-only",
        action="store_true",
        help="output only one canonical representative per circular sequence",
    )
    parser.add_argument(
        "--include-empty",
        action="store_true",
        help="include empty-string NOcc positions in the NOcc positions column",
    )
    parser.add_argument(
        "--position-base",
        type=int,
        choices=[0, 1],
        default=1,
        help="position base for NOcc output; default: 1",
    )
    parser.add_argument(
        "--max-cycles",
        type=int,
        default=10000,
        help="maximum canonical cycles to enumerate; default: 10000",
    )
    parser.add_argument("--hide-sequence", action="store_true", help="omit the sequence column")
    parser.add_argument(
        "--all",
        action="store_true",
        help="show all enumerated rows",
    )
    parser.add_argument(
        "--extreme-all",
        action="store_true",
        help="show every row attaining the min/max BWT-run value; default shows one representative and a count",
    )
    parser.add_argument("--json", action="store_true", help="print JSON instead of a text table")
    parser.add_argument("--csv", help="write the table to this CSV file")

    args = parser.parse_args()
    if args.all and args.extreme_all:
        parser.error("--all and --extreme-all cannot be used together")

    rows = build_rows(args)
    split_cases = False
    if args.all:
        output_rows = rows
    elif args.extreme_all:
        output_rows = select_extreme_run_rows(rows)
        split_cases = True
    else:
        output_rows = select_extreme_representative_rows(rows)
        split_cases = True

    if args.csv:
        write_csv(args.csv, output_rows)
    if args.json:
        print(json.dumps({"rows": output_rows}, ensure_ascii=False, indent=2))
    else:
        print_table(output_rows, args.hide_sequence, split_cases=split_cases)
        if args.csv:
            print()
            print(f"CSV written: {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
