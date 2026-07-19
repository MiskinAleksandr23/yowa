#!/usr/bin/env python3
"""Exact finite checks for R-774 reader-last exhaustion audit."""

from __future__ import annotations

import hashlib
import itertools
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r774_reader_last_exhaustion_attack.md"

PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
    "r773_ordered_legal_root_fan_attack.md":
        "3eb155d597087cf94f2358e08c6f8e3e1b734afa02302351d2e3dcb619b174cf",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def canonical_edges(r: int) -> set[tuple[int, int]]:
    return {
        edge
        for i in range(r)
        for edge in ((i, i), (i, (i - 1) % r))
    }


def check_root_cycle_mates() -> None:
    for r in range(3, 9):
        edges = canonical_edges(r)
        assert len(edges) == 2 * r

        # 00 occurrence and its 10 P-mate.
        x00 = (1, 0)
        y10_p = (1, 1)
        assert x00 in edges and y10_p in edges
        assert x00[0] == y10_p[0] != 0
        assert x00[1] == 0 and y10_p[1] != 0
        assert set(edge for edge in edges if edge[0] == 1) == {x00, y10_p}

        # 11 occurrence and its 10 Q-mate.
        x11 = (0, r - 1)
        y10_q = (r - 1, r - 1)
        assert x11 in edges and y10_q in edges
        assert x11[1] == y10_q[1] != 0
        assert x11[0] == 0 and y10_q[0] != 0
        assert set(edge for edge in edges if edge[1] == r - 1) == {
            x11, y10_q
        }


def is_free(pattern: tuple[int, ...], r: int) -> bool:
    assert len(pattern) == 2 * r
    return (
        pattern[0] == pattern[1]
        and any(
            pattern[2 * i] != pattern[2 * i + 1]
            for i in range(1, r)
        )
    )


def check_one_level_and_late_counts() -> None:
    for alphabet, r in ((2, 2), (2, 3), (3, 2), (3, 3)):
        patterns = tuple(itertools.product(range(alphabet), repeat=2 * r))
        free = sum(is_free(pattern, r) for pattern in patterns)
        total = alphabet ** (2 * r)
        locked = total - free
        assert free == alphabet ** (2 * r - 1) - alphabet ** r
        assert locked == (
            alphabet ** (2 * r)
            - alphabet ** (2 * r - 1)
            + alphabet ** r
        )

        theta = Fraction(locked, total)
        for depth in range(2, 7):
            for cut in range(0, depth):
                exact = locked ** cut * (
                    total ** (depth - cut) - locked ** (depth - cut)
                )
                fraction = Fraction(exact, total ** depth)
                assert fraction == theta ** cut * (
                    1 - theta ** (depth - cut)
                )
                assert exact + locked ** depth == (
                    locked ** cut * total ** (depth - cut)
                )

        # At a fixed cut, the late-free fraction approaches theta**cut.
        cut = 2
        values = [
            theta ** cut * (1 - theta ** tail)
            for tail in range(1, 8)
        ]
        assert all(left < right for left, right in zip(values, values[1:]))
        assert values[-1] < theta ** cut


Digit = tuple[int, int]


def a_part(digit: Digit) -> int | None:
    epsilon, role = digit
    return role if epsilon == 0 else None


def b_part(digit: Digit) -> int | None:
    epsilon, role = digit
    return role if epsilon == 1 else None


def check_one_sided_late_ledger() -> None:
    root = ((0, 0), (0, 0))
    remote = ((0, 0), (0, 1))
    assert root[0] == root[1]
    assert remote[0] != remote[1]
    assert a_part(remote[0]) != a_part(remote[1])
    assert b_part(remote[0]) == b_part(remote[1])

    transposed_root = ((1, 0), (1, 0))
    transposed_remote = ((1, 0), (1, 1))
    assert transposed_root[0] == transposed_root[1]
    assert transposed_remote[0] != transposed_remote[1]
    assert a_part(transposed_remote[0]) == a_part(transposed_remote[1])
    assert b_part(transposed_remote[0]) != b_part(transposed_remote[1])

    for depth in (4, 7, 11):
        order_ab = (
            tuple(("a", level) for level in range(1, depth + 1))
            + tuple(("b", level) for level in range(1, depth + 1))
        )
        order_ba = (
            tuple(("b", level) for level in range(1, depth + 1))
            + tuple(("a", level) for level in range(1, depth + 1))
        )
        for reader in range(1, depth):
            free = reader + 1
            assert order_ab.index(("a", reader)) < order_ab.index(("a", free))
            assert order_ba.index(("a", reader)) < order_ba.index(("a", free))
            assert order_ab.index(("b", reader)) < order_ab.index(("b", free))
            assert order_ba.index(("b", reader)) < order_ba.index(("b", free))


def check_corner_maps() -> None:
    bits = tuple(itertools.product((0, 1), repeat=2))

    def complete_arm_exchange(corner: tuple[int, int]) -> tuple[int, int]:
        epsilon, eta = corner
        return 1 - epsilon, 1 - eta

    def active_axis_transpose(corner: tuple[int, int]) -> tuple[int, int]:
        epsilon, eta = corner
        return 1 - eta, 1 - epsilon

    exchange = {corner: complete_arm_exchange(corner) for corner in bits}
    transpose = {corner: active_axis_transpose(corner) for corner in bits}
    assert exchange[(0, 0)] == transpose[(0, 0)] == (1, 1)
    assert exchange[(1, 1)] == transpose[(1, 1)] == (0, 0)
    assert exchange[(1, 0)] == (0, 1)
    assert exchange[(0, 1)] == (1, 0)
    assert transpose[(1, 0)] == (1, 0)
    assert transpose[(0, 1)] == (0, 1)
    assert exchange != transpose

    # (L,b ; a,R) -> (b,L ; R,a), so old active rows become new offsets.
    local = {"L": 11, "b": 23, "a": 47, "R": 89}
    exchanged = {
        "L": local["b"],
        "b": local["L"],
        "a": local["R"],
        "R": local["a"],
    }
    assert (exchanged["L"], exchanged["R"]) == (
        local["b"], local["a"]
    )
    assert (exchanged["b"], exchanged["a"]) == (
        local["L"], local["R"]
    )


def check_half_graph_order() -> None:
    def h(matching_row: int, future_row: int) -> int:
        return int(future_row >= matching_row)

    for matching_row in (1, 7, 101):
        assert all(
            h(matching_row, future_row) == 1
            for future_row in range(matching_row, matching_row + 50)
        )
    for future_row in (1, 7, 101):
        assert all(
            h(matching_row, future_row) == 0
            for matching_row in range(future_row + 1, future_row + 51)
        )
    for constant in (2, 5, 19):
        assert all(h(m, constant * m + 1) == 1 for m in range(1, 100))


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "termwise reader-last exhaustion and the late-free firewall",
        "Exact positional classification",
        "A canonical late-free counterledger",
        "L^k(A^(d-k)-L^(d-k))",
        "Why a finite post-reader suffix is not harmless",
        "Audit of the global arm-exchange proposal",
        "(L,b ; a,R) -> (b,L ; R,a)",
        "00<->11, 10<->01",
        "G_post-reader-raw-WAP",
        "G_two-path-arm-paired-reader-release",
        "G_critical-thin-gap-JOINT",
        "No literal nonproduct graph cluster, counterexample to multiple mixing, or proof of the universal theorem",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "late-free post-reader raw term -> zero; PROVED",
        "global arm exchange -> same fixed-d, same-reader one-insertion partner; PROVED",
        "universal multiple mixing is proved",
        "counterexample to multiple mixing is obtained",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_root_cycle_mates()
    check_one_level_and_late_counts()
    check_one_sided_late_ledger()
    check_corner_maps()
    check_half_graph_order()
    check_scope_text()
    print("R-774 reader-last exhaustion checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()
