#!/usr/bin/env python3
"""Independent hostile checks for frozen R-723."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


SIGNS = (-1, 1)
ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "all_anchor_syndrome_grid_r723.md"
PRIMARY_CHECKER = ROOT / "verify_r723_all_anchor_syndrome_grid.py"


def prod_sign(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def frozen_hashes() -> None:
    expected = {
        PRIMARY: "1b189a83ef12dfba8047903ccc69d60c0ae8c5ab583a2e9ad545a81146d435a2",
        PRIMARY_CHECKER: "3105cc0e747d235064756229eebb41cdc5155e93f0d909b1689353bc7da426b7",
    }
    for path, digest in expected.items():
        assert sha256(path.read_bytes()).hexdigest() == digest


def nu_weight(state: tuple[int, ...], rho: Fraction) -> Fraction:
    n = len(state)
    t = abs(rho)
    s = 1 if rho >= 0 else -1
    if prod_sign(state) != s**n:
        return Fraction()
    weight = (1 - t) / (2 ** (n - 1))
    if state == (s,) * n:
        weight += t
    return weight


def syndrome_moment(n: int, rho: Fraction, subset: tuple[int, ...]) -> Fraction:
    return sum(
        nu_weight(state, rho) * prod_sign(state[i] for i in subset)
        for state in product(SIGNS, repeat=n)
    )


def syndrome_audit() -> None:
    probes = (
        Fraction(-1), Fraction(-4, 5), Fraction(-2, 7), Fraction(0),
        Fraction(3, 11), Fraction(5, 6), Fraction(1),
    )
    for n in range(3, 9):
        for rho in probes:
            t = abs(rho)
            s = 1 if rho >= 0 else -1
            law = {
                state: nu_weight(state, rho)
                for state in product(SIGNS, repeat=n)
                if nu_weight(state, rho)
            }
            assert sum(law.values()) == 1
            assert min(law.values()) > 0
            for width in range(n + 1):
                for subset in combinations(range(n), width):
                    actual = syndrome_moment(n, rho, subset)
                    if width == 0:
                        expected = Fraction(1)
                    elif width == n:
                        expected = Fraction(s**n)
                    else:
                        expected = t * (s**width)
                    assert actual == expected

    for rho in probes:
        t = abs(rho)
        s = 1 if rho >= 0 else -1
        assert nu_weight((s, s, s), rho) == Fraction(1 + 3 * t, 4)
        for flipped in combinations(range(3), 2):
            state = [s, s, s]
            for index in flipped:
                state[index] *= -1
            assert nu_weight(tuple(state), rho) == Fraction(1 - t, 4)


ROWS = tuple(tuple(3 * i + j for j in range(3)) for i in range(3))
COLS = tuple(tuple(3 * i + j for i in range(3)) for j in range(3))
OPEN = (0, 1, 3, 4)


def syndromes(grid: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    rows = tuple(prod_sign(grid[k] for k in line) for line in ROWS)
    cols = tuple(prod_sign(grid[k] for k in line) for line in COLS)
    return rows, cols


def grid_weight(grid: tuple[int, ...], rho: Fraction) -> Fraction:
    rows, cols = syndromes(grid)
    return Fraction(1, 16) * nu_weight(rows, rho) * nu_weight(cols, rho)


def walsh_moment(law: dict[tuple[int, ...], Fraction], mask: int) -> Fraction:
    positions = tuple(i for i in range(9) if mask >> i & 1)
    return sum(
        probability * prod_sign(grid[i] for i in positions)
        for grid, probability in law.items()
    )


def subset_moment(
    law: dict[tuple[int, ...], Fraction], positions: tuple[int, ...]
) -> Fraction:
    return sum(
        probability * prod_sign(grid[i] for i in positions)
        for grid, probability in law.items()
    )


def cross_positions(i: int, j: int) -> tuple[int, ...]:
    return (
        tuple(3 * i + k for k in range(3) if k != j)
        + tuple(3 * k + j for k in range(3) if k != i)
    )


def star_positions(i: int, j: int) -> tuple[int, ...]:
    anchor = 3 * i + j
    return (anchor,) + cross_positions(i, j)


def all_subsets(items: tuple[int, ...]):
    for width in range(len(items) + 1):
        yield from combinations(items, width)


def n3_full_law_audit() -> None:
    probes = (
        Fraction(-1), Fraction(-3, 5), Fraction(-1, 7), Fraction(0),
        Fraction(2, 9), Fraction(4, 5), Fraction(1),
    )
    for rho in probes:
        s = 1 if rho >= 0 else -1
        law = {
            grid: grid_weight(grid, rho)
            for grid in product(SIGNS, repeat=9)
            if grid_weight(grid, rho)
        }
        assert sum(law.values()) == 1
        assert min(law.values()) > 0
        if abs(rho) < 1:
            assert len(law) == 256
            assert all(prod_sign(grid) == s**3 for grid in law)
            assert all(
                grid_weight(grid, rho) == 0
                for grid in product(SIGNS, repeat=9)
                if prod_sign(grid) != s**3
            )
        else:
            assert len(law) == 16

        open_marginal = Counter()
        for grid, probability in law.items():
            open_marginal[tuple(grid[i] for i in OPEN)] += probability
        assert open_marginal == Counter(
            {state: Fraction(1, 16) for state in product(SIGNS, repeat=4)}
        )

        # Every complete line: only empty and full Walsh moments survive.
        for line in ROWS + COLS:
            for subset in all_subsets(line):
                actual = subset_moment(law, subset)
                expected = Fraction(1) if not subset else (
                    rho if len(subset) == 3 else Fraction()
                )
                assert actual == expected

        # Every deleted cross: only empty and full moments survive.
        for i, j in product(range(3), repeat=2):
            cross = cross_positions(i, j)
            for subset in all_subsets(cross):
                actual = subset_moment(law, subset)
                expected = Fraction(1) if not subset else (
                    rho * rho if len(subset) == 4 else Fraction()
                )
                assert actual == expected

            # Full five-cell scalar star: dependencies are row, column,
            # and their symmetric difference (the remote cross).
            star = star_positions(i, j)
            row = set(ROWS[i])
            col = set(COLS[j])
            allowed = {
                frozenset(): Fraction(1),
                frozenset(row): rho,
                frozenset(col): rho,
                frozenset(row ^ col): rho * rho,
            }
            for subset in all_subsets(star):
                assert subset_moment(law, subset) == allowed.get(
                    frozenset(subset), Fraction()
                )

        rows, cols = zip(*(syndromes(grid) for grid in law))
        assert all(prod_sign(r) == prod_sign(c) == s**3 for r, c in zip(rows, cols))

        moments = Counter(walsh_moment(law, mask) for mask in range(1 << 9))
        if rho == 0:
            assert moments == Counter({Fraction(): 510, Fraction(1): 2})
        elif 0 < rho < 1:
            assert moments == Counter({
                Fraction(): 480,
                Fraction(1): 2,
                rho: 12,
                rho * rho: 18,
            })
        elif -1 < rho < 0:
            t = -rho
            assert moments == Counter({
                Fraction(): 480,
                Fraction(1): 1,
                Fraction(-1): 1,
                t: 6,
                -t: 6,
                t * t: 9,
                -(t * t): 9,
            })


def gf2_rank(vectors: list[int]) -> int:
    pivots: dict[int, int] = {}
    for vector in vectors:
        value = vector
        while value:
            pivot = value.bit_length() - 1
            if pivot in pivots:
                value ^= pivots[pivot]
            else:
                pivots[pivot] = value
                break
    return len(pivots)


def cell_mask(n: int, i: int, j: int) -> int:
    width = n - 1
    vi = 1 << i if i < width else (1 << width) - 1
    vj = 1 << j if j < width else (1 << width) - 1
    answer = 0
    for a in range(width):
        for b in range(width):
            if (vi >> a & 1) and (vj >> b & 1):
                answer |= 1 << (a * width + b)
    return answer


def circuit_audit() -> None:
    for n in range(3, 13):
        masks = {
            (i, j): cell_mask(n, i, j)
            for i, j in product(range(n), repeat=2)
        }
        assert len(set(masks.values())) == n * n
        assert gf2_rank(list(masks.values())) == (n - 1) ** 2

        for i in range(n):
            row = [masks[i, j] for j in range(n)]
            col = [masks[j, i] for j in range(n)]
            assert gf2_rank(row) == gf2_rank(col) == n - 1
            row_xor = 0
            col_xor = 0
            for value in row:
                row_xor ^= value
            for value in col:
                col_xor ^= value
            assert row_xor == col_xor == 0

        for i, j in product(range(n), repeat=2):
            cross = [masks[i, k] for k in range(n) if k != j]
            cross += [masks[k, j] for k in range(n) if k != i]
            assert len(cross) == 2 * n - 2
            assert gf2_rank(cross) == 2 * n - 3
            cross_xor = 0
            for value in cross:
                cross_xor ^= value
            assert cross_xor == 0

            star = cross + [masks[i, j]]
            assert len(star) == 2 * n - 1
            assert gf2_rank(star) == 2 * n - 3


def scope_markers() -> None:
    primary = PRIMARY.read_text()
    audit = Path(__file__).with_name(
        "audit_r723_all_anchor_syndrome_grid.md"
    ).read_text()
    primary_required = (
        "every signed softness",
        "all nine proposed R-510 deleted-square scalar moments",
        "only the three",
        "other six entries are mixed-anchor moments",
        "not a one-`T` counterexample",
        "does not identify their full kernels",
    )
    audit_required = (
        "cannot mean a strictly positive",
        "support is exactly that one parity half",
        "nu` itself generally does not",
        "positive **on that half**",
        "M-rho^2 J=Gram",
        "would force `h_i=rho g`",
        "does not prove that",
        "not a one-`T` counterexample",
        "The audit makes no edit to the frozen primary",
    )
    for marker in primary_required:
        assert marker in primary, marker
    for marker in audit_required:
        assert marker in audit, marker


def main() -> None:
    frozen_hashes()
    syndrome_audit()
    n3_full_law_audit()
    circuit_audit()
    scope_markers()
    print("Independent R-723 hostile audit checks: PASS")
    print("n=3: all 512 grids and all 512 Walsh characters regenerated")
    print("n=3..12: line, cross, full-star, and whole-mask ranks PASS")
    print("scope: parity-half support; finite scalar law; no R510/one-T lift")


if __name__ == "__main__":
    main()
