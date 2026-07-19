#!/usr/bin/env python3
"""Exact certificate for R-723 all-anchor soft syndrome grids."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


SIGNS = (-1, 1)


def sign_product(values) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def syndrome_law(n: int, rho: Fraction) -> dict[tuple[int, ...], Fraction]:
    assert n >= 3 and -1 <= rho <= 1
    t = abs(rho)
    s = 1 if rho >= 0 else -1
    parity = s ** n
    parity_class = tuple(
        u for u in product(SIGNS, repeat=n) if sign_product(u) == parity
    )
    law = defaultdict(Fraction)
    uniform_mass = (1 - t) / len(parity_class)
    for u in parity_class:
        law[u] += uniform_mass
    law[(s,) * n] += t
    return {u: mass for u, mass in law.items() if mass}


def moment(law, positions) -> Fraction:
    return sum(
        probability * sign_product(state[position] for position in positions)
        for state, probability in law.items()
    )


def test_syndrome_laws() -> None:
    probes = (
        Fraction(-1), Fraction(-7, 8), Fraction(-1, 3), Fraction(-1, 17),
        Fraction(0), Fraction(1, 17), Fraction(1, 3), Fraction(7, 8), Fraction(1),
    )
    for n in range(3, 7):
        positions = tuple(range(n))
        for rho in probes:
            law = syndrome_law(n, rho)
            t = abs(rho)
            s = 1 if rho >= 0 else -1
            assert sum(law.values()) == 1
            assert min(law.values()) >= 0
            assert all(sign_product(state) == s ** n for state in law)
            for width in range(1, n):
                for subset in combinations(positions, width):
                    assert moment(law, subset) == t * (s ** width)
            assert moment(law, positions) == s ** n
            assert all(moment(law, (i,)) == rho for i in positions)

            # Two iid syndrome vectors give all n^2 cross moments at once.
            for i, j in product(positions, repeat=2):
                cross = sum(
                    pr * pc * r[i] * c[j]
                    for r, pr in law.items() for c, pc in law.items()
                )
                assert cross == rho * rho

    for rho in probes:
        law = syndrome_law(3, rho)
        t = abs(rho)
        s = 1 if rho >= 0 else -1
        assert law.get((s, s, s), Fraction()) == Fraction(1 + 3 * t, 4)
        for pair in combinations(range(3), 2):
            state = [s, s, s]
            for position in pair:
                state[position] *= -1
            assert law.get(tuple(state), Fraction()) == Fraction(1 - t, 4)


def complete_grid(n, rows, columns, open_values):
    assert len(rows) == len(columns) == n
    assert len(open_values) == (n - 1) ** 2
    grid = [[0] * n for _ in range(n)]
    cursor = 0
    for i in range(n - 1):
        for j in range(n - 1):
            grid[i][j] = open_values[cursor]
            cursor += 1
    for i in range(n - 1):
        grid[i][n - 1] = rows[i] * sign_product(grid[i][j] for j in range(n - 1))
    for j in range(n - 1):
        grid[n - 1][j] = columns[j] * sign_product(
            grid[i][j] for i in range(n - 1)
        )
    grid[n - 1][n - 1] = rows[n - 1] * sign_product(
        grid[n - 1][j] for j in range(n - 1)
    )
    return tuple(tuple(line) for line in grid)


def row_syndromes(grid):
    return tuple(sign_product(line) for line in grid)


def column_syndromes(grid):
    n = len(grid)
    return tuple(sign_product(grid[i][j] for i in range(n)) for j in range(n))


def test_cell_formulas_all_arity() -> None:
    probes = (Fraction(-1), Fraction(-2, 3), Fraction(0), Fraction(3, 5), Fraction(1))
    for n in range(3, 7):
        open_count = (n - 1) ** 2
        open_probes = [(1,) * open_count, (-1,) * open_count]
        open_probes.extend(
            tuple(-1 if position == k else 1 for position in range(open_count))
            for k in range(open_count)
        )
        for rho in probes:
            law = syndrome_law(n, rho)
            for rows, columns in product(law, repeat=2):
                assert sign_product(rows) == sign_product(columns)
                for open_values in open_probes:
                    grid = complete_grid(n, rows, columns, open_values)
                    assert row_syndromes(grid) == rows
                    assert column_syndromes(grid) == columns
                    assert tuple(
                        grid[i][j] for i in range(n - 1) for j in range(n - 1)
                    ) == open_values

    # Literal n=3 formula and indexing.
    rows = (1, -1, 1)
    columns = (-1, 1, -1)
    a, b, c, d = (1, -1, -1, 1)
    grid = complete_grid(3, rows, columns, (a, b, c, d))
    assert grid[0][2] == rows[0] * a * b
    assert grid[1][2] == rows[1] * c * d
    assert grid[2][0] == columns[0] * a * c
    assert grid[2][1] == columns[1] * b * d
    assert grid[2][2] == rows[2] * columns[0] * columns[1] * a * b * c * d


ROWS = ((0, 1, 2), (3, 4, 5), (6, 7, 8))
COLUMNS = ((0, 3, 6), (1, 4, 7), (2, 5, 8))
LINES = ROWS + COLUMNS


def flatten(grid):
    return tuple(value for line in grid for value in line)


def test_full_n3_grid_laws() -> None:
    probes = (
        Fraction(-1), Fraction(-3, 4), Fraction(-1, 3), Fraction(0),
        Fraction(1, 5), Fraction(2, 3), Fraction(1),
    )
    for rho in probes:
        syndrome = syndrome_law(3, rho)
        grid_law = defaultdict(Fraction)
        for rows, pr in syndrome.items():
            for columns, pc in syndrome.items():
                for open_values in product(SIGNS, repeat=4):
                    grid = complete_grid(3, rows, columns, open_values)
                    grid_law[flatten(grid)] += pr * pc * Fraction(1, 16)
        assert sum(grid_law.values()) == 1
        assert min(grid_law.values()) >= 0

        # The open 2x2 corner is exactly iid fair and independent of the
        # sampled syndrome pair (the latter is explicit in the generator).
        interior = Counter()
        for grid, probability in grid_law.items():
            interior[(grid[0], grid[1], grid[3], grid[4])] += probability
        assert interior == Counter({state: Fraction(1, 16)
                                    for state in product(SIGNS, repeat=4)})

        expected_line = {
            state: Fraction(1, 8) * (1 + rho * sign_product(state))
            for state in product(SIGNS, repeat=3)
        }
        for line in LINES:
            marginal = Counter()
            for grid, probability in grid_law.items():
                marginal[tuple(grid[position] for position in line)] += probability
            assert marginal == Counter(expected_line)
            for first, second in combinations(range(3), 2):
                pair_marginal = Counter()
                for state, probability in marginal.items():
                    pair_marginal[state[first], state[second]] += probability
                assert pair_marginal == Counter({pair: Fraction(1, 4)
                                                 for pair in product(SIGNS, repeat=2)})

        # Every distinct grid-cell pair is fair product.
        for first, second in combinations(range(9), 2):
            pair_marginal = Counter()
            for grid, probability in grid_law.items():
                pair_marginal[grid[first], grid[second]] += probability
            assert pair_marginal == Counter({pair: Fraction(1, 4)
                                             for pair in product(SIGNS, repeat=2)})

        expected_cross = {
            state: Fraction(1, 16) * (1 + rho * rho * sign_product(state))
            for state in product(SIGNS, repeat=4)
        }
        for i, j in product(range(3), repeat=2):
            cross = tuple(i * 3 + k for k in range(3) if k != j) + tuple(
                k * 3 + j for k in range(3) if k != i
            )
            marginal = Counter()
            for grid, probability in grid_law.items():
                marginal[tuple(grid[position] for position in cross)] += probability
            assert marginal == Counter(expected_cross)
            top = sum(probability * sign_product(state)
                      for state, probability in marginal.items())
            assert top == rho * rho

        # Recovered syndromes obey all means, all nine cross identities, and
        # the pointwise parity equation.
        for i in range(3):
            row_mean = sum(probability * sign_product(grid[position] for position in ROWS[i])
                           for grid, probability in grid_law.items())
            col_mean = sum(probability * sign_product(grid[position] for position in COLUMNS[i])
                           for grid, probability in grid_law.items())
            assert row_mean == col_mean == rho
        for i, j in product(range(3), repeat=2):
            cross_moment = sum(
                probability
                * sign_product(grid[position] for position in ROWS[i])
                * sign_product(grid[position] for position in COLUMNS[j])
                for grid, probability in grid_law.items()
            )
            assert cross_moment == rho * rho
        assert all(
            sign_product(sign_product(grid[position] for position in row) for row in ROWS)
            == sign_product(sign_product(grid[position] for position in col) for col in COLUMNS)
            for grid in grid_law
        )


def gf2_rank(vectors) -> int:
    basis = {}
    for value in vectors:
        x = value
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def cell_mask(n, i, j) -> int:
    width = n - 1
    rows = (1 << i) if i < width else (1 << width) - 1
    columns = (1 << j) if j < width else (1 << width) - 1
    mask = 0
    for a in range(width):
        if rows >> a & 1:
            for b in range(width):
                if columns >> b & 1:
                    mask ^= 1 << (a * width + b)
    return mask


def test_line_and_cross_circuits() -> None:
    for n in range(3, 9):
        masks = {(i, j): cell_mask(n, i, j)
                 for i, j in product(range(n), repeat=2)}
        assert len(set(masks.values())) == n * n
        assert all(mask != 0 for mask in masks.values())

        for i in range(n):
            row = [masks[i, j] for j in range(n)]
            column = [masks[j, i] for j in range(n)]
            for line in (row, column):
                assert gf2_rank(line) == n - 1
                assert all(gf2_rank(line[:k] + line[k + 1:]) == n - 1
                           for k in range(n))
                xor = 0
                for mask in line:
                    xor ^= mask
                assert xor == 0

        for i, j in product(range(n), repeat=2):
            cross = [masks[i, k] for k in range(n) if k != j]
            cross += [masks[k, j] for k in range(n) if k != i]
            assert len(cross) == 2 * (n - 1)
            assert gf2_rank(cross) == len(cross) - 1
            assert all(gf2_rank(cross[:k] + cross[k + 1:]) == len(cross) - 1
                       for k in range(len(cross)))
            xor = 0
            for mask in cross:
                xor ^= mask
            assert xor == 0


def test_scope_markers() -> None:
    report = Path(__file__).with_name("all_anchor_syndrome_grid_r723.md").read_text()
    required = (
        "-1<=rho<=1",
        "E(r_i c_j)=rho^2",
        "all nine proposed R-510 deleted-square scalar moments",
        "iid fair 2 by 2 open corner",
        "six full three-cell line laws",
        "nine full four-cell deleted-cross laws",
        "does not assert that the grid is",
        "not a one-`T` counterexample",
        "does not identify their full kernels",
        "only the three",
        "other six entries are mixed-anchor moments",
        "finite and static",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    test_syndrome_laws()
    test_cell_formulas_all_arity()
    test_full_n3_grid_laws()
    test_line_and_cross_circuits()
    test_scope_markers()
    print("R-723 all-anchor syndrome grid checks: PASS")
    print("rho endpoints -1,0,+1 and signed rational softness: PASS")
    print("n=3: iid corner, six pure-top lines, all nine rho^2 crosses: PASS")
    print("n=3..8: every line/cross has the unique full GF(2) dependency: PASS")
    print("scope: finite static scalar catalogue, no one-T claim: PASS")


if __name__ == "__main__":
    main()
