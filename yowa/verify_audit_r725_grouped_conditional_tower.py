#!/usr/bin/env python3
"""Independent exact hostile checks for frozen R-725."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)


def sign_product(values):
    out = 1
    for value in values:
        out *= value
    return out


def pure_top_probability(word, coefficient):
    return Fraction(1, 2 ** len(word)) * (
        1 + Fraction(coefficient) * sign_product(word)
    )


def syndrome_law(n, rho):
    rho = Fraction(rho)
    t = abs(rho)
    s = 1 if rho >= 0 else -1
    parity = s**n
    parity_class = tuple(
        word for word in product(SIGNS, repeat=n)
        if sign_product(word) == parity
    )
    law = defaultdict(Fraction)
    for word in parity_class:
        law[word] += Fraction(1 - t, len(parity_class))
    law[(s,) * n] += t
    law = {word: probability for word, probability in law.items() if probability > 0}
    assert sum(law.values()) == 1
    assert all(sign_product(word) == parity for word in law)
    assert all(
        sum(probability * word[index] for word, probability in law.items()) == rho
        for index in range(n)
    )
    return law


def complete_grid(n, rows, columns, open_corner):
    grid = [[0] * n for _ in range(n)]
    cursor = 0
    for i in range(n - 1):
        for j in range(n - 1):
            grid[i][j] = open_corner[cursor]
            cursor += 1
    for i in range(n - 1):
        grid[i][n - 1] = rows[i] * sign_product(grid[i][j] for j in range(n - 1))
    for j in range(n - 1):
        grid[n - 1][j] = columns[j] * sign_product(grid[i][j] for i in range(n - 1))
    grid[n - 1][n - 1] = rows[n - 1] * sign_product(grid[n - 1][j] for j in range(n - 1))
    assert tuple(sign_product(row) for row in grid) == rows
    assert tuple(sign_product(grid[i][j] for i in range(n)) for j in range(n)) == columns
    return tuple(value for row in grid for value in row)


def grid_law(n, rho):
    syndromes = syndrome_law(n, rho)
    open_count = (n - 1) ** 2
    law = defaultdict(Fraction)
    open_weight = Fraction(1, 2**open_count)
    for rows, row_probability in syndromes.items():
        for columns, column_probability in syndromes.items():
            for open_corner in product(SIGNS, repeat=open_count):
                grid = complete_grid(n, rows, columns, open_corner)
                law[grid] += row_probability * column_probability * open_weight
    law = dict(law)
    assert sum(law.values()) == 1
    return law


def marginal(law, indices):
    out = defaultdict(Fraction)
    for state, probability in law.items():
        out[tuple(state[index] for index in indices)] += probability
    return dict(out)


def direct_selected_star(n, rho):
    """Generate only the selected star from its disjoint source families."""
    rho = Fraction(rho)
    remote_open_count = n - 2
    law = defaultdict(Fraction)
    fair_weight = Fraction(1, 2 ** (1 + 2 * remote_open_count))
    for x in SIGNS:
        for row_open in product(SIGNS, repeat=remote_open_count):
            for column_open in product(SIGNS, repeat=remote_open_count):
                for row_syndrome, column_syndrome in product(SIGNS, repeat=2):
                    syndrome_weight = (
                        Fraction(1 + rho * row_syndrome, 2)
                        * Fraction(1 + rho * column_syndrome, 2)
                    )
                    if syndrome_weight == 0:
                        continue
                    row_arm = row_open + (
                        row_syndrome * x * sign_product(row_open),
                    )
                    column_arm = column_open + (
                        column_syndrome * x * sign_product(column_open),
                    )
                    law[(x,) + row_arm + column_arm] += fair_weight * syndrome_weight
    law = dict(law)
    assert sum(law.values()) == 1
    return law


def selected_star_full_table():
    probes = (
        Fraction(-1), Fraction(-3, 4), Fraction(-1, 5), Fraction(0),
        Fraction(2, 7), Fraction(4, 5), Fraction(1),
    )
    for n in range(3, 7):
        width = n - 1
        for rho in probes:
            law = direct_selected_star(n, rho)
            for word in product(SIGNS, repeat=1 + 2 * width):
                x = word[0]
                row_arm = word[1 : 1 + width]
                column_arm = word[1 + width :]
                kappa_row = Fraction(1, 2**width) * (
                    1 + rho * x * sign_product(row_arm)
                )
                kappa_column = Fraction(1, 2**width) * (
                    1 + rho * x * sign_product(column_arm)
                )
                expected = Fraction(1, 2) * kappa_row * kappa_column
                assert law.get(word, 0) == expected

            cross = defaultdict(Fraction)
            for word, probability in law.items():
                cross[word[1:]] += probability
            for word in product(SIGNS, repeat=2 * width):
                assert cross.get(word, 0) == pure_top_probability(word, rho**2)

            # At hard endpoints the star is half-supported in each arm
            # conditional on x, but the formula remains exact.
            if abs(rho) == 1:
                for x in SIGNS:
                    conditional_support = {
                        word[1:]
                        for word, probability in law.items()
                        if probability > 0 and word[0] == x
                    }
                    assert len(conditional_support) == 2 ** (2 * (width - 1))


def selected_cross_indices(n):
    # Row arm at (0,0), then column arm, exactly as in the primary.
    return tuple(j for j in range(1, n)) + tuple(i * n for i in range(1, n))


def explicit_first_overlap_transition():
    probes = (Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1))
    next_cache = {}
    for rho in probes:
        old_law = grid_law(3, rho)
        cross_law = marginal(old_law, selected_cross_indices(3))
        theta = rho**2
        if theta not in next_cache:
            next_cache[theta] = grid_law(4, theta)
        next_law = next_cache[theta]
        row_law = marginal(next_law, tuple(range(4)))

        expected_line = {
            word: pure_top_probability(word, theta)
            for word in product(SIGNS, repeat=4)
            if pure_top_probability(word, theta) > 0
        }
        assert cross_law == expected_line
        assert row_law == expected_line

        # Disintegrate G_4 over its first row.  Each conditional kernel is
        # supported on the exact overlap fiber and sums to one.
        fibers = defaultdict(dict)
        for grid, probability in next_law.items():
            row = grid[:4]
            fibers[row][grid] = probability / row_law[row]
        assert set(fibers) == set(cross_law)
        for row, conditional in fibers.items():
            assert sum(conditional.values()) == 1
            assert all(grid[:4] == row for grid in conditional)

        # Mixing the conditional fibers with the old cross law reproduces
        # the complete next-grid marginal exactly.
        reconstructed = defaultdict(Fraction)
        for row, overlap_probability in cross_law.items():
            for grid, conditional_probability in fibers[row].items():
                reconstructed[grid] += overlap_probability * conditional_probability
        assert dict(reconstructed) == next_law

        # The hard negative first row squares to the same positive-parity
        # support as the hard positive one; no missing endpoint fiber.
        if abs(rho) == 1:
            assert all(sign_product(row) == 1 for row in cross_law)
            assert len(cross_law) == 8


def recurrence_and_history_ledger():
    starts = (
        (3, Fraction(-1)),
        (4, Fraction(-2, 3)),
        (7, Fraction(0)),
        (5, Fraction(3, 4)),
        (6, Fraction(1)),
    )
    for n0, rho0 in starts:
        n, rho = n0, rho0
        for depth in range(9):
            assert n == 2**depth * (n0 - 2) + 2
            assert rho == rho0 ** (2**depth)
            assert n >= 3 and -1 <= rho <= 1
            n = 2 * (n - 1)
            rho = rho**2

    for depth in range(1, 11):
        interleaved = set(product((0, 1), repeat=depth))
        grouped = {(0,) * depth, (1,) * depth}
        assert grouped <= interleaved
        assert Fraction(len(grouped), len(interleaved)) == Fraction(1, 2 ** (depth - 1))
        if depth == 2:
            assert interleaved - grouped == {(0, 1), (1, 0)}

    grouped_order = ("a1", "a2", "b1", "b2")
    interleaved_order = ("a1", "b1", "a2", "b2")
    assert grouped_order != interleaved_order
    assert grouped_order[1:3] == tuple(reversed(interleaved_order[1:3]))


def frozen_hashes_and_scope():
    root = Path(__file__).parent
    primary = root / "grouped_conditional_tower_r725.md"
    primary_checker = root / "verify_r725_grouped_conditional_tower.py"
    primary_manifest = root / "grouped_conditional_tower_r725.sha256"
    assert sha256(primary.read_bytes()).hexdigest() == "531e727260e8eef00973af9b17d6da61d011c9076d81f1e583bbcc8023344646"
    assert sha256(primary_checker.read_bytes()).hexdigest() == "eee0721f26def350b17a6873d96273c4f02f8f5d4f7abff1ac9d64a5d39744fa"
    assert sha256(primary_manifest.read_bytes()).hexdigest() == "5d788306ca82aff677ceee2f8bad1495a44980e8fb3f0b183d9bef91963b9a46"

    primary_text = primary.read_text()
    audit_text = (root / "audit_r725_grouped_conditional_tower.md").read_text()
    primary_markers = (
        "Use the interior anchor",
        "literal same-anchor R-510 relative square",
        "Ionescu--Tulcea",
        "rho=0,+-1",
        "all selected crosses and next rows are the same literal random variables",
        "grouped histories occupy only `2`",
        "not a stationary orbit process",
        "neither a counterexample to multiple mixing",
    )
    for marker in primary_markers:
        assert marker in primary_text, marker
    audit_markers = (
        "Verdict: ACCEPT",
        "selected binary grouped-star scope",
        "smaller parity support",
        "does not claim that the two arms remain",
        "n_k=2^k(n_0-2)+2",
        "grouped nesting orders",
        "No repair of the frozen primary is required",
    )
    for marker in audit_markers:
        assert marker in audit_text, marker


def main():
    selected_star_full_table()
    explicit_first_overlap_transition()
    recurrence_and_history_ledger()
    frozen_hashes_and_scope()
    print("Independent R-725 hostile audit: PASS")
    print("full selected kappa tensor star and signed endpoints: exact")
    print("explicit 3->4 overlap disintegration and countable-kernel step: exact")
    print("grouped/interleaved 2^(1-d) firewall: accepted")


if __name__ == "__main__":
    main()
