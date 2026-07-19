#!/usr/bin/env python3
"""Independent exact checks for the corrected fixed-depth fusion firewall."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r755_fixed_depth_endpoint_fusion_firewall.md"
PRIMARY_CHECKER = ROOT / "verify_r755_fixed_depth_endpoint_fusion_firewall.py"

FROZEN = {
    PRIMARY:
        "261916486cdb2b765941b22a87bee37ea56031c5244ef0f57bb168b2387261ea",
    PRIMARY_CHECKER:
        "e543fe988c8efa4b02bf05f1cc686cc6b435bf59f803478328b3930dd127da0a",
}


def check_frozen_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "same finite polarized sum",
        "not a statement about either ordered limit",
        "simultaneously for a fixed finite family",
        "does **not** assert the all-depth R-730",
        "one recursively",
        "tight projective CEPM selects DER",
        "1_(m_1>=d)",
        "c_N^2(1-1/N)1_(j=k)",
        "not been derived from the R-425",
        "Direct triangular `DER`",
        "different direct",
        "could bypass it",
        "Neither route has been proved",
        "No proof or counterexample",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"projective fusion[^.\n]{0,120}(?:necessary|equivalent to DER)",
        r"majority[^.\n]{0,180}(?:R-425 endpoint identification|AFS counterexample)",
        r"CEPM\s*;\s*PROVED",
        r"DER\s*;\s*PROVED",
        r"multiple-mixing (?:theorem|counterexample)[^.\n]{0,80}(?:proved|constructed)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def physical_times(p, paired, arity):
    depth = len(paired)
    words = tuple(product(range(arity), repeat=depth))
    histories = tuple(product((0, 1), repeat=depth))
    return {
        (history, word): sum(
            p[word[level]][paired[level][history[level]]]
            for level in range(depth)
        )
        for history in histories for word in words
    }


def frozen_scalar(p, paired, arity):
    """A nonlinear order-sensitive function of the exact frozen time table."""
    times = physical_times(p, paired, arity)
    depth = len(paired)
    words = tuple(product(range(arity), repeat=depth))
    zero = (0,) * depth
    one = (1,) * depth
    real = sum(
        (index + 1) * times[zero, word] ** 2
        - (index + 3) * times[one, word]
        for index, word in enumerate(words)
    )
    cross = sum(
        times[history, words[index % len(words)]]
        * (sum(history) + 1)
        for index, history in enumerate(product((0, 1), repeat=depth))
    )
    return complex(real, cross)


def check_same_t_bijection():
    arity = 2
    # p[digit][old row index]
    p = {
        digit: {index: (digit + 2) * index ** 2 - (3 * digit + 1) * index
                for index in range(1, 9)}
        for digit in range(arity)
    }
    for depth in range(1, 5):
        a_sets = [tuple(range(1, 3 + (level % 2))) for level in range(depth)]
        b_sets = [tuple(range(4, 7 + ((level + 1) % 2)))
                  for level in range(depth)]

        unpaired_total = 0j
        unpaired_count = 0
        for a in product(*a_sets):
            for b in product(*b_sets):
                paired = tuple(zip(a, b))
                unpaired_total += frozen_scalar(p, paired, arity)
                unpaired_count += 1

        paired_sets = [tuple(product(a_sets[j], b_sets[j]))
                       for j in range(depth)]
        paired_total = 0j
        paired_count = 0
        for paired in product(*paired_sets):
            paired_total += frozen_scalar(p, paired, arity)
            paired_count += 1

        assert paired_count == unpaired_count
        assert paired_total == unpaired_total


def limit_array(array_id, coordinates):
    """Exact bounded arrays with common ordered limit array_id/7."""
    target = Fraction(array_id, 7)
    correction = Fraction()
    for axis, value in enumerate(coordinates):
        correction += Fraction((array_id + 2) * (-1) ** axis,
                               (axis + 2) * (value + 1))
    # Cross terms make the examples genuinely rectangular rather than additive.
    for axis in range(len(coordinates) - 1):
        correction += Fraction((axis + 1) * (array_id + 1),
                               (coordinates[axis] + 1)
                               * (coordinates[axis + 1] + 2))
    return target + correction


def check_simultaneous_rectangles():
    for dimension in range(1, 6):
        sizes = tuple(axis + 2 for axis in range(dimension))
        thresholds = tuple(5 + 3 * axis for axis in range(dimension))
        # A common sufficiently late interval works for this finite family.
        start = 2000
        sets = tuple(
            tuple(range(max(start + 20 * axis, thresholds[axis]),
                        max(start + 20 * axis, thresholds[axis]) + sizes[axis]))
            for axis in range(dimension)
        )
        for array_id in (1, 2, 5):
            values = [limit_array(array_id, point) for point in product(*sets)]
            average = sum(values, Fraction()) / len(values)
            assert abs(average - Fraction(array_id, 7)) < Fraction(1, 100)
        assert all(len(sets[axis]) == sizes[axis]
                   and min(sets[axis]) >= thresholds[axis]
                   for axis in range(dimension))


def check_projective_limsup():
    # Four infinite branches with a consistent uniform law.  On two branches
    # the positive event repeats at every even selected depth.
    branches = tuple(
        tuple(offset + 10 * level for level in range(1, 21))
        for offset in range(4)
    )
    bound = Fraction(3)
    c = Fraction(1)
    selected = tuple(range(2, 21, 2))
    limsup_members = set()
    for depth in selected:
        values = []
        event = set()
        for index, branch in enumerate(branches):
            value = Fraction(2) if index < 2 else Fraction(0)
            values.append(value)
            if value >= c / 2:
                event.add(index)
        assert sum(values, Fraction()) / len(values) >= c
        lower = Fraction(c, 2 * bound - c)
        assert Fraction(len(event), len(branches)) >= lower
        limsup_members.update(event)
    assert Fraction(len(limsup_members), len(branches)) >= Fraction(c,
                                                                    2*bound-c)

    # Also exhaust the elementary event inequality on rational finite laws.
    for total in range(2, 10):
        for good in range(1, total + 1):
            values = [Fraction(3)] * good + [Fraction(0)] * (total - good)
            mean = sum(values, Fraction()) / total
            if mean == 0:
                continue
            threshold = mean / 2
            event_mass = Fraction(sum(value >= threshold for value in values),
                                  total)
            assert event_mass >= Fraction(mean, 2 * 3 - mean)


def legal_box(depth, tail, sizes):
    sets = []
    floor = max(depth, tail) + 1
    for size in sizes:
        current = tuple(range(floor, floor + size))
        sets.append(current)
        floor = max(current) + 2
    return tuple(sets)


def check_noncompact_stress():
    for depth in range(1, 10):
        sizes = tuple(2 + (axis % 3) for axis in range(depth))
        for tail in (0, 7, 30):
            box = legal_box(depth, tail, sizes)
            for prefix in product(*box):
                assert all(prefix[j] < prefix[j + 1]
                           for j in range(depth - 1))
                assert prefix[0] >= depth

    for first in (1, 4, 11):
        branch = tuple(first + 3 * level for level in range(30))
        for depth in range(first + 1, len(branch) + 1):
            assert not (branch[0] >= depth)

    # A geometric natural first coordinate is countably additive and tight.
    for depth in range(1, 20):
        tail_probability = sum(Fraction(1, 2 ** (m + 1))
                               for m in range(depth, 80))
        assert tail_probability == (Fraction(1, 2 ** depth)
                                    - Fraction(1, 2 ** 80))


def expected_abs_sum(n):
    return sum(Fraction(comb(n, positives) * abs(2 * positives - n), 2 ** n)
               for positives in range(n + 1))


def conditional_mean(values, labels, label_value):
    selected = [value for value, label in zip(values, labels)
                if label == label_value]
    return Fraction(sum(selected), len(selected))


def check_majority_kernel():
    for n in (1, 3, 5, 7):
        states = tuple(product((-1, 1), repeat=2 * n))
        label_j = [1 if sum(state[:n]) > 0 else -1 for state in states]
        eabs = expected_abs_sum(n)
        beta = eabs / n
        c_n_sq = eabs * eabs / n

        for payload_block, labels, equal in (
            (0, label_j, True),
            (1, label_j, False),
        ):
            coordinates = []
            for word in range(n):
                values = [state[payload_block * n + word] for state in states]
                plus = conditional_mean(values, labels, 1)
                minus = conditional_mean(values, labels, -1)
                if equal:
                    assert plus == beta and minus == -beta
                else:
                    assert plus == 0 and minus == 0
                coordinates.append((plus, minus))

            if equal:
                # Avoid irrational sqrt(N): compare the squared flat norm
                # through E|S|^2/N and subtract the word-diagonal beta^2.
                flat_norm_sq = eabs * eabs / n
                diagonal = beta * beta
                kernel = flat_norm_sq - diagonal
                assert kernel == c_n_sq * Fraction(n - 1, n)
            else:
                assert all(pair == (0, 0) for pair in coordinates)


def main():
    check_frozen_scope()
    check_same_t_bijection()
    check_simultaneous_rectangles()
    check_projective_limsup()
    check_noncompact_stress()
    check_majority_kernel()
    print("Independent R-755 fixed-depth fusion audit: PASS")
    print("same-T finite identity and simultaneous rectangles: PASS")
    print("projective limsup, H_d, and majority firewall: PASS")
    print("scope: projective fusion sufficient for this route; direct DER OPEN")


if __name__ == "__main__":
    main()
