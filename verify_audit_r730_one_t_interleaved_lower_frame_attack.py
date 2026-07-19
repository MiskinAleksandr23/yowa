#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-730 artifacts."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent


def test_frozen_primary() -> None:
    expected = {
        "one_t_interleaved_lower_frame_attack_r730.md":
            "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
        "verify_r730_one_t_interleaved_lower_frame_attack.py":
            "c1018e2a3fa980fbe2455ed60e70e79ec81a90e11d24729443adc6b928642b3a",
        "one_t_interleaved_lower_frame_attack_r730.sha256":
            "618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6",
    }
    for name, digest in expected.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest

    assert (ROOT / "one_t_interleaved_lower_frame_attack_r730.sha256").read_text().splitlines() == [
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98  one_t_interleaved_lower_frame_attack_r730.md",
        "c1018e2a3fa980fbe2455ed60e70e79ec81a90e11d24729443adc6b928642b3a  verify_r730_one_t_interleaved_lower_frame_attack.py",
    ]

    result = subprocess.run(
        ["python3", "verify_r730_one_t_interleaved_lower_frame_attack.py"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-730 direct one-T interleaved lower-frame attack: PASS" in result.stdout
    assert "raw beta-to-local-arm bridge OPEN" in result.stdout


def test_bounded_oscillation_firewall() -> None:
    # Pairwise-separated row whose two near-gap sequences have a bounded
    # nonconstant difference before parity thinning.
    differences = []
    for m in range(1, 31):
        row = (0, m, 2 * m + (-1 if m % 2 else 1))
        assert min(abs(row[i] - row[j]) for i in range(3) for j in range(i)) >= m - 1
        first = row[1] - row[0]
        second = row[2] - row[1]
        differences.append(second - first)
    assert set(differences) == {-1, 1}
    assert all(differences[index] == 1 for index in range(1, len(differences), 2))
    assert all(differences[index] == -1 for index in range(0, len(differences), 2))


SLOPES = (0, 1, 2)
OFFSETS = (0, 0, 1)
EDGES = tuple(product(range(3), repeat=2))


def class_key(edge):
    start, end = edge
    return SLOPES[end] - SLOPES[start]


def row_at(scale):
    return tuple(slope * scale + offset for slope, offset in zip(SLOPES, OFFSETS))


def edge_gap(row, edge):
    start, end = edge
    return row[end] - row[start]


def test_partial_matching_classes() -> None:
    classes = defaultdict(list)
    for edge in EDGES:
        classes[class_key(edge)].append(edge)
    for key, edges in classes.items():
        assert len(edges) <= 3
        assert len({edge[0] for edge in edges}) == len(edges)
        assert len({edge[1] for edge in edges}) == len(edges)
        if key == 0:
            assert set(edges) == {(0, 0), (1, 1), (2, 2)}

    # Same class, persistent numerical offset one.
    for scale in (7, 101, 10007):
        row = row_at(scale)
        assert edge_gap(row, (1, 2)) - edge_gap(row, (0, 1)) == 1


def choose_scale(lower_gaps) -> int:
    diameter = max(lower_gaps) - min(lower_gaps)
    scale = max(10, diameter + 10)
    while True:
        row = row_at(scale)
        if all(
            class_key(left) == class_key(right)
            or abs(edge_gap(row, left) - edge_gap(row, right)) > diameter
            for left in EDGES
            for right in EDGES
        ):
            return scale
        scale *= 2


def test_all_depth_multiplicity_recursion() -> None:
    multiplicity = Counter({0: 1})
    scales = []
    for depth in range(1, 8):
        lower_gaps = tuple(multiplicity)
        scale = choose_scale(lower_gaps)
        scales.append(scale)
        row = row_at(scale)
        diameter = max(lower_gaps) - min(lower_gaps)

        for left, right in product(EDGES, repeat=2):
            if class_key(left) != class_key(right):
                assert abs(edge_gap(row, left) - edge_gap(row, right)) > diameter

        new_multiplicity = Counter()
        contributing_classes = defaultdict(set)
        for lower_gap, count in multiplicity.items():
            for edge in EDGES:
                total_gap = lower_gap + edge_gap(row, edge)
                new_multiplicity[total_gap] += count
                contributing_classes[total_gap].add(class_key(edge))

        assert all(len(keys) == 1 for keys in contributing_classes.values())
        assert sum(new_multiplicity.values()) == 3 ** (2 * depth)
        assert max(new_multiplicity.values()) <= 3**depth
        assert new_multiplicity[0] == 3**depth
        multiplicity = new_multiplicity

    assert scales == sorted(scales)


def test_false_class_vector_uniqueness() -> None:
    # One early n-gap versus a loop can be cancelled by n later choices of
    # the two same-class gaps t and t+1.  The total numeric gaps agree even
    # though the early digit classes differ.
    early = 5
    later_scales = (100, 1000, 10000, 100000, 1000000)
    left = early + sum(later_scales)
    right = 0 + sum(scale + 1 for scale in later_scales)
    assert left == right
    assert class_key((0, 1)) != class_key((0, 0))
    assert class_key((0, 1)) == class_key((1, 2))


def test_flat_orbit_normalization() -> None:
    for depth in range(2, 9):
        n = 3**depth
        edge_count = n * (n - 1) // 2
        for k in range(1, min(20, n // 2) + 1):
            captured_upper = k * n
            assert Fraction(captured_upper, edge_count) == Fraction(2 * k, n - 1)
            alpha_sq = Fraction(captured_upper, edge_count)
            required_k = alpha_sq * Fraction(n - 1, 2)
            assert required_k == k


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), Fraction())


def test_projective_extraction_with_error() -> None:
    atoms = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    coefficients = (Fraction(2, 5), Fraction(-1, 4), Fraction(1, 3))
    error = (Fraction(1, 20), Fraction(-1, 30), Fraction(1, 40))
    h = tuple(
        sum(coefficients[j] * atoms[j][i] for j in range(3)) + error[i]
        for i in range(3)
    )
    norm_sq = dot(h, h)
    norm = float(norm_sq) ** 0.5
    delta = float(dot(error, error)) ** 0.5
    ell1 = sum(abs(value) for value in coefficients)
    best = max(abs(dot(h, atom)) for atom in atoms)
    lower = (float(norm_sq) - norm * delta) / float(ell1)
    assert float(best) + 1e-15 >= lower


def symmetric_difference(left, right):
    return frozenset(set(left) ^ set(right))


def test_bernoulli_scope_ledger() -> None:
    empty = frozenset()
    f = frozenset({0})
    for n in range(1, 40):
        f_n = frozenset({-n})
        shifted = frozenset(index + n for index in f_n)
        assert shifted == f
        # M_f U^n M_(f_n) 1=1, the alternating moving-test form.
        assert symmetric_difference(f, shifted) == empty

    fixed_cylinders = (
        frozenset(),
        frozenset({-2}),
        frozenset({0, 1}),
        frozenset({-3, 2, 4}),
    )
    for left, right in product(fixed_cylinders, repeat=2):
        exceptional = symmetric_difference(left, right)
        hits = [n for n in range(20, 50) if frozenset({-n}) == exceptional]
        assert hits == []


def test_scope_markers() -> None:
    report = (ROOT / "one_t_interleaved_lower_frame_attack_r730.md").read_text()
    compact = " ".join(report.split())
    markers = (
        "does not close the origin bridge",
        "licensed joining-topology test algebra",
        "No convergence for an arbitrary entangled",
        "merely being nonconstant would not exclude bounded oscillation",
        "gap classes are partial matchings",
        "Choose one infinite sequence of hierarchy scales recursively",
        "does **not** claim that the entire vector of digit-gap classes is unique",
        "2K/(N_d-1)",
        "one fixed totally bounded admissible payload-parameter space",
        "No compactness or fixed dictionary is needed after (4.9)",
        "The raw coefficient `beta` supplies neither",
        "not a bad PI cluster",
        "no complete proof and no one-`T` PI counterexample",
    )
    for marker in markers:
        assert " ".join(marker.split()) in compact, marker


def main() -> None:
    test_frozen_primary()
    test_bounded_oscillation_firewall()
    test_partial_matching_classes()
    test_all_depth_multiplicity_recursion()
    test_false_class_vector_uniqueness()
    test_flat_orbit_normalization()
    test_projective_extraction_with_error()
    test_bernoulli_scope_ledger()
    test_scope_markers()
    print("R-730 independent hostile audit: ACCEPT")
    print("joining algebra, thinning, and all-depth multiplicity: PASS")
    print("flat-orbit 2K/(N-1) normalization and compactness firewalls: PASS")
    print("scope: normalized beta-to-bounded-local-arm lemma remains OPEN")


if __name__ == "__main__":
    main()

