#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-769D reverse reduction."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r769_literal_graph_reverse_reduction_hostile.md"
PINNED = {
    "r769_literal_graph_reverse_reduction_attack.md":
        "b53fb6f3644fcedcca3f168e4e729444e64ccf9fef3f6ac5261b65d1b5ca1deb",
    "verify_r769_literal_graph_reverse_reduction_attack.py":
        "53a4a02b203b88126ece712cd7a276192a1a2e97c0ff3b022f78560b999581ed",
    "literal_graph_reverse_reduction_attack_r769.sha256":
        "3040a35a037b94eb6be77be553b5a1ac4edfc9ab01f2d1dffc698f338f2c386f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "literal_graph_reverse_reduction_attack_r769.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r769_literal_graph_reverse_reduction_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


Support = frozenset[int]
WalshVector = dict[Support, Fraction]


def translate(support: Support, amount: int) -> Support:
    return frozenset(value + amount for value in support)


def multiply_support(left: Support, right: Support) -> Support:
    return left.symmetric_difference(right)


def vector_norm_square(vector: WalshVector) -> Fraction:
    return sum((coefficient * coefficient for coefficient in vector.values()),
               Fraction(0))


def vector_inner(left: WalshVector, right: WalshVector) -> Fraction:
    return sum((coefficient * right.get(support, Fraction(0))
                for support, coefficient in left.items()), Fraction(0))


def check_unrestricted_witness_and_orbit_miss() -> None:
    # In the parity channel V maps a tensor of matched remote Walsh
    # characters to that same root character.  This gives an exact model of
    # K_d R^k h and distinguishes its modulated normalized image from a
    # co-moving orbit of a fixed Walsh color.
    L, R = 3, 17
    base_v = frozenset((0, 2))
    base_y_tests = (
        frozenset((0,)),
        frozenset((0, 2)),
        frozenset((-4, 1, 8)),
    )
    remote_vectors: list[tuple[Support, ...]] = []
    image_vectors: list[tuple[tuple[Support, Fraction], ...]] = []

    for k in (101, 211, 307, 401, 503):
        moved_v = translate(base_v, k)
        output: WalshVector = {
            multiply_support(frozenset((L,)), moved_v): Fraction(1),
            multiply_support(frozenset((R,)), moved_v): Fraction(-1),
        }
        assert frozenset() not in output  # P_0 changes nothing here.
        assert vector_norm_square(output) == 2
        assert vector_inner(output, output) == 2

        # The paired remote tensors are mutually orthogonal, so this is a
        # literal weak-null diagonal in the Walsh basis.
        remote = (moved_v,) * 4
        remote_vectors.append(remote)
        image_vectors.append(tuple(sorted(output.items(), key=lambda item: tuple(item[0]))))

        # Every tested fixed Walsh color, moved by the same k, misses the
        # modulated output.  For any fixed finite Walsh polynomial the same
        # support argument is eventually exact.
        for base_y in base_y_tests:
            moved_y: WalshVector = {translate(base_y, k): Fraction(1)}
            assert vector_inner(moved_y, output) == 0

    assert len(set(remote_vectors)) == len(remote_vectors)
    assert len(set(image_vectors)) == len(image_vectors)


def parity_conditional_character(remote_subset: frozenset[int],
                                 remote_count: int) -> str:
    if not remote_subset:
        return "constant"
    if remote_subset == frozenset(range(remote_count)):
        return "root"
    return "zero"


def check_one_time_parity_fourier_rule() -> None:
    for remote_count in range(2, 8):
        rows = tuple(itertools.product((-1, 1), repeat=remote_count))
        for subset_size in range(remote_count + 1):
            for subset_tuple in itertools.combinations(range(remote_count), subset_size):
                subset = frozenset(subset_tuple)
                expected = parity_conditional_character(subset, remote_count)
                for root_sign in (-1, 1):
                    fiber = tuple(
                        row for row in rows
                        if _product(row) == root_sign
                    )
                    conditional = Fraction(
                        sum((_product(tuple(row[index] for index in subset))
                             for row in fiber), 0),
                        len(fiber),
                    )
                    target = (Fraction(1) if expected == "constant"
                              else Fraction(root_sign) if expected == "root"
                              else Fraction(0))
                    assert conditional == target


def _product(values: tuple[int, ...]) -> int:
    result = 1
    for value in values:
        result *= value
    return result


def check_incidence_surjectivity_obstruction() -> None:
    # Structural check for all arities in the relevant range: r-1 parallel
    # remote endpoint pairs plus one distinguished edge use at most four
    # labels and hence cannot be surjective for r>=5.
    for arity in range(5, 13):
        labels = range(arity)
        pairs = tuple(itertools.combinations(labels, 2))
        all_labels = frozenset(labels)
        for common_remote in pairs:
            for root_pair in pairs:
                used = frozenset(common_remote).union(root_pair)
                assert len(used) <= 4
                assert used != all_labels

    # Exhaust the complete r=5 loopless endpoint dictionary.  Every
    # surjective row has at least two different remote endpoint pairs, so
    # the parity rule cannot retain its remote tensor.
    arity = 5
    pairs = tuple(itertools.combinations(range(arity), 2))
    all_labels = frozenset(range(arity))
    surjective_count = 0
    for edge_row in itertools.product(pairs, repeat=arity):
        used = frozenset(value for edge in edge_row for value in edge)
        if used != all_labels:
            continue
        surjective_count += 1
        remote_pairs = edge_row[1:]
        assert len(set(remote_pairs)) > 1

        # Disjoint active windows can be represented by tagged labels.
        supports = tuple(
            frozenset(((left, 0), (right, 0)))
            for left, right in remote_pairs
        )
        assert not all(support == supports[0] for support in supports[1:])
    assert surjective_count > 0


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)]
                 for index in range(len(vector)))


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def graph_pullback(functions: tuple[Vector, ...],
                   shifts: tuple[int, ...]) -> Vector:
    result = tuple(Fraction(1) for _ in functions[0])
    for function, amount in zip(functions, shifts):
        result = multiply(result, shift(function, amount))
    return result


def check_graph_multiplicativity_but_not_wot_products() -> None:
    first = (
        tuple(Fraction(x) for x in (1, -2, 3, 0, -1, 4, -3)),
        tuple(Fraction(x) for x in (-1, 5, 0, 2, -4, 3, 1)),
        tuple(Fraction(x) for x in (2, 1, -3, 4, 0, -2, 5)),
    )
    second = (
        tuple(Fraction(x) for x in (3, 0, -1, 2, 5, -4, 1)),
        tuple(Fraction(x) for x in (1, -3, 4, 0, 2, 5, -2)),
        tuple(Fraction(x) for x in (-2, 4, 1, 3, -1, 0, 5)),
    )
    for powers in ((1, 3, 5), (-4, 2, 9), (8, -7, 0)):
        tensor_product = tuple(multiply(a, b) for a, b in zip(first, second))
        assert graph_pullback(tensor_product, powers) == multiply(
            graph_pullback(first, powers), graph_pullback(second, powers),
        )

    # Walsh typewriter: fixed coefficients vanish eventually, but the
    # product of the two moving weak limits stays the constant character.
    fixed_tests = tuple(frozenset((index,)) for index in range(-5, 6))
    for moving_time in (101, 211, 307, 401):
        moving = frozenset((moving_time,))
        assert all(moving != fixed for fixed in fixed_tests)
        assert multiply_support(moving, moving) == frozenset()


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "**ACCEPTED at its stated negative scope**",
        "one essential quantifier qualification",
        "witness in the last line is allowed to depend on `K_d`",
        "G_reverse-incidence-norming",
        "remains **OPEN**",
        "valid for the physical gate only conditionally",
        "strictness of the two dictionaries in the abstract joining class",
        "actual moving remote marginal",
        "nonproduct kappa with product proper marginals",
        "permitted split-quadratic scalar does not decay",
        "same kappa nonproduct",
        "No nonproduct literal graph cluster, no counterexample, and no proof of multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker

    forbidden = (
        "g_reverse-incidence-norming is proved",
        "every nonproduct literal graph cluster has a permitted coefficient",
        "parity joining is a literal graph cluster",
        "finite-row multiplicativity gives a common packet",
        "g_pg-synchronized-root is closed",
        "multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_unrestricted_witness_and_orbit_miss()
    check_one_time_parity_fourier_rule()
    check_incidence_surjectivity_obstruction()
    check_graph_multiplicativity_but_not_wot_products()
    check_scope_text()
    print("Independent R-769D reverse-reduction hostile audit: PASS")
    print("unrestricted noncompactness equivalence: ACCEPTED")
    print("co-moving fixed-color canonical root: DECAYS")
    print("typed parity incidence annihilation for r>=5: ACCEPTED")
    print("physical same-cluster reverse incidence norming: OPEN")


if __name__ == "__main__":
    main()
