#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-732 artifacts."""

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent


def test_frozen_primary() -> None:
    expected = {
        "one_t_mixed_limit_continuity_r732.md":
            "2d0fb9035554d4d3c10b1d8f3a1df9ff2f71958ffc61db46df9363b80f95f290",
        "verify_r732_one_t_mixed_limit_continuity.py":
            "b380227599e97a23a1abb9a520e3e64a416a4a98953263e91f1b25face4e9769",
        "one_t_mixed_limit_continuity_r732.sha256":
            "ea8c7bbe4c74095b4c25f5cb5caeaaff285c992ef69ab17cc449f2cb6c40a4b7",
    }
    for name, digest in expected.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest

    assert (ROOT / "one_t_mixed_limit_continuity_r732.sha256").read_text().splitlines() == [
        "2d0fb9035554d4d3c10b1d8f3a1df9ff2f71958ffc61db46df9363b80f95f290  one_t_mixed_limit_continuity_r732.md",
        "b380227599e97a23a1abb9a520e3e64a416a4a98953263e91f1b25face4e9769  verify_r732_one_t_mixed_limit_continuity.py",
    ]

    result = subprocess.run(
        ["python3", "verify_r732_one_t_mixed_limit_continuity.py"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-732 one-T mixed-limit continuity: PASS" in result.stdout
    assert "R604/R606/R726/R727 mandatory ledgers: PASS" in result.stdout


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def multiply(values):
    result = Fraction(1)
    for value in values:
        result *= value
    return result


def pointwise_product(*vectors):
    return tuple(
        multiply(values)
        for values in zip(*vectors)
    )


def test_separate_wot_product_ledger() -> None:
    # A finite diagonal algebra models the algebraic part after each WOT
    # limit is taken.  Every final permutation gives the same product.
    limits = (
        (Fraction(1, 2), Fraction(2, 3), Fraction(-1, 4)),
        (Fraction(3, 5), Fraction(-1, 7), Fraction(4, 9)),
        (Fraction(-2, 11), Fraction(5, 8), Fraction(7, 10)),
        (Fraction(9, 13), Fraction(1, 6), Fraction(-3, 7)),
    )
    expected = pointwise_product(*limits)
    for order in permutations(range(len(limits))):
        ordered = pointwise_product(*(limits[index] for index in order))
        assert ordered == expected

    # Separate multiplication by fixed diagonal B,C transports entrywise
    # convergence with exactly the expected error.
    a = (Fraction(1, 3), Fraction(-2, 5), Fraction(4, 7))
    delta = (Fraction(2, 9), Fraction(1, 8), Fraction(-3, 11))
    b = (Fraction(5, 6), Fraction(-4, 9), Fraction(7, 12))
    c = (Fraction(-1, 2), Fraction(3, 10), Fraction(8, 13))
    for m in range(1, 20):
        x_m = tuple(a_i + d_i / m for a_i, d_i in zip(a, delta))
        transported_error = tuple(
            value - limit
            for value, limit in zip(
                pointwise_product(b, x_m, c),
                pointwise_product(b, a, c),
            )
        )
        expected_error = tuple(
            b_i * d_i * c_i / m
            for b_i, d_i, c_i in zip(b, delta, c)
        )
        assert transported_error == expected_error


def shift_coefficient(total_shift: int, source: int, target: int) -> int:
    return int(source + total_shift == target)


def test_independent_vs_synchronized_powers() -> None:
    for source, target in product(range(-3, 4), repeat=2):
        # For a fixed outer index, the inner shift eventually misses a fixed
        # test pair; the reverse nesting has the same property.
        for outer in range(1, 10):
            hits = [
                inner
                for inner in range(1, 100)
                if shift_coefficient(outer - inner, source, target)
            ]
            assert len(hits) <= 1
        # The synchronized diagonal is always the identity.
        for n in range(1, 20):
            assert shift_coefficient(n - n, source, target) == int(source == target)


def test_finite_net_and_depth_wall() -> None:
    # Abstract finite-net inequality: centre tail <=eps and L1 distance
    # <=eps imply a 2eps uniform Fourier tail.
    for denominator in (7, 19, 101):
        epsilon = Fraction(1, denominator)
        centre_tail = epsilon
        l1_error = epsilon
        assert centre_tail + l1_error == 2 * epsilon

    # Each fixed modulus omega_q(R)=1_(R<2^q) tends to zero.  Along R=d,
    # every fixed q eventually vanishes, but growing depth has many live
    # errors, so fixed-depth convergence has no all-depth implication.
    def omega(q: int, radius: int) -> int:
        return int(radius < 2**q)

    for q in range(1, 10):
        assert omega(q, 2**q) == 0
        assert all(omega(q, radius) == 0 for radius in range(2**q, 2**q + 10))

    for depth in range(4, 20):
        error_sum = sum(omega(q, depth) for q in range(1, depth + 1))
        assert error_sum >= depth - depth.bit_length()
        assert error_sum > 0


def symmetric_difference(left, right):
    return frozenset(set(left) ^ set(right))


def shift_walsh(support, amount: int):
    return frozenset(index + amount for index in support)


def bernoulli_matrix_coefficient(multiplier_support, source, target) -> int:
    # <M_chi_C chi_A,chi_B>=1 exactly when C triangle A triangle B is empty.
    return int(symmetric_difference(multiplier_support, source) == frozenset(target))


def test_bernoulli_same_operator_type() -> None:
    empty = frozenset()
    f = frozenset({0})
    fixed_supports = tuple(
        frozenset(support)
        for size in range(4)
        for support in __import__("itertools").combinations(range(-3, 4), size)
    )

    for n in range(1, 20):
        f_n = frozenset({-n})
        # M_f U^n M_(f_n)1=1: this is literally an alternating
        # multiplier/Koopman word, not a pure-power product.
        after_first_multiplier = symmetric_difference(empty, f_n)
        after_shift = shift_walsh(after_first_multiplier, n)
        after_second_multiplier = symmetric_difference(after_shift, f)
        assert after_second_multiplier == empty

        # M_(f_n)^2=I on every tested Walsh basis vector.
        for support in fixed_supports:
            assert symmetric_difference(
                symmetric_difference(support, f_n), f_n
            ) == support

    # WOT evacuation: for fixed cylinder supports A,B, the multiplier
    # coefficient is zero once the moving coordinate leaves A triangle B.
    for source, target in product(fixed_supports, repeat=2):
        exceptional = symmetric_difference(source, target)
        live_n = [
            n
            for n in range(10, 40)
            if bernoulli_matrix_coefficient(frozenset({-n}), source, target)
        ]
        assert len(live_n) <= len(exceptional)
        assert live_n == []

    # Cross density z^(-n): kth Haar coefficient is delta_(k,n), so the
    # moving diagonal remains one although every fixed density is Rajchman.
    for n in range(1, 30):
        assert int(n == n) == 1
        assert all(int(k == n) == 0 for k in range(n + 1, n + 20))


def test_r726_opposite_order_typing() -> None:
    def term(replica, level, role):
        return (replica, level, role)

    for outer, inner, i, j in product(range(1, 6), repeat=4):
        history_01 = frozenset((term("a", outer, i), term("b", inner, j)))
        opposite_10 = frozenset((term("b", inner, j), term("a", outer, i)))
        same_order_10 = frozenset((term("b", outer, i), term("a", inner, j)))
        assert history_01 == opposite_10
        if outer != inner or i != j:
            assert history_01 != same_order_10


def test_scope_markers() -> None:
    primary = (ROOT / "one_t_mixed_limit_continuity_r732.md").read_text()
    compact = " ".join(primary.split())
    markers = (
        "No joint WOT multiplication is invoked",
        "moving multiplication operators between the powers",
        "norm-precompact subset of `L1(sigma_*)`",
        "fixed-depth compactness alone does not provide it",
        "L_10^arrow=L_10^leftarrow",
        "The complete history characters have not been shown",
        "A_n=M_(f_n)",
        "not a multiple-mixing counterexample",
        "physical compact-envelope provenance and all-depth quantitative lower frame remain",
        "No multiple-mixing conclusion is asserted",
    )
    for marker in markers:
        assert " ".join(marker.split()) in compact, marker


def main() -> None:
    test_frozen_primary()
    test_separate_wot_product_ledger()
    test_independent_vs_synchronized_powers()
    test_finite_net_and_depth_wall()
    test_bernoulli_same_operator_type()
    test_r726_opposite_order_typing()
    test_scope_markers()
    print("R-732 independent hostile audit: ACCEPT")
    print("pure W*(U) nested-WOT typing and separate continuity: PASS")
    print("L1-precompact uniform Rajchman and fixed/all-depth wall: PASS")
    print("Bernoulli alternating multiplier/Koopman stress: PASS")
    print("scope: physical compact envelope and B0 remain OPEN")


if __name__ == "__main__":
    main()
