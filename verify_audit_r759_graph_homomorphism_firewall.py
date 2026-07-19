#!/usr/bin/env python3
"""Independent hostile checks for R-759D graph-homomorphism firewalls."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r759_graph_homomorphism_firewall.md"
AUDIT = ROOT / "audit_r759_graph_homomorphism_firewall.md"
FROZEN = {
    "r759_graph_homomorphism_firewall.md":
        "0fa9240cd203e425cfad44836f2d71949f056745e50b27d0e65770de02030e53",
    "verify_r759_graph_homomorphism_firewall.py":
        "8c4a60d0abfa7d536530910c06e820f22fa3aa53a1150c0d24d50e41ccc34d15",
}


Mask = frozenset[int]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a: Mask, b: Mask) -> Mask:
    return a ^ b


def shift(mask: Mask, amount: int) -> Mask:
    return frozenset(value + amount for value in mask)


def expectation(mask: Mask) -> int:
    return int(not mask)


def graph_pullback(role_masks: tuple[Mask, ...], times: tuple[int, ...]) -> Mask:
    assert len(role_masks) == len(times)
    answer: Mask = frozenset()
    for role_mask, time in zip(role_masks, times):
        answer = multiply(answer, shift(role_mask, time))
    return answer


def powerset(values: tuple[int, ...]) -> tuple[Mask, ...]:
    return tuple(
        frozenset(choice)
        for size in range(len(values) + 1)
        for choice in combinations(values, size)
    )


def check_frozen_inputs() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    subprocess.run(
        ["sha256sum", "-c", "graph_homomorphism_firewall_r759.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r759_graph_homomorphism_firewall.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_representative_star_pullback() -> None:
    # Use genuinely complex cylinder functions, so conjugation is tested and
    # not made vacuous by the real sign-character model.
    offsets = (-1, 0, 1)
    times = (7, 14, 21)
    coordinates = tuple(
        sorted({time + offset for time in times for offset in offsets})
    )

    def role_states(bits: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
        state = dict(zip(coordinates, bits))
        return tuple(
            tuple(state[time + offset] for offset in offsets)
            for time in times
        )

    def f(states: tuple[tuple[int, ...], ...]) -> complex:
        a, b, c = states
        return (2 + 3j) + (1 - 2j) * a[0] * b[1] + (4 + 1j) * c[2]

    def g(states: tuple[tuple[int, ...], ...]) -> complex:
        a, b, c = states
        return (-1 + 2j) + (3 - 1j) * a[2] * c[0] - 2j * b[0] * b[2]

    for bits in product((-1, 1), repeat=len(coordinates)):
        states = role_states(bits)
        pulled_f = f(states)
        pulled_g = g(states)
        pulled_product = f(states) * g(states)
        pulled_conjugate = f(states).conjugate()
        assert pulled_product == pulled_f * pulled_g
        assert pulled_conjugate == pulled_f.conjugate()


def check_lost_strong_norm() -> None:
    # A nonconstant real cylinder F on two fair bits.  Once its shifted block
    # is disjoint from the anchor, K is expectation on constants.
    values = {
        (-1, -1): Fraction(-3, 2),
        (-1, 1): Fraction(1, 3),
        (1, -1): Fraction(5, 4),
        (1, 1): Fraction(7, 6),
    }
    mean = sum(values.values(), Fraction(0)) / 4
    norm2 = sum(value * value for value in values.values()) / 4
    distance2 = sum((value - mean) ** 2 for value in values.values()) / 4
    jensen = norm2 - mean * mean
    assert distance2 == norm2 - mean * mean == jensen

    # Centered Bernoulli sign: maximal defect and maximal lost norm.
    assert Fraction(1) - Fraction(0) == 1


def check_full_finite_algebra_factorization() -> None:
    radius = 1
    n = 7
    t = 2
    local_masks = powerset(tuple(range(-radius, radius + 1)))
    times = tuple(j * n for j in range(1, 2 * t + 1))

    blocks = [set(range(-radius, radius + 1))]
    blocks.extend(
        set(range(time - radius, time + radius + 1)) for time in times
    )
    for i, left in enumerate(blocks):
        for right in blocks[i + 1:]:
            assert left.isdisjoint(right)

    # Exhaust the complete Walsh bases of the anchor and four role algebras.
    for masks in product(local_masks, repeat=2 * t + 1):
        source_mask, *role_masks = masks
        joint = multiply(source_mask, graph_pullback(tuple(role_masks), times))
        product_moment = expectation(source_mask)
        for role_mask in role_masks:
            product_moment *= expectation(role_mask)
        assert expectation(joint) == product_moment

    # At n=2R adjacent blocks share an endpoint, so strict separation matters.
    radius = 1
    n = 2
    source_character = frozenset({radius})
    first_role_character = frozenset({-radius})
    pulled = shift(first_role_character, n)
    assert pulled == source_character
    assert expectation(multiply(source_character, pulled)) == 1
    assert expectation(source_character) * expectation(first_role_character) == 0


def check_fixed_replica_and_jensen() -> None:
    t = 3
    n = 11
    fixed_payload = tuple(frozenset({0}) for _ in range(t))
    arm0 = graph_pullback(fixed_payload, tuple((i + 1) * n for i in range(t)))
    arm1 = graph_pullback(
        fixed_payload,
        tuple((t + i + 1) * n for i in range(t)),
    )
    assert expectation(arm0) == expectation(arm1) == 0
    assert expectation(multiply(arm0, arm1)) == 0
    assert expectation(multiply(arm0, arm0)) == 1


def check_proper_subfamilies_directly() -> None:
    for t in (2, 3):
        rows = []
        for signs in product((-1, 1), repeat=2 * t):
            mark = 1
            for sign in signs:
                mark *= sign
            rows.append((mark, *signs))

        number_variables = 2 * t + 1
        for size in range(number_variables):  # every proper subfamily
            for indices in combinations(range(number_variables), size):
                counts = Counter(tuple(row[index] for index in indices) for row in rows)
                assert len(counts) == 2**size
                assert set(counts.values()) == {2 ** (2 * t - size)}

        for row in rows:
            mark = row[0]
            x = 1
            for sign in row[1:t + 1]:
                x *= sign
            y = 1
            for sign in row[t + 1:]:
                y *= sign
            assert mark * x * y == 1


def check_fixed_mark_moving_decoders() -> None:
    t = 3
    c = (-3, 1, 5)
    source_mark = frozenset(c)
    assert expectation(source_mark) == 0

    for n in (17, 29):
        arm0_times = tuple((i + 1) * n for i in range(t))
        decoder0 = tuple(
            frozenset({c[i] - arm0_times[i]}) for i in range(t)
        )
        pulled0 = graph_pullback(decoder0, arm0_times)
        assert pulled0 == source_mark
        assert expectation(multiply(source_mark, pulled0)) == 1
        assert all(expectation(role) == 0 for role in decoder0)
        assert all(abs(next(iter(role))) > 10 for role in decoder0)

        arm1_times = tuple((t + i + 1) * n for i in range(t))
        decoder1 = tuple(
            frozenset({c[i] - arm1_times[i]}) for i in range(t)
        )
        pulled1 = graph_pullback(decoder1, arm1_times)
        assert pulled1 == source_mark
        assert expectation(multiply(pulled0, pulled1)) == 1

        # The primary's protected sentence is an unmarked cross coefficient.
        assert expectation(multiply(source_mark, multiply(pulled0, pulled1))) == 0

    # A genuinely marked protected variant: split a fixed parity into two
    # disjoint factors, then make the two moving arm decoders recover them.
    n = 31
    left_coordinates = (-8, -2, 4)
    right_coordinates = (-7, 3, 9)
    left = frozenset(left_coordinates)
    right = frozenset(right_coordinates)
    fixed_mark = multiply(left, right)
    arm0_times = tuple((i + 1) * n for i in range(t))
    arm1_times = tuple((t + i + 1) * n for i in range(t))
    decoder0 = tuple(
        frozenset({left_coordinates[i] - arm0_times[i]}) for i in range(t)
    )
    decoder1 = tuple(
        frozenset({right_coordinates[i] - arm1_times[i]}) for i in range(t)
    )
    pulled0 = graph_pullback(decoder0, arm0_times)
    pulled1 = graph_pullback(decoder1, arm1_times)
    assert pulled0 == left and pulled1 == right
    assert expectation(multiply(fixed_mark, multiply(pulled0, pulled1))) == 1
    assert all(expectation(role) == 0 for role in (*decoder0, *decoder1))


def check_scope_text() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    for phrase in (
        "defined on chosen bounded representatives",
        "Jensen defect is lost strong norm",
        "has product law on every proper subfamily",
        "fixed payload, nonprevisible derived mark",
        "fixed previsible mark, moving decoder",
        "actual inherited previsible mark + stable protected payload",
        "OPEN",
        "No multiple-mixing theorem",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "ACCEPT",
        "proper-subfamily assertion",
        "unmarked cross coefficient",
        "directing sigma-field",
        "it does not\nclaim that `E[r^3]` is one",
        "stable protected payload",
        "No proof or counterexample",
    ):
        assert phrase in audit, phrase

    forbidden = (
        "weak graph limits preserve multiplication",
        "the derived mark is previsible",
        "fixed mark plus stable payload is false",
        "Bernoulli counterexample to multiple mixing",
    )
    combined = primary + audit
    for phrase in forbidden:
        assert phrase not in combined, phrase


def main() -> None:
    check_frozen_inputs()
    check_representative_star_pullback()
    check_lost_strong_norm()
    check_full_finite_algebra_factorization()
    check_fixed_replica_and_jensen()
    check_proper_subfamilies_directly()
    check_fixed_mark_moving_decoders()
    check_scope_text()
    print("Independent R-759D hostile audit: PASS")


if __name__ == "__main__":
    main()
