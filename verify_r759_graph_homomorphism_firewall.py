#!/usr/bin/env python3
"""Finite sign-character checks for r759_graph_homomorphism_firewall.md."""

from __future__ import annotations

from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r759_graph_homomorphism_firewall.md"


Mask = frozenset[int]


def multiply(a: Mask, b: Mask) -> Mask:
    """Product of Bernoulli sign characters is symmetric difference."""
    return a ^ b


def shift(mask: Mask, amount: int) -> Mask:
    return frozenset(coordinate + amount for coordinate in mask)


def expectation(mask: Mask) -> int:
    return int(not mask)


def graph_pullback(role_masks: tuple[Mask, ...], times: tuple[int, ...]) -> Mask:
    assert len(role_masks) == len(times)
    answer: Mask = frozenset()
    for role_mask, time in zip(role_masks, times):
        answer = multiply(answer, shift(role_mask, time))
    return answer


def powerset(values: tuple[int, ...]) -> tuple[Mask, ...]:
    answer = []
    for size in range(len(values) + 1):
        answer.extend(frozenset(choice) for choice in combinations(values, size))
    return tuple(answer)


def check_star_homomorphism(t: int, n: int) -> None:
    times = tuple((i + 1) * n for i in range(t))
    local_masks = powerset((-1, 0, 1))
    tuples = tuple(product(local_masks, repeat=t))
    for a in tuples:
        for b in tuples:
            product_by_role = tuple(multiply(a[i], b[i]) for i in range(t))
            left = graph_pullback(product_by_role, times)
            right = multiply(graph_pullback(a, times), graph_pullback(b, times))
            assert left == right


def check_fixed_finite_algebra_factorization(t: int, n: int, radius: int) -> None:
    assert n > 2 * radius
    source_interval = set(range(-radius, radius + 1))
    intervals = [
        set(range((j + 1) * n - radius, (j + 1) * n + radius + 1))
        for j in range(2 * t)
    ]
    all_intervals = [source_interval, *intervals]
    for i in range(len(all_intervals)):
        for j in range(i + 1, len(all_intervals)):
            assert all_intervals[i].isdisjoint(all_intervals[j])

    # On disjoint coordinate blocks, a joint sign-character moment is one
    # iff every individual character is constant.
    small_catalogue = (
        frozenset(),
        frozenset({-radius}),
        frozenset({0}),
        frozenset({radius}),
        frozenset({-radius, 0}),
    )
    times = tuple((j + 1) * n for j in range(2 * t))
    for source_mask in small_catalogue:
        for role_masks in product(small_catalogue, repeat=2 * t):
            pulled = graph_pullback(role_masks, times)
            joint = multiply(source_mask, pulled)
            expected_product = expectation(source_mask)
            for role_mask in role_masks:
                expected_product *= expectation(role_mask)
            assert expectation(joint) == expected_product


def check_jensen_and_fixed_replica(t: int, n: int) -> None:
    # A centered sign has h^2=1.  Q is expectation on constants.
    h = frozenset({0})
    h_squared = multiply(h, h)
    q_h = expectation(h)
    q_h_squared = q_h * q_h
    q_h2 = expectation(h_squared)
    assert q_h == 0
    assert q_h2 - q_h_squared == 1

    fixed_payload = tuple(frozenset({0}) for _ in range(t))
    arm0_times = tuple((i + 1) * n for i in range(t))
    arm1_times = tuple((t + i + 1) * n for i in range(t))
    x = graph_pullback(fixed_payload, arm0_times)
    y = graph_pullback(fixed_payload, arm1_times)
    assert expectation(x) == expectation(y) == 0
    assert expectation(multiply(x, y)) == 0  # separated replicas: (QF)^2
    assert expectation(multiply(x, x)) == 1  # same-map diagonal: Q(F^2)


def check_fixed_payload_moving_mark(t: int, n: int) -> None:
    role_signs = tuple(frozenset({(j + 1) * n}) for j in range(2 * t))
    x: Mask = frozenset()
    for role_sign in role_signs[:t]:
        x = multiply(x, role_sign)
    y: Mask = frozenset()
    for role_sign in role_signs[t:]:
        y = multiply(y, role_sign)
    mark = multiply(x, y)
    assert expectation(mark) == 0
    assert expectation(multiply(multiply(mark, x), y)) == 1

    # The only character relation among mark and all role signs uses every
    # one of them; hence every proper subfamily is product.
    variables = (mark, *role_signs)
    full_subset = (1 << len(variables)) - 1
    for subset in range(1, 1 << len(variables)):
        relation: Mask = frozenset()
        for j, variable in enumerate(variables):
            if subset & (1 << j):
                relation = multiply(relation, variable)
        if subset == full_subset:
            assert not relation
        else:
            assert relation

    # The canonical source is trivial, so a constant source mark has zero
    # response to the centered arm product, while the derived mark has one.
    assert expectation(multiply(x, y)) == 0


def check_fixed_mark_moving_decoder(t: int, n: int) -> None:
    c = tuple(range(t))
    source_mark: Mask = frozenset(c)
    assert expectation(source_mark) == 0

    arm0_times = tuple((i + 1) * n for i in range(t))
    decoder0 = tuple(frozenset({c[i] - arm0_times[i]}) for i in range(t))
    pulled0 = graph_pullback(decoder0, arm0_times)
    assert pulled0 == source_mark
    assert expectation(multiply(source_mark, pulled0)) == 1

    # Each moving target role is centered under the product arm law, so K
    # kills the full decoder even though its finite graph pullback is r.
    assert all(expectation(role_decoder) == 0 for role_decoder in decoder0)

    arm1_times = tuple((t + i + 1) * n for i in range(t))
    decoder1 = tuple(frozenset({c[i] - arm1_times[i]}) for i in range(t))
    pulled1 = graph_pullback(decoder1, arm1_times)
    assert pulled1 == source_mark
    assert expectation(multiply(pulled0, pulled1)) == 1

    # The decoders escape any fixed radius smaller than n-t.
    assert any(abs(next(iter(role_decoder))) >= n - t for role_decoder in decoder0)
    assert any(abs(next(iter(role_decoder))) >= n - t for role_decoder in decoder1)


def check_text_guards() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "star-homomorphism",
        "Jensen defect is lost strong norm",
        "same-map diagonal",
        "Literal Bernoulli graph rows",
        "eventually **exactly**",
        "fixed payload, nonprevisible derived mark",
        "fixed previsible mark, moving decoder",
        "all fixed finite algebra identities",
        "actual inherited previsible mark + stable protected payload",
        "OPEN",
        "No multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "finite graph multiplicativity proves G_match-plane",
        "weak limits preserve multiplication",
        "the derived mark is previsible",
        "the moving decoder belongs to the fixed protected catalogue",
        "Bernoulli is a counterexample",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_star_homomorphism(t=3, n=11)
    check_fixed_finite_algebra_factorization(t=3, n=7, radius=2)
    check_jensen_and_fixed_replica(t=3, n=13)
    check_fixed_payload_moving_mark(t=3, n=17)
    check_fixed_mark_moving_decoder(t=3, n=19)
    check_text_guards()
    print("r759 graph-homomorphism firewall checks: PASS")


if __name__ == "__main__":
    main()
