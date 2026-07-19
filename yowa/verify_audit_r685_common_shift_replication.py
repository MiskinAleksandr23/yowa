#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-685.

The script checks finite probability tables and integer address geometry.
Qualitative twofold mixing itself is used only in the accompanying proof.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from math import exp
from pathlib import Path


def tv(first, second):
    keys = set(first) | set(second)
    return sum(abs(first.get(key, F(0)) - second.get(key, F(0)))
               for key in keys) / 2


def tensor(first, second):
    answer = {}
    for x, px in first.items():
        xx = x if isinstance(x, tuple) else (x,)
        for y, py in second.items():
            yy = y if isinstance(y, tuple) else (y,)
            answer[xx + yy] = answer.get(xx + yy, F(0)) + px * py
    assert sum(answer.values(), F(0)) == 1
    return answer


def power(law, copies):
    answer = {(): F(1)}
    for _ in range(copies):
        answer = tensor(answer, law)
    return answer


def extend_binary(law, p, errors):
    """Extend a prefix table while preserving its exact prefix marginal."""
    answer = {}
    for prefix, mass in law.items():
        error = errors[prefix]
        assert -mass * p <= error <= mass * (1 - p)
        answer[prefix + (1,)] = mass * p + error
        answer[prefix + (0,)] = mass * (1 - p) - error
    assert sum(answer.values(), F(0)) == 1
    assert all(mass >= 0 for mass in answer.values())
    return answer


def check_finite_table_tv_induction():
    p = F(2, 5)
    nu = {(0,): 1 - p, (1,): p}
    law = nu.copy()
    product_law = nu.copy()
    accumulated = F(0)

    for stage in range(2, 7):
        errors = {}
        for prefix, mass in law.items():
            sign = -1 if (sum(prefix) + stage) % 2 else 1
            errors[prefix] = sign * mass / F(80 + 7 * stage)
        new_law = extend_binary(law, p, errors)

        # Half the l1 error has two equal contributions for each prefix.
        local_tv = sum(abs(error) for error in errors.values())
        actual_local_tv = tv(new_law, tensor(law, nu))
        assert actual_local_tv == local_tv

        new_product = tensor(product_law, nu)
        # Tensoring a signed difference with a probability preserves l1.
        assert tv(tensor(law, nu), new_product) == tv(law, product_law)
        assert tv(new_law, new_product) <= tv(law, product_law) + local_tv
        accumulated += local_tv
        assert tv(new_law, new_product) <= accumulated
        law, product_law = new_law, new_product

    return tv(law, product_law), accumulated


def choose_arithmetic_shifts(k, spacing, forbidden, thresholds):
    """Finite arithmetic surrogate for the non-arithmetic mixing thresholds."""
    shifts = [0]
    for stage in range(1, k):
        candidate = max(shifts[-1] + spacing + 1, thresholds[stage])
        while any(
            abs(candidate - old) <= spacing
            or candidate - old in forbidden
            or old - candidate in forbidden
            for old in shifts
        ):
            candidate += 1
        shifts.append(candidate)
    return tuple(shifts)


def check_spacing_and_two_sided_forbidden_differences():
    forbidden = {-37, -19, -11, 14, 28, 43}
    shifts = choose_arithmetic_shifts(
        8, spacing=10, forbidden=forbidden,
        thresholds=(0, 11, 27, 42, 61, 79, 102, 131),
    )
    assert shifts[0] == 0
    assert all(shifts[i] < shifts[i + 1] for i in range(len(shifts) - 1))
    for i, j in combinations(range(len(shifts)), 2):
        difference = shifts[j] - shifts[i]
        assert abs(difference) > 10
        assert difference not in forbidden
        assert -difference not in forbidden
    return shifts


def dot_mod_two(x, y):
    return sum(a * b for a, b in zip(x, y)) % 2


def check_pairwise_independence_has_only_polynomial_tail():
    results = []
    for dimension in (2, 3, 4, 5):
        vectors = tuple(v for v in product((0, 1), repeat=dimension)
                        if any(v))
        states = tuple(product((0, 1), repeat=dimension))
        k = len(vectors)
        law = {}
        for state in states:
            signs = tuple(1 if dot_mod_two(state, v) == 0 else -1
                          for v in vectors)
            law[signs] = law.get(signs, F(0)) + F(1, len(states))

        for index in range(k):
            assert sum(mass * word[index] for word, mass in law.items()) == 0
        for i, j in combinations(range(k), 2):
            table = {
                (x, y): sum(mass for word, mass in law.items()
                            if word[i] == x and word[j] == y)
                for x, y in product((-1, 1), repeat=2)
            }
            assert set(table.values()) == {F(1, 4)}

        average = lambda word: sum(word, 0) / F(k)
        average_law = {}
        for word, mass in law.items():
            value = average(word)
            average_law[value] = average_law.get(value, F(0)) + mass
        assert average_law == {F(1): F(1, k + 1),
                               F(-1, k): F(k, k + 1)}
        variance = sum(mass * value * value
                       for value, mass in average_law.items())
        assert variance == F(1, k)
        tail = sum(mass for value, mass in average_law.items()
                   if value > F(1, 2))
        assert tail == F(1, k + 1)
        results.append((k, tail))

    # At K=31 the polynomial tail is already much larger than the
    # independent-sign Hoeffding bound for the same one-sided threshold.
    k, tail = results[-1]
    assert float(tail) > 2 * exp(-2 * k * (F(1, 2) ** 2))
    return tuple(results)


def check_tv_event_transfer_is_sharp():
    one = {(0,): F(1, 2), (1,): F(1, 2)}
    iid = power(one, 4)
    perturbed = iid.copy()
    epsilon = F(1, 64)
    outside, inside = (0, 0, 0, 0), (1, 1, 1, 1)
    perturbed[outside] -= epsilon
    perturbed[inside] += epsilon
    assert tv(iid, perturbed) == epsilon
    event = lambda word: sum(word) >= 3
    iid_probability = sum(mass for word, mass in iid.items() if event(word))
    new_probability = sum(mass for word, mass in perturbed.items() if event(word))
    assert new_probability - iid_probability == epsilon


def group_law(group, roots, a):
    if len(group) == 1:
        return {(x,): F(1, 2) for x in (-1, 1)}
    assert len(group) == 2
    gap = abs(roots[group[1]] - roots[group[0]])
    return {
        (x, y): F(1, 4) * (1 + a ** gap * x * y)
        for x, y in product((-1, 1), repeat=2)
    }


def role_ordered_tensor_law(groups, roots, a):
    """Tensor independent group laws, then put coordinates in role order."""
    grouped = {(): F(1)}
    role_sequence = ()
    for group in groups:
        grouped = tensor(grouped, group_law(group, roots, a))
        role_sequence += tuple(group)
    answer = {}
    for word, mass in grouped.items():
        by_role = [None] * len(roots)
        for value, role in zip(word, role_sequence):
            by_role[role] = value
        key = tuple(by_role)
        answer[key] = answer.get(key, F(0)) + mass
    assert sum(answer.values(), F(0)) == 1
    return answer


def brute_radius(centers, local_radius):
    full_offsets = tuple(center + u for center in centers
                         for u in range(-local_radius, local_radius + 1))
    low, high = min(full_offsets), max(full_offsets)
    value = min(max(abs(offset - c) for offset in full_offsets)
                for c in range(low - 3, high + 4))
    return value


def audit_one_redirection(roots, groups, q_values, local_radius):
    assert sorted(role for group in groups for role in group) == \
        list(range(len(roots)))
    radii = []
    for group in groups:
        representative = group[0]
        differences = {role: roots[role] - roots[representative]
                       for role in group}
        for role in group:
            for q in q_values:
                for u in range(-local_radius, local_radius + 1):
                    original_address = roots[role] + q + u
                    graph_address = roots[representative] + \
                        differences[role] + q + u
                    assert graph_address == original_address

        centers = tuple(q + differences[role]
                        for q in q_values for role in group)
        diameter = max(centers) - min(centers)
        expected_diameter = max(q_values) - min(q_values)
        if len(group) == 2:
            expected_diameter += abs(roots[group[1]] - roots[group[0]])
        assert diameter == expected_diameter
        expected_radius = local_radius + (diameter + 1) // 2
        assert brute_radius(centers, local_radius) == expected_radius
        radii.append(expected_radius)
    return tuple(radii)


def check_signed_r3_r4_redirection_tv_and_radius():
    cases = (
        # Representatives deliberately make the pair difference negative.
        ((-91, 17, 204), ((2, 0), (1,)), (-23, 0, 50), 2),
        # One negative and one positive directed pair gap.
        ((-311, -7, 52, 419), ((3, 0), (1, 2)),
         (-40, -3, 0, 28), 3),
    )
    outputs = []
    a = F(1, 2)
    for roots, groups, q_values, local_radius in cases:
        radii = audit_one_redirection(roots, groups, q_values, local_radius)
        actual = role_ordered_tensor_law(groups, roots, a)
        independent = {
            word: F(1, 2 ** len(roots))
            for word in product((-1, 1), repeat=len(roots))
        }
        group_errors = [
            F(0) if len(group) == 1 else
            a ** abs(roots[group[1]] - roots[group[0]]) / 2
            for group in groups
        ]
        observed_tv = tv(actual, independent)
        assert observed_tv <= sum(group_errors, F(0))

        # A deterministic classifier cannot increase total variation.
        parity_event = lambda word: __import__("math").prod(word) == 1
        actual_event = sum(mass for word, mass in actual.items()
                           if parity_event(word))
        independent_event = sum(mass for word, mass in independent.items()
                                if parity_event(word))
        assert abs(actual_event - independent_event) <= observed_tv
        outputs.append((radii, observed_tv, tuple(group_errors)))
    return tuple(outputs)


def check_radius_parity_and_gap_sign():
    cases = (
        ((-9, 0, 6), -14, 4),   # diameter 29: odd midpoint
        ((-10, 0, 6), 14, 1),   # diameter 30: integral midpoint
        ((-17, 5, 22), -31, 0),
        ((0,), -9, 3),
        ((0,), 10, 3),
    )
    values = []
    for q_values, gap, radius in cases:
        centers = tuple(q + d for q in q_values for d in (0, gap))
        diameter = max(q_values) - min(q_values) + abs(gap)
        assert max(centers) - min(centers) == diameter
        expected = radius + (diameter + 1) // 2
        assert brute_radius(centers, radius) == expected
        values.append(expected)

        reflected_centers = tuple(-center for center in centers)
        assert brute_radius(reflected_centers, radius) == expected
    return tuple(values)


def check_report_scope_markers():
    source = Path(__file__).with_name(
        "common_shift_replication_r685.md").read_text()
    audit = Path(__file__).with_name(
        "audit_r685_common_shift_replication.md").read_text()
    source_markers = (
        "sparse iid extraction after freezing the row",
        "Legal triangular order",
        "pairing into `ceil(r/2)` moving streams",
        "Exact radius, including finite replicas",
        "moving carrier",
        "UNSUPPORTED:",
    )
    audit_markers = (
        "Exact finite-table extraction",
        "Pairwise independence does not imply",
        "Exact load-two graph redirection",
        "Optimal integer radius",
        "Combining pairing with finite replicas",
        "exact frontier",
    )
    assert all(marker in source for marker in source_markers)
    assert all(marker in audit for marker in audit_markers)


def main():
    table_tv, table_budget = check_finite_table_tv_induction()
    shifts = check_spacing_and_two_sided_forbidden_differences()
    tails = check_pairwise_independence_has_only_polynomial_tail()
    check_tv_event_transfer_is_sharp()
    redirections = check_signed_r3_r4_redirection_tv_and_radius()
    parity_radii = check_radius_parity_and_gap_sign()
    check_report_scope_markers()
    print("R-685 independent hostile audit checks: PASS")
    print(f"finite-table TV ledger: {table_tv} <= {table_budget}")
    print(f"two-sided-forbidden shifts: {shifts}")
    print(f"pairwise-independent tails (K,tail): {tails}")
    print(f"signed r=3,4 redirection radii: "
          f"{tuple(item[0] for item in redirections)}")
    print("paired-stream tensor TV bounds: verified")
    print(f"parity/sign radius cases: {parity_radii}")


if __name__ == "__main__":
    main()
