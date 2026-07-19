#!/usr/bin/env python3
"""Independent exact checks for the corrected R-756 endpoint audit."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r756_endpoint_tightness.md"
PRIMARY_CHECKER = ROOT / "verify_r756_endpoint_tightness.py"

FROZEN = {
    PRIMARY:
        "900c6679217b5f9a64e88233264ad704a56775f76d380e667dddf7abdf312696",
    PRIMARY_CHECKER:
        "7d5557e6538d71a94fd85b5012d1ed5aef59bc9c2b16e5d27952d05d02f5b2c3",
}


def tv_sup(left, right):
    """Total variation sup_A for finite probability dictionaries."""

    atoms = tuple(set(left) | set(right))
    half_l1 = sum(abs(left.get(x, 0) - right.get(x, 0))
                  for x in atoms) / 2
    # The positive-difference atoms attain the sup-event value.  On small
    # supports also exhaust every event independently.
    supremum = sum(max(left.get(atom, 0) - right.get(atom, 0), 0)
                   for atom in atoms)
    if len(atoms) <= 12:
        exhaustive = Fraction()
        for mask in range(1 << len(atoms)):
            event_difference = sum(
                left.get(atom, 0) - right.get(atom, 0)
                for index, atom in enumerate(atoms)
                if mask & (1 << index)
            )
            exhaustive = max(exhaustive, abs(event_difference))
        assert exhaustive == supremum
    assert supremum == half_l1
    return supremum


def project_prefix(law, depth):
    answer = Counter()
    for branch, mass in law.items():
        answer[branch[:depth]] += mass
    return dict(answer)


def check_frozen_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "summable prefix fusion",
        "sup_A|alpha(A)-beta(A)|",
        "2B eta",
        "c/(4B-c)",
        "finite simultaneous response plus tight prefixes",
        "prefix defects have total-variation norm one",
        "one fixed finitely branching additive binary tree",
        "capacity for the main word row",
        "No full R-730",
        "may collide with other",
        "no collision accounting",
        "finite-stage and moving-reader",
        "not a counterexample to multiple mixing",
        "Endpoint fusion / origin-sensitive CEPM or direct DER;      OPEN",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "one fixed R-730 legal tree",
        "q_d is collision-free",
        "full R-730 proper-face legality is proved",
        "Endpoint fusion / CEPM / DER;                          PROVED",
        "completed counterexample is constructed",
    )
    for marker in forbidden:
        assert marker not in text, marker


def constant_branch_law(depth, zero_weight):
    return {
        (0,) * depth: zero_weight,
        (1,) * depth: 1 - zero_weight,
    }


def check_summable_tv_fusion():
    # mu_j has an exactly summable projective defect and converges to the
    # compatible half-half law on the two legal constant branches.
    levels = range(1, 10)
    mu = {
        j: constant_branch_law(j, Fraction(1, 2) + Fraction(1, 2 ** (j + 2)))
        for j in levels
    }
    nu = {
        j: constant_branch_law(j, Fraction(1, 2))
        for j in levels
    }
    eps = {}
    for j in range(1, 9):
        eps[j] = Fraction(1, 2 ** (j + 3))
        projected = project_prefix(mu[j + 1], j)
        assert tv_sup(projected, mu[j]) == eps[j]

    for j in range(1, 9):
        tail = sum((Fraction(1, 2 ** (i + 3)) for i in range(j, 80)),
                   Fraction())
        # The omitted infinite remainder is 2^-83 and the exact infinite
        # geometric tail is used on the right.
        exact_tail = Fraction(1, 2 ** (j + 2))
        assert tail < exact_tail
        assert exact_tail - tail == Fraction(1, 2 ** 82)
        assert tv_sup(mu[j], nu[j]) == exact_tail
        if j < 9:
            assert project_prefix(nu[j + 1], j) == nu[j]

        # K_j is one on the all-zero branch and zero on the all-one branch.
        mu_mean = mu[j][(0,) * j]
        nu_mean = nu[j][(0,) * j]
        assert mu_mean >= Fraction(1, 2)
        assert nu_mean == Fraction(1, 2)

    # The Kolmogorov law is explicitly supported on two infinite legal
    # constant branches, and the positive event repeats forever on one.
    branch_law = {"all_zero": Fraction(1, 2), "all_one": Fraction(1, 2)}
    for j in levels:
        assert branch_law["all_zero"] == nu[j][(0,) * j]
        assert branch_law["all_one"] == nu[j][(1,) * j]
    assert branch_law["all_zero"] > 0

    # Exhaust the event estimate used after E X >= c/2.
    bound = Fraction(3)
    for c in (Fraction(1), Fraction(2), Fraction(5, 2)):
        lower = c / (4 * bound - c)
        for values in product(range(-3, 4), repeat=4):
            mean = Fraction(sum(values), len(values))
            if mean < c / 2:
                continue
            event_mass = Fraction(sum(Fraction(x) >= c / 4 for x in values),
                                  len(values))
            assert event_mass >= lower

    # The factor two for sup-event TV is attained by a signed bounded test.
    left = {(0,): Fraction(3, 4), (1,): Fraction(1, 4)}
    right = {(0,): Fraction(1, 4), (1,): Fraction(3, 4)}
    distance = tv_sup(left, right)
    signed_expectation_gap = abs(
        (left[(0,)] - left[(1,)]) - (right[(0,)] - right[(1,)])
    )
    assert signed_expectation_gap == 2 * distance


def truncated_geometric_law(depth):
    law = {}
    for n in range(depth):
        law[(n,) * depth] = Fraction(1, 2 ** (n + 1))
    law[(depth,) * depth] = Fraction(1, 2 ** depth)
    assert sum(law.values(), Fraction()) == 1
    return law


def geometric_prefix_limit(prefix_depth, cutoff=40):
    law = {
        (n,) * prefix_depth: Fraction(1, 2 ** (n + 1))
        for n in range(cutoff)
    }
    # Aggregate the tiny tail at a sentinel only for finite exact TV checks.
    law[(cutoff,) * prefix_depth] = Fraction(1, 2 ** cutoff)
    return law


def check_diagonal_tightness_model():
    # theta_L lives on a countable prefix alphabet (constant natural branches),
    # is uniformly tight, and responds simultaneously to all earlier parity
    # cylinders.
    for level in range(1, 14):
        theta = truncated_geometric_law(level)
        even_response = sum(mass for branch, mass in theta.items()
                            if branch[0] % 2 == 0)
        assert even_response >= Fraction(1, 2)

        for k in range(1, level + 1):
            marginal = project_prefix(theta, k)
            assert sum(marginal.values(), Fraction()) == 1

        # Uniform prefix tightness: mass outside {0,...,M-1} is <=2^-M.
        for cutoff in range(1, level + 1):
            outside = sum(mass for branch, mass in theta.items()
                          if branch[0] >= cutoff)
            assert outside == Fraction(1, 2 ** cutoff)

    # At each fixed prefix the marginals converge in TV to the geometric law.
    for prefix_depth in (1, 2, 4):
        target = geometric_prefix_limit(prefix_depth)
        for level in range(max(prefix_depth, 5), 14):
            marginal = project_prefix(truncated_geometric_law(level),
                                      prefix_depth)
            # Compare after aggregating both tails at the same sentinel.
            collapsed = Counter()
            for branch, mass in marginal.items():
                n = branch[0]
                key = ((40 if n >= 40 else n),) * prefix_depth
                collapsed[key] += mass
            assert tv_sup(dict(collapsed), target) == Fraction(1, 2 ** (level + 1))


def spike(prefix):
    return int(all(x == 0 for x in prefix[:-1]) and prefix[-1] == 1)


def check_binary_spike():
    for depth in range(1, 11):
        atom = (0,) * (depth - 1) + (1,)
        next_projection = (0,) * depth
        assert spike(atom) == 1
        assert tv_sup({atom: Fraction(1)},
                      {next_projection: Fraction(1)}) == 1

    for branch in product((0, 1), repeat=11):
        hits = sum(spike(branch[:depth]) for depth in range(1, 12))
        assert hits <= 1


def conditional_mean(states, values, labels, target):
    selected = [value for state, value, label in zip(states, values, labels)
                if label == target]
    return Fraction(sum(selected), len(selected))


def check_majority_kernel():
    for n in (3, 5, 7):
        # Same-block conditional means.
        states = tuple(product((-1, 1), repeat=n))
        labels = tuple(1 if sum(state) > 0 else -1 for state in states)
        eabs = Fraction(sum(abs(sum(state)) for state in states), len(states))
        beta = eabs / n
        for word in range(n):
            values = tuple(state[word] for state in states)
            assert conditional_mean(states, values, labels, 1) == beta
            assert conditional_mean(states, values, labels, -1) == -beta

        c_squared = eabs * eabs / n
        diagonal = beta * beta
        gamma = c_squared - diagonal
        assert gamma == c_squared * Fraction(n - 1, n)
        assert gamma > 0

        # At an independent payload block every coordinate conditional mean
        # vanishes.  Exhaust both blocks for the smaller arities.
        if n <= 5:
            double_states = tuple(product((-1, 1), repeat=2 * n))
            first_labels = tuple(
                1 if sum(state[:n]) > 0 else -1 for state in double_states
            )
            for word in range(n):
                values = tuple(state[n + word] for state in double_states)
                assert conditional_mean(double_states, values,
                                        first_labels, 1) == 0
                assert conditional_mean(double_states, values,
                                        first_labels, -1) == 0


def build_scales(r, depth):
    c_values = []
    max_p = []
    for j in range(1, depth + 1):
        c_j = 2 * (r - 1) * sum(max_p) + 1
        c_values.append(c_j)
        max_p.append(c_j + 2 ** (j - 1))
    return c_values


def word_time(word, p_values):
    return sum(digit * p for digit, p in zip(word, p_values))


def check_additive_gap_tree():
    found_auxiliary_off_spike_collision = False
    for r, max_depth in ((2, 6), (3, 4)):
        c_values = build_scales(r, max_depth)
        for depth in range(1, max_depth + 1):
            words = tuple(product(range(r), repeat=depth))
            for eps in product((0, 1), repeat=depth):
                p_values = tuple(c_values[j] + 2 ** j * eps[j]
                                 for j in range(depth))
                times = {word: word_time(word, p_values) for word in words}
                assert len(set(times.values())) == r ** depth

                actual = Counter(
                    times[right] - times[left]
                    for left in words for right in words
                )
                delta_to_gap = {}
                for delta in product(range(-(r - 1), r), repeat=depth):
                    gap = sum(delta[j] * p_values[j] for j in range(depth))
                    assert gap not in delta_to_gap.values()
                    delta_to_gap[delta] = gap
                    expected = 1
                    for value in delta:
                        expected *= r - abs(value)
                    assert actual[gap] == expected
                assert max(actual.values()) <= r ** depth

                distinguished = times[(1,) * depth]
                q_value = sum(c_values[:depth]) + 2 ** (depth - 1)
                is_spike = all(x == 0 for x in eps[:-1]) and eps[-1] == 1
                assert (distinguished == q_value) == is_spike

                colliding_words = [word for word, value in times.items()
                                   if value == q_value]
                if colliding_words and not is_spike:
                    found_auxiliary_off_spike_collision = True

    assert found_auxiliary_off_spike_collision

    # Pin the concrete collision quoted in the hostile audit.
    c_values = build_scales(2, 4)
    assert c_values == [1, 5, 19, 65]
    eps = (1, 0, 1, 1)
    p_values = tuple(c_values[j] + 2 ** j * eps[j] for j in range(4))
    q_value = sum(c_values) + 8
    assert q_value == 98
    assert word_time((1, 0, 1, 1), p_values) == q_value
    assert word_time((1, 1, 1, 1), p_values) == 103


def main():
    check_frozen_scope()
    check_summable_tv_fusion()
    check_diagonal_tightness_model()
    check_binary_spike()
    check_majority_kernel()
    check_additive_gap_tree()
    print("Independent R-756 endpoint tightness audit: PASS")
    print("summable TV, Kolmogorov support, and diagonal tightness: PASS")
    print("binary spike, majority kernel, and signed-gap tree: PASS")
    print("scope: auxiliary q collisions explicit; CEPM/DER remain OPEN")


if __name__ == "__main__":
    main()
