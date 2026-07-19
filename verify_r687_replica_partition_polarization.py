#!/usr/bin/env python3
"""Exact checks for replica_partition_polarization_r687.md.

The script uses exact rational arithmetic.  It checks the partition-lattice
V/U identities and the explicit r=3,4 tables, pure-top recombination,
signed diagonal projection, adaptive proper-stop laws, a ternary additive
quasigroup, scalar addresses/radii, and both literal one-shape compilers.
Qualitative mixing and limiting arguments are proved in the report.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


F = Fraction
SIGNS = (-1, 1)


def prod_values(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def falling(k, b):
    return prod_values(range(k - b + 1, k + 1)) if b else 1


def partitions(n):
    """All set partitions of range(n), canonically ordered."""
    result = [()]
    for item in range(n):
        new = []
        for pi in result:
            new.append(pi + ((item,),))
            for index in range(len(pi)):
                blocks = list(pi)
                blocks[index] = blocks[index] + (item,)
                new.append(tuple(blocks))
        result = new
    # The recursion preserves increasing block minima and has no duplicates.
    assert len(result) == len(set(result))
    return tuple(result)


def refines(pi, sigma):
    sigma_sets = tuple(set(block) for block in sigma)
    return all(any(set(block) <= target for target in sigma_sets) for block in pi)


def mobius(pi, sigma):
    if not refines(pi, sigma):
        return 0
    value = 1
    pi_sets = tuple(set(block) for block in pi)
    for target in map(set, sigma):
        count = sum(block <= target for block in pi_sets)
        value *= (-1) ** (count - 1)
        value *= prod_values(range(1, count))
    return value


def kernel(alpha):
    fibers = {}
    for role, label in enumerate(alpha):
        fibers.setdefault(label, []).append(role)
    return tuple(sorted((tuple(block) for block in fibers.values()), key=lambda b: b[0]))


def mask_of(block):
    return sum(1 << index for index in block)


def general_fourier_law(r):
    """A positive sign law whose every nonempty moment is nontrivial."""
    theta = {0: F(1)}
    for mask in range(1, 1 << r):
        numerator = ((7 * mask) % 11) - 5
        theta[mask] = F(numerator, 200)
    assert sum(abs(theta[mask]) for mask in range(1, 1 << r)) < 1
    law = {}
    for word in product(SIGNS, repeat=r):
        density = F(0)
        for mask, coefficient in theta.items():
            density += coefficient * prod_values(
                word[i] for i in range(r) if mask & (1 << i)
            )
        law[word] = density / (2**r)
    assert all(mass > 0 for mass in law.values())
    assert sum(law.values(), F(0)) == 1
    for mask in range(1 << r):
        moment = sum(
            mass
            * prod_values(word[i] for i in range(r) if mask & (1 << i))
            for word, mass in law.items()
        )
        assert moment == theta[mask]
    return law, theta


def grouped_v_expectation(pi, k, moments):
    total = F(0)
    for sigma in partitions(max(max(block) for block in pi) + 1):
        if refines(pi, sigma):
            total += falling(k, len(sigma)) * prod_values(
                moments[mask_of(block)] for block in sigma
            )
    return total / (k ** len(pi))


def assignment_v_expectation(pi, k, moments):
    total = F(0)
    blocks = tuple(pi)
    for labels in product(range(k), repeat=len(blocks)):
        alpha = [None] * sum(len(block) for block in blocks)
        for block, label in zip(blocks, labels):
            for role in block:
                alpha[role] = label
        total += prod_values(moments[mask_of(block)] for block in kernel(alpha))
    return total / (k ** len(pi))


def explicit_v_table(pi, k, c):
    r = sum(map(len, pi))
    blocks = tuple(pi)
    full = c[(1 << r) - 1]
    if len(blocks) == 1:
        return full
    if r == 3:
        if len(blocks) == 2:
            pair = next(block for block in blocks if len(block) == 2)
            single = next(block for block in blocks if len(block) == 1)
            return (
                falling(k, 2) * c[mask_of(pair)] * c[mask_of(single)] + k * full
            ) / k**2
        pair_sum = sum(
            c[mask_of(pair)] * c[mask_of(tuple(i for i in range(3) if i not in pair))]
            for pair in combinations(range(3), 2)
        )
        singles = prod_values(c[1 << i] for i in range(3))
        return (falling(k, 3) * singles + falling(k, 2) * pair_sum + k * full) / k**3
    assert r == 4
    sizes = sorted(map(len, blocks), reverse=True)
    if sizes in ([3, 1], [2, 2]):
        return (falling(k, 2) * prod_values(c[mask_of(b)] for b in blocks) + k * full) / k**2
    if sizes == [2, 1, 1]:
        pair = next(block for block in blocks if len(block) == 2)
        singles = [block for block in blocks if len(block) == 1]
        three_terms = []
        for left, right in combinations(range(3), 2):
            merged = tuple(sorted(blocks[left] + blocks[right]))
            untouched = blocks[3 - left - right]
            three_terms.append(c[mask_of(merged)] * c[mask_of(untouched)])
        return (
            falling(k, 3) * c[mask_of(pair)] * prod_values(c[mask_of(b)] for b in singles)
            + falling(k, 2) * sum(three_terms)
            + k * full
        ) / k**3
    assert sizes == [1, 1, 1, 1]
    singles = prod_values(c[1 << i] for i in range(4))
    two_one_one = sum(
        c[mask_of(pair)]
        * prod_values(c[1 << i] for i in range(4) if i not in pair)
        for pair in combinations(range(4), 2)
    )
    two_two = sum(
        c[mask_of(pair)]
        * c[mask_of(tuple(i for i in range(4) if i not in pair))]
        for pair in ((0, 1), (0, 2), (0, 3))
    )
    three_one = sum(
        c[mask_of(triple)]
        * c[mask_of(tuple(i for i in range(4) if i not in triple))]
        for triple in combinations(range(4), 3)
    )
    return (
        falling(k, 4) * singles
        + falling(k, 3) * two_one_one
        + falling(k, 2) * (two_two + three_one)
        + k * full
    ) / k**4


def pointwise_monomial(alpha, x):
    return prod_values(x[role][label] for role, label in enumerate(alpha))


def pointwise_f(pi, x, k):
    return prod_values(
        sum(prod_values(x[i][a] for i in block) for a in range(k)) / F(k)
        for block in pi
    )


def pointwise_g(pi, x, k):
    terms = [
        pointwise_monomial(alpha, x)
        for alpha in product(range(k), repeat=len(x))
        if kernel(alpha) == pi
    ]
    assert len(terms) == falling(k, len(pi))
    return sum(terms, F(0)) / falling(k, len(pi))


def check_partition_tables_and_mobius():
    bell = {3: 5, 4: 15}
    for r, k in ((3, 4), (4, 5)):
        _, moments = general_fourier_law(r)
        pis = partitions(r)
        assert len(pis) == bell[r]
        for pi in pis:
            grouped = grouped_v_expectation(pi, k, moments)
            assigned = assignment_v_expectation(pi, k, moments)
            explicit = explicit_v_table(pi, k, moments)
            assert grouped == assigned == explicit

        # A nonprobabilistic pointwise audit of zeta/Mobius inversion.
        x = tuple(
            tuple(F((role + 2) * (a + 3) - 7, 5) for a in range(k))
            for role in range(r)
        )
        a_values = {pi: k ** len(pi) * pointwise_f(pi, x, k) for pi in pis}
        b_values = {pi: falling(k, len(pi)) * pointwise_g(pi, x, k) for pi in pis}
        for pi in pis:
            assert a_values[pi] == sum(
                b_values[sigma] for sigma in pis if refines(pi, sigma)
            )
            assert b_values[pi] == sum(
                mobius(pi, sigma) * a_values[sigma]
                for sigma in pis
                if refines(pi, sigma)
            )

        # Pure top V/U response and the exact cumulant estimator.
        rho = F(3, 7) if r == 3 else F(-2, 5)
        pure = {mask: F(0) for mask in range(1 << r)}
        pure[0] = 1
        pure[(1 << r) - 1] = rho
        cumulant = F(0)
        estimator_mean = F(0)
        for pi in pis:
            ef = grouped_v_expectation(pi, k, pure)
            expected = rho / (k ** (len(pi) - 1))
            assert ef == expected
            eg = prod_values(pure[mask_of(block)] for block in pi)
            assert eg == (rho if len(pi) == 1 else 0)
            coefficient = (-1) ** (len(pi) - 1) * prod_values(range(1, len(pi)))
            term = coefficient * prod_values(pure[mask_of(block)] for block in pi)
            cumulant += term
            estimator_mean += coefficient * eg
        assert cumulant == estimator_mean == rho


def soft_parity_law(r, rho):
    rho = F(rho)
    law = {}
    for word in product(SIGNS, repeat=r):
        law[word] = F(1, 2**r) * (1 + rho * prod_values(word))
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values(), F(0)) == 1
    return law


def tensor_law(one, k):
    answer = {}
    for rows in product(tuple(one), repeat=k):
        answer[rows] = prod_values(one[row] for row in rows)
    return answer


def expectation(law, statistic):
    return sum((mass * statistic(value) for value, mass in law.items()), F(0))


def marginal(law, roles):
    answer = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in roles)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_recombination_localization():
    # Both soft and hard parity, and both odd and even arity.
    for r, k, rho in (
        (3, 3, F(2, 5)),
        (4, 3, F(-3, 7)),
        (3, 2, F(1)),
        (4, 2, F(-1)),
    ):
        one = soft_parity_law(r, rho)
        fair = soft_parity_law(r, 0)
        for size in range(r):
            for roles in combinations(range(r), size):
                assert marginal(one, roles) == marginal(fair, roles)
        rows = tensor_law(one, k)
        qrows = tensor_law(fair, k)
        for alpha in product(range(k), repeat=r):
            statistic = lambda value, alpha=alpha: prod_values(
                value[alpha[i]][i] for i in range(r)
            )
            difference = expectation(rows, statistic) - expectation(qrows, statistic)
            assert difference == (rho if len(set(alpha)) == 1 else 0)

    # Quantified finite-row epsilon^2 bound using exact Fourier moments.
    r, k = 4, 3
    _, moments = general_fourier_law(r)
    epsilon = max(abs(moments[mask]) for mask in range(1, (1 << r) - 1))
    for alpha in product(range(k), repeat=r):
        if len(set(alpha)) > 1:
            value = prod_values(moments[mask_of(block)] for block in kernel(alpha))
            assert abs(value) <= epsilon**2


def polynomial_value(weights, x, r, k):
    return sum(
        coefficient * pointwise_monomial(alpha, x)
        for alpha, coefficient in weights.items()
    )


def check_signed_diagonal_projection():
    for r, k in ((3, 2), (4, 2)):
        weights = {
            alpha: F(((sum((i + 1) * a for i, a in enumerate(alpha)) + 3) % 9) - 4, 7)
            for alpha in product(range(k), repeat=r)
        }
        sup_full = F(0)
        sup_diagonal = F(0)
        for flat in product(SIGNS, repeat=r * k):
            x = tuple(tuple(flat[i * k + a] for a in range(k)) for i in range(r))
            original = polynomial_value(weights, x, r, k)
            sup_full = max(sup_full, abs(original))
            projected = F(0)
            for eps_flat in product(SIGNS, repeat=(r - 1) * k):
                eps = tuple(
                    tuple(eps_flat[j * k + a] for a in range(k))
                    for j in range(r - 1)
                )
                y = []
                for j in range(r - 1):
                    y.append(tuple(eps[j][a] * x[j][a] for a in range(k)))
                y.append(
                    tuple(
                        prod_values(eps[j][a] for j in range(r - 1)) * x[r - 1][a]
                        for a in range(k)
                    )
                )
                projected += polynomial_value(weights, tuple(y), r, k)
            projected /= 2 ** ((r - 1) * k)
            diagonal = sum(
                weights[(a,) * r] * prod_values(x[i][a] for i in range(r))
                for a in range(k)
            )
            assert projected == diagonal
            sup_diagonal = max(sup_diagonal, abs(diagonal))
        diagonal_l1 = sum(abs(weights[(a,) * r]) for a in range(k))
        assert sup_diagonal == diagonal_l1 <= sup_full


def transcript_law(law, protocol):
    answer = {}
    completion_mass = F(0)
    for rows, mass in law.items():
        transcript, completed = protocol(rows)
        answer[transcript] = answer.get(transcript, F(0)) + mass
        if completed:
            completion_mass += mass
    return answer, completion_mass


def tv(first, second):
    keys = set(first) | set(second)
    return sum(abs(first.get(key, 0) - second.get(key, 0)) for key in keys) / 2


def incomplete_ternary_protocol(rows):
    queries = []

    def ask(a, i):
        value = rows[a][i]
        queries.append((a, i, value))
        return value

    first = ask(0, 0)
    second = ask(0, 1)
    if (first + second) % 3 == 0:
        ask(0, 2)
        pivot = ask(1, 3)
    else:
        ask(0, 3)
        pivot = ask(1, 1)
    if pivot == first:
        ask(1, 0)
        ask(1, 2)
    touched = {a: {i for aa, i, _ in queries if aa == a} for a in range(2)}
    assert all(len(roles) < 4 for roles in touched.values())
    return tuple(queries), False


def completing_sign_protocol(rows):
    queries = [(0, 0, rows[0][0]), (0, 1, rows[0][1])]
    complete = rows[0][0] * rows[0][1] == 1
    if complete:
        queries.append((0, 2, rows[0][2]))
    else:
        queries.append((1, 0, rows[1][0]))
    return tuple(queries), complete


def additive_hard_law(q, r):
    law = {}
    for word in product(range(q), repeat=r):
        if sum(word) % q == 0:
            law[word] = F(1, q ** (r - 1))
    assert sum(law.values(), F(0)) == 1
    return law


def uniform_law(q, r):
    return {word: F(1, q**r) for word in product(range(q), repeat=r)}


def check_adaptive_and_quasigroup():
    q, r = 3, 4
    hard = additive_hard_law(q, r)
    uniform = uniform_law(q, r)
    for size in range(r):
        for roles in combinations(range(r), size):
            assert marginal(hard, roles) == marginal(uniform, roles)
    p_trans, p_complete = transcript_law(tensor_law(hard, 2), incomplete_ternary_protocol)
    q_trans, q_complete = transcript_law(tensor_law(uniform, 2), incomplete_ternary_protocol)
    assert p_complete == q_complete == 0
    assert p_trans == q_trans

    rho = F(3, 5)
    p = tensor_law(soft_parity_law(3, rho), 2)
    qlaw = tensor_law(soft_parity_law(3, 0), 2)
    p_trans, p_complete = transcript_law(p, completing_sign_protocol)
    q_trans, q_complete = transcript_law(qlaw, completing_sign_protocol)
    assert p_complete == q_complete == F(1, 2)
    assert tv(p_trans, q_trans) <= p_complete

    # Queries accumulate across fresh recombination rounds.  For r=3,
    # K=2, N=2 the completion probability is 46/64, which disproves the
    # tempting one-round union bound N K^(1-r)=1/2.  The corrected bound is
    # K[1-(1-1/K)^N]^r (and hence at most N^r K^(1-r)).
    k, roles, rounds = 2, 3, 2
    completed = 0
    total = k ** (roles * rounds)
    for labels in product(range(k), repeat=roles * rounds):
        visits = [set() for _ in range(k)]
        for turn in range(rounds):
            for role in range(roles):
                visits[labels[turn * roles + role]].add(role)
        completed += any(len(seen) == roles for seen in visits)
    completion_probability = F(completed, total)
    one_round_union = F(rounds, k ** (roles - 1))
    corrected_union = k * (1 - F(k - 1, k) ** rounds) ** roles
    assert completion_probability == F(46, 64) > one_round_union
    assert completion_probability <= corrected_union


def optimal_radius(centers, local_radius):
    low, high = min(centers), max(centers)
    brute = min(
        local_radius + max(abs(center - origin) for center in centers)
        for origin in range(low - 2, high + 3)
    )
    formula = local_radius + (high - low + 1) // 2
    assert brute == formula
    return formula


def choose_sparse_shifts(roots, supports, k, clearance, floor):
    forbidden = set()
    for ti in roots:
        for tj in roots:
            for u in supports:
                for v in supports:
                    for d in range(-clearance, clearance + 1):
                        forbidden.add(ti - tj + u - v + d)
    shifts = [0]
    candidate = floor + 1
    while len(shifts) < k:
        if all(
            abs(candidate - old) > floor
            and candidate - old not in forbidden
            and old - candidate not in forbidden
            for old in shifts
        ):
            shifts.append(candidate)
        candidate += 1
    return tuple(shifts), forbidden


def check_addresses_and_radii():
    roots = (-10_003, -17, 811, 2_000_003)
    supports = tuple(range(-2, 3))
    shifts, forbidden = choose_sparse_shifts(roots, supports, 4, 5, 100)
    assert len(forbidden) < 100_000
    addresses = []
    for a, q in enumerate(shifts):
        for i, root in enumerate(roots):
            for u in supports:
                addresses.append((a, i, u, q + root + u))
    for left, right in combinations(addresses, 2):
        if left[0] != right[0]:
            assert abs(left[3] - right[3]) > 5

    for a in range(len(shifts)):
        centers = tuple(root + shifts[a] for root in roots)
        radius = optimal_radius(centers, 2)
        expected = 2 + (max(roots) - min(roots) + 1) // 2
        assert radius == expected

    # Index equality preserves root gaps; a physical collision prescribes q_b-q_a.
    i, j, u, v = 0, 2, -2, 1
    qa = 37
    qb = qa + roots[i] - roots[j] + u - v
    assert roots[i] + qa + u == roots[j] + qb + v


def markov_transition(shape, rho, state, appended):
    interaction = prod_values(state[d] for d in shape[:-1])
    return F(1, 2) * (1 + rho * appended * interaction)


def check_literal_compilers():
    shape = (-10_003, -9, 71, 2_000_001)
    for q in (-999_999, 0, 123_456):
        addresses = tuple(-h + h + q for h in shape)
        assert addresses == (q,) * len(shape)

    normalized = (0, 2, 6, 9)
    rho = F(-2, 5)
    diameter = normalized[-1]
    states = tuple(product(SIGNS, repeat=diameter))
    uniform = F(1, 2**diameter)
    for state in states:
        probabilities = [markov_transition(normalized, rho, state, z) for z in SIGNS]
        assert sum(probabilities, F(0)) == 1
        assert min(probabilities) == (1 - abs(rho)) / 2
    for target in states:
        incoming = F(0)
        for first in SIGNS:
            predecessor = (first,) + target[:-1]
            incoming += uniform * markov_transition(
                normalized, rho, predecessor, target[-1]
            )
        assert incoming == uniform
    selected = {}
    for state in states:
        for appended in SIGNS:
            mass = uniform * markov_transition(normalized, rho, state, appended)
            word = tuple(state[d] for d in normalized[:-1]) + (appended,)
            selected[word] = selected.get(word, F(0)) + mass
    assert selected == soft_parity_law(len(normalized), rho)
    # Positivity gives a path to any target word in D appends; +...+ is a loop.
    for source in states[::73]:
        for target in states[::61]:
            current = source
            path_mass = F(1)
            for symbol in target:
                path_mass *= markov_transition(normalized, rho, current, symbol)
                current = current[1:] + (symbol,)
            assert current == target and path_mass > 0


def check_report_markers():
    report = Path(__file__).with_name("replica_partition_polarization_r687.md").read_text()
    required = (
        "diagonal signal localization",
        "row first, shifts second",
        "The partition lattice",
        "Exact tables for `r=3` and `r=4`",
        "contractive diagonal projection",
        "replica completion is necessary",
        "Replica-index collisions versus scalar time addresses",
        "Hard/soft parity and quasigroup",
        "Literal one-shape compilers",
        "unsupported step remains",
    )
    for marker in required:
        assert marker in report


def main():
    check_partition_tables_and_mobius()
    check_recombination_localization()
    check_signed_diagonal_projection()
    check_adaptive_and_quasigroup()
    check_addresses_and_radii()
    check_literal_compilers()
    check_report_markers()
    print("R-687 replica partition/polarization exact checks: PASS")
    print("Bell tables checked: r=3 (5 partitions), r=4 (15 partitions)")
    print("Pure-top V/U, Mobius, cumulant, odd/even signed projection: PASS")
    print("Adaptive proper-stop, ternary quasigroup, completion TV: PASS")
    print("Signed/superlacunary addresses and primitive compiler: PASS")


if __name__ == "__main__":
    main()
