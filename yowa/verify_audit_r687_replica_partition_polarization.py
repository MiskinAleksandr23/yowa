#!/usr/bin/env python3
"""Independent adversarial checks for the corrected R-687 package.

The calculations use exact rational arithmetic.  They deliberately include
biased one-coordinate marginals, repeated/adaptive/randomized queries, the
cross-round replica-completion counterexample, independent partition-lattice
checks, sign-cube norm checks, coefficient-growth witnesses, the sharp TV
constant, and signed/interlaced physical addresses.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


F = Fraction
SIGNS = (-1, 1)


def mul(values):
    out = F(1)
    for value in values:
        out *= value
    return out


def falling(k, b):
    return mul(F(k - j) for j in range(b))


def marginal(law, roles):
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in roles)
        out[key] = out.get(key, F(0)) + mass
    return out


def tensor_law(law, k):
    return {
        rows: mul(law[row] for row in rows)
        for rows in product(tuple(law), repeat=k)
    }


def expectation(law, statistic):
    return sum((mass * statistic(state) for state, mass in law.items()), F(0))


def total_variation(first, second):
    return sum(
        abs(first.get(key, F(0)) - second.get(key, F(0)))
        for key in set(first) | set(second)
    ) / 2


def biased_pure_top_laws():
    """Q is biased product; P-Q has zero every proper marginal."""
    probabilities = (F(1, 4), F(2, 5), F(3, 7))
    q = {}
    p = {}
    for word in product((0, 1), repeat=3):
        qmass = mul(
            probabilities[i] if bit else 1 - probabilities[i]
            for i, bit in enumerate(word)
        )
        centered_product = mul(
            F(bit) - probabilities[i] for i, bit in enumerate(word)
        )
        q[word] = qmass
        p[word] = qmass * (1 + centered_product)
    assert sum(q.values(), F(0)) == sum(p.values(), F(0)) == 1
    assert min(p.values()) > 0
    for size in range(3):
        for roles in combinations(range(3), size):
            assert marginal(p, roles) == marginal(q, roles)
    return p, q, probabilities


def check_nonuniform_localization_and_norm_scope():
    p, q, probabilities = biased_pure_top_laws()
    readers = (
        {0: F(-7, 5), 1: F(2, 3)},
        {0: F(4, 7), 1: F(9, 8)},
        {0: F(-3, 2), 1: F(5, 11)},
    )
    full_difference = expectation(
        p,
        lambda row: mul(readers[i][row[i]] for i in range(3)),
    ) - expectation(
        q,
        lambda row: mul(readers[i][row[i]] for i in range(3)),
    )
    assert full_difference != 0

    for k in (2, 3):
        pk = tensor_law(p, k)
        qk = tensor_law(q, k)
        for alpha in product(range(k), repeat=3):
            statistic = lambda rows, alpha=alpha: mul(
                readers[i][rows[alpha[i]][i]] for i in range(3)
            )
            difference = expectation(pk, statistic) - expectation(qk, statistic)
            assert difference == (full_difference if len(set(alpha)) == 1 else 0)

    # The Rademacher projection is an ambient sign-cube statement.  It is
    # not contractive for the physical norm merely by the same proof: a
    # centered Bernoulli(1/10) coordinate lives on {-1/10,9/10}, which is
    # not closed under sign flips, and even one diagonal coefficient has
    # physical sup norm (9/10)^3 < 1.
    alphabet = (F(-1, 10), F(9, 10))
    physical_sup = max(abs(mul(word)) for word in product(alphabet, repeat=3))
    assert physical_sup == F(729, 1000) < 1
    assert -alphabet[1] not in alphabet


def transcript_law(law, protocol):
    out = {}
    completion = F(0)
    for rows, mass in law.items():
        transcript, completed = protocol(rows)
        out[transcript] = out.get(transcript, F(0)) + mass
        if completed:
            completion += mass
    return out, completion


def incomplete_repeated_protocol(rows):
    transcript = []

    def ask(a, i):
        value = rows[a][i]
        transcript.append((a, i, value))
        return value

    first = ask(0, 0)
    assert ask(0, 0) == first  # an explicitly repeated query
    if first:
        pivot = ask(0, 1)
        ask(1, 2)
    else:
        pivot = ask(0, 2)
        ask(1, 1)
    if pivot:
        ask(1, 0)
    touched = {
        a: {i for aa, i, _ in transcript if aa == a}
        for a in range(len(rows))
    }
    assert all(len(role_set) < 3 for role_set in touched.values())
    return tuple(transcript), False


def completing_protocol(rows):
    transcript = []

    def ask(a, i):
        value = rows[a][i]
        transcript.append((a, i, value))
        return value

    first = ask(0, 0)
    if first:
        ask(0, 1)
        ask(0, 1)  # repetition does not complete another role
        ask(0, 2)
        completed = True
    else:
        ask(1, 0)
        ask(1, 1)
        completed = False
    return tuple(transcript), completed


def mixture(seed_weight, law0, law1):
    out = {}
    for seed, (weight, law) in enumerate(((1 - seed_weight, law0), (seed_weight, law1))):
        for transcript, mass in law.items():
            out[(seed, transcript)] = weight * mass
    return out


def check_adaptive_randomized_repeated_and_completion_bound():
    p, q, _ = biased_pure_top_laws()
    pk = tensor_law(p, 2)
    qk = tensor_law(q, 2)

    p0, pc0 = transcript_law(pk, incomplete_repeated_protocol)
    q0, qc0 = transcript_law(qk, incomplete_repeated_protocol)
    assert pc0 == qc0 == 0
    assert p0 == q0

    p1, pc1 = transcript_law(pk, completing_protocol)
    q1, qc1 = transcript_law(qk, completing_protocol)
    assert pc1 == qc1 == F(1, 4)
    assert total_variation(p1, q1) <= pc1

    # External randomization: seed 1 chooses the completing tree.
    seed_weight = F(2, 3)
    pmix = mixture(seed_weight, p0, p1)
    qmix = mixture(seed_weight, q0, q1)
    c = seed_weight * pc1
    assert total_variation(pmix, qmix) <= c

    # Cross-round accumulation falsifies N K^(1-r).  This is the exact
    # K=2,r=3,N=2 calculation used to audit the local repair in Section 7.
    k, r, rounds = 2, 3, 2
    completed = 0
    for labels in product(range(k), repeat=r * rounds):
        touched = [set() for _ in range(k)]
        for turn in range(rounds):
            for role in range(r):
                touched[labels[turn * r + role]].add(role)
        completed += any(len(roles) == r for roles in touched)
    probability = F(completed, k ** (r * rounds))
    old_bound = F(rounds, k ** (r - 1))
    corrected_bound = k * (1 - F(k - 1, k) ** rounds) ** r
    assert probability == F(46, 64) > old_bound
    assert probability <= corrected_bound == F(54, 64)


def partitions(n):
    """Generate partitions through restricted-growth strings."""
    out = []

    def extend(labels):
        if len(labels) == n:
            blocks = []
            for label in range(max(labels) + 1):
                blocks.append(tuple(i for i, value in enumerate(labels) if value == label))
            out.append(tuple(blocks))
            return
        for label in range(max(labels) + 2):
            extend(labels + (label,))

    if n == 0:
        return ((),)
    extend((0,))
    return tuple(out)


def refines(pi, sigma):
    targets = tuple(set(block) for block in sigma)
    return all(any(set(block) <= target for target in targets) for block in pi)


def mobius_closed(pi, sigma):
    if not refines(pi, sigma):
        return 0
    answer = 1
    pi_sets = tuple(set(block) for block in pi)
    for target in map(set, sigma):
        count = sum(block <= target for block in pi_sets)
        answer *= (-1) ** (count - 1)
        answer *= mul(range(1, count))
    return answer


def kernel_from_block_labels(pi, labels):
    fibers = {}
    for block, label in zip(pi, labels):
        fibers.setdefault(label, []).extend(block)
    return tuple(
        sorted((tuple(sorted(block)) for block in fibers.values()), key=lambda block: block[0])
    )


def mask(block):
    return sum(1 << i for i in block)


def check_partition_mobius_cumulant_and_growth():
    # Verify the closed Mobius coefficient by the defining convolution,
    # including general r beyond the displayed tables.
    for r in range(1, 6):
        pis = partitions(r)
        for pi in pis:
            for tau in pis:
                if not refines(pi, tau):
                    continue
                convolution = sum(
                    mobius_closed(pi, sigma)
                    for sigma in pis
                    if refines(pi, sigma) and refines(sigma, tau)
                )
                assert convolution == (1 if pi == tau else 0)

    for r, expected_count in ((3, 5), (4, 15)):
        k = r + 1
        pis = partitions(r)
        assert len(pis) == expected_count
        moments = {0: F(1)}
        for subset in range(1, 1 << r):
            moments[subset] = F(((13 * subset) % 17) - 8, 97)

        for pi in pis:
            assignment_sum = F(0)
            for labels in product(range(k), repeat=len(pi)):
                sigma = kernel_from_block_labels(pi, labels)
                assignment_sum += mul(moments[mask(block)] for block in sigma)
            assignment_mean = assignment_sum / k ** len(pi)
            grouped = sum(
                falling(k, len(sigma)) * mul(moments[mask(block)] for block in sigma)
                for sigma in pis
                if refines(pi, sigma)
            ) / k ** len(pi)
            assert assignment_mean == grouped

        pure = {subset: F(0) for subset in range(1 << r)}
        pure[0] = 1
        pure[(1 << r) - 1] = F(2, 7)
        cumulant = F(0)
        estimator = F(0)
        for pi in pis:
            blocks = len(pi)
            ef = sum(
                falling(k, len(sigma)) * mul(pure[mask(block)] for block in sigma)
                for sigma in pis
                if refines(pi, sigma)
            ) / k**blocks
            assert ef == pure[(1 << r) - 1] / k ** (blocks - 1)
            coefficient = (-1) ** (blocks - 1) * mul(range(1, blocks))
            eg = mul(pure[mask(block)] for block in pi)
            cumulant += coefficient * eg
            estimator += coefficient * eg
        assert cumulant == estimator == pure[(1 << r) - 1]

    # Hard-coded Mobius type audit for the displayed r=3 and r=4 finest
    # rows.  This independently checks every displayed coefficient class.
    for r in (3, 4):
        finest = tuple((i,) for i in range(r))
        by_sizes = {}
        for sigma in partitions(r):
            key = tuple(sorted((len(block) for block in sigma), reverse=True))
            by_sizes.setdefault(key, set()).add(mobius_closed(finest, sigma))
        expected = (
            {(1, 1, 1): {1}, (2, 1): {-1}, (3,): {2}}
            if r == 3
            else {
                (1, 1, 1, 1): {1},
                (2, 1, 1): {-1},
                (2, 2): {1},
                (3, 1): {2},
                (4,): {-6},
            }
        )
        assert by_sizes == expected

    # Recovering rho from a b-block V-statistic multiplies by K^(b-1),
    # and that is genuine ambient sup-norm growth: at the all-one point
    # F_pi=1.  It is not a hidden bounded normalization.
    for k in (2, 5, 11):
        for blocks in (2, 3, 4):
            scaled_all_one_value = k ** (blocks - 1)
            assert scaled_all_one_value > 1


def polynomial(weights, x, r, k):
    return sum(
        coefficient * mul(x[i][alpha[i]] for i in range(r))
        for alpha, coefficient in weights.items()
    )


def check_hadamard_projection_and_finite_row_constants():
    for r, k in ((3, 2), (4, 2)):
        weights = {
            alpha: F(((19 * sum((i + 1) * (a + 1) for i, a in enumerate(alpha))) % 23) - 11, 13)
            for alpha in product(range(k), repeat=r)
        }
        full_sup = F(0)
        projected_sup = F(0)
        for flat in product(SIGNS, repeat=r * k):
            x = tuple(tuple(flat[i * k + a] for a in range(k)) for i in range(r))
            full_sup = max(full_sup, abs(polynomial(weights, x, r, k)))
            average = F(0)
            for eflat in product(SIGNS, repeat=(r - 1) * k):
                eps = tuple(
                    tuple(eflat[j * k + a] for a in range(k))
                    for j in range(r - 1)
                )
                y = [
                    tuple(eps[j][a] * x[j][a] for a in range(k))
                    for j in range(r - 1)
                ]
                y.append(
                    tuple(mul(eps[j][a] for j in range(r - 1)) * x[r - 1][a] for a in range(k))
                )
                average += polynomial(weights, tuple(y), r, k)
            average /= 2 ** ((r - 1) * k)
            diagonal = sum(
                weights[(a,) * r] * mul(x[i][a] for i in range(r))
                for a in range(k)
            )
            assert average == diagonal
            projected_sup = max(projected_sup, abs(diagonal))
        diagonal_l1 = sum(abs(weights[(a,) * r]) for a in range(k))
        assert projected_sup == diagonal_l1 <= full_sup

    # A valid sign law with small nonzero proper moments checks the exact
    # epsilon^2 W_off term without relying on the primary checker.
    r, k = 4, 3
    moments = {0: F(1)}
    for subset in range(1, 1 << r):
        moments[subset] = F((subset % 5) - 2, 200)
    moments[(1 << r) - 1] = F(1, 4)
    assert sum(abs(moments[s]) for s in range(1, 1 << r)) < 1
    epsilon = max(abs(moments[s]) for s in range(1, (1 << r) - 1))
    weights = {
        alpha: F(((sum((i + 2) * a for i, a in enumerate(alpha)) + 5) % 11) - 5, 9)
        for alpha in product(range(k), repeat=r)
    }
    off_error = F(0)
    w_off = F(0)
    for alpha, coefficient in weights.items():
        if len(set(alpha)) == 1:
            continue
        role_fibers = {}
        for role, label in enumerate(alpha):
            role_fibers.setdefault(label, []).append(role)
        term = mul(moments[mask(tuple(fiber))] for fiber in role_fibers.values())
        off_error += coefficient * term
        w_off += abs(coefficient)
    assert abs(off_error) <= epsilon**2 * w_off

    # With d_TV=sup_A, the bounded-expectation constant 2 eta M is sharp.
    eta, bound = F(3, 20), F(7, 4)
    ideal = {0: F(1), 1: F(0)}
    actual = {0: 1 - eta, 1: eta}
    statistic = {0: -bound, 1: bound}
    assert total_variation(ideal, actual) == eta
    difference = abs(
        sum(actual[x] * statistic[x] for x in actual)
        - sum(ideal[x] * statistic[x] for x in ideal)
    )
    assert difference == 2 * eta * bound


def integer_radius(centers, local_radius):
    diameter = max(centers) - min(centers)
    brute = min(
        local_radius + max(abs(center - origin) for center in centers)
        for origin in range(min(centers) - 2, max(centers) + 3)
    )
    formula = local_radius + (diameter + 1) // 2
    assert brute == formula
    return formula


def check_signed_interlaced_addresses():
    roots = (731, -20_003, 17, 1_000_009)
    shifts = (0, 50_000_000, 130_000_000)
    local_radius = 3

    for replica, shift in enumerate(shifts):
        centers = tuple(root + shift for root in roots)
        assert integer_radius(centers, local_radius) == (
            local_radius + (max(roots) - min(roots) + 1) // 2
        )
        # Equal replica index does not collide any two separated roots.
        assert all(
            roots[i] + shift != roots[j] + shift
            for i, j in combinations(range(len(roots)), 2)
        )

    # A scalar collision across distinct replica labels is a prescribed
    # row-dependent difference, with the exact sign in (8.3).
    i, j, u, v = 1, 3, -2, 3
    qa = 101
    qb = qa + roots[i] - roots[j] + u - v
    assert qb - qa == roots[i] - roots[j] + u - v
    assert roots[i] + qa + u == roots[j] + qb + v

    # A finite forbidden set excludes close cross-replica addresses once
    # the row has been frozen.  Internal same-replica gaps are not claimed.
    supports = tuple(range(-local_radius, local_radius + 1))
    clearance = 5
    forbidden = {
        roots[i] - roots[j] + u - v + d
        for i in range(len(roots))
        for j in range(len(roots))
        for u in supports
        for v in supports
        for d in range(-clearance, clearance + 1)
    }
    chosen = [0]
    candidate = 10_000_000
    while len(chosen) < 3:
        if all(
            candidate - old not in forbidden
            and old - candidate not in forbidden
            for old in chosen
        ):
            chosen.append(candidate)
        candidate += 1
    for a, b in combinations(range(len(chosen)), 2):
        for i in range(len(roots)):
            for j in range(len(roots)):
                for u in supports:
                    for v in supports:
                        left = roots[i] + chosen[a] + u
                        right = roots[j] + chosen[b] + v
                        assert abs(left - right) > clearance


def check_report_repairs_and_order():
    report = Path(__file__).with_name("replica_partition_polarization_r687.md").read_text()
    required = (
        "uniformly sign-cube-bounded",
        "possibly repeatedly",
        "N^r K^(1-r)",
        "false once queries accumulate",
        "between distinct replicas",
        "choose finite `K_j`, all coefficients",
        "choose `m_j`",
        "freeze `P_(m_j)`",
        "choose the `q_(j,a)`",
        "moving aligned full-row diagonal",
    )
    for marker in required:
        assert marker in report
    order = [report.index(marker) for marker in required[5:9]]
    assert order == sorted(order)


def main():
    check_nonuniform_localization_and_norm_scope()
    check_adaptive_randomized_repeated_and_completion_bound()
    check_partition_mobius_cumulant_and_growth()
    check_hadamard_projection_and_finite_row_constants()
    check_signed_interlaced_addresses()
    check_report_repairs_and_order()
    print("R-687 independent adversarial audit checks: PASS")
    print("Biased pure-top localization; randomized/repeated adaptive TV: PASS")
    print("Cross-round completion correction 46/64 > 1/2: PASS")
    print("Partition/Mobius r=3,4 and general r<=5; cumulant/growth: PASS")
    print("Hadamard norm, epsilon^2 W_off, sharp 2 eta M: PASS")
    print("Signed/interlaced radius and scalar collision distinction: PASS")


if __name__ == "__main__":
    main()
