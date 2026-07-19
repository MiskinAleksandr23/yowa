#!/usr/bin/env python3
"""Exact finite checks for R-589 phase-conditioned alignment.

Only the standard library is used.  All finite probability calculations are
performed with fractions; floating point is used only for the displayed
large-arity logarithmic comparison.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product
import math


SIGNS = (-1, 1)


def parity(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def pure_top_prob(g, row):
    """P(row | G=g) for the pure-top sign code."""
    return F(1 + g * parity(row), 2 ** len(row))


def test_tensor_code_and_squares():
    r = 4
    s = r - 1
    rows = list(product(SIGNS, repeat=r))
    remote_rows = list(product(SIGNS, repeat=s))
    phase = ((F(0), F(1, 2)), (F(1), F(1, 2)))

    for g, _ in phase:
        assert sum((pure_top_prob(g, row) for row in rows), F(0)) == 1
        # Every nonempty proper role projection is uniform, even after G is known.
        for size in range(1, r):
            for keep in combinations(range(r), size):
                marg = {}
                for row in rows:
                    key = tuple(row[i] for i in keep)
                    marg[key] = marg.get(key, F(0)) + pure_top_prob(g, row)
                assert set(marg.values()) == {F(1, 2**size)}

    rho = sum((g * pg for g, pg in phase), F(0))
    a = sum((g * g * pg for g, pg in phase), F(0))
    assert rho == F(1, 2) and a == F(1, 2)

    # Physical deleted square: labels are independent after conditioning on X_0.
    physical = {}
    for y in remote_rows:
        for z in remote_rows:
            p = F(0)
            for x0 in SIGNS:
                arm_y = F(0)
                arm_z = F(0)
                for g, pg in phase:
                    # X_0 is fair for every g, so Bayes contributes a factor 2.
                    arm_y += pg * 2 * pure_top_prob(g, (x0,) + y)
                    arm_z += pg * 2 * pure_top_prob(g, (x0,) + z)
                p += F(1, 2) * arm_y * arm_z
            physical[(y, z)] = p
    assert sum(physical.values(), F(0)) == 1
    physical_top = sum(
        (p * parity(y) * parity(z) for (y, z), p in physical.items()), F(0)
    )
    assert physical_top == rho * rho == F(1, 4)

    # Artificial square over (X_0,G): the same phase label is shared.
    shared = {}
    for y in remote_rows:
        for z in remote_rows:
            p = F(0)
            for g, pg in phase:
                for x0 in SIGNS:
                    py = 2 * pure_top_prob(g, (x0,) + y)
                    pz = 2 * pure_top_prob(g, (x0,) + z)
                    p += pg * F(1, 2) * py * pz
            shared[(y, z)] = p
    assert sum(shared.values(), F(0)) == 1
    shared_top = sum(
        (p * parity(y) * parity(z) for (y, z), p in shared.items()), F(0)
    )
    assert shared_top == a == F(1, 2)

    # Full leaf ledger for the erasure phase G in {0,1}.
    for q in (2, 4, 8):
        t_ind = rho**q
        t_sh = sum((pg * (g**q) for g, pg in phase), F(0))
        assert t_ind == F(1, 2**q)
        assert t_sh == F(1, 2)

    # A hidden hard XOR phase has the maximal physical/shared-square gap.
    hard_phase = ((F(-1), F(1, 4)), (F(1), F(3, 4)))
    hard_rho = sum((g * pg for g, pg in hard_phase), F(0))
    hard_a = sum((g * g * pg for g, pg in hard_phase), F(0))
    assert hard_rho == F(1, 2)
    assert hard_rho**2 == F(1, 4)
    assert hard_a == 1

    return physical_top, shared_top


def array_stats(flat, s, n):
    rows = [flat[j * n : (j + 1) * n] for j in range(s)]
    b0 = sum(parity(rows[j][ell] for j in range(s)) for ell in range(n))
    d0 = parity(sum(row) for row in rows)
    return rows, b0, d0


def permuted_common(rows, perms):
    n = len(rows[0])
    return sum(parity(rows[j][perms[j][ell]] for j in range(len(rows))) for ell in range(n))


def test_tensor_rematching_and_xor_moments():
    # s=3 makes every normalization rational: beta=N^{-1}.
    s, n = 3, 3
    states = list(product(SIGNS, repeat=s * n))
    weight = F(1, len(states))
    eb2 = ed2 = ebd = eb4 = ed4 = F(0)
    parsed = []
    for flat in states:
        rows, b0, d0 = array_stats(flat, s, n)
        parsed.append((rows, b0, d0))
        eb2 += weight * b0**2
        ed2 += weight * d0**2
        ebd += weight * b0 * d0
        eb4 += weight * b0**4
        ed4 += weight * d0**4

    assert eb2 == n
    assert ed2 == n**s
    assert ebd == n
    beta = F(1, n)  # N^((1-s)/2)

    # Every fixed independent row permutation has the same D projection.
    perms = list(permutations(range(n)))
    chosen = [
        (perms[0], perms[1], perms[2]),
        (perms[2], perms[4], perms[1]),
        (perms[5], perms[3], perms[4]),
    ]
    for ps in chosen:
        cross = F(0)
        for rows, _, d0 in parsed:
            cross += weight * permuted_common(rows, ps) * d0
            assert parity(sum(rows[j][ps[j][ell]] for ell in range(n)) for j in range(s)) == d0
        assert cross == n
        # After normalization, cross/(sqrt(N)*N^(s/2))=1/N.
        assert cross == beta * n ** ((s + 1) // 2)

    # A phase-dependent choice between those permutations is still harmless
    # when the phase is an independent fair auxiliary label.
    phase_cross = F(0)
    for label, ps in enumerate(chosen[:2]):
        label_weight = F(1, 2)
        for rows, _, d0 in parsed:
            phase_cross += label_weight * weight * permuted_common(rows, ps) * d0
    assert phase_cross == n

    # Exact hard-XOR/common-sum and independent-chaos fourth moments.
    b4_normalized = eb4 / n**2
    d4_normalized = ed4 / n ** (2 * s)
    assert b4_normalized == F(3) - F(2, n)
    assert d4_normalized == (F(3) - F(2, n)) ** s
    assert d4_normalized > b4_normalized
    return beta, b4_normalized, d4_normalized


def test_label_synchronization_density():
    for probs, q in [((F(1, 2), F(1, 2)), 4), ((F(1, 4), F(3, 4)), 3)]:
        independent = {}
        shared = {}
        for labels in product(range(len(probs)), repeat=q):
            independent[labels] = parity(probs[i] for i in labels)
            shared[labels] = F(0)
        for i, pi in enumerate(probs):
            shared[(i,) * q] = pi
        density = {
            labels: shared[labels] / independent[labels]
            for labels in independent
            if shared[labels]
        }
        assert sum((independent[x] * density.get(x, 0) for x in independent), F(0)) == 1
        p_star = min(probs)
        assert max(density.values()) == p_star ** (1 - q)

    # The finite-label cost is negligible relative to the endpoint moment cost.
    r0 = 4
    t0 = 0.5
    c0 = 0.1
    ledgers = []
    for level in range(1, 7):
        q = 2**level
        r = q * (r0 - 2) + 2
        p = 3 * r - 4
        log_sync = (q - 1) * math.log(2)
        log_upper = (
            log_sync / p
            + q * math.log(1 / t0)
            + (r - 2) / 2 * math.log(2 * math.e / p)
        )
        log_required = p * (
            math.log(c0)
            + q * math.log(t0)
            + (r - 2) / 2 * math.log(p / (2 * math.e))
        )
        ledgers.append((level, r, p, log_sync, log_upper, log_required))
        if level >= 2:
            assert log_upper < 0
            assert log_required > log_sync
    return ledgers


def majority(bits):
    # All windows used below have odd size, so there is no tie.
    return 1 if sum(bits) > 0 else -1


def fixed_shift_noisy_copy_covariance(m, k, theta):
    left = set(range(-m, m + 1))
    right = set(range(k - m, k + m + 1))
    coords = sorted(left | right)
    total = F(0)
    for values in product(SIGNS, repeat=len(coords)):
        x = dict(zip(coords, values))
        m0 = majority([x[i] for i in sorted(left)])
        mk = majority([x[i] for i in sorted(right)])
        f0 = F(1) if m0 == 1 else theta
        fk = F(1) if mk == 1 else theta
        total += f0 * fk
    total /= 2 ** len(coords)
    mean = (1 + theta) / 2
    return total - mean * mean


def test_majority_noisy_copy():
    theta = F(1, 2)
    beta = (1 - theta) ** 2 / 4
    covs = [fixed_shift_noisy_copy_covariance(m, 1, theta) for m in range(1, 7)]
    # The exact finite covariances approach the phase variance from below.
    assert all(F(0) < c < beta for c in covs)
    assert covs[-1] > covs[0]
    assert float(beta - covs[-1]) < 0.02

    # At the moving masking distance the two selectors and two noises are
    # disjoint, so the two roots are exactly independent.
    p_v = {1: (1 + theta) / 2, -1: (1 - theta) / 2}
    joint = F(0)
    mean0 = mean1 = F(0)
    for m0, m1, v0, v1 in product(SIGNS, repeat=4):
        prob = F(1, 2) * F(1, 2) * p_v[v0] * p_v[v1]
        n0 = F(1) if m0 == 1 else v0
        n1 = F(1) if m1 == 1 else v1
        joint += prob * n0 * n1
        mean0 += prob * n0
        mean1 += prob * n1
    assert joint - mean0 * mean1 == 0

    # Multiplication by an independent fair X leaves each Y marginal fair.
    y_prob = {y: F(0) for y in SIGNS}
    for x, m0, v0 in product(SIGNS, repeat=3):
        prob = F(1, 2) * F(1, 2) * p_v[v0]
        n0 = 1 if m0 == 1 else v0
        y_prob[x * n0] += prob
    assert y_prob == {-1: F(1, 2), 1: F(1, 2)}
    return beta, covs


def cyclic_autocorrelations(word):
    q = len(word)
    return [F(sum(word[t] * word[(t + d) % q] for t in range(q)), q) for d in range(q)]


def test_period_four_resonance():
    word = (1, 1, 1, -1)
    corr = cyclic_autocorrelations(word)
    assert corr == [F(1), F(0), F(0), F(0)]
    rho = F(sum(word), len(word))
    a = rho * rho
    assert rho == F(1, 2) and a == F(1, 4)

    # Relative phase is uniform; K is the corresponding autocorrelation.
    ek = sum(corr, F(0)) / len(word)
    ek2 = sum((x * x for x in corr), F(0)) / len(word)
    h_ind = rho * rho
    eta = ek2 - h_ind * h_ind
    assert ek == F(1, 4)
    assert ek2 == F(1, 4)
    assert eta == F(3, 16)
    assert ek2 == a == a * a + eta
    return corr, eta


def main():
    physical_top, shared_top = test_tensor_code_and_squares()
    beta, b4, d4 = test_tensor_rematching_and_xor_moments()
    ledgers = test_label_synchronization_density()
    noisy_beta, noisy_covs = test_majority_noisy_copy()
    corr, eta = test_period_four_resonance()

    print("R-589 exact checks passed")
    print(f"tensor square: physical={physical_top}, shared={shared_top}")
    print(f"rematching beta={beta}; XOR fourth moments common={b4}, independent={d4}")
    print("amplified log ledger (level,R,p,log sync,log upper,log required):")
    for row in ledgers:
        print("  ", tuple(round(x, 6) if isinstance(x, float) else x for x in row))
    print(f"noisy-copy beta={noisy_beta}; fixed-shift covariances={noisy_covs}")
    print(f"period-four autocorrelations={corr}; resonance eta={eta}")


if __name__ == "__main__":
    main()
