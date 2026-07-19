#!/usr/bin/env python3
"""Exact finite checks for R-683 (posterior transport).

The checker uses only the Python standard library and exact ``Fraction``
arithmetic.  It checks the finite identities; it does not claim to verify an
infinite off-diagonal realization or Rokhlin's multiple-mixing conjecture.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def signs(n):
    return product((-1, 1), repeat=n)


def parity(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def soft_parity_mass(x, theta):
    return F(1, 2 ** len(x)) * (1 + theta * parity(x))


def marginal(law, indices):
    ans = defaultdict(F)
    for x, mass in law.items():
        ans[tuple(x[i] for i in indices)] += mass
    return dict(ans)


def conditional_expectation(law, value, given):
    """Return E[value(X) | X[given]] as an exact lookup table."""
    num = defaultdict(F)
    den = defaultdict(F)
    for x, mass in law.items():
        if mass == 0:
            continue
        key = tuple(x[i] for i in given)
        num[key] += mass * value(x)
        den[key] += mass
    return {key: num[key] / den[key] for key in den}


def expectation(law, value):
    return sum((mass * value(x) for x, mass in law.items() if mass), F(0))


def check_soft_and_hard_parity():
    for r in range(3, 8):
        for theta in (F(-2, 5), F(0), F(1, 3), F(1)):
            law = {x: soft_parity_mass(x, theta) for x in signs(r)}
            assert sum(law.values(), F(0)) == 1
            assert min(law.values()) >= 0

            # Every proper marginal is the fair product law.
            for size in range(r):
                for idx in combinations(range(r), size):
                    got = marginal(law, idx)
                    want = F(1, 2 ** size)
                    assert len(got) == 2 ** size
                    assert all(v == want for v in got.values())

            # Reveal roles 1,...,r-1 about the fixed secret X_0.
            # Every proper reveal has zero posterior mean; the terminal one
            # is theta times the parity of all shares.
            energies = []
            for k in range(r):
                given = tuple(range(1, 1 + k))
                post = conditional_expectation(law, lambda x: x[0], given)
                if k < r - 1:
                    assert all(v == 0 for v in post.values())
                else:
                    for key, value in post.items():
                        assert value == theta * parity(key)
                energy = sum(
                    mass * post[tuple(x[i] for i in given)] ** 2
                    for x, mass in law.items()
                )
                energies.append(energy)
            assert energies == [F(0)] * (r - 1) + [theta * theta]

            # Adjacent moving-parity cuts.  A_k=prod_{i<k} X_i,
            # R_k=sigma(X_k,...,X_{r-1}), Q_k=E[A_k|R_k].
            q_tables = []
            for k in range(r + 1):
                given = tuple(range(k, r))
                q = conditional_expectation(
                    law, lambda x, kk=k: parity(x[:kk]), given
                )
                q_tables.append(q)
                if k == 0:
                    assert all(v == 1 for v in q.values())
                elif k == r:
                    assert q == {(): theta}
                else:
                    assert all(v == theta * parity(key) for key, v in q.items())

            # Q_{k+1}=E[X_k Q_k | R_{k+1}].  For fair parity every
            # interior k>=1 transport has zero projection/Bregman gap.
            gaps = []
            for k in range(r):
                given_k = tuple(range(k, r))
                given_next = tuple(range(k + 1, r))
                qk = q_tables[k]
                qnext = q_tables[k + 1]
                transported = conditional_expectation(
                    law,
                    lambda x, kk=k: x[kk]
                    * qk[tuple(x[i] for i in given_k)],
                    given_next,
                )
                assert transported == qnext
                gap = expectation(
                    law,
                    lambda x, kk=k: (
                        x[kk] * qk[tuple(x[i] for i in given_k)]
                        - qnext[tuple(x[i] for i in given_next)]
                    )
                    ** 2,
                )
                gaps.append(gap)
            assert gaps == [1 - theta * theta] + [F(0)] * (r - 1)


def check_bregman_martingale_identity():
    # A nontrivial martingale coupling on posterior probabilities:
    # P(X=1/4)=P(X=3/4)=1/2 and Y is Bernoulli with mean X.
    joint = {
        (F(1, 4), F(0)): F(3, 8),
        (F(1, 4), F(1)): F(1, 8),
        (F(3, 4), F(0)): F(1, 8),
        (F(3, 4), F(1)): F(3, 8),
    }
    for x in (F(1, 4), F(3, 4)):
        mass = sum(p for (xx, _), p in joint.items() if xx == x)
        ey = sum(p * y for (xx, y), p in joint.items() if xx == x) / mass
        assert ey == x

    # For a martingale coupling, expected Bregman cost equals the endpoint
    # convex-energy difference and is independent of the coupling details.
    for phi, dphi in (
        (lambda z: z * z, lambda z: 2 * z),
        (lambda z: z ** 4, lambda z: 4 * z ** 3),
    ):
        cost = sum(
            p * (phi(y) - phi(x) - dphi(x) * (y - x))
            for (x, y), p in joint.items()
        )
        endpoint = sum(p * (phi(y) - phi(x)) for (x, y), p in joint.items())
        assert cost == endpoint
        assert cost > 0


def normalize_signed_row(times):
    """Sort only by a fixed permutation and then apply a common translate."""
    permutation = tuple(sorted(range(len(times)), key=times.__getitem__))
    ordered = tuple(times[i] for i in permutation)
    base = ordered[0]
    return permutation, tuple(t - base for t in ordered)


def compiler_transition(shape, theta, state, z):
    selected = parity(state[d] for d in shape[:-1])
    return F(1, 2) * (1 + theta * selected * z)


def check_primitive_arbitrary_shape_compiler():
    examples = (
        ((-2, 0, 3), F(1, 3)),
        ((7, 3, 8, 5), F(-2, 5)),
        ((-4, -3, -1, 0, 2), F(1, 4)),
    )
    for signed, theta in examples:
        permutation, shape = normalize_signed_row(signed)
        assert shape[0] == 0
        assert all(shape[i] < shape[i + 1] for i in range(len(shape) - 1))
        assert tuple(signed[i] - min(signed) for i in permutation) == shape
        K = shape[-1]
        states = tuple(signs(K))

        # Exact row-stochasticity and uniform stationarity.
        outgoing = defaultdict(F)
        incoming = defaultdict(F)
        adjacency = defaultdict(set)
        for state in states:
            for z in (-1, 1):
                p = compiler_transition(shape, theta, state, z)
                assert p > 0
                new = state[1:] + (z,)
                outgoing[state] += p
                incoming[new] += F(1, 2 ** K) * p
                adjacency[state].add(new)
        assert all(outgoing[s] == 1 for s in states)
        assert all(incoming[s] == F(1, 2 ** K) for s in states)

        # Positivity of every de Bruijn edge makes the K-step matrix positive.
        for start in states:
            reachable = {start}
            for _ in range(K):
                reachable = {v for u in reachable for v in adjacency[u]}
            assert reachable == set(states)

        # The selected shape law is exactly soft parity with coefficient theta.
        selected_law = defaultdict(F)
        for state in states:
            for z in (-1, 1):
                p = F(1, 2 ** K) * compiler_transition(shape, theta, state, z)
                word = tuple(state[d] for d in shape[:-1]) + (z,)
                selected_law[word] += p
        for word in signs(len(shape)):
            assert selected_law[word] == soft_parity_mass(word, theta)


def check_common_terminal_star_and_noncompact_kernels():
    # One fixed secret S, two independent soft-parity share bouquets, and
    # common terminal H=S.  This is an abstract common-source stress, not a
    # claimed off-diagonal cluster of a mixing automorphism.
    theta = F(1, 3)
    share_count = 3
    rows = 2
    atoms = []
    for s in (-1, 1):
        for masks in signs(rows * (share_count - 1)):
            for noises in signs(rows):
                noise_weight = F(1)
                for n in noises:
                    noise_weight *= F(1 + theta * n, 2)
                mass = F(1, 2) * F(1, 2 ** len(masks)) * noise_weight
                bouquets = []
                for m in range(rows):
                    u = masks[m * (share_count - 1) : (m + 1) * (share_count - 1)]
                    final = s * noises[m] * parity(u)
                    bouquets.append(tuple(u) + (final,))
                atoms.append((s, tuple(bouquets), mass))
    assert sum(mass for _, _, mass in atoms) == 1

    posteriors = []
    for m in range(rows):
        num = defaultdict(F)
        den = defaultdict(F)
        for s, bouquets, mass in atoms:
            key = bouquets[m]
            num[key] += mass * s
            den[key] += mass
        post = {key: num[key] / den[key] for key in den}
        assert all(value == theta * parity(key) for key, value in post.items())
        posteriors.append(post)

        # Every proper share coalition has posterior mean zero.
        for size in range(share_count):
            for idx in combinations(range(share_count), size):
                pnum = defaultdict(F)
                pden = defaultdict(F)
                for s, bouquets, mass in atoms:
                    key = tuple(bouquets[m][i] for i in idx)
                    pnum[key] += mass * s
                    pden[key] += mass
                assert all(pnum[key] / pden[key] == 0 for key in pden)

        # Quadratic strict-convexity cost to H=S is positive but repeats;
        # there is no summability across the nonnested row fields.
        energy = sum(
            mass * post[bouquets[m]] ** 2 for s, bouquets, mass in atoms
        )
        tail_gap = sum(
            mass * (s - post[bouquets[m]]) ** 2
            for s, bouquets, mass in atoms
        )
        assert energy == theta * theta
        assert tail_gap == 1 - theta * theta

    distance = sum(
        mass
        * (posteriors[0][bouquets[0]] - posteriors[1][bouquets[1]]) ** 2
        for _, bouquets, mass in atoms
    )
    assert distance == 2 * theta * theta * (1 - theta * theta)
    assert distance > 0


def check_gaussian_cross_row_nonmonotonicity_ledger():
    # Spectral density w(t)=1+2 sum_n a_n cos(nt), with
    # a_{2k-1}=16^{-k}, a_{2k}=2*16^{-k}.  Its absolute coefficient sum is
    # 1/5, hence w>=3/5.  The corresponding mixing Gaussian process has
    # covariance a_n.  Sign posteriors have spread (2/pi)asin(a_n), so
    # monotonicity of asin makes their convex energy zigzag as a_n does.
    coeffs = []
    for k in range(1, 7):
        coeffs.extend((F(1, 16 ** k), F(2, 16 ** k)))
    assert F(3, 16) / (1 - F(1, 16)) == F(1, 5)
    assert 1 - 2 * F(1, 5) == F(3, 5)
    for k in range(0, len(coeffs), 2):
        assert coeffs[k] < coeffs[k + 1]
        if k + 2 < len(coeffs):
            assert coeffs[k + 1] > coeffs[k + 2]
    # Second moments of the symmetric two-point sign-posterior laws are a
    # strictly increasing function of |a_n|; the alternating inequalities
    # rule out either chronological convex-order direction.


def main():
    check_soft_and_hard_parity()
    check_bregman_martingale_identity()
    check_primitive_arbitrary_shape_compiler()
    check_common_terminal_star_and_noncompact_kernels()
    check_gaussian_cross_row_nonmonotonicity_ledger()
    print("all exact R-683 posterior-transport checks passed")


if __name__ == "__main__":
    main()
