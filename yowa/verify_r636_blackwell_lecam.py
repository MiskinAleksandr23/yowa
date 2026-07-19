#!/usr/bin/env python3
"""Finite checks for R-636's Blackwell--Le Cam ledgers.

The script uses only finite probability tables and the Python standard
library.  It checks constants and identities; it does not simulate an
escaping off-diagonal counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations, product
from math import log
from random import Random


TOL = 2.0e-11


def close(a: float, b: float, tol: float = TOL) -> None:
    if abs(a - b) > tol:
        raise AssertionError(f"{a!r} != {b!r} (error {abs(a-b)!r})")


def normalize(w):
    z = sum(w.values())
    return {x: a / z for x, a in w.items() if a}


def tv(p, q) -> float:
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(x, 0.0) - q.get(x, 0.0)) for x in keys)


def marginal(p, fn):
    out = defaultdict(float)
    for x, a in p.items():
        out[fn(x)] += a
    return dict(out)


def condition(p, pred):
    return normalize({x: a for x, a in p.items() if pred(x)})


def entropy(p) -> float:
    return -sum(a * log(a) for a in p.values() if a > 0.0)


def mutual_information(pxy) -> float:
    px = marginal(pxy, lambda z: z[0])
    py = marginal(pxy, lambda z: z[1])
    ans = 0.0
    for (x, y), a in pxy.items():
        if a:
            ans += a * log(a / (px[x] * py[y]))
    return ans


def cmi(pabc) -> float:
    pac = marginal(pabc, lambda z: (z[0], z[2]))
    pbc = marginal(pabc, lambda z: (z[1], z[2]))
    pc = marginal(pabc, lambda z: z[2])
    return entropy(pac) + entropy(pbc) - entropy(pc) - entropy(pabc)


def total_correlation(p_rows, row_count: int) -> float:
    return sum(
        entropy(marginal(p_rows, lambda z, j=j: z[j]))
        for j in range(row_count)
    ) - entropy(p_rows)


def powerset(indices):
    indices = tuple(indices)
    for n in range(len(indices) + 1):
        yield from combinations(indices, n)


def noisy_parity_law(share_count: int, rho: float):
    law = {}
    for s in (-1, 1):
        for ys in product((-1, 1), repeat=share_count):
            parity = 1
            for y in ys:
                parity *= y
            law[(s, ys)] = (1.0 + rho * s * parity) / (2 ** (share_count + 1))
    return law


def conditional_share_law(joint, secret, subset):
    selected = condition(joint, lambda z: z[0] == secret)
    return marginal(selected, lambda z: tuple(z[1][i] for i in subset))


def test_noisy_parity_and_deficiency():
    share_count = 3
    rho = 0.6
    law = noisy_parity_law(share_count, rho)
    close(sum(law.values()), 1.0)

    full = tuple(range(share_count))
    q0 = conditional_share_law(law, -1, full)
    q1 = conditional_share_law(law, 1, full)
    close(tv(q0, q1), abs(rho))

    for subset in powerset(full):
        if len(subset) < share_count:
            qm = conditional_share_law(law, -1, subset)
            qp = conditional_share_law(law, 1, subset)
            close(tv(qm, qp), 0.0)

    # The midpoint realizes delta(U,E)=TV(Q0,Q1)/2.
    midpoint = {x: 0.5 * (q0[x] + q1[x]) for x in q0}
    close(tv(midpoint, q0), abs(rho) / 2.0)
    close(tv(midpoint, q1), abs(rho) / 2.0)

    # Posterior identity for p=1/2.
    mixture = marginal(law, lambda z: z[1])
    posterior = {}
    for y in mixture:
        posterior[y] = law[(1, y)] / mixture[y]
    mean_abs = sum(mixture[y] * abs(posterior[y] - 0.5) for y in mixture)
    close(mean_abs, 0.5 * abs(rho))
    close(tv(q0, q1), mean_abs / (2.0 * 0.5 * 0.5))
    close((1.0 - tv(q0, q1)) / 2.0, (1.0 - abs(rho)) / 2.0)

    # A tensor of the individually trivial share experiments is trivial,
    # while the actual joint has separation rho.  Lemma 4.1 gives rho/2.
    individual_tensor_separation = 0.0
    copula_deficiency_lower_bound = (
        tv(q0, q1) - individual_tensor_separation
    ) / 2.0
    close(copula_deficiency_lower_bound, abs(rho) / 2.0)


def test_hard_common_seed_xor():
    # S and U are independent; Y1=U and Y2=S xor U.
    law = {
        (s, (u, s ^ u)): 0.25
        for s in (0, 1)
        for u in (0, 1)
    }
    for subset in [(), (0,), (1,)]:
        q0 = conditional_share_law(law, 0, subset)
        q1 = conditional_share_law(law, 1, subset)
        close(tv(q0, q1), 0.0)
    q0 = conditional_share_law(law, 0, (0, 1))
    q1 = conditional_share_law(law, 1, (0, 1))
    close(tv(q0, q1), 1.0)


def test_nested_posterior_deficiency_constant():
    # B is the fine observation. A groups B into two cells.
    mb = {0: 0.1, 1: 0.2, 2: 0.3, 3: 0.4}
    zb = {0: 0.05, 1: 0.35, 2: 0.65, 3: 0.80}
    p = sum(mb[b] * zb[b] for b in mb)
    group = {0: 0, 1: 0, 2: 1, 3: 1}
    ma = defaultdict(float)
    za_num = defaultdict(float)
    for b in mb:
        a = group[b]
        ma[a] += mb[b]
        za_num[a] += mb[b] * zb[b]
    za = {a: za_num[a] / ma[a] for a in ma}

    # True fine conditional laws.
    q1b = {b: mb[b] * zb[b] / p for b in mb}
    q0b = {b: mb[b] * (1.0 - zb[b]) / (1.0 - p) for b in mb}

    # The parameter-independent reconstruction K(b|a)=M(b|a).
    k = {(a, b): (mb[b] / ma[a] if group[b] == a else 0.0)
         for a in ma for b in mb}
    q1a = {a: ma[a] * za[a] / p for a in ma}
    q0a = {a: ma[a] * (1.0 - za[a]) / (1.0 - p) for a in ma}
    sim1 = {b: sum(q1a[a] * k[(a, b)] for a in ma) for b in mb}
    sim0 = {b: sum(q0a[a] * k[(a, b)] for a in ma) for b in mb}

    posterior_l1 = sum(mb[b] * abs(zb[b] - za[group[b]]) for b in mb)
    close(tv(q1b, sim1), posterior_l1 / (2.0 * p))
    close(tv(q0b, sim0), posterior_l1 / (2.0 * (1.0 - p)))
    assert max(tv(q1b, sim1), tv(q0b, sim0)) <= (
        posterior_l1 / (2.0 * min(p, 1.0 - p)) + TOL
    )


def test_common_secret_tc_identity():
    # Three conditionally iid BSC observations about one fair secret.
    rho = 0.45
    flip = (1.0 - rho) / 2.0
    k = 3
    law = {}
    for s in (0, 1):
        for bs in product((0, 1), repeat=k):
            prob = 0.5
            for b in bs:
                prob *= (1.0 - flip) if b == s else flip
            law[(s, bs)] = prob

    pb = marginal(law, lambda z: z[1])
    tc_b = total_correlation(pb, k)
    # Conditional TC is zero by construction.
    tc_cond = 0.0
    sum_i = sum(
        mutual_information(marginal(law, lambda z, j=j: (z[0], z[1][j])))
        for j in range(k)
    )
    i_all = mutual_information(marginal(law, lambda z: (z[0], z[1])))
    close(tc_b - tc_cond, sum_i - i_all)
    assert tc_b + TOL >= sum_i - log(2.0)


def test_tc_cmi_translation_identity():
    # An arbitrary strictly positive law on k row tuples.  The identities
    # are purely entropic and do not require an actual mixing construction.
    rng = Random(636)
    k = 3
    row_alphabet = tuple(product((0, 1), repeat=3))  # roles A,B,C
    weights = {}
    for rows in product(row_alphabet, repeat=k):
        # Positive, reproducible, mildly correlated weights.
        parity = sum(row[0] ^ row[1] ^ row[2] for row in rows) % 2
        weights[rows] = 0.5 + rng.random() + 0.15 * parity
    p = normalize(weights)
    gamma = total_correlation(p, k)

    def role_rows(rows, indices):
        return tuple(tuple(row[i] for i in indices) for row in rows)

    a, b, c = (0,), (1,), (2,)
    p_ac = marginal(p, lambda rows: role_rows(rows, a + c))
    p_bc = marginal(p, lambda rows: role_rows(rows, b + c))
    p_c = marginal(p, lambda rows: role_rows(rows, c))
    p_abc = p
    tc_ac = total_correlation(p_ac, k)
    tc_bc = total_correlation(p_bc, k)
    tc_c = total_correlation(p_c, k)
    tc_abc = gamma
    for value in (tc_ac, tc_bc, tc_c):
        assert -TOL <= value <= gamma + TOL

    global_abc = marginal(
        p,
        lambda rows: (
            tuple(row[0] for row in rows),
            tuple(row[1] for row in rows),
            tuple(row[2] for row in rows),
        ),
    )
    lhs = cmi(global_abc)
    one_row_sum = 0.0
    for j in range(k):
        one = marginal(p, lambda rows, j=j: rows[j])
        one_row_sum += cmi(one)
    rhs = one_row_sum - tc_ac - tc_bc + tc_c + tc_abc
    close(lhs, rhs, 5.0e-10)
    assert abs(lhs - one_row_sum) <= 2.0 * gamma + 5.0e-10


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n))
             for j in range(n)] for i in range(n)]


def test_homogeneous_noisy_recurrence():
    # Shape F={0,1,2}: X_{t+2}=xi_t xor X_t xor X_{t+1}.
    rho = 0.6
    noise = {0: (1.0 + rho) / 2.0, 1: (1.0 - rho) / 2.0}
    states = tuple(product((0, 1), repeat=2))
    index = {x: i for i, x in enumerate(states)}
    trans = [[0.0] * len(states) for _ in states]
    for state in states:
        x0, x1 = state
        for xi, prob in noise.items():
            x2 = xi ^ x0 ^ x1
            trans[index[state]][index[(x1, x2)]] += prob
    for row in trans:
        close(sum(row), 1.0)
    for j in range(len(states)):
        close(sum(trans[i][j] for i in range(len(states))), 1.0)

    # A finite power is strictly positive: the register chain is primitive.
    power = trans
    for _ in range(1, 8):
        if min(min(row) for row in power) > 0.0:
            break
        power = matmul(power, trans)
    else:
        raise AssertionError("recurrence register did not become positive")

    row_law = defaultdict(float)
    for x0, x1 in states:
        for xi, prob in noise.items():
            x2 = xi ^ x0 ^ x1
            row_law[(x0, (x1, x2))] += 0.25 * prob
    for subset in [(), (0,), (1,)]:
        q0 = conditional_share_law(row_law, 0, subset)
        q1 = conditional_share_law(row_law, 1, subset)
        close(tv(q0, q1), 0.0)
    q0 = conditional_share_law(row_law, 0, (0, 1))
    q1 = conditional_share_law(row_law, 1, (0, 1))
    close(tv(q0, q1), rho)

    # Two overlapping constraints cancel their shared internal symbols:
    # X0 xor X3 = xi0 xor xi1.  The endpoint BSC bias is rho^2.
    endpoints = defaultdict(float)
    for x0, x1 in states:
        for xi0, p0 in noise.items():
            x2 = xi0 ^ x0 ^ x1
            for xi1, p1 in noise.items():
                x3 = xi1 ^ x1 ^ x2
                assert (x0 ^ x3) == (xi0 ^ xi1)
                endpoints[(x0, (x3,))] += 0.25 * p0 * p1
    e0 = conditional_share_law(endpoints, 0, (0,))
    e1 = conditional_share_law(endpoints, 1, (0,))
    close(tv(e0, e1), rho ** 2)

    # Explicit BSC(rho) followed by BSC(rho) equals BSC(rho^2).
    first_flip = (1.0 - rho) / 2.0
    composed_flip = 2.0 * first_flip * (1.0 - first_flip)
    close(1.0 - 2.0 * composed_flip, rho ** 2)


def main():
    tests = [
        test_noisy_parity_and_deficiency,
        test_hard_common_seed_xor,
        test_nested_posterior_deficiency_constant,
        test_common_secret_tc_identity,
        test_tc_cmi_translation_identity,
        test_homogeneous_noisy_recurrence,
    ]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"PASS all {len(tests)} R-636 finite checks")


if __name__ == "__main__":
    main()

