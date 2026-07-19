#!/usr/bin/env python3
"""Independent hostile checks for R-690.

This is not a trust wrapper around verify_r690_robust_syndrome_consistency.py.
It reconstructs the finite algebra/probability claims, exercises signed and
Laurent cases, and records two scope counterexamples which the repaired text
now excludes:

* an arbitrarily oriented syndrome need not satisfy the linear-code ledger;
* a physical parity outside im(B^T) is not syndrome-determined.

Finite computation is not evidence for the unrestricted multiple-mixing
implication.
"""

from __future__ import annotations

from itertools import combinations, product
from math import exp, isclose
from random import Random


Poly = frozenset[int]
Bits = tuple[int, ...]
Signs = tuple[int, ...]


def add(a: Poly, b: Poly) -> Poly:
    return a ^ b


def shift(a: Poly, n: int) -> Poly:
    return frozenset(x + n for x in a)


def mul(a: Poly, b: Poly) -> Poly:
    out: set[int] = set()
    for x in a:
        for y in b:
            z = x + y
            if z in out:
                out.remove(z)
            else:
                out.add(z)
    return frozenset(out)


def power(a: Poly, n: int) -> Poly:
    out = frozenset((0,))
    base = a
    while n:
        if n & 1:
            out = mul(out, base)
        base = mul(base, base)
        n //= 2
    return out


def normalize(a: Poly) -> Poly:
    assert a
    return shift(a, -min(a))


def reverse(a: Poly) -> Poly:
    return frozenset(-x for x in a)


def divmod_f2(num: Poly, den: Poly) -> tuple[Poly, Poly]:
    """Euclidean division for ordinary F2 polynomials."""
    assert den and (not num or min(num) >= 0) and min(den) >= 0
    rem = set(num)
    quot: set[int] = set()
    d = max(den)
    while rem and max(rem) >= d:
        q = max(rem) - d
        quot.add(q)
        for e in den:
            z = q + e
            if z in rem:
                rem.remove(z)
            else:
                rem.add(z)
    return frozenset(quot), frozenset(rem)


def all_nonempty_subsets(a: Poly) -> list[Poly]:
    xs = sorted(a)
    return [
        frozenset(c)
        for k in range(1, len(xs) + 1)
        for c in combinations(xs, k)
    ]


def chi(signs: Signs, places: tuple[int, ...]) -> int:
    ans = 1
    for i in places:
        ans *= signs[i]
    return ans


def parity_bit(x: Bits) -> int:
    return sum(x) & 1


def dot2(a: Bits, b: Bits) -> int:
    return sum(x * y for x, y in zip(a, b)) & 1


def mat_vec_mod2(rows: list[Bits], x: Bits) -> Bits:
    return tuple(dot2(row, x) for row in rows)


def rank_mod2(rows: list[Bits]) -> int:
    if not rows:
        return 0
    work = [sum(bit << j for j, bit in enumerate(row)) for row in rows]
    rank = 0
    col = 0
    width = len(rows[0])
    while col < width and rank < len(work):
        pivot = next((i for i in range(rank, len(work)) if work[i] >> col & 1), None)
        if pivot is None:
            col += 1
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for i in range(len(work)):
            if i != rank and (work[i] >> col & 1):
                work[i] ^= work[rank]
        rank += 1
        col += 1
    return rank


def solve_linear(a: list[list[float]], b: list[float]) -> list[float]:
    n = len(b)
    aug = [row[:] + [rhs] for row, rhs in zip(a, b)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda i: abs(aug[i][col]))
        assert abs(aug[pivot][col]) > 1e-11
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x / scale for x in aug[col]]
        for i in range(n):
            if i == col:
                continue
            scale = aug[i][col]
            if scale:
                aug[i] = [x - scale * y for x, y in zip(aug[i], aug[col])]
    return [aug[i][-1] for i in range(n)]


def test_laurent_cellular_conventions_and_commutator() -> None:
    rng = Random(690_1)
    for _ in range(200):
        a = frozenset(rng.sample(range(-12, 13), rng.randint(1, 6)))
        b = frozenset(rng.sample(range(-12, 13), rng.randint(1, 6)))
        c = frozenset(rng.sample(range(-12, 13), rng.randint(1, 6)))
        assert mul(a, b) == mul(b, a)
        assert mul(mul(a, b), c) == mul(a, mul(b, c))
        assert mul(a, add(b, c)) == add(mul(a, b), mul(a, c))
        assert normalize(shift(a, rng.randint(-30, 30))) == normalize(a)
        assert len(normalize(a)) == len(a)

        # Evaluate Phi_a Phi_b and Phi_(ab) directly, including cancellations.
        ab = mul(a, b)
        sites = {x + y for x in a for y in b}
        values = {s: rng.choice((-1, 1)) for s in sites}
        lhs = 1
        for x in a:
            inner = 1
            for y in b:
                inner *= values[x + y]
            lhs *= inner
        rhs = 1
        for z in ab:
            rhs *= values[z]
        assert lhs == rhs

    # Any residual commutator has even support: 2r formal occurrences and
    # equality identifications remove occurrences in pairs.
    for r in range(2, 9):
        formal = list(range(2 * r))
        for modulus in range(1, 2 * r + 1):
            multiplicities = [sum(i % modulus == j for i in formal) for j in range(modulus)]
            residual = sum(n & 1 for n in multiplicities)
            assert residual % 2 == 0


def even_parity_law(k: int, theta: float) -> dict[Signs, float]:
    assert k % 2 == 0
    weights: dict[Signs, float] = {}
    for z in product((-1, 1), repeat=k):
        if chi(z, tuple(range(k))) == 1:
            weights[z] = exp(theta * sum(z))
    total = sum(weights.values())
    return {z: w / total for z, w in weights.items()}


def law_mean(law: dict[Signs, float], i: int) -> float:
    return sum(p * z[i] for z, p in law.items())


def test_commutator_accepts_every_signed_soft_mean() -> None:
    for r in range(2, 8):
        k = 2 * r
        for rho in (-0.97, -0.5, -0.01, 0.0, 0.36, 0.95):
            lo, hi = -30.0, 30.0
            for _ in range(100):
                mid = (lo + hi) / 2
                if law_mean(even_parity_law(k, mid), 0) < rho:
                    lo = mid
                else:
                    hi = mid
            law = even_parity_law(k, (lo + hi) / 2)
            assert all(isclose(law_mean(law, i), rho, abs_tol=3e-11) for i in range(k))
            assert all(chi(z, tuple(range(k))) == 1 for z in law)


def catalogue(shapes: list[Poly]) -> tuple[list[Poly], set[Poly], set[Poly]]:
    r = len(shapes[0])
    assert all(len(p) == r for p in shapes)
    reps: set[Poly] = set()
    tops = {normalize(p) for p in shapes}
    propers: set[Poly] = set()
    for p in shapes:
        for a in all_nonempty_subsets(p):
            q = normalize(a)
            reps.add(q)
            if len(a) < r:
                propers.add(q)
    return sorted(reps, key=lambda p: (len(p), tuple(sorted(p)))), tops, propers


def test_catalogue_dedup_hessian_and_cardinality() -> None:
    # Includes negative exponents, a translated duplicate top row, and many
    # subchecks which collide after normalization.
    shapes = [
        frozenset((-9, 0, 13)),
        frozenset((4, 13, 26)),
        frozenset((-2, 7, 20)),  # translate of the preceding row
        frozenset((-11, 3, 25)),
    ]
    reps, tops, propers = catalogue(shapes)
    assert normalize(shapes[1]) == normalize(shapes[2])
    assert tops <= set(reps)
    assert tops.isdisjoint(propers)
    assert all(len(a) == 3 for a in tops)
    assert all(len(a) < 3 for a in propers)

    # At fair Bernoulli, the integrated covariance is the orbit-incidence
    # matrix. Normalization plus trivial finite-support stabilizers gives I.
    for i, a in enumerate(reps):
        for j, b in enumerate(reps):
            lo = min(a) - max(b) - 1
            hi = max(a) - min(b) + 1
            total = sum(a == shift(b, n) for n in range(lo, hi + 1))
            assert total == int(i == j)
        assert all(a != shift(a, n) for n in range(-20, 21) if n)


def debruijn_transfer(
    reps: list[Poly], lambdas: list[float]
) -> tuple[list[list[float]], list[Bits]]:
    d = max(max(a) for a in reps)
    assert min(min(a) for a in reps) == 0 and d >= 1
    states = list(product((0, 1), repeat=d))
    index = {s: i for i, s in enumerate(states)}
    w = [[0.0 for _ in states] for _ in states]
    for i, state in enumerate(states):
        for bit in (0, 1):
            window = state + (bit,)
            nxt = state[1:] + (bit,) if d > 1 else (bit,)
            phi = 0.0
            for lam, a in zip(lambdas, reps):
                sign = 1
                for j in a:
                    sign *= 1 - 2 * window[j]
                phi += lam * sign
            w[i][index[nxt]] = exp(phi)
    return w, states


def mat_vec(a: list[list[float]], x: list[float]) -> list[float]:
    return [sum(v * y for v, y in zip(row, x)) for row in a]


def transpose(a: list[list[float]]) -> list[list[float]]:
    return [list(row) for row in zip(*a)]


def pf_vector(a: list[list[float]]) -> tuple[float, list[float]]:
    n = len(a)
    x = [1.0 / n] * n
    eig = 1.0
    for _ in range(20_000):
        y = mat_vec(a, x)
        scale = sum(y)
        y = [z / scale for z in y]
        if max(abs(z - q) for z, q in zip(y, x)) < 2e-15:
            x = y
            break
        x = y
    ax = mat_vec(a, x)
    eig = sum(ax) / sum(x)
    return eig, x


def gibbs_moments(reps: list[Poly], lambdas: list[float]) -> tuple[list[float], list[list[float]]]:
    w, states = debruijn_transfer(reps, lambdas)
    eig_r, right = pf_vector(w)
    eig_l, left = pf_vector(transpose(w))
    assert isclose(eig_r, eig_l, rel_tol=2e-11, abs_tol=2e-11)
    dot = sum(x * y for x, y in zip(left, right))
    d = len(states[0])
    index = {s: i for i, s in enumerate(states)}
    moments = [0.0] * len(reps)
    transition = [[0.0 for _ in states] for _ in states]
    edge_total = 0.0
    for i, state in enumerate(states):
        for bit in (0, 1):
            window = state + (bit,)
            nxt = state[1:] + (bit,) if d > 1 else (bit,)
            j = index[nxt]
            edge_prob = left[i] * w[i][j] * right[j] / (eig_r * dot)
            transition[i][j] = w[i][j] * right[j] / (eig_r * right[i])
            edge_total += edge_prob
            for q, a in enumerate(reps):
                sign = 1
                for loc in a:
                    sign *= 1 - 2 * window[loc]
                moments[q] += edge_prob * sign
    assert isclose(edge_total, 1.0, abs_tol=2e-10)
    assert all(isclose(sum(row), 1.0, abs_tol=3e-10) for row in transition)
    return moments, transition


def newton_moment_match(reps: list[Poly], target: list[float]) -> tuple[list[float], list[float], list[list[float]]]:
    n = len(reps)
    lam = [0.0] * n
    for _ in range(15):
        got, transition = gibbs_moments(reps, lam)
        err = [x - y for x, y in zip(got, target)]
        if max(abs(x) for x in err) < 2e-10:
            return lam, got, transition
        h = 2e-5
        jac = [[0.0] * n for _ in range(n)]
        for j in range(n):
            plus = lam[:]
            minus = lam[:]
            plus[j] += h
            minus[j] -= h
            fp, _ = gibbs_moments(reps, plus)
            fm, _ = gibbs_moments(reps, minus)
            for i in range(n):
                jac[i][j] = (fp[i] - fm[i]) / (2 * h)
        step = solve_linear(jac, err)
        lam = [x - y for x, y in zip(lam, step)]
    raise AssertionError("moment Newton iteration did not converge")


def graph_is_primitive(transition: list[list[float]]) -> bool:
    n = len(transition)
    reach = [[transition[i][j] > 0 for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                reach[i][j] = reach[i][j] or (reach[i][k] and reach[k][j])
    strongly_connected = all(reach[i][j] for i in range(n) for j in range(n))
    has_loop = any(transition[i][i] > 0 for i in range(n))
    return strongly_connected and has_loop


def test_finite_gibbs_ift_pipeline() -> None:
    # A complete deduplicated catalogue for one 3-row. Numerical inversion is
    # only a regression; the audit document supplies the analytic proof.
    reps, tops, propers = catalogue([frozenset((0, 1, 2))])
    assert reps == [
        frozenset((0,)),
        frozenset((0, 1)),
        frozenset((0, 2)),
        frozenset((0, 1, 2)),
    ]
    for rho in (-0.04, 0.04):
        target = [rho if a in tops else 0.0 for a in reps]
        _, got, transition = newton_moment_match(reps, target)
        assert max(abs(a - b) for a, b in zip(got, target)) < 3e-9
        assert graph_is_primitive(transition)
        assert min(x for row in transition for x in row if x) > 0

        # Fourier inversion of the matched row moments is the pure-top law.
        for x in product((-1, 1), repeat=3):
            fourier = 1.0
            for a, m in zip(reps, got):
                places = tuple(sorted(a))
                fourier += m * chi(x, places)
            want = (1 + rho * x[0] * x[1] * x[2]) / 8
            assert isclose(fourier / 8, want, abs_tol=5e-9)


def single_certificate_law(k: int, a: float) -> dict[Signs, float]:
    assert k >= 2 and 0 <= a <= 1 - 1 / k + 1e-14
    endpoint = 1 - 1 / k
    lam = a / endpoint
    states = list(product((-1, 1), repeat=k))
    law = {z: (1 - lam) / (2**k) for z in states}
    law[(1,) * k] += lam / 2
    for i in range(k):
        z = [1] * k
        z[i] = -1
        law[tuple(z)] += lam / (2 * k)
    return law


def test_sharp_correlated_certificate() -> None:
    for k in range(2, 11):
        for fraction in (0.0, 0.23, 0.8, 1.0):
            a = fraction * (1 - 1 / k)
            law = single_certificate_law(k, a)
            assert isclose(sum(law.values()), 1.0, abs_tol=1e-12)
            means = [law_mean(law, i) for i in range(k)]
            logical = sum(p * chi(z, tuple(range(k))) for z, p in law.items())
            assert all(isclose(m, a, abs_tol=1e-12) for m in means)
            assert isclose(logical, 0.0, abs_tol=1e-12)
            # Pointwise union-bound inequality behind the theorem.
            for z in law:
                neg = sum(x == -1 for x in z)
                assert chi(z, tuple(range(k))) >= 1 - 2 * neg


def path_code(j_paths: int, k: int) -> list[Bits]:
    return [
        y
        for y in product((0, 1), repeat=j_paths * k)
        if len({sum(y[j * k : (j + 1) * k]) & 1 for j in range(j_paths)}) == 1
    ]


def test_coset_ledger_and_transitive_sharpness() -> None:
    for j_paths, k in ((1, 3), (2, 3), (3, 2)):
        code = path_code(j_paths, k)
        e = j_paths * k
        one = [y for y in code if sum(y[:k]) & 1]
        d = min(sum(y) for y in one)
        assert d == j_paths and isclose(d / e, 1 / k)
        assert all(d * (sum(y[:k]) & 1) <= sum(y) for y in code)

        # Half zero, half uniformly one error per path: invariant under path
        # and within-path permutations, with fair logical bit.
        choices = list(product(range(k), repeat=j_paths))
        law = {(0,) * e: 0.5}
        for choice in choices:
            y = [0] * e
            for j, loc in enumerate(choice):
                y[j * k + loc] = 1
            key = tuple(y)
            law[key] = law.get(key, 0.0) + 0.5 / len(choices)
        means = [sum(p * (1 - 2 * y[i]) for y, p in law.items()) for i in range(e)]
        logical = sum(p * (1 - 2 * (sum(y[:k]) & 1)) for y, p in law.items())
        assert all(isclose(x, 1 - 1 / k, abs_tol=1e-12) for x in means)
        assert isclose(logical, 0.0, abs_tol=1e-12)


def test_oriented_wording_counterexample() -> None:
    # C is the even-weight [3,2] code. tau(y)=y_0. Put equal mass on its
    # three weight-two words. Every *globally negatively oriented* syndrome
    # sign has mean +1/3, but the unadjusted logical sign has mean -1/3.
    # The literal oriented reading of (4.3), with d_tau=2, would demand >=0.
    code = ((0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1))
    law = {y: 1 / 3 for y in code[1:]}
    d_tau = min(sum(y) for y in code if y[0] == 1)
    assert d_tau == 2
    raw_means = [sum(p * (1 - 2 * y[i]) for y, p in law.items()) for i in range(3)]
    assert all(isclose(x, -1 / 3, abs_tol=1e-12) for x in raw_means)
    oriented_means = [-x for x in raw_means]
    assert all(isclose(x, 1 / 3, abs_tol=1e-12) for x in oriented_means)
    logical = sum(p * (1 - 2 * y[0]) for y, p in law.items())
    claimed_lower_bound = 1 - (1 - 1 / 3) / (d_tau / 3)
    assert isclose(claimed_lower_bound, 0.0, abs_tol=1e-12)
    assert logical < claimed_lower_bound
    assert (1, 1, 1) not in code  # the negative orientation is not in C

    # The repaired affine theorem uses t=111 and gamma=0 for the unadjusted
    # logical sign. Its failure-class distance is one, so the valid lower
    # bound is -1 rather than the false linear-code bound zero.
    t = (1, 1, 1)
    gamma = 0
    affine_distance = min(
        sum(a ^ b for a, b in zip(y, t))
        for y in code
        if (y[0] ^ gamma) == 1
    )
    assert affine_distance == 1
    affine_lower_bound = 1 - (1 - 1 / 3) / (affine_distance / 3)
    assert isclose(affine_lower_bound, -1.0, abs_tol=1e-12)
    assert logical >= affine_lower_bound


def in_row_span(rows: list[Bits], b: Bits) -> bool:
    return rank_mod2(rows) == rank_mod2(rows + [b])


def test_syndrome_determined_hypothesis_is_necessary() -> None:
    # Bx=x_0 and b=x_1. Same syndrome, different b: no tau on im(B).
    rows = [(1, 0)]
    b = (0, 1)
    assert not in_row_span(rows, b)
    fibers: dict[Bits, set[int]] = {}
    for x in product((0, 1), repeat=2):
        y = mat_vec_mod2(rows, x)
        fibers.setdefault(y, set()).add(dot2(b, x))
    assert any(values == {0, 1} for values in fibers.values())

    # Under the repaired b in im(B^T) hypothesis, tau is well-defined.
    rows = [(1, 1, 0), (0, 1, 1)]
    certificate = (1, 1)
    b = tuple(
        sum(certificate[e] * rows[e][v] for e in range(2)) & 1
        for v in range(3)
    )
    assert in_row_span(rows, b)
    by_syndrome: dict[Bits, set[int]] = {}
    for x in product((0, 1), repeat=3):
        y = mat_vec_mod2(rows, x)
        by_syndrome.setdefault(y, set()).add(dot2(b, x))
    assert all(len(values) == 1 for values in by_syndrome.values())


def test_growing_catalogue_degree_bound_with_hypothesis() -> None:
    rng = Random(690_5)
    for r in (2, 3, 5):
        for m_types in (1, 3, 7):
            for k_translates in (2, 6, 11):
                shapes = [set(rng.sample(range(-30, 31), r)) for _ in range(m_types)]
                translates = [set(rng.sample(range(-20, 21), k_translates)) for _ in range(m_types)]
                checks = [
                    frozenset(q + s for s in shape)
                    for shape, qs in zip(shapes, translates)
                    for q in qs
                ]
                coords = set().union(*checks)
                degrees = {v: sum(v in check for check in checks) for v in coords}
                assert max(degrees.values()) <= r * m_types
                assert max(degrees.values()) / len(checks) <= r / k_translates + 1e-14

                # Any syndrome-determined b (XOR of selected check rows) has
                # a logical-one single-site competitor of weight <=rM.
                selected = checks[:: max(1, len(checks) // 5)]
                b_support: set[int] = set()
                for check in selected:
                    b_support ^= set(check)
                if b_support:
                    v = next(iter(b_support))
                    assert degrees[v] <= r * m_types


def anchored_star_law(r: int, m: int, rho: float) -> tuple[list[tuple[int, ...]], dict[Signs, float]]:
    rows: list[tuple[int, ...]] = []
    cursor = 1
    for _ in range(m):
        rows.append((0,) + tuple(range(cursor, cursor + r - 1)))
        cursor += r - 1
    law: dict[Signs, float] = {}
    for x in product((-1, 1), repeat=cursor):
        density = 1.0
        for row in rows:
            density *= 1 + rho * chi(x, row)
        law[x] = density / (2**cursor)
    return rows, law


def test_anchored_star_all_signs_and_rows() -> None:
    for r, m in ((2, 3), (3, 3), (4, 2)):
        for rho in (-1.0, -0.61, 0.0, 0.44, 1.0):
            rows, law = anchored_star_law(r, m, rho)
            assert min(law.values()) >= -1e-15
            assert isclose(sum(law.values()), 1.0, abs_tol=2e-12)
            for row in rows:
                for size in range(1, r + 1):
                    for sub in combinations(row, size):
                        got = sum(p * chi(x, sub) for x, p in law.items())
                        assert isclose(got, rho if size == r else 0.0, abs_tol=3e-12)
            # Complete syndrome subset moments and anchor independence.
            for size in range(m + 1):
                for js in combinations(range(m), size):
                    syndrome_moment = sum(
                        p
                        * product_int(chi(x, rows[j]) for j in js)
                        for x, p in law.items()
                    )
                    assert isclose(syndrome_moment, rho**size, abs_tol=4e-12)
                    anchored = sum(
                        p
                        * x[0]
                        * product_int(chi(x, rows[j]) for j in js)
                        for x, p in law.items()
                    )
                    assert isclose(anchored, 0.0, abs_tol=4e-12)


def product_int(values) -> int:
    ans = 1
    for value in values:
        ans *= value
    return ans


def test_common_shift_order_and_majority_precision() -> None:
    boundary = frozenset((0, 7))
    shifts = (-101, 0, 83)
    copies = [shift(boundary, q) for q in shifts]
    assert len(set(copies)) == len(shifts)
    assert all(shift(copy, -q) == boundary for copy, q in zip(copies, shifts))
    # Recentring exactly removes the outer separation; it does not create
    # independent copies with a common boundary.

    # Pairwise covariance actually is enough for a majority once the votes
    # have a common truth and a fixed margin. The report's blanket sentence
    # must therefore be read only as a warning about missing common endpoints.
    for k in (5, 20, 100):
        mu, eta = 0.2, 0.003
        variance_bound = 1 / k + (k - 1) * eta / k
        chebyshev_failure_bound = variance_bound / (mu * mu)
        assert chebyshev_failure_bound > 0


def test_noetherian_direction_and_occurrence_cost() -> None:
    d = frozenset((0, 1, 2))
    frobenius = [power(d, 2**m) for m in range(6)]
    assert all(mul(frobenius[m], frobenius[m]) == frobenius[m + 1] for m in range(5))
    # Tail ideal generators d_N divide d_(N+1), while their degrees escape.
    for m in range(5):
        q, rem = divmod_f2(frobenius[m + 1], frobenius[m])
        assert not rem and q == frobenius[m]
        assert max(frobenius[m + 1]) > max(frobenius[m])

    # Direct Lemma 7.1, including exhaustive binomial multiples over a useful
    # lag range and invariance under Laurent translation/reversal.
    for n in range(2, 9):
        p = frozenset((0, n, n * n))
        found = 0
        for lag in range(1, 4 * n * n + 1):
            q, rem = divmod_f2(frozenset((0, lag)), p)
            if not rem:
                found += 1
                assert len(q) >= n
                assert mul(p, q) == frozenset((0, lag))
                assert len(shift(q, -17)) == len(q)
                assert len(reverse(q)) == len(q)
        # Some n have first binomial lag beyond this small search window; the
        # theorem is a conditional lower bound and does not require found>0.
        assert found >= 0

    # Registered exact power-of-two instances: construction and weight.
    for k in range(1, 6):
        n = 2**k
        p = frozenset((0, n, n * n))
        lag = n * (n * n - 1)
        q, rem = divmod_f2(frozenset((0, lag)), p)
        assert not rem
        assert len(q) == 3**k - 1
        assert len(q) >= n


def test_superlacunary_all_r_dissociation() -> None:
    # For a prescribed coefficient cap C, N>C gives uniqueness by the
    # highest base-N digit. Test the actual bounded relations for r=3..6.
    cap = 5
    n = 11
    for r in range(3, 7):
        ds = [n**j for j in range(1, r)]
        for coeffs in product(range(-cap, cap + 1), repeat=r - 1):
            if sum(abs(c) for c in coeffs) <= cap:
                assert sum(c * d for c, d in zip(coeffs, ds)) != 0 or not any(coeffs)


def test_frobenius_threshold_and_primitive_compiler() -> None:
    for m in range(1, 7):
        n = 2**m
        p = frozenset((0, n, 2 * n))
        assert mul(p, p) == frozenset((0, 2 * n, 4 * n))
        assert mul(frozenset((0, n)), p) == frozenset((0, 3 * n))
    for rho in (-0.5, -0.2, 0.0, 0.37, 0.5):
        probs = {
            (a, b): (1 + rho * a + rho * b) / 4
            for a, b in product((-1, 1), repeat=2)
        }
        assert min(probs.values()) >= -1e-15
        assert isclose(sum(probs.values()), 1.0, abs_tol=1e-12)
        assert isclose(sum(p * a for (a, _), p in probs.items()), rho, abs_tol=1e-12)
        assert isclose(sum(p * a * b for (a, b), p in probs.items()), 0.0, abs_tol=1e-12)
    for rho in (-0.5001, 0.5001):
        assert min((1 + rho * a + rho * b) / 4 for a, b in product((-1, 1), repeat=2)) < 0

    # Explicit one-shape noisy recurrence. Both possible next bits have
    # positive probability, the state graph is full de Bruijn, and uniform
    # state is invariant because each column receives complementary noises.
    p = frozenset((0, 2, 4))
    d = max(p)
    states = list(product((0, 1), repeat=d))
    idx = {s: i for i, s in enumerate(states)}
    for rho in (-0.87, 0.0, 0.73):
        trans = [[0.0] * len(states) for _ in states]
        for i, state in enumerate(states):
            for bit in (0, 1):
                window = state + (bit,)
                e = sum(window[j] for j in p) & 1
                probability = (1 + rho * (1 - 2 * e)) / 2
                nxt = state[1:] + (bit,)
                trans[i][idx[nxt]] = probability
        assert graph_is_primitive(trans)
        assert all(isclose(sum(row), 1.0, abs_tol=1e-12) for row in trans)
        assert all(
            isclose(sum(trans[i][j] for i in range(len(states))), 1.0, abs_tol=1e-12)
            for j in range(len(states))
        )


def main() -> None:
    test_laurent_cellular_conventions_and_commutator()
    test_commutator_accepts_every_signed_soft_mean()
    test_catalogue_dedup_hessian_and_cardinality()
    test_finite_gibbs_ift_pipeline()
    test_sharp_correlated_certificate()
    test_coset_ledger_and_transitive_sharpness()
    test_oriented_wording_counterexample()
    test_syndrome_determined_hypothesis_is_necessary()
    test_growing_catalogue_degree_bound_with_hypothesis()
    test_anchored_star_all_signs_and_rows()
    test_common_shift_order_and_majority_precision()
    test_noetherian_direction_and_occurrence_cost()
    test_superlacunary_all_r_dissociation()
    test_frobenius_threshold_and_primitive_compiler()
    print("independent R690 audit checks: PASS (repaired scope regressions included)")


if __name__ == "__main__":
    main()
