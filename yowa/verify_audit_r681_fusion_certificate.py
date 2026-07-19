#!/usr/bin/env python3
"""Independent exact audit checks for R-681.

This deliberately does not import the primary verifier.  It exhausts small
probability models, deterministic stopped trees, positive rectangle unions,
and signed-gap Markov redirections using only integers and Fraction.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from json import dumps
from pathlib import Path


SIGNS = (-1, 1)


def tv(p, q):
    keys = set(p) | set(q)
    return sum((abs(p.get(x, F(0)) - q.get(x, F(0))) for x in keys), F(0)) / 2


def binary_pi_law(r, rho):
    q = {}
    lam = {}
    for x in product(SIGNS, repeat=r):
        h = 1
        for y in x:
            h *= y
        q[x] = F(1, 2**r)
        lam[x] = F(1, 2**r) * (1 + rho * h)
    assert sum(q.values(), F(0)) == sum(lam.values(), F(0)) == 1
    assert min(lam.values()) >= 0
    return lam, q


def marginal(law, coordinates):
    out = {}
    for x, mass in law.items():
        key = tuple(x[i] for i in coordinates)
        out[key] = out.get(key, F(0)) + mass
    return out


def mass(law, event):
    return sum((p for x, p in law.items() if x in event), F(0))


def audit_pi_rectangles(ledger):
    cases = []
    subsets = (frozenset(), frozenset((-1,)), frozenset((1,)), frozenset(SIGNS))
    for r in (3, 4):
        for rho in (F(-1), F(-3, 5), F(0), F(2, 3), F(1)):
            lam, qlaw = binary_pi_law(r, rho)
            for k in range(r):
                coords = tuple(i for i in range(r) if i != k)
                assert marginal(lam, coords) == marginal(qlaw, coords)
            checked = 0
            equalities = 0
            for bs in product(subsets, repeat=r):
                event = frozenset(x for x in qlaw if all(x[i] in bs[i] for i in range(r)))
                lm = mass(lam, event)
                qm = mass(qlaw, event)
                assert lm**r <= qm ** (r - 1)
                equalities += int(lm**r == qm ** (r - 1))
                checked += 1
            cases.append({"r": r, "rho": str(rho), "rectangles": checked, "equalities": equalities})
    ledger["pi_rectangles"] = cases


def disjoint_rectangle_unions():
    """Binary three-role events supplied with a cover by at most two rectangles."""
    nonempty = (frozenset((-1,)), frozenset((1,)), frozenset(SIGNS))
    rects = []
    for bs in product(nonempty, repeat=3):
        event = frozenset(x for x in product(SIGNS, repeat=3) if all(x[i] in bs[i] for i in range(3)))
        rects.append(event)
    # The empty accept event is represented with the harmless cap L=1; it
    # exercises the zero-denominator convention in the robust inequality.
    represented = {(frozenset(), 1)} | {(rects[i], 1) for i in range(len(rects))}
    for i, j in combinations(range(len(rects)), 2):
        if rects[i].isdisjoint(rects[j]):
            represented.add((rects[i] | rects[j], 2))
    return tuple(sorted(represented, key=lambda z: (z[1], len(z[0]), tuple(sorted(z[0])))))


def audit_leaf_integration_and_errors(ledger):
    lam, qlaw = binary_pi_law(3, F(3, 4))
    unions = disjoint_rectangle_unions()
    deterministic = []
    for event, leaf_cap in unions:
        lm, qm = mass(lam, event), mass(qlaw, event)
        assert lm**3 <= leaf_cap * qm**2
        deterministic.append((event, leaf_cap, lm, qm))

    # Exhaust robust classification errors against every target event.
    cube = tuple(qlaw)
    targets = tuple(
        frozenset(cube[j] for j in range(len(cube)) if (mask >> j) & 1)
        for mask in range(2 ** len(cube))
    )
    robust = 0
    zero_denominator = 0
    for accept, leaf_cap, _, _ in deterministic:
        for target in targets:
            e_lam = mass(lam, accept ^ target)
            e_q = mass(qlaw, accept ^ target)
            numerator = max(F(0), mass(lam, target) - e_lam) ** 3
            denominator = (mass(qlaw, target) + e_q) ** 2
            if denominator:
                assert numerator <= leaf_cap * denominator
            else:
                assert numerator == 0
                zero_denominator += 1
            robust += 1

    # Random-seed integration: each seed classifier has <=2 leaves.
    two_leaf = [z for z in deterministic if z[1] <= 2]
    mixed = 0
    sample = two_leaf[:: max(1, len(two_leaf) // 40)]
    for a in sample:
        for b in sample:
            for w in (F(1, 5), F(1, 2), F(4, 5)):
                alpha_l = w * a[2] + (1 - w) * b[2]
                alpha_q = w * a[3] + (1 - w) * b[3]
                assert alpha_l**3 <= 2 * alpha_q**2
                mixed += 1
    ledger["leaf_integration"] = {
        "represented_unions": len(unions),
        "robust_pairs": robust,
        "zero_denominator_cases": zero_denominator,
        "random_seed_mixtures": mixed,
    }


@lru_cache(maxsize=None)
def stopped_trees(remaining):
    """All deterministic one-bit-role stopped trees as output/full vectors."""
    remaining = tuple(remaining)
    points = tuple(product(SIGNS, repeat=len(remaining)))
    full_on_stop = not remaining
    records = {
        (tuple(0 for _ in points), tuple(int(full_on_stop) for _ in points)),
        (tuple(1 for _ in points), tuple(int(full_on_stop) for _ in points)),
    }
    if not remaining:
        return tuple(records)
    for pos, role in enumerate(remaining):
        child_roles = remaining[:pos] + remaining[pos + 1 :]
        children = stopped_trees(child_roles)
        child_points = tuple(product(SIGNS, repeat=len(child_roles)))
        child_index = {x: i for i, x in enumerate(child_points)}
        for left in children:
            for right in children:
                outs, fulls = [], []
                for x in points:
                    reduced = x[:pos] + x[pos + 1 :]
                    idx = child_index[reduced]
                    child = left if x[pos] == -1 else right
                    outs.append(child[0][idx])
                    fulls.append(child[1][idx])
                records.add((tuple(outs), tuple(fulls)))
    return tuple(records)


def vector_expectation(law, vector):
    return sum((law[x] * vector[i] for i, x in enumerate(product(SIGNS, repeat=3))), F(0))


def audit_stopped_tree_bound(ledger):
    trees = stopped_trees((0, 1, 2))
    qlaw = {x: F(1, 8) for x in product(SIGNS, repeat=3)}
    laws = []
    for rho in (F(-1), F(-2, 5), F(2, 3), F(1)):
        laws.append((f"pi_{rho}", binary_pi_law(3, rho)[0]))
    # An approximate-PI counterstress with nonzero pair-face errors.
    point = (-1, 1, -1)
    perturbed = {x: F(3, 4) * binary_pi_law(3, F(1, 2))[0][x] + F(1, 4) * int(x == point) for x in qlaw}
    laws.append(("point_perturbation", perturbed))

    checked = 0
    for label, law in laws:
        face_sum = F(0)
        for i in range(3):
            coords = tuple(j for j in range(3) if j != i)
            face_sum += tv(marginal(law, coords), marginal(qlaw, coords))
        for out, full in trees:
            gap = abs(vector_expectation(law, out) - vector_expectation(qlaw, out))
            h = vector_expectation(law, full) + vector_expectation(qlaw, full)
            assert gap <= h / 2 + face_sum
            checked += 1
    # Convex randomized mixtures preserve the same bound.
    sample = trees[:: max(1, len(trees) // 64)]
    lam = laws[2][1]
    randomized = 0
    for a, b in zip(sample, reversed(sample)):
        for w in (F(1, 7), F(1, 2), F(6, 7)):
            out_gap = abs(
                w * vector_expectation(lam, a[0]) + (1 - w) * vector_expectation(lam, b[0])
                - w * vector_expectation(qlaw, a[0]) - (1 - w) * vector_expectation(qlaw, b[0])
            )
            h = (
                w * vector_expectation(lam, a[1]) + (1 - w) * vector_expectation(lam, b[1])
                + w * vector_expectation(qlaw, a[1]) + (1 - w) * vector_expectation(qlaw, b[1])
            )
            assert out_gap <= h / 2
            randomized += 1
    ledger["stopped_trees"] = {"distinct_trees": len(trees), "law_tree_pairs": checked, "randomized": randomized}


def rank_q(matrix):
    a = [[F(x) for x in row] for row in matrix]
    rank = 0
    for col in range(len(a[0]) if a else 0):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][col]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][col]:
                scale = a[i][col]
                a[i] = [x - scale * y for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def audit_hard_parity(ledger):
    cases = []
    for r in (3, 4):
        for length in (1, 2):
            words = tuple(product(SIGNS, repeat=length))
            support = frozenset(
                xs for xs in product(words, repeat=r)
                if all(__import__("math").prod(xs[i][ell] for i in range(r)) == 1 for ell in range(length))
            )
            # Exhaust every nonempty rectangle and prove that a support
            # rectangle is a singleton; hence positive cover is |support|.
            subsets = tuple(
                frozenset(words[j] for j in range(len(words)) if (mask >> j) & 1)
                for mask in range(1, 2 ** len(words))
            )
            contained = 0
            for bs in product(subsets, repeat=r):
                rect = frozenset(product(*bs))
                if rect <= support:
                    assert len(rect) == 1
                    contained += 1
            rows = []
            remotes = tuple(product(words, repeat=r - 1))
            for first in words:
                rows.append([int((first,) + remote in support) for remote in remotes])
            assert rank_q(rows) == 2**length
            assert len(support) == 2 ** ((r - 1) * length)
            cases.append({"r": r, "L": length, "support": len(support), "support_rectangles": contained, "rank": rank_q(rows)})
    ledger["hard_parity"] = cases


def transition(a, b, gap, stay=F(3, 4)):
    theta = 2 * stay - 1
    return (1 + (theta**gap) * a * b) / 2


def observed_path_law(times):
    times = tuple(sorted(set(times)))
    out = {}
    for values in product(SIGNS, repeat=len(times)):
        p = F(1, 2)
        for i in range(1, len(times)):
            p *= transition(values[i - 1], values[i], times[i] - times[i - 1])
        out[values] = p
    return out


def block_pair_markov(radius, d):
    left_times = tuple(range(-radius, radius + 1))
    right_times = tuple(d + u for u in left_times)
    times = tuple(sorted(set(left_times + right_times)))
    paths = observed_path_law(times)
    pair = {}
    for values, p in paths.items():
        assignment = dict(zip(times, values))
        key = (tuple(assignment[u] for u in left_times), tuple(assignment[u] for u in right_times))
        pair[key] = pair.get(key, F(0)) + p
    one = {}
    for values, p in observed_path_law(left_times).items():
        one[values] = p
    independent = {(a, b): pa * pb for a, pa in one.items() for b, pb in one.items()}
    return pair, independent


def audit_signed_markov_redirection(ledger):
    cases = []
    theta = F(1, 2)
    for radius in (0, 1, 2):
        for d in tuple(range(-8, -2 * radius)) + tuple(range(2 * radius + 1, 9)):
            pair, independent = block_pair_markov(radius, d)
            beta = tv(pair, independent)
            assert beta == abs(theta) ** (abs(d) - 2 * radius) / 2
            mirror = tv(*block_pair_markov(radius, -d))
            assert beta == mirror
            # A nonlinear classifier is a data-processing counterstress.
            accept = lambda key: key[0][0] * key[1][-1] == 1 and key[0][-1] == 1
            pp = sum((p for key, p in pair.items() if accept(key)), F(0))
            pq = sum((p for key, p in independent.items() if accept(key)), F(0))
            assert abs(pp - pq) <= beta
            cases.append({"R": radius, "d": d, "beta": str(beta), "classifier_gap": str(abs(pp - pq))})

    # Address identity for arbitrary signed/interlaced roots and offsets.
    identities = 0
    for roots in ((-19, 4, 31), (37, -8, 5), (-27, 18, -3, 42)):
        for j in range(len(roots)):
            for k in range(len(roots)):
                if j == k:
                    continue
                d = roots[k] - roots[j]
                for u in range(-3, 4):
                    assert roots[j] + d + u == roots[k] + u
                    identities += 1
    ledger["markov_redirection"] = {"cases": cases, "signed_address_identities": identities}


def audit_factor_mass_and_diagonal(ledger):
    # Pushforward can lose but cannot create singular mass.  Q lives on a,b;
    # half of sigma is kept singular by the factor and half is merged into a.
    q = {"a": F(1, 3), "b": F(2, 3), "c": F(0), "d": F(0), "e": F(0)}
    sigma = {"a": F(0), "b": F(0), "c": F(1, 2), "d": F(1, 6), "e": F(1, 3)}
    s = F(3, 5)
    lam = {x: (1 - s) * q[x] + s * sigma[x] for x in q}
    identity_gamma = sum((lam[x] for x in q if q[x] == 0), F(0))
    assert identity_gamma == tv(lam, q) == s
    factor = {"a": 0, "b": 1, "c": 2, "d": 0, "e": 1}
    def push(law):
        out = {}
        for x, p in law.items():
            out[factor[x]] = out.get(factor[x], F(0)) + p
        return out
    qbar, lbar = push(q), push(lam)
    singular_outputs = [z for z in lbar if qbar.get(z, 0) == 0]
    gamma = sum((lbar[z] for z in singular_outputs), F(0))
    assert gamma == s / 2 <= s
    assert tv(lbar, qbar) == gamma
    assert max(abs(lbar.get(z, 0) - qbar.get(z, 0)) for z in set(lbar) | set(qbar)) <= gamma

    # Synthetic legal slow diagonal: fixed-q errors vanish, while q(m)->oo.
    samples = []
    for m in (10, 100, 1000, 10000, 100000):
        qindex = 1
        while (qindex + 1) ** 3 <= m:
            qindex += 1
        while qindex**3 > m:
            qindex -= 1
        err = F(qindex, m)
        assert qindex**3 <= m
        assert err <= F(1, qindex**2)
        samples.append((m, qindex, str(err)))
    ledger["factor_and_diagonal"] = {
        "s": str(s),
        "identity_singular_mass": str(identity_gamma),
        "factor_singular_mass": str(gamma),
        "slow_samples": samples,
    }


def main():
    ledger = {}
    audit_pi_rectangles(ledger)
    audit_leaf_integration_and_errors(ledger)
    audit_stopped_tree_bound(ledger)
    audit_hard_parity(ledger)
    audit_signed_markov_redirection(ledger)
    audit_factor_mass_and_diagonal(ledger)
    encoded = dumps(ledger, sort_keys=True, separators=(",", ":")).encode()
    print("all independent R-681 audit checks passed")
    print("ledger_sha256", sha256(encoded).hexdigest())
    print("source_sha256", sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
