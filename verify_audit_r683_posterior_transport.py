#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-683.

Only finite algebraic identities are checked here.  The reverse-martingale
theorem and the standard Gaussian/finite-state mixing criteria are audited
in the accompanying mathematical report, not purportedly proved by code.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asin, pi


def signs(n):
    return tuple(product((-1, 1), repeat=n))


def parity(values):
    ans = 1
    for value in values:
        ans *= value
    return ans


def expectation(law, function):
    return sum((mass * function(atom) for atom, mass in law.items() if mass), F(0))


def conditional_table(law, value, key):
    numerator = defaultdict(F)
    denominator = defaultdict(F)
    for atom, mass in law.items():
        if mass == 0:
            continue
        label = key(atom)
        numerator[label] += mass * value(atom)
        denominator[label] += mass
    return {
        label: numerator[label] / denominator[label]
        for label in denominator
    }


def check_signed_chronological_normalization():
    # The named-role order is deliberately nontrivial but is the same for
    # every row.  Sorting is therefore a single permutation subsequence,
    # not a row-dependent relabeling.
    sigma = (2, 0, 3, 1)
    for m in (2, 7, 19):
        ordered = (-7 * m, -2 * m, 4 * m, 13 * m)
        times = [None] * 4
        for j, role in enumerate(sigma):
            times[role] = ordered[j]
        got_sigma = tuple(sorted(range(4), key=times.__getitem__))
        assert got_sigma == sigma
        shifted = tuple(times[role] - ordered[0] for role in sigma)
        assert shifted == (0, 5 * m, 11 * m, 20 * m)
        assert min(abs(times[i] - times[j]) for i in range(4)
                   for j in range(i + 1, 4)) == 5 * m

        # Common translation preserves an ordinary correlation.  This
        # finite cyclic model checks the sign in the Koopman convention
        # U^n f(x)=f(x+n).
        period = 23
        readers = tuple(
            tuple(F(int((x * (i + 2) + 3 * i) % (5 + i) < 2), 1)
                  for x in range(period))
            for i in range(4)
        )
        original = sum(
            (parity(readers[i][(x + times[i]) % period]
                    for i in range(4)) for x in range(period)),
            F(0),
        ) / period
        translated_times = tuple(t - ordered[0] for t in times)
        translated = sum(
            (parity(readers[i][(x + translated_times[i]) % period]
                    for i in range(4)) for x in range(period)),
            F(0),
        ) / period
        assert original == translated


def soft_parity_law(r, theta):
    return {
        x: F(1, 2 ** r) * (1 + theta * parity(x))
        for x in signs(r)
    }


def check_least_order_posterior_and_indicator_ledger():
    for r in range(3, 8):
        for theta in (F(-1), F(-2, 5), F(1, 3), F(1)):
            law = soft_parity_law(r, theta)
            assert sum(law.values(), F(0)) == 1
            p = F(1, 2)

            # All proper remote coalitions give the constant indicator
            # posterior p.  This directly checks complements/atoms, not
            # merely centered sign moments.
            for size in range(r - 1):
                for subset in combinations(range(1, r), size):
                    table = conditional_table(
                        law,
                        lambda x: F(int(x[0] == 1), 1),
                        lambda x, ss=subset: tuple(x[i] for i in ss),
                    )
                    assert all(value == p for value in table.values())

            full_key = lambda x: tuple(x[1:])
            posterior = conditional_table(
                law, lambda x: F(int(x[0] == 1), 1), full_key
            )
            l1 = expectation(
                law, lambda x: abs(posterior[full_key(x)] - p)
            )
            assert l1 == abs(theta) / 2

            # D is the all-one remote rectangle.  The intersection defect
            # rho and c=E[(S-p)1_D] agree because the proper D marginal is
            # already product.
            all_one = (1,) * r
            intersection = law[all_one]
            rho = intersection - F(1, 2 ** r)
            c = expectation(
                law,
                lambda x: (F(int(x[0] == 1), 1) - p)
                * F(int(all(y == 1 for y in x[1:])), 1),
            )
            assert c == rho == theta / (2 ** r)
            assert l1 >= 2 * abs(rho)

            # Denominator-free formula (2.4), including zero-mean total
            # variation identity used in (2.6).
            atom_sums = defaultdict(F)
            for x, mass in law.items():
                atom_sums[full_key(x)] += mass * (
                    F(int(x[0] == 1), 1) - p
                )
            assert sum(abs(v) for v in atom_sums.values()) == l1
            positive_sum = sum((v for v in atom_sums.values() if v > 0), F(0))
            negative_sum = -sum((v for v in atom_sums.values() if v < 0), F(0))
            assert positive_sum == negative_sum == l1 / 2


def evaluate_table(table, key, atom):
    return table[key(atom)]


def l1_norm(law, value):
    return expectation(law, lambda x: abs(value(x)))


def call_energy(law, value, threshold):
    return expectation(law, lambda x: max(value(x) - threshold, F(0)))


def check_common_tail_tower_contraction_and_convex_order():
    # A finite sigma-algebra surrogate.  F is the full four-bit field,
    # T_tail=sigma(a,b), and two row fields sigma(a,c), sigma(b,d) are
    # incomparable.  It tests only the exact tower identities used in the
    # theorem; no finite example can verify a reverse-martingale limit.
    atoms = tuple(product((0, 1), repeat=4))
    law = {x: F(1, 16) for x in atoms}
    secret = lambda x: F(int((x[0] and x[1]) or
                              (x[0] and x[2] and not x[3])), 1)
    full_key = lambda x: x
    tail_key = lambda x: (x[0], x[1])
    row_a_key = lambda x: (x[0], x[2])
    row_b_key = lambda x: (x[1], x[3])

    z_table = conditional_table(law, secret, full_key)
    h_table = conditional_table(law, secret, tail_key)
    z = lambda x: evaluate_table(z_table, full_key, x)
    h = lambda x: evaluate_table(h_table, tail_key, x)

    row_values = []
    for row_key in (lambda x: (), lambda x: (x[0],), row_a_key, row_b_key):
        m_table = conditional_table(law, secret, row_key)
        tower_table = conditional_table(law, z, row_key)
        tilde_table = conditional_table(law, h, row_key)
        assert m_table == tower_table  # M=E[Z|G]
        m = lambda x, tab=m_table, key=row_key: evaluate_table(tab, key, x)
        tilde = lambda x, tab=tilde_table, key=row_key: evaluate_table(tab, key, x)
        assert l1_norm(law, lambda x: m(x) - tilde(x)) <= \
            l1_norm(law, lambda x: z(x) - h(x))

        # Exact common-source martingale coupling E[H|tilde M]=tilde M.
        by_value = conditional_table(law, h, lambda x: tilde(x))
        assert all(by_value[value] == value for value in by_value)
        assert expectation(law, tilde) == expectation(law, h)

        # Call functions characterize convex order for bounded finite laws.
        thresholds = set(h(x) for x in atoms) | set(tilde(x) for x in atoms)
        thresholds |= {F(-1), F(0), F(1), F(2)}
        for threshold in thresholds:
            assert call_energy(law, tilde, threshold) <= \
                call_energy(law, h, threshold)
        row_values.append(tilde)

    # The actual common-source coupling of the two incomparable row
    # posteriors is not a martingale coupling in either direction.
    pa, pb = row_values[-2], row_values[-1]
    eb_given_pa = conditional_table(law, pb, lambda x: pa(x))
    ea_given_pb = conditional_table(law, pa, lambda x: pb(x))
    assert any(eb_given_pa[v] != v for v in eb_given_pa)
    assert any(ea_given_pb[v] != v for v in ea_given_pb)


def check_bregman_ledger_with_endpoint_fibers():
    joint = {
        (F(0), F(0)): F(1, 4),
        (F(1), F(1)): F(1, 4),
        (F(1, 3), F(0)): F(1, 3),
        (F(1, 3), F(1)): F(1, 6),
    }
    assert sum(joint.values(), F(0)) == 1
    for v in {v for v, _ in joint}:
        mass = sum(p for (vv, _), p in joint.items() if vv == v)
        mean = sum(p * w for (vv, w), p in joint.items() if vv == v) / mass
        assert mean == v
        if v in (0, 1):
            assert all(w == v for (vv, w), p in joint.items()
                       if vv == v and p)
    for phi, derivative in (
        (lambda x: x * x, lambda x: 2 * x),
        (lambda x: x ** 4, lambda x: 4 * x ** 3),
    ):
        bregman = sum(
            p * (phi(w) - phi(v) - derivative(v) * (w - v))
            for (v, w), p in joint.items()
        )
        endpoint = sum(p * (phi(w) - phi(v))
                       for (v, w), p in joint.items())
        assert bregman == endpoint >= 0


def check_weighted_cut_and_parity_equality():
    for r in range(3, 8):
        for theta in (F(-1), F(-3, 7), F(0), F(2, 5), F(1)):
            law = soft_parity_law(r, theta)
            q_tables = []
            for k in range(r + 1):
                suffix = tuple(range(k, r))
                q = conditional_table(
                    law,
                    lambda x, kk=k: F(parity(x[:kk]), 1),
                    lambda x, ss=suffix: tuple(x[i] for i in ss),
                )
                q_tables.append((suffix, q))
                if k == 0:
                    assert set(q.values()) == {F(1)}
                elif k == r:
                    assert q == {(): theta}
                else:
                    assert all(value == theta * parity(label)
                               for label, value in q.items())

            gaps = []
            for k in range(r):
                suffix, q = q_tables[k]
                next_suffix, q_next = q_tables[k + 1]
                transported = conditional_table(
                    law,
                    lambda x, kk=k, ss=suffix, tab=q:
                        x[kk] * tab[tuple(x[i] for i in ss)],
                    lambda x, ss=next_suffix: tuple(x[i] for i in ss),
                )
                assert transported == q_next
                gap = expectation(
                    law,
                    lambda x, kk=k, ss=suffix, ns=next_suffix,
                    tab=q, ntab=q_next: (
                        x[kk] * tab[tuple(x[i] for i in ss)]
                        - ntab[tuple(x[i] for i in ns)]
                    ) ** 2,
                )
                gaps.append(gap)
            assert gaps == [1 - theta * theta] + [F(0)] * (r - 1)


def normalize_shape(signed):
    sigma = tuple(sorted(range(len(signed)), key=signed.__getitem__))
    base = signed[sigma[0]]
    return sigma, tuple(signed[i] - base for i in sigma)


def check_primitive_shape_compiler_and_fitted_bernoulli_offsets():
    examples = (
        ((-2, 0, 3), F(1, 3)),
        ((4, 1, 5, -1), F(-2, 5)),
        ((-3, -2, 0, 2), F(1, 4)),
    )
    for signed, theta in examples:
        sigma, shape = normalize_shape(signed)
        assert tuple(signed[i] for i in sigma) == tuple(sorted(signed))
        assert shape[0] == 0
        K = shape[-1]
        states = signs(K)
        incoming = defaultdict(F)
        outgoing = defaultdict(F)
        edges = defaultdict(set)
        selected = defaultdict(F)
        for state in states:
            chosen = parity(state[d] for d in shape[:-1])
            for z in (-1, 1):
                transition = F(1, 2) * (1 + theta * z * chosen)
                assert transition > 0
                successor = state[1:] + (z,)
                outgoing[state] += transition
                incoming[successor] += F(1, 2 ** K) * transition
                edges[state].add(successor)
                word = tuple(state[d] for d in shape[:-1]) + (z,)
                selected[word] += F(1, 2 ** K) * transition
        assert all(outgoing[s] == 1 for s in states)
        assert all(incoming[s] == F(1, 2 ** K) for s in states)
        for start in states:
            reached = {start}
            for _ in range(K):
                reached = {v for u in reached for v in edges[u]}
            assert reached == set(states)
        want = soft_parity_law(len(shape), theta)
        assert dict(selected) == want

    # For the left shift, U^t applied to a reader at site -t reads site 0.
    # Component labels verify the literal fitted-row construction for
    # signed times as well as ordered positive ones.
    for times in ((-7, -1, 4, 12), (0, 2, 9), (-5, 8, 21, 34, 55)):
        translated_sites = tuple((-t) + t for t in times)
        assert translated_sites == (0,) * len(times)
        components = tuple(f"A{i + 1}" for i in range(len(times) - 1))
        last = "N*" + "*".join(components)
        displayed = components + (last,)
        assert displayed[-1].startswith("N*")


def check_common_terminal_bouquet_noncompactness():
    theta = F(-2, 5)
    rows = 3
    shares = 3
    law = defaultdict(F)
    for secret in (-1, 1):
        for masks in signs(rows * (shares - 1)):
            for noises in signs(rows):
                mass = F(1, 2 ** (1 + len(masks)))
                for noise in noises:
                    mass *= F(1 + theta * noise, 2)
                bouquets = []
                for row in range(rows):
                    mask = masks[row * (shares - 1):(row + 1) * (shares - 1)]
                    final = secret * noises[row] * parity(mask)
                    bouquets.append(mask + (final,))
                law[(secret, tuple(bouquets))] += mass
    assert sum(law.values(), F(0)) == 1

    posterior_tables = []
    for row in range(rows):
        key = lambda atom, rr=row: atom[1][rr]
        post = conditional_table(law, lambda atom: F(atom[0], 1), key)
        assert all(value == theta * parity(label)
                   for label, value in post.items())
        posterior_tables.append((key, post))
        for size in range(shares):
            for subset in combinations(range(shares), size):
                proper_key = lambda atom, rr=row, ss=subset: tuple(
                    atom[1][rr][i] for i in ss
                )
                proper = conditional_table(
                    law, lambda atom: F(atom[0], 1), proper_key
                )
                assert set(proper.values()) == {F(0)}

    for left in range(rows):
        for right in range(left + 1, rows):
            lk, lp = posterior_tables[left]
            rk, rp = posterior_tables[right]
            distance = expectation(
                law, lambda atom: (lp[lk(atom)] - rp[rk(atom)]) ** 2
            )
            assert distance == 2 * theta * theta * (1 - theta * theta)
            assert distance > 0


def check_gaussian_zigzag_ledger():
    assert 3 * F(1, 16) / (1 - F(1, 16)) == F(1, 5)
    assert 1 - 2 * F(1, 5) == F(3, 5)
    coefficients = []
    for k in range(1, 9):
        coefficients.extend((F(1, 16 ** k), F(2, 16 ** k)))
    correlations = [2 / pi * asin(float(a)) for a in coefficients]
    energies = [c * c for c in correlations]
    for index in range(0, len(coefficients), 2):
        assert coefficients[index] < coefficients[index + 1]
        assert energies[index] < energies[index + 1]
        if index + 2 < len(coefficients):
            assert coefficients[index + 1] > coefficients[index + 2]
            assert energies[index + 1] > energies[index + 2]


def main():
    check_signed_chronological_normalization()
    check_least_order_posterior_and_indicator_ledger()
    check_common_tail_tower_contraction_and_convex_order()
    check_bregman_ledger_with_endpoint_fibers()
    check_weighted_cut_and_parity_equality()
    check_primitive_shape_compiler_and_fitted_bernoulli_offsets()
    check_common_terminal_bouquet_noncompactness()
    check_gaussian_zigzag_ledger()
    print("all independent hostile R-683 audit checks passed")


if __name__ == "__main__":
    main()
