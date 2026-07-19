#!/usr/bin/env python3
"""Exact finite ledgers for R-660's regenerative-automaton audit.

The script deliberately uses fractions throughout.  It checks:

* the proper-product parity law and its cut Doeblin mass;
* the primitive noisy sparse-parity recurrence, including its exact
  D-step minorization mass;
* the hard endpoint (a permutation transition);
* the two-state slow-reset obstruction;
* moving two-atom escape inside one fixed Bernoulli shift;
* the variable-context common-symbol coefficients;
* the forward-full-set and finite comparison-counter contracts;
* the nonsummable-continuity renewal stress;
* the exact total-variation defect counterexample and the
  marginal-qualified sharp case;
* forbidden transitions and the finite ratio/minorization bound;
* residual-matrix summation under a fixed refinement;
* the finite-state telescoping identity used for order descent; and
* normalization of signed shapes.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product


F = Fraction


def bit_parity(bits):
    return sum(bits) & 1


def matmul(a, b):
    assert len(a[0]) == len(b)
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matpow(a, n):
    size = len(a)
    out = [[F(int(i == j)) for j in range(size)] for i in range(size)]
    base = a
    while n:
        if n & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        n //= 2
    return out


def row_times_matrix(row, matrix):
    return [
        sum((row[i] * matrix[i][j] for i in range(len(row))), F(0))
        for j in range(len(matrix[0]))
    ]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def diag(values):
    return [
        [F(values[i]) if i == j else F(0) for j in range(len(values))]
        for i in range(len(values))
    ]


def parity_law(r, rho):
    """Return p(z)=2^-r(1+rho product z_i), z_i in {-1,1}."""
    law = {}
    for z in product((-1, 1), repeat=r):
        law[z] = (F(1) + rho * product_int(z)) / (2**r)
    return law


def product_int(values):
    out = 1
    for value in values:
        out *= value
    return out


def total_variation(p, q):
    support = set(p) | set(q)
    return F(1, 2) * sum(
        (abs(p.get(atom, F(0)) - q.get(atom, F(0))) for atom in support),
        F(0),
    )


def sign_defect(law):
    atoms = tuple(law)
    r = len(atoms[0])
    joint = sum(
        (F(product_int(atom)) * probability for atom, probability in law.items()),
        F(0),
    )
    means = [
        sum(
            (F(atom[i]) * probability for atom, probability in law.items()),
            F(0),
        )
        for i in range(r)
    ]
    return joint - product_fraction(means)


def check_tv_defect_constant():
    p = {(1, 1, 1): F(1)}
    q = {(1, 1, 1): F(9, 10), (-1, -1, -1): F(1, 10)}
    eta = total_variation(p, q)
    defect_change = abs(sign_defect(p) - sign_defect(q))
    assert eta == F(1, 10)
    assert defect_change == F(36, 125)
    assert defect_change > 2 * eta
    assert defect_change <= 2 * (3 + 1) * eta

    # With identical one-role marginals, only the joint moment moves and
    # the sharper 2*TV bound is exact for this parity pair.
    parity_zero = parity_law(3, F(0))
    parity_third = parity_law(3, F(1, 3))
    for i in range(3):
        for sign in (-1, 1):
            marginal_zero = sum(
                (mass for atom, mass in parity_zero.items() if atom[i] == sign),
                F(0),
            )
            marginal_third = sum(
                (mass for atom, mass in parity_third.items() if atom[i] == sign),
                F(0),
            )
            assert marginal_zero == marginal_third == F(1, 2)
    eta_equal_marginals = total_variation(parity_zero, parity_third)
    assert eta_equal_marginals == F(1, 6)
    assert abs(sign_defect(parity_zero) - sign_defect(parity_third)) == (
        2 * eta_equal_marginals
    )


def check_parity_law(r, rho):
    law = parity_law(r, rho)
    assert all(p >= 0 for p in law.values())
    assert sum(law.values(), F(0)) == 1
    top = sum((F(product_int(z)) * p for z, p in law.items()), F(0))
    assert top == rho

    indices = tuple(range(r))
    for size in range(r):
        for keep in combinations(indices, size):
            marginal = {}
            for z, p in law.items():
                key = tuple(z[i] for i in keep)
                marginal[key] = marginal.get(key, F(0)) + p
            assert set(marginal.values()) == {F(1, 2**size)}

    # Common mass of the conditional channel across every nontrivial cut.
    for j in range(1, r):
        lefts = list(product((-1, 1), repeat=j))
        rights = list(product((-1, 1), repeat=r - j))
        common_mass = F(0)
        for b in rights:
            conditional = []
            for a in lefts:
                conditional.append(law[a + b] / F(1, 2**j))
            common_mass += min(conditional)
        assert common_mass == 1 - abs(rho)


def transition_matrix(shape, epsilon):
    """Sparse parity companion chain for 0=s_0<...<s_{r-2}<D."""
    shape = tuple(shape)
    assert shape[0] == 0
    assert tuple(sorted(set(shape))) == shape
    d = shape[-1]
    taps = shape[:-1]
    assert d >= 1 and all(0 <= s < d for s in taps)
    states = list(product((0, 1), repeat=d))
    index = {state: i for i, state in enumerate(states)}
    p = [[F(0) for _ in states] for _ in states]
    for x in states:
        predicted = bit_parity(x[s] for s in taps)
        for e, pe in ((0, 1 - epsilon), (1, epsilon)):
            y = x[1:] + (predicted ^ e,)
            p[index[x]][index[y]] += pe
    return states, p


def noise_word_for_path(x, y, taps):
    """The unique D-noise word taking state x to state y in D steps."""
    state = tuple(x)
    noises = []
    for target_bit in y:
        predicted = bit_parity(state[s] for s in taps)
        e = predicted ^ target_bit
        noises.append(e)
        state = state[1:] + (target_bit,)
    assert state == tuple(y)
    return tuple(noises)


def path_probability(noises, epsilon):
    out = F(1)
    for e in noises:
        out *= epsilon if e else 1 - epsilon
    return out


def check_sparse_recurrence(shape, epsilon):
    states, p = transition_matrix(shape, epsilon)
    d = shape[-1]
    n = len(states)

    assert all(sum(row, F(0)) == 1 for row in p)
    assert all(sum((p[i][j] for i in range(n)), F(0)) == 1
               for j in range(n))

    # Uniform stationarity.
    uniform = [F(1, n)] * n
    assert row_times_matrix(uniform, p) == uniform

    pd = matpow(p, d)
    if 0 < epsilon < 1:
        assert all(value > 0 for row in pd for value in row)

    taps = shape[:-1]
    for ix, x in enumerate(states):
        for iy, y in enumerate(states):
            noises = noise_word_for_path(x, y, taps)
            assert pd[ix][iy] == path_probability(noises, epsilon)

    # As x varies for fixed y, the D-noise words form the entire cube.
    for y in states:
        words = {noise_word_for_path(x, y, taps) for x in states}
        assert words == set(product((0, 1), repeat=d))

    alpha = sum((min(pd[ix][iy] for ix in range(n)) for iy in range(n)), F(0))
    expected_alpha = (2 * min(epsilon, 1 - epsilon)) ** d
    assert alpha == expected_alpha

    # Variable-context common-next-symbol coefficients: fewer than D common
    # past symbols leave the oldest parity tap free, while D determine the
    # complete one-step kernel.
    output_laws = {}
    for x in states:
        predicted = bit_parity(x[s] for s in taps)
        output_laws[x] = tuple(
            (1 - epsilon if bit == predicted else epsilon) for bit in (0, 1)
        )
    context_coefficients = []
    for k in range(d + 1):
        common_masses = []
        for x in states:
            for y in states:
                if k == 0 or x[-k:] == y[-k:]:
                    common_masses.append(sum(
                        (min(output_laws[x][bit], output_laws[y][bit])
                         for bit in (0, 1)),
                        F(0),
                    ))
        context_coefficients.append(min(common_masses))
    common_symbol_mass = 2 * min(epsilon, 1 - epsilon)
    assert context_coefficients[:d] == [common_symbol_mass] * d
    assert context_coefficients[d] == 1
    assert product_fraction(context_coefficients) == expected_alpha

    # The selected coordinate law has all proper faces uniform and top
    # sign moment 1-2 epsilon.  Enumerate the stationary state and fresh noise.
    r = len(shape)
    selected_law = {}
    for x in states:
        for e, pe in ((0, 1 - epsilon), (1, epsilon)):
            out_bit = bit_parity(x[s] for s in taps) ^ e
            word = tuple(x[s] for s in taps) + (out_bit,)
            selected_law[word] = selected_law.get(word, F(0)) + F(1, n) * pe
    assert sum(selected_law.values(), F(0)) == 1
    for size in range(r):
        for keep in combinations(range(r), size):
            marginal = {}
            for word, prob in selected_law.items():
                key = tuple(word[i] for i in keep)
                marginal[key] = marginal.get(key, F(0)) + prob
            assert set(marginal.values()) == {F(1, 2**size)}
    top = sum(
        (F((-1) ** sum(word)) * prob for word, prob in selected_law.items()),
        F(0),
    )
    assert top == 1 - 2 * epsilon

    if epsilon in (0, 1):
        # Each row and column then has exactly one 1: a finite permutation,
        # hence no nontrivial mixing under the uniform stationary law.
        assert all(sorted(row) == [F(0)] * (n - 1) + [F(1)] for row in p)
        assert all(
            sorted(p[i][j] for i in range(n))
            == [F(0)] * (n - 1) + [F(1)]
            for j in range(n)
        )


def check_two_state_slow_reset(delta, lag):
    q = [[1 - delta, delta], [delta, 1 - delta]]
    qn = matpow(q, lag)
    signs = [F(1), F(-1)]
    corr = F(1, 2) * sum(
        (signs[a] * qn[a][b] * signs[b] for a in range(2) for b in range(2)),
        F(0),
    )
    assert corr == (1 - 2 * delta) ** lag
    alpha = sum((min(q[a][b] for a in range(2)) for b in range(2)), F(0))
    assert alpha == 2 * min(delta, 1 - delta)


def check_moving_two_atom_partition():
    # C={x_0=1 or x_g=1}; T^{-g}C={x_g=1 or x_{2g}=1}.
    probability_c = F(0)
    probability_both = F(0)
    for x0, xg, x2g in product((0, 1), repeat=3):
        c_left = bool(x0 or xg)
        c_right = bool(xg or x2g)
        probability_c += F(int(c_left), 8)
        probability_both += F(int(c_left and c_right), 8)
    # The first event was counted once for each value of x_{2g}.
    assert probability_c == F(3, 4)
    assert probability_both == F(5, 8)
    assert probability_both - probability_c**2 == F(1, 16)


def common_symbol_mass(p, q):
    return sum((min(x, y) for x, y in zip(p, q)), F(0))


def check_forward_full_set_contract():
    fair = (F(1, 2), F(1, 2))
    null_modified = (F(1), F(0))

    # An essential infimum ignores the exceptional null past and sees only
    # fair/fair comparisons.  A uniform support claim must compare against
    # the exceptional kernel too, where its asserted coefficient is false.
    assert common_symbol_mass(fair, fair) == 1
    assert common_symbol_mass(fair, null_modified) == F(1, 2)

    # On a forward-admissible full set excluding the exceptional past, the
    # ordinary infimum really is one at every tested suffix length.
    ordinary_coefficients = [common_symbol_mass(fair, fair) for _ in range(12)]
    assert ordinary_coefficients == [F(1)] * 12

    # Exact finite comparison-counter ledger: a trial increments through
    # levels 0 and 1 with probabilities 1/2 and 2/3, then sticks forever.
    coefficients = (F(1, 2), F(2, 3), F(1))
    sync_probability = product_fraction(coefficients)
    failure_at_zero = 1 - coefficients[0]
    failure_at_one = coefficients[0] * (1 - coefficients[1])
    assert sync_probability == F(1, 3)
    assert failure_at_zero + failure_at_one == 1 - sync_probability
    all_failed = F(1)
    for trial_count in range(1, 9):
        previous = all_failed
        all_failed *= 1 - sync_probability
        assert all_failed == F(2, 3) ** trial_count
        assert all_failed < previous


def check_renewal_context_stress():
    def hazard(ell):
        return F(1, 2) + F((-1) ** ell, 4 * (ell + 1))

    survival = F(1)
    for ell in range(1, 40):
        h = hazard(ell)
        assert F(3, 8) <= h <= F(7, 12)
        survival *= 1 - h
        assert survival <= F(5, 8) ** ell

    for k in range(30):
        even = k + 1 if (k + 1) % 2 == 0 else k + 2
        odd = k + 1 if (k + 1) % 2 == 1 else k + 2
        oscillation = F(1, 4 * (even + 1)) + F(1, 4 * (odd + 1))
        a_k = 1 - oscillation
        assert 0 < a_k < 1
        assert oscillation >= F(1, 2 * (k + 3))
        # The earliest even/odd ages give the exact tail extrema.
        tail = [hazard(ell) for ell in range(k + 1, k + 80)]
        assert max(tail) == hazard(even)
        assert min(tail) == hazard(odd)


def markov_moment(pi, q, hs, gaps):
    row = list(pi)
    for i, h in enumerate(hs):
        row = row_times_matrix(row, diag(h))
        if i < len(gaps):
            row = row_times_matrix(row, matpow(q, gaps[i]))
    return sum(row, F(0))


def check_telescoping_identity():
    # A non-symmetric rational Markov kernel with rational stationary law.
    q = [
        [F(1, 2), F(1, 2), F(0)],
        [F(1, 4), F(1, 2), F(1, 4)],
        [F(0), F(1, 2), F(1, 2)],
    ]
    pi = [F(1, 4), F(1, 2), F(1, 4)]
    assert row_times_matrix(pi, q) == pi
    assert q[0][2] == 0 and q[2][0] == 0
    assert all(value > 0 for row in matpow(q, 2) for value in row)
    for power_index in range(1, 6):
        power = matpow(q, power_index)
        epsilon = max(
            abs(pi[a] * power[a][b] - pi[a] * pi[b])
            for a in range(len(pi)) for b in range(len(pi))
        )
        alpha = sum(
            (min(power[a][b] for a in range(len(pi))) for b in range(len(pi))),
            F(0),
        )
        assert alpha >= 1 - len(pi) * epsilon / min(pi)

    # Exact residual-matrix summation under the refinement
    # {0},{1},{2} -> {0,2},{1}.
    power = matpow(q, 3)
    refined_residual = [
        [pi[a] * power[a][b] - pi[a] * pi[b] for b in range(len(pi))]
        for a in range(len(pi))
    ]
    groups = ((0, 2), (1,))
    coarse_pi = [sum((pi[a] for a in group), F(0)) for group in groups]
    coarse_joint = [
        [sum((pi[a] * power[a][b] for a in ga for b in gb), F(0))
         for gb in groups]
        for ga in groups
    ]
    for i, ga in enumerate(groups):
        for j, gb in enumerate(groups):
            coarse_residual = coarse_joint[i][j] - coarse_pi[i] * coarse_pi[j]
            lifted_sum = sum(
                (refined_residual[a][b] for a in ga for b in gb), F(0)
            )
            assert coarse_residual == lifted_sum
    hs = [
        [F(1), F(-1), F(2)],
        [F(2), F(0), F(-1)],
        [F(-1), F(3), F(1)],
        [F(1), F(1), F(-2)],
    ]
    gaps = [1, 2, 3]
    n = len(pi)
    proj = [[pi[j] for j in range(n)] for _ in range(n)]
    powers = [matpow(q, gap) for gap in gaps]

    actual = markov_moment(pi, q, hs, gaps)
    product_means = product_fraction(dot(pi, h) for h in hs)

    # Replace transitions from left to right and check the universal matrix
    # telescoping identity directly.
    def expression(transitions):
        row = list(pi)
        for i, h in enumerate(hs):
            row = row_times_matrix(row, diag(h))
            if i < len(transitions):
                row = row_times_matrix(row, transitions[i])
        return sum(row, F(0))

    direct_terms = []
    for cut in range(len(gaps)):
        before = [proj] * cut + powers[cut:]
        after = [proj] * (cut + 1) + powers[cut + 1:]
        direct_terms.append(expression(before) - expression(after))
    assert actual - product_means == sum(direct_terms, F(0))

    deltas = []
    for power in powers:
        deltas.append(max(
            F(1, 2) * sum((abs(power[a][b] - pi[b]) for b in range(n)), F(0))
            for a in range(n)
        ))
    norm_product = product_fraction(max(abs(value) for value in h) for h in hs)
    assert abs(actual - product_means) <= 2 * norm_product * sum(deltas, F(0))

    # A completely expanded entry bridge agrees with each direct term.
    for cut in range(len(gaps)):
        left = list(pi)
        for i in range(cut + 1):
            left = row_times_matrix(left, diag(hs[i]))
            if i < cut:
                left = row_times_matrix(left, proj)
        right = [F(1)] * n
        for i in range(len(hs) - 1, cut, -1):
            right = [hs[i][a] * right[a] for a in range(n)]
            if i - 1 > cut:
                right = [
                    sum((powers[i - 1][a][b] * right[b] for b in range(n)), F(0))
                    for a in range(n)
                ]
        diff = [
            [powers[cut][a][b] - proj[a][b] for b in range(n)]
            for a in range(n)
        ]
        expanded = dot(row_times_matrix(left, diff), right)
        assert expanded == direct_terms[cut]


def product_fraction(values):
    out = F(1)
    for value in values:
        out *= value
    return out


def check_signed_normalization():
    rows = [
        (-101, -7, 31),
        (50, -200, -3, 400),
        (10**4, -10**6, 7, -99, 10**8),
    ]
    for row in rows:
        ordered = sorted(row)
        normalized = tuple(t - ordered[0] for t in ordered)
        assert normalized[0] == 0
        assert normalized[-1] == max(row) - min(row)
        original_gaps = sorted(abs(a - b) for a, b in combinations(row, 2))
        normalized_gaps = sorted(
            abs(a - b) for a, b in combinations(normalized, 2)
        )
        assert original_gaps == normalized_gaps


def main():
    for r in range(3, 8):
        for rho in (F(-1), F(-2, 3), F(0), F(1, 3), F(1)):
            check_parity_law(r, rho)

    cases = [
        ((0, 1, 3), F(0)),
        ((0, 1, 3), F(1, 5)),
        ((0, 2, 5), F(4, 5)),
        ((0, 2, 4), F(1, 3)),
        ((0, 1, 3, 5), F(2, 5)),
        ((0, 2, 3, 6), F(1, 2)),
        ((0, 1, 2, 4), F(1)),
    ]
    for shape, epsilon in cases:
        check_sparse_recurrence(shape, epsilon)

    for lag in range(1, 9):
        check_two_state_slow_reset(F(1, (lag + 3) ** 2), lag)
    for n in range(3, 11):
        assert (1 - F(2, n * n)) ** n >= 1 - F(2, n)
    partial_product = F(1)
    for k in range(9):
        partial_product *= F(k + 1, k + 2)
        assert partial_product == F(1, k + 2)

    check_moving_two_atom_partition()
    check_forward_full_set_contract()
    check_renewal_context_stress()
    check_tv_defect_constant()
    check_telescoping_identity()
    check_signed_normalization()
    print("R-660 exact regenerative-automaton ledger: PASS")


if __name__ == "__main__":
    main()
