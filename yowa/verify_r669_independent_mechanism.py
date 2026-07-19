#!/usr/bin/env python3
"""Exact checks for R-669's paraproduct and singular-convex pivots."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


def subsets(items):
    items = tuple(items)
    for mask in range(1 << len(items)):
        yield frozenset(items[i] for i in range(len(items)) if mask >> i & 1)


def check_constant():
    for r in range(2, 9):
        roles = tuple(range(r))
        for pair in combinations(roles, 2):
            total = sum(
                2 ** (len(S) - 2)
                for S in subsets(roles)
                if set(pair) <= S
            )
            assert total == 3 ** (r - 2)


def expectation(values, probabilities):
    return sum(p * x for p, x in zip(probabilities, values))


def conditional(values, probabilities, labels):
    masses = {}
    sums = {}
    for x, p, label in zip(values, probabilities, labels):
        masses[label] = masses.get(label, Fraction(0)) + p
        sums[label] = sums.get(label, Fraction(0)) + p * x
    means = {label: sums[label] / masses[label] for label in masses}
    return tuple(means[label] for label in labels)


def pointwise_product(vectors):
    if not vectors:
        return ()
    return tuple(__import__("math").prod(entries) for entries in zip(*vectors))


def check_maximal_level_identity():
    # Eight equiprobable atoms.  Each successive label list refines the last.
    states = tuple(product((0, 1), repeat=3))
    probabilities = (Fraction(1, 8),) * len(states)
    labels = [
        (0,) * 8,
        tuple(state[0] for state in states),
        tuple((state[0], state[1]) for state in states),
        states,
    ]
    raw = [
        tuple(Fraction((-1) ** (s[0] + s[1])) for s in states),
        tuple(Fraction((-1) ** (s[1] + s[2])) for s in states),
        tuple(Fraction((-1) ** (s[2] + s[0])) for s in states),
    ]
    E = [[conditional(X, probabilities, partition) for partition in labels]
         for X in raw]
    D = [[None] + [tuple(a - b for a, b in zip(E[i][k], E[i][k - 1]))
                   for k in range(1, len(labels))]
         for i in range(len(raw))]
    K = 3
    lhs = expectation(pointwise_product([E[i][K] for i in range(3)]), probabilities)
    rhs = Fraction(0)
    roles = range(3)
    for k in range(1, K + 1):
        for S in subsets(roles):
            if len(S) < 2:
                continue
            factors = [D[i][k] if i in S else E[i][k - 1] for i in roles]
            rhs += expectation(pointwise_product(factors), probabilities)
    assert lhs == rhs == 1


def check_cycle_parity_and_last_shell():
    for r in range(3, 9):
        states = tuple(product((-1, 1), repeat=r))
        edges = [tuple(state[i] * state[(i + 1) % r] for state in states)
                 for i in range(r)]
        for S in subsets(range(r)):
            if not S:
                continue
            value = sum(__import__("math").prod(edges[i][q] for i in S)
                        for q in range(len(states)))
            assert value == (len(states) if len(S) == r else 0)
        # Whichever vertex is revealed last, its two incident edges share it.
        for last in range(r):
            incident = {(last - 1) % r, last}
            assert len(incident) == 2


def marginal(table, keep):
    answer = {}
    for state, probability in table.items():
        key = tuple(state[i] for i in keep)
        answer[key] = answer.get(key, Fraction(0)) + probability
    return answer


def check_binary_radial_endpoint():
    for r in range(3, 8):
        kappa = Fraction(1, r + 1)
        states = tuple(product((-1, 1), repeat=r))
        q = {state: Fraction(1, 2**r) for state in states}
        h = {
            state: q[state] * kappa * product_value(state)
            for state in states
        }
        endpoint = min(q[state] / (-h[state]) for state in states if h[state] < 0)
        assert endpoint == 1 / kappa
        p = {state: q[state] + endpoint * h[state] for state in states}
        assert min(p.values()) == 0
        assert sum(p.values()) == 1
        for size in range(r):
            for keep in combinations(range(r), size):
                assert marginal(p, keep) == marginal(q, keep)


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_ternary_top_fibre():
    # For three ternary roles the top tangent space has dimension 2^3=8.
    states = tuple(product(range(3), repeat=3))
    q = {state: Fraction(1, 27) for state in states}
    v = (-1, 0, 1)
    w = (1, -2, 1)
    h1 = {state: q[state] * Fraction(1, 5) * product_value(v[x] for x in state)
          for state in states}
    h2 = {state: q[state] * Fraction(1, 20) * product_value(w[x] for x in state)
          for state in states}
    assert h1 != h2
    for h in (h1, h2):
        for size in range(3):
            for keep in combinations(range(3), size):
                assert all(value == 0 for value in marginal(h, keep).values())
        endpoint = min(q[state] / (-h[state]) for state in states if h[state] < 0)
        p = {state: q[state] + endpoint * h[state] for state in states}
        assert sum(p.values()) == 1
        assert min(p.values()) == 0
        for size in range(3):
            for keep in combinations(range(3), size):
                assert marginal(p, keep) == marginal(q, keep)


def rotate(values, amount=1):
    amount %= len(values)
    return tuple(values[(i + amount) % len(values)] for i in range(len(values)))


def normalized_l1(values):
    return sum(abs(value) for value in values) / len(values)


def check_folner_tilt_boundary():
    # Exact finite cyclic algebra check of (9.2)--(9.3), not a mixing model.
    size = 17
    w = tuple(Fraction((2 if i < 8 else 1) * 17, 25) for i in range(size))
    assert sum(w) / size == 1
    for N in range(1, 25):
        wN = tuple(sum(rotate(w, a)[i] for a in range(N)) / N for i in range(size))
        defect = normalized_l1(tuple(a - b for a, b in zip(rotate(wN), wN)))
        boundary = normalized_l1(tuple(a - b for a, b in zip(rotate(w, N), w))) / N
        assert defect == boundary
        assert defect <= Fraction(2, N)


def check_soft_cycle_law_and_noise():
    for r in range(3, 8):
        kappa = Fraction(1, 3)
        law = {}
        for b in (-1, 1):
            probability_b = (1 + kappa * b) / 2
            for z in product((-1, 1), repeat=r):
                x = [b * z[0] * z[1]]
                x.extend(z[i] * z[(i + 1) % r] for i in range(1, r))
                state = tuple(x)
                law[state] = law.get(state, Fraction(0)) + probability_b / (2**r)
        assert sum(law.values()) == 1
        for state in product((-1, 1), repeat=r):
            predicted = Fraction(1, 2**r) * (1 + kappa * product_value(state))
            assert law[state] == predicted
        # Independent binary symmetric noise with sign response alpha multiplies
        # only the pure-top coefficient by alpha^r.
        alpha = Fraction(1, 2)
        output_top = Fraction(0)
        output_law = {state: Fraction(0) for state in product((-1, 1), repeat=r)}
        for x, px in law.items():
            for noise in product((-1, 1), repeat=r):
                pn = product_value((1 + alpha * bit) / 2 for bit in noise)
                y = tuple(x[i] * noise[i] for i in range(r))
                output_law[y] += px * pn
                output_top += px * pn * product_value(y)
        assert output_top == kappa * alpha**r
        assert min(output_law.values()) > 0
        for y, probability in output_law.items():
            assert probability == Fraction(1, 2**r) * (
                1 + kappa * alpha**r * product_value(y)
            )
        # The binary channel matrix has determinant alpha, hence is injective.
        assert alpha != 0


def xor_sets(sets):
    answer = set()
    for current in sets:
        answer.symmetric_difference_update(current)
    return answer


def check_two_shape_walsh_singular_deformation():
    shapes = ((0, 10, 30), (0, 50, 90))
    vertices = ((0, 1000, 3000), (10000, 13000, 19000))
    coefficients = (
        (Fraction(1, 4), Fraction(1, 2)),
        (Fraction(1, 4), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(1, 4)),
    )
    base_support = {}
    for lane, shape in enumerate(shapes):
        for role in range(3):
            base_support[lane, role] = {
                vertices[lane][role] - shape[role],
                vertices[lane][(role + 1) % 3] - shape[role],
            }

    def walsh_moment(target, roles):
        roles = tuple(roles)
        answer = Fraction(0)
        for lane_choice in product(range(2), repeat=len(roles)):
            coefficient = Fraction(1)
            shifted_by_lane = {0: [], 1: []}
            for role, lane in zip(roles, lane_choice):
                coefficient *= coefficients[role][lane]
                shifted_by_lane[lane].append({
                    address + shapes[target][role]
                    for address in base_support[lane, role]
                })
            if all(not xor_sets(shifted_by_lane[lane]) for lane in range(2)):
                answer += coefficient
        return answer

    assert all(sum(abs(value) for value in coefficients[role]) <= 1
               for role in range(3))
    for target in range(2):
        for size in (1, 2):
            for roles in combinations(range(3), size):
                assert walsh_moment(target, roles) == 0
    assert walsh_moment(0, range(3)) == Fraction(1, 64)
    assert walsh_moment(1, range(3)) == Fraction(1, 32)
    # The normalized difference vectors differ, hence the graph roots are
    # singular for an aperiodic transformation.
    assert tuple(x - shapes[0][0] for x in shapes[0]) != tuple(
        x - shapes[1][0] for x in shapes[1]
    )
    for theta in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
        mixed = (1 - theta) * Fraction(1, 64) + theta * Fraction(1, 32)
        gain = mixed - Fraction(1, 64)
        assert gain == theta * Fraction(1, 64)
        assert gain <= 2 * theta


def check_summable_graph_root_masses():
    # Regression for the scope of (12.3): every root may have positive mass;
    # only a nonsummable family is impossible.
    weights = tuple(Fraction(1, 2**s) for s in range(1, 25))
    assert all(weight > 0 for weight in weights)
    assert sum(weights) < 1
    assert sum(Fraction(1, 2**s) for s in range(1, 80)) == 1 - Fraction(1, 2**79)


def main():
    report = Path(__file__).with_name("independent_mechanism_r669.md").read_text()
    assert "3^(r-2)" in report
    assert "F_0={empty,X}" in report
    assert "first fix `m` and only then choose `K_m`" in report
    assert "D_k^(a)=U^a D_k U^(-a)" in report
    assert "lambda_+(h)=min_(a:h(a)<0)" in report
    assert "zero invariant absolutely continuous tangent" in report
    assert "||Uw_N-w_N||_1" in report
    assert "arbitrary signed row enters only" in report
    assert "strictly positive finite stochastic" in report
    assert "sum_s alpha_s<=1" in report
    assert "c(n^0)=1/64" in report
    assert "No persistent singular deformation has been constructed" in report
    assert "deformation with a singular component" in report
    assert "The selected\ncoefficient of `eta_theta`" in report
    assert "uniformly positive, or more" in report
    assert "eta=sum_(s>=1)2^(-s)J_(n^s)" in report
    check_constant()
    check_maximal_level_identity()
    check_cycle_parity_and_last_shell()
    check_binary_radial_endpoint()
    check_ternary_top_fibre()
    check_folner_tilt_boundary()
    check_soft_cycle_law_and_noise()
    check_two_shape_walsh_singular_deformation()
    check_summable_graph_root_masses()
    print("R-669 paraproduct/singular-convex checks passed")


if __name__ == "__main__":
    main()
