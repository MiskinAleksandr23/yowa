#!/usr/bin/env python3
"""Finite checks for R-638 exchangeable overlap and incidence ledgers.

The script checks finite probability laws and GF(2) identities.  It does
not simulate a hypothetical least-order off-diagonal counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations, product
from math import comb, factorial


TOL = 3.0e-11


def close(a: float, b: float, tol: float = TOL) -> None:
    if abs(a - b) > tol:
        raise AssertionError(f"{a!r} != {b!r} (error {abs(a-b)!r})")


def tv(p, q) -> float:
    return 0.5 * sum(
        abs(p.get(x, 0.0) - q.get(x, 0.0)) for x in set(p) | set(q)
    )


def marginal(law, fn):
    out = defaultdict(float)
    for x, mass in law.items():
        out[fn(x)] += mass
    return dict(out)


def falling(n: int, k: int) -> int:
    ans = 1
    for j in range(k):
        ans *= n - j
    return ans


def symmetric_difference(edges):
    parity = set()
    for edge in edges:
        for vertex in edge:
            if vertex in parity:
                parity.remove(vertex)
            else:
                parity.add(vertex)
    return parity


def is_oriented_sidon(shape) -> bool:
    seen = {}
    for i, a in enumerate(shape):
        for j, b in enumerate(shape):
            if i == j:
                continue
            difference = a - b
            if difference in seen:
                return False
            seen[difference] = (i, j)
    return True


def factor_parity_law(edges, rho: float):
    vertices = tuple(sorted(set().union(*map(set, edges))))
    index = {v: i for i, v in enumerate(vertices)}
    law = {}
    for signs in product((-1, 1), repeat=len(vertices)):
        weight = 2.0 ** (-len(vertices))
        for edge in edges:
            character = 1
            for vertex in edge:
                character *= signs[index[vertex]]
            weight *= 1.0 + rho * character
        law[signs] = weight
    close(sum(law.values()), 1.0)
    return vertices, law


def character_moment(vertices, law, support) -> float:
    index = {v: i for i, v in enumerate(vertices)}
    ans = 0.0
    for signs, mass in law.items():
        value = 1
        for vertex in support:
            value *= signs[index[vertex]]
        ans += mass * value
    return ans


def assert_uniform_vertex_marginals(vertices, law, max_size: int) -> None:
    index = {v: i for i, v in enumerate(vertices)}
    for size in range(1, max_size + 1):
        for subset in combinations(vertices, size):
            observed = marginal(
                law, lambda signs, subset=subset: tuple(
                    signs[index[v]] for v in subset
                )
            )
            target = 2.0 ** (-size)
            for values in product((-1, 1), repeat=size):
                close(observed.get(values, 0.0), target)


def test_sidon_wedge_triangle_laws():
    shape = (0, 1, 3)
    assert is_oriented_sidon(shape)
    edge_0 = frozenset(shape)
    edge_a = frozenset(x + 1 for x in shape)
    edge_b = frozenset(x + 3 for x in shape)
    assert edge_0 & edge_a == {1}
    assert edge_0 & edge_b == {3}
    assert edge_a & edge_b == {4}
    assert not (edge_0 & edge_a & edge_b)

    wedge_boundary = symmetric_difference((edge_0, edge_a))
    assert len(wedge_boundary) == 4
    triangle_boundary = symmetric_difference((edge_0, edge_a, edge_b))
    assert triangle_boundary == {0, 2, 6}

    rho = 0.6
    vertices, wedge = factor_parity_law((edge_0, edge_a), rho)
    close(character_moment(vertices, wedge, edge_0), rho)
    close(character_moment(vertices, wedge, edge_a), rho)
    close(character_moment(vertices, wedge, wedge_boundary), rho ** 2)
    assert_uniform_vertex_marginals(vertices, wedge, 2)

    vertices, triangle = factor_parity_law((edge_0, edge_a, edge_b), rho)
    for edge in (edge_0, edge_a, edge_b):
        close(character_moment(vertices, triangle, edge), rho)
    close(
        character_moment(vertices, triangle, triangle_boundary), rho ** 3
    )
    assert_uniform_vertex_marginals(vertices, triangle, 2)

    endpoint_law = marginal(
        triangle,
        lambda signs: tuple(signs[vertices.index(v)] for v in (0, 2, 6)),
    )
    for values in product((-1, 1), repeat=3):
        parity = values[0] * values[1] * values[2]
        close(endpoint_law[values], (1.0 + rho ** 3 * parity) / 8.0)


def count_symmetric_sign_law(k: int, count_weights):
    law = {}
    for signs in product((-1, 1), repeat=k):
        negatives = sum(value == -1 for value in signs)
        weight = count_weights.get(negatives, 0.0)
        if weight:
            law[signs] = weight / comb(k, negatives)
    close(sum(law.values()), 1.0)
    return law


def sign_means_and_product(law, k: int):
    means = []
    for j in range(k):
        means.append(sum(mass * signs[j] for signs, mass in law.items()))
    top = sum(
        mass * product_value(signs) for signs, mass in law.items()
    )
    return means, top


def product_value(values):
    ans = 1
    for value in values:
        ans *= value
    return ans


def test_sharp_equal_mean_product_bounds():
    # Same positive edge mean does not force a nonzero wedge or triangle
    # product.  These exchangeable sign laws attain product mean zero.
    wedge = count_symmetric_sign_law(2, {0: 0.45, 1: 0.50, 2: 0.05})
    means, top = sign_means_and_product(wedge, 2)
    for mean in means:
        close(mean, 0.4)
    close(top, 0.0)

    triangle = count_symmetric_sign_law(
        3, {0: 0.30, 1: 0.50, 2: 0.20}
    )
    means, top = sign_means_and_product(triangle, 3)
    for mean in means:
        close(mean, 0.4)
    close(top, 0.0)

    # For rho=0.8 the sharp triangle lower bound is 3*rho-2=0.4.
    extremal = count_symmetric_sign_law(3, {0: 0.70, 1: 0.30})
    means, top = sign_means_and_product(extremal, 3)
    for mean in means:
        close(mean, 0.8)
    close(top, 0.4)

    for k, law in ((2, wedge), (3, triangle), (3, extremal)):
        means, top = sign_means_and_product(law, k)
        rho = means[0]
        lower = max(-1.0, k * rho - (k - 1.0))
        assert lower - TOL <= top <= 1.0 + TOL


def poly_from_support(support) -> int:
    ans = 0
    for exponent in support:
        ans ^= 1 << exponent
    return ans


def poly_support(poly: int):
    return {j for j in range(poly.bit_length()) if (poly >> j) & 1}


def poly_degree(poly: int) -> int:
    if not poly:
        return -1
    return poly.bit_length() - 1


def poly_mul(a: int, b: int) -> int:
    ans = 0
    while b:
        if b & 1:
            ans ^= a
        b >>= 1
        a <<= 1
    return ans


def poly_divmod(a: int, b: int):
    if not b:
        raise ZeroDivisionError
    quotient = 0
    degree_b = poly_degree(b)
    while a and poly_degree(a) >= degree_b:
        shift = poly_degree(a) - degree_b
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def poly_mod(a: int, modulus: int) -> int:
    return poly_divmod(a, modulus)[1]


def unit_order_certificate(shape):
    p = poly_from_support(shape)
    assert p & 1
    residue = 1
    for n in range(1, 1 << (poly_degree(p) + 1)):
        residue = poly_mod(residue << 1, p)
        if residue == 1:
            target = 1 | (1 << n)
            quotient, remainder = poly_divmod(target, p)
            assert remainder == 0
            return n, quotient
    raise AssertionError("finite quotient-ring unit did not repeat")


def colored_boundary(shape, centers):
    boundary = defaultdict(set)
    for center in centers:
        for role, offset in enumerate(shape):
            site = center + offset
            if role in boundary[site]:
                boundary[site].remove(role)
            else:
                boundary[site].add(role)
    return {site: roles for site, roles in boundary.items() if roles}


def test_laurent_two_endpoint_and_colored_boundary():
    shape = (0, 1, 3)
    p = poly_from_support(shape)
    n, q = unit_order_certificate(shape)
    assert poly_mul(p, q) == (1 | (1 << n))
    centers = sorted(poly_support(q))
    assert symmetric_difference(
        [frozenset(c + u for u in shape) for c in centers]
    ) == {0, n}
    assert n <= len(centers) * max(shape)

    typed = colored_boundary(shape, centers)
    assert sum(len(roles) for roles in typed.values()) == (
        len(shape) * len(centers)
    )
    # The uncoloured internal parities cancel, but different role colours
    # remain at at least one internal site.
    assert any(0 < site < n and roles for site, roles in typed.items())


def noisy_parity_block_law(r: int, rho: float):
    law = {}
    for values in product((-1, 1), repeat=r):
        law[values] = (1.0 + rho * product_value(values)) / (2.0 ** r)
    close(sum(law.values()), 1.0)
    return law


def test_independent_role_rematching_and_sparse_density():
    r = 3
    k = 3
    rho = 0.55
    block_law = noisy_parity_block_law(r, rho)
    values = tuple(block_law)
    rematched = defaultdict(float)
    for blocks in product(values, repeat=k):
        block_mass = product_value([block_law[block] for block in blocks])
        for labels in product(range(k), repeat=r):
            output = tuple(blocks[labels[role]][role] for role in range(r))
            rematched[output] += block_mass / (k ** r)

    aligned_weight = k ** (1 - r)
    uniform = 2.0 ** (-r)
    for output in values:
        target = (
            aligned_weight * block_law[output]
            + (1.0 - aligned_weight) * uniform
        )
        close(rematched[output], target)

    # K translated copies of one r-shape occupy at least K+r-1 integer
    # sites, so their untyped dense edge density vanishes like K^(1-r).
    shape = (0, 1, 3)
    centers = tuple(range(10))
    union = {c + u for c in centers for u in shape}
    assert len(union) >= len(centers) + r - 1
    density = len(centers) * factorial(r) / falling(len(union), r)
    upper = (
        len(centers) * factorial(r)
        / falling(len(centers) + r - 1, r)
    )
    assert density <= upper + TOL


def matrix_multiply(a, b):
    rows = len(a)
    middle = len(b)
    columns = len(b[0])
    return [
        [
            sum(a[i][h] * b[h][j] for h in range(middle))
            for j in range(columns)
        ]
        for i in range(rows)
    ]


def test_scalar_origin_noisy_recurrence():
    # Shape {0,1,3}: x_(t+3)=xi_t xor x_t xor x_(t+1).
    shape = (0, 1, 3)
    d = 3
    rho = 0.6
    noise = {0: (1.0 + rho) / 2.0, 1: (1.0 - rho) / 2.0}
    states = tuple(product((0, 1), repeat=d))
    state_index = {state: j for j, state in enumerate(states)}
    transition = [[0.0] * len(states) for _ in states]
    for state in states:
        for xi, mass in noise.items():
            new = xi ^ state[0] ^ state[1]
            target = state[1:] + (new,)
            transition[state_index[state]][state_index[target]] += mass
    for row in transition:
        close(sum(row), 1.0)
    for column in range(len(states)):
        close(sum(row[column] for row in transition), 1.0)

    power = transition
    for _ in range(1, d + 2):
        if min(min(row) for row in power) > 0.0:
            break
        power = matrix_multiply(power, transition)
    else:
        raise AssertionError("full-support register chain is not primitive")

    syndrome_law = defaultdict(float)
    endpoint_law = defaultdict(float)
    for initial in states:
        for xis in product((0, 1), repeat=4):
            mass = 1.0 / len(states)
            for xi in xis:
                mass *= noise[xi]
            path = list(initial) + [0] * 4
            for t, xi in enumerate(xis):
                path[t + d] = xi ^ path[t] ^ path[t + 1]
            syndromes = tuple(
                path[t] ^ path[t + 1] ^ path[t + 3]
                for t in (0, 1, 3)
            )
            assert syndromes == (xis[0], xis[1], xis[3])
            assert (path[0] ^ path[2] ^ path[6]) == (
                xis[0] ^ xis[1] ^ xis[3]
            )
            syndrome_law[syndromes] += mass
            endpoint_law[(path[0], path[2], path[6])] += mass

    for syndromes in product((0, 1), repeat=3):
        target = product_value([noise[xi] for xi in syndromes])
        close(syndrome_law[syndromes], target)
    for endpoints in product((0, 1), repeat=3):
        parity = endpoints[0] ^ endpoints[1] ^ endpoints[2]
        target = (1.0 + rho ** 3 * ((-1) ** parity)) / 8.0
        close(endpoint_law[endpoints], target)


def test_quasigroup_markov_completion():
    # Additive ternary quasigroup q(x,y,z)=x+y+z mod 3.
    group = range(3)
    d = 3
    noise = {0: 0.5, 1: 0.3, 2: 0.2}
    states = tuple(product(group, repeat=d))
    index = {state: j for j, state in enumerate(states)}
    transition = [[0.0] * len(states) for _ in states]
    for state in states:
        for xi, mass in noise.items():
            new = (xi - state[0] - state[1]) % 3
            target = state[1:] + (new,)
            transition[index[state]][index[target]] += mass
    for row in transition:
        close(sum(row), 1.0)
    for column in range(len(states)):
        close(sum(row[column] for row in transition), 1.0)
    power = transition
    for _ in range(1, d):
        power = matrix_multiply(power, transition)
    assert min(min(row) for row in power) > 0.0

    row_law = {}
    for x, y, z in product(group, repeat=3):
        row_law[(x, y, z)] = noise[(x + y + z) % 3] / 9.0
    close(sum(row_law.values()), 1.0)
    for omitted in range(3):
        observed = marginal(
            row_law,
            lambda values, omitted=omitted: tuple(
                value for j, value in enumerate(values) if j != omitted
            ),
        )
        for pair in product(group, repeat=2):
            close(observed[pair], 1.0 / 9.0)


def test_tv_packing_telescope():
    # A finite probability-table instance of the induction inequality used
    # by the translated-block packing lemma.
    alpha = 0.12
    beta = 0.08
    joint = {}
    product_law = {}
    for signs in product((-1, 1), repeat=3):
        joint[signs] = (
            1.0
            + alpha * signs[0] * signs[1]
            + beta * signs[0] * signs[1] * signs[2]
        ) / 8.0
        product_law[signs] = 1.0 / 8.0
    prefix = marginal(joint, lambda signs: signs[:2])
    prefix_product = {signs: 0.25 for signs in product((-1, 1), repeat=2)}
    prefix_times_fresh = {
        signs: prefix[signs[:2]] * 0.5
        for signs in product((-1, 1), repeat=3)
    }
    assert tv(joint, product_law) <= (
        tv(prefix, prefix_product) + tv(joint, prefix_times_fresh) + TOL
    )


def walsh_coeff(function, subset, lane_count):
    ans = 0.0
    for signs in product((-1, 1), repeat=lane_count):
        character = product_value(signs[j] for j in subset)
        ans += function[signs] * character / (2.0 ** lane_count)
    return ans


def test_noisy_parity_tensor_local_bound():
    lane_count = 2
    rho = 0.6
    strings = tuple(product((-1, 1), repeat=lane_count))
    f = {x: (0.7 * x[0] - 0.2 * x[1]) for x in strings}
    g = {x: (0.3 * x[0] + 0.6 * x[1]) for x in strings}
    h = {x: (0.5 * x[0] + 0.4 * x[0] * x[1]) for x in strings}
    for function in (f, g, h):
        assert max(abs(value) for value in function.values()) <= 1.0

    direct = 0.0
    for lanes in product(product((-1, 1), repeat=3), repeat=lane_count):
        xs = tuple(lane[0] for lane in lanes)
        ys = tuple(lane[1] for lane in lanes)
        zs = tuple(lane[2] for lane in lanes)
        mass = 1.0
        for x, y, z in lanes:
            mass *= (1.0 + rho * x * y * z) / 8.0
        direct += mass * f[xs] * g[ys] * h[zs]

    subsets = tuple(
        subset
        for size in range(lane_count + 1)
        for subset in combinations(range(lane_count), size)
    )
    fourier = 0.0
    for subset in subsets:
        fourier += (
            (rho ** len(subset))
            * walsh_coeff(f, subset, lane_count)
            * walsh_coeff(g, subset, lane_count)
            * walsh_coeff(h, subset, lane_count)
        )
    close(direct, fourier)

    means_product = (
        walsh_coeff(f, (), lane_count)
        * walsh_coeff(g, (), lane_count)
        * walsh_coeff(h, (), lane_count)
    )
    assert abs(direct - means_product) <= abs(rho) + TOL

    # Dictators attain the bound exactly.
    dictator = {x: x[0] for x in strings}
    dictator_value = 0.0
    for lanes in product(product((-1, 1), repeat=3), repeat=lane_count):
        xs = tuple(lane[0] for lane in lanes)
        ys = tuple(lane[1] for lane in lanes)
        zs = tuple(lane[2] for lane in lanes)
        mass = 1.0
        for x, y, z in lanes:
            mass *= (1.0 + rho * x * y * z) / 8.0
        dictator_value += mass * dictator[xs] * dictator[ys] * dictator[zs]
    close(dictator_value, rho)


def main():
    tests = [
        test_sidon_wedge_triangle_laws,
        test_sharp_equal_mean_product_bounds,
        test_laurent_two_endpoint_and_colored_boundary,
        test_independent_role_rematching_and_sparse_density,
        test_scalar_origin_noisy_recurrence,
        test_quasigroup_markov_completion,
        test_tv_packing_telescope,
        test_noisy_parity_tensor_local_bound,
    ]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"PASS all {len(tests)} R-638 finite checks")


if __name__ == "__main__":
    main()
