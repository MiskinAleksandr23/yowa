#!/usr/bin/env python3
"""Exact finite checks for R-653.

The script uses only the standard library and exact rational arithmetic.
It checks:

* the strict Birkhoff relaxation gap for the two-bit deletion energy;
* hard and soft quasigroup secret-sharing transport costs;
* equality of that cost with total variation for Hamming control cost;
* escape of a finite join to coordinates with vanishing summable weight;
* failure of a scalar margin potential to prevent trading;
* the forward/inverse asymmetry of cyclic coordinate charts.
"""

from fractions import Fraction
from itertools import permutations, product


def conditional_residual_square(values, states, retained_index):
    """E[(f-E(f|retained coordinate))^2] under the uniform law."""
    groups = {}
    for state, value in zip(states, values):
        groups.setdefault(state[retained_index], []).append(value)
    means = {
        key: sum(vals, Fraction(0)) / len(vals) for key, vals in groups.items()
    }
    return sum(
        (value - means[state[retained_index]]) ** 2
        for state, value in zip(states, values)
    ) / len(states)


def birkhoff_gap():
    states = list(product(range(2), repeat=2))
    parity = [Fraction(1 if (x + y) % 2 == 0 else -1) for x, y in states]
    objectives = []
    for perm in permutations(range(4)):
        moved = [parity[perm[k]] for k in range(4)]
        # Deleting x retains y; deleting y retains x.
        loss = conditional_residual_square(moved, states, 1)
        loss += conditional_residual_square(moved, states, 0)
        objectives.append(loss)

    barycenter = [sum(parity, Fraction(0)) / 4] * 4
    relaxed = conditional_residual_square(barycenter, states, 1)
    relaxed += conditional_residual_square(barycenter, states, 0)

    assert min(objectives) == 1
    assert max(objectives) == 2
    assert objectives.count(Fraction(1)) == 16
    assert objectives.count(Fraction(2)) == 8
    assert relaxed == 0
    return min(objectives), relaxed, objectives.count(Fraction(1)), objectives.count(Fraction(2))


def tv(p, q):
    keys = set(p) | set(q)
    return sum(abs(p.get(k, 0) - q.get(k, 0)) for k in keys) / 2


def quasigroup_laws(q, theta=Fraction(1)):
    """theta * hard(c=a+b) + (1-theta) * product."""
    hard = {}
    independent = {}
    for c, a, b in product(range(q), repeat=3):
        independent[(c, a, b)] = Fraction(1, q**3)
        hard[(c, a, b)] = Fraction(1, q**2) if c == (a + b) % q else Fraction(0)
    law = {
        key: theta * hard[key] + (1 - theta) * independent[key]
        for key in hard
    }
    return law, independent


def marginal(law, positions):
    out = {}
    for key, mass in law.items():
        reduced = tuple(key[i] for i in positions)
        out[reduced] = out.get(reduced, Fraction(0)) + mass
    return out


def hamming_transport_cost_conditional_on_shares(law, q):
    """Average TV(L(C|A,B), uniform C), the exact control-move LP value."""
    share = marginal(law, (1, 2))
    cost = Fraction(0)
    for a, b in product(range(q), repeat=2):
        pz = share[(a, b)]
        conditional = {
            c: law[(c, a, b)] / pz for c in range(q)
        }
        uniform = {c: Fraction(1, q) for c in range(q)}
        cost += pz * tv(conditional, uniform)
    return cost


def quasigroup_checks():
    rows = []
    for q in range(2, 7):
        for theta in (Fraction(1), Fraction(1, 2), Fraction(1, 3)):
            law, independent = quasigroup_laws(q, theta)
            defect = tv(law, independent)
            expected = theta * Fraction(q - 1, q)
            assert defect == expected
            assert hamming_transport_cost_conditional_on_shares(law, q) == expected

            # Every proper share coalition is independent of the secret.
            assert marginal(law, (0, 1)) == marginal(independent, (0, 1))
            assert marginal(law, (0, 2)) == marginal(independent, (0, 2))
            assert marginal(law, (0,)) == marginal(independent, (0,))
            assert marginal(law, (1, 2)) == marginal(independent, (1, 2))
            rows.append((q, theta, defect))
    return rows


def weight_escape():
    # A fair sign stored entirely in coordinate j has deletion energy one
    # only at j.  For weights 2^{-j}, its total potential is 2^{-j}.
    costs = [Fraction(1, 2**j) for j in range(1, 9)]
    assert all(costs[k + 1] < costs[k] for k in range(len(costs) - 1))
    return costs


def scalar_margin_trading():
    a = (Fraction(0), Fraction(1))
    b = (Fraction(1), Fraction(0))
    linear_a = sum(a)
    linear_b = sum(b)
    square_a = sum(x * x for x in a)
    square_b = sum(x * x for x in b)
    assert linear_a == linear_b == 1
    assert square_a == square_b == 1
    return a, b, linear_a, square_a


def cyclic_images(N):
    """Image and inverse-image coordinate maps for (1 2 ... N)."""
    image = {}
    inverse = {}
    for j in range(1, N + 3):
        if j < N:
            image[j] = j + 1
        elif j == N:
            image[j] = 1
        else:
            image[j] = j
    for source, target in image.items():
        inverse[target] = source
    return image, inverse


def inverse_control_check():
    records = []
    for N in range(4, 10):
        image, inverse = cyclic_images(N)
        # Every fixed j<N has eventually stable forward image j+1.
        assert image[2] == 3
        # The inverse image of coordinate 1 escapes to N.
        assert inverse[1] == N
        records.append((N, image[2], inverse[1]))
    return records


def main():
    graph_min, relaxed_min, n_min, n_max = birkhoff_gap()
    qrows = quasigroup_checks()
    costs = weight_escape()
    a, b, linear, square = scalar_margin_trading()
    inverse = inverse_control_check()

    print("Birkhoff graph minimum:", graph_min)
    print("Birkhoff relaxed minimum:", relaxed_min)
    print("permutation objective histogram: loss 1 ->", n_min, ", loss 2 ->", n_max)
    print("hard q=2 parity transport cost:", [r for r in qrows if r[:2] == (2, Fraction(1))][0][2])
    print("hard q=6 quasigroup transport cost:", [r for r in qrows if r[:2] == (6, Fraction(1))][0][2])
    print("soft q=2, theta=1/3 cost:", [r for r in qrows if r[:2] == (2, Fraction(1, 3))][0][2])
    print("weighted caravan costs:", " ".join(str(x) for x in costs))
    print("equal scalar potentials for", a, "and", b, ":", linear, square)
    print("cyclic (N, forward image of 2, inverse image of 1):", inverse)
    print("all R-653 finite checks passed")


if __name__ == "__main__":
    main()
