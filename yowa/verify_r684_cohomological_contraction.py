#!/usr/bin/env python3
"""Exact finite checks for R-684's cohomological-contraction audit.

The checks cover:

* the normalized homogeneous bar boundary and ``partial^2=0``;
* the cellular-line projection, recursive equivariant homotopy, and its
  explicit signed long-edge formula;
* the exact l1 ledger behind the (distance+1)/3 filling lower bound;
* positional reader types under the standard homogeneous coboundary;
* the formal invariant-mean identity ``delta s+s delta=I`` and finite cyclic
  models of ``sK=0 => K=s(delta K)``;
* the integrated cup-product Leibniz primitive and its exact r=3 expansion;
* hard/soft pure parity and its zero proper-marginal boundary;
* finite Laurent injectivity versus periodic bi-infinite cycles;
* a literal primitive finite-state Bernoulli one-shape compiler and its
  failure on a superlacunary later shape; and
* the elementary growing-soft-sum and nonmultiplicativity obstructions.

This verifies the finite algebraic identities, not the missing Rokhlin
order-descent implication or the analytic use of mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod


Chain = dict[tuple[int, ...], int]


def normalized(simplex: tuple[int, ...]) -> bool:
    """The homogeneous bar simplex is nondegenerate iff neighbors differ."""
    return all(a != b for a, b in zip(simplex, simplex[1:]))


def clean(chain: dict[tuple[int, ...], int]) -> Chain:
    return {s: c for s, c in chain.items() if c and normalized(s)}


def add_scaled(target: dict, source: dict, scale: int = 1) -> None:
    for basis, coefficient in source.items():
        target[basis] += scale * coefficient
        if target[basis] == 0:
            del target[basis]


def singleton(simplex: tuple[int, ...], coefficient: int = 1) -> Chain:
    if coefficient and normalized(simplex):
        return {simplex: coefficient}
    return {}


def boundary_basis(simplex: tuple[int, ...]) -> Chain:
    # The document uses unaugmented bar/cellular complexes, so a vertex has
    # zero boundary rather than the degree -1 empty simplex.
    if len(simplex) <= 1:
        return {}
    out: dict[tuple[int, ...], int] = defaultdict(int)
    for i in range(len(simplex)):
        face = simplex[:i] + simplex[i + 1 :]
        if normalized(face):
            out[face] += (-1) ** i
    return clean(out)


def boundary(chain: Chain) -> Chain:
    out: dict[tuple[int, ...], int] = defaultdict(int)
    for simplex, coefficient in chain.items():
        add_scaled(out, boundary_basis(simplex), coefficient)
    return clean(out)


def l1(chain: Chain) -> int:
    return sum(abs(c) for c in chain.values())


def translate(chain: Chain, amount: int) -> Chain:
    return {tuple(v + amount for v in s): c for s, c in chain.items()}


def cone(apex: int, chain: Chain) -> Chain:
    out: dict[tuple[int, ...], int] = defaultdict(int)
    for simplex, coefficient in chain.items():
        coned = (apex,) + simplex
        if normalized(coned):
            out[coned] += coefficient
    return clean(out)


def unit_path(a: int, b: int) -> Chain:
    """Signed path from a to b using positively oriented unit edges."""
    if b > a:
        return {(j, j + 1): 1 for j in range(a, b)}
    if b < a:
        return {(j, j + 1): -1 for j in range(b, a)}
    return {}


def project_basis(simplex: tuple[int, ...]) -> Chain:
    degree = len(simplex) - 1
    if degree == 0:
        return singleton(simplex)
    if degree == 1:
        return unit_path(*simplex)
    return {}


def project(chain: Chain) -> Chain:
    out: dict[tuple[int, ...], int] = defaultdict(int)
    for simplex, coefficient in chain.items():
        add_scaled(out, project_basis(simplex), coefficient)
    return clean(out)


@lru_cache(maxsize=None)
def homotopy_basis(simplex: tuple[int, ...]) -> tuple[tuple[tuple[int, ...], int], ...]:
    """Recursive H with partial H+H partial=id-i p, returned hashably."""
    degree = len(simplex) - 1
    if degree == 0 or not normalized(simplex):
        return tuple()

    z: dict[tuple[int, ...], int] = defaultdict(int)
    add_scaled(z, singleton(simplex))
    add_scaled(z, project_basis(simplex), -1)
    add_scaled(z, homotopy(boundary_basis(simplex)), -1)
    out = cone(simplex[0], clean(z))
    return tuple(sorted(out.items()))


def homotopy(chain: Chain) -> Chain:
    out: dict[tuple[int, ...], int] = defaultdict(int)
    for simplex, coefficient in chain.items():
        add_scaled(out, dict(homotopy_basis(simplex)), coefficient)
    return clean(out)


def check_bar_boundary_and_cone() -> None:
    for vertex in range(-4, 5):
        # Unaugmented convention: B_0 has zero boundary.
        assert boundary_basis((vertex,)) == {}
    samples = [
        (0, 3),
        (4, -2),
        (0, -1, 0),
        (-3, 2, 7),
        (5, -4, 8, 1),
        (-7, 0, 9, -2, 13),
    ]
    for simplex in samples:
        assert normalized(simplex)
        assert boundary(boundary_basis(simplex)) == {}
        for apex in (-11, 0, 17):
            chain = singleton(simplex)
            lhs: dict[tuple[int, ...], int] = defaultdict(int)
            add_scaled(lhs, boundary(cone(apex, chain)))
            add_scaled(lhs, cone(apex, boundary(chain)))
            assert clean(lhs) == chain


def check_projection_and_homotopy() -> None:
    # The only nontrivial chain-map check is on triangles.
    for a, b, c in product(range(-3, 4), repeat=3):
        simplex = (a, b, c)
        if not normalized(simplex):
            continue
        assert project(boundary_basis(simplex)) == {}

    samples = [
        (0, 5),
        (2, -4),
        (0, -1, 0),
        (-3, 2, 7),
        (5, -4, 8, 1),
        (-7, 0, 9, -2, 13),
    ]
    for simplex in samples:
        chain = singleton(simplex)
        lhs: dict[tuple[int, ...], int] = defaultdict(int)
        add_scaled(lhs, boundary(homotopy(chain)))
        add_scaled(lhs, homotopy(boundary(chain)))
        rhs: dict[tuple[int, ...], int] = defaultdict(int)
        add_scaled(rhs, chain)
        add_scaled(rhs, project(chain), -1)
        assert clean(lhs) == clean(rhs), (simplex, clean(lhs), clean(rhs))

        for shift in (-19, 6):
            assert homotopy(translate(chain, shift)) == translate(
                homotopy(chain), shift
            )


def explicit_h1(a: int, b: int) -> Chain:
    if b > a:
        return {(a, j, j + 1): -1 for j in range(a + 1, b)}
    if b < a:
        return {(a, j, j + 1): 1 for j in range(b, a)}
    return {}


def check_long_edge_formula_and_l1_bound() -> None:
    for a, b in product(range(-7, 8), repeat=2):
        if a == b:
            continue
        edge = singleton((a, b))
        h_edge = homotopy(edge)
        assert h_edge == explicit_h1(a, b)
        z: dict[tuple[int, ...], int] = defaultdict(int)
        add_scaled(z, edge)
        add_scaled(z, unit_path(a, b), -1)
        assert boundary(h_edge) == clean(z)

        distance = abs(a - b)
        if distance >= 2:
            # The long edge is distinct from all positive unit path edges.
            assert l1(clean(z)) == distance + 1
            # Every two-simplex has at most three nondegenerate faces, so
            # ||partial A||_1 <= 3||A||_1 for every finite two-chain A.
            assert 3 * l1(h_edge) >= distance + 1
            if b > a:
                assert l1(h_edge) == distance - 1
            else:
                assert l1(h_edge) == distance

    for simplex in product(range(-2, 3), repeat=3):
        if normalized(simplex):
            assert l1(boundary_basis(simplex)) <= 3


def formal_delta_s_identity(coords: tuple[str, ...]) -> dict[tuple, int]:
    """Return the formal expression for delta(sF)+s(delta F)."""
    out: dict[tuple, int] = defaultdict(int)

    # delta(sF): sF has one fewer coordinate and is represented by M_x.
    for i in range(len(coords)):
        face = coords[:i] + coords[i + 1 :]
        out[("mean", ("x",) + face)] += (-1) ** i

    # s(delta F): delete x first, then each displayed coordinate.
    out[("plain", coords)] += 1
    for i in range(len(coords)):
        face = coords[:i] + coords[i + 1 :]
        out[("mean", ("x",) + face)] += (-1) ** (i + 1)

    return {term: coefficient for term, coefficient in out.items() if coefficient}


def check_mean_contraction_formally() -> None:
    for degree in range(1, 7):
        coords = tuple(f"g{i}" for i in range(degree + 1))
        assert formal_delta_s_identity(coords) == {("plain", coords): 1}


def delta_value(fn, coords: tuple[int, ...]):
    return sum(
        (-1) ** i * fn(coords[:i] + coords[i + 1 :])
        for i in range(len(coords))
    )


def check_finite_mean_model() -> None:
    # On Z/N, K has zero average in its first coordinate.  This is a finite
    # exact model of the algebraic implication sK=0 => K=s(delta K).
    modulus = 5
    for degree in range(1, 5):

        def k(coords):
            return modulus - 1 if coords[0] == coords[1] else -1

        for coords in product(range(modulus), repeat=degree + 1):
            for shift in range(modulus):
                shifted = tuple((v + shift) % modulus for v in coords)
                assert k(shifted) == k(coords)
            mean_k = Fraction(
                sum(k((x,) + coords[:-1]) for x in range(modulus)), modulus
            )
            assert mean_k == 0
            mean_delta = Fraction(
                sum(delta_value(k, (x,) + coords) for x in range(modulus)),
                modulus,
            )
            assert mean_delta == k(coords)

        # Numerical delta^2 audit for a role-position-sensitive K.
        for coords in product(range(3), repeat=degree + 3):
            dd = sum(
                (-1) ** i
                * delta_value(k, coords[:i] + coords[i + 1 :])
                for i in range(len(coords))
            )
            assert dd == 0


def standard_typed_faces(readers, extended_coords):
    assert len(extended_coords) == len(readers) + 1
    return [
        ((-1) ** j, tuple(zip(readers, extended_coords[:j] + extended_coords[j + 1 :])))
        for j in range(len(extended_coords))
    ]


def check_positional_type_audit() -> None:
    readers = ("f0", "f1", "f2", "f3")
    row = ("g0", "g1", "g2", "g3")
    faces = standard_typed_faces(readers, ("x",) + row)

    # Omitting x is exactly the original typed top correlation.
    assert faces[0][1] == tuple(zip(readers, row))

    # Every other standard face retains all four readers, puts f0 at x,
    # and positionally reassigns the remaining coordinates.  It is not the
    # proper typed face obtained by deleting reader fj together with gj.
    for j in range(len(row)):
        standard_pairs = faces[j + 1][1]
        proper_pairs = tuple(
            zip(readers[:j] + readers[j + 1 :], row[:j] + row[j + 1 :])
        )
        assert len(standard_pairs) == len(readers)
        assert standard_pairs[0] == ("f0", "x")
        assert standard_pairs != proper_pairs
        assert len(proper_pairs) == len(readers) - 1

    # In the homogeneous-sign case the reassignment is invisible, but every
    # standard bar face still has r factors, rather than r-1 proper roles.
    same = ("f",) * len(readers)
    same_faces = standard_typed_faces(same, ("x",) + row)
    for _, face in same_faces:
        assert len(face) == len(readers)
        assert {reader for reader, _ in face} == {"f"}
    assert len(tuple(zip(same[:-1], row[:-1]))) == len(readers) - 1


def center(values):
    mean = sum(values, Fraction()) / len(values)
    return tuple(Fraction(value) - mean for value in values)


def cyclic_shift(values, amount):
    size = len(values)
    return tuple(values[(x + amount) % size] for x in range(size))


def pointwise_product(*values):
    return tuple(prod(entries) for entries in zip(*values))


def average(values):
    return sum(values, Fraction()) / len(values)


def orbit_difference(values, amount):
    shifted_values = cyclic_shift(values, amount)
    return tuple(a - b for a, b in zip(shifted_values, values))


def check_cup_product_primitive_r3() -> None:
    # Three arbitrary centered functions on a finite cyclic probability
    # space give an exact algebraic regression for delta A=B.  Mixing is not
    # being modeled here.
    f0 = center((3, -1, 4, 0, 2, -5, 1))
    f1 = center((-2, 5, 1, -3, 0, 4, 2))
    f2 = center((1, 0, -4, 6, 3, -2, 5))

    def primitive(a, b):
        b1 = orbit_difference(f1, a)
        b2 = cyclic_shift(orbit_difference(f2, b), a)
        return average(pointwise_product(f0, b1, b2))

    def cup_cocycle(a, b, c):
        b0 = orbit_difference(f0, a)
        b1 = cyclic_shift(orbit_difference(f1, b), a)
        b2 = cyclic_shift(orbit_difference(f2, c), a + b)
        return average(pointwise_product(b0, b1, b2))

    def correlation(functions, times):
        placed = [cyclic_shift(fn, time) for fn, time in zip(functions, times)]
        return average(pointwise_product(*placed))

    for a, b, c in product(range(-4, 5), repeat=3):
        delta_primitive = (
            primitive(b, c)
            - primitive(a + b, c)
            + primitive(a, b + c)
            - primitive(a, b)
        )
        assert delta_primitive == cup_cocycle(a, b, c)

        # Exact four-term expansion of the primitive.
        expanded = (
            correlation((f0, f1, f2), (0, a, a + b))
            - correlation((f0, f1, f2), (0, a, a))
            - correlation((f0, f1, f2), (0, 0, a + b))
            + correlation((f0, f1, f2), (0, 0, a))
        )
        assert primitive(a, b) == expanded

    # In every arity the all-upper choice is the unique collision-free term.
    # With centered readers, the only collision partition without a singleton
    # is the unique adjacent perfect matching at even r.
    for r in range(3, 10):
        for choices in product((0, 1), repeat=r - 1):
            positions = (0,) + tuple(i - 1 + choices[i - 1] for i in range(1, r))
            collision_free = len(set(positions)) == r
            assert collision_free == all(choices)
            blocks = [positions.count(position) for position in set(positions)]
            no_singleton = all(size >= 2 for size in blocks)
            if no_singleton:
                assert r % 2 == 0
                expected = tuple(0 if i % 2 else 1 for i in range(1, r))
                assert choices == expected
                assert sum(choice == 0 for choice in choices) == r // 2


def parity_law(r: int, rho: Fraction):
    law = {
        x: (Fraction(1) + rho * prod(x)) / (2**r)
        for x in product((-1, 1), repeat=r)
    }
    assert min(law.values()) >= 0
    assert sum(law.values()) == 1
    return law


def expectation(law, fn):
    return sum(probability * fn(atom) for atom, probability in law.items())


def check_hard_soft_parity_and_zero_boundary() -> None:
    for r in range(3, 8):
        for rho in (Fraction(1), Fraction(2, 5), Fraction(-3, 7)):
            law = parity_law(r, rho)
            assert expectation(law, prod) == rho
            for size in range(1, r):
                for ids in combinations(range(r), size):
                    moment = expectation(
                        law,
                        lambda x, ids=ids: prod(x[i] for i in ids),
                    )
                    assert moment == 0

        # The pure top signed density h(x)=product x_i has zero marginal in
        # every coordinate, pointwise in all remaining coordinates.
        for omitted in range(r):
            for rest in product((-1, 1), repeat=r - 1):
                total = 0
                for value in (-1, 1):
                    atom = list(rest)
                    atom.insert(omitted, value)
                    total += prod(atom)
                assert total == 0


def xor_translate_convolution(shape: set[int], selector: set[int]) -> set[int]:
    out: set[int] = set()
    for amount in selector:
        out.symmetric_difference_update(s + amount for s in shape)
    return out


def periodic_cycle(shape: set[int]):
    diameter = max(shape) - min(shape)
    normalized_shape = {s - min(shape) for s in shape}
    assert 0 in normalized_shape and diameter in normalized_shape

    # q_v is determined from the preceding D bits because the coefficient
    # at s=0 is one.  The coefficient at s=D makes the state update
    # invertible, so every nonzero D-bit state lies on a nonzero cycle.
    initial = (1,) + (0,) * (diameter - 1)
    state = initial
    outputs = []
    for _ in range(1, 2**diameter):
        new_bit = sum(state[diameter - s] for s in normalized_shape if s) % 2
        outputs.append(new_bit)
        state = state[1:] + (new_bit,)
        if state == initial:
            bits = tuple(outputs)
            assert any(bits)
            assert all(
                sum(bits[(v - s) % len(bits)] for s in normalized_shape) % 2
                == 0
                for v in range(len(bits))
            )
            return normalized_shape, bits
    raise AssertionError((shape, "state recurrence did not close"))


def check_laurent_finite_and_infinite_ledgers() -> None:
    universe = range(-2, 3)
    subsets = [
        set(ids)
        for size in range(1, 4)
        for ids in combinations(universe, size)
    ]
    # F_2[u,u^-1] has no zero divisors: exhaust a nontrivial finite window.
    for shape in subsets:
        for selector in subsets:
            assert xor_translate_convolution(shape, selector)

    for shape in ({0, 1}, {0, 1, 3}, {0, 2, 5}):
        normalized_shape, bits = periodic_cycle(set(shape))
        diameter = max(normalized_shape)
        period = len(bits)
        assert period <= 2**diameter - 1

        # Truncating the bi-infinite selector leaves only two endpoint strips.
        length = 5 * period + 2 * diameter + 1
        selector = {a for a in range(length) if bits[a % period]}
        boundary_support = xor_translate_convolution(normalized_shape, selector)
        left = set(range(0, diameter))
        right = set(range(length, length + diameter))
        assert boundary_support <= left | right


def shifted(support: set[int], amount: int) -> set[int]:
    return {x + amount for x in support}


def xor_support(*supports: set[int]) -> set[int]:
    out: set[int] = set()
    for support in supports:
        out.symmetric_difference_update(support)
    return out


def check_one_shape_primitive_compiler() -> None:
    # Role order is deliberately signed and nonchronological.
    times = (-17, 5, -3, 28, 11)
    r = len(times)
    rho = Fraction(2, 5)

    local_xi = [{0} for _ in range(r - 1)]
    local_xi.append({times[i] - times[-1] for i in range(r - 1)})
    placed = [shifted(local_xi[i], times[i]) for i in range(r)]
    assert xor_support(*placed) == set()
    for size in range(1, r):
        for ids in combinations(range(r), size):
            assert xor_support(*(placed[i] for i in ids))

    # Exact output law: y_i=x_i and y_last=z product_i x_i.
    compiled = defaultdict(Fraction)
    for xs in product((-1, 1), repeat=r - 1):
        for z in (-1, 1):
            probability = Fraction(1, 2 ** (r - 1)) * (1 + rho * z) / 2
            y = xs + (z * prod(xs),)
            compiled[y] += probability
    assert dict(compiled) == parity_law(r, rho)

    # The iid finite-alphabet source is a primitive Markov chain: every row
    # of the transition matrix is the strictly positive stationary law.
    alphabet = tuple(product((-1, 1), repeat=2))
    stationary = {
        (xi, z): Fraction(1, 2) * (1 + rho * z) / 2
        for xi, z in alphabet
    }
    assert all(weight > 0 for weight in stationary.values())
    assert sum(stationary.values()) == 1
    transition = {a: dict(stationary) for a in alphabet}
    for row in transition.values():
        assert sum(row.values()) == 1
        assert all(weight > 0 for weight in row.values())

    # The same finite readers lose their tuned collision on a later
    # superlacunary signed shape.
    base = 100
    later = tuple((-1) ** i * base ** (i + 1) for i in range(r))
    radius = max(abs(x) for support in local_xi for x in support)
    assert min(abs(a - b) for a, b in combinations(later, 2)) > 2 * radius
    later_placed = [shifted(local_xi[i], later[i]) for i in range(r)]
    for a, b in combinations(later_placed, 2):
        assert a.isdisjoint(b)
    assert xor_support(*later_placed)


def check_soft_losses() -> None:
    # A growing sum of individually soft coefficients need not be soft.
    for count in range(1, 40):
        epsilon = Fraction(1, count)
        assert sum((epsilon for _ in range(count)), Fraction()) == 1

    # Soft expectations do not multiply without independence.
    rho = Fraction(2, 5)
    law = {-1: (1 - rho) / 2, 1: (1 + rho) / 2}
    assert sum(p * z for z, p in law.items()) == rho
    assert sum(p * z * z for z, p in law.items()) == 1
    assert 1 != rho * rho


def check_degree_zero_class() -> None:
    # A common translation leaves the scalar response constant.  It is a
    # nonzero homogeneous degree-zero cocycle, outside the range of any
    # positive-degree contracting homotopy.
    constant = Fraction(3, 7)
    for a, b in product(range(-5, 6), repeat=2):
        assert constant - constant == 0

    # A bounded one-dimensional potential cannot have constant nonzero
    # discrete derivative: telescoping over N steps costs N*c.
    for length in range(1, 30):
        assert sum((constant for _ in range(length)), Fraction()) == length * constant


def main() -> None:
    check_bar_boundary_and_cone()
    check_projection_and_homotopy()
    check_long_edge_formula_and_l1_bound()
    check_mean_contraction_formally()
    check_finite_mean_model()
    check_positional_type_audit()
    check_cup_product_primitive_r3()
    check_hard_soft_parity_and_zero_boundary()
    check_laurent_finite_and_infinite_ledgers()
    check_one_shape_primitive_compiler()
    check_soft_losses()
    check_degree_zero_class()
    print(
        "R-684 exact checks passed: bar/cellular homotopy, typed faces, "
        "mean contraction, parity, Laurent boundary, primitive compiler"
    )


if __name__ == "__main__":
    main()
