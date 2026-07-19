#!/usr/bin/env python3
"""Independent exact audit ledger for frozen R-700.

This checker intentionally does not reuse the primary support routines.  It
tests four different pieces of the argument:

* arbitrary internal/block face projectivity on literal finite signed
  one-orbit sum grids;
* exact thin-character moments in a nonproduct recursively proper hierarchy
  with a biased base sign, using rational arithmetic;
* the sandwich/cancellation residual and the sharp r=3,4,5 kernel boundary;
* the four-face pointwise error estimate used for the L2 bound.

The weak-limit and physical-typing assertions remain mathematical statements,
not claims that can be certified by a finite program.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "same_source_face_sandwich_r700.md"
PRIMARY_CHECKER = ROOT / "verify_r700_same_source_face_sandwich.py"
EXPECTED_PRIMARY = "643dc84f69cf794cdbcb2dde25cfbdbb7514caf63688ab67807c541f2f4e82a4"
EXPECTED_CHECKER = "5346e6b742cbe86e064a9beb5eb2d6c81b7a768e7580dfdd6130f8b205f7668a"


Word = tuple[int, ...]


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def words(r: int, d: int) -> list[Word]:
    return list(product(range(r), repeat=d))


def finite_grid_distribution(
    modulus: int, rows: tuple[tuple[int, ...], ...]
) -> Counter[tuple[int, ...]]:
    """Law of (x+sum_q p_q(w_q))_w for uniform x in Z/modulus."""
    if not rows:
        grid_words = [()]
    else:
        grid_words = words(len(rows[0]), len(rows))
    return Counter(
        tuple(
            (x + sum(rows[q][letter] for q, letter in enumerate(word)))
            % modulus
            for word in grid_words
        )
        for x in range(modulus)
    )


def restrict_distribution(
    law: Counter[tuple[int, ...]],
    r: int,
    d: int,
    fixed: dict[int, int],
) -> Counter[tuple[int, ...]]:
    source_words = words(r, d)
    keep = [
        pos
        for pos, word in enumerate(source_words)
        if all(word[q] == label for q, label in fixed.items())
    ]
    return Counter({tuple(atom[pos] for pos in keep): count for atom, count in law.items()})


def verify_literal_internal_faces() -> None:
    # Each axis has its own signed finite row.  No positivity chamber or
    # scale ordering is built into these values.
    modulus = 29
    rows = (
        (0, 7, -11),
        (13, -5, 2),
        (-17, 4, 19),
        (6, -23, 1),
    )
    r, d = 3, len(rows)
    full = finite_grid_distribution(modulus, rows)

    # Test every nonempty proper block of fixed axes and every label word.
    checks = 0
    for h in range(1, d):
        for axes in combinations(range(d), h):
            remaining_rows = tuple(row for q, row in enumerate(rows) if q not in axes)
            expected = finite_grid_distribution(modulus, remaining_rows)
            for labels in product(range(r), repeat=h):
                fixed = dict(zip(axes, labels, strict=True))
                observed = restrict_distribution(full, r, d, fixed)
                assert observed == expected
                checks += 1
    assert checks == sum(
        len(list(combinations(range(d), h))) * r**h for h in range(1, d)
    )
    print("literal signed internal/block faces:", checks, "exact laws PASS")


Distribution = dict[tuple[int, ...], Fraction]


def product_weight(dist: Distribution, states: tuple[tuple[int, ...], ...]) -> Fraction:
    out = Fraction(1)
    for state in states:
        out *= dist[state]
    return out


def recursively_proper_lift(
    previous: Distribution, r: int, theta: Fraction
) -> Distribution:
    """Add a pure r-way density, leaving every proper slab marginal product."""
    old_states = tuple(previous)
    anchor = old_states[0]
    anchor_mass = previous[anchor]

    def h(state: tuple[int, ...]) -> Fraction:
        return Fraction(state == anchor) - anchor_mass

    out: Distribution = {}
    old_size = len(anchor)
    for slabs in product(old_states, repeat=r):
        interaction = Fraction(1)
        for slab in slabs:
            interaction *= h(slab)
        weight = product_weight(previous, slabs) * (1 + theta * interaction)
        assert weight > 0
        # Coordinates are newest-to-oldest: old word first, new oldest label
        # second.  Thus the oldest label is the fast index.
        atom = tuple(slabs[j][old_pos] for old_pos in range(old_size) for j in range(r))
        out[atom] = out.get(atom, Fraction(0)) + weight
    assert sum(out.values(), Fraction(0)) == 1
    return out


def oldest_slab(atom: tuple[int, ...], r: int, label: int) -> tuple[int, ...]:
    return tuple(atom[pos] for pos in range(label, len(atom), r))


def verify_proper_marginals(high: Distribution, low: Distribution, r: int) -> None:
    for size in range(1, r):
        for labels in combinations(range(r), size):
            observed: dict[tuple[tuple[int, ...], ...], Fraction] = {}
            for atom, mass in high.items():
                key = tuple(oldest_slab(atom, r, label) for label in labels)
                observed[key] = observed.get(key, Fraction(0)) + mass
            expected = {
                states: product_weight(low, states)
                for states in product(tuple(low), repeat=size)
            }
            assert observed == expected


def support_width(mask: int, r: int, d: int, axis: int) -> int:
    grid_words = words(r, d)
    return len({word[axis] for pos, word in enumerate(grid_words) if (mask >> pos) & 1})


def character_moment(dist: Distribution, mask: int) -> Fraction:
    value = Fraction(0)
    for atom, mass in dist.items():
        phase = 1
        for pos, sign in enumerate(atom):
            if (mask >> pos) & 1:
                phase *= sign
        value += mass * phase
    return value


def verify_biased_thin_moments() -> None:
    # P(z=+1)=2/3, so m=1/3.  The added top interactions make both higher
    # laws genuinely nonproduct while preserving all proper slab marginals.
    base: Distribution = {(-1,): Fraction(1, 3), (1,): Fraction(2, 3)}
    mu1 = recursively_proper_lift(base, 3, Fraction(1, 2))
    mu2 = recursively_proper_lift(mu1, 3, Fraction(2, 5))
    verify_proper_marginals(mu1, base, 3)
    verify_proper_marginals(mu2, mu1, 3)

    m = Fraction(1, 3)
    tested = 0
    nonthin_deviation = False
    for mask in range(1 << 9):
        moment = character_moment(mu2, mask)
        expected = m ** mask.bit_count()
        thin = all(support_width(mask, 3, 2, axis) < 3 for axis in range(2))
        if thin:
            assert moment == expected
            tested += 1
        elif moment != expected:
            nonthin_deviation = True
    assert tested > 0 and nonthin_deviation
    print("biased nonproduct recursive law:", tested, "thin moments exact PASS")


def xor_rectangles(a: set[Word], c: set[Word]) -> set[Word]:
    left = {u + v for u in a for v in c}
    right = {u + v for u in c for v in a}
    return left ^ right


def even_tensor_basis(r: int, d: int) -> list[set[Word]]:
    basis: list[set[Word]] = []
    for pivots in product(range(r - 1), repeat=d):
        vector = {
            tuple(pivots[q] if bit[q] == 0 else r - 1 for q in range(d))
            for bit in product((0, 1), repeat=d)
        }
        basis.append(vector)
    return basis


def annihilates_even_tensor(exponent: set[Word], r: int, d: int) -> bool:
    return all(len(exponent & vector) % 2 == 0 for vector in even_tensor_basis(r, d))


def verify_sandwich_and_small_r_boundary() -> None:
    # r=3: the complete static stress from R-697.
    r3_pairs = (
        {(0, 0), (1, 1)},
        {(0, 2), (2, 1)},
        {(1, 2), (2, 0)},
    )
    assert len(set().union(*r3_pairs)) == 6
    for remote in r3_pairs[1:]:
        residual = xor_rectangles(r3_pairs[0], remote)
        assert len(residual) == 8
        assert annihilates_even_tensor(residual, 3, 4)
        assert any(support_width(sum(1 << i for i, w in enumerate(words(3, 4)) if w in residual), 3, 4, q) == 3 for q in range(4))

    # r=4: complementary pairs in one row are disjoint aliases and attain
    # width four, so strict-thin recursion cannot be invoked.
    a4 = {(0, 0), (0, 1)}
    c4 = {(0, 2), (0, 3)}
    b4 = xor_rectangles(a4, c4)
    assert len(b4) == 8 and annihilates_even_tensor(b4, 4, 4)
    assert max(len({word[q] for word in b4}) for q in range(4)) == 4

    # r=5: use a concrete globally disjoint pair.  The weight-eight word is
    # thin in every coordinate and cannot annihilate W_5^{tensor 4}.
    a5 = {(0, 4), (0, 0)}
    c5 = {(1, 0), (1, 1)}
    b5 = xor_rectangles(a5, c5)
    assert len(b5) == 8
    assert all(len({word[q] for word in b5}) <= 4 < 5 for q in range(4))
    assert not annihilates_even_tensor(b5, 5, 4)

    # Target cancellation is formal: A x A occurs once in each direction.
    target_forward = {u + v for u in a5 for v in a5}
    target_reverse = {u + v for u in a5 for v in a5}
    assert target_forward ^ target_reverse == set()
    print("sandwich residual and r=3/4/5 threshold: PASS")


def verify_four_face_error() -> None:
    # For normalized sign phases v_j=sigma*F_j, each target is +1.  The
    # pointwise telescoping inequality implies the L2 constant four by
    # Minkowski.  Exhaustion checks the exact sign alphabet used here.
    worst_ratio = Fraction(0)
    for phases in product((-1, 1), repeat=4):
        lhs = abs(phases[0] * phases[1] * phases[2] * phases[3] - 1)
        rhs = sum(abs(phase - 1) for phase in phases)
        assert lhs <= rhs
        if rhs:
            worst_ratio = max(worst_ratio, Fraction(lhs, rhs))
    assert worst_ratio == 1
    print("four-face pointwise/L2 telescoping constant: PASS")


def main() -> None:
    assert digest(PRIMARY) == EXPECTED_PRIMARY
    assert digest(PRIMARY_CHECKER) == EXPECTED_CHECKER
    verify_literal_internal_faces()
    verify_biased_thin_moments()
    verify_sandwich_and_small_r_boundary()
    verify_four_face_error()
    print("independent hostile audit of frozen R-700: PASS")


if __name__ == "__main__":
    main()
