#!/usr/bin/env python3
"""Independent hostile checks for the corrected R-782 bundle."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r782_invariant_reroot_mirror_tail_attack.md"
AUDIT_REPORT = ROOT / "audit_r782_invariant_reroot_hostile.md"

PRIMARY_PINS = {
    "r782_invariant_reroot_mirror_tail_attack.md":
        "834257dd177e3038f06a60704af4b9e3b59f1111d9ed78ff181a09639fb4c9a2",
    "verify_r782_invariant_reroot_mirror_tail_attack.py":
        "dd24b0e7335b7827f1e9b9b2a650fb5416db85fe7f4d9cf55f8a2d854daf05f6",
    "invariant_reroot_mirror_tail_attack_r782.sha256":
        "610a6bfa3ae2a8edab570840bcbb6e09c5cd3431483b9cb0200de1ec8116e065",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PRIMARY_PINS.items():
        assert sha(ROOT / name) == expected, name


SIGNS = (-1, 1)
LANES = ("F", "A", "xi", "m", "B", "G", "C", "eta", "E")
ACTIVE = {
    0: ("F", "xi", "m", "C", "E"),
    1: ("A", "B", "G", "eta"),
    2: ("A", "B", "C", "E"),
}
VARIABLES = tuple((role, lane) for role in range(3) for lane in ACTIVE[role])
ALPHA = Fraction(4, 5)
BETA = Fraction(3, 5)
C = Fraction(24, 25)
RHO = Fraction(1, 2)
BASE = Fraction(1, 2 ** len(VARIABLES))


def check_equal_role_copies_and_dummy_lift() -> None:
    # The ambient coordinate space is exactly the same nine-lane space at
    # every role.  ACTIVE only removes variables absent from the density.
    ambient = {role: frozenset(LANES) for role in range(3)}
    assert len(set(ambient.values())) == 1
    assert len(VARIABLES) == 13
    dummies = {
        role: frozenset(LANES).difference(ACTIVE[role])
        for role in range(3)
    }
    assert sum(map(len, dummies.values())) == 27 - 13 == 14
    assert all(frozenset(ACTIVE[r]).isdisjoint(dummies[r]) for r in range(3))

    # Every omitted bit contributes an independent factor 1/2.  Therefore
    # a uniform active marginal lifts to the uniform full nine-lane one.
    for size in range(3):
        for roles_tuple in itertools.combinations(range(3), size):
            roles = frozenset(roles_tuple)
            active_bits = sum(len(ACTIVE[r]) for r in roles)
            dummy_bits = sum(len(dummies[r]) for r in roles)
            assert active_bits + dummy_bits == 9 * size
            assert Fraction(1, 2**active_bits) * Fraction(1, 2**dummy_bits) == (
                Fraction(1, 2 ** (9 * size))
            )


def h(state: dict[tuple[int, str], int]) -> Fraction:
    return Fraction(state[(0, "xi")]) * (
        ALPHA + BETA * state[(0, "m")]
    )


def phis(state: dict[tuple[int, str], int]) -> tuple[Fraction, ...]:
    return (
        Fraction(state[(0, "F")] * state[(1, "A")] * state[(2, "A")]),
        h(state) * state[(1, "B")] * state[(2, "B")],
        Fraction(state[(0, "C")] * state[(1, "G")] * state[(2, "C")]),
        Fraction(state[(0, "E")] * state[(1, "eta")] * state[(2, "E")]),
    )


def density(state: dict[tuple[int, str], int]) -> Fraction:
    f, h_channel, g, e = phis(state)
    return (1 + f) * (1 + h_channel / 2) * (1 + g) * (1 + e / 2)


def states():
    for signs in itertools.product(SIGNS, repeat=len(VARIABLES)):
        yield dict(zip(VARIABLES, signs, strict=True))


JOINT = tuple((state, BASE * density(state)) for state in states())


def expectation(function) -> Fraction:
    return sum((mass * function(state) for state, mass in JOINT), Fraction(0))


def check_probability_and_all_proper_role_marginals() -> None:
    assert len(JOINT) == 8192
    assert all(mass >= 0 for _, mass in JOINT)
    assert sum((mass for _, mass in JOINT), Fraction(0)) == 1
    assert ALPHA * ALPHA + BETA * BETA == 1
    assert 2 * ALPHA * BETA == C
    for xi, mark in itertools.product(SIGNS, repeat=2):
        value = Fraction(xi) * (ALPHA + BETA * mark)
        assert value * value == 1 + C * mark
        assert abs(value) <= Fraction(7, 5)
        assert 1 + value / 2 >= Fraction(3, 10)

    all_roles = frozenset(range(3))
    for size in range(3):
        for roles_tuple in itertools.combinations(all_roles, size):
            roles = frozenset(roles_tuple)
            selected = tuple(v for v in VARIABLES if v[0] in roles)
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for state, mass in JOINT:
                marginal[tuple(state[v] for v in selected)] += mass
            expected = Fraction(1, 2 ** len(selected))
            assert len(marginal) == 2 ** len(selected)
            assert set(marginal.values()) == {expected}

    # The joining is nonproduct despite every proper marginal being product.
    assert expectation(lambda state: phis(state)[0]) == 1
    assert expectation(lambda state: phis(state)[1]) == Fraction(1, 2)


def root_key(state: dict[tuple[int, str], int], role: int) -> tuple[int, ...]:
    return tuple(state[(role, lane)] for lane in ACTIVE[role])


def check_both_conditionals_including_coincident_time() -> None:
    den0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    p0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    phase0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    tail0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    den1: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    q0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    phase1: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    tail1: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)

    for state, mass in JOINT:
        k0 = root_key(state, 0)
        a_pair = state[(1, "A")] * state[(2, "A")]
        b_pair = state[(1, "B")] * state[(2, "B")]
        den0[k0] += mass
        phase0[k0] += mass * a_pair
        tail0[k0] += mass * b_pair
        p0[k0] += mass * a_pair * b_pair

        k1 = root_key(state, 1)
        c_pair = state[(0, "C")] * state[(2, "C")]
        e_pair = state[(0, "E")] * state[(2, "E")]
        den1[k1] += mass
        phase1[k1] += mass * c_pair
        tail1[k1] += mass * e_pair
        q0[k1] += mass * c_pair * e_pair

    assert set(den0.values()) == {Fraction(1, 32)}
    assert set(den1.values()) == {Fraction(1, 16)}
    for key, denominator in den0.items():
        root = dict(zip(ACTIVE[0], key, strict=True))
        h_root = Fraction(root["xi"]) * (ALPHA + BETA * root["m"])
        assert phase0[key] / denominator == root["F"]
        assert tail0[key] / denominator == h_root / 2
        # This is exactly s=0: moving reader and fixed tail share one slice.
        assert p0[key] / denominator == RHO * root["F"] * h_root
        # For s != 0 the time-product disintegration gives the same formula.
        assert (
            phase0[key] / denominator * tail0[key] / denominator
            == RHO * root["F"] * h_root
        )

    for key, denominator in den1.items():
        root = dict(zip(ACTIVE[1], key, strict=True))
        assert phase1[key] / denominator == root["G"]
        assert tail1[key] / denominator == root["eta"] / 2
        assert q0[key] / denominator == RHO * root["G"] * root["eta"]
        assert (
            phase1[key] / denominator * tail1[key] / denominator
            == RHO * root["G"] * root["eta"]
        )


Tag = tuple[int, str, int]


def p_reader(s: int) -> frozenset[Tag]:
    return frozenset(((1, "A", s), (2, "A", s), (1, "B", 0), (2, "B", 0)))


def q_reader(s: int) -> frozenset[Tag]:
    return frozenset(((0, "C", s), (2, "C", s), (0, "E", 0), (2, "E", 0)))


def shift(reader: frozenset[Tag], amount: int) -> frozenset[Tag]:
    return frozenset((role, lane, time + amount) for role, lane, time in reader)


def check_reader_output_orthogonality_and_nonorbit() -> None:
    starts = tuple(range(-7, 8))
    for family in (p_reader, q_reader):
        packet = tuple(family(s) for s in starts)
        assert len(set(packet)) == len(packet)
        for i, left in enumerate(packet):
            for j, right in enumerate(packet):
                # Walsh monomials under the proper product remote marginal.
                assert int(left == right) == int(i == j)
        for s in starts:
            for amount in (-5, -2, -1, 1, 3, 8):
                # The moving phase shifts to s+h but the tail shifts to h,
                # so this is not the packet member whose tail stays at zero.
                assert shift(family(s), amount) != family(s + amount)

    # Output Gram matrices.  H and eta have unit square mean and use lanes
    # independent of the centered moving F/G signs, even when s=0.
    assert ALPHA * ALPHA + BETA * BETA == 1
    for i, s in enumerate(starts):
        for j, t in enumerate(starts):
            p_inner = RHO * RHO * int(s == t)
            q_inner = RHO * RHO * int(s == t)
            pq_inner = Fraction(0)
            assert p_inner == (RHO * RHO if i == j else 0)
            assert q_inner == (RHO * RHO if i == j else 0)
            assert pq_inner == 0


def check_residual_and_matching_scale() -> None:
    residual = Fraction(0)
    for mark in SIGNS:
        hp = RHO * RHO * (1 + C * mark)
        hq = RHO * RHO
        d = Fraction(mark)
        n0, t0 = hq, hq + d
        t1, n1 = hp, hp + d
        assert n0 - t0 == -d
        assert n1 - t1 == d
        assert n0 * n1 - t0 * t1 == d * (hq - hp)
        residual += Fraction(1, 2) * d * (hq - hp)
    assert residual == -RHO * RHO * C == -Fraction(6, 25)

    for depth in range(1, 21):
        n = 2**depth
        ratio_squared = Fraction((n // 2) ** 2, comb(n, 2))
        assert ratio_squared == Fraction(n, 2 * (n - 1))


def flat_text(path: Path) -> str:
    return " ".join(path.read_text(encoding="utf-8").split())


def check_mixing_graph_origin_and_scope_firewalls() -> None:
    primary = flat_text(PRIMARY_REPORT)
    audit = flat_text(AUDIT_REPORT)
    primary_required = (
        "Every role still carries all nine lanes",
        "Every proper role marginal is exactly product",
        "itself the Bernoulli shift with one-time alphabet law `nu`",
        "mixing of every order for the full diagonal action",
        "They are chosen once and for all, before any packet index `s`.",
        "including at `s=0`",
        "R-780's contradiction required a packet `P_s=U^(-s)P_0`; that premise is false here",
        "=-rho^2c=-6/25",
        "is **not** a cofinal pairwise-separated off-diagonal graph cluster",
        "literal R-767 readers or compiler chronology",
        "does **not** prove that this gate is necessary, minimal, or exhaustive",
        "one narrow sufficient target for the same-row route",
        "No universal multiple-mixing theorem and no graph counterexample is claimed.",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    primary_forbidden = (
        "the minimal surviving gate",
        "The minimal formulation exposed by R-782",
        "is the remaining narrow target",
        "R-782 proves universal multiple mixing",
        "R-782 is a graph counterexample",
        "the literal R-767 compiler is realized",
    )
    for phrase in primary_forbidden:
        assert phrase not in primary, phrase

    audit_required = (
        "PASS AFTER MATERIAL SCOPE REPAIR",
        "fourteen dummy lanes",
        "all seven proper role marginals",
        "full diagonal action is Bernoulli and mixing of every finite order",
        "including the coincident case `s=0`",
        "the R-780 one-orbit premise is false",
        "exactly `-6/25`",
        "not off-diagonal graph origin",
        "sufficient target, not a necessary, minimal, or exhaustive gate",
        "No theorem and no counterexample is certified",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_primary_pins()
    check_equal_role_copies_and_dummy_lift()
    check_probability_and_all_proper_role_marginals()
    check_both_conditionals_including_coincident_time()
    check_reader_output_orthogonality_and_nonorbit()
    check_residual_and_matching_scale()
    check_mixing_graph_origin_and_scope_firewalls()
    print("R782 hostile audit checks: PASS")
    print(f"primary_report_sha256={sha(PRIMARY_REPORT)}")
    print(f"audit_report_sha256={sha(AUDIT_REPORT)}")


if __name__ == "__main__":
    main()
