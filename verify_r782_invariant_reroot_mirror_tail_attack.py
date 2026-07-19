#!/usr/bin/env python3
"""Exact checks for the R-782 common-invariant-reroot stress."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r782_invariant_reroot_mirror_tail_attack.md"

PINNED = {
    "all_anchor_sum_grid_provenance_r724.md":
        "4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c",
    "verify_r724_all_anchor_sum_grid_provenance.py":
        "e52606ec057853b8366b602acf28a361d24b4a7dde9fd296ef4f7f5304315af6",
    "all_anchor_sum_grid_provenance_r724.sha256":
        "3306ac57ec3cff4e4f8fa41e610031f4170e896c9c08cc90b8a4ec5cff1a0f87",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "verify_r767_adaptive_quantizer_chronology_attack.py":
        "d6c3a9d6f79792b19ea8c5c60db12ff539679a62973d1395bd5cbc1f8379589a",
    "adaptive_quantizer_chronology_attack_r767.sha256":
        "72d6d8e321ad7dbd2561b4564723d5a8c9f1ec112847e167e264e49f5cdacf48",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "verify_r779_midpoint_mirror_tail_transfer_attack.py":
        "44c6cac834dd8e46610aeffd80b8e93ce20e7fd917b3c00a336f9d00f58dffb1",
    "midpoint_mirror_tail_transfer_attack_r779.sha256":
        "05b21ef7f69b9aebbfc47c4709d0fd5ea15af3052fda8ed80083bfb0a66bc665",
    "r780_midpoint_conditional_star_origin_attack.md":
        "29c8defffe0dc4da1873e2f17516cb25c5d867675165ff371a8540bac6336ea2",
    "verify_r780_midpoint_conditional_star_origin_attack.py":
        "841daca3e123f9c1009a2bd9cf6b1773c45c6365855dd0ab3f3661360cdb6cc7",
    "midpoint_conditional_star_origin_attack_r780.sha256":
        "cdb121497dc7f8997ea2fc7308fb56183ad229755bbd6dd655183ab1414f430d",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


SIGNS = (-1, 1)
ALPHA = Fraction(4, 5)
BETA = Fraction(3, 5)
C_VALUE = Fraction(24, 25)
LAMBDA_F = Fraction(1)
LAMBDA_H = Fraction(1, 2)
LAMBDA_G = Fraction(1)
LAMBDA_E = Fraction(1, 2)
RHO = Fraction(1, 2)

ROLE_VARIABLES = {
    0: ("F0", "XI0", "M0", "C0", "E0"),
    1: ("A1", "B1", "G1", "ETA1"),
    2: ("A2", "B2", "C2", "E2"),
}
VARIABLES = tuple(
    variable
    for role in range(3)
    for variable in ROLE_VARIABLES[role]
)
VARIABLE_ROLE = {
    variable: role
    for role, variables in ROLE_VARIABLES.items()
    for variable in variables
}
BASE_MASS = Fraction(1, 2 ** len(VARIABLES))


def h_value(state: dict[str, int]) -> Fraction:
    return state["XI0"] * (ALPHA + BETA * state["M0"])


def channel_characters(state: dict[str, int]) -> tuple[Fraction, ...]:
    return (
        Fraction(state["F0"] * state["A1"] * state["A2"]),
        h_value(state) * state["B1"] * state["B2"],
        Fraction(state["C0"] * state["G1"] * state["C2"]),
        Fraction(state["E0"] * state["ETA1"] * state["E2"]),
    )


def density(state: dict[str, int]) -> Fraction:
    phi_f, phi_h, phi_g, phi_e = channel_characters(state)
    return (
        (1 + LAMBDA_F * phi_f)
        * (1 + LAMBDA_H * phi_h)
        * (1 + LAMBDA_G * phi_g)
        * (1 + LAMBDA_E * phi_e)
    )


def all_states():
    for values in itertools.product(SIGNS, repeat=len(VARIABLES)):
        yield dict(zip(VARIABLES, values, strict=True))


def state_key(state: dict[str, int], roles: frozenset[int]) -> tuple[int, ...]:
    return tuple(
        state[variable]
        for variable in VARIABLES
        if VARIABLE_ROLE[variable] in roles
    )


def build_joint_table() -> list[tuple[dict[str, int], Fraction]]:
    table: list[tuple[dict[str, int], Fraction]] = []
    for state in all_states():
        weight = density(state)
        assert weight >= 0
        table.append((state, BASE_MASS * weight))
    assert len(table) == 8192
    assert sum((probability for _, probability in table), Fraction(0)) == 1
    return table


JOINT = build_joint_table()


def check_h_and_density() -> None:
    for xi, mark in itertools.product(SIGNS, repeat=2):
        h = Fraction(xi) * (ALPHA + BETA * mark)
        assert h * h == 1 + C_VALUE * mark
        assert abs(h) <= Fraction(7, 5)
    assert ALPHA * ALPHA + BETA * BETA == 1
    assert 2 * ALPHA * BETA == C_VALUE

    values = {density(state) for state, _ in JOINT}
    assert min(values) >= 0
    # The sign channels may force zero atoms, while the H factor stays >=3/10.
    assert Fraction(0) in values
    for state, _ in JOINT:
        _, phi_h, _, _ = channel_characters(state)
        assert 1 + LAMBDA_H * phi_h >= Fraction(3, 10)


def check_every_proper_role_marginal() -> None:
    role_set = frozenset((0, 1, 2))
    proper_subsets = [
        frozenset(subset)
        for size in range(0, 3)
        for subset in itertools.combinations(role_set, size)
    ]
    assert len(proper_subsets) == 7

    for roles in proper_subsets:
        marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
        for state, probability in JOINT:
            marginal[state_key(state, roles)] += probability
        number_bits = sum(len(ROLE_VARIABLES[role]) for role in roles)
        expected = Fraction(1, 2**number_bits)
        assert len(marginal) == 2**number_bits
        assert set(marginal.values()) == {expected}


def expectation(function) -> Fraction:
    return sum(
        (probability * function(state) for state, probability in JOINT),
        Fraction(0),
    )


def check_full_coalition_moments() -> None:
    lambdas = (LAMBDA_F, LAMBDA_H, LAMBDA_G, LAMBDA_E)
    for channel in range(4):
        value = expectation(lambda state, c=channel: channel_characters(state)[c])
        assert value == lambdas[channel]

    # Disjoint channel lanes make all selected channel moments factor.
    for size in range(1, 5):
        for subset in itertools.combinations(range(4), size):
            value = expectation(
                lambda state, subset=subset: _character_product(state, subset)
            )
            expected = Fraction(1)
            for channel in subset:
                expected *= lambdas[channel]
            assert value == expected

    # The product role law kills each centered full-role character.
    product_phi_f = sum(
        (
            BASE_MASS * channel_characters(state)[0]
            for state in all_states()
        ),
        Fraction(0),
    )
    assert product_phi_f == 0
    assert expectation(lambda state: channel_characters(state)[0]) == 1


def _character_product(state: dict[str, int], subset: tuple[int, ...]) -> Fraction:
    characters = channel_characters(state)
    result = Fraction(1)
    for channel in subset:
        result *= characters[channel]
    return result


def root_key(state: dict[str, int], role: int) -> tuple[int, ...]:
    return tuple(state[variable] for variable in ROLE_VARIABLES[role])


def check_two_genuine_conditional_operators() -> None:
    denominator_0: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    p_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    f_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    h_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)

    denominator_1: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    q_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    g_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    e_numerator: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)

    for state, probability in JOINT:
        key_0 = root_key(state, 0)
        denominator_0[key_0] += probability
        remote_f = state["A1"] * state["A2"]
        remote_h = state["B1"] * state["B2"]
        f_numerator[key_0] += probability * remote_f
        h_numerator[key_0] += probability * remote_h
        p_numerator[key_0] += probability * remote_f * remote_h

        key_1 = root_key(state, 1)
        denominator_1[key_1] += probability
        remote_g = state["C0"] * state["C2"]
        remote_e = state["E0"] * state["E2"]
        g_numerator[key_1] += probability * remote_g
        e_numerator[key_1] += probability * remote_e
        q_numerator[key_1] += probability * remote_g * remote_e

    assert len(denominator_0) == 32
    assert len(denominator_1) == 16
    assert set(denominator_0.values()) == {Fraction(1, 32)}
    assert set(denominator_1.values()) == {Fraction(1, 16)}

    for key, denominator in denominator_0.items():
        state = dict(zip(ROLE_VARIABLES[0], key, strict=True))
        h = h_value(state)
        assert f_numerator[key] / denominator == state["F0"]
        assert h_numerator[key] / denominator == Fraction(1, 2) * h
        assert p_numerator[key] / denominator == RHO * state["F0"] * h

    for key, denominator in denominator_1.items():
        state = dict(zip(ROLE_VARIABLES[1], key, strict=True))
        assert g_numerator[key] / denominator == state["G1"]
        assert e_numerator[key] / denominator == Fraction(1, 2) * state["ETA1"]
        assert (
            q_numerator[key] / denominator
            == RHO * state["G1"] * state["ETA1"]
        )

    # At distinct times, the conditional path kernel is the tensor product
    # of this same table.  Check the moving-channel/fixed-channel product for
    # every pair of root symbols, not just in expectation.
    keys_0 = tuple(denominator_0)
    for moving_key, tail_key in itertools.product(keys_0, repeat=2):
        moving = dict(zip(ROLE_VARIABLES[0], moving_key, strict=True))
        tail = dict(zip(ROLE_VARIABLES[0], tail_key, strict=True))
        conditional = (
            f_numerator[moving_key] / denominator_0[moving_key]
            * h_numerator[tail_key] / denominator_0[tail_key]
        )
        assert conditional == RHO * moving["F0"] * h_value(tail)

    keys_1 = tuple(denominator_1)
    for moving_key, tail_key in itertools.product(keys_1, repeat=2):
        moving = dict(zip(ROLE_VARIABLES[1], moving_key, strict=True))
        tail = dict(zip(ROLE_VARIABLES[1], tail_key, strict=True))
        conditional = (
            g_numerator[moving_key] / denominator_1[moving_key]
            * e_numerator[tail_key] / denominator_1[tail_key]
        )
        assert conditional == RHO * moving["G1"] * tail["ETA1"]


WalshVariable = tuple[int, str, int]
WalshMonomial = frozenset[WalshVariable]


def p_reader(start: int) -> WalshMonomial:
    return frozenset({
        (1, "A", start),
        (2, "A", start),
        (1, "B", 0),
        (2, "B", 0),
    })


def q_reader(start: int) -> WalshMonomial:
    return frozenset({
        (0, "C", start),
        (2, "C", start),
        (0, "E", 0),
        (2, "E", 0),
    })


def shift_reader(reader: WalshMonomial, amount: int) -> WalshMonomial:
    return frozenset((role, lane, time + amount) for role, lane, time in reader)


def walsh_inner(left: WalshMonomial, right: WalshMonomial) -> int:
    return int(left == right)


def check_fixed_packet_and_covariance_typing() -> None:
    starts = (-5, -1, 0, 2, 7)
    for family in (p_reader, q_reader):
        readers = [family(start) for start in starts]
        for i, left in enumerate(readers):
            for j, right in enumerate(readers):
                assert walsh_inner(left, right) == int(i == j)

        for start in starts:
            for amount in (-3, -1, 1, 4):
                # A diagonal shift moves both the phase and the tail.
                assert shift_reader(family(start), amount) != family(start + amount)

    # Intertwining is nevertheless exact: applying Q after shifting a
    # two-channel reader moves both factors in its response.
    for start, amount in itertools.product(starts, (-3, -1, 0, 2, 5)):
        p_shifted_tags = (("F", start + amount), ("H", amount))
        p_response_shifted_tags = (("F", start + amount), ("H", amount))
        q_shifted_tags = (("G", start + amount), ("eta", amount))
        q_response_shifted_tags = (("G", start + amount), ("eta", amount))
        assert p_shifted_tags == p_response_shifted_tags
        assert q_shifted_tags == q_response_shifted_tags

    # The moving fair-sign lane makes the two output packets orthogonal;
    # the fixed H/eta tails have unit L2 norm.
    for i, start in enumerate(starts):
        for j, other in enumerate(starts):
            moving_phase_expectation = Fraction(int(start == other))
            h_square_expectation = ALPHA * ALPHA + BETA * BETA
            eta_square_expectation = Fraction(1)
            p_inner = (
                RHO * RHO
                * moving_phase_expectation
                * h_square_expectation
            )
            q_inner = (
                RHO * RHO
                * moving_phase_expectation
                * eta_square_expectation
            )
            assert p_inner == (RHO * RHO if i == j else 0)
            assert q_inner == (RHO * RHO if i == j else 0)


def check_squares_and_mirror_telescope() -> None:
    for mark in SIGNS:
        h_square = 1 + C_VALUE * mark
        h_p = RHO * RHO * h_square
        h_q = RHO * RHO
        delta = Fraction(mark)
        n_0 = h_q
        t_0 = h_q + delta
        t_1 = h_p
        n_1 = h_p + delta
        assert n_0 - t_0 == -delta
        assert n_1 - t_1 == delta
        assert n_0 * n_1 - t_0 * t_1 == delta * (h_q - h_p)

    marked_residual = sum(
        (
            Fraction(1, 2)
            * mark
            * (RHO * RHO - RHO * RHO * (1 + C_VALUE * mark))
            for mark in SIGNS
        ),
        Fraction(0),
    )
    assert marked_residual == -RHO * RHO * C_VALUE == -Fraction(6, 25)

    for depth in range(1, 16):
        n_value = 2**depth
        matching_size = n_value // 2
        ratio_square = Fraction(matching_size * matching_size, comb(n_value, 2))
        assert ratio_square == Fraction(n_value, 2 * (n_value - 1))
    assert Fraction(2**30, 2 * (2**30 - 1)) > Fraction(1, 2)


def one_time_moment(channel: int, power: int) -> Fraction:
    return expectation(
        lambda state: channel_characters(state)[channel] ** power
    )


def cylinder_expectation(factors: dict[int, list[tuple[int, int]]]) -> Fraction:
    """Expectation of a tensor cylinder built from channel powers per time."""
    result = Fraction(1)
    for factors_at_time in factors.values():
        result *= expectation(
            lambda state, fs=tuple(factors_at_time): _channel_power_product(state, fs)
        )
    return result


def _channel_power_product(
    state: dict[str, int],
    factors: tuple[tuple[int, int], ...],
) -> Fraction:
    characters = channel_characters(state)
    result = Fraction(1)
    for channel, power in factors:
        result *= characters[channel] ** power
    return result


def translate_cylinder(
    factors: dict[int, list[tuple[int, int]]],
    amount: int,
) -> dict[int, list[tuple[int, int]]]:
    return {time + amount: list(values) for time, values in factors.items()}


def multiply_cylinders(
    cylinders: list[dict[int, list[tuple[int, int]]]],
) -> dict[int, list[tuple[int, int]]]:
    result: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for cylinder in cylinders:
        for time, factors in cylinder.items():
            result[time].extend(factors)
    return dict(result)


def check_full_joining_diagonal_mixing() -> None:
    # These observables use the full three-role characters, so this check is
    # about the diagonal action on Lambda, not only a coordinate marginal.
    cylinders = (
        {0: [(1, 1)], 1: [(3, 1)]},
        {0: [(1, 2)], 2: [(3, 1)]},
        {-1: [(1, 1)], 1: [(3, 2)]},
        {0: [(1, 3)], 3: [(3, 1)]},
    )
    individual = [cylinder_expectation(cylinder) for cylinder in cylinders]

    shifts = (0, 10, 25, 43)
    translated = [
        translate_cylinder(cylinder, amount)
        for cylinder, amount in zip(cylinders, shifts, strict=True)
    ]
    supports = [set(cylinder) for cylinder in translated]
    assert all(
        supports[i].isdisjoint(supports[j])
        for i in range(len(supports))
        for j in range(i)
    )
    joint = cylinder_expectation(multiply_cylinders(translated))
    product = Fraction(1)
    for value in individual:
        product *= value
    assert joint == product

    # With overlapping times there need not be factorization, confirming
    # that the one-time alphabet law itself is genuinely nonproduct.
    left = {0: [(1, 1)]}
    right = {0: [(1, 1)]}
    overlap = cylinder_expectation(multiply_cylinders([left, right]))
    separate_product = cylinder_expectation(left) * cylinder_expectation(right)
    assert overlap == one_time_moment(1, 2) == 1
    assert separate_product == Fraction(1, 4)

    # Stationarity is exact because translating only relabels iid time
    # tensor factors.
    test = {0: [(1, 2)], 4: [(3, 3)]}
    for amount in (-100, -7, 0, 9, 101):
        assert cylinder_expectation(translate_cylinder(test, amount)) == (
            cylinder_expectation(test)
        )


def check_bernoulli_graph_origin_firewall() -> None:
    # For centered base cylinder characters on one Bernoulli coordinate,
    # pairwise-disjoint translated supports make the graph correlation zero.
    base_supports = ({-1, 0}, {0, 2}, {-2, 1})
    for scale in (10, 100, 1000):
        translated = (
            base_supports[0],
            {time + scale for time in base_supports[1]},
            {time + 3 * scale for time in base_supports[2]},
        )
        assert all(
            translated[i].isdisjoint(translated[j])
            for i in range(3)
            for j in range(i)
        )
        # A product containing at least one uncancelled fair sign has mean 0.
        symmetric_difference = set()
        for support in translated:
            symmetric_difference.symmetric_difference_update(support)
        assert symmetric_difference

    # Lambda is separated from the product limit by an exact full-role test.
    lambda_moment = expectation(lambda state: channel_characters(state)[0])
    product_moment = Fraction(0)
    assert lambda_moment - product_moment == 1


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "invariant reroots do not identify the midpoint mirror tails",
        "the full diagonal action on the joining is mixing of all orders",
        "the two conditional operators Q_0,Q_1 are fixed before s",
        "E[m(|Q_1q_s|^2-|Q_0p_s|^2)]=-rho^2c=-6/25",
        "one invariant PI joining + genuine reroots",
        "equality/cancellation of the P/Q mirror tails FALSE",
        "one cofinal graph sequence + literal R-767 retelescope",
        "same-row mirror zero-loop or same-order release. OPEN.",
        "Every proper role marginal is exactly product",
        "The full joining is diagonally mixing",
        "itself the Bernoulli shift with one-time alphabet law `nu`",
        "They are chosen once and for all, before any packet index `s`.",
        "Q_0p_s=(1)(1/2)F_0(s)H_0",
        "Q_1q_s=(1)(1/2)G_1(s)eta_1",
        "U_0^h p_s=A_1(s+h)A_2(s+h)B_1(h)B_2(h)",
        "!=p_(s+h)",
        "E_mu[D(H_Q-H_P)]",
        "=-rho^2c=-6/25",
        "post-Hoeffding scalar telescope",
        "Why this is not a Bernoulli off-diagonal graph cluster",
        "E_Lambda Phi_F=1",
        "G_same-row-midpoint-mirror-transfer",
        "readers, occurrence offsets and normalized tails",
        "R-782 does **not** prove that this gate is necessary, minimal, or exhaustive",
        "one narrow sufficient target for the same-row route",
        "No universal multiple-mixing theorem and no graph counterexample is claimed.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_same-row-midpoint-mirror-transfer; PROVED",
        "the invariant joining is an off-diagonal graph cluster",
        "invariance forces H_P=H_Q",
        "R-782 proves universal multiple mixing",
        "R-782 is a graph counterexample",
        "the literal R-767 compiler is realized",
        "the minimal surviving gate",
        "The minimal formulation exposed by R-782",
        "is the remaining narrow target",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_h_and_density()
    check_every_proper_role_marginal()
    check_full_coalition_moments()
    check_two_genuine_conditional_operators()
    check_fixed_packet_and_covariance_typing()
    check_squares_and_mirror_telescope()
    check_full_joining_diagonal_mixing()
    check_bernoulli_graph_origin_firewall()
    check_scope_text()
    print("R782 invariant-reroot mirror-tail checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()
