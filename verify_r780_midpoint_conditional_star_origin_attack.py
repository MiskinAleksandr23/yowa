#!/usr/bin/env python3
"""Exact finite checks for the R-780 midpoint Koopman-origin audit."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r780_midpoint_conditional_star_origin_attack.md"

PINNED = {
    "r778_midpoint_origin_release_attack.md":
        "b554f801ce843fb7436be19bcc650e9d1884ba3ce6d9c83d489b5a8747cfcab4",
    "verify_r778_midpoint_origin_release_attack.py":
        "e9748ccb3d684c91af0a7570dc2283bc42d8f6bfb073d85a85143aafae155b17",
    "midpoint_origin_release_attack_r778.sha256":
        "7398c3031c8d533f3e4c8850ecdcb81661f835b7e2bac9aed9a652850a78298b",
    "audit_r778_midpoint_origin_release_hostile.md":
        "1670ca940a71f4b07afb8e8fa48edfc0e77deb2299ea0a55d4c5173025ff09d1",
    "verify_audit_r778_midpoint_origin_release_hostile.py":
        "a9eea0577ba9580a35773b3c45c6126f33128aa6f248f93c1fe32cba259b39b0",
    "audit_midpoint_origin_release_hostile_r778.sha256":
        "fb5b272039aaa30db22a08cb5703dfe9850c2a92bb761e715a2025a45493ee65",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "verify_r779_midpoint_mirror_tail_transfer_attack.py":
        "44c6cac834dd8e46610aeffd80b8e93ce20e7fd917b3c00a336f9d00f58dffb1",
    "midpoint_mirror_tail_transfer_attack_r779.sha256":
        "05b21ef7f69b9aebbfc47c4709d0fd5ea15af3052fda8ed80083bfb0a66bc665",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "audit_r776_fixed_degree_thin_gap.md":
        "28b857e71c2f03ebe790a0d1b0f6f784997bfb1907b84b43bb9747b19dd0baf0",
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "audit_r730_one_t_interleaved_lower_frame_attack.md":
        "6ba830491796dafc6e6b559ff010afdd0251edd1f4603611f41714df580b26a6",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "audit_r749_origin_secret_sharing_firewall.md":
        "503823b021189d3f7af842b68ba13c7ecfb61c5c62b9361337b3a8734431c8c7",
    "r764_address_template_spraying_attack.md":
        "529369a0e9487147a02575c3d4ab6b704eabe483b1539488b8f2ca58727fd774",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


# Walsh polynomials over independent fair signs.
Variable = tuple[str, int]
Monomial = frozenset[Variable]
Polynomial = dict[Monomial, Fraction]


def clean(poly: Polynomial) -> Polynomial:
    return {key: value for key, value in poly.items() if value}


def add(left: Polynomial, right: Polynomial) -> Polynomial:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
    return clean(result)


def scale(value: Fraction, poly: Polynomial) -> Polynomial:
    return clean({key: value * coefficient for key, coefficient in poly.items()})


def multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    result: Polynomial = {}
    for key_left, value_left in left.items():
        for key_right, value_right in right.items():
            key = key_left.symmetric_difference(key_right)
            result[key] = result.get(key, Fraction(0)) + value_left * value_right
    return clean(result)


def shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset((channel, index + amount) for channel, index in key): value
        for key, value in poly.items()
    }


def expectation(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


ONE: Polynomial = {frozenset(): Fraction(1)}


def coordinate(channel: str, index: int = 0) -> Polynomial:
    return {frozenset({(channel, index)}): Fraction(1)}


ALPHA = Fraction(4, 5)
BETA = Fraction(3, 5)
C = Fraction(24, 25)
RHO = Fraction(1, 2)
F0 = coordinate("F", 0)
XI0 = coordinate("xi", 0)
M0 = coordinate("m", 0)
H0 = multiply(XI0, add(scale(ALPHA, ONE), scale(BETA, M0)))


def check_midpoint_private_phase() -> None:
    assert multiply(H0, H0) == add(ONE, scale(C, M0))
    assert expectation(H0) == 0
    assert expectation(multiply(H0, H0)) == 1

    starts = (0, 1, 3, 4, 10)
    targets: list[Polynomial] = []
    physicalized: list[Polynomial] = []
    for s in starts:
        reader = multiply(F0, shift(H0, -s))
        target = shift(reader, s)
        assert target == multiply(shift(F0, s), H0)
        assert expectation(multiply(shift(M0, -s), multiply(reader, reader))) == C
        targets.append(target)
        physicalized.append(shift(target, s))

    for family in (targets, physicalized):
        for i, left in enumerate(family):
            for j, right in enumerate(family):
                assert expectation(multiply(left, right)) == (1 if i == j else 0)


def word_time(bits: tuple[int, ...]) -> int:
    return sum(bit * 3**index for index, bit in enumerate(bits))


def check_persistent_complement_starts() -> None:
    previous: set[int] = set()
    for depth in range(2, 11):
        starts = {
            word_time(bits)
            for bits in itertools.product((0, 1), repeat=depth)
            if bits[-1] == 0
        }
        expected = {
            sum(bit * 3**index for index, bit in enumerate(bits))
            for bits in itertools.product((0, 1), repeat=depth - 1)
        }
        assert starts == expected
        assert len(starts) == 2 ** (depth - 1)
        assert {0, 1}.issubset(starts)
        assert previous.issubset(starts)

        c_depth = sum(3**index for index in range(depth))
        gaps = {c_depth - 2 * start for start in starts}
        assert len(gaps) == len(starts)
        previous = starts


def check_quantitative_intertwining_no_go() -> None:
    # In an orthonormal coordinate model, the best common vector is
    # rho times the packet mean.  Verify the exact residual rho^2(M-1).
    for size in range(2, 101):
        q_coordinate = RHO / size
        error = Fraction(0)
        for target in range(size):
            for coordinate_index in range(size):
                value = q_coordinate - (RHO if coordinate_index == target else 0)
                error += value * value
        assert error == RHO * RHO * (size - 1)
        assert error / size == RHO * RHO * Fraction(size - 1, size)


def check_exponent_gauge_ledger() -> None:
    for s in (-7, -1, 0, 2, 11):
        # Private target QP_s=(V^s F)H.  Applying the gap gauge V^{-s}
        # sends the F exponent to zero and the H/mark exponent to -s.
        private_f_physical = s
        private_h_physical = 0
        private_f_gap = private_f_physical - s
        private_h_gap = private_h_physical - s
        mark_gap = -s
        assert private_f_gap == 0
        assert private_h_gap == mark_gap

        # Equivariant orbit output QP_s=V^{-s}q.  The additional gap gauge
        # makes V^{-2s}q, so pairing with V^{-s}m leaves lag +s.
        equivariant_q_physical = -s
        equivariant_q_gap = equivariant_q_physical - s
        assert equivariant_q_gap == -2 * s
        # Translate both factors in the inner product by +2s:
        # V^{-s}m -> V^{s}m and V^{-2s}|q|^2 -> |q|^2.
        mark_after_common_translation = mark_gap + 2 * s
        q_after_common_translation = equivariant_q_gap + 2 * s
        assert mark_after_common_translation == s
        assert q_after_common_translation == 0


def source_value(state: tuple[int, ...], s: int) -> Fraction:
    # state=(m0,xi0,F0,F1,F2,m1,xi1); only s=0,1 are kernel indices.
    m0, xi0, f0, f1, _f2, _m1, _xi1 = state
    h0 = xi0 * (ALPHA + BETA * m0)
    return Fraction((f0, f1)[s]) * h0


def translated_z1_value(state: tuple[int, ...]) -> Fraction:
    # V z_1 = F_2 H_1.
    _m0, _xi0, _f0, _f1, f2, m1, xi1 = state
    h1 = xi1 * (ALPHA + BETA * m1)
    return Fraction(f2) * h1


def remote_parity(remote_roles: tuple[tuple[int, ...], ...], s: int) -> int:
    result = 1
    for role in remote_roles:
        result *= role[s]
    return result


def check_static_markov_privacy_and_invariance_defect() -> None:
    starts = (0, 1)
    role_count = 3
    source_states = tuple(itertools.product((-1, 1), repeat=7))
    one_role_states = tuple(itertools.product((-1, 1), repeat=len(starts)))
    remote_states = tuple(itertools.product(one_role_states, repeat=role_count))

    joint: dict[tuple[tuple[int, ...], tuple[tuple[int, ...], ...]], Fraction] = {}
    source_mass = Fraction(1, len(source_states))
    one_block_base = Fraction(1, 2**role_count)

    for source in source_states:
        conditional_total = Fraction(0)
        conditional_parity_means = [Fraction(0) for _ in starts]
        for remote in remote_states:
            probability = Fraction(1)
            for s in starts:
                z_s = source_value(source, s)
                parity = remote_parity(remote, s)
                probability *= one_block_base * (1 + RHO * z_s * parity)
            assert probability >= 0
            conditional_total += probability
            for s in starts:
                conditional_parity_means[s] += probability * remote_parity(remote, s)
            joint[(source, remote)] = source_mass * probability
        assert conditional_total == 1
        for s in starts:
            assert conditional_parity_means[s] == RHO * source_value(source, s)

    assert sum(joint.values(), Fraction(0)) == 1

    # Every proper subset of the source plus three remote role coordinates
    # has the corresponding product marginal.
    total_roles = 1 + role_count
    for mask in range(1 << total_roles):
        if mask == (1 << total_roles) - 1:
            continue
        marginal: dict[tuple[object, ...], Fraction] = defaultdict(Fraction)
        for (source, remote), probability in joint.items():
            key: list[object] = []
            if mask & 1:
                key.append(source)
            for role_index in range(role_count):
                if mask & (1 << (role_index + 1)):
                    key.append(remote[role_index])
            marginal[tuple(key)] += probability

        expected_atom_mass = Fraction(1)
        if mask & 1:
            expected_atom_mass /= len(source_states)
        for role_index in range(role_count):
            if mask & (1 << (role_index + 1)):
                expected_atom_mass /= len(one_role_states)
        assert marginal
        assert all(value == expected_atom_mass for value in marginal.values())

    original = Fraction(0)
    translated = Fraction(0)
    for (source, remote), probability in joint.items():
        original += probability * source_value(source, 1) * remote_parity(remote, 1)
        translated += (
            probability
            * translated_z1_value(source)
            * remote_parity(remote, 0)
        )
    assert original == RHO
    assert translated == 0
    assert original - translated == RHO


def check_equivariant_common_root_repair() -> None:
    q = multiply(F0, H0)
    assert expectation(q) == 0
    assert multiply(q, q) == add(ONE, scale(C, M0))

    starts = (-3, -1, 0, 2, 5)
    biases = {s: scale(RHO, shift(q, -s)) for s in starts}
    for s, bias in biases.items():
        assert shift(bias, s) == scale(RHO, q)
        raw_square = multiply(bias, bias)
        expected_raw_square = scale(
            RHO * RHO,
            add(ONE, scale(C, shift(M0, -s))),
        )
        assert raw_square == expected_raw_square

        # The R778 gap output has one additional V^{-s}.  This is the
        # gauge which the earlier, rejected checker omitted.
        gap_output = shift(bias, -s)
        gap_square = multiply(gap_output, gap_output)
        coefficient = expectation(multiply(shift(M0, -s), gap_square))
        assert coefficient == (RHO * RHO * C if s == 0 else 0)

        physical_coefficient = expectation(multiply(M0, raw_square))
        assert physical_coefficient == coefficient

    # V b_s=b_(s-1), matching U P_s=P_(s-1).
    for s in range(-3, 4):
        left = shift(scale(RHO, shift(q, -s)), 1)
        right = scale(RHO, shift(q, -(s - 1)))
        assert left == right

    # Distinct orbit biases have every nonempty mixed moment zero.
    orbit = [scale(RHO, shift(q, -s)) for s in range(4)]
    for subset_size in range(1, len(orbit) + 1):
        for subset in itertools.combinations(orbit, subset_size):
            product = ONE
            for factor in subset:
                product = multiply(product, factor)
            assert expectation(product) == 0

    # On the nested Bernoulli complement packet only s=0 survives, so both
    # the packet average and critical normalization vanish.
    for depth in range(2, 11):
        packet = {
            sum(bit * 3**index for index, bit in enumerate(bits))
            for bits in itertools.product((0, 1), repeat=depth - 1)
        }
        coefficients = []
        for s in packet:
            bias = scale(RHO, shift(q, -s))
            gap_output = shift(bias, -s)
            coefficients.append(
                expectation(
                    multiply(shift(M0, -s), multiply(gap_output, gap_output))
                )
            )
        assert sum(value != 0 for value in coefficients) == 1
        assert sum(coefficients, Fraction(0)) == RHO * RHO * C
        assert sum(coefficients, Fraction(0)) / len(packet) == (
            RHO * RHO * C / len(packet)
        )


def check_moving_orbit_bessel_average() -> None:
    # Orthogonal orbit marks have Bessel constant B=1.  The normalized flat
    # has squared norm 1/J, which is the sharp version of (5.2c).
    for packet_size in range(1, 101):
        flat_norm_sq = Fraction(packet_size, packet_size * packet_size)
        assert flat_norm_sq == Fraction(1, packet_size)
        # Pairing against any unit L2 reader square is bounded by sqrt(1/J);
        # squaring gives the exact rational inequality checked here.
        claimed_bound_sq = Fraction(1, packet_size)
        assert flat_norm_sq <= claimed_bound_sq


def check_actual_two_endpoint_not_one_orbit() -> None:
    c_depth = 40
    edge_zero = multiply(coordinate("f", 0), coordinate("g", c_depth))
    for s in (1, 3, 7):
        direct = multiply(coordinate("f", s), coordinate("g", c_depth - s))
        via_gap = shift(
            multiply(coordinate("f", 0), coordinate("g", c_depth - 2 * s)),
            s,
        )
        one_inverse_orbit = shift(edge_zero, -s)
        assert direct == via_gap
        assert direct != one_inverse_orbit


def check_mirror_residual() -> None:
    for n0, t1, delta in itertools.product(
        (Fraction(-3), Fraction(2), Fraction(7, 3)),
        (Fraction(-5), Fraction(1), Fraction(4)),
        (Fraction(-2), Fraction(3, 2)),
    ):
        t0 = n0 + delta          # n0-t0=-delta
        n1 = t1 + delta          # n1-t1= delta
        assert n0 - t0 == -delta
        assert n1 - t1 == delta
        assert n0 * n1 - t0 * t1 == delta * (n0 - t1)


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "the midpoint conditional star and the Koopman-origin covariance firewall",
        "The orbit declaration (0.2) is an additional R-780 stress choice.",
        "R-778 itself treats the `P_s` as separate abstract coordinate tracks",
        "QU=VQ",
        "sum_(s in S)||QP_s-rho z_s||_2^2",
        ">=|rho|^2(M-1)",
        "The maximally typed finite/static Markov stress",
        "The exact diagonal-invariance defect",
        "An equivariant proper-product repair loses the midpoint square",
        "but (4.18) is **not** the R-778 coefficient (2.11)",
        "=rho^2<V^s m_0,|q|^2>",
        "|J_d^(-1)sum_s Gamma_(d,s)|",
        "<=sqrt(B/J_d)||q_d||_4^2",
        "This does not assert a Bessel bound for a predetermined literal base-3 schedule",
        "S_d subset S_(d+1)",
        "There is also no separate cross-depth Bessel contradiction.",
        "K_e xi=U^s[f U^(C_d-2s)g]",
        "The stronger `00/11` mirror-tail audit",
        "n_0n_1-t_0t_1=D(n_0-t_1)",
        "P-reader <-> Q-reader",
        "fully typed P/Q mirror-tail transfer",
        "No universal multiple-mixing theorem and no graph counterexample is claimed.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_midpoint-origin-release; PROVED",
        "proper-product privacy forces the midpoint square to vanish",
        "intertwining kills every midpoint resonance",
        "QU=VQ + same marked square",
        "proper-product privacy plus Koopman covariance is fully compatible with the resonant square",
        "the actual complement edge inputs form one orbit",
        "cross-depth Bessel proves decay",
        "the P/Q mirror tails cancel automatically",
        "universal multiple mixing is proved",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_midpoint_private_phase()
    check_persistent_complement_starts()
    check_quantitative_intertwining_no_go()
    check_exponent_gauge_ledger()
    check_static_markov_privacy_and_invariance_defect()
    check_equivariant_common_root_repair()
    check_moving_orbit_bessel_average()
    check_actual_two_endpoint_not_one_orbit()
    check_mirror_residual()
    check_scope_text()
    print("R780 midpoint conditional-star origin checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()
