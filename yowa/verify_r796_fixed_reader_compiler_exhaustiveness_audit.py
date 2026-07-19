#!/usr/bin/env python3
"""Exact finite/type checks for R-796.

The checker pins the frozen telescope/reader inputs, verifies the R-766
corner involution and offsets, enumerates the canonical transverse-cycle
corner counts, checks that the frozen reader universe is exactly the two
oriented sectors 00/P and 11/Q, and enumerates their five R-774 chronology
classes.  It also audits the deliberately conditional reach of R-788 and
the distinct packet-replacement flag.

It does not prove the R-788 analytic gate, a same-row mirror transfer, the
packet-replacement bridge, compiler exhaustiveness, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r796_fixed_reader_compiler_exhaustiveness_audit.md"

PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
    "r774_thin_gap_joint_energy_attack.md":
        "b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "r781_antidiagonal_midpoint_graph_release_attack.md":
        "194998d005e6a6615b29899a4e8d67e5dab722ac490fb47c952ea7f4ebb4ba47",
    "r782_invariant_reroot_mirror_tail_attack.md":
        "834257dd177e3038f06a60704af4b9e3b59f1111d9ed78ff181a09639fb4c9a2",
    "r783_literal_coboundary_global_mirror_sum_attack.md":
        "50e2fbb148988e3b7703c525c93b9d39a723c18b33c65d53820038d552cc30e8",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "audit_r788_strict_cofinal_two_leaf_product_gate_hostile.md":
        "1dd52ece18c1d2d0af0d407d3f7c88683eef337489a0de79072cc46888e6bf0f",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "audit_r793_packet_replacement_bridge_hostile.md":
        "c4b568d0b9d1b1b339143be70ec846cba078bb586c2ab5341bf08b557b535b81",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Corner = tuple[str, int, int]


def transpose_corner(corner: Corner) -> Corner:
    kind, i, k = corner
    if kind == "10":
        return ("10", k, i)
    if kind == "01":
        return ("01", i, k)
    if kind == "00":
        return ("11", k, i)
    if kind == "11":
        return ("00", k, i)
    raise AssertionError(kind)


def offset(corner: Corner, left: dict[int, int], right: dict[int, int]) -> int:
    kind, i, k = corner
    if kind == "00":
        return left[i] - right[i]
    if kind == "11":
        return right[k] - left[k]
    return 0


def time_value(
    corner: Corner,
    a: int,
    b: int,
    left: dict[int, int],
    right: dict[int, int],
) -> int:
    kind, i, k = corner
    epsilon, eta = (int(kind[0]), int(kind[1]))
    # A concrete polynomial role family is enough to check the literal
    # integer identity; left/right are the already evaluated frozen rows.
    p_i_b = i * b + i * i
    p_k_a = k * a + k * k
    return (
        (1 - epsilon) * left[i]
        + epsilon * p_i_b
        + (1 - eta) * p_k_a
        + eta * right[k]
    )


def check_corner_involution_and_offsets() -> None:
    left = {i: i * 37 + i * i for i in range(1, 7)}
    right = {i: i * 53 + i * i for i in range(1, 7)}
    for kind, i, k in product(("00", "01", "10", "11"), range(1, 7), range(1, 7)):
        corner = (kind, i, k)
        mate = transpose_corner(corner)
        assert transpose_corner(mate) == corner
        assert offset(mate, left, right) == -offset(corner, left, right)
        for a, b in ((11, 29), (-17, 41), (101, -13)):
            lhs = time_value(corner, b, a, left, right)
            rhs = time_value(mate, a, b, left, right) + offset(corner, left, right)
            assert lhs == rhs, (corner, a, b, lhs, rhs)
    assert transpose_corner(("00", 2, 5))[0] == "11"
    assert transpose_corner(("11", 2, 5))[0] == "00"
    assert transpose_corner(("10", 2, 5))[0] == "10"
    assert transpose_corner(("01", 2, 5))[0] == "01"


def classify_edge(p_index: int, q_index: int) -> str:
    p_root = p_index == 0
    q_root = q_index == 0
    if p_root and q_root:
        return "01"
    if p_root and not q_root:
        return "11"
    if not p_root and q_root:
        return "00"
    return "10"


def canonical_cycle(r: int) -> tuple[tuple[int, int], ...]:
    edges: list[tuple[int, int]] = []
    for i in range(r):
        edges.append((i, i))
        edges.append((i, (i - 1) % r))
    return tuple(edges)


def check_cycle_counts() -> None:
    for r in range(3, 31):
        edges = canonical_cycle(r)
        assert len(edges) == 2 * r
        assert len(set(edges)) == 2 * r
        p_degrees = {i: 0 for i in range(r)}
        q_degrees = {i: 0 for i in range(r)}
        counts = {kind: 0 for kind in ("00", "01", "10", "11")}
        for p_index, q_index in edges:
            p_degrees[p_index] += 1
            q_degrees[q_index] += 1
            counts[classify_edge(p_index, q_index)] += 1
        assert set(p_degrees.values()) == {2}
        assert set(q_degrees.values()) == {2}
        assert counts == {"00": 1, "01": 1, "10": 2 * r - 3, "11": 1}


def check_reader_sector_universe() -> None:
    defect_corners = {kind for kind in ("00", "01", "10", "11") if kind in ("00", "11")}
    assert defect_corners == {"00", "11"}
    typed_reader = {
        "00": ("P", "Q"),  # matching reader, normalized opposite tail
        "11": ("Q", "P"),
    }
    oriented = {(corner, *typed_reader[corner]) for corner in defect_corners}
    assert oriented == {("00", "P", "Q"), ("11", "Q", "P")}
    assert ("00", "Q", "P") not in oriented
    assert ("11", "P", "Q") not in oriented
    unordered_orbits = {frozenset({("00", "P"), ("11", "Q")})}
    assert len(unordered_orbits) == 1


CHRONOLOGY = (
    "pre_reader",
    "matching_row",
    "protected_chart_changing",
    "post_reader",
    "no_free_locked",
)


def check_ten_sector_ledger() -> None:
    orientations = ("00/P", "11/Q")
    sectors = tuple(product(orientations, CHRONOLOGY))
    assert len(sectors) == 10
    assert len(set(sectors)) == 10
    closed = {sector for sector in sectors if sector[1] == "pre_reader"}
    outside_r788_open = {
        sector
        for sector in sectors
        if sector[1] in ("matching_row", "protected_chart_changing", "post_reader")
    }
    terminal = {sector for sector in sectors if sector[1] == "no_free_locked"}
    assert (len(closed), len(outside_r788_open), len(terminal)) == (2, 6, 2)
    assert closed | outside_r788_open | terminal == set(sectors)
    assert not (closed & outside_r788_open or closed & terminal or outside_r788_open & terminal)


def check_locked_handoff_refinement() -> None:
    locked_outcomes = {
        "licensed_cartesian_flat_null",
        "root_lock_many_root_release",
        "protected_critical_trichotomy",
    }
    critical_children = {
        "critical_atomic_matching",
        "other_protected_release",
    }
    heavy_thin_domain = {"critical_atomic_matching"}
    assert len(locked_outcomes) == 3
    assert heavy_thin_domain < critical_children
    assert "licensed_cartesian_flat_null" not in heavy_thin_domain
    assert "root_lock_many_root_release" not in heavy_thin_domain
    terminal_complement_parent = "critical_atomic_matching"
    assert terminal_complement_parent in heavy_thin_domain


def check_typed_gate_is_sufficient_not_minimal() -> None:
    # Fixed finite block decay plus a uniformly negligible remainder gives
    # aggregate decay in the prescribed order.
    for approximation in (2, 10, 100):
        remainder = Fraction(1, approximation)
        for depth in (10**3, 10**4):
            finite_blocks = approximation * Fraction(1, depth)
            scalar = finite_blocks + remainder
            assert abs(scalar - remainder) == abs(finite_blocks)

    # A typed assignment of each raw term is stronger than abstract
    # aggregate scalar approximability: cancellation may occur first.
    raw_terms = (Fraction(1), Fraction(-1))
    assert sum(raw_terms, Fraction(0)) == 0
    assigned_terms = 0
    assert assigned_terms < len(raw_terms)


def r788_absorbs(
    *, completed: bool, inherited_packet: bool, separately_typed: bool, coupled_residual: bool
) -> bool:
    return completed and inherited_packet and separately_typed and not coupled_residual


def check_r788_scope_table() -> None:
    assert r788_absorbs(
        completed=True, inherited_packet=True, separately_typed=True, coupled_residual=False
    )
    # The same predicate applies independently to P and Q; no equality test
    # between their readers appears.
    for chart in ("P", "Q"):
        assert chart in ("P", "Q")
        assert r788_absorbs(
            completed=True,
            inherited_packet=True,
            separately_typed=True,
            coupled_residual=False,
        )
    assert not r788_absorbs(
        completed=False, inherited_packet=True, separately_typed=True, coupled_residual=False
    )
    assert not r788_absorbs(
        completed=True, inherited_packet=True, separately_typed=False, coupled_residual=True
    )
    assert not r788_absorbs(
        completed=True, inherited_packet=False, separately_typed=True, coupled_residual=False
    )

    # Finite linearity: independent fixed-reader blocks can be combined
    # without identifying their readers.
    for depth in range(1, 200):
        b_p = Fraction(1, depth)
        b_q = Fraction((-1) ** depth, depth * depth)
        combined = 7 * b_p - 11 * b_q
        assert abs(combined) <= Fraction(18, depth)


def make_superincreasing(depth: int) -> tuple[int, ...]:
    spacers: list[int] = []
    for index in range(depth):
        candidate = 4 * sum(spacers) + 1 + (index % 2)
        if candidate <= 4 * sum(spacers):
            candidate += 2
        spacers.append(candidate)
    return tuple(spacers)


def subset_sums(spacers: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(
        sum(bit * spacer for bit, spacer in zip(bits, spacers))
        for bits in product((0, 1), repeat=len(spacers))
    )


def check_packet_flag_is_independent() -> None:
    inherited = tuple(3**j for j in range(7))
    adaptive = make_superincreasing(7)
    for spacers in (inherited, adaptive):
        words = subset_sums(spacers)
        assert len(words) == 2 ** len(spacers)
        assert len(set(words)) == len(words)
        total = sum(spacers)
        complements = {total - x for x in words}
        assert complements == set(words)
    assert inherited != adaptive
    # Same formal cardinality and complement involution do not identify the
    # physical gap tables, hence cannot certify persistence metadata.
    inherited_gaps = {sum(inherited) - 2 * x for x in subset_sums(inherited[:-1])}
    adaptive_gaps = {sum(adaptive) - 2 * x for x in subset_sums(adaptive[:-1])}
    assert len(inherited_gaps) == len(adaptive_gaps) == 2 ** 6
    assert inherited_gaps != adaptive_gaps


def check_report_scope() -> None:
    text = REPORT.read_text()
    lower = " ".join(text.lower().split())
    required = (
        "{00/p, 11/q}",
        "2*5=10",
        "the formal labels `00/q` and `11/p` are not additional frozen sectors",
        "fixed finite linear combination",
        "without assuming `p=q`",
        "r-789 exhausts proper",
        "a term has entered",
        "g_fixed-reader-compiler-exhaustion",
        "persistence-preserving packet",
        "same-row mirror transfer",
        "broader r-772 locked-address analysis",
        "critical atomic matching subbranch",
        "heavy/thin is therefore licensed only",
        "not proved to be an absolutely weakest sufficient premise",
        "stronger than bare aggregate scalar approximability",
        "the analytic r-788/r-789 full-top square gate is also open",
        "no universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in lower, phrase
    forbidden = (
        "g_fixed-reader-compiler-exhaustion;                          proved",
        "g_same-sequence-cantor-top-square-factorization (r-788/r-789); proved",
        "r-788 proves the universal",
        "the universal multiple-mixing theorem is proved",
        "p=q is assumed",
        "locked class -> heavy/thin matching reduction; proved reduction",
    )
    for phrase in forbidden:
        assert phrase not in lower, phrase


def main() -> None:
    check_pins()
    check_corner_involution_and_offsets()
    check_cycle_counts()
    check_reader_sector_universe()
    check_ten_sector_ledger()
    check_locked_handoff_refinement()
    check_typed_gate_is_sufficient_not_minimal()
    check_r788_scope_table()
    check_packet_flag_is_independent()
    check_report_scope()
    print("R796 EXACT/TYPE CHECKS: PASS")
    print("unordered side mirror-reader orbits: 1 ({00/P,11/Q})")
    print("oriented chronology sectors: 10 = 2 x 5")
    print("pre-reader closed / outside-R788 open / locked-analysis buckets: 2 / 6 / 2")
    print("heavy/thin domain: critical atomic matching child only")
    print("R788 absorption: conditional on exact completed fixed-reader representation")
    print("same-row mirror transfer: OPEN")
    print("persistence-preserving packet replacement: OPEN")
    print("R788/R789 full-top analytic gate: OPEN")
    print("typed exhaustion gate: SUFFICIENT, NOT PROVED ABSOLUTELY MINIMAL")
    print("compiler exhaustiveness and multiple mixing: NOT CERTIFIED")


if __name__ == "__main__":
    main()
