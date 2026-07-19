#!/usr/bin/env python3
"""Exact finite checks for the R-775 same-order origin audit."""

from __future__ import annotations

from collections import Counter
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r775_same_order_origin_self_transpose_attack.md"

PINNED = {
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    "r764_address_template_spraying_attack.md":
        "529369a0e9487147a02575c3d4ab6b704eabe483b1539488b8f2ca58727fd774",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r771_anchored_root_path_frame_attack.md":
        "d5fd680e52683ad5a37f0465c685e8d0d267d66d544eef6a7783790f2ffb5422",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "r773_ordered_legal_root_fan_attack.md":
        "3eb155d597087cf94f2358e08c6f8e3e1b734afa02302351d2e3dcb619b174cf",
    "r774_two_order_termwise_attack.md":
        "84e95d8d9eae9002e8a60d07115e16cfeb8c0a9e314931bcb739ea470e204c12",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Edge = tuple[int, int]


def canonical_cycle(r: int) -> tuple[Edge, ...]:
    edges: list[Edge] = []
    for p in range(r):
        edges.append((p, p))
        edges.append((p, (p - 1) % r))
    assert len(edges) == len(set(edges)) == 2 * r
    return tuple(edges)


def corner(edge: Edge) -> str:
    """Corner name in R-766 convention, from active P=A and Q=theta."""
    p, q = edge
    a_active = p != 0
    b_active = q != 0
    if a_active and b_active:
        return "10"
    if a_active and not b_active:
        return "00"
    if not a_active and b_active:
        return "11"
    return "01"


COMPLEMENT = {"00": "11", "11": "00", "10": "01", "01": "10"}
SIGMA = {"00": "11", "11": "00", "10": "10", "01": "01"}


def check_corner_count_obstruction() -> None:
    for r in range(3, 13):
        counts = Counter(corner(edge) for edge in canonical_cycle(r))
        assert counts == Counter({"10": 2 * r - 3, "00": 1, "01": 1, "11": 1})
        complemented = Counter({COMPLEMENT[key]: value for key, value in counts.items()})
        assert complemented != counts
        assert counts["10"] - counts["01"] == 2 * r - 4

    r = 5
    counts = Counter(corner(edge) for edge in canonical_cycle(r))
    assert (counts["00"], counts["01"], counts["10"], counts["11"]) == (1, 1, 7, 1)
    comp = Counter(COMPLEMENT[corner(edge)] for edge in canonical_cycle(r))
    assert (comp["00"], comp["01"], comp["10"], comp["11"]) == (1, 7, 1, 1)

    x_star = (1, 0)
    y = (1, 1)
    assert x_star in canonical_cycle(r) and y in canonical_cycle(r)
    assert x_star[0] == y[0]
    assert corner(x_star) == "00"
    assert corner(y) == "10"
    assert COMPLEMENT[corner(x_star)] == "11"
    assert COMPLEMENT[corner(y)] == "01"
    assert SIGMA[corner(x_star)] == "11"
    assert SIGMA[corner(y)] == "10"


def check_general_count_formula() -> None:
    # R-766 formula for any transverse all-two root intersection t=0 or 1.
    for r in range(3, 15):
        for t in (0, 1):
            n01 = t
            n00 = n11 = 2 - t
            n10 = 2 * r - n01 - n00 - n11
            assert n10 == 2 * r - 4 + t
            assert n10 - n01 == 2 * r - 4 > 0


def check_offset_and_inverse_shift_obstruction() -> None:
    L = 1000
    R = 1777
    deltas = {
        edge: (
            L - R if corner(edge) == "00"
            else R - L if corner(edge) == "11"
            else 0
        )
        for edge in canonical_cycle(5)
    }
    assert set(deltas.values()) == {-777, 0, 777}
    assert len(set(deltas.values())) > 1  # not one source gauge

    a = 10
    b = 100
    active_deltas = {
        edge: (edge[0] - edge[1]) * (b - a)
        for edge in canonical_cycle(5)
    }
    for i in range(5):
        assert active_deltas[(i, i)] == 0
    for i in range(1, 5):
        assert active_deltas[(i, i - 1)] == 90
    assert active_deltas[(0, 4)] == -360
    assert len(set(active_deltas.values())) == 3


def bernoulli_character_moment(coordinates: list[int]) -> int:
    """Integral of a product of fair Bernoulli coordinate characters."""
    multiplicity = Counter(coordinates)
    return int(all(value % 2 == 0 for value in multiplicity.values()))


def check_literal_one_insertion_walsh_stress() -> None:
    r = 5
    edges = canonical_cycle(r)
    x_star = (1, 0)
    a0, b0 = 10, 100
    L, R = 1000, 1777
    target = {i: 10000 * i for i in range(r)}

    def tau(edge: Edge, a: int, b: int) -> int:
        p, q = edge
        return p * a + q * b

    # Every noninserted color is chi_(offset[edge]).  The inserted base
    # payload is also one translate of chi_0 and gets the L/R shift.
    offsets = {
        edge: target[edge[1]] - tau(edge, a0, b0)
        for edge in edges if edge != x_star
    }
    inserted_base = target[0] - tau(x_star, a0, b0) - L

    def branch_moment(a: int, b: int, side_shift: int) -> int:
        coordinates: list[int] = []
        for edge in edges:
            if edge == x_star:
                coordinate = inserted_base + side_shift + tau(edge, a, b)
            else:
                coordinate = offsets[edge] + tau(edge, a, b)
            coordinates.append(coordinate)
        return bernoulli_character_moment(coordinates)

    assert branch_moment(a0, b0, L) == 1
    assert branch_moment(a0, b0, R) == 0
    assert branch_moment(b0, a0, L) == 0
    assert branch_moment(b0, a0, R) == 0
    assert branch_moment(a0, b0, L) - branch_moment(a0, b0, R) == 1
    assert branch_moment(b0, a0, L) - branch_moment(b0, a0, R) == 0

    # In each branch/order every P-block payload is a product of two
    # distinct characters, hence it is centered and equals its top part.
    for a, b, side_shift in (
        (a0, b0, L),
        (a0, b0, R),
        (b0, a0, L),
        (b0, a0, R),
    ):
        final: dict[Edge, int] = {}
        for edge in edges:
            if edge == x_star:
                final[edge] = inserted_base + side_shift + tau(edge, a, b)
            else:
                final[edge] = offsets[edge] + tau(edge, a, b)
        for p in range(r):
            assert final[(p, p)] != final[(p, (p - 1) % r)]

    # At the original row every combined occurrence time is distinct;
    # this is a collision-free finite graph configuration.
    original_times = [tau(edge, a0, b0) for edge in edges]
    swapped_times = [tau(edge, b0, a0) for edge in edges]
    assert len(set(original_times)) == 2 * r
    assert len(set(swapped_times)) == 2 * r


def check_orbit_algebra() -> None:
    L = 3 - 2j
    ab_q = L
    ba_q = 0j
    ab_jq = ba_q.conjugate()
    ba_jq = ab_q.conjugate()
    assert ab_jq == 0
    assert ba_jq == L.conjugate()
    for c in (1 + 0j, 2 + 3j, -4 + 1j):
        even = c * ab_q + c.conjugate() * ab_jq
        odd = c * ab_q - c.conjugate() * ab_jq
        assert even == c * L
        assert odd == c * L


def check_internal_chronology() -> None:
    d = 8
    AB = tuple(("a", j) for j in range(1, d + 1)) + tuple(
        ("b", j) for j in range(1, d + 1)
    )
    BA = tuple(("b", j) for j in range(1, d + 1)) + tuple(
        ("a", j) for j in range(1, d + 1)
    )
    for order in (AB, BA):
        pos = {coordinate: index for index, coordinate in enumerate(order)}
        for track in ("a", "b"):
            assert pos[(track, 2)] < pos[(track, 7)]


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "same-order origin repair -- marked self-transpose audit",
        "n_10=2r-4+t",
        "n_10-n_01=2r-4>0",
        "Proposition 2.1 (no generic marked `J` fixed point in the top sector)",
        "The side-offset vector is not a source gauge",
        "The matching reader changes from `P` to `Q`",
        "The inverse-shifted full-arm reader also changes",
        "Finite signed closure still leaves the same component",
        "A literal one-`T` one-insertion Walsh stress",
        "G(10,100)=1-0=1",
        "G(100,10)=0-0=0",
        "The nine ordinary occurrence colors and the distinguished base color",
        "The inserted color `d` is the difference of two centered translates",
        "Every `P`-block payload is centered in each displayed branch/order",
        "G_same-order-origin-transfer",
        "not a counterexample to multiple mixing",
        "No nonproduct graph cluster, counterexample to multiple mixing, or proof of the universal theorem is obtained.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_same-order-origin-transfer -> elimination of the post-reader late-free sector; PROVED",
        "universal multiple-mixing theorem is proved",
        "literal graph origin proves Jq=lambda q",
        "kappa_P=kappa_Q; PROVED",
        "All ten occurrence colors are translates of one fixed centered bounded payload",
        "Every occurrence color is a translate of the one fixed payload `chi_0`",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_corner_count_obstruction()
    check_general_count_formula()
    check_offset_and_inverse_shift_obstruction()
    check_literal_one_insertion_walsh_stress()
    check_orbit_algebra()
    check_internal_chronology()
    check_scope_text()
    print("R-775 same-order origin/self-transpose audit: PASS")


if __name__ == "__main__":
    main()
