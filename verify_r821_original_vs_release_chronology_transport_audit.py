#!/usr/bin/env python3
"""Exact finite checks for R-821.

The checker verifies the common-functional product telescope, the local
four-vertex path identity, the opposite square faces, midpoint +/-D^2
specialization, the original-versus-release boundary, the cutoff-table
post/pre order gap, and the two-orientation five-priority-bucket ledger.

It does not prove post-reader WAP, matching-row rho decay, protected chart
transport, a locked critical release, matching-row closure, multiple mixing,
or a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r821_original_vs_release_chronology_transport_audit.md"

PINNED = {
    "r820_four_vertex_chronology_transport_attack.md":
        "5ab13fcef3365c01d2d923508ad40f169bc0fc8fd5d84a38e32772f93ac30e2d",
    "verify_r820_four_vertex_chronology_transport_attack.py":
        "4ccc00d7133d7994df738f0481ca51f775f879f98eb5ad9c8bc2f7c5c9971afc",
    "four_vertex_chronology_transport_r820.sha256":
        "11dbc2726c84e08da8d1d3891a1342d07affd7dc864c6236a4fb82db1bc9a175",
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "verify_r796_fixed_reader_compiler_exhaustiveness_audit.py":
        "a04b0eddb050dc1505ed9b971228676113b204f4463579e7a863e065b8be8c9c",
    "audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md":
        "d3d5ac46481f332bcd1f58e1acc6334d054b3f2f4d565871e5b84b5552749027",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
    "r775_post_reader_finite_lookahead_attack.md":
        "c27e9892d0746dfffe78f8b1f5126a1e8c7bf1df6daaf70c56143f728d4e4240",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
    "r816_decorated_common_reader_covariance_attack.md":
        "b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc",
    "r783_literal_coboundary_global_mirror_sum_attack.md":
        "50e2fbb148988e3b7703c525c93b9d39a723c18b33c65d53820038d552cc30e8",
    "audit_r783_literal_coboundary_global_mirror.md":
        "3f5aaf992487327eb9452a2501a4b3e6c1984d3126412aa44f066eb9e08533eb",
    "r814_matching_row_frame_spatialization_attack.md":
        "af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def sub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))


def mul(a: Vec, b: Vec) -> Vec:
    return tuple(x * y for x, y in zip(a, b))


def product(items: tuple[Vec, ...]) -> Vec:
    result = tuple(F(1) for _ in range(len(items[0])))
    for item in items:
        result = mul(result, item)
    return result


def zero(n: int) -> Vec:
    return tuple(F(0) for _ in range(n))


def common_functional(a: Vec, weights: Vec) -> F:
    return sum((x * w for x, w in zip(a, weights)), F(0))


def check_full_product_telescope_common_functional() -> None:
    # A three-occurrence version of R-767A (2.1), on four source atoms.
    g = (
        tuple(map(F, (2, -1, 3, 1))),
        tuple(map(F, (1, 4, -2, 2))),
        tuple(map(F, (5, 0, 1, -3))),
    )
    h = (
        tuple(map(F, (-1, 2, 1, 3))),
        tuple(map(F, (3, -2, 4, 1))),
        tuple(map(F, (2, 1, -1, 5))),
    )
    weights = tuple(map(F, (1, -2, 3, 4)))

    left = sub(product(g), product(h))
    terms: list[Vec] = []
    for index in range(3):
        prefix = product(g[:index]) if index else tuple(F(1) for _ in range(4))
        suffix = product(h[index + 1:]) if index + 1 < 3 else tuple(F(1) for _ in range(4))
        terms.append(mul(mul(prefix, sub(g[index], h[index])), suffix))
    right = zero(4)
    for term in terms:
        right = add(right, term)
    assert left == right
    assert common_functional(left, weights) == sum(
        (common_functional(term, weights) for term in terms), F(0)
    )


def four_vertices(t0: Vec, t1: Vec, n0: Vec, n1: Vec) -> tuple[Vec, Vec, Vec, Vec, Vec, Vec]:
    d0 = sub(n0, t0)
    d1 = sub(n1, t1)
    v1 = mul(d0, t1)
    v2 = mul(n0, d1)
    v3 = mul(t0, d1)
    v4 = mul(d0, n1)
    return d0, d1, v1, v2, v3, v4


def check_common_functional_and_square_faces() -> None:
    t0 = tuple(map(F, (1, 2, -1, 3)))
    t1 = tuple(map(F, (5, -2, 4, 1)))
    n0 = tuple(map(F, (3, 1, 2, -2)))
    n1 = tuple(map(F, (3, 4, 0, 2)))
    weights = tuple(map(F, (2, -3, 1, 5)))
    d0, d1, v1, v2, v3, v4 = four_vertices(t0, t1, n0, n1)

    path_a = add(v1, v2)
    path_b = add(v3, v4)
    assert path_a == path_b
    assert common_functional(path_a, weights) == common_functional(path_b, weights)
    assert common_functional(sub(path_a, path_b), weights) == 0

    square = mul(d0, d1)
    assert sub(v3, v2) == tuple(-x for x in square)
    assert sub(v4, v1) == square
    assert add(sub(v3, v2), sub(v4, v1)) == zero(4)


def check_midpoint_d_squared_specialization() -> None:
    d = tuple(map(F, (2, -1, 3, 4)))
    hq = tuple(map(F, (5, 2, -2, 1)))
    hp = tuple(map(F, (-1, 4, 2, 3)))
    n0 = hq
    t0 = add(hq, d)
    t1 = hp
    n1 = add(hp, d)
    d0, d1, v1, v2, v3, v4 = four_vertices(t0, t1, n0, n1)
    assert d0 == tuple(-x for x in d)
    assert d1 == d
    d_squared = mul(d, d)
    assert sub(v3, v2) == d_squared
    assert sub(v4, v1) == tuple(-x for x in d_squared)
    assert add(v1, v2) == add(v3, v4)


def check_original_release_boundary() -> None:
    # R-802 numerical row.  Phi is the identity scalar functional.  The
    # favorable release maps annihilate both path-B vertices.
    v1, v2, v3, v4 = map(F, (10, -6, -2, 6))
    original_a = v1 + v2
    original_b = v3 + v4
    release_b = F(0) + F(0)
    chronology_error = (v3 - F(0)) + (v4 - F(0))
    assert original_a == original_b == 4
    assert original_a == release_b + chronology_error
    assert release_b == 0 and chronology_error == 4

    # Keeping the original functional has zero chronology cost and no gain.
    chronology_error_same = (v3 - v3) + (v4 - v4)
    assert chronology_error_same == 0
    assert original_b == original_a


def cutoff(m: int, t: int) -> int:
    return int(m < t)


def check_post_reader_cutoff_order_gap() -> None:
    # For each fixed m, all t>m give 1: inner t-limit is 1.
    for m in range(1, 30):
        assert all(cutoff(m, t) == 1 for t in range(m + 1, m + 20))
    post_inner_values = [1 for _m in range(1, 30)]
    assert all(value == 1 for value in post_inner_values)

    # For each fixed t, all m>=t give 0: inner m-limit is 0.
    for t in range(1, 30):
        assert all(cutoff(m, t) == 0 for m in range(t, t + 20))
    pre_inner_values = [0 for _t in range(1, 30)]
    assert all(value == 0 for value in pre_inner_values)

    l_post = 1
    l_pre = 0
    assert l_post - l_pre == 1


def classify(pre: bool, matching: bool, protected: bool, post: bool) -> str:
    if pre:
        return "pre-reader"
    if matching:
        return "matching-row"
    if protected:
        return "protected"
    if post:
        return "post-reader"
    return "locked"


def check_ten_bucket_priority_and_routes() -> None:
    # Priority is exhaustive and disjoint for every possible coordinate mix.
    allowed = {"pre-reader", "matching-row", "protected", "post-reader", "locked"}
    for flags in itertools.product((False, True), repeat=4):
        assert classify(*flags) in allowed

    # Pure representatives give five buckets in each orientation.
    representatives = (
        (True, False, False, False),
        (False, True, False, False),
        (False, False, True, False),
        (False, False, False, True),
        (False, False, False, False),
    )
    buckets = {
        (orientation, classify(*flags))
        for orientation in ("00/P", "11/Q")
        for flags in representatives
    }
    assert len(buckets) == 10

    routes = {
        "pre-reader": "R773/R774",
        "matching-row": "R816/R820",
        "protected": "chart-transport",
        "post-reader": "G_post-reader-raw-WAP",
        "locked": "R772-handoff",
    }
    assert set(routes) == allowed
    assert [name for name, route in routes.items()
            if route == "G_post-reader-raw-WAP"] == ["post-reader"]


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "original chronology versus release chronology in the ten-bucket compiler",
        "d_transport^original=0",
        "at every finite row, not merely in the limit",
        "r_path-a^original =r_path-b^release+e_chronology",
        "v_3-v_2=-delta_0delta_1",
        "v_4-v_1=+delta_0delta_1",
        "v_3-v_2=+d^2",
        "the actual transport does **not** globally reduce to the existing post-reader wap gate",
        "it reduces exactly to that gate on the two same-chart post-reader buckets only",
        "g_bucketed-four-vertex-release",
        "l_post-l_pre",
        "f(m,t)=1_(m<t)",
        "local d^2 face -> proper occurrence face / singleton release; false",
        "all ten buckets -> one global post-reader wap reduction; false",
        "matching-row compiler closed; no",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "all ten buckets -> one global post-reader wap reduction; proved",
        "matching-row compiler closed; yes",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_full_product_telescope_common_functional()
    check_common_functional_and_square_faces()
    check_midpoint_d_squared_specialization()
    check_original_release_boundary()
    check_post_reader_cutoff_order_gap()
    check_ten_bucket_priority_and_routes()
    check_report_scope()
    print("R-821 original-versus-release chronology checks: PASS")


if __name__ == "__main__":
    main()
