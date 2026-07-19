#!/usr/bin/env python3
"""Checks for R-761 stagewise DER simplification and its scope firewalls."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r761_stagewise_der_simplification.md"
FROZEN = {
    "r751_direct_scalar_afs_attack_memo.md":
        "f3480af8226b142748aeac8c422cbb1f1259722ac3e937845e3fbc083e27da81",
    "r753_direct_endpoint_energy_dispersion_memo.md":
        "1e0f28b32e26f66325629efc4d062fa32283dd85884ce6d5a6ac4440d6ec86e5",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "r755_fixed_depth_endpoint_fusion_firewall.md":
        "261916486cdb2b765941b22a87bee37ea56031c5244ef0f57bb168b2387261ea",
    "r758_direct_der.md":
        "3fc94e55d2be0dfacf32aff94bd2bc95f638997e4cdbf2eba55a1acf2959460e",
    "r760_actual_joint_tag_response_triangular.md":
        "207eb2abdd7b95af166f751e25fffcb8ad3bdaf9e5313c755495567c23d14452",
    "r760_legal_rect_moment_transport.md":
        "09aa39031ca748c102c0de70c819a86d79e4ae294bf0974a76fd9c2c95280233",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_sources() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "direct_endpoint_anchor_firewall_r751.sha256",
        "final_provenance_split_frontier_r753.sha256",
        "marked_pair_and_endpoint_fusion_r755.sha256",
        "direct_der_r758.sha256",
        "actual_joint_tag_response_triangular_r760.sha256",
        "legal_rect_moment_transport_r760.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r758_direct_der.py",
        "verify_r760_actual_joint_tag_response_triangular.py",
        "verify_r760_legal_rect_moment_transport.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def weighted_mean(values: tuple[Fraction, ...],
                  weights: tuple[Fraction, ...]) -> Fraction:
    assert len(values) == len(weights) > 0
    assert all(weight >= 0 for weight in weights)
    assert sum(weights, Fraction(0)) == 1
    return sum((weight * value for weight, value in zip(weights, values)),
               Fraction(0))


def check_stagewise_maximum_principle() -> None:
    examples = (
        ((Fraction(-2), Fraction(1), Fraction(5)),
         (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))),
        ((Fraction(3, 5), Fraction(7, 10)),
         (Fraction(2, 3), Fraction(1, 3))),
        ((Fraction(4, 7),), (Fraction(1),)),
    )
    for values, weights in examples:
        mean = weighted_mean(values, weights)
        assert min(values) <= mean <= max(values)
        assert any(value >= mean for value in values)

    # Uniform positive current means select one support row with the same
    # lower constant at every independently rebuilt stage.
    c0 = Fraction(3, 5)
    for stage in range(1, 80):
        values = (c0 - Fraction(1, stage + 10),
                  c0 + Fraction(1, 2 * (stage + 10)))
        weights = (Fraction(1, 3), Fraction(2, 3))
        mean = weighted_mean(values, weights)
        assert mean == c0
        assert max(values) >= c0


def check_current_defect_selection() -> None:
    c_star = Fraction(4, 5)
    for stage in range(1, 60):
        epsilon = Fraction(1, 10 * (stage + 1))
        closure_slack = Fraction(1, 20 * (stage + 1))
        mean = c_star - epsilon - closure_slack
        values = (mean - Fraction(1, 100), mean + Fraction(1, 100))
        assert weighted_mean(values, (Fraction(1, 2), Fraction(1, 2))) == mean
        assert mean >= c_star / 2
        assert max(values) >= c_star / 2

        # The one-sided maximum deficit is no larger than the two-sided
        # moment approximation error.
        theta = max(Fraction(0), c_star - max(values))
        assert theta <= epsilon + closure_slack


def check_rowwise_is_strictly_weaker_than_branch() -> None:
    def response(depth: int, prefix: tuple[int, ...]) -> int:
        assert len(prefix) == depth
        return int(prefix[0] >= depth)

    rebuilt = {}
    for depth in range(1, 100):
        point = tuple(range(depth, 2 * depth))
        rebuilt[depth] = point
        assert all(point[index] < point[index + 1]
                   for index in range(depth - 1))
        assert response(depth, point) == 1

    for first_coordinate in range(1, 50):
        branch = tuple(first_coordinate + index for index in range(150))
        positives = [depth for depth in range(1, 100)
                     if response(depth, branch[:depth])]
        assert positives == list(range(1, first_coordinate + 1))

    # The rebuilt prefixes genuinely fail projective compatibility.
    for depth in range(1, 50):
        assert rebuilt[depth + 1][:depth] != rebuilt[depth]


def check_supportwise_legality_is_essential() -> None:
    # A positive average on a mixture of legal and illegal points need not
    # select a positive legal point.
    points = (
        {"legal": True, "response": Fraction(0)},
        {"legal": False, "response": Fraction(1)},
    )
    mean = weighted_mean(tuple(point["response"] for point in points),
                         (Fraction(1, 2), Fraction(1, 2)))
    assert mean == Fraction(1, 2)
    assert max(point["response"] for point in points if point["legal"]) == 0

    # Once every support point is legal, the maximum principle preserves
    # every pointwise catalogue flag under selection.
    legal_points = (
        {"legal": True, "tests": (True, True), "response": Fraction(1, 3)},
        {"legal": True, "tests": (True, True), "response": Fraction(5, 6)},
    )
    selected = max(legal_points, key=lambda point: point["response"])
    assert selected["legal"] and all(selected["tests"])
    assert selected["response"] >= weighted_mean(
        tuple(point["response"] for point in legal_points),
        (Fraction(1, 2), Fraction(1, 2)),
    )


def check_growing_determining_catalogue_without_prefixes() -> None:
    # At stage n, the first n fixed tests have error <=1/(n+1).  Every fixed
    # test therefore converges along the selected triangular rows even though
    # their natural first coordinates escape and no prefixes agree.
    stages: dict[int, dict[int, Fraction]] = {}
    first_coordinates = {}
    for stage in range(1, 100):
        stages[stage] = {test: Fraction(1, stage + 1)
                         for test in range(1, stage + 1)}
        first_coordinates[stage] = 10 * stage

    for fixed_test in range(1, 40):
        errors = tuple(stages[stage][fixed_test]
                       for stage in range(fixed_test, 100))
        assert all(errors[index + 1] < errors[index]
                   for index in range(len(errors) - 1))
        assert errors[-1] <= Fraction(1, 100)
    assert len(set(first_coordinates.values())) == len(first_coordinates)


def check_rebuilt_r730_capacity_is_depthwise() -> None:
    # Superincreasing exact one-T word rows are rebuilt with different early
    # exponents at every depth.  Gap capacity <=N holds separately and with
    # no row-dependent constant.
    radix = 7
    roles = 3
    exponent_rows = []
    for depth in range(1, 6):
        exponents = tuple(2 * depth + 2 * level for level in range(depth))
        exponent_rows.append(exponents)
        words = tuple(product(range(roles), repeat=depth))
        times = tuple(sum(word[level] * radix ** exponents[level]
                          for level in range(depth))
                      for word in words)
        assert len(set(times)) == roles**depth
        multiplicity = Counter(right - left for left in times for right in times)
        assert multiplicity[0] == roles**depth
        assert max(multiplicity.values()) <= roles**depth

    for index in range(len(exponent_rows) - 1):
        old = exponent_rows[index]
        new = exponent_rows[index + 1]
        assert new[:len(old)] != old


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        name: (ROOT / name).read_text(encoding="utf-8")
        for name in FROZEN
    }
    r711 = (ROOT / "r711_origin_bridge_working.md").read_text(encoding="utf-8")

    source_markers = {
        "r751_direct_scalar_afs_attack_memo.md": (
            "The truly weakest sufficient scalar assertion",
            "all retained summands are realized by\none common legal row",
            "For the full direct route one needs `(DER)` at infinitely many depths",
        ),
        "r753_direct_endpoint_energy_dispersion_memo.md": (
            "positive mean selects a legal row",
            "direct rowwise endpoint response `(DER)`",
            "Alternatively, a direct proof of `(DER)` bypasses averaging completely",
        ),
        "r753_der_effective_diagonal_split_gate.md": (
            "No all-depth summability issue is hidden here",
            "moving depthwise coefficient field",
            "actual physical interleaved word kernel on one common",
        ),
        "r755_fixed_depth_endpoint_fusion_firewall.md": (
            "tight projective CEPM selects DER",
            "Direct triangular `DER`, which could\nbypass projective fusion",
        ),
        "r758_direct_der.md": (
            "actual physical endpoint scalar on one legal row",
            "claimed to be logically necessary for every possible proof of DER",
        ),
        "r760_actual_joint_tag_response_triangular.md": (
            "G_legal-rect",
            "uniform natural-prefix tightness",
        ),
        "r760_legal_rect_moment_transport.md": (
            "complete old/current vector",
            "uniform natural-prefix tightness / compatible branch;       OPEN",
        ),
        "moving_local_payload_uniformity_r733.md": (
            "C_(r,K,B) r^(-d/2)",
            "factors selected at\ndepth `d+1` to equal those selected at depth `d`",
            "fix the arity `r>=5`, the literal ordered hierarchy",
        ),
        "vertex_line_threshold_r478.md": (
            "Fix the literal ordered hierarchy associated with one separated `r`-row",
            "sup_d||L_d||<infinity",
            "C_r N^(v/2-r)",
        ),
        "one_t_interleaved_lower_frame_attack_r730.md": (
            "#{(u,v) in W_d^2:s_v-s_u=g}<=r^d=N_d",
            "Choose one infinite sequence of hierarchy scales recursively",
        ),
    }
    for name, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[name], (name, marker)

    for marker in (
        "## 14. Direct endpoint typing",
        "## 16. Exact endpoint and split scales",
        "DER -> positive normalized all-common-edge coefficient;     PROVED",
    ):
        assert marker in r711, marker

    for marker in (
        "material simplification of the direct endpoint route",
        "G_legal-current",
        "current legal mean selects rowwise DER",
        "### CEPM terminology",
        "pointwise-legal CEPM at independently rebuilt depths",
        "DER_branch -> DER_row",
        "supportwise legality",
        "Uniformity needed by the terminal bounds",
        "not for\n   arbitrary replacement hierarchies",
        "R-730:  max signed-gap multiplicity <=r^d=N_d",
        "R-733:  collision <=C_(r,K,B) r^(-d/2)",
        "still `G_split`",
        "H_d rebuilt rows",
        "NOT LICENSED",
        "No multiple-mixing theorem or graph counterexample is claimed",
    ):
        assert marker in report, marker

    forbidden = (
        "R-761 proves `G_legal-current`",
        "R-761 proves `G_split`",
        "R-761 proves multiple mixing",
        "every same-T finite row is DER",
        "arbitrary replacement hierarchies are allowed",
        "DER_row -> DER_branch",
    )
    for marker in forbidden:
        assert marker not in report, marker

    assert report.count("```") % 2 == 0


def main() -> None:
    check_frozen_sources()
    check_stagewise_maximum_principle()
    check_current_defect_selection()
    check_rowwise_is_strictly_weaker_than_branch()
    check_supportwise_legality_is_essential()
    check_growing_determining_catalogue_without_prefixes()
    check_rebuilt_r730_capacity_is_depthwise()
    check_scope_text()
    print("R-761 stagewise DER simplification checks: PASS")


if __name__ == "__main__":
    main()
