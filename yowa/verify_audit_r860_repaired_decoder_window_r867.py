#!/usr/bin/env python3
"""Independent checks for R-867's re-audit of repaired R-860.

The checker targets the repaired decoder-window quantifiers and verifies the
repaired bundle.  It does not prove entropy-relative localization, scalar
return decoherence, threefold mixing, or the all-orders implication.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r860_infinite_rank_scalar_return_release_attack.md"
CHECKER = ROOT / "verify_r860_infinite_rank_scalar_return_release_attack.py"
AUDIT = ROOT / "audit_r860_repaired_decoder_window_r867.md"

PINNED = {
    "infinite_rank_scalar_return_release_repaired_r860.sha256":
        "76a9a45da16ed15c3d4cf253be58de99eba482b7c6b8b2d6df7d4de0468ec89e",
    "r860_infinite_rank_scalar_return_release_attack.md":
        "297b8a63f29ee4a3362097e02b3c948bbc7054e91f2f7ebc462176688da6e405",
    "verify_r860_infinite_rank_scalar_return_release_attack.py":
        "b8dd6cd0c108655842f14ba2e25136a0fcfabfc98ae5f7bf5e901f4db2650ab5",
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
    "audit_multirow_wanderer_return_r858.sha256":
        "d1566e8a24d04e0e9768b93a2736b5bb34c0101306f9598581e3cac04779f6f5",
    "audit_infinite_rank_scalar_return_r864.sha256":
        "7b5756e1d6d2cb57b8d58b484433224e57449ea58e6b766b76f8be6a60563be2",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def binary_entropy(probability: float) -> float:
    if probability in (0.0, 1.0):
        return 0.0
    return (-probability * math.log2(probability)
            -(1 - probability) * math.log2(1 - probability))


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_general_slow_diagonal_schedule() -> None:
    # Start with deliberately nonmonotone radii.  Running maxima and
    # increasing thresholds implement the mathematical diagonal lemma.
    raw_radii = (7, 503, 41, 9001, 120, 250_003, 17, 4_000_001)
    radii = []
    running = 0
    for radius in raw_radii:
        running = max(running, radius)
        radii.append(running)

    thresholds = []
    previous = 0
    for k, radius in enumerate(radii, start=1):
        threshold = max(previous + 1, k * radius)
        thresholds.append(threshold)
        previous = threshold
        assert F(radius, threshold) <= F(1, k)

    assert all(later > earlier
               for earlier, later in zip(thresholds, thresholds[1:]))
    for k, (radius, start) in enumerate(zip(radii, thresholds), start=1):
        delta = 1 / k
        assert radius / start <= 1 / k
        if k >= 2:
            assert binary_entropy(delta) <= 1
    assert binary_entropy(1 / len(radii)) < binary_entropy(1 / 2)


def check_entropy_relative_condition_is_stronger() -> None:
    # Formal hostile rates: R(delta)=2^(2^(1/delta)),
    # N_t=2^(2^t), H_N=t.  Localization R(delta)<=N_t forces delta>=1/t,
    # and its binary Fano cost is enormously larger than H_N.
    for t in range(4, 9):
        block_size = 2 ** (2 ** t)
        minimum_delta = 1 / t
        fano = block_size * binary_entropy(minimum_delta)
        secret_entropy = float(t)
        assert fano > 1000 * secret_entropy
        assert secret_entropy / block_size < 1 / 1000


def check_primary_checker_repair_is_live() -> None:
    source = CHECKER.read_text()
    assert "def check_decoder_radius_diagonal()" in source
    main = source[source.index("def main()") :]
    assert "check_decoder_radius_diagonal()" in main
    report = normalized(REPORT)
    for phrase in (
        "first choose a finite generating partition",
        "a bare sublinear-radius, vanishing-error schedule is therefore always available",
        "n_k>=kr_k",
        "n h_2(delta_n)=o(n)",
        "n h_2(delta_n)=o(h(c_[0,n)))",
        "not automatic for an entropy-relative contradiction",
        "g_graph-origin-scalar-return-decoherence",
        "does not prove threefold mixing",
    ):
        assert phrase in report, phrase


def check_scalar_ledger_unchanged() -> None:
    theta = F(7, 19)
    for depth in range(1, 8):
        coherent = F(0)
        energy = F(0)
        for p_count in range(depth + 1):
            multiplicity = math.comb(depth, p_count)
            value = theta ** (p_count + 1) * (1 - theta) ** (depth - p_count)
            coherent += multiplicity * value
            energy += multiplicity * value * value
        assert coherent == theta
        assert energy == theta * theta * (
            theta * theta + (1 - theta) * (1 - theta)
        ) ** depth
        assert energy < theta * theta


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    for phrase in (
        "pass / r-864 correction incorporated",
        "g_graph-origin-scalar-return-decoherence",
        "finite-generator and diagonal-schedule scope",
        "delta_n->0",
        "r_n=o(n)",
        "n h_2(delta_n)=o(h(c_[0,n)))",
        "graph-origin aggregate scalar decoherence",
        "same-one-t counterexample",
        "threefold or all-orders mixing theorem",
    ):
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_general_slow_diagonal_schedule()
    check_entropy_relative_condition_is_stronger()
    check_primary_checker_repair_is_live()
    check_scalar_ledger_unchanged()
    check_audit_scope()
    print("R-867 repaired finite-generator/schedule scope: PASS")
    print("R-867 entropy-relative Fano quantifier: PASS")
    print("R-867 repaired checker invocation and bundle pins: PASS")
    print("R-860 scalarization unchanged; graph-origin scalar gate: OPEN")


if __name__ == "__main__":
    main()
