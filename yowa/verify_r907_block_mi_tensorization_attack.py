#!/usr/bin/env python3
"""Exact finite checks for R-907.

The checker verifies the temporal-total-correlation identity, causal
conditional-MI lower bound, a finite strict-Gram/common-root screening
shadow, the proper-face low-entropy block code and scalar rectangle cycles.

It does not prove the fixed-reader temporal-redundancy deficit, the strict
gate G_2, triple mixing, or Rokhlin's universal multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log2, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r907_block_mi_tensorization_attack.md"

PINNED = {
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "noisy_delarue_attack_repaired2_r905.sha256":
        "3b06b0ad847563427c307de8168c1f7b9f121558157f8b5c1099fe1a4f2bb36a",
    "audit_repaired_entropy_schur_gate_direct_r891.sha256":
        "c6e15ed0211434f5362dafc5837160b12ebc692c3d3dcda195f1e045fe2d5e33",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
    "audit_replica_rank_one_extraction_r902.sha256":
        "7ca38adef18ac35bb5cf64f5c83fde4e39eb7181dcf0cec1f4cba297f4302aac",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def entropy(law) -> float:
    return -sum(float(mass) * log2(float(mass))
                for mass in law.values() if mass)


def marginal(law, transform):
    answer = {}
    for point, mass in law.items():
        key = transform(point)
        answer[key] = answer.get(key, F(0)) + mass
    assert sum(answer.values(), F(0)) == 1
    return answer


def mutual_information(law, xmap, ymap) -> float:
    xlaw = marginal(law, xmap)
    ylaw = marginal(law, ymap)
    xylaw = marginal(law, lambda point: (xmap(point), ymap(point)))
    return entropy(xlaw) + entropy(ylaw) - entropy(xylaw)


def conditional_mutual_information(law, xmap, ymap, zmap) -> float:
    xz = marginal(law, lambda point: (xmap(point), zmap(point)))
    yz = marginal(law, lambda point: (ymap(point), zmap(point)))
    z = marginal(law, zmap)
    xyz = marginal(
        law, lambda point: (xmap(point), ymap(point), zmap(point))
    )
    return entropy(xz) + entropy(yz) - entropy(z) - entropy(xyz)


def biased_mass(sign: int, rho: F) -> F:
    return (1 + rho * sign) / 2


def repeated_common_root_law(length: int, rho: F):
    """Finite temporal shadow: A,B_i are signs repeated over the block."""
    theta = rho * rho
    law = {}
    for a, bi, bj, bk in product((-1, 1), repeat=4):
        mass = F(1, 2)
        mass *= biased_mass(bi, rho)
        mass *= biased_mass(bj, rho)
        mass *= biased_mass(bk, rho)
        x = tuple(F(a * bi) for _ in range(length))
        yvalue = F(a) * (F(bk) - theta * F(bj))
        y = tuple(yvalue for _ in range(length))
        point = (a, bi, bj, bk, x, y)
        law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def check_strict_gram_and_common_root_screening() -> None:
    rho = F(2, 5)
    theta = rho * rho

    # Static exact Gram and Schur covariance for zeta_l=A B_l.
    moments = {"x": F(0), "y": F(0), "xy": F(0)}
    private_cross = F(0)
    gram = F(0)
    for a, bi, bj, bk in product((-1, 1), repeat=4):
        mass = F(1, 2)
        mass *= biased_mass(bi, rho)
        mass *= biased_mass(bj, rho)
        mass *= biased_mass(bk, rho)
        x = F(a * bi)
        y = F(a) * (F(bk) - theta * F(bj))
        moments["x"] += mass * x
        moments["y"] += mass * y
        moments["xy"] += mass * x * y
        gram += mass * F(a * bi) * F(a * bj)
        private_cross += mass * F(a) * (F(bi) - rho) * F(a) * (F(bj) - rho)

    covariance = moments["xy"] - moments["x"] * moments["y"]
    assert gram == theta
    assert private_cross == 0
    assert covariance == theta * (1 - theta) > 0

    # Repeating the same hidden root over arbitrarily many anchors keeps
    # positive one-site information but a constant block information cost.
    for length in (1, 2, 5, 11):
        law = repeated_common_root_law(length, rho)
        xmap = lambda point: point[4]
        ymap = lambda point: point[5]
        block_mi = mutual_information(law, xmap, ymap)
        one_mi = mutual_information(
            law, lambda point: point[4][0], lambda point: point[5][0]
        )
        root_entropy = entropy(marginal(law, lambda point: point[0]))
        assert one_mi > 0
        assert abs(block_mi - one_mi) < 1e-12
        assert block_mi <= root_entropy + 1e-12

        # Given A, the two sides use disjoint independent B coordinates.
        conditional = conditional_mutual_information(
            law, xmap, ymap, lambda point: point[0]
        )
        assert abs(conditional) < 1e-12


def check_total_correlation_and_causal_chain() -> None:
    rho = F(1, 3)
    for length in (2, 4, 7):
        law = repeated_common_root_law(length, rho)
        xword = lambda point: point[4]
        yword = lambda point: point[5]
        wword = lambda point: tuple(zip(point[4], point[5]))

        h_xword = entropy(marginal(law, xword))
        h_yword = entropy(marginal(law, yword))
        h_wword = entropy(marginal(law, wword))
        block_mi = h_xword + h_yword - h_wword

        h_x_sites = sum(entropy(marginal(law, lambda p, t=t: p[4][t]))
                        for t in range(length))
        h_y_sites = sum(entropy(marginal(law, lambda p, t=t: p[5][t]))
                        for t in range(length))
        h_w_sites = sum(entropy(marginal(
            law, lambda p, t=t: (p[4][t], p[5][t])
        )) for t in range(length))
        tc_x = h_x_sites - h_xword
        tc_y = h_y_sites - h_yword
        tc_w = h_w_sites - h_wword
        one_sum = h_x_sites + h_y_sites - h_w_sites
        rhs = one_sum - tc_x - tc_y + tc_w
        assert abs(block_mi - rhs) < 1e-10

        causal_sum = 0.0
        for t in range(length):
            causal_sum += conditional_mutual_information(
                law,
                lambda p, t=t: p[4][t],
                lambda p, t=t: p[5][t],
                lambda p, t=t: tuple(zip(p[4][:t], p[5][:t])),
            )
        assert causal_sum <= block_mi + 1e-10
        # In the repeated shadow only the first anchor innovates.
        assert abs(causal_sum - block_mi) < 1e-10


def block_code_words(chunks: int, repeats: int):
    words = []
    for chunk_values in product((-1, 1), repeat=chunks):
        word = tuple(value for value in chunk_values for _ in range(repeats))
        words.append(word)
    return tuple(words)


def word_product(*words):
    return tuple(
        prod(word[t] for word in words)
        for t in range(len(words[0]))
    )


def check_proper_face_low_entropy_code() -> None:
    chunks = 2
    repeats = 6
    words = block_code_words(chunks, repeats)
    law = {}
    mass = F(1, len(words) ** 5)
    for first_five in product(words, repeat=5):
        sixth = word_product(*first_five)
        point = first_five + (sixth,)
        law[point] = law.get(point, F(0)) + mass
        assert all(word_product(*(point[r] for r in range(6)))[t] == 1
                   for t in range(chunks * repeats))
    assert sum(law.values(), F(0)) == 1

    # Every five-role face is exactly product-uniform.
    for omitted in range(6):
        face = marginal(
            law, lambda point, omitted=omitted:
            tuple(point[r] for r in range(6) if r != omitted)
        )
        assert len(face) == len(words) ** 5
        assert all(value == mass for value in face.values())

    joint_entropy = entropy(law)
    assert abs(joint_entropy - 5 * chunks) < 1e-12
    assert joint_entropy < chunks * repeats


def check_scalar_rectangle_cycles() -> None:
    # Four physical sign values C_t,C_(t+p),C_(t+q),C_(t+p+q).
    for c0, cp, cq, cpq in product((-1, 1), repeat=4):
        edge_p_t = c0 * cp
        edge_p_tq = cq * cpq
        edge_q_t = c0 * cq
        edge_q_tp = cp * cpq
        assert edge_p_t * edge_p_tq * edge_q_t * edge_q_tp == 1


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "G_R907-fixed-reader-temporal-redundancy-deficit",
        "TC_N(X)+TC_N(Y)-TC_N(W)",
        "Every frozen triple is distinguishable, but without a rate",
        "I(X^N;Y^N)=D(Q_N||R_N)",
        "Pinsker past and martingale prediction point the other way",
        "Every proper five-block face is product-uniform",
        "Varying the triple at every anchor loses the interval bound",
        "Aligning both endpoints",
        "Exact mixing zero-entropy scalar strict-Gram firewall",
        "row label l equals a scalar T-time;                       NO",
        "REPLICA INDEX IS NOT A POWER OF THE SCALAR GENERATOR",
        "BLOCK-MI RELEASE AND\nTRIPLE MIXING REMAIN OPEN",
        "NO ARROW",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "one-site MI tensorizes",
        "fixed-triple block MI has positive rate",
        "replica index is a scalar time",
        "R-907 proves (0.8)",
        "triple mixing;                                            PROVED",
        "universal Rokhlin multiple-mixing implication.            PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_strict_gram_and_common_root_screening()
    check_total_correlation_and_causal_chain()
    check_proper_face_low_entropy_code()
    check_scalar_rectangle_cycles()
    check_report_scope()
    print("R-907 exact finite checks: PASS")
    print("Fixed-triple MI divergence without a rate: PROVED analytically")
    print("Moving fixed-reader redundancy deficit: OPEN")


if __name__ == "__main__":
    main()
