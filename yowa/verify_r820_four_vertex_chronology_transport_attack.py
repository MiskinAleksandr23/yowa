#!/usr/bin/env python3
"""Exact finite checks for R-820.

The checker verifies the four-vertex sorting zero-loop, its separate
conditional-anchor and conditional-covariance decompositions, nonzero path
values in both components, the reference-map transport identity, the
selected/omitted boundary formula, the chronology-tag firewall, the exact
projection/multiplier commutator, and the finite operator telescope.

It does not prove a release for the actual omitted compiler vertices,
uniform target-order transport, conditional-rho decay, matching-row closure,
multiple mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r820_four_vertex_chronology_transport_attack.md"

PINNED = {
    "r818_projected_path_halmos_completion_attack.md":
        "6cc44c3bc1497df6c5e6a7e484a619fbefcf98b672d9832ce66aba436e69f371",
    "verify_r818_projected_path_halmos_completion_attack.py":
        "fbe6d7d81d049ece336417fb0172f3863e30230bdbee9b2ba875d48b3b8568d1",
    "projected_path_halmos_completion_r818.sha256":
        "469ed8035dac36ac1a276e3293f18ecfc1840a4c485bd6aa3a744e9598336b86",
    "r816_decorated_common_reader_covariance_attack.md":
        "b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc",
    "verify_r816_decorated_common_reader_covariance_attack.py":
        "a8d601ceb19cbf758f532934770afe807e4d75728a6c9b258ea5c30612770e4d",
    "decorated_common_reader_covariance_r816.sha256":
        "24328c49b2e0172c42e5bff96389853d73ad3f6b81631ab5976916ff72610c96",
    "audit_r816_decorated_common_reader_covariance_hostile.md":
        "7aed7103e67b51666f1c7c7c09131b0f293eb50be1ff31387bea8f10d9934802",
    "verify_audit_r816_decorated_common_reader_covariance_hostile.py":
        "027903405dd22770fd098503adcfb32aaec90e87fcd40af5d90953169c2096d9",
    "audit_decorated_common_reader_covariance_r816.sha256":
        "1acaf22c5967c58e02f3926419039e0a7c479d2973d545830e4d17d9ca13288d",
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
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


def neg(a: Vec) -> Vec:
    return tuple(-x for x in a)


def zero(n: int) -> Vec:
    return tuple(F(0) for _ in range(n))


def const(value: int | F, n: int) -> Vec:
    return tuple(F(value) for _ in range(n))


def conditional_mean(a: Vec, labels: tuple[int, ...]) -> Vec:
    sums: dict[int, F] = {}
    counts: dict[int, int] = {}
    for value, label in zip(a, labels):
        sums[label] = sums.get(label, F(0)) + value
        counts[label] = counts.get(label, 0) + 1
    means = {label: sums[label] / counts[label] for label in sums}
    return tuple(means[label] for label in labels)


def expectation(a: Vec) -> F:
    return sum(a, F(0)) / len(a)


def gamma(a: Vec, b: Vec, labels: tuple[int, ...]) -> Vec:
    pa = conditional_mean(a, labels)
    pb = conditional_mean(b, labels)
    return sub(conditional_mean(mul(a, b), labels), mul(pa, pb))


def vertices(t0: Vec, t1: Vec, n0: Vec, n1: Vec) -> tuple[Vec, Vec, Vec, Vec, Vec, Vec]:
    d0 = sub(n0, t0)
    d1 = sub(n1, t1)
    return d0, d1, mul(d0, t1), mul(n0, d1), mul(t0, d1), mul(d0, n1)


def check_pointwise_and_projected_loops() -> None:
    t0 = tuple(map(F, (1, 2, -1, 3, 0, 4)))
    t1 = tuple(map(F, (5, -2, 4, 1, 3, -1)))
    n0 = tuple(map(F, (3, 1, 2, -2, 5, 2)))
    n1 = tuple(map(F, (3, 4, 0, 2, -1, 6)))
    labels = (0, 0, 1, 1, 2, 2)
    d0, d1, v1, v2, v3, v4 = vertices(t0, t1, n0, n1)

    loop = sub(add(v1, v2), add(v3, v4))
    assert loop == zero(len(t0))
    assert conditional_mean(loop, labels) == zero(len(t0))

    pt0 = conditional_mean(t0, labels)
    pt1 = conditional_mean(t1, labels)
    pn0 = conditional_mean(n0, labels)
    pn1 = conditional_mean(n1, labels)
    pd0 = conditional_mean(d0, labels)
    pd1 = conditional_mean(d1, labels)

    anchor_loop = sub(
        add(mul(pd0, pt1), mul(pn0, pd1)),
        add(mul(pt0, pd1), mul(pd0, pn1)),
    )
    covariance_loop = sub(
        add(gamma(d0, t1, labels), gamma(n0, d1, labels)),
        add(gamma(t0, d1, labels), gamma(d0, n1, labels)),
    )
    assert anchor_loop == zero(len(t0))
    assert covariance_loop == zero(len(t0))

    projected_vertices = sub(
        add(conditional_mean(v1, labels), conditional_mean(v2, labels)),
        add(conditional_mean(v3, labels), conditional_mean(v4, labels)),
    )
    assert projected_vertices == add(anchor_loop, covariance_loop)


def check_nonzero_anchor_and_covariance_paths() -> None:
    # C is trivial.  Each complete path has anchor-product value 1 and
    # conditional-covariance value 1, hence expected value 2.
    labels = (0, 0)
    x = (F(-1), F(1))
    one = const(1, 2)
    t0 = one
    t1 = x
    d0 = x
    d1 = one
    n0 = add(t0, d0)
    n1 = add(t1, d1)
    _, _, v1, v2, v3, v4 = vertices(t0, t1, n0, n1)

    p = lambda a: conditional_mean(a, labels)
    anchor_a = add(mul(p(d0), p(t1)), mul(p(n0), p(d1)))
    anchor_b = add(mul(p(t0), p(d1)), mul(p(d0), p(n1)))
    covariance_a = add(gamma(d0, t1, labels), gamma(n0, d1, labels))
    covariance_b = add(gamma(t0, d1, labels), gamma(d0, n1, labels))
    assert anchor_a == anchor_b == const(1, 2)
    assert covariance_a == covariance_b == const(1, 2)
    assert add(anchor_a, covariance_a) == p(add(v1, v2)) == const(2, 2)
    assert add(anchor_b, covariance_b) == p(add(v3, v4)) == const(2, 2)


def check_reference_map_transport_and_selected_boundary() -> None:
    v = (F(10), F(-6), F(-2), F(6))
    signs = (F(1), F(1), F(-1), F(-1))
    maps = (F(2), F(-3), F(5), F(7))
    reference = F(11)
    assert sum(s * x for s, x in zip(signs, v)) == 0

    decorated = sum(s * ell * x for s, ell, x in zip(signs, maps, v))
    transport = sum(s * (ell - reference) * x
                    for s, ell, x in zip(signs, maps, v))
    assert decorated == transport

    selected = sum(signs[i] * maps[i] * v[i] for i in (0, 1))
    omitted = sum(signs[i] * maps[i] * v[i] for i in (2, 3))
    assert selected == -omitted + transport


def check_chronology_tag_firewall() -> None:
    n = 2
    eps = (F(-1), F(1))
    one = const(1, n)
    bare_values = (10, -6, -2, 6)
    bare = tuple(const(value, n) for value in bare_values)
    multipliers = (one, one, eps, eps)
    signs = (F(1), F(1), F(-1), F(-1))

    responses = tuple(expectation(mul(m, v)) for m, v in zip(multipliers, bare))
    selected = signs[0] * responses[0] + signs[1] * responses[1]
    omitted = signs[2] * responses[2] + signs[3] * responses[3]
    total = selected + omitted
    assert selected == 4
    assert omitted == 0
    assert total == 4

    # L_* is bare expectation.
    transport = sum(
        signs[i] * expectation(mul(sub(multipliers[i], one), bare[i]))
        for i in range(4)
    )
    assert transport == 4
    assert total == transport


def check_projection_multiplier_boundary() -> None:
    labels = (0, 0, 1, 1, 2, 2)
    a = tuple(map(F, (1, -1, 3, 0, 2, -4)))
    f = tuple(map(F, (2, 5, -2, 4, 1, 3)))
    pa = conditional_mean(a, labels)
    pf = conditional_mean(f, labels)
    paf = conditional_mean(mul(a, f), labels)
    covariance = gamma(a, f, labels)

    assert sub(paf, mul(pa, pf)) == covariance
    centered_identity = conditional_mean(mul(sub(a, pa), sub(f, pf)), labels)
    assert covariance == centered_identity

    # (P M_a - M_(Pa) P)f = Gamma(a,f).
    assert sub(paf, mul(pa, pf)) == covariance
    # [P,M_a]f = Gamma(a,f) + (Pa-a)Pf.
    assert sub(paf, mul(a, pf)) == add(covariance, mul(sub(pa, a), pf))


Matrix = tuple[tuple[F, ...], ...]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
              for j in range(len(b[0])))
        for i in range(len(a))
    )


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(arow, brow))
                 for arow, brow in zip(a, b))


def matadd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(arow, brow))
                 for arow, brow in zip(a, b))


def check_noncommutative_operator_telescope() -> None:
    b1: Matrix = ((F(1), F(2)), (F(0), F(1)))
    b2: Matrix = ((F(2), F(0)), (F(1), F(3)))
    b3: Matrix = ((F(0), F(1)), (F(-1), F(2)))
    c1: Matrix = ((F(3), F(1)), (F(2), F(0)))
    c2: Matrix = ((F(1), F(-1)), (F(0), F(2)))
    c3: Matrix = ((F(2), F(1)), (F(1), F(1)))

    left = matsub(matmul(b3, matmul(b2, b1)), matmul(c3, matmul(c2, c1)))
    k1 = matmul(b3, matmul(b2, matsub(b1, c1)))
    k2 = matmul(b3, matmul(matsub(b2, c2), c1))
    k3 = matmul(matsub(b3, c3), matmul(c2, c1))
    right = matadd(matadd(k1, k2), k3)
    assert left == right


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "four-vertex projected zero-loop and chronology transport",
        "its anchor-product part and its conditional-covariance part vanish **separately**",
        "v_1+v_2-v_3-v_4=0",
        "a_c+k_c=0",
        "there can be a nonzero anchor path and a nonzero covariance path at the same time",
        "d_transport=sum_i s_i l_i(v_i)",
        "r_selected(i)=-r_omitted(i^c)+d_transport",
        "p_c m_a-m_(p_ca)p_c = gamma_c(a,.)",
        "g_four-vertex-chronology-transport-release",
        "the omitted projected response is zero, the selected response is `4`",
        "mean-zero release of omitted decorated vertices",
        "actual r-816 catalogue -> omitted-vertex release (6.2); open",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "matching-row compiler closed; yes",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_pointwise_and_projected_loops()
    check_nonzero_anchor_and_covariance_paths()
    check_reference_map_transport_and_selected_boundary()
    check_chronology_tag_firewall()
    check_projection_multiplier_boundary()
    check_noncommutative_operator_telescope()
    check_report_scope()
    print("R-820 four-vertex chronology transport checks: PASS")


if __name__ == "__main__":
    main()
