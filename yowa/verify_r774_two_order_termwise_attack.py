#!/usr/bin/env python3
"""Exact finite checks for the R-774 two-order termwise audit."""

from __future__ import annotations

import hashlib
import itertools
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r774_two_order_termwise_attack.md"

PINNED = {
    "interleaved_mixed_histories_r726.md":
        "7dd7d521ae6877320b4347d91d97c42e11f259c7fab74b2b39bd4dafc87b1bcf",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r768_synchronized_root_equivariant_frame_attack.md":
        "f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95",
    "r773_ordered_legal_root_fan_attack.md":
        "3eb155d597087cf94f2358e08c6f8e3e1b734afa02302351d2e3dcb619b174cf",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def corner_vector(epsilon: int, eta: int) -> tuple[int, int, int, int]:
    """Coefficients of (L,b,a,R) in one local corner time."""
    return (1 - epsilon, epsilon, 1 - eta, eta)


def global_exchange_vector(
    vector: tuple[int, int, int, int]
) -> tuple[int, int, int, int]:
    """Substitute (L,b;a,R)->(b,L;R,a)."""
    L, b, a, R = vector
    return (b, L, R, a)


def complement(bits: tuple[int, int]) -> tuple[int, int]:
    epsilon, eta = bits
    return (1 - epsilon, 1 - eta)


def active_axis_sigma(bits: tuple[int, int]) -> tuple[int, int]:
    epsilon, eta = bits
    return (1 - eta, 1 - epsilon)


def check_corner_maps() -> None:
    bits = tuple(itertools.product((0, 1), repeat=2))
    for epsilon, eta in bits:
        exchanged = global_exchange_vector(corner_vector(epsilon, eta))
        assert exchanged == corner_vector(*complement((epsilon, eta)))

    C = {item: complement(item) for item in bits}
    sigma = {item: active_axis_sigma(item) for item in bits}
    assert C[(0, 0)] == (1, 1)
    assert C[(1, 1)] == (0, 0)
    assert C[(1, 0)] == (0, 1)
    assert C[(0, 1)] == (1, 0)
    assert sigma[(0, 0)] == (1, 1)
    assert sigma[(1, 1)] == (0, 0)
    assert sigma[(1, 0)] == (1, 0)
    assert sigma[(0, 1)] == (0, 1)
    assert C != sigma

    # Complement followed by reversal is the active-axis bit map.
    for item in bits:
        c = C[item]
        assert (c[1], c[0]) == sigma[item]


def q(a: int, b: int) -> int:
    return int(b > a)


def jq(a: int, b: int) -> int:
    return q(b, a)


def check_triangular_order_chart() -> None:
    # AB: for fixed a, q is eventually one in b.
    for a in (1, 7, 101):
        assert all(q(a, b) == 1 for b in range(a + 1, a + 40))

    # BA: for fixed b, q is eventually zero in a.
    for b in (1, 7, 101):
        assert all(q(a, b) == 0 for a in range(b + 1, b + 40))

    # The transpose has exactly the reverse eventual values.
    for a in (1, 7, 101):
        assert all(jq(a, b) == 0 for b in range(a + 1, a + 40))
    for b in (1, 7, 101):
        assert all(jq(a, b) == 1 for a in range(b + 1, b + 40))

    # Even and odd orbit aggregates retain nonzero tails.
    for n in (3, 20, 200):
        for a, b in ((n, n + 1), (n + 1, n)):
            assert q(a, b) + jq(a, b) == 1
            assert q(a, b) - jq(a, b) in (-1, 1)


def check_abstract_orbit_algebra() -> None:
    # Ordered values of q and Jq under the favorable reverse-order zero.
    L = 2 + 3j
    ab_q = L
    ba_q = 0j
    ab_jq = ba_q.conjugate()
    ba_jq = ab_q.conjugate()
    assert ab_jq == 0
    assert ba_jq == 2 - 3j

    for coefficient in (1 + 0j, 2 - 1j, -3 + 4j):
        even_ab = coefficient * ab_q + coefficient.conjugate() * ab_jq
        odd_ab = coefficient * ab_q - coefficient.conjugate() * ab_jq
        assert even_ab == coefficient * L
        assert odd_ab == coefficient * L

    # A J-even real scalar can have equal nonzero ordered values.
    even_ab = 1
    even_ba = 1
    assert even_ab == even_ba != 0

    # A J-odd real scalar can have opposite nonzero ordered values.
    odd_ab = 1
    odd_ba = -1
    assert odd_ab == -odd_ba != 0


Digit = tuple[int, int]


def one_sided_dependencies(digit: Digit) -> tuple[Digit | None, Digit | None]:
    epsilon, role = digit
    return (
        (0, role) if epsilon == 0 else None,
        (1, role) if epsilon == 1 else None,
    )


def check_one_sided_and_internal_order() -> None:
    # Literal canonical cycle edges (P_i,Q_i),(P_i,Q_(i-1)).
    r = 5
    edges = {
        (p, p) for p in range(r)
    } | {
        (p, (p - 1) % r) for p in range(r)
    }
    x_star = (1, 0)
    y = (1, 1)
    z = (2, 2)
    z_prime = (2, 1)
    assert {x_star, y, z, z_prime} <= edges
    assert x_star[0] == y[0]      # literal P mate
    assert z[0] == z_prime[0]    # remote P pair

    # P_0 and Q_0 are roots.  (P_1,Q_0) is 00; its P mate is 10.
    def corner(edge: tuple[int, int]) -> tuple[int, int]:
        p, q_index = edge
        epsilon = int(q_index != 0)  # theta/Q is active iff nonroot
        eta = int(p == 0)            # A/P is inactive iff root
        return (epsilon, eta)

    assert corner(x_star) == (0, 0)
    assert corner(y) == (1, 0)

    digits = {
        x_star: (0, 1),
        y: (0, 1),
        z: (0, 1),
        z_prime: (0, 2),
    }
    assert digits[x_star] == digits[y]  # root neutral
    left_a, left_b = one_sided_dependencies(digits[z])
    right_a, right_b = one_sided_dependencies(digits[z_prime])
    assert (left_a != right_a, left_b != right_b) == (True, False)

    # The exchanged 11/Q ledger is b-only.
    exchanged = {edge: (1 - bit, role) for edge, (bit, role) in digits.items()}
    left_a, left_b = one_sided_dependencies(exchanged[z])
    right_a, right_b = one_sided_dependencies(exchanged[z_prime])
    assert (left_a != right_a, left_b != right_b) == (False, True)

    d = 7
    AB = tuple(("a", level) for level in range(1, d + 1)) + tuple(
        ("b", level) for level in range(1, d + 1)
    )
    BA = tuple(("b", level) for level in range(1, d + 1)) + tuple(
        ("a", level) for level in range(1, d + 1)
    )
    for order in (AB, BA):
        position = {coordinate: index for index, coordinate in enumerate(order)}
        for track in ("a", "b"):
            for k, ell in ((1, 2), (2, 5), (4, 7)):
                assert position[(track, k)] < position[(track, ell)]

    # Replica exchange changes track names, never the internal inequality.
    for track in ("a", "b"):
        exchanged = "b" if track == "a" else "a"
        for order in (AB, BA):
            position = {coordinate: index for index, coordinate in enumerate(order)}
            assert position[(exchanged, 2)] < position[(exchanged, 6)]


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "two grouped orders and reader-last raw terms",
        "Lambda_AB(Jq)=conjugate(Lambda_BA(q))",
        "Proposition 1.1 (what a reverse-order reader-last proof really gives)",
        "Global replica exchange does not preserve the local active chart",
        "C: 00<->11, 10<->01",
        "Block reversal does not imply reader-last chronology",
        "Pairing an orbit does not kill it",
        "q(a,b)=1_(b>a)",
        "q+Jq=1_(a!=b)",
        "G_two-order-same-component",
        "not a nonproduct graph cluster and not a counterexample to multiple mixing",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "two-order termwise closure; PROVED",
        "Lambda_AB(q)=0; PROVED by replica exchange",
        "universal multiple-mixing theorem; PROVED",
        "global replica exchange -> active-axis transpose; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_corner_maps()
    check_triangular_order_chart()
    check_abstract_orbit_algebra()
    check_one_sided_and_internal_order()
    check_scope_text()
    print("R-774 two-order termwise checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()
