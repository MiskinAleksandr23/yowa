#!/usr/bin/env python3
"""Independent finite checks for the R-892 hostile audit of R-888.

The checker pins the frozen R-888 manifest and independently verifies:

* left- and right-rooted general-s packet decompositions;
* repeated/zero direction defects and their common-translation persistence;
* the exact s=2 formula and the d=m=2s-1 typing ledger;
* the fixed-left-row coordinate-coset shadow;
* a bounded-reader telescoping estimate on finite probability spaces;
* the exact scalar Schur limit shadow;
* ambient sparse-slice counting and the audit's non-overclaim phrases.

It cannot prove packet admissibilization, classify arbitrary subsets of the
packet surface, prove any strict gate G_s, or solve Rokhlin's problem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r888_ramsey_almost_mixing_packet_hostile.md"

PINNED = {
    "ramsey_almost_mixing_packet_attack_r888.sha256":
        "abc3f28515a50096bcb418d7154399bb9d389b6591221d2e9355e7f0f7314e71",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    for line in (ROOT / "ramsey_almost_mixing_packet_attack_r888.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name


def row(s: int, j: int, base: int = 13) -> tuple[int, ...]:
    # Includes absolute escape from the root time zero and rapid separation
    # within and across all rows used below.
    return tuple(base ** (s * j + a + 1) for a in range(s))


def root_left(left, right, root_role: int):
    root = left[root_role]
    return tuple(value - root for a, value in enumerate(left)
                 if a != root_role) + tuple(value - root for value in right)


def left_directions(left, right, root_role: int):
    del right
    s = len(left)
    root = left[root_role]
    p = tuple(value - root for a, value in enumerate(left)
              if a != root_role) + (-root,) * s
    # The actual right row will be supplied to q by the caller.
    return p


def root_right(left, right, root_role: int):
    root = right[root_role]
    return tuple(value - root for value in left) + tuple(
        value - root for a, value in enumerate(right) if a != root_role
    )


def check_general_decompositions() -> None:
    for s in (2, 3, 4, 5, 6):
        d = m = 2 * s - 1
        assert d == m and d > 2
        for i in range(1, 4):
            for k in range(i + 1, 6):
                left, right = row(s, i), row(s, k)
                for root_role in range(s):
                    g_left = root_left(left, right, root_role)
                    p_left = left_directions(left, right, root_role)
                    q_left = (0,) * (s - 1) + right
                    assert len(g_left) == len(p_left) == len(q_left) == d
                    assert g_left == tuple(a + b for a, b in zip(p_left, q_left))
                    assert len(set(p_left[-s:])) == 1
                    assert q_left[:s - 1] == (0,) * (s - 1)

                    g_right = root_right(left, right, root_role)
                    p_right = left + (0,) * (s - 1)
                    root = right[root_role]
                    q_right = (-root,) * s + tuple(
                        value - root for a, value in enumerate(right)
                        if a != root_role
                    )
                    assert len(g_right) == len(p_right) == len(q_right) == d
                    assert g_right == tuple(a + b for a, b in zip(p_right, q_right))
                    assert p_right[-(s - 1):] == (0,) * (s - 1)
                    assert len(set(q_right[:s])) == 1


def check_s2_formula() -> None:
    for i in range(1, 4):
        for k in range(i + 1, 6):
            a_i, b_i = row(2, i)
            a_k, b_k = row(2, k)
            g = (b_i - a_i, a_k - a_i, b_k - a_i)
            p = (b_i - a_i, -a_i, -a_i)
            q = (0, a_k, b_k)
            assert g == tuple(x + y for x, y in zip(p, q))
            assert p[1] - p[2] == 0 and q[0] == 0


def check_common_translation_persistence() -> None:
    # In the unrooted 2s-reader representation, any split common translation
    # c_i+d_k can be assigned to the two row directions.  Each still moves
    # the other packet synchronously, giving an equal-coordinate block.
    for s in (2, 3, 5):
        left, right = row(s, 2), row(s, 7)
        c_i, d_k = -177, 319
        shifted = tuple(x + c_i + d_k for x in left + right)
        p = tuple(x + c_i for x in left) + (c_i,) * s
        q = (d_k,) * s + tuple(x + d_k for x in right)
        assert shifted == tuple(x + y for x, y in zip(p, q))
        assert len(set(p[-s:])) == 1
        assert len(set(q[:s])) == 1


def check_fixed_slice_coset_shadow() -> None:
    for s in (2, 3, 4, 5):
        left = row(s, 2)
        root_role = s // 2
        p = left_directions(left, row(s, 3), root_role)
        for k in range(3, 9):
            g = root_left(left, row(s, k), root_role)
            difference = tuple(x - y for x, y in zip(g, p))
            assert difference[:s - 1] == (0,) * (s - 1)
            # Currying the fixed left packet leaves one admissible-direction
            # shadow: all right coordinates and pair differences grow.
            remote = row(s, k)
            assert all(value != 0 for value in remote)
            assert len(set(remote)) == s


def correlation(functions, shifts) -> F:
    size = len(functions[0])
    assert all(len(function) == size for function in functions)
    total = F(0)
    for x in range(size):
        value = F(1)
        for function, shift in zip(functions, shifts):
            value *= function[(x + shift) % size]
        total += value
    return total / size


def l1(function) -> F:
    return sum((abs(value) for value in function), F(0)) / len(function)


def linfty(function) -> F:
    return max(abs(value) for value in function)


def check_bounded_reader_telescoping() -> None:
    f = (
        (F(2), F(-1), F(3), F(0), F(1)),
        (F(1), F(4), F(-2), F(2), F(0)),
        (F(-3), F(2), F(1), F(5), F(-1)),
        (F(2), F(0), F(-1), F(3), F(4)),
    )
    h = (
        (F(2), F(0), F(3), F(0), F(1)),
        (F(1), F(3), F(-2), F(2), F(0)),
        (F(-2), F(2), F(1), F(4), F(-1)),
        (F(1), F(0), F(-1), F(3), F(4)),
    )
    bounds = tuple(max(linfty(a), linfty(b)) for a, b in zip(f, h))
    rhs = F(0)
    for t in range(len(f)):
        other = F(1)
        for u, bound in enumerate(bounds):
            if u != t:
                other *= bound
        rhs += l1(tuple(a - b for a, b in zip(f[t], h[t]))) * other

    for shifts in product(range(5), repeat=len(f)):
        lhs = abs(correlation(f, shifts) - correlation(h, shifts))
        assert lhs <= rhs


def check_schur_shadow() -> None:
    for theta in (F(1, 7), F(2, 5), F(9, 10)):
        exact = theta - theta * theta
        assert exact == theta * (1 - theta) > 0
        for n in (10, 100, 1000, 10_000):
            eps = F(1, n)
            c_ik = theta + eps
            c_ij = theta - eps
            c_jk = theta + 2 * eps
            gram = 1 + eps
            residual = c_ik - c_ij * c_jk / gram
            # A direct rational bound sufficient to certify convergence.
            assert abs(residual - exact) <= 8 * eps


def check_sparse_slice_counting() -> None:
    # Standard-box density of H={0}^{s-1} x Z^s in Z^{2s-1}.
    for s in (2, 3, 4, 5):
        dimension = 2 * s - 1
        previous = None
        for radius in (2, 5, 20, 100):
            side = 2 * radius + 1
            ambient = side ** dimension
            subgroup = side ** s
            ratio = F(subgroup, ambient)
            assert ratio == F(1, side ** (s - 1))
            if previous is not None:
                assert ratio < previous
            previous = ratio


def check_scope_text() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS / THE BERGELSON--ZELADA TYPE IS CORRECT",
        "ell=d=m=2s-1",
        "does not require linear independence",
        "g_r(i,k)=p^(r)_i+q_k",
        "s repeated final coordinates",
        "s-1 initial zeros",
        "currying improves one direction",
        "bounded-function good set is itself `tilde-Sigma^*_ell`",
        "conditional implication",
        "full bad surface contains no admissible Ramsey set;                NOT CLAIMED",
        "G_Ramsey-packet-admissibilization(s);                              OPEN",
        "universal multiple-mixing implication;                            OPEN",
        "No repair to the frozen R-888 files is required.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "the full bad surface contains no admissible set",
        "Bergelson--Zelada proves G_s",
        "G_2 proves every G_s",
        "Rokhlin's problem is solved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_general_decompositions()
    check_s2_formula()
    check_common_translation_persistence()
    check_fixed_slice_coset_shadow()
    check_bounded_reader_telescoping()
    check_schur_shadow()
    check_sparse_slice_counting()
    check_scope_text()
    print("R-892 hostile audit finite checks: PASS")
    print("R-888 repair status: NONE")
    print("Ramsey packet admissibilization gates G_s: OPEN")


if __name__ == "__main__":
    main()
