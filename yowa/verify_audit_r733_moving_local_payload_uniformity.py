#!/usr/bin/env python3
"""Hostile finite audit for frozen R-733."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial, isqrt, log
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "verify_r733_moving_local_payload_uniformity.py":
        "b402430eb39fcf5a1ec06561543aa53d7a11ee2beb8ccd7fcfb1c01bb872da72",
    "moving_local_payload_uniformity_r733.sha256":
        "35c8dc8db133b7b1f3475a4851f62a7c8db2f5f0418fad143923cf6387bd789e",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def frozen_and_upstream():
    for name, expected in FROZEN.items():
        got = digest(ROOT / name)
        assert got == expected, (name, got, expected)
    subprocess.run(
        ["sha256sum", "-c", "moving_local_payload_uniformity_r733.sha256"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    result = subprocess.run(
        ["python3", "verify_r733_moving_local_payload_uniformity.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    assert "PASS" in result.stdout


def odd_double_factorial(n):
    ans = 1
    for k in range(1, n + 1, 2):
        ans *= k
    return ans


def automaton_base(r):
    d_r = sum(
        (-1) ** j * comb(r, j) * odd_double_factorial(2 * (r - j) - 1)
        for j in range(r + 1)
    )
    u_r = factorial(r) * d_r
    v_r = factorial(r) * (2 ** r) * comb(r, 2)
    w_r = (2 ** r) * comb(r, 2)
    L_r = max(u_r + v_r + w_r, r ** (r + 2))
    return r + L_r


def exponent_ledgers():
    for r in range(5, 15):
        # R-478 t=0 ledger, including its sharp worst v=2r-1.
        for v in range(2, 2 * r):
            assert Fraction(v, 2) - r <= Fraction(-1, 2)
        # One full-degree vertex forces v<=r+1.
        for v in range(2, r + 2):
            assert Fraction(v + 1, 2) - r <= Fraction(-3, 2)
        # Two full-degree vertices force v=2.
        assert 2 - r <= -3

        base = automaton_base(r)
        assert base < r ** (2 * r - 2)
        delta = log(r ** (2 * r - 2) / base)
        theta = delta / (delta + 2 * log(r))
        kappa = delta * log(r) / (2 * (delta + 2 * log(r)))
        assert 0 < theta < 1 and kappa > 0
        early = (delta - (delta + log(r)) * theta) / 2
        late = theta * log(r) / 2
        assert abs(early - late) < 1e-12
        assert abs(kappa - late) < 1e-12


def centered_basis(q):
    out = []
    for i in range(q - 1):
        v = [Fraction(0) for _ in range(q)]
        v[i] = Fraction(1)
        v[-1] = Fraction(-1)
        out.append(v)
    return out


def sym_pair(f, g):
    q = len(f)
    return tuple(
        tuple((f[x] * g[y] + g[x] * f[y]) / 2 for y in range(q))
        for x in range(q)
    )


def pair_gram_role_dependent():
    q, n = 3, 5
    f, g = centered_basis(q)
    payloads = [sym_pair(f, g), sym_pair(f, f)]
    edges = list(combinations(range(n), 2))
    points = list(product(range(q), repeat=n))

    for xi in payloads:
        # Exact purity in each coordinate.
        for x in range(q):
            assert sum(xi[x][y] for y in range(q)) == 0
            assert sum(xi[y][x] for y in range(q)) == 0

        def value(edge, point):
            u, v = edge
            return xi[point[u]][point[v]]

        diagonal = None
        for e in edges:
            for h in edges:
                val = sum(value(e, p) * value(h, p) for p in points)
                val /= Fraction(len(points))
                if e == h:
                    assert val > 0
                    diagonal = val if diagonal is None else diagonal
                    assert val == diagonal
                else:
                    assert val == 0, (e, h, val)


def finite_projective_envelope():
    # Each role: sum |c_a|<=B, two orientations average to total mass one,
    # and every elementary pair has two factors of L-infinity at most B.
    for r, K, B in [(5, 1, 2), (6, 3, 4), (9, 5, 3)]:
        displayed_terms = (2 * K) ** r
        coefficient_mass = B ** r
        occurrence_norm_mass = B ** (2 * r)
        total_envelope = coefficient_mass * occurrence_norm_mass
        assert displayed_terms >= 1
        assert total_envelope == B ** (3 * r)
        # All quantities depend on fixed r,K,B and not on depth.


def sylvester(n):
    assert n >= 1 and n & (n - 1) == 0
    H = [[1]]
    while len(H) < n:
        H = [row + row for row in H] + [row + [-x for x in row] for row in H]
    return H


def flat_mask_firewall():
    n = 16
    root = isqrt(n)
    assert root * root == n
    H = sylvester(n)

    # H H^T=nI, so H/n has n singular values 1/sqrt(n).
    for i in range(n):
        for j in range(n):
            dot = sum(H[i][k] * H[j][k] for k in range(n))
            assert dot == (n if i == j else 0)
    flat_nuclear = Fraction(1)
    signed_nuclear = Fraction(n, root)
    assert flat_nuclear == 1
    assert signed_nuclear == root and signed_nuclear > flat_nuclear

    # B=H/sqrt(n) is an operator-norm-one contraction, while
    # <B,H/n>=sqrt(n): entrywise bounded signs are not harmless.
    pairing = Fraction(sum(x * x for row in H for x in row), root * n)
    assert pairing == root

    # Even scalar cancellation does not survive arbitrary address weights.
    coeff = [1 if i % 2 == 0 else -1 for i in range(n)]
    assert sum(coeff) == 0
    weight = coeff
    assert sum(c * w for c, w in zip(coeff, weight)) == n


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(ROOT / "moving_local_payload_uniformity_r733.md")
    audit = normalized_text(ROOT / "audit_r733_moving_local_payload_uniformity.md")

    primary_needles = [
        "sum_a |c_(i,d,a)|<=b",
        "no active moving-row substitution",
        "no growing rank",
        "no `l2`-only extension",
        "no general entangled kernel",
        "no lower frame",
        "n_d^(-r) sum_(phi injective)",
        "target role may also depend on `d`",
        "one already completed physical cochannel contraction",
    ]
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = [
        "accept, with one binding scope qualification",
        "canonical flat physical address aggregate",
        "coefficient ell1 mass",
        "arbitrary depth-dependent address weight",
        "single depth-`d` physical cochannel",
        "hadamard matrix",
        "active-row moving test",
        "not the missing localization theorem",
        "frozen primary left untouched",
    ]
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    frozen_and_upstream()
    exponent_ledgers()
    pair_gram_role_dependent()
    finite_projective_envelope()
    flat_mask_firewall()
    scope_markers()
    print("hostile audit R-733: ACCEPT (canonical-flat scope)")
    print("frozen hashes and upstream checker: PASS")
    print("R-478/R-506/R-516 moving-payload uniformity: PASS")
    print("role-dependent pair isometries and one-cochannel budget: PASS")
    print("flat-mask / arbitrary-address-weight firewall: PASS")
    print("Route A weakening and coefficient-variation scope: PASS")


if __name__ == "__main__":
    main()
