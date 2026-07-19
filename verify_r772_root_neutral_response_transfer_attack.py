#!/usr/bin/env python3
"""Exact finite checks for R-772 ordered response-fan transfer."""

from __future__ import annotations

import cmath
import hashlib
import math
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r772_root_neutral_response_transfer_attack.md"


def check_nested_common_completion() -> None:
    # A concrete three-level table with iterated value G=3.  The selected
    # suffix is common to every member of each finite fan.
    def value(t: int, s: int, u: int) -> Fraction:
        return (
            Fraction(3)
            + Fraction(1, t)
            + Fraction((-1) ** t, s)
            + Fraction((-1) ** (t + s), u)
        )

    for size in (3, 11, 37):
        epsilon = Fraction(1, 100)
        start = 10_000
        fan = tuple(start + 2 * index for index in range(size))
        s = 100_000 + size
        u = 1_000_000 + size
        assert len(set(fan)) == size
        assert all(abs(value(t, s, u) - 3) < epsilon for t in fan)


def check_weighted_majority() -> None:
    # Exhaust a finite rational grid.  The proved lower bound is tested only
    # when the barycenter premise is met.
    values = tuple(Fraction(k, 4) for k in range(-4, 5))
    for z0 in values:
        for z1 in values:
            for z2 in values:
                z = (z0, z1, z2)
                weights = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
                B = Fraction(1)
                mean = sum((w * x for w, x in zip(weights, z)), Fraction(0))
                c = Fraction(1, 4)
                tau = Fraction(1, 8)
                if mean < c:
                    continue
                good_weight = sum(
                    (w for w, x in zip(weights, z) if x >= tau), Fraction(0)
                )
                assert good_weight >= (c - tau) / (B - tau)


def check_phase_sector() -> None:
    for sectors in (3, 4, 8, 16):
        responses = tuple(
            cmath.exp(2j * math.pi * index / (4 * sectors))
            for index in range(4 * sectors)
        )
        bins: list[list[complex]] = [[] for _ in range(sectors)]
        for response in responses:
            angle = math.atan2(response.imag, response.real) % (2 * math.pi)
            index = min(sectors - 1, int(angle * sectors / (2 * math.pi)))
            bins[index].append(response)
        selected = max(bins, key=len)
        assert len(selected) >= len(responses) // sectors
        # Each sector admits its center rotation with the declared cosine
        # lower bound, up to floating-point endpoint tolerance.
        index = bins.index(selected)
        center = (index + Fraction(1, 2)) * 2 * math.pi / sectors
        assert all(
            (cmath.exp(-1j * center) * response).real
            >= math.cos(math.pi / sectors) - 1e-12
            for response in selected
        )


def check_triangular_bessel_transfer() -> None:
    # Two finite catalogue components.  Their coefficient arrays have
    # bounded l2 energy independent of M.  A_j=1 and B_j=A_j-Delta_j.
    for size in (16, 64, 256):
        first = tuple(
            Fraction(1, index + 1) if index < 4 else Fraction(0)
            for index in range(size)
        )
        second = tuple(
            Fraction(-1, 2 * (index + 1)) if 4 <= index < 8 else Fraction(0)
            for index in range(size)
        )
        delta = tuple(a + b for a, b in zip(first, second))
        energy = sum((x * x for x in delta), Fraction(0))
        # Minkowski upper bound without irrational arithmetic.
        e1 = sum((x * x for x in first), Fraction(0))
        e2 = sum((x * x for x in second), Fraction(0))
        assert float(energy) <= (math.sqrt(float(e1)) + math.sqrt(float(e2))) ** 2 + 1e-14

        natural = (Fraction(1),) * size
        transported = tuple(a - d for a, d in zip(natural, delta))
        bad = tuple(index for index, value in enumerate(transported)
                    if value < Fraction(1, 2))
        assert len(bad) * Fraction(1, 4) <= energy
        assert len(bad) <= 4 * float(energy) + 1e-12


def check_coboundary_triangles() -> None:
    b = {
        "L": Fraction(7, 5),
        "t": Fraction(-2, 5),
        "R": Fraction(1, 10),
    }
    d_lr = b["L"] - b["R"]
    d_lt = b["L"] - b["t"]
    d_tr = b["t"] - b["R"]
    assert d_lr == d_lt + d_tr

    # A long chain may carry its entire telescope on one edge.
    for size in (4, 17, 83):
        values = (Fraction(1),) + (Fraction(0),) * size
        increments = tuple(values[index] - values[index + 1]
                           for index in range(size))
        assert sum(increments, Fraction(0)) == 1
        assert sum(int(value != 0) for value in increments) == 1


Support = frozenset[int]


def walsh_inner(left: Support, right: Support) -> int:
    return int(left == right)


def xor(*supports: Support) -> Support:
    result: Support = frozenset()
    for support in supports:
        result ^= support
    return result


def check_special_coboundary_concentration() -> None:
    for size in (3, 17, 71):
        L, R, N = 10, 20, 30
        q = tuple(10_000 * (index + 1) for index in range(size))
        x = frozenset((q[0], N))
        tails = tuple(frozenset((L, qj, N)) for qj in q)
        leaf_l = frozenset((L,))
        leaf_r = frozenset((R,))
        responses = tuple(
            walsh_inner(x, xor(leaf_l, tail))
            - walsh_inner(x, xor(leaf_r, tail))
            for tail in tails
        )
        assert responses == (1,) + (0,) * (size - 1)
        assert all(walsh_inner(tails[i], tails[j]) == int(i == j)
                   for i in range(size) for j in range(size))
        assert all(N in tail for tail in tails)  # one common completion


def check_stochastic_binary_kernel() -> None:
    signs = (Fraction(-1), Fraction(1))

    def phi_plus(z: Fraction) -> Fraction:
        return (1 + z) / 2

    def phi_minus(z: Fraction) -> Fraction:
        return (1 - z) / 2

    def kernel(z: Fraction, w: Fraction) -> Fraction:
        return 2 * (
            phi_plus(z) * phi_plus(w)
            + phi_minus(z) * phi_minus(w)
        )

    assert all(kernel(z, w) == 1 + z * w for z in signs for w in signs)
    same = sum((kernel(z, z) - 1 for z in signs), Fraction(0)) / 2
    opposite = sum((kernel(z, -z) - 1 for z in signs), Fraction(0)) / 2
    independent = sum(
        (kernel(z, w) - 1 for z in signs for w in signs), Fraction(0)
    ) / 4
    assert (same, independent, opposite) == (1, 0, -1)


def check_quadratic_barycenter() -> None:
    for a in (Fraction(-2), Fraction(0), Fraction(3)):
        for b in (Fraction(-1), Fraction(1), Fraction(4)):
            weights = (Fraction(1, 3), Fraction(2, 3))
            values = (a, b)
            mean = sum((w * x for w, x in zip(weights, values)), Fraction(0))
            mean_square = sum((w * x * x for w, x in zip(weights, values)),
                              Fraction(0))
            variance_pair = sum(
                (weights[i] * weights[j] * (values[i] - values[j]) ** 2
                 for i in range(2) for j in range(2)),
                Fraction(0),
            ) / 2
            assert mean * mean == mean_square - variance_pair


def check_randomizer_fiber_noninvariance() -> None:
    # Two independent fair events have symmetric-difference mass 1/2.
    p = Fraction(1, 2)
    symmetric_difference = 2 * p * (1 - p)
    assert symmetric_difference == Fraction(1, 2)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "ordered root-neutral fans and response-triangular transfer",
        "Lemma 1.1 (finite fan inside one nested table)",
        "Lemma 2.1 (bounded signed barycenter majority)",
        "Proposition 3.1 (finite-catalogue triangular transfer)",
        "1-O(1/M)",
        "Universal stochastic continuity quantizer",
        "K(z,w)=1+zw",
        "Choice Lemma and extremality",
        "G_ordered-legal-root-fan",
        "root-address lock -> protected response collision; OPEN",
        "No nonproduct graph cluster, counterexample, or proof of universal multiple mixing",
    )
    for phrase in required:
        assert phrase in flat, phrase
    forbidden = (
        "universal multiple mixing is proved",
        "G_ordered-legal-root-fan; PROVED",
        "stochastic quantizer + finite binning of p_gamma -> positive physical cross response; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_nested_common_completion()
    check_weighted_majority()
    check_phase_sector()
    check_triangular_bessel_transfer()
    check_coboundary_triangles()
    check_special_coboundary_concentration()
    check_stochastic_binary_kernel()
    check_quadratic_barycenter()
    check_randomizer_fiber_noninvariance()
    check_scope_text()
    digest = hashlib.sha256(REPORT.read_bytes()).hexdigest()
    print(f"report_sha256={digest}")
    print("PASS r772 root-neutral response transfer")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:  # pragma: no cover - command-line audit path
        print(f"FAIL: {exc}", file=sys.stderr)
        raise
