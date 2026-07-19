#!/usr/bin/env python3
"""Independent exact checks for the R-776 fixed-degree thin-gap audit."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
from itertools import product
from math import comb
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r776_fixed_degree_thin_gap_attack.md"
AUDIT = ROOT / "audit_r776_fixed_degree_thin_gap.md"

PINNED = {
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "verify_r776_fixed_degree_thin_gap_attack.py":
        "d1f6437362a05ddc3546cac1e24541945d64fea5c019dda6b55564c10e10801f",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
    "r774_thin_gap_joint_energy_attack.md":
        "b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8",
    "audit_r774_thin_gap_joint_energy.md":
        "174a7f38c254071329ecb3d9a2bc3048da6f2420635bf43e1341878ee778f1d8",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r772_universal_randomized_quantizer_attack.md":
        "25c2f445b7fdeb3cad9fa4e4923aa21c633a86e0395fb047e5d47544ce601c12",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_block_gram_recursion() -> None:
    # Exact extremal block model: diagonal blocks gamma I_N and every
    # off-diagonal block (epsilon/N) J_N.  The block-constant vector attains
    # gamma+(r-1)epsilon, exactly the recursive Schur bound.
    for r in range(2, 8):
        for n in (1, 2, 5, 11):
            gamma = Fraction(7, 5)
            epsilon = Fraction(1, 13)
            dimension = r * n
            vector = [Fraction(1) for _ in range(dimension)]
            output: list[Fraction] = []
            for a in range(r):
                for u in range(n):
                    value = gamma * vector[a * n + u]
                    for b in range(r):
                        if b == a:
                            continue
                        value += Fraction(epsilon, n) * sum(
                            vector[b * n : (b + 1) * n], Fraction(0)
                        )
                    output.append(value)
            expected = gamma + (r - 1) * epsilon
            assert all(value == expected for value in output)

            # Each cross-block row sum is epsilon, so its infinity and
            # symmetric operator norms are at most epsilon.
            assert n * Fraction(epsilon, n) == epsilon


def dot(left: list[Fraction], right: list[Fraction]) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def check_fixed_catalogue_bound() -> None:
    rng = random.Random(2776)
    values = (
        Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 3),
        Fraction(1),
    )
    for n in (12, 25, 50):
        # x_u=2e_u, so the Bessel constant is four.
        starts = list(range(n))
        rng.shuffle(starts)
        groups: list[list[int]] = []
        cursor = 0
        while cursor < n:
            size = min(1 + rng.randrange(5), n - cursor)
            groups.append(starts[cursor : cursor + size])
            cursor += size

        catalogue = [
            [rng.choice(values) for _ in range(n)] for _ in range(5)
        ]
        c_cat = Fraction(0)
        lhs = Fraction(0)
        for group in groups:
            coeff = [rng.choice(values) for _ in catalogue]
            c_cat = max(c_cat, dot(coeff, coeff))
            q = [
                sum(
                    (coeff[k] * catalogue[k][u] for k in range(len(catalogue))),
                    Fraction(0),
                )
                for u in range(n)
            ]
            a = Fraction(2, len(group)) * sum((q[u] for u in group), Fraction(0))
            lhs += a * a
        rhs = 4 * c_cat * sum((dot(q, q) for q in catalogue), Fraction(0))
        assert lhs <= rhs


def check_persistent_child_count_and_scale() -> None:
    for r in range(2, 8):
        for n in (1, 2, 7, 31):
            total = comb(r * n, 2)
            persistent = comb(n, 2)
            new = total - persistent
            assert new >= 0
            eta = Fraction(1, n + 19)
            per_entry_square = eta / (r * r * n * n)
            assert new * per_entry_square <= eta

            # An entrywise error delta on every persistent edge needs a
            # total square audit; fixed delta does not disappear.
            delta2 = Fraction(1, max(1, n))
            persistent_error = persistent * delta2
            if n >= 7:
                assert persistent_error >= 1


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**j for j, bit in enumerate(word))


def check_complement_midpoint_and_energy() -> None:
    for d in range(1, 9):
        words = tuple(product((0, 1), repeat=d))
        times = tuple(word_time(word) for word in words)
        n = len(words)
        c_d = sum(3**j for j in range(d))

        gaps: list[int] = []
        for word in words:
            if word[-1] != 0:
                continue
            other = tuple(1 - bit for bit in word)
            s = word_time(word)
            t = word_time(other)
            g = t - s
            assert t == c_d - s
            assert g == c_d - 2 * s > 0
            gaps.append(g)

            # Fixed-mark gauge.
            assert (g - c_d) % 2 == 0
            assert (g - c_d) // 2 == -s
            assert s + (g - c_d) // 2 == 0

            # Doubled-time midpoint gauge.
            s_tilde = 2 * s
            t_tilde = 2 * t
            g_tilde = t_tilde - s_tilde
            assert g_tilde == 2 * g
            assert g_tilde % 2 == 0
            assert -s_tilde + c_d == g_tilde // 2
            assert s_tilde + g_tilde // 2 == c_d

        assert len(gaps) == n // 2
        assert len(gaps) == len(set(gaps))

        difference_counts = Counter(a - b for a in times for b in times)
        additive_energy = sum(count * count for count in difference_counts.values())
        assert additive_energy == 6**d
        assert Fraction(additive_energy, n**3) == Fraction(3, 4) ** d


def check_centered_collision_warning() -> None:
    # A centered sign f has a noncentered collided square f*f=1.
    mean_f = Fraction((-1) + 1, 2)
    mean_square = Fraction(1 + 1, 2)
    assert mean_f == 0
    assert mean_square == 1


def check_order_threshold() -> None:
    for r0 in range(4, 20):
        for q in range(1, 9):
            licensed = 2 * q + 1 < r0
            if licensed:
                assert 2 * q + 1 <= r0 - 1
            else:
                assert 2 * q + 1 >= r0


def check_scope_text() -> None:
    primary = " ".join(PRIMARY.read_text(encoding="utf-8").split())
    audit = " ".join(AUDIT.read_text(encoding="utf-8").split())
    required_primary = (
        "original-base physical orbit-template",
        "persistent-child compatibility",
        "does not imply that `V_d`",
        "product of centered factors at one collided time need not be centered",
        "depth-independent midpoint template",
        "start, gap and mark gauges must be audited jointly",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    required_audit = (
        "PASS WITH BINDING TYPING QUALIFICATIONS",
        "Two-point covariance inheritance of `m_d` does not imply higher-order mixing",
        "Persistent child",
        "Hereditary resonance partition",
        "Centered separated composite",
        "Depth-independent midpoint gauge",
        "not a closure of the origin gate",
        "No affirmative universal multiple-mixing proof",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    forbidden = (
        "physical degree alone licenses mixing through order",
        "persistent-child identity is automatic",
        "midpoint resonance is an R-425 graph counterexample",
        "universal multiple mixing; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in primary
        assert phrase not in audit


def main() -> None:
    check_dependencies()
    check_block_gram_recursion()
    check_fixed_catalogue_bound()
    check_persistent_child_count_and_scale()
    check_complement_midpoint_and_energy()
    check_centered_collision_warning()
    check_order_threshold()
    check_scope_text()
    print("R776 fixed-degree thin-gap hostile audit checks: PASS")


if __name__ == "__main__":
    main()
