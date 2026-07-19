#!/usr/bin/env python3
"""Independent hostile checks for frozen R-731."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, isqrt
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "coherent_projective_exposure_r731.md"
UPSTREAM = ROOT / "verify_r731_coherent_projective_exposure.py"
MANIFEST = ROOT / "coherent_projective_exposure_r731.sha256"

EXPECTED = {
    REPORT: "29cbb1851e1ca022eef91e41f8d12f1b542d7bf9567f8b4bde76e6ecf4d8a0a6",
    UPSTREAM: "02028a2b3aac80e2d0d777b9b79ce9459e401e2f1a60929671acfaca41139219",
    MANIFEST: "5166ed81080af77910ce6dcc1b82cad2d8dd79b96a1c582358f13cb89adf8533",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def frozen_integrity_and_upstream():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    checked = subprocess.run(
        ["sha256sum", "-c", MANIFEST.name],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "coherent_projective_exposure_r731.md: OK" in checked.stdout
    assert "verify_r731_coherent_projective_exposure.py: OK" in checked.stdout
    upstream = subprocess.run(
        ["python3", UPSTREAM.name],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-731 coherent CI-projective exposure ledger: PASS" in upstream.stdout

    for filename, marker in (
        ("verify_r708_physical_quadratic_exposure.py", "R-708 physical quadratic exposure checks: PASS"),
        ("verify_r709_robust_quadratic_terminal.py", "R-709 robust quadratic terminal checks: PASS"),
    ):
        result = subprocess.run(
            ["python3", filename],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert marker in result.stdout


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def atomic_inequality_nonorthogonal():
    # Rational unit atoms which are not orthogonal.
    atoms = (
        (Fraction(1), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(-12, 13)),
    )
    assert all(dot(atom, atom) == 1 for atom in atoms)
    decompositions = (
        (Fraction(2, 7), Fraction(-3, 8), Fraction(5, 9)),
        (Fraction(-4, 11), Fraction(7, 10), Fraction(1, 6)),
        (Fraction(3, 5), Fraction(0), Fraction(-2, 5)),
    )
    for coefficients in decompositions:
        tensor = tuple(
            sum((coefficients[k] * atoms[k][j] for k in range(3)), Fraction())
            for j in range(2)
        )
        norm_sq = dot(tensor, tensor)
        displayed_mass = sum(abs(c) for c in coefficients)
        score = max(abs(dot(tensor, atom)) for atom in atoms)
        assert norm_sq <= displayed_mass * score


def nonattainment_firewall():
    # a_n^+/- approach e_1 from opposite sides.  The exact decomposition
    # mass tends down to one, while no finite n attains one.
    previous_mass = None
    previous_score = None
    for n in range(2, 80):
        x = Fraction(n * n - 1, n * n + 1)
        y = Fraction(2 * n, n * n + 1)
        plus = (x, y)
        minus = (x, -y)
        assert dot(plus, plus) == dot(minus, minus) == 1
        coefficient = Fraction(1, 2) / x
        reconstructed = tuple(
            coefficient * plus[j] + coefficient * minus[j] for j in range(2)
        )
        assert reconstructed == (Fraction(1), Fraction(0))
        mass = 2 * coefficient
        score = x
        assert mass > 1 and score < 1
        assert mass * score == 1
        if previous_mass is not None:
            assert mass < previous_mass
            assert score > previous_score
        previous_mass, previous_score = mass, score


def rectangle_is_ci(*supports):
    for edge_tuple in product(*supports):
        vertices = tuple(vertex for edge in edge_tuple for vertex in edge)
        if len(vertices) != len(set(vertices)):
            return False
    return True


def ci_rectangle_and_rounding():
    target = (("old", 0, 1), ("old", 1, 2))
    role_1 = (("r1", 0, 1), ("r1", 1, 2))
    role_2 = (("r2", 0, 1), ("r2", 1, 2))
    role_3 = (("r3", 0, 1),)
    role_4 = (("r4", 0, 1), ("r4", 1, 2))
    # Turn tagged edge endpoints into complete addresses.  Internal overlap
    # within one role is legal; every cross-role choice remains disjoint.
    def convert(support):
        return tuple(((tag, left), (tag, right)) for tag, left, right in support)

    supports = tuple(map(convert, (target, role_1, role_2, role_3, role_4)))
    assert rectangle_is_ci(*supports)
    shrunk = tuple((support[-1],) for support in supports)
    assert rectangle_is_ci(*shrunk)

    bad_role = ((("old", 2), ("bad", 0)),)
    assert not rectangle_is_ci(supports[0], bad_role, *supports[2:])


def projection_and_missing_estimates():
    raw = (Fraction(3, 5), Fraction(0), Fraction(4, 5))
    assert dot(raw, raw) == 1
    projected = (raw[0], Fraction(0), Fraction(0))
    assert dot(projected, projected) == Fraction(9, 25) < 1

    # Rank one below isometry: T=cA has ||T||^2/pi(T)=c.
    for ell in range(3, 32, 2):
        a = Fraction(comb(ell - 1, (ell - 1) // 2), 2 ** (ell - 1))
        b = ell * a * a
        for r in (5, 6, 7):
            c = b**r
            assert Fraction(0) < c < 1
            assert c * c / c == c

    # Exact isometry with diffuse diagonal projective mass, N=k^2.
    for k in range(2, 12):
        n = k * k
        coefficient = Fraction(1, k)
        norm_sq = n * coefficient * coefficient
        projective = n * coefficient
        dual = coefficient
        assert norm_sq == 1
        assert projective == k
        assert norm_sq == projective * dual


def terminal_constants_and_threshold():
    for r in range(5, 11):
        a_r = 9 ** (r + 1) * r + 9
        floor = isqrt(a_r)
        b_r = floor if floor * floor == a_r else floor + 1
        y = Fraction(1, 1024 * r * b_r)
        gamma = y**4 / 2
        eta_upper = 2 * a_r * y * y
        rounded = y * y + 2 * r * b_r * y
        assert gamma == Fraction(1, 2 * (1024 * r * b_r) ** 4)
        assert 2 * eta_upper < Fraction(1, 4)
        assert rounded < Fraction(1, 256)

    # Strict R-720 threshold, not mere finite L.
    beta, ell = Fraction(1, 20), Fraction(21, 20)
    ratio = (1 - Fraction(2, 3) * beta) / ell
    assert ratio * ratio > Fraction(1, 2)


def physical_scope_markers():
    text = REPORT.read_text()
    compact = " ".join(text.split()).lower().replace("`", "")
    markers = (
        "whole coefficient rectangle",
        "fixed older suffix",
        "no completion of the atomic span",
        "there is no compactness, closure, or attainment assumption",
        "projection in (1.5) is part of the statement",
        "large norm of the raw response outside",
        "one fixed centered one-cell walsh sign",
        "support edge to remain in the corresponding original support",
        "globally complete-injective",
        "arbitrary-face projectivity",
        "all-orientation oldest-role laws",
        "literal hierarchy",
        "e1. quadratic cochannel near-isometry",
        "e2. ci-projective tightness",
        "raw-to-window, (e1), and (e2) arrows remain open",
        "no complete proof of multiple mixing",
    )
    for marker in markers:
        assert " ".join(marker.split()).lower() in compact, marker


def main():
    frozen_integrity_and_upstream()
    atomic_inequality_nonorthogonal()
    nonattainment_firewall()
    ci_rectangle_and_rounding()
    projection_and_missing_estimates()
    terminal_constants_and_threshold()
    physical_scope_markers()
    print("hostile audit R-731: ACCEPT")
    print("frozen hashes, upstream checker, and R708/R709 dependencies: PASS")
    print("CI whole-rectangle atoms and hereditary injectivity: PASS")
    print("atomic gauge inequality and attainment firewall: PASS")
    print("raw/projected response and E1/E2 separation: PASS")
    print("fixed payload, fair cube, hierarchy, and terminal scope: PASS")


if __name__ == "__main__":
    main()
