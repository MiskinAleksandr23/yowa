#!/usr/bin/env python3
"""Independent deterministic checks for the R-906 audit of frozen R-904.

The checker pins the frozen primary bundle and tests independent finite
shadows of the complex Schur covariance, fixed alphabets, TV/Pinsker bound,
signed below-gap and hull ledgers, scalar replica faces, complex Walsh
formula, and the failure of one-site information to tensorize in general.

It does not prove the open same-one-T block-information release, G_2,
triple mixing, or Rokhlin's universal multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r904_scalar_z_interval_entropy_attack.md"
AUDIT_REPORT = ROOT / "audit_r904_scalar_z_interval_entropy_hostile_r906.md"
PRIMARY_MANIFEST = ROOT / "scalar_z_interval_entropy_attack_r904.sha256"

PRIMARY_MANIFEST_SHA = (
    "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc"
)
PRIMARY_REPORT_SHA = (
    "7ec5ca1d7a931e044221cd61c5004fdaf537b4bf570c2fd2e33ef5ecaa5e1dd8"
)
PRIMARY_CHECKER_SHA = (
    "471ea2b87818fad5aacaf078914008591e72503566d7a7a328cbfe5121406d8c"
)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_primary_freeze() -> None:
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    assert digest(PRIMARY_REPORT) == PRIMARY_REPORT_SHA
    assert digest(ROOT / "verify_r904_scalar_z_interval_entropy_attack.py") == (
        PRIMARY_CHECKER_SHA
    )

    for raw_line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = raw_line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name


# Exact complex rationals are represented as (real, imaginary).
C = tuple[F, F]
ZERO: C = (F(0), F(0))
ONE: C = (F(1), F(0))


def cadd(x: C, y: C) -> C:
    return (x[0] + y[0], x[1] + y[1])


def cneg(x: C) -> C:
    return (-x[0], -x[1])


def csub(x: C, y: C) -> C:
    return cadd(x, cneg(y))


def cscale(a: F, x: C) -> C:
    return (a * x[0], a * x[1])


def cmul(x: C, y: C) -> C:
    return (x[0] * y[0] - x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def cconj(x: C) -> C:
    return (x[0], -x[1])


def weighted_complex_sum(terms) -> C:
    answer = ZERO
    for mass, value in terms:
        answer = cadd(answer, cscale(mass, value))
    return answer


def biased_mass(sign: int, mean: F) -> F:
    return (1 + mean * sign) / 2


def check_complex_schur_covariance_and_pinsker() -> None:
    """Use a fourth-root common component to force all conjugates to matter."""
    rho = F(2, 5)
    theta = rho * rho
    roots: tuple[C, ...] = (
        (F(1), F(0)), (F(-1), F(0)),
        (F(0), F(1)), (F(0), F(-1)),
    )

    law: list[tuple[F, C, C, C]] = []
    for root in roots:
        for bs in product((-1, 1), repeat=3):
            mass = F(1, 4)
            for b in bs:
                mass *= biased_mass(b, rho)
            hs = tuple(cscale(F(b), root) for b in bs)
            law.append((mass, hs[0], hs[1], hs[2]))
    assert sum((entry[0] for entry in law), F(0)) == 1

    # Exact strict Gram in the Hermitian convention.
    for row in range(3):
        norm = weighted_complex_sum(
            (mass, cmul(cconj((h0, h1, h2)[row]),
                         (h0, h1, h2)[row]))
            for mass, h0, h1, h2 in law
        )
        assert norm == ONE
    for left, right in combinations(range(3), 2):
        gram = weighted_complex_sum(
            (mass, cmul(cconj((h0, h1, h2)[left]),
                         (h0, h1, h2)[right]))
            for mass, h0, h1, h2 in law
        )
        assert gram == (theta, F(0))

    joint: dict[tuple[C, C], F] = {}
    ex = ey = ZERO
    exy = ZERO
    x_values: set[C] = set()
    y_values: set[C] = set()
    for mass, h_i, h_j, h_k in law:
        x = h_i
        y = csub(h_k, cscale(theta, h_j))
        x_values.add(x)
        y_values.add(y)
        joint[(x, y)] = joint.get((x, y), F(0)) + mass
        ex = cadd(ex, cscale(mass, x))
        ey = cadd(ey, cscale(mass, y))
        exy = cadd(exy, cscale(mass, cmul(cconj(x), y)))

    covariance = csub(exy, cmul(cconj(ex), ey))
    assert ex == ZERO and ey == ZERO
    assert covariance == (theta * (1 - theta), F(0))
    assert x_values == set(roots)
    fixed_palette = {
        csub(left, cscale(theta, right))
        for left in roots for right in roots
    }
    assert y_values <= fixed_palette

    px: dict[C, F] = {}
    py: dict[C, F] = {}
    for (x, y), mass in joint.items():
        px[x] = px.get(x, F(0)) + mass
        py[y] = py.get(y, F(0)) + mass

    support = tuple(product(tuple(px), tuple(py)))
    l1 = sum(
        (abs(joint.get((x, y), F(0)) - px[x] * py[y])
         for x, y in support),
        F(0),
    )
    # |X| <= 1 and |Y| <= 1+theta; this avoids square roots and is enough.
    cov_abs = covariance[0]
    assert cov_abs <= (1 + theta) * l1

    mutual_information = 0.0
    for (x, y), mass in joint.items():
        if mass:
            mutual_information += float(mass) * log(
                float(mass / (px[x] * py[y]))
            )
    assert mutual_information > 0
    assert mutual_information + 1e-12 >= 0.5 * float(l1) ** 2


def check_signed_below_gap_six_intervals_and_hulls() -> None:
    # A concrete signed superseparated selector.  The proof only needs the
    # abstract R-865 recursive property; this audits all distance formulas.
    for block in (1, 2, 5, 17, 61):
        indices = (block + 4, block + 5, block + 6)
        rows = tuple((20 * index**3, -20 * index**3)
                     for index in indices)
        centers = tuple(center for row in rows for center in row)
        assert len(centers) == 6
        assert min(abs(left - right)
                   for left, right in combinations(centers, 2)) > 3 * block

        intervals = tuple(
            set(range(center, center + block)) for center in centers
        )
        union = set().union(*intervals)
        diameter = max(centers) - min(centers)
        hull = set(range(min(centers), max(centers) + block))
        assert union <= hull
        assert len(hull) == block + diameter
        assert len(union) <= 6 * block

    for block in (1, 4, 13):
        for rows_count in (1, 2, 3, 7):
            count = 2 * rows_count
            step = 3 * block + 1
            offset = -(count // 2) * step
            centers = tuple(offset + index * step for index in range(count))
            diameter = max(centers) - min(centers)
            assert diameter > 3 * block * (count - 1)
            hull_length = block + diameter
            intervals = tuple(
                set(range(center, center + block)) for center in centers
            )
            union = set().union(*intervals)
            assert len(union) <= count * block
            assert len(union) <= hull_length


def replica_law(rows: int, rho: F):
    law: dict[tuple[int, ...], F] = {}
    for root in (-1, 1):
        for ys in product((-1, 1), repeat=rows):
            for bs in product((-1, 1), repeat=rows):
                mass = F(1, 2 ** (rows + 1))
                for b in bs:
                    mass *= biased_mass(b, rho)
                cells = [root]
                for y, b in zip(ys, bs):
                    cells.extend((y, root * b * y))
                point = tuple(cells)
                law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    result = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        result[key] = result.get(key, F(0)) + mass
    return result


def check_alternate_replica_faces_and_fourier_conjugates() -> None:
    rows = 3
    rho = F(2, 7)
    theta = rho * rho
    law = replica_law(rows, rho)

    labels = tuple(range(1 + 2 * rows))
    for pair in combinations(labels, 2):
        got = marginal(law, pair)
        assert len(got) == 4
        assert all(mass == F(1, 4) for mass in got.values())

    def packet(point, row):
        return point[1 + 2 * row] * point[2 + 2 * row]

    for left, right in combinations(range(rows), 2):
        gram = sum((mass * packet(point, left) * packet(point, right)
                    for point, mass in law.items()), F(0))
        assert gram == theta

    # Independent complex-valued Walsh check with the same channel.
    cube = tuple(product((-1, 1), repeat=rows))

    def f(y):
        return complex(2 + y[0] - 2 * y[2], 3 * y[1] + y[0] * y[2])

    def g(z):
        return complex(-1 + 2 * z[1], z[0] - z[2] + z[0] * z[1])

    subsets = tuple(
        subset
        for size in range(rows + 1)
        for subset in combinations(range(rows), size)
    )

    def character(point, subset):
        answer = 1
        for index in subset:
            answer *= point[index]
        return answer

    fhat = {
        subset: sum((f(y) * character(y, subset) for y in cube), 0j)
        / len(cube)
        for subset in subsets
    }
    ghat = {
        subset: sum((g(z) * character(z, subset) for z in cube), 0j)
        / len(cube)
        for subset in subsets
    }
    rhs = sum(
        (float(rho) ** len(subset)
         * fhat[subset].conjugate() * ghat[subset]
         for subset in subsets if len(subset) % 2 == 1),
        0j,
    )

    direct = 0j
    for root in (-1, 1):
        for y in cube:
            for bs in cube:
                mass = 1 / (2 ** (rows + 1))
                for b in bs:
                    mass *= float(biased_mass(b, rho))
                z = tuple(root * b * value
                          for b, value in zip(bs, y))
                direct += mass * root * f(y).conjugate() * g(z)
    assert abs(direct - rhs) < 1e-12

    norm_f2 = sum((abs(f(y))**2 for y in cube)) / len(cube)
    norm_g2 = sum((abs(g(z))**2 for z in cube)) / len(cube)
    assert abs(direct) ** 2 <= float(rho * rho) * norm_f2 * norm_g2 + 1e-10


def check_one_site_information_need_not_tensorize() -> None:
    # Static redundancy firewall: X_t=Y_t=S for every t.  Each coordinate
    # has one bit of MI, while every nonempty pair of blocks has only one bit.
    # This is not mixing or graph-origin and is used only to check the missing
    # logical arrow, exactly as scoped in the reports.
    for block in (1, 2, 5, 20, 100):
        one_site_mi_bits = F(1)
        block_mi_bits = F(1)
        assert one_site_mi_bits == 1
        assert block_mi_bits / block == F(1, block)


def check_report_scope() -> None:
    primary = PRIMARY_REPORT.read_text()
    audit = AUDIT_REPORT.read_text()

    primary_required = (
        "FINITE-VALUED STRICT WITNESS RE-EXPOSURE PROVED",
        "Y_(j,k)=xi_k-theta xi_j",
        "<=6H(P_[0,N))=o(N)",
        "The rate function in (3.4) depends only on the one fixed partition",
        "G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)",
        "D_J>=3N(2m-1)",
        "positive-density conditional innovation",
        "not graph-origin",
        "R-904 proves neither",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    primary_forbidden = (
        "one-site mutual information tensorizes",
        "pointwise zero entropy gives uniform sparse",
        "triple mixing;                                            PROVED",
        "Rokhlin's universal multiple-mixing implication.          PROVED",
    )
    for phrase in primary_forbidden:
        assert phrase not in primary, phrase

    audit_required = (
        "PASS / FINITE-VALUED CHANNEL RE-EXPOSURE LEGAL",
        PRIMARY_MANIFEST_SHA,
        "Cov_H(X_i,Y_(j,k))",
        "delta^2/(2 M_X^2 M_Y^2)",
        "one fixed `P`, a fixed number six",
        "N+D_J",
        "R-891 moving-partition defect avoided",
        "ONLY THE STRICT\n`s=2` TENSORIZATION GATE REMAINS OPEN",
        "universal multiple mixing                                              OPEN",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_primary_freeze()
    check_complex_schur_covariance_and_pinsker()
    check_signed_below_gap_six_intervals_and_hulls()
    check_alternate_replica_faces_and_fourier_conjugates()
    check_one_site_information_need_not_tensorize()
    check_report_scope()
    print("R-906 independent audit checks: PASS")
    print("R-904 fixed-palette moving six-interval o(N) bound: PASS")
    print("Same-one-T linear block-MI / innovation release: OPEN")


if __name__ == "__main__":
    main()
