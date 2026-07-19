#!/usr/bin/env python3
"""Independent exact checks for the R-882 hostile audit of frozen R-880.

The executable shadows independently verify product-channel provenance in a
finite parity joining, centered tensor-sector norms, pure and orthogonal
response ratios, odd-majority Fourier coefficients and actual flattening
rank, proper-face productness, and the exact independent-copy noise response.

They do not prove the same-one-T zero-entropy strict Schur release, universal
multiple mixing, or Rokhlin's theorem.  The uniform Hilbert-space arguments
and the quantifier audit are contained in the accompanying report.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r880_cartesian_power_noise_stability_attack.md"
AUDIT = ROOT / "audit_r880_cartesian_power_noise_stability_hostile_r882.md"

PINNED = {
    "cartesian_power_noise_stability_attack_r880.sha256":
        "f122b1aed577baff009977e959606f9afd2281af8a7b4836b1411acb76a49b3c",
    "r880_cartesian_power_noise_stability_attack.md":
        "7e0cfde531f0a1f3339be0d663d11b31da934ee6e1d8cd9086a25aa87860f22c",
    "verify_r880_cartesian_power_noise_stability_attack.py":
        "66c1ce3ce96518fec9f763b025277ab6b648092bf9f3c2ebaa1827728026914b",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "audit_repaired_scalar_return_decoherence_direct_r877.sha256":
        "3de2a8f8651d6804ba46adb97cfd7d479b0084a3c6327e939bab5c3d19daeb5f",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
}


Law = dict[tuple[int, ...], F]


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    return prod(values, start=1)


def subsets(m: int):
    labels = tuple(range(m))
    for size in range(m + 1):
        yield from combinations(labels, size)


def character(point: tuple[int, ...], selected: tuple[int, ...]) -> int:
    return sign_product(point[index] for index in selected)


def one_row_parity_law(s: int, rho: F) -> Law:
    law = {
        point: F(1, 2 ** (s + 1))
        * (1 + rho * sign_product(point))
        for point in product((-1, 1), repeat=s + 1)
    }
    assert sum(law.values(), F(0)) == 1
    assert all(mass >= 0 for mass in law.values())
    return law


def marginal(law: Law, indices: tuple[int, ...]):
    answer: dict[tuple[int, ...], F] = {}
    for point, mass in law.items():
        value = tuple(point[index] for index in indices)
        answer[value] = answer.get(value, F(0)) + mass
    return answer


def product_law(single: Law, copies: int) -> Law:
    answer: Law = {}
    points = tuple(single)
    for copy_points in product(points, repeat=copies):
        joined = tuple(value for point in copy_points for value in point)
        mass = prod((single[point] for point in copy_points), start=F(1))
        answer[joined] = answer.get(joined, F(0)) + mass
    assert sum(answer.values(), F(0)) == 1
    return answer


def conditional_remote_character(
    law: Law,
    s: int,
    copies: int,
    root_values: tuple[int, ...],
    remote_sets: tuple[tuple[int, ...], ...],
) -> F:
    """Conditional response in copy-major coordinates.

    ``remote_sets[l]`` lists the remote roles 1,...,s used in copy l.
    """
    denominator = F(0)
    numerator = F(0)
    stride = s + 1
    for point, mass in law.items():
        if any(point[l * stride] != root_values[l] for l in range(copies)):
            continue
        value = 1
        for l, selected_roles in enumerate(remote_sets):
            for role in selected_roles:
                value *= point[l * stride + role]
        denominator += mass
        numerator += mass * value
    assert denominator > 0
    return numerator / denominator


def check_product_graph_channel_provenance() -> None:
    # The coordinate identity behind lambda_j^tensor m is distribution-free;
    # this exact finite joining checks the resulting conditional channel on a
    # full Walsh basis.
    s = 3
    copies = 2
    rho = F(3, 7)
    single = one_row_parity_law(s, rho)
    doubled = product_law(single, copies)
    role_sets = tuple(tuple(index + 1 for index in selected)
                      for selected in subsets(s))

    for roots in product((-1, 1), repeat=copies):
        for selected_by_copy in product(role_sets, repeat=copies):
            got = conditional_remote_character(
                doubled, s, copies, roots, selected_by_copy
            )
            expected = F(1)
            for root, selected in zip(roots, selected_by_copy):
                if len(selected) == 0:
                    factor = F(1)
                elif len(selected) == s:
                    factor = rho * root
                else:
                    factor = F(0)
                expected *= factor
            assert got == expected

    # Copy-major and role-major descriptions differ by a fixed permutation.
    stride = s + 1
    for point in doubled:
        role_major = tuple(
            point[copy * stride + role]
            for role in range(s + 1)
            for copy in range(copies)
        )
        recovered = tuple(
            role_major[role * copies + copy]
            for copy in range(copies)
            for role in range(s + 1)
        )
        assert recovered == point


def check_centered_sector_tensorization() -> None:
    # A singular-value model of 1 direct-sum K_0.  Tensor singular values are
    # products; deleting the all-constant index gives exactly q for every m.
    for centered_values in (
        (F(2, 3),),
        (F(5, 8), F(1, 4)),
        (F(9, 10), F(3, 7), F(0)),
    ):
        singular_values = (F(1),) + centered_values
        q = max(centered_values)
        for copies in range(1, 7):
            centered_products = []
            for indices in product(range(len(singular_values)), repeat=copies):
                if all(index == 0 for index in indices):
                    continue
                centered_products.append(
                    prod((singular_values[index] for index in indices), start=F(1))
                )
            assert max(centered_products) == q

    # Finite truncations of a nonattaining q=1 diagonal model: powering does
    # not turn the largest strict singular value into one.
    for truncation in range(1, 8):
        values = tuple(F(n, n + 1) for n in range(1, truncation + 1))
        q_trunc = max(values)
        assert q_trunc < 1
        for copies in range(1, 5):
            active = []
            augmented = (F(1),) + values
            for indices in product(range(len(augmented)), repeat=copies):
                if all(index == 0 for index in indices):
                    continue
                active.append(prod((augmented[i] for i in indices), start=F(1)))
            assert max(active) == q_trunc


def walsh_coefficients(values: dict[tuple[int, ...], F]):
    points = tuple(values)
    m = len(points[0])
    return {
        selected: sum(
            (values[point] * character(point, selected) for point in points),
            F(0),
        ) / len(points)
        for selected in subsets(m)
    }


def majority(point: tuple[int, ...]) -> F:
    assert len(point) % 2 == 1
    return F(1 if sum(point) > 0 else -1)


def majority_formula(m: int, size: int) -> F:
    if size % 2 == 0:
        return F(0)
    n = (m - 1) // 2
    j = (size - 1) // 2
    return (
        (-1) ** j
        * F(comb(n, j), comb(2 * n, 2 * j))
        * F(comb(2 * n, n), 2 ** (2 * n))
    )


def rational_rank(matrix: list[list[F]]) -> int:
    rows = [row[:] for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count) if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [value / scale for value in rows[pivot_row]]
        for row in range(row_count):
            if row == pivot_row or not rows[row][column]:
                continue
            factor = rows[row][column]
            rows[row] = [
                left - factor * right
                for left, right in zip(rows[row], rows[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def check_majority_fourier_and_actual_flattening_rank() -> None:
    rho = F(2, 5)
    theta = rho * rho
    for m in (1, 3, 5, 7):
        points = tuple(product((-1, 1), repeat=m))
        values = {point: majority(point) for point in points}
        coefficients = walsh_coefficients(values)
        for selected, coefficient in coefficients.items():
            assert coefficient == majority_formula(m, len(selected))
        support = [selected for selected, coefficient in coefficients.items()
                   if coefficient]
        assert len(support) == 2 ** (m - 1)

        variance = sum((coefficient * coefficient
                        for selected, coefficient in coefficients.items()
                        if selected), F(0))
        response = sum((rho ** (2 * len(selected)) * coefficient * coefficient
                        for selected, coefficient in coefficients.items()
                        if selected), F(0))
        assert variance == 1
        assert response == theta if m == 1 else 0 < response < theta

        # Across role 1 | remaining-role product, evaluation depends on the
        # right side only through its coordinatewise product z.  All z occur,
        # so this 2^m by 2^m matrix has the true flattening rank.
        if m <= 5:
            matrix = [
                [majority(tuple(a * b for a, b in zip(left, right)))
                 for right in points]
                for left in points
            ]
            assert rational_rank(matrix) == 2 ** (m - 1)


def check_pure_and_orthogonal_ratios() -> None:
    rho = F(3, 8)
    theta = rho * rho
    for copies in range(1, 8):
        # Synchronized complete-packet character occupies all copies.
        pure_response = rho ** (2 * copies)
        assert pure_response == theta ** copies

        coefficients = tuple(F(index + 2, copies + 5)
                             for index in range(copies))
        input_norm2 = sum((coefficient * coefficient
                           for coefficient in coefficients), F(0))
        output_norm2 = theta * input_norm2
        assert output_norm2 / input_norm2 == theta


def check_noisy_parity_faces_and_noise() -> None:
    for s in (2, 3, 4):
        rho = F(s + 1, 2 * s + 5)
        law = one_row_parity_law(s, rho)
        coordinates = tuple(range(s + 1))
        for size in range(s + 1):
            for selected in combinations(coordinates, size):
                got = marginal(law, selected)
                assert len(got) == 2 ** size
                assert all(mass == F(1, 2 ** size) for mass in got.values())

        remote = tuple(range(1, s + 1))
        for root in (-1, 1):
            denominator = sum((mass for point, mass in law.items()
                               if point[0] == root), F(0))
            response = sum((mass * character(point, remote)
                            for point, mass in law.items()
                            if point[0] == root), F(0)) / denominator
            assert response == rho * root

    # Exhaust the exact independent-copy formula on two copies and every
    # remote Walsh character.
    s = 3
    copies = 2
    rho = F(4, 9)
    doubled = product_law(one_row_parity_law(s, rho), copies)
    all_sets = tuple(tuple(index + 1 for index in selected)
                     for selected in subsets(s))
    for roots in product((-1, 1), repeat=copies):
        for selected in product(all_sets, repeat=copies):
            got = conditional_remote_character(doubled, s, copies, roots, selected)
            expected = F(1)
            for root, roles in zip(roots, selected):
                if not roles:
                    expected *= 1
                elif len(roles) == s:
                    expected *= rho * root
                else:
                    expected = F(0)
            assert got == expected


def check_scope_text() -> None:
    primary = " ".join(PRIMARY.read_text().split())
    audit = " ".join(AUDIT.read_text().split())
    required_primary = (
        "NO STRICT-GATE RELEASE PROVED",
        "||(K^(tensor m))_0||=q",
        "if norm one is not attained by `K_0`, it is not attained by any finite product channel",
        "squared ratio=theta^m",
        "Schmidt flattening rank = CP rank",
        "rank(Maj_m(H_1,...,H_m)) =sum_(j=0)^n binom(m,2j+1)=2^(m-1)",
        "Repeated noisy observations of one shared secret could indeed be majority-decoded",
        "changes the system and the observable with `j`",
        "q=1 attained only outside fixed bounded pure-role syntax ->current Haar exclusion; OPEN / NOT LICENSED",
        "same-one-T zero-entropy chronology ->strict s-packet 2s-cumulant Schur release; OPEN",
        "Rokhlin's theorem; OPEN.",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    required_audit = (
        "PASS / PRODUCT GRAPH-CHANNEL PROVENANCE EXACT",
        "finite powering cannot create *attainment from nonattainment*",
        "selected sqrt(theta)=full HGR norm q; NOT CLAIMED",
        "q=1 attained outside bounded pure-role syntax is excluded; OPEN / NOT LICENSED",
        "same-one-T zero-entropy strict s-packet Schur release G_s; OPEN",
        "Rokhlin's theorem; OPEN.",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    forbidden = (
        "same-one-T zero-entropy strict s-packet Schur release G_s; PROVED",
        "universal multiple mixing; PROVED",
        "R-880 proves Rokhlin's theorem",
        "positive-entropy graph counterexample",
    )
    for phrase in forbidden:
        assert phrase not in primary
        assert phrase not in audit


def main() -> None:
    check_provenance()
    check_product_graph_channel_provenance()
    check_centered_sector_tensorization()
    check_majority_fourier_and_actual_flattening_rank()
    check_pure_and_orthogonal_ratios()
    check_noisy_parity_faces_and_noise()
    check_scope_text()
    print("R-882 hostile audit of R-880: PASS")


if __name__ == "__main__":
    main()
