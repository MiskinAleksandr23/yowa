#!/usr/bin/env python3
"""Independent exact checks for the R-886 hostile audit of frozen R-883.

The executable verifies frozen provenance, proper-face disintegration in a
finite strict parity channel, the shared-root relative-product LLN and response
ratio, actual ambient flattening rank, finite-majority rank/error, and the
common/private exchangeable firewall with a parameter set independent of the
primary checker.

It does not computationally prove the infinite-dimensional triangular WOT
selection, the open finite-pure-attainment gate, the strict same-one-T Schur
release, universal multiple mixing, or Rokhlin's theorem.  Those quantifiers
and the exact repair request are audited in the accompanying report.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r883_shared_source_replica_purification_attack.md"
AUDIT = ROOT / "audit_r883_shared_source_replica_purification_hostile_r886.md"

PINNED = {
    "shared_source_replica_purification_attack_r883.sha256":
        "ba3202296843beaeb388f9ba22d847d0eff71ee679c150ca6496454b2b63d18e",
    "r883_shared_source_replica_purification_attack.md":
        "c9d438730120b636a1c8ca5d77a0a3802b07f1221185c17fcdcf6367dddbb319",
    "verify_r883_shared_source_replica_purification_attack.py":
        "b27f78a0688aad4613344c5100643a9bf5467cc4413f7d919c39ec5ebfdf7b1c",
    "physical_replica_invariant_secret_unification_audited_r812.sha256":
        "d7c88e0ab11f407a7bd7d26296b6ceccb598cf1d06a6af1a266989ad0c59eb3a",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    return prod(values, start=1)


def subsets(labels: tuple[int, ...]):
    for size in range(len(labels) + 1):
        yield from combinations(labels, size)


def row_kernel(s: int, rho: F, root: int):
    """Strict top-parity kernel P_x on s fair remote signs."""
    answer = {
        row: F(1 + rho * root * sign_product(row), 2**s)
        for row in product((-1, 1), repeat=s)
    }
    assert sum(answer.values(), F(0)) == 1
    assert all(mass > 0 for mass in answer.values())
    return answer


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_one_row_proper_faces() -> None:
    s = 4
    rho = F(3, 8)
    labels = tuple(range(s))
    for root in (-1, 1):
        kernel = row_kernel(s, rho, root)
        for selected in subsets(labels):
            got = marginal(kernel, selected)
            if len(selected) < s:
                assert len(got) == 2 ** len(selected)
                assert all(value == F(1, 2 ** len(selected))
                           for value in got.values())
            else:
                parity_mean = sum(
                    (mass * sign_product(row)
                     for row, mass in kernel.items()),
                    F(0),
                )
                assert parity_mean == rho * root


def relative_product_law(s: int, rows: int, rho: F):
    answer = {}
    for root in (-1, 1):
        kernel = row_kernel(s, rho, root)
        row_points = tuple(kernel)
        for chosen_rows in product(row_points, repeat=rows):
            mass = F(1, 2) * prod(
                (kernel[row] for row in chosen_rows), start=F(1)
            )
            point = (root,) + tuple(
                value for row in chosen_rows for value in row
            )
            answer[point] = answer.get(point, F(0)) + mass
    assert sum(answer.values(), F(0)) == 1
    return answer


def packet(point: tuple[int, ...], s: int, row: int) -> int:
    start = 1 + row * s
    return sign_product(point[start:start + s])


def check_relative_product_lln_and_face_disintegration() -> None:
    s = 3
    rho = F(3, 7)
    theta = rho * rho
    for rows in range(1, 5):
        law = relative_product_law(s, rows, rho)

        average = lambda point: sum(
            (F(packet(point, s, row)) for row in range(rows)), F(0)
        ) / rows
        norm2 = sum(
            (mass * average(point) ** 2 for point, mass in law.items()),
            F(0),
        )
        assert norm2 == theta + (1 - theta) / rows

        for root in (-1, 1):
            denominator = sum(
                (mass for point, mass in law.items() if point[0] == root),
                F(0),
            )
            conditional_average = sum(
                (mass * average(point)
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            conditional_error = sum(
                (mass * (average(point) - rho * root) ** 2
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            assert conditional_average == rho * root
            assert conditional_error == (1 - theta) / rows

        assert theta / norm2 < 1

        # Disintegrated face {role 1}: all replicas have law mu^rows.
        left_indices = tuple(1 + row * s for row in range(rows))
        left = marginal(law, left_indices)
        assert len(left) == 2**rows
        assert all(value == F(1, 2**rows) for value in left.values())

        # Disintegrated face {roles 2,...,s}: its m replicas have full
        # product law mu^(m(s-1)), not merely one-coordinate marginals.
        right_indices = tuple(
            1 + row * s + role
            for row in range(rows)
            for role in range(1, s)
        )
        right = marginal(law, right_indices)
        right_size = rows * (s - 1)
        assert len(right) == 2**right_size
        assert all(value == F(1, 2**right_size)
                   for value in right.values())


def rational_rank(matrix: list[list[F]]) -> int:
    rows = [row[:] for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count)
             if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        value = rows[pivot_row][column]
        rows[pivot_row] = [entry / value for entry in rows[pivot_row]]
        for row in range(row_count):
            if row == pivot_row or not rows[row][column]:
                continue
            scale = rows[row][column]
            rows[row] = [
                left - scale * right
                for left, right in zip(rows[row], rows[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def check_actual_average_flattening_rank() -> None:
    # A_m(left,right) on the ambient product of the role-1 supercoordinate
    # and the complementary (s-1)-role supercoordinate.
    s = 3
    for rows in range(1, 5):
        left_points = tuple(product((-1, 1), repeat=rows))
        right_points = tuple(product((-1, 1), repeat=rows * (s - 1)))
        matrix = []
        for left in left_points:
            matrix_row = []
            for right in right_points:
                value = F(0)
                for row in range(rows):
                    start = row * (s - 1)
                    value += F(left[row] * sign_product(
                        right[start:start + s - 1]
                    ), rows)
                matrix_row.append(value)
            matrix.append(matrix_row)
        assert rational_rank(matrix) == rows


def majority(values: tuple[int, ...]) -> int:
    assert len(values) % 2 == 1
    return 1 if sum(values) > 0 else -1


def walsh_coefficient(rows: int, selected: tuple[int, ...]) -> F:
    return sum(
        (F(majority(point) * sign_product(point[index]
                                          for index in selected), 2**rows)
         for point in product((-1, 1), repeat=rows)),
        F(0),
    )


def check_finite_majority_scope_and_rank() -> None:
    rho = F(1, 4)
    for rows in (1, 3, 5, 7):
        support = []
        for selected in subsets(tuple(range(rows))):
            coefficient = walsh_coefficient(rows, selected)
            assert bool(coefficient) == (len(selected) % 2 == 1)
            if coefficient:
                support.append(selected)
        assert len(support) == 2 ** (rows - 1)

        # Every finite noisy packet pattern has positive likelihood under
        # both root signs, so this particular model has no finite exact root
        # decoder.  This does not assert the universal nonexistence defect.
        for observed in product((-1, 1), repeat=rows):
            for root in (-1, 1):
                likelihood = prod(
                    (F(1 + rho * root * value, 2)
                     for value in observed),
                    start=F(1),
                )
                assert likelihood > 0

        bad_threshold = (rows + 1) // 2
        error = sum(
            (F(comb(rows, bad), 1)
             * F(1 - rho, 2) ** bad
             * F(1 + rho, 2) ** (rows - bad)
             for bad in range(bad_threshold, rows + 1)),
            F(0),
        )
        assert 0 < error < F(1, 2)


def biased_sign_mass(value: int, mean: F) -> F:
    return F(1 + mean * value, 2)


def common_private_law(s: int, rows: int, rho: F, kappa: F):
    """Root cell (A,B); row cells (U,V), with hidden common top sign C."""
    law = {}
    fair_count = 3 + 2 * rows * (s - 1)
    for fair in product((-1, 1), repeat=fair_count):
        root_a, root_b, hidden_c = fair[:3]
        cursor = 3
        pads = []
        for _ in range(rows):
            us = fair[cursor:cursor + s - 1]
            cursor += s - 1
            vs = fair[cursor:cursor + s - 1]
            cursor += s - 1
            pads.append((us, vs))
        for noises in product((-1, 1), repeat=2 * rows):
            mass = F(1, 2**fair_count)
            cells = [(root_a, root_b)]
            for row in range(rows):
                d = noises[2 * row]
                e = noises[2 * row + 1]
                mass *= biased_sign_mass(d, rho)
                mass *= biased_sign_mass(e, kappa)
                us, vs = pads[row]
                u_last = root_a * d * sign_product(us)
                v_last = hidden_c * e * sign_product(vs)
                cells.extend(zip(us + (u_last,), vs + (v_last,)))
            point = tuple(cells)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def component_packet(point, s: int, row: int, component: int) -> int:
    start = 1 + row * s
    return sign_product(
        point[start + offset][component] for offset in range(s)
    )


def check_common_private_directing_firewall() -> None:
    s = 2
    rows = 3
    rho = F(1, 4)
    kappa = F(2, 5)
    law = common_private_law(s, rows, rho, kappa)
    labels = tuple(range(1 + s * rows))

    for size in range(s + 1):
        for selected in combinations(labels, size):
            got = marginal(law, selected)
            assert len(got) == 4**size
            assert all(value == F(1, 4**size) for value in got.values())

    for root in product((-1, 1), repeat=2):
        denominator = sum(
            (mass for point, mass in law.items() if point[0] == root), F(0)
        )
        assert denominator == F(1, 4)
        for row in range(rows):
            selected_mean = sum(
                (mass * component_packet(point, s, row, 0)
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            hidden_mean = sum(
                (mass * component_packet(point, s, row, 1)
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            assert selected_mean == rho * root[0]
            assert hidden_mean == 0

        for first, second in combinations(range(rows), 2):
            selected_cross = sum(
                (mass
                 * component_packet(point, s, first, 0)
                 * component_packet(point, s, second, 0)
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            hidden_cross = sum(
                (mass
                 * component_packet(point, s, first, 1)
                 * component_packet(point, s, second, 1)
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / denominator
            assert selected_cross == rho * rho
            assert hidden_cross == kappa * kappa

    # Directing selected mean rho*A has exactly the norm of its root
    # conditional mean.  The hidden directing mean kappa*C has nonzero norm
    # but zero conditional mean over the marked root (A,B).
    selected_norm2 = sum(
        (F((rho * a) ** 2, 8)
         for a, _b, _c in product((-1, 1), repeat=3)),
        F(0),
    )
    hidden_norm2 = sum(
        (F((kappa * c) ** 2, 8)
         for _a, _b, c in product((-1, 1), repeat=3)),
        F(0),
    )
    assert selected_norm2 == rho * rho
    assert hidden_norm2 == kappa * kappa

    for observed in product((-1, 1), repeat=rows):
        for root_a in (-1, 1):
            mass = sum(
                (weight for point, weight in law.items()
                 if point[0][0] == root_a
                 and tuple(component_packet(point, s, row, 0)
                           for row in range(rows)) == observed),
                F(0),
            )
            assert mass > 0


def check_scope_and_repair_request() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()

    # The audit intentionally freezes and identifies the two old ambiguous
    # claims; a repaired primary must remove or qualify them.
    assert "purify the strict response only at infinite rank" in primary
    assert "NO FIXED FINITE PURE DECODER /" in primary
    assert "one fixed finite bounded pure-role norm-one decoder;                  OPEN" in primary

    required = (
        "REPAIR REQUIRED",
        "No deeper weak-limit defect was found",
        "(P_x)^A=mu^A",
        "Schmidt rank(A_m)=CP rank(A_m)=m",
        "NO FIXED FINITE PURE DECODER PRODUCED / FINITE-PURE ATTAINMENT OPEN",
        "every proper root/remote marginal product",
        "a pure tensor merely on",
        "strict same-one-T Schur release                                       OPEN",
        "universal multiple mixing / Rokhlin's theorem                         OPEN.",
    )
    for phrase in required:
        assert phrase in audit, phrase

    forbidden = (
        "R-883 proves universal multiple mixing",
        "R-883 proves Rokhlin's theorem",
        "finite-pure attainment                                                PROVED",
        "full directing measure root-measurable                               PASS",
        "strict same-one-T Schur release                                      PROVED",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_provenance()
    check_one_row_proper_faces()
    check_relative_product_lln_and_face_disintegration()
    check_actual_average_flattening_rank()
    check_finite_majority_scope_and_rank()
    check_common_private_directing_firewall()
    check_scope_and_repair_request()
    print("R-886 hostile audit checks: REPAIR REQUIRED (core algebra PASS)")


if __name__ == "__main__":
    main()
