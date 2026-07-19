#!/usr/bin/env python3
"""Deterministic exact checks for R-883.

Checks the relative-iid packet LLN, finite noisy-majority firewall, exact
rank growth, and the common/private exchangeable cell construction.

It does not prove the graph triangular-limit lemma computationally, the
finite pure-attainment gate, the strict Schur release, universal multiple
mixing, or Rokhlin's theorem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r883_shared_source_replica_purification_attack.md"

PINNED = {
    "physical_replica_invariant_secret_unification_audited_r812.sha256":
        "d7c88e0ab11f407a7bd7d26296b6ceccb598cf1d06a6af1a266989ad0c59eb3a",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
    "audit_cartesian_power_noise_stability_r882.sha256":
        "220f89187a047c32e30ee7822c380cf6b7c529b53fdbc74cc196ff2eab0ea265",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
    "audit_r883_shared_source_replica_purification_hostile_r886.sha256":
        "6b896173ba4482968cde553a02c3a301e1a120d7d5ee63d36459f5af3e0b8f8b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def biased_sign_mass(value: int, mean: F) -> F:
    return (1 + mean * value) / 2


def noisy_packet_law(rows: int, rho: F):
    """Law of (X,H_1,...,H_rows), H_l=X B_l."""
    law = {}
    for x in (-1, 1):
        for bs in product((-1, 1), repeat=rows):
            mass = F(1, 2)
            for b in bs:
                mass *= biased_sign_mass(b, rho)
            point = (x,) + tuple(x * b for b in bs)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def conditional_moment(law, root, function) -> F:
    denominator = sum((mass for point, mass in law.items()
                       if point[0] == root), F(0))
    numerator = sum((mass * function(point) for point, mass in law.items()
                     if point[0] == root), F(0))
    return numerator / denominator


def check_relative_iid_lln() -> None:
    rho = F(2, 5)
    theta = rho * rho
    for rows in range(1, 9):
        law = noisy_packet_law(rows, rho)
        average = lambda point: sum(point[1:], F(0)) / rows
        norm2 = sum((mass * average(point) ** 2
                     for point, mass in law.items()), F(0))
        expected_norm2 = theta + (1 - theta) / rows
        assert norm2 == expected_norm2

        for x in (-1, 1):
            assert conditional_moment(law, x, average) == rho * x
            residual = conditional_moment(
                law, x, lambda point: (average(point) - rho * x) ** 2
            )
            assert residual == (1 - theta) / rows

        response_ratio2 = theta / norm2
        assert response_ratio2 < 1
        if rows > 1:
            previous = theta / (theta + (1 - theta) / (rows - 1))
            assert response_ratio2 > previous


def strict_role_kernel(s: int, rho: F, root: int):
    """One-row top-parity P_x with every proper remote face product."""
    kernel = {
        row: F(1 + rho * root * prod(row), 2**s)
        for row in product((-1, 1), repeat=s)
    }
    assert sum(kernel.values(), F(0)) == 1
    assert all(mass > 0 for mass in kernel.values())
    return kernel


def tuple_marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_proper_face_disintegration_and_rank_carriers() -> None:
    s = 4
    rows = 3
    rho = F(3, 8)

    # The two faces used in the flattening are product in P_x itself, not
    # merely after averaging over the root.
    for root in (-1, 1):
        kernel = strict_role_kernel(s, rho, root)
        left = tuple_marginal(kernel, (0,))
        right = tuple_marginal(kernel, tuple(range(1, s)))
        assert all(mass == F(1, 2) for mass in left.values())
        assert len(right) == 2 ** (s - 1)
        assert all(mass == F(1, 2 ** (s - 1))
                   for mass in right.values())

    # Form P_x^{tensor_X rows} and verify the full left/right replica
    # carriers mu^rows and mu^(rows*(s-1)).
    law = {}
    for root in (-1, 1):
        kernel = strict_role_kernel(s, rho, root)
        for row_points in product(tuple(kernel), repeat=rows):
            mass = F(1, 2) * prod(
                (kernel[row] for row in row_points), start=F(1)
            )
            point = (root,) + tuple(value for row in row_points
                                    for value in row)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1

    left_indices = tuple(1 + row * s for row in range(rows))
    right_indices = tuple(
        1 + row * s + role
        for row in range(rows)
        for role in range(1, s)
    )
    left = tuple_marginal(law, left_indices)
    right = tuple_marginal(law, right_indices)
    assert len(left) == 2**rows
    assert all(mass == F(1, 2**rows) for mass in left.values())
    assert len(right) == 2 ** (rows * (s - 1))
    assert all(mass == F(1, 2 ** (rows * (s - 1)))
               for mass in right.values())


def majority(values) -> int:
    assert len(values) % 2 == 1
    return 1 if sum(values) > 0 else -1


def check_finite_majority_error() -> None:
    rho = F(1, 3)
    for rows in (1, 3, 5, 7):
        law = noisy_packet_law(rows, rho)
        error = sum((mass for point, mass in law.items()
                     if majority(point[1:]) != point[0]), F(0))
        expected = sum(
            (F(comb(rows, bad), 1)
             * biased_sign_mass(-1, rho) ** bad
             * biased_sign_mass(1, rho) ** (rows - bad)
             for bad in range((rows + 1) // 2, rows + 1)),
            F(0),
        )
        assert error == expected
        assert 0 < error < F(1, 2)

        # All odd Fourier subsets of majority are nonzero, hence the exact
        # packet-role flattening rank is 2^(rows-1).
        points = tuple(product((-1, 1), repeat=rows))
        support = 0
        for size in range(rows + 1):
            selected = tuple(range(size))
            coefficient = sum(
                (F(majority(point) * prod(point[index]
                                          for index in selected),
                   2**rows)
                 for point in points),
                F(0),
            )
            if coefficient:
                support += comb(rows, size)
            assert bool(coefficient) == (size % 2 == 1)
        assert support == 2 ** (rows - 1)


def average_flattening_rank(rows: int) -> int:
    # In the orthonormal replica catalogue, the role-1 | remaining-roles
    # coefficient matrix of the packet average is diagonal on row labels.
    matrix = [[F(1, rows) if i == j else F(0)
               for j in range(rows)] for i in range(rows)]
    rank = 0
    column = 0
    while rank < rows and column < rows:
        pivot = next((r for r in range(rank, rows)
                      if matrix[r][column]), None)
        if pivot is None:
            column += 1
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][column]
        matrix[rank] = [value / scale for value in matrix[rank]]
        for r in range(rows):
            if r == rank:
                continue
            scale = matrix[r][column]
            matrix[r] = [left - scale * right
                         for left, right in zip(matrix[r], matrix[rank])]
        rank += 1
        column += 1
    return rank


def check_average_rank() -> None:
    for rows in range(1, 10):
        assert average_flattening_rank(rows) == rows


def common_private_law(s: int, rows: int, rho: F, kappa: F):
    """Law of cells: root (A,B), then rows of s cells (U,V)."""
    law = {}
    fair_count = 3 + rows * 2 * (s - 1)
    for fair in product((-1, 1), repeat=fair_count):
        a, b, c = fair[:3]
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
            cells = [(a, b)]
            for row in range(rows):
                d = noises[2 * row]
                e = noises[2 * row + 1]
                mass *= biased_sign_mass(d, rho)
                mass *= biased_sign_mass(e, kappa)
                us, vs = pads[row]
                u_last = a * d * prod(us)
                v_last = c * e * prod(vs)
                cells.extend(tuple(zip(us + (u_last,),
                                       vs + (v_last,))))
            point = tuple(cells)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def cell_marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def row_packet(point, s: int, row: int, component: int) -> int:
    start = 1 + row * s
    return prod(point[start + offset][component] for offset in range(s))


def check_common_private_firewall() -> None:
    s = 3
    rows = 2
    rho = F(2, 5)
    kappa = F(1, 3)
    law = common_private_law(s, rows, rho, kappa)
    cell_labels = tuple(range(1 + rows * s))

    # Exhaust the full lower-order cell table.
    for size in range(s + 1):
        for selected in combinations(cell_labels, size):
            got = cell_marginal(law, selected)
            assert len(got) == 4**size
            assert all(mass == F(1, 4**size) for mass in got.values())

    h0 = lambda point: row_packet(point, s, 0, 0)
    h1 = lambda point: row_packet(point, s, 1, 0)
    q0 = lambda point: row_packet(point, s, 0, 1)
    q1 = lambda point: row_packet(point, s, 1, 1)

    assert sum((mass * h0(point) ** 2 for point, mass in law.items()), F(0)) == 1
    assert sum((mass * h0(point) * h1(point)
                for point, mass in law.items()), F(0)) == rho * rho
    assert sum((mass * q0(point) * q1(point)
                for point, mass in law.items()), F(0)) == kappa * kappa

    for root_cell in product((-1, 1), repeat=2):
        denominator = sum((mass for point, mass in law.items()
                           if point[0] == root_cell), F(0))
        assert denominator == F(1, 4)
        eh = sum((mass * h0(point) for point, mass in law.items()
                  if point[0] == root_cell), F(0)) / denominator
        eq0 = sum((mass * q0(point) for point, mass in law.items()
                   if point[0] == root_cell), F(0)) / denominator
        eqq = sum((mass * q0(point) * q1(point)
                   for point, mass in law.items()
                   if point[0] == root_cell), F(0)) / denominator
        assert eh == rho * root_cell[0]
        assert eq0 == 0
        assert eqq == kappa * kappa > 0

    # Every finite H-pattern has positive mass under both A signs, hence it
    # cannot exactly decode A.
    for hs in product((-1, 1), repeat=rows):
        masses = []
        for a in (-1, 1):
            value = sum((mass for point, mass in law.items()
                         if point[0][0] == a
                         and tuple(row_packet(point, s, row, 0)
                                   for row in range(rows)) == hs), F(0))
            masses.append(value)
        assert all(value > 0 for value in masses)


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "FINITE RELATIVE-IID GRAPH REPLICA COMPILER PROVED",
        "NO FIXED FINITE PURE DECODER\nPRODUCED / FINITE-PURE ATTAINMENT OPEN",
        "lambda^(tensor_X m)",
        "theta/[theta+(1-theta)/m] ->1",
        "(P_x)^{\\{1\\}}=mu",
        "(P_x)^{\\{2,...,s\\}}=mu^(s-1)",
        "role-1 supercoordinate therefore\nhas product law `mu^m`",
        "complementary roles-`2,...,s`\nsupercoordinate has product law `mu^(m(s-1))`",
        "Schmidt flattening rank(A_m)=CP rank(A_m)=m",
        "Gamma_x is a point mass for mu-almost every x",
        "G_zero-entropy-shared-root-replica-finite-pure-attainment(s)",
        "full Haar-licensed graph channel",
        "product remote marginal",
        "every proper root/remote marginal product",
        "proposed target of the gate, not a proved equivalence",
        "pure tensor merely on `lambda^(tensor_X m)` is insufficient",
        "Common/private full-top firewall",
        "same-one-T strict s-packet Schur release;                                OPEN",
        "least-order induction step / universal multiple mixing;                 OPEN",
        "Rokhlin's theorem;                                                       OPEN.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "purify the strict response only at infinite rank",
        "NO FIXED FINITE PURE DECODER /",
        "equivalently, compile the infinite-rank tail decoder",
        "one fixed finite bounded pure-role norm-one decoder;                  PROVED",
        "same-one-T strict s-packet Schur release;                                PROVED",
        "R-883 proves Rokhlin's theorem",
        "positive-entropy same-T graph counterexample",
        "exchangeability forces `Pi` to be measurable from `X`",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_relative_iid_lln()
    check_proper_face_disintegration_and_rank_carriers()
    check_finite_majority_error()
    check_average_rank()
    check_common_private_firewall()
    check_scope()
    print("R-883 shared-source replica purification checks: PASS")


if __name__ == "__main__":
    main()
