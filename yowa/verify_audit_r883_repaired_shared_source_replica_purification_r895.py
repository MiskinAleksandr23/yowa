#!/usr/bin/env python3
"""Independent checks for R-895, the re-audit of repaired R-883/R-890.

The checker pins the repaired primary bundle and the historical R-886 audit
boundary.  It independently checks proper-face disintegration on exact
finite kernels, the two relative-replica product carriers, rank growth, the
replica LLN, the exchangeable-mean Pythagoras step, and repaired scope.

It does not prove finite-pure attainment, a same-one-T Schur release,
universal multiple mixing, or Rokhlin's theorem.
"""

from __future__ import annotations

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r883_shared_source_replica_purification_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r883_shared_source_replica_purification_attack.py"
REPAIRED_MANIFEST = (
    ROOT / "shared_source_replica_purification_attack_repaired_r890.sha256"
)
OLD_MANIFEST = ROOT / "shared_source_replica_purification_attack_r883.sha256"
R886_MANIFEST = (
    ROOT / "audit_r883_shared_source_replica_purification_hostile_r886.sha256"
)
AUDIT = ROOT / "audit_r883_repaired_shared_source_replica_purification_r895.md"


PINNED = {
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "r883_shared_source_replica_purification_attack.md":
        "cd24e52b68afd31cda4d9740da68cefa351e5b0ef07a15abe358cc4bad0d724a",
    "verify_r883_shared_source_replica_purification_attack.py":
        "f5c428e1633cc7a7f04ebba3ebabdf29afb67afc6e7689cba0e06810950c13e2",
    "audit_r883_shared_source_replica_purification_hostile_r886.sha256":
        "6b896173ba4482968cde553a02c3a301e1a120d7d5ee63d36459f5af3e0b8f8b",
    "shared_source_replica_purification_attack_r883.sha256":
        "ba3202296843beaeb388f9ba22d847d0eff71ee679c150ca6496454b2b63d18e",
    "audit_cartesian_power_noise_stability_r882.sha256":
        "220f89187a047c32e30ee7822c380cf6b7c529b53fdbc74cc196ff2eab0ea265",
    "physical_replica_invariant_secret_unification_audited_r812.sha256":
        "d7c88e0ab11f407a7bd7d26296b6ceccb598cf1d06a6af1a266989ad0c59eb3a",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def manifest_entries(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        entries[name.strip()] = expected
    return entries


def check_manifest(path: Path) -> None:
    for name, expected in manifest_entries(path).items():
        actual = digest(ROOT / name)
        assert actual == expected, (path.name, name, actual, expected)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    # Every current-state manifest in the repaired dependency chain passes.
    for name in (
        "shared_source_replica_purification_attack_repaired_r890.sha256",
        "audit_cartesian_power_noise_stability_r882.sha256",
        "physical_replica_invariant_secret_unification_audited_r812.sha256",
        "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256",
        "audit_arbitrary_arity_strict_gate_direct_r878.sha256",
        "current_direct_scalar_route_dependency_audit_r881.sha256",
    ):
        check_manifest(ROOT / name)

    repaired = manifest_entries(REPAIRED_MANIFEST)
    old = manifest_entries(OLD_MANIFEST)
    hostile = manifest_entries(R886_MANIFEST)

    assert old[PRIMARY.name] == (
        "c9d438730120b636a1c8ca5d77a0a3802b07f1221185c17fcdcf6367dddbb319"
    )
    assert old[PRIMARY_CHECKER.name] == (
        "b27f78a0688aad4613344c5100643a9bf5467cc4413f7d919c39ec5ebfdf7b1c"
    )
    assert hostile[PRIMARY.name] == old[PRIMARY.name]
    assert hostile[PRIMARY_CHECKER.name] == old[PRIMARY_CHECKER.name]
    assert repaired[PRIMARY.name] == digest(PRIMARY)
    assert repaired[PRIMARY_CHECKER.name] == digest(PRIMARY_CHECKER)
    assert old[PRIMARY.name] != repaired[PRIMARY.name]
    assert old[PRIMARY_CHECKER.name] != repaired[PRIMARY_CHECKER.name]

    # R-886 itself remains byte-frozen.  Its report/checker and the old
    # primary manifest still match; only its deliberately historical direct
    # report/checker entries differ from the repaired in-place files.
    historical_names = {PRIMARY.name, PRIMARY_CHECKER.name}
    for name, expected in hostile.items():
        if name in historical_names:
            assert digest(ROOT / name) != expected
        else:
            assert digest(ROOT / name) == expected, (name, expected)


def sign_kernel(s: int, rho: Q, root: int) -> dict[tuple[int, ...], Q]:
    """Strict top-parity kernel with all proper faces uniform."""
    kernel = {
        row: Q(1, 2**s) * (1 + rho * root * prod(row))
        for row in product((-1, 1), repeat=s)
    }
    assert sum(kernel.values(), Q(0)) == 1
    assert all(mass > 0 for mass in kernel.values())
    return kernel


def marginal(law, indices: tuple[int, ...]):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, Q(0)) + mass
    return answer


def check_every_proper_face() -> None:
    rho = Q(3, 7)
    for s in range(2, 7):
        roles = tuple(range(s))
        for root in (-1, 1):
            kernel = sign_kernel(s, rho, root)
            for size in range(s):
                for selected in combinations(roles, size):
                    got = marginal(kernel, selected)
                    assert len(got) == 2**size
                    assert set(got.values()) == {Q(1, 2**size)}

            left = marginal(kernel, (0,))
            right = marginal(kernel, tuple(range(1, s)))
            assert set(left.values()) == {Q(1, 2)}
            assert set(right.values()) == {Q(1, 2 ** (s - 1))}


def relative_product_law(s: int, rows: int, rho: Q):
    law = {}
    for root in (-1, 1):
        kernel = sign_kernel(s, rho, root)
        for row_points in product(tuple(kernel), repeat=rows):
            mass = Q(1, 2)
            for row in row_points:
                mass *= kernel[row]
            point = (root,) + tuple(
                value for row in row_points for value in row
            )
            law[point] = law.get(point, Q(0)) + mass
    assert sum(law.values(), Q(0)) == 1
    return law


def check_relative_replica_carriers() -> None:
    rho = Q(2, 5)
    for s, rows in ((2, 2), (2, 4), (3, 3), (4, 2)):
        law = relative_product_law(s, rows, rho)
        left_indices = tuple(1 + ell * s for ell in range(rows))
        right_indices = tuple(
            1 + ell * s + role
            for ell in range(rows)
            for role in range(1, s)
        )
        left = marginal(law, left_indices)
        right = marginal(law, right_indices)
        assert len(left) == 2**rows
        assert set(left.values()) == {Q(1, 2**rows)}
        assert len(right) == 2 ** (rows * (s - 1))
        assert set(right.values()) == {Q(1, 2 ** (rows * (s - 1)))}

        # The full remote law is generally not product: complete packet
        # replicas retain their common-root correlation rho^2.
        packet0 = lambda point: prod(point[1 + role] for role in range(s))
        packet1 = lambda point: prod(
            point[1 + s + role] for role in range(s)
        )
        crossed = sum(
            mass * packet0(point) * packet1(point)
            for point, mass in law.items()
        )
        assert crossed == rho * rho > 0


def catalogue_gram(rows: int, width: int, right: bool):
    points = tuple(product((-1, 1), repeat=rows * width))
    gram = []
    for left in range(rows):
        line = []
        for right_row in range(rows):
            total = Q(0)
            for point in points:
                if right:
                    first = prod(
                        point[left * width + offset]
                        for offset in range(width)
                    )
                    second = prod(
                        point[right_row * width + offset]
                        for offset in range(width)
                    )
                else:
                    first = point[left * width]
                    second = point[right_row * width]
                total += Q(first * second, len(points))
            line.append(total)
        gram.append(line)
    return gram


def exact_rank(matrix: list[list[Q]]) -> int:
    work = [row[:] for row in matrix]
    height = len(work)
    width = len(work[0]) if work else 0
    rank = 0
    column = 0
    while rank < height and column < width:
        pivot = next(
            (row for row in range(rank, height) if work[row][column]), None
        )
        if pivot is None:
            column += 1
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        scale = work[rank][column]
        work[rank] = [value / scale for value in work[rank]]
        for row in range(height):
            if row == rank:
                continue
            scale = work[row][column]
            work[row] = [
                value - scale * pivot_value
                for value, pivot_value in zip(work[row], work[rank])
            ]
        rank += 1
        column += 1
    return rank


def check_exact_flattening_rank() -> None:
    for s, rows in ((2, 2), (2, 5), (3, 4), (4, 3)):
        identity = [
            [Q(int(i == j)) for j in range(rows)] for i in range(rows)
        ]
        assert catalogue_gram(rows, 1, right=False) == identity
        assert catalogue_gram(rows, s - 1, right=True) == identity
        coefficient = [
            [Q(1, rows) if i == j else Q(0) for j in range(rows)]
            for i in range(rows)
        ]
        assert exact_rank(coefficient) == rows


def biased_mass(sign: int, mean: Q) -> Q:
    return (1 + mean * sign) / 2


def check_replica_lln() -> None:
    rho = Q(2, 5)
    theta = rho * rho
    previous = Q(0)
    for rows in range(1, 9):
        norm = Q(0)
        residual = Q(0)
        conditional_means = {-1: Q(0), 1: Q(0)}
        conditional_masses = {-1: Q(0), 1: Q(0)}
        for root in (-1, 1):
            for noises in product((-1, 1), repeat=rows):
                mass = Q(1, 2)
                for noise in noises:
                    mass *= biased_mass(noise, rho)
                values = tuple(root * noise for noise in noises)
                average = sum(values, Q(0)) / rows
                norm += mass * average * average
                residual += mass * (average - rho * root) ** 2
                conditional_means[root] += mass * average
                conditional_masses[root] += mass
        assert norm == theta + (1 - theta) / rows
        assert residual == (1 - theta) / rows
        for root in (-1, 1):
            assert conditional_masses[root] == Q(1, 2)
            assert (
                conditional_means[root] / conditional_masses[root]
                == rho * root
            )
        ratio = theta / norm
        assert ratio < 1
        assert ratio > previous
        previous = ratio


def check_exchangeable_mean_pythagoras_and_firewall() -> None:
    # If M has conditional mean eta, its norm splits as
    # ||M||^2=||eta||^2+||M-eta||^2.  Equality forces the residual to zero.
    rho = Q(3, 5)
    for delta in (Q(0), Q(1, 9), Q(2, 7)):
        norm_m = Q(0)
        norm_eta = Q(0)
        residual = Q(0)
        for root, hidden in product((-1, 1), repeat=2):
            mass = Q(1, 4)
            eta = rho * root
            directing_mean = eta + delta * hidden
            norm_m += mass * directing_mean**2
            norm_eta += mass * eta**2
            residual += mass * (directing_mean - eta) ** 2
        assert norm_m == norm_eta + residual
        assert (norm_m == norm_eta) == (delta == 0)

    # The selected directing mean may be root-measurable while a different
    # full-top mean still carries a hidden bit.  Thus scalar collapse does
    # not make the full directing measure root-measurable.
    kappa = Q(1, 3)
    selected_norm = Q(0)
    hidden_conditional_variance = Q(0)
    for root, hidden in product((-1, 1), repeat=2):
        mass = Q(1, 4)
        selected = rho * root
        hidden_mean = kappa * hidden
        selected_norm += mass * selected**2
        hidden_conditional_variance += mass * hidden_mean**2
    assert selected_norm == rho * rho
    assert hidden_conditional_variance == kappa * kappa > 0


def check_relative_product_moment_identity() -> None:
    # Exact finite reconstruction of the target cylinder identity
    # int f prod F_l d(lambda^tensor_X m)=int f prod K F_l dmu.
    s = 3
    rows = 3
    rho = Q(1, 4)
    kernels = {root: sign_kernel(s, rho, root) for root in (-1, 1)}

    def reader(index: int, row: tuple[int, ...]) -> int:
        return row[index % s] + prod(row)

    left = Q(0)
    right = Q(0)
    for root in (-1, 1):
        root_mass = Q(1, 2)
        root_test = 2 + root
        expectations = []
        for index in range(rows):
            expectations.append(sum(
                mass * reader(index, row)
                for row, mass in kernels[root].items()
            ))
        right += root_mass * root_test * prod(expectations)
        for row_points in product(tuple(kernels[root]), repeat=rows):
            mass = root_mass
            value = root_test
            for index, row in enumerate(row_points):
                mass *= kernels[root][row]
                value *= reader(index, row)
            left += mass * value
    assert left == right


def check_repaired_scope() -> None:
    text = PRIMARY.read_text()
    checker = PRIMARY_CHECKER.read_text()
    assert text.startswith(
        "# R-883 (repaired): replica averages purify; "
        "no finite pure decoder produced, attainment open"
    )

    required = (
        "NO FIXED FINITE PURE DECODER\nPRODUCED / FINITE-PURE ATTAINMENT OPEN",
        "(P_x)^{\\{1\\}}=mu",
        "(P_x)^{\\{2,...,s\\}}=mu^(s-1)",
        "role-1 supercoordinate therefore\nhas product law `mu^m`",
        "complementary roles-`2,...,s`\nsupercoordinate has product law `mu^(m(s-1))`",
        "Schmidt flattening rank(A_m)=CP rank(A_m)=m",
        "as an ambient product-role reader",
        "G_zero-entropy-shared-root-replica-finite-pure-attainment(s)",
        "full Haar-licensed graph channel",
        "one common\n> mixing zero-entropy transformation `T`",
        "product remote marginal",
        "every proper root/remote marginal product",
        "proposed target of the gate, not a proved equivalence",
        "pure tensor merely on `lambda^(tensor_X m)` is insufficient",
        "finite common-root relative-iid graph replicas;                       PROVED",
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

    # The repaired primary checker itself carries the audited pins and new
    # regression anchors required by R-886.
    for phrase in (
        '"audit_r883_shared_source_replica_purification_hostile_r886.sha256"',
        '"audit_cartesian_power_noise_stability_r882.sha256"',
        '"NO FIXED FINITE PURE DECODER /"',
        '"proposed target of the gate, not a proved equivalence"',
        '"(P_x)^{\\\\{1\\\\}}=mu"',
    ):
        assert phrase in checker, phrase


def main() -> None:
    check_provenance()
    check_every_proper_face()
    check_relative_replica_carriers()
    check_exact_flattening_rank()
    check_replica_lln()
    check_exchangeable_mean_pythagoras_and_firewall()
    check_relative_product_moment_identity()
    check_repaired_scope()
    print("R-895 repaired R-883/R-890 independent re-audit checks: PASS")


if __name__ == "__main__":
    main()
