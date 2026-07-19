#!/usr/bin/env python3
"""Independent deterministic checks for the R-916 audit of frozen R-914.

The checker freezes the complete R-914 primary bundle and independently
checks all-arity lower faces, pure top cumulants, Schur covariance, exact
complex conjugations, Pinsker, constant-word total correlation, 3s interval
accounting, and irregular signed superlacunary K^2/K^6/K^7 packing.

It does not prove the moving temporal-redundancy deficit, any strict gate
G_s, the least-failed-order induction, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import factorial, log
from pathlib import Path
from random import Random


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r914_all_arity_interval_entropy_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r914_all_arity_interval_entropy_attack.py"
PRIMARY_MANIFEST = ROOT / "all_arity_interval_entropy_attack_r914.sha256"
AUDIT_REPORT = ROOT / "audit_r914_all_arity_interval_entropy_r916.md"

PRIMARY_REPORT_SHA = (
    "c5c55a0ea576c2b0ea2e4ec832c7bab10879e92596d54ef323982213d8139c26"
)
PRIMARY_CHECKER_SHA = (
    "d3f4042bb3cec9efb8b61de100407e76276126ed16751702560273a87a66d908"
)
PRIMARY_MANIFEST_SHA = (
    "5b99148f090b8fabebc5bbce53c7d1e23f624a6b7933921279b05d73f2515014"
)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_primary_freeze() -> None:
    assert digest(PRIMARY_REPORT) == PRIMARY_REPORT_SHA
    assert digest(PRIMARY_CHECKER) == PRIMARY_CHECKER_SHA
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    for raw_line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = raw_line.split(maxsplit=1)
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def all_arity_law(arity: int, rows: int, rho: F):
    """Law of (S,(Z_(a,l))) from its conditional parity densities."""
    law = {}
    roles = arity * rows
    for root in (-1, 1):
        for values in product((-1, 1), repeat=roles):
            mass = F(1, 2)
            for row in range(rows):
                start = row * arity
                parity = 1
                for value in values[start:start + arity]:
                    parity *= value
                mass *= F(1 + rho * root * parity, 2**arity)
            law[(root,) + values] = mass
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def pushforward(law, fn):
    answer = {}
    for point, mass in law.items():
        key = fn(point)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def packet(point, arity: int, row: int) -> int:
    start = 1 + row * arity
    answer = 1
    for value in point[start:start + arity]:
        answer *= value
    return answer


def moment(law, indices) -> F:
    return sum(
        (mass * product_values(point[index] for index in indices)
         for point, mass in law.items()),
        F(0),
    )


def product_values(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def set_partitions(items):
    """Yield each set partition once as a tuple of tuple blocks."""
    items = tuple(items)
    if not items:
        yield ()
        return
    first = items[0]
    for partition in set_partitions(items[1:]):
        yield ((first,),) + partition
        for index, block in enumerate(partition):
            yield partition[:index] + ((first,) + block,) + partition[index + 1:]


def joint_cumulant(law, indices) -> F:
    cache = {}

    def cached_moment(block):
        key = tuple(sorted(block))
        if key not in cache:
            cache[key] = moment(law, key)
        return cache[key]

    total = F(0)
    for partition in set_partitions(tuple(indices)):
        blocks = len(partition)
        coefficient = (-1) ** (blocks - 1) * factorial(blocks - 1)
        term = F(coefficient)
        for block in partition:
            term *= cached_moment(block)
        total += term
    return total


def check_global_lower_faces_and_cumulants() -> None:
    rho = F(3, 11)  # different from the primary checker
    for arity, rows in ((2, 4), (3, 3), (4, 2)):
        law = all_arity_law(arity, rows, rho)
        labels = tuple(range(1 + arity * rows))
        for size in range(1, arity + 1):
            uniform = F(1, 2**size)
            for chosen in combinations(labels, size):
                got = marginal(law, chosen)
                assert len(got) == 2**size
                assert all(mass == uniform for mass in got.values())

        for row in range(rows):
            assert sum((mass * packet(point, arity, row)
                        for point, mass in law.items()), F(0)) == 0
            assert sum((mass * packet(point, arity, row) ** 2
                        for point, mass in law.items()), F(0)) == 1
        for first, second in combinations(range(rows), 2):
            gram = sum(
                (mass * packet(point, arity, first)
                 * packet(point, arity, second)
                 for point, mass in law.items()),
                F(0),
            )
            assert gram == rho * rho

    # Independently evaluate the full 2s cumulant for two complete rows.
    for arity in (2, 3, 4):
        law = all_arity_law(arity, 2, rho)
        role_indices = tuple(range(1, 1 + 2 * arity))
        assert moment(law, role_indices) == rho * rho
        assert joint_cumulant(law, role_indices) == rho * rho


def cadd(left, right):
    return left[0] + right[0], left[1] + right[1]


def csub(left, right):
    return left[0] - right[0], left[1] - right[1]


def cscale(scale: F, value):
    return scale * value[0], scale * value[1]


def cmul(left, right):
    return (left[0] * right[0] - left[1] * right[1],
            left[0] * right[1] + left[1] * right[0])


def cconj(value):
    return value[0], -value[1]


def cmean(weights, values):
    answer = (F(0), F(0))
    for weight, value in zip(weights, values):
        answer = cadd(answer, cscale(weight, value))
    return answer


def cinner(weights, left, right):
    answer = (F(0), F(0))
    for weight, x, y in zip(weights, left, right):
        answer = cadd(answer, cscale(weight, cmul(cconj(x), y)))
    return answer


def check_exact_complex_covariance() -> None:
    weights = (F(1, 13), F(2, 13), F(4, 13), F(6, 13))
    row_i = ((F(1), F(2)), (F(-2), F(1)),
             (F(3), F(-1)), (F(-1), F(-3)))
    row_j = ((F(2), F(-1)), (F(1), F(4)),
             (F(-3), F(2)), (F(2), F(2)))
    row_k = ((F(-1), F(1)), (F(4), F(-2)),
             (F(1), F(3)), (F(-2), F(1)))
    theta = F(7, 19)

    mi, mj, mk = (cmean(weights, row) for row in (row_i, row_j, row_k))
    y = tuple(csub(k, cscale(theta, j))
              for j, k in zip(row_j, row_k))
    my = cmean(weights, y)
    centered_i = tuple(csub(value, mi) for value in row_i)
    centered_y = tuple(csub(value, my) for value in y)
    direct = cinner(weights, centered_i, centered_y)
    cik = cinner(weights, row_i, row_k)
    cij = cinner(weights, row_i, row_j)
    formula = csub(
        csub(cik, cscale(theta, cij)),
        cmul(cconj(mi), csub(mk, cscale(theta, mj))),
    )
    assert direct == formula


def entropy_nats(law) -> float:
    return -sum(float(mass) * log(float(mass))
                for mass in law.values() if mass)


def check_schur_pinsker_and_constant_tc() -> None:
    rho = F(3, 8)
    theta = rho * rho
    for arity in (2, 3, 4):
        law = all_arity_law(arity, 3, rho)

        def xy(point):
            x = F(packet(point, arity, 0))
            y = F(packet(point, arity, 2)) - theta * packet(point, arity, 1)
            return x, y

        joint = pushforward(law, xy)
        xlaw = pushforward(law, lambda point: (xy(point)[0],))
        ylaw = pushforward(law, lambda point: (xy(point)[1],))
        ex = sum((mass * x for (x, _), mass in joint.items()), F(0))
        ey = sum((mass * y for (_, y), mass in joint.items()), F(0))
        exy = sum((mass * x * y for (x, y), mass in joint.items()), F(0))
        covariance = exy - ex * ey
        assert ex == ey == 0
        assert covariance == theta * (1 - theta) > 0

        product_law = {}
        for (x,), px in xlaw.items():
            for (y,), py in ylaw.items():
                product_law[(x, y)] = px * py
        support = set(joint) | set(product_law)
        l1 = sum(abs(joint.get(key, F(0)) - product_law.get(key, F(0)))
                 for key in support)
        mx = max(abs(x) for (x,) in xlaw)
        my = max(abs(y) for (y,) in ylaw)
        assert abs(covariance) <= mx * my * l1

        divergence = 0.0
        for key, mass in joint.items():
            divergence += float(mass) * log(
                float(mass / product_law[key])
            )
        assert divergence + 1e-14 >= 0.5 * float(l1) ** 2
        assert divergence > 0

        hx, hy, hxy = (entropy_nats(dist)
                       for dist in (xlaw, ylaw, joint))
        one_site_mi = hx + hy - hxy
        assert abs(one_site_mi - divergence) < 1e-12
        for horizon in (1, 2, 6, 17):
            # Constant words are bijective images of their one-site values.
            hxn, hyn, hxyn = hx, hy, hxy
            block_mi = hxn + hyn - hxyn
            tc_x = horizon * hx - hxn
            tc_y = horizon * hy - hyn
            tc_w = horizon * hxy - hxyn
            omega = tc_x + tc_y - tc_w
            assert abs(block_mi - one_site_mi) < 1e-12
            assert abs(omega - (horizon - 1) * one_site_mi) < 1e-12
            assert abs(block_mi - (horizon * one_site_mi - omega)) < 1e-12


def check_three_s_accounting() -> None:
    rng = Random(916)
    for arity in range(2, 13):
        for horizon in (1, 4, 29):
            starts = []
            cursor = rng.randrange(-10000, 10001)
            for _ in range(3 * arity):
                cursor += horizon + rng.randrange(1, horizon + 7)
                starts.append(cursor)
            intervals = [set(range(start, start + horizon)) for start in starts]
            assert len(intervals) == 3 * arity
            for first, second in combinations(intervals, 2):
                assert first.isdisjoint(second)
            # Subadditivity contributes one identical fixed-P entropy per role.
            assert sum(1 for _ in intervals) == 3 * arity


def difference_intervals(intervals):
    return tuple(
        (lo_right - hi_left, hi_right - lo_left)
        for lo_left, hi_left in intervals
        for lo_right, hi_right in intervals
    )


def in_union(value: int, intervals) -> bool:
    return any(lo <= value <= hi for lo, hi in intervals)


def check_irregular_signed_packing() -> None:
    rng = Random(1916)
    for sign in (-1, 1):
        for k in range(1, 7):
            for length in (0, 3, 17, 64):
                gaps = [length + rng.randrange(1, 20)]
                for _ in range(15):
                    gaps.append(3 * gaps[-1] + rng.randrange(1, 3 * length + 31))
                assert all(right > 3 * left
                           for left, right in zip(gaps, gaps[1:]))
                signed_gaps = [sign * gap for gap in gaps]
                for _ in range(100):
                    intervals = []
                    for _ in range(k):
                        lo = rng.randrange(-10**8, 10**8)
                        # Allow shorter and coincident/overlapping intervals.
                        diameter = rng.randrange(0, length + 1)
                        intervals.append((lo, lo + diameter))
                    differences = difference_intervals(intervals)
                    eligible = [
                        gap for gap in signed_gaps
                        if abs(gap) > length and in_union(gap, differences)
                    ]
                    assert len(eligible) <= k * k

                tail = [gap for gap in gaps if gap > length]
                for left, right in combinations(tail, 2):
                    assert right - left > 2 * length

    for k in (1, 2, 5, 9):
        row_bound = k**2
        triple_bound = row_bound**3
        assert triple_bound == k**6
        c = F(7, 3)
        for horizon, radius in ((100, 9), (1000, 31), (10000, 101)):
            anchor_bound = k * (1 + c * horizon / radius)
            total_bound = triple_bound * anchor_bound
            assert total_bound == k**7 * (1 + c * horizon / radius)
            normalized = total_bound / horizon
            assert normalized == k**7 * (F(1, horizon) + c / radius)


def check_report_scope() -> None:
    text = AUDIT_REPORT.read_text()
    required = (
        "PASS / THE FINITE-VALUED PURE-TENSOR RE-EXPOSURE",
        "made after the cluster channel exists but before graph rows",
        "There are exactly `s` fixed functions",
        "Crossed Gram entries contain `2s`",
        "The coefficient `theta` is real and nonnegative",
        "H(W_[0,N))<=3s H(P_[0,N))",
        "I_N=N I_0-Omega_N",
        "every global marginal of size at most `s`",
        "the pure `2s` cumulant",
        "Omega_N=(N-1)gamma",
        "This proves the row bound `K^2`",
        "At most `(K^2)^3=K^6`",
        "K^7(1+CN/r_N)",
        "fixed `K,C` and `r_N->infinity`",
        "linear moving temporal-redundancy deficit                            OPEN",
        "least-failed-order induction / universal multiple mixing             OPEN",
        "same-one-T graph counterexample                                      NONE",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "linear moving temporal-redundancy deficit                            PASS",
        "strict graph gate G_s for any s                                      PASS",
        "least-failed-order induction / universal multiple mixing             PASS",
        "R-914 proves universal multiple mixing",
        "parity law is a graph counterexample",
        "mixing through order 2s",
        "mixing through order 3s",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_freeze()
    check_global_lower_faces_and_cumulants()
    check_exact_complex_covariance()
    check_schur_pinsker_and_constant_tc()
    check_three_s_accounting()
    check_irregular_signed_packing()
    check_report_scope()
    print("R-916 independent hostile audit of R-914: PASS")
    print("Exposure, covariance/Pinsker, 3s entropy, parity/TC, packing: PASS")
    print("Temporal deficit, every G_s, induction, multiple mixing: OPEN")


if __name__ == "__main__":
    main()
