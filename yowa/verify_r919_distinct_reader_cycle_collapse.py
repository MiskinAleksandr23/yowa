#!/usr/bin/env python3
"""Deterministic finite checks for R-919.

The checker verifies exact two-reader rectangle/reindexing identities,
finite conditional-product and quantitative-TV shadows, the failure of
conditional independence under root enlargement, signed-period closure,
and finite-dimensional shadows of fair-sign/tensor density.

It does not prove moving-cycle replica closure, G_2, triple mixing, or a
same-transformation counterexample.
"""

from __future__ import annotations

from fractions import Fraction as Fq
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r919_distinct_reader_cycle_collapse.md"

PINNED = {
    "global_stationary_gluing_attack_r915.sha256":
        "39d744980c266537fb3c3643926643574f23dfc7b1da7e6187fa4e4723c69267",
    "audit_global_stationary_gluing_r918.sha256":
        "65e50cb4ff66b908ee87106a0bc702695ebf7ac600d4cb1ef157260d9b2c9481",
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_distinct_reader_rectangle() -> None:
    # The four vertices independently carry an F sign and a G sign.
    # Exhausting all 2^8 assignments checks the exact defect J_p J_q.
    for values in product((-1, 1), repeat=8):
        f0, fp, fq, fpq, g0, gp, gq, gpq = values
        e_p_s = f0 * gp
        e_p_sq = fq * gpq
        e_q_s = f0 * gq
        e_q_sp = fp * gpq
        lhs = e_p_s * e_p_sq * e_q_s * e_q_sp
        rhs = (fp * gp) * (fq * gq)
        assert lhs == rhs


def edge(f_field: dict[int, int], g_field: dict[int, int],
         anchor: int, gap: int, time: int) -> int:
    return f_field[anchor + time] * g_field[anchor + time + gap]


def check_signed_anchor_reindexing() -> None:
    # Include negative anchors, negative gaps, and large translations.
    endpoints = ((-31, 7), (103, 64), (1009, 1092), (-500, -571))
    times = (-17, 0, 29)
    sites: set[int] = set()
    for a_i, b_i in endpoints:
        d_i = b_i - a_i
        for a_j, b_j in endpoints:
            d_j = b_j - a_j
            for u in times:
                v = u + a_i - a_j
                sites.update((a_i + u, b_i + u,
                              a_i + u + d_j, b_i + u + d_j,
                              a_j + v, b_j + v,
                              a_j + v + d_i, b_j + v + d_i))

    for seed in range(41):
        f_field = {
            t: 1 if ((43 * t + 17 * seed) % 19) < 9 else -1
            for t in sites
        }
        g_field = {
            t: 1 if ((61 * t - 23 * seed) % 23) < 11 else -1
            for t in sites
        }
        for a_i, b_i in endpoints:
            d_i = b_i - a_i
            for a_j, b_j in endpoints:
                d_j = b_j - a_j
                for u in times:
                    v = u + a_i - a_j
                    lhs = (
                        edge(f_field, g_field, a_i, d_i, u)
                        * edge(f_field, g_field, a_i, d_i, u + d_j)
                        * edge(f_field, g_field, a_j, d_j, v)
                        * edge(f_field, g_field, a_j, d_j, v + d_i)
                    )
                    j_biu = f_field[b_i + u] * g_field[b_i + u]
                    other_site = a_i + u + d_j
                    j_other = f_field[other_site] * g_field[other_site]
                    assert lhs == j_biu * j_other


def check_conditional_product_collapse_and_tv() -> None:
    # On a fixed root fibre, independent signs with deterministic product
    # must both be point masses.  The same grid checks the sharp TV shadow.
    grid = tuple(Fq(k, 16) for k in range(17))
    for p_a in grid:
        for p_c in grid:
            e_a = 2 * p_a - 1
            e_c = 2 * p_c - 1
            for target in (-1, 1):
                violation = (1 - target * e_a * e_c) / 2
                deterministic = violation == 0
                endpoints = p_a in (0, 1) and p_c in (0, 1)
                assert deterministic <= endpoints
                if deterministic:
                    assert abs(e_a) == abs(e_c) == 1

            target = 1 if e_a * e_c >= 0 else -1
            delta = (1 - target * e_a * e_c) / 2
            assert delta <= Fq(1, 2)
            assert target * e_a * e_c == 1 - 2 * delta
            assert abs(e_a) >= 1 - 2 * delta
            assert abs(e_c) >= 1 - 2 * delta
            iid_disagreement = (1 - e_a * e_a) / 2
            assert iid_disagreement <= 2 * delta - 2 * delta * delta


def check_root_enlargement_collider() -> None:
    # U,V are iid over the trivial root.  After adjoining J=UV their
    # conditional marginals remain fair but the conditional joint law is
    # diagonal or anti-diagonal, at TV distance 1/2 from product.
    joint = {(u, v, u * v): Fq(1, 4)
             for u, v in product((-1, 1), repeat=2)}
    assert sum(joint.values(), Fq(0)) == 1
    for j in (-1, 1):
        fibre_mass = sum(m for (u, v, jj), m in joint.items() if jj == j)
        assert fibre_mass == Fq(1, 2)
        q = {(u, v): m / fibre_mass
             for (u, v, jj), m in joint.items() if jj == j}
        marg_u = {u: sum(m for (uu, _), m in q.items() if uu == u)
                  for u in (-1, 1)}
        marg_v = {v: sum(m for (_, vv), m in q.items() if vv == v)
                  for v in (-1, 1)}
        assert set(marg_u.values()) == {Fq(1, 2)}
        assert set(marg_v.values()) == {Fq(1, 2)}
        product_law = {(u, v): marg_u[u] * marg_v[v]
                       for u, v in product((-1, 1), repeat=2)}
        tv = sum(abs(q.get(pair, Fq(0)) - product_law[pair])
                 for pair in product((-1, 1), repeat=2)) / 2
        assert tv == Fq(1, 2)
        assert all(u * v == j for u, v in q)


def check_ratio_period_and_iid_endpoint() -> None:
    # Equal increment signs across replicas make their ratio periodic.
    periods_cases = ((-6, 10), (6, -10, 15), (12, 20, -28))
    length = 840
    for periods in periods_cases:
        g = 0
        for d in periods:
            g = gcd(g, abs(d))
        assert length % g == 0
        for residue_signs in product((-1, 1), repeat=g):
            ratio = [residue_signs[t % g] for t in range(length)]
            for d in periods:
                assert all(ratio[t] == ratio[(t + d) % length]
                           for t in range(length))

    # If iid signs have a deterministic ratio, it is +1 and the common
    # one-site law is degenerate.  Ratio -1 can never occur almost surely.
    grid = tuple(Fq(k, 32) for k in range(33))
    for p in grid:
        agree = p * p + (1 - p) * (1 - p)
        disagree = 2 * p * (1 - p)
        assert disagree <= Fq(1, 2)
        if agree == 1:
            assert p in (0, 1)
        assert disagree != 1


def matrix_rank(rows: list[list[Fq]]) -> int:
    if not rows:
        return 0
    matrix = [row[:] for row in rows]
    n_rows = len(matrix)
    n_cols = len(matrix[0])
    rank = 0
    for col in range(n_cols):
        pivot = next((r for r in range(rank, n_rows)
                      if matrix[r][col] != 0), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [x / scale for x in matrix[rank]]
        for r in range(n_rows):
            if r == rank or matrix[r][col] == 0:
                continue
            factor = matrix[r][col]
            matrix[r] = [x - factor * y
                         for x, y in zip(matrix[r], matrix[rank])]
        rank += 1
        if rank == n_rows:
            break
    return rank


def balanced_signs(n: int) -> list[tuple[int, ...]]:
    result = []
    for plus_sites in combinations(range(n), n // 2):
        plus = set(plus_sites)
        result.append(tuple(1 if i in plus else -1 for i in range(n)))
    return result


def check_fair_sign_density_shadows() -> None:
    # On a finite even uniform space, balanced signs span the full
    # zero-sum subspace.  Their pure tensors span its tensor square.
    for n in (4, 6, 8):
        signs = balanced_signs(n)
        rows = [[Fq(x) for x in sign] for sign in signs]
        assert matrix_rank(rows) == n - 1

    n = 4
    signs = balanced_signs(n)
    tensors = []
    for left in signs:
        for right in signs:
            tensors.append([Fq(left[i] * right[j])
                            for i in range(n) for j in range(n)])
    assert matrix_rank(tensors) == (n - 1) ** 2


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 2.1 (distinct-reader exact replica collapse)",
        "E_p(s) E_p(s+q) E_q(s) E_q(s+p)",
        "J_(s+p) J_(s+q)",
        "J_(b_i+u) J_(a_i+u+d_j)",
        "G_R919-distinct-reader-moving-cycle-replica-closure",
        "Lemma 5.1 (density of fair signs)",
        "Conditional independence is not monotone",
        "abstract relative-product coordinates",
        "strict graph gate G_2",
        "same-one-T graph counterexample",
        "No proof of",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_distinct_reader_rectangle()
    check_signed_anchor_reindexing()
    check_conditional_product_collapse_and_tv()
    check_root_enlargement_collider()
    check_ratio_period_and_iid_endpoint()
    check_fair_sign_density_shadows()
    check_report_scope()
    print("R-919 distinct-reader cycle checks: PASS")
    print("Exact enlarged-root original-system conditional iid: theta=1")
    print("Moving-cycle replica closure / G_2 / triple mixing: OPEN")


if __name__ == "__main__":
    main()
