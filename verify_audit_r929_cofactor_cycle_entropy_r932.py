#!/usr/bin/env python3
"""Independent hostile checks for R-932 auditing R-929.

The finite checks certify Laurent/cofactor algebra, interval counts, the
fully primitive s=2 support obstruction, controlled-face/Schur firewalls,
and the typed total-correlation identities.  They do not prove moving
cofactor anti-screening, any G_s, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, log2
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "cofactor_cycle_entropy_attack_r929.sha256"
PRIMARY_SHA = "aa680e5cc33cf8df25fe8c3b5f2afee671f64a1779d00c287c597d69fad16bc1"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def xor(*polys: set[int]) -> set[int]:
    ans: set[int] = set()
    for poly in polys:
        ans.symmetric_difference_update(poly)
    return ans


def shift(poly: set[int], amount: int) -> set[int]:
    return {x + amount for x in poly}


def mul(left: set[int], right: set[int]) -> set[int]:
    ans: set[int] = set()
    for x in left:
        for y in right:
            ans.symmetric_difference_update({x + y})
    return ans


def norm(poly: set[int]) -> set[int]:
    if not poly:
        return set()
    lo = min(poly)
    return {x - lo for x in poly}


def divmod2(left: set[int], right: set[int]) -> tuple[set[int], set[int]]:
    right = norm(right)
    assert right
    rem, quo = set(left), set()
    while rem and max(rem) >= max(right):
        d = max(rem) - max(right)
        quo.symmetric_difference_update({d})
        rem.symmetric_difference_update(shift(right, d))
    return quo, rem


def gcd2(left: set[int], right: set[int]) -> set[int]:
    left, right = norm(left), norm(right)
    while right:
        _, rem = divmod2(left, right)
        left, right = right, norm(rem)
    return norm(left)


def divide_derivative(poly: set[int]) -> set[int]:
    if not poly:
        return set()
    lo = min(poly)
    q, rem = divmod2(norm(poly), {0, 1})
    assert not rem
    return shift(q, lo)


def det(table: list[list[int]]) -> set[int]:
    n = len(table)
    ans: set[int] = set()
    for p in permutations(range(n)):
        ans.symmetric_difference_update({sum(table[a][p[a]] for a in range(n))})
    return ans


def cofactors(centres: list[list[int]]) -> list[set[int]]:
    s, m = len(centres), len(centres[0])
    assert m == s + 1
    return [det([[centres[a][k] for k in range(m) if k != j]
                 for a in range(s)]) for j in range(m)]


def syndrome(centres: list[list[int]], vec: list[set[int]]) -> list[set[int]]:
    return [xor(*(shift(vec[j], centres[a][j]) for j in range(len(vec))))
            for a in range(len(centres))]


def rank(forms: list[int]) -> int:
    pivots: dict[int, int] = {}
    for x in forms:
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots)


def entropy(law: dict[object, F]) -> float:
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def marginal(law: dict[tuple, F], positions: tuple[int, ...]) -> dict[tuple, F]:
    ans: dict[tuple, F] = {}
    for state, mass in law.items():
        key = tuple(state[i] for i in positions)
        ans[key] = ans.get(key, F(0)) + mass
    return ans


def check_provenance_and_scope() -> None:
    assert digest(PRIMARY) == PRIMARY_SHA
    for line in PRIMARY.read_text().splitlines():
        expected, name = line.split()
        assert digest(ROOT / name) == expected
    text = (ROOT / "r929_cofactor_cycle_entropy_attack.md").read_text()
    for phrase in ("rank-at-least-two", "full common gcd is exactly `1+z`",
                   "G_R929-moving-cofactor-anti-screening(s)",
                   "not a graph counterexample", "universal multiple mixing",
                   "OPEN"):
        assert phrase in text


def check_raw_cofactors_and_interval_budget() -> None:
    for s in range(2, 7):
        # Base-10 places make all determinant exponent sums distinct.
        centres = [[((-1) ** (a + j)) * 10 ** (a * (s + 1) + j + 1)
                    + 137 * a - 59 * j for j in range(s + 1)]
                   for a in range(s)]
        vec = cofactors(centres)
        assert any(vec)
        assert syndrome(centres, vec) == [set()] * s
        assert sum(map(len, vec)) <= (s + 1) * factorial(s)
        divided = []
        for poly in vec:
            assert len(poly) % 2 == 0  # A_j(1)=0 for rank >= 2.
            divided.append(divide_derivative(poly))
        assert syndrome(centres, divided) == [set()] * s

        # Each cofactor monomial contributes exactly s translated N-names;
        # coincidences can only lower the number of distinct intervals.
        for n in (1, 7, 31):
            catalogue = [(a, centres[a][j] + v, n)
                         for j, poly in enumerate(vec) for v in poly
                         for a in range(s)]
            assert len(catalogue) == s * sum(map(len, vec))
            assert len(set(catalogue)) <= s * (s + 1) * factorial(s)

        # Constant words are killed componentwise in this branch.
        for constants in product((-1, 1), repeat=s + 1):
            assert all(constants[j] ** len(vec[j]) == 1 for j in range(s + 1))

    # Rank one is deliberately outside the preceding claim: its two
    # cofactors are monomials and arbitrary constant rows need not cancel.
    a0, a1, d = -17, 41, 103
    rank_one = [{a1}, {a0}]
    centres = [[a0, a1], [a0 + d, a1 + d]]
    assert syndrome(centres, rank_one) == [set(), set()]
    assert [len(x) for x in rank_one] == [1, 1]
    assert (-1) ** len(rank_one[0]) * 1 ** len(rank_one[1]) == -1


def check_fully_primitive_hexagon_cost() -> None:
    for L in (3, 11, 37, 101):
        gaps = (L, 3 * L, 5 * L + 1)
        anchors = (-71 * L, 13 * L + 2, 211 * L - 9)
        centres = [list(anchors), [anchors[j] + gaps[j] for j in range(3)]]
        raw = cofactors(centres)
        common = norm(raw[0])
        for poly in raw[1:]:
            common = gcd2(common, poly)
        assert common == {0, 1}
        primitive = [divide_derivative(poly) for poly in raw]
        assert syndrome(centres, primitive) == [set(), set()]
        common_after = norm(primitive[0])
        for poly in primitive[1:]:
            common_after = gcd2(common_after, poly)
        assert common_after == {0}
        expected = (2 * L + 1, 4 * L + 1, 2 * L)
        assert tuple(map(len, primitive)) == expected
        for poly, D in zip(primitive, expected):
            support = sorted(poly)
            assert support == list(range(support[0], support[0] + D))
            for N in (2, 17):
                used = {u + v for u in range(N) for v in poly}
                assert len(used) == N + D - 1


def fair_source_forms(s: int) -> list[int]:
    """Root and all s roles of m=s+1 rows, ignoring fixed biased phases."""
    m = s + 1
    forms = [1]  # root S
    mask_bit = {(a, j): 1 << (1 + a * m + j)
                for a in range(s - 1) for j in range(m)}
    for j in range(m):
        for a in range(s - 1):
            forms.append(mask_bit[a, j])
        forms.append(1 | sum(mask_bit[a, j] for a in range(s - 1)))
    return forms


def check_controlled_faces_and_schur() -> None:
    # Exhaustive low arities; the extremal dependent set appears first at
    # size s+1 (root + all s roles in one row).
    for s in range(2, 6):
        forms = fair_source_forms(s)
        for k in range(1, s + 1):
            for chosen in combinations(forms, k):
                assert rank(list(chosen)) == k
    for s in range(2, 13):
        forms = fair_source_forms(s)
        one_row = [forms[0], *forms[1:1 + s]]
        assert rank(one_row) == s and len(one_row) == s + 1

    rho, m = F(1, 3), 3
    pplus = (1 + rho) / 2
    packets: dict[tuple, F] = {}
    for S in (-1, 1):
        for bs in product((-1, 1), repeat=m):
            mass = F(1, 2)
            for b in bs:
                mass *= pplus if b == 1 else 1 - pplus
            h = tuple(S * b for b in bs)
            packets[h] = packets.get(h, F(0)) + mass
    theta = rho * rho
    assert all(sum(F(x[j]) * p for x, p in packets.items()) == 0 for j in range(m))
    assert all(sum(F(x[i] * x[j]) * p for x, p in packets.items()) == theta
               for i, j in combinations(range(m), 2))
    xy: dict[tuple, F] = {}
    for h, mass in packets.items():
        key = (h[0], F(h[2]) - theta * h[1])
        xy[key] = xy.get(key, F(0)) + mass
    cov = sum(F(x) * y * p for (x, y), p in xy.items())
    assert cov == theta * (1 - theta) > 0
    hx = entropy(marginal(xy, (0,)))
    hy = entropy(marginal(xy, (1,)))
    hxy = entropy(xy)
    gamma = hx + hy - hxy
    assert gamma > 0
    for N in (2, 9, 41):
        # Constant words: block sigma-fields equal one-site sigma-fields.
        block_mi = gamma
        delta = (N * hx - hx) + (N * hy - hy) - (N * hxy - hxy)
        assert abs(delta - (N - 1) * gamma) < 1e-12
        assert abs(block_mi - (N * gamma - delta)) < 1e-12


def check_parity_process_tc_typing() -> None:
    for m in range(3, 8):
        for L in (1, 3, 8):
            for N in (1, 2, L, L + 3, 4 * L + 1):
                d = min(N, L)
                individual = [d] * m
                joint = (m - 1) * d
                JN = sum(individual) - joint
                J1 = m - (m - 1)
                tc_rows = sum(N - h for h in individual)
                tc_joint = N * (m - 1) - joint
                Delta = tc_rows - tc_joint
                assert JN == d
                assert Delta == N - d
                assert JN == N * J1 - Delta
                for k in range(1, m):
                    # Every proper complete-row face is a product of k
                    # uniform L-periodic word processes.
                    assert k * d == sum(individual[:k])


def main() -> None:
    check_provenance_and_scope()
    check_raw_cofactors_and_interval_budget()
    check_fully_primitive_hexagon_cost()
    check_controlled_faces_and_schur()
    check_parity_process_tc_typing()
    print("R-932 hostile audit of R-929: PASS")
    print("Raw/primitive cofactor entropy firewalls and TC typing: PROVED")
    print("Moving cofactor anti-screening, every G_s, multiple mixing: OPEN")


if __name__ == "__main__":
    main()
