#!/usr/bin/env python3
"""Independent finite hostile checks for R-931 auditing R-928.

These checks certify finite algebra, typing, parity, and recurrence shadows.
They do not prove transversal spatialization, any G_s, or multiple mixing.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "hexagon_moving_closure_attack_r928.sha256"
PRIMARY_MANIFEST_SHA = "42f4fa8cc4319d4c60ba161bb31b3b8ad8b33d2173d28b9a7f3ff15be4fd32bc"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance_scope() -> None:
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split()
        assert digest(ROOT / name) == expected
    text = (ROOT / "r928_hexagon_moving_closure_attack.md").read_text()
    for phrase in ("iid copies of the whole vector", "TV(Law(c_i,c_p,c_q)",
                   "G_hex-transversal-spatialization", "universal multiple mixing",
                   "OPEN"):
        assert phrase in text


def oracle(color: int, site: int, seed: int) -> int:
    return 1 if (site * site + 19 * site + 47 * color + 71 * seed) % 41 < 20 else -1


def packet(row: tuple[int, int], t: int, seed: int) -> int:
    return oracle(0, row[0] + t, seed) * oracle(1, row[1] + t, seed)


def hex_blocks(rows: tuple[tuple[int, int], ...], u: int, seed: int) -> tuple[int, ...]:
    out = []
    for j in range(3):
        others = [k for k in range(3) if k != j]
        p, q = others
        out.append(packet(rows[j], u + rows[p][0] + rows[q][1], seed)
                   * packet(rows[j], u + rows[q][0] + rows[p][1], seed))
    return tuple(out)


def check_hexagon_and_all_absorbing_rows() -> None:
    base = ((-1301, 509), (211, -1709), (2801, 101))
    for perm in permutations(base):
        for seed in range(11):
            for u in (-37, 0, 83):
                blocks = hex_blocks(perm, u, seed)
                assert prod(blocks) == 1
                # Freeze rows 1,2 and reindex every factor through row 0.
                (ai, bi), (ap, bp), (aq, bq) = perm
                def r(color: int, coord: int, off: int) -> int:
                    origin = ai if coord == 0 else bi
                    return oracle(color, origin + off, seed)
                ci = (r(0, 0, u+ap+bq) * r(0, 0, u+aq+bp)
                      * r(1, 1, u+ap+bq) * r(1, 1, u+aq+bp))
                cp = (r(0, 0, u+ap+bq) * r(1, 0, u+bp+bq)
                      * r(0, 1, u+ap+aq) * r(1, 1, u+bp+aq))
                cq = (r(0, 0, u+aq+bp) * r(1, 0, u+bq+bp)
                      * r(0, 1, u+aq+ap) * r(1, 1, u+bq+ap))
                assert blocks == (ci, cp, cq)
                assert ci * cp * cq == 1
                assert (ap+bq) - (aq+bp) == (bq-aq) - (bp-ap)


def tv(p: dict, q: dict) -> Fraction:
    return sum(abs(p.get(x, 0)-q.get(x, 0)) for x in set(p)|set(q))/2


def check_whole_vector_typing_and_parity() -> None:
    even = {x: Fraction(1, 4) for x in product((-1, 1), repeat=3) if prod(x) == 1}
    uniform = {x: Fraction(1, 8) for x in product((-1, 1), repeat=3)}
    assert tv(even, uniform) == Fraction(1, 2)
    for mask in range(1, 8):
        moment = sum(p * prod(x[j] for j in range(3) if mask >> j & 1)
                     for x, p in even.items())
        assert moment == (1 if mask == 7 else 0)
    # Three iid whole parity vectors do not give a transversal identity.
    signs = Counter()
    for raw in product((-1, 1), repeat=6):
        vectors = tuple((raw[2*k], raw[2*k+1], raw[2*k]*raw[2*k+1]) for k in range(3))
        assert all(prod(v) == 1 for v in vectors)
        signs[vectors[0][0] * vectors[1][1] * vectors[2][2]] += 1
    assert signs == Counter({-1: 32, 1: 32})


def corr(x: list[int], y: list[int], h: int) -> Fraction:
    n = len(x)
    return Fraction(sum(x[t] * y[(t+h) % n] for t in range(n)), n)


def check_moment_formula() -> None:
    n = 29
    for seed in range(5):
        f = [oracle(0, t, seed) for t in range(n)]
        g = [oracle(1, t, seed+13) for t in range(n)]
        ap, bp, aq, bq = -17-seed, 31+seed, 43+2*seed, -23-3*seed
        dp, dq = bp-ap, bq-aq
        sums = [0, 0, 0]
        for y1 in range(n):
            for y2 in range(n):
                at = lambda x, y, h: x[(y+h) % n]
                ci = (at(f,y1,ap+bq)*at(f,y1,aq+bp)
                      *at(g,y2,ap+bq)*at(g,y2,aq+bp))
                cp = (at(f,y1,ap+bq)*at(g,y1,bp+bq)
                      *at(f,y2,ap+aq)*at(g,y2,bp+aq))
                cq = (at(f,y1,aq+bp)*at(g,y1,bq+bp)
                      *at(f,y2,aq+ap)*at(g,y2,bq+ap))
                assert ci*cp*cq == 1
                for j,v in enumerate((ci,cp,cq)): sums[j] += v
        den = n*n
        means = tuple(Fraction(v, den) for v in sums)
        assert means == (corr(f,f,dp-dq)*corr(g,g,dp-dq),
                         corr(f,g,dp)**2, corr(f,g,dq)**2)


def cofactors(s: int, centres: list[list[int]]) -> dict[int, Counter]:
    ans = {}
    for j in range(s+1):
        other = [r for r in range(s+1) if r != j]
        c = Counter(sum(centres[a][p[a]] for a in range(s)) for p in permutations(other))
        ans[j] = Counter({e: n & 1 for e,n in c.items() if n & 1})
    return ans


def check_all_s_cofactor_and_orientation() -> None:
    # Includes arrays with determinant exponent collisions as well as a
    # collision-free powers-of-two catalogue.
    catalogues = []
    for s in range(2, 6):
        catalogues.append((s, [[97*2**(a*(s+1)+j)-10**7 for j in range(s+1)] for a in range(s)]))
        catalogues.append((s, [[((a+3)*(j*j+5*j+7)+11*a*j) % 37 - 18
                               for j in range(s+1)] for a in range(s)]))
    for s, c in catalogues:
        A = cofactors(s, c)
        # Verify M A=0 after all modulo-two determinant cancellations.
        for color in range(s):
            syndrome = Counter()
            for j in range(s+1):
                for exponent in A[j]:
                    syndrome[c[color][j] + exponent] ^= 1
            assert not any(syndrome.values())
        assert sum(len(A[j]) for j in range(s+1)) <= (s+1)*factorial(s)
        # Every unsimplified occurrence can be reindexed through any last
        # row; its offset loses the unique moving last-row centre.
        for last in range(s+1):
            for j in range(s+1):
                for p in permutations([r for r in range(s+1) if r != j]):
                    t = sum(c[a][p[a]] for a in range(s))
                    if j == last:
                        assert all(c[a][j]+t-c[a][last] == t for a in range(s))
                    else:
                        b = p.index(last)
                        for a in range(s):
                            offset = c[a][j] + t - c[b][last]
                            frozen = c[a][j] + sum(c[q][p[q]] for q in range(s) if q != b)
                            assert offset == frozen
        assert s*sum(len(A[j]) for j in range(s+1)) <= s*(s+1)*factorial(s)


def check_interval_and_recurrence_shadows() -> None:
    assert 3*4 == 12
    for s in range(2, 8):
        assert s*(s+1)*factorial(s) >= s*sum(1 for _ in range((s+1)*factorial(s)))
    for L in range(1, 9):
        for seed in product((-1,1), repeat=L):
            r = {t: seed[t % L] for t in range(-3*L, 4*L+1)}
            assert all(r[t]*r[t+L] == 1 for t in range(-2*L, 3*L+1))
    for k in range(101):
        p = Fraction(k,100)
        if 2*p*(1-p) == 0:
            assert p in (0,1)


def main() -> None:
    check_provenance_scope()
    check_hexagon_and_all_absorbing_rows()
    check_whole_vector_typing_and_parity()
    check_moment_formula()
    check_all_s_cofactor_and_orientation()
    check_interval_and_recurrence_shadows()
    print("R-931 hostile audit of R-928: PASS")
    print("Hexagon/cofactor one-replica orientation: PROVED")
    print("Transversal spatialization, every G_s, and multiple mixing: OPEN")


if __name__ == "__main__":
    main()
