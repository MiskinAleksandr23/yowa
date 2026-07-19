#!/usr/bin/env python3
"""Independent hostile exact checker for R-692.

Only the Python standard library and exact integer/Fraction arithmetic are
used.  Finite checks are witnesses for the algebraic ledgers; the infinite
mixing statements are audited proof-theoretically in the companion report.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


LEDGER: list[str] = []


def record(label: str, value: object = "ok") -> None:
    LEDGER.append(f"{label}={value}")


def mul(xs) -> int:
    ans = 1
    for x in xs:
        ans *= x
    return ans


def walsh(x: tuple[int, ...], mask: int) -> int:
    return mul(x[i] for i in range(len(x)) if mask & (1 << i))


def nu_weight(x: tuple[int, ...], rho: Fraction) -> Fraction:
    return Fraction(1, 2 ** len(x)) * (1 + rho * mul(x))


def nu_moment(r: int, rho: Fraction, mask: int) -> Fraction:
    return sum(
        (nu_weight(x, rho) * walsh(x, mask) for x in product((-1, 1), repeat=r)),
        Fraction(0),
    )


def determinant(a: list[list[Fraction]]) -> Fraction:
    a = [row[:] for row in a]
    n = len(a)
    ans = Fraction(1)
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            ans = -ans
        p = a[j][j]
        ans *= p
        for k in range(j, n):
            a[j][k] /= p
        for i in range(j + 1, n):
            q = a[i][j]
            if q:
                for k in range(j, n):
                    a[i][k] -= q * a[j][k]
    return ans


def assert_all_principal_minors_nonnegative(a: list[list[Fraction]]) -> None:
    n = len(a)
    for mask in range(1, 1 << n):
        keep = [i for i in range(n) if mask & (1 << i)]
        minor = [[a[i][j] for j in keep] for i in keep]
        assert determinant(minor) >= 0


def check_walsh_and_toggle_spectra() -> None:
    rhos = (Fraction(-1), Fraction(-3, 5), Fraction(0), Fraction(4, 7), Fraction(1))
    for r in range(3, 8):
        full = (1 << r) - 1
        for rho in rhos:
            weights = [nu_weight(x, rho) for x in product((-1, 1), repeat=r)]
            assert min(weights) >= 0 and sum(weights) == 1
            moments = [nu_moment(r, rho, mask) for mask in range(1 << r)]
            assert moments[0] == 1 and moments[full] == rho
            assert all(moments[m] == 0 for m in range(1, full))

            # Complementary-pair diagonalization: (e_A +/- e_Ac) have
            # eigenvalues 1 +/- rho, with exactly 2^(r-1) pairs.
            reps = [a for a in range(1 << r) if a < (full ^ a)]
            assert len(reps) == 1 << (r - 1)
            for a in reps:
                ac = full ^ a
                assert moments[a ^ a] == moments[ac ^ ac] == 1
                assert moments[a ^ ac] == rho
                assert 1 + rho >= 0 and 1 - rho >= 0

            # Toggle Gram [[I,rho I],[rho I,I]] for every role pair.
            masks = [1 << i for i in range(r)] + [full ^ (1 << i) for i in range(r)]
            for i, mi in enumerate(masks):
                for j, mj in enumerate(masks):
                    got = moments[mi ^ mj]
                    if (i < r) == (j < r):
                        want = Fraction(int(i % r == j % r))
                    else:
                        want = rho if i % r == j % r else Fraction(0)
                    assert got == want

            # A deterministic full SOS ledger, including singular endpoints.
            coeff = [((11 * a + 5) % 13) - 6 for a in range(1 << r)]
            direct = sum(
                (
                    nu_weight(x, rho)
                    * sum(coeff[a] * walsh(x, a) for a in range(1 << r)) ** 2
                    for x in product((-1, 1), repeat=r)
                ),
                Fraction(0),
            )
            paired = sum(
                (
                    coeff[a] ** 2
                    + coeff[full ^ a] ** 2
                    + 2 * rho * coeff[a] * coeff[full ^ a]
                    for a in reps
                ),
                Fraction(0),
            )
            assert direct == paired and direct >= 0
    record("walsh_toggle_all_r_sample", "r=3..7,endpoints")


def conditional_arm_weight(y: tuple[int, ...], anchor: int, rho: Fraction) -> Fraction:
    return Fraction(1, 2 ** len(y)) * (1 + rho * anchor * mul(y))


def check_reflection_square_and_hankel() -> None:
    for arm_r in range(2, 6):
        rho = Fraction(3, 7)
        arms = list(product((-1, 1), repeat=arm_r))
        joint: dict[tuple[tuple[int, ...], tuple[int, ...]], Fraction] = defaultdict(Fraction)
        for s, y, z in product((-1, 1), arms, arms):
            joint[(y, z)] += (
                Fraction(1, 2)
                * conditional_arm_weight(y, s, rho)
                * conditional_arm_weight(z, s, rho)
            )
        assert sum(joint.values(), Fraction(0)) == 1
        full = (1 << arm_r) - 1
        for a in range(1 << arm_r):
            for b in range(1 << arm_r):
                got = sum(
                    (p * walsh(y, a) * walsh(z, b) for (y, z), p in joint.items()),
                    Fraction(0),
                )
                want = 1 if a == b == 0 else rho * rho if a == b == full else 0
                assert got == want

    lam = Fraction(-5, 11)
    c0, c1, c2 = 1 + lam * lam, lam, Fraction(0)
    assert determinant([[c0, c1], [c1, c2]]) == -lam * lam < 0
    rho = Fraction(-4, 5)
    block = [[Fraction(1), rho], [rho, Fraction(1)]]
    assert_all_principal_minors_nonnegative(block)
    record("reflection_square_spectrum", "1,rho^2,0")
    record("hankel_minor", -lam * lam)


def check_bessel_and_r3_geometry() -> None:
    # Exhaust every sign C on a three-dimensional fair cube.  Here the site
    # Gram is I, so the fixed-core theorem is exactly sum_j <C,X_j>^2 <= 1.
    cube = list(product((-1, 1), repeat=3))
    for values in product((-1, 1), repeat=len(cube)):
        a = [
            sum((Fraction(values[k] * cube[k][j], len(cube)) for k in range(len(cube))), Fraction(0))
            for j in range(3)
        ]
        assert sum((x * x for x in a), Fraction(0)) <= 1

    a, b, c = -7, 4, 30
    reflected = a + b - c
    gap = min(b - a, c - b, c - a)
    assert c - reflected == 2 * c - a - b == (c - a) + (c - b)
    assert c - reflected >= 2 * gap

    # On an AP the reflected triple is exactly a translate, so tau=rho and
    # the asymptotically orthogonal two-extension Gram gives |rho|<=1/sqrt(2).
    n = 17
    p = (0, n, 2 * n)
    q = (0, n, -n)
    assert tuple(sorted(q)) == tuple(x - n for x in p)
    rho = Fraction(7, 10)
    limiting = [[Fraction(1), rho, rho], [rho, 1, 0], [rho, 0, 1]]
    assert determinant(limiting) == 1 - 2 * rho * rho > 0
    rho_bad = Fraction(4, 5)
    limiting_bad = [[Fraction(1), rho_bad, rho_bad], [rho_bad, 1, 0], [rho_bad, 0, 1]]
    assert determinant(limiting_bad) == 1 - 2 * rho_bad * rho_bad < 0
    record("moving_core_bessel_exhaustive", "all_256_C_on_cube3")
    record("r3_reflection_separation", c - reflected)


def matmul(a: list[list[Fraction]], b: list[list[Fraction]]) -> list[list[Fraction]]:
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), Fraction(0)) for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matpow(a: list[list[Fraction]], n: int) -> list[list[Fraction]]:
    ans = [[Fraction(int(i == j)) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            ans = matmul(ans, a)
        a = matmul(a, a)
        n //= 2
    return ans


def check_row_first_replica_extraction() -> None:
    # Exact illustration in a primitive stationary two-state Markov shift.
    # The proof in the report covers arbitrary finite partitions.
    p = [[Fraction(3, 4), Fraction(1, 4)], [Fraction(1, 4), Fraction(3, 4)]]
    shifts = (0, 12, 29, 51)
    forbidden = {-9, -4, 0, 4, 9}
    assert all(abs(y - x) > 10 and (y - x) not in forbidden for x, y in combinations(shifts, 2))
    powers = {g: matpow(p, g) for g in set(y - x for x, y in zip(shifts, shifts[1:]))}
    law: dict[tuple[int, ...], Fraction] = {}
    for xs in product(range(2), repeat=len(shifts)):
        prob = Fraction(1, 2)
        for i in range(len(xs) - 1):
            prob *= powers[shifts[i + 1] - shifts[i]][xs[i]][xs[i + 1]]
        law[xs] = prob
    tv = sum((abs(v - Fraction(1, 2 ** len(shifts))) for v in law.values()), Fraction(0)) / 2
    assert tv < Fraction(1, 1000)
    record("row_first_markov_TV", tv)


def binary_transition(state: tuple[int, ...], z: int, d: tuple[int, ...], rho: Fraction) -> Fraction:
    return Fraction(1, 2) * (1 + rho * z * mul(state[i] for i in d[:-1]))


def binary_history_law(
    d: tuple[int, ...], output_count: int, rho: Fraction
) -> dict[tuple[int, ...], Fraction]:
    b = d[-1]
    law: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for initial in product((-1, 1), repeat=b):
        for outputs in product((-1, 1), repeat=output_count):
            state = initial
            prob = Fraction(1, 2**b)
            for z in outputs:
                prob *= binary_transition(state, z, d, rho)
                state = state[1:] + (z,)
            law[initial + outputs] += prob
    assert sum(law.values(), Fraction(0)) == 1
    return law


def rows_from_history(history: tuple[int, ...], d: tuple[int, ...], qs: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(history[q + x] for q in qs for x in d)


def binary_rows_law(
    d: tuple[int, ...], qs: tuple[int, ...], rho: Fraction
) -> dict[tuple[int, ...], Fraction]:
    out_count = max(qs) + 1
    histories = binary_history_law(d, out_count, rho)
    ans: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for h, p in histories.items():
        ans[rows_from_history(h, d, qs)] += p
    return ans


def check_binary_markov_compiler() -> None:
    rho = Fraction(2, 5)
    for d, length in (((0, 3, 7), 3), ((0, 2, 4, 6), 2)):
        b = d[-1]
        assert min(y - x for x, y in combinations(d, 2)) >= length

        # Incoming uniform b-block stationarity, exhaustively.
        for new in product((-1, 1), repeat=b):
            incoming = sum(
                (
                    Fraction(1, 2**b)
                    * binary_transition((oldest,) + new[:-1], new[-1], d, rho)
                    for oldest in (-1, 1)
                ),
                Fraction(0),
            )
            assert incoming == Fraction(1, 2**b)

        # Every de Bruijn edge is positive.  Appending the target b-word
        # reaches it in b steps, so P^b is entrywise positive.
        states = list(product((-1, 1), repeat=b))
        for start in states:
            for target in states:
                state = start
                path = Fraction(1)
                for z in target:
                    path *= binary_transition(state, z, d, rho)
                    state = state[1:] + (z,)
                assert state == target and path > 0

        # Full joint law, not merely separate row marginals.
        got = binary_rows_law(d, tuple(range(length)), rho)
        r = len(d)
        for flat in product((-1, 1), repeat=r * length):
            want = Fraction(1)
            for j in range(length):
                want *= nu_weight(flat[j * r : (j + 1) * r], rho)
            assert got[flat] == want

    # Arbitrary signed finite common shifts reduce, by stationarity, to a
    # subset of one consecutive window.  Gap >= window length is essential.
    d = (0, 4, 9)
    signed_qs = (-2, 0, 1)
    qs = tuple(q - min(signed_qs) for q in signed_qs)
    assert max(qs) + 1 == 4 <= min(y - x for x, y in combinations(d, 2))
    got = binary_rows_law(d, qs, rho)
    for flat in product((-1, 1), repeat=len(d) * len(qs)):
        want = Fraction(1)
        for j in range(len(qs)):
            want *= nu_weight(flat[j * len(d) : (j + 1) * len(d)], rho)
        assert got[flat] == want

    # Quantifier guard for section 6.2: a pre-fixed tight shape and a wider
    # translate window can overlap.  Its rows are not iid; Theorem 6.1 does
    # not apply because min gap < window length.
    d_tight, qs_tight = (0, 2, 5), (0, 2)
    got_tight = binary_rows_law(d_tight, qs_tight, rho)
    witness = (-1, -1, -1, 1, -1, -1)  # shared site would need -1=+1
    assert got_tight[witness] == 0
    assert nu_weight(witness[:3], rho) * nu_weight(witness[3:], rho) > 0

    # r=3 reflected-neighbor constants in the compiler.
    rho3 = Fraction(2, 3)
    ap = (0, 2, 4)
    ap_history = binary_history_law(ap, 3, rho3)  # through physical time 6
    moment = lambda times: sum(
        (p * mul(h[t] for t in times) for h, p in ap_history.items()), Fraction(0)
    )
    assert moment((0, 2, 4)) == rho3
    assert moment((0, 6)) == rho3 * rho3
    nonap = (0, 2, 5)
    nonap_history = binary_history_law(nonap, 1, rho3)
    tau = sum(
        (p * h[0] * h[3] * h[5] for h, p in nonap_history.items()), Fraction(0)
    )
    assert tau == 0
    record("binary_compiler", "stationary,P^b>0,iid_L")
    record("section_6_2_overlap_guard", "min_gap>=translate_span+1")
    record("r3_AP_compiler_endpoint_corr", rho3 * rho3)


def q_transition(
    state: tuple[int, ...], z: int, d: tuple[int, ...], q: int, epsilon: Fraction
) -> Fraction:
    target = sum(state[i] for i in d[:-1]) % q
    return (1 - epsilon) / q + epsilon * int(z == target)


def q_row_weight(row: tuple[int, ...], q: int, epsilon: Fraction) -> Fraction:
    target = sum(row[:-1]) % q
    return Fraction(1, q ** (len(row) - 1)) * (
        (1 - epsilon) / q + epsilon * int(row[-1] == target)
    )


def check_quasigroup_compiler() -> None:
    q, epsilon = 3, Fraction(3, 8)
    d, length = (0, 2, 4, 6), 2
    b, r = d[-1], len(d)

    for new in product(range(q), repeat=b):
        incoming = sum(
            (
                Fraction(1, q**b)
                * q_transition((oldest,) + new[:-1], new[-1], d, q, epsilon)
                for oldest in range(q)
            ),
            Fraction(0),
        )
        assert incoming == Fraction(1, q**b)
    assert (1 - epsilon) / q > 0

    joint: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for initial in product(range(q), repeat=b):
        for outputs in product(range(q), repeat=length):
            state = initial
            prob = Fraction(1, q**b)
            for z in outputs:
                prob *= q_transition(state, z, d, q, epsilon)
                state = state[1:] + (z,)
            flat = tuple(
                (initial[x + shift] if x + shift < b else outputs[x + shift - b])
                for shift in range(length)
                for x in d
            )
            joint[flat] += prob
    assert sum(joint.values(), Fraction(0)) == 1
    for flat in product(range(q), repeat=r * length):
        want = q_row_weight(flat[:r], q, epsilon) * q_row_weight(flat[r:], q, epsilon)
        assert joint[flat] == want

    row_dist = {row: q_row_weight(row, q, epsilon) for row in product(range(q), repeat=r)}
    for size in range(r):
        for keep in combinations(range(r), size):
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for row, p in row_dist.items():
                marginal[tuple(row[i] for i in keep)] += p
            assert len(marginal) == q**size
            assert set(marginal.values()) == {Fraction(1, q**size)}
    record("quasigroup_compiler", "stationary,positive,iid_L,all_proper_marginals")


def positive_differences(p: tuple[int, ...]) -> set[int]:
    return {y - x for x, y in combinations(p, 2)}


def check_sidon_and_radius_geometry() -> None:
    for r in range(3, 7):
        b0 = 3
        b1 = 2 * b0 ** (r - 1) + 1
        b2 = 2 * b1 ** (r - 1) + 1
        shapes = [tuple([0] + [b**j for j in range(1, r)]) for b in (b0, b1, b2)]
        spectra = []
        for p in shapes:
            diffs = [y - x for x, y in combinations(p, 2)]
            assert len(set(diffs)) == len(diffs)
            spectra.append(set(diffs))
            pair_sums = [x + y for i, x in enumerate(p) for y in p[i:]]
            assert len(set(pair_sums)) == len(pair_sums)

            # Exhaust every translation that can have nonempty intersection.
            for q in {x - y for x in p for y in p}:
                if q == 0:
                    continue
                shifted = {x + q for x in p}
                assert len(set(p) & shifted) <= 1
                assert len(set(p) ^ shifted) >= 2 * r - 2
            # Exhaust all possible nonempty reflection centers.
            for s in {x + y for x in p for y in p}:
                reflected = {s - x for x in p}
                assert len(set(p) & reflected) <= 2

        for left, right in combinations(spectra, 2):
            assert left.isdisjoint(right)
        for p, q in combinations(shapes, 2):
            for shift in {x - y for x in p for y in q}:
                assert len(set(p) & {y + shift for y in q}) <= 1

    radius = 4
    roles = (-30, -5, 20, 51)
    supports = ({-4, 0}, {-3, 4}, {-1, 2}, {0, 4})
    translated = [{roles[i] + s for s in supports[i]} for i in range(4)]
    assert min(abs(x - y) for x, y in combinations(roles, 2)) > 2 * radius
    assert all(left.isdisjoint(right) for left, right in combinations(translated, 2))
    parity_support: set[int] = set()
    for s in translated:
        parity_support ^= s
    assert parity_support
    record("sidon_geometry", "r=3..6,all_aligning_translates/reflections")
    record("fixed_radius_guard", len(parity_support))


FOURIER = {-2: Fraction(1, 4), -1: Fraction(1, 4), 1: Fraction(1, 4), 2: Fraction(1, 4)}


def torus_distinct_moment(times: tuple[int, ...]) -> Fraction:
    assert len(set(times)) == len(times)
    if not times:
        return Fraction(1)
    ans = Fraction(0)
    for ks in product(FOURIER, repeat=len(times)):
        if sum(ks) == 0 and sum(n * k for n, k in zip(times, ks)) == 0:
            ans += mul(FOURIER[k] for k in ks)
    return ans


def torus_sign_product(times: tuple[int, ...]) -> Fraction:
    odd = tuple(sorted(t for t, count in Counter(times).items() if count % 2))
    return torus_distinct_moment(odd)


def check_cross_row_completion_and_torus() -> None:
    rho = Fraction(3, 8)
    for k in range(1, 9):
        c = [
            [((1 - rho * rho) if i == j else 0) + rho * rho for j in range(k)]
            for i in range(k)
        ]
        augmented = [[Fraction(1)] + [rho] * k]
        augmented += [[rho] + row for row in c]
        assert_all_principal_minors_nonnegative(augmented)
        schur = [[c[i][j] - rho * rho for j in range(k)] for i in range(k)]
        assert schur == [
            [1 - rho * rho if i == j else 0 for j in range(k)] for i in range(k)
        ]

    for n in range(-8, 9):
        for m in range(-8, 9):
            if n != m:
                assert torus_distinct_moment((n, m)) == 0
    for n in range(-12, 13):
        if n:
            assert torus_distinct_moment((0, n, 2 * n)) == Fraction(1, 32)

    # The fixed two-site block observable exposes failure of twofold mixing.
    for q in range(4, 25):
        assert torus_sign_product((0, 1, q, q + 1)) == Fraction(1, 64)

    # A hostile cross-AP Gram audit in the same scalar process.
    ns = (3, 5, 11, 23)
    means = [torus_sign_product((0, n, 2 * n)) for n in ns]
    gram = [
        [torus_sign_product((0, n, 2 * n, 0, m, 2 * m)) for m in ns]
        for n in ns
    ]
    augmented = [[Fraction(1)] + means] + [[means[i]] + gram[i] for i in range(len(ns))]
    assert_all_principal_minors_nonnegative(augmented)
    assert set(gram[i][j] for i in range(len(ns)) for j in range(len(ns)) if i != j) == {
        Fraction(1, 128)
    }
    record("canonical_cross_row_completion", "K<=8,all_principal_minors")
    record("torus_pairs_AP", "pair=0,AP=1/32")
    record("torus_fixed_block_nonmixing", Fraction(1, 64))
    record("torus_cross_AP_offdiag", Fraction(1, 128))


def main() -> None:
    check_walsh_and_toggle_spectra()
    check_reflection_square_and_hankel()
    check_bessel_and_r3_geometry()
    check_row_first_replica_extraction()
    check_binary_markov_compiler()
    check_quasigroup_compiler()
    check_sidon_and_radius_geometry()
    check_cross_row_completion_and_torus()
    payload = "\n".join(LEDGER).encode()
    source_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    print(f"independent R-692 hostile checks: PASS ({len(LEDGER)} ledgers)")
    print(f"LEDGER_SHA256 {sha256(payload).hexdigest()}")
    print(f"SOURCE_SHA256 {source_hash}")


if __name__ == "__main__":
    main()
