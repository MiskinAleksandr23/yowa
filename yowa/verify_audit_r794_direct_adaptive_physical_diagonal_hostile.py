#!/usr/bin/env python3
"""Independent hostile checks for frozen R-794.

The checker uses exact complex rational arithmetic to verify the physical
orbit formula and the eta-versus-product mean-ergodic identity.  It also
enumerates an exact rational PI probability kernel, its three pair-product
marginals and the correctly typed relative-square square.  It does not
certify the open literal graph-origin invariant release or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r794_direct_adaptive_physical_diagonal_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r794_direct_adaptive_physical_diagonal_attack.py"
PRIMARY_MANIFEST = ROOT / "direct_adaptive_physical_diagonal_attack_r794.sha256"
AUDIT = ROOT / "audit_r794_direct_adaptive_physical_diagonal_hostile.md"

PINNED = {
    PRIMARY.name:
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    PRIMARY_CHECKER.name:
        "2b5629bade8d21a1acaa1de2081a134aad3549637ffa06967d2a1c900701ba56",
    PRIMARY_MANIFEST.name:
        "fa9b7478c9854eb3c1fa8a1ca9a8712e619cea8c829b79aef79334a0c49db999",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "r787_cantor_common_secret_spectral_attack.md":
        "12762c7e96c982f06a7e2a754ac391dc946a9f96183fe8e91dbd7b2ea27517de",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


C = tuple[Fraction, Fraction]
Vector = tuple[C, ...]
ZERO: C = (Fraction(0), Fraction(0))
ONE: C = (Fraction(1), Fraction(0))


def c(re: int | Fraction, im: int | Fraction = 0) -> C:
    return (Fraction(re), Fraction(im))


def cadd(left: C, right: C) -> C:
    return (left[0] + right[0], left[1] + right[1])


def csub(left: C, right: C) -> C:
    return (left[0] - right[0], left[1] - right[1])


def cmul(left: C, right: C) -> C:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def cconj(value: C) -> C:
    return (value[0], -value[1])


def cscale(scalar: int | Fraction, value: C) -> C:
    scalar = Fraction(scalar)
    return (scalar * value[0], scalar * value[1])


def csum(values) -> C:
    answer = ZERO
    for value in values:
        answer = cadd(answer, value)
    return answer


def cabs2(value: C) -> Fraction:
    return value[0] ** 2 + value[1] ** 2


def vshift(vector: Vector, amount: int) -> Vector:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def vadd(left: Vector, right: Vector) -> Vector:
    return tuple(cadd(a, b) for a, b in zip(left, right))


def vmul(left: Vector, right: Vector) -> Vector:
    return tuple(cmul(a, b) for a, b in zip(left, right))


def vscale(scalar: int | Fraction, vector: Vector) -> Vector:
    return tuple(cscale(scalar, value) for value in vector)


def vmean(vector: Vector) -> C:
    return cscale(Fraction(1, len(vector)), csum(vector))


def vp0(vector: Vector) -> Vector:
    mean = vmean(vector)
    return tuple(csub(value, mean) for value in vector)


def vinner(left: Vector, right: Vector) -> C:
    return cscale(
        Fraction(1, len(left)),
        csum(cmul(cconj(a), b) for a, b in zip(left, right)),
    )


def vnorm2(vector: Vector) -> Fraction:
    value = vinner(vector, vector)
    assert value[1] == 0
    return value[0]


def subset_sums(spacers: tuple[int, ...]) -> tuple[int, ...]:
    values = {0}
    for spacer in spacers:
        values |= {value + spacer for value in tuple(values)}
    return tuple(sorted(values))


def check_complex_recursion_and_orbit_formula() -> None:
    size = 17
    f: Vector = tuple(
        c((3 * index + 1) % 11 - 5, (5 * index + 2) % 13 - 6)
        for index in range(size)
    )
    g: Vector = tuple(
        c((7 * index + 4) % 17 - 8, (2 * index + 3) % 9 - 4)
        for index in range(size)
    )

    def y(start: int, end: int) -> Vector:
        return vp0(vmul(vshift(f, start), vshift(g, end)))

    for start, end, amount in product(range(4), range(4), range(1, 5)):
        assert y(start + amount, end + amount) == vshift(y(start, end), amount)

    spacers = (1, 5, 25)
    starts = subset_sums(spacers)
    terminal = sum(spacers)
    count = len(starts)
    for amount in (2, 7, 11):
        direct_terms = tuple(starts) + tuple(x + amount for x in starts)
        direct_terminal = terminal + amount
        direct = vscale(
            Fraction(1, 2 * count),
            tuple(
                csum(y(x, direct_terminal - x)[index] for x in direct_terms)
                for index in range(size)
            ),
        )

        h_plus = vscale(
            Fraction(1, count),
            tuple(csum(y(x, terminal - x + amount)[index] for x in starts)
                  for index in range(size)),
        )
        h_minus = vscale(
            Fraction(1, count),
            tuple(csum(y(x, terminal - x - amount)[index] for x in starts)
                  for index in range(size)),
        )
        recursion = vscale(Fraction(1, 2), vadd(h_plus, vshift(h_minus, amount)))
        assert direct == recursion

        cross = vinner(h_plus, vshift(h_minus, amount))
        norm_formula = (
            vnorm2(h_plus) + vnorm2(h_minus) + 2 * cross[0]
        ) / 4
        assert vnorm2(direct) == norm_formula

        # Directly instantiate Psi=((B_x,A_x)) and the bounded reader K_d.
        a_vectors = tuple(vshift(f, x) for x in starts)
        b_vectors = tuple(vshift(g, terminal - x) for x in starts)
        u_vectors = tuple(vshift(value, amount) for value in b_vectors)
        v_vectors = tuple(vshift(value, amount) for value in a_vectors)
        orbit_input = tuple(
            csum(
                cadd(
                    cmul(a_vectors[k][index], u_vectors[k][index]),
                    cmul(b_vectors[k][index], v_vectors[k][index]),
                )
                for k in range(count)
            )
            for index in range(size)
        )
        orbit_output = vp0(vscale(Fraction(1, 2 * count), orbit_input))
        assert orbit_output == direct


State = tuple[int, int]
PairState = tuple[State, State]
STATES: tuple[State, ...] = tuple(product(range(3), range(2)))


def wstate(state: State, amount: int = 1) -> State:
    z, u = state
    return ((z + amount) % 3, (u + amount) % 2)


def kval(index: int, state: State) -> C:
    z, u = state
    return c((2 * z + 3 * u + index) % 7 - 3,
             (z + 2 * u + 2 * index) % 5 - 2)


def hval(index: int, state: State) -> C:
    z, u = state
    return c((3 * z + u + 2 * index) % 11 - 5,
             (2 * z + 3 * u + index) % 7 - 3)


def pair_integral(pairs: tuple[PairState, ...], function) -> C:
    return cscale(Fraction(1, len(pairs)), csum(function(pair) for pair in pairs))


def check_complex_eta_product_mean_ergodic_identity() -> None:
    # Endpoint A=(z,u) is a two-point extension of the 3-cycle source.
    # eta shares z and samples u,u' independently; m is fully independent.
    eta: tuple[PairState, ...] = tuple(
        ((z, u), (z, up)) for z in range(3) for u in range(2) for up in range(2)
    )
    product_measure: tuple[PairState, ...] = tuple(product(STATES, repeat=2))
    catalogue = range(3)
    period = 6

    def endpoint_h(amount: int, state: State) -> C:
        return cscale(
            Fraction(1, 3),
            csum(cmul(kval(i, state), hval(i, wstate(state, amount)))
                 for i in catalogue),
        )

    def source_centered(amount: int) -> tuple[C, ...]:
        jh = tuple(
            cscale(Fraction(1, 2), csum(endpoint_h(amount, (z, u)) for u in range(2)))
            for z in range(3)
        )
        mean = cscale(Fraction(1, 3), csum(jh))
        return tuple(csub(value, mean) for value in jh)

    lhs = sum(
        (sum(cabs2(value) for value in source_centered(amount)) / 3
         for amount in range(period)),
        Fraction(0),
    ) / period

    rhs = ZERO
    for i, j in product(catalogue, repeat=2):
        def d(pair: PairState, i=i, j=j) -> C:
            left, right = pair
            return cmul(kval(i, left), cconj(kval(j, right)))

        def projected_e(pair: PairState, i=i, j=j) -> C:
            left, right = pair
            return cscale(
                Fraction(1, period),
                csum(
                    cmul(hval(i, wstate(left, amount)),
                         cconj(hval(j, wstate(right, amount))))
                    for amount in range(period)
                ),
            )

        eta_term = pair_integral(eta, lambda pair: cmul(d(pair), projected_e(pair)))
        product_term = pair_integral(
            product_measure,
            lambda pair: cmul(d(pair), projected_e(pair)),
        )
        rhs = cadd(rhs, cscale(Fraction(1, 9), csub(eta_term, product_term)))

    assert rhs == (lhs, Fraction(0))
    assert lhs >= 0


Source = tuple[int, int, int, int]
Remote = tuple[int, int, int, int]


def check_exact_positive_pi_full_top_stress() -> None:
    # delta=24/25 makes sqrt(1+delta)=7/5 and sqrt(1-delta)=1/5,
    # so the complete probability table remains rational.
    delta = Fraction(24, 25)
    alpha = Fraction(1, 2)

    def root(h: int) -> Fraction:
        return Fraction(7, 5) if h == 1 else Fraction(1, 5)

    def r(epsilon: int, h: int) -> Fraction:
        return alpha * epsilon * root(h)

    def kernel(a: int, cc: int, rr: Fraction) -> Fraction:
        return Fraction(1, 4) * (1 + a * cc * rr)

    sources: tuple[Source, ...] = tuple(product((-1, 1), repeat=4))
    remotes: tuple[Remote, ...] = tuple(product((-1, 1), repeat=4))
    joint: dict[tuple[Source, Remote], Fraction] = {}
    conditional: dict[Source, dict[Remote, Fraction]] = {}
    for source in sources:
        e0, e1, h0, h1 = source
        r0, r1 = r(e0, h0), r(e1, h1)
        assert abs(r0) < 1 and abs(r1) < 1
        table: dict[Remote, Fraction] = {}
        for remote in remotes:
            a0, cc0, a1, cc1 = remote
            probability = kernel(a0, cc0, r0) * kernel(a1, cc1, r1)
            assert probability > 0
            table[remote] = probability
            joint[(source, remote)] = Fraction(1, len(sources)) * probability
        assert sum(table.values(), Fraction(0)) == 1
        conditional[source] = table
    assert sum(joint.values(), Fraction(0)) == 1

    # Source-A and source-C are product; the two complete remote windows
    # are also product despite their source-conditioned correlations.
    for source in sources:
        for a_pair in product((-1, 1), repeat=2):
            probability = sum(
                joint[(source, remote)] for remote in remotes
                if (remote[0], remote[2]) == a_pair
            )
            assert probability == Fraction(1, 64)
        for c_pair in product((-1, 1), repeat=2):
            probability = sum(
                joint[(source, remote)] for remote in remotes
                if (remote[1], remote[3]) == c_pair
            )
            assert probability == Fraction(1, 64)

    for a_pair in product((-1, 1), repeat=2):
        for c_pair in product((-1, 1), repeat=2):
            probability = sum(
                weight for (source, remote), weight in joint.items()
                if (remote[0], remote[2]) == a_pair
                and (remote[1], remote[3]) == c_pair
            )
            assert probability == Fraction(1, 16)

    # Pairwise product does not make the triple product: A0*C0 correlates
    # with the source observable r0.
    triple = sum(
        weight * remote[0] * remote[1] * r(source[0], source[2])
        for (source, remote), weight in joint.items()
    )
    assert triple == alpha**2 > 0

    q_values: dict[Source, Fraction] = {}
    relative_values: dict[Source, Fraction] = {}
    for source in sources:
        table = conditional[source]
        q = sum(
            probability * remote[0] * remote[1] * remote[2] * remote[3]
            for remote, probability in table.items()
        )
        expected_q = r(source[0], source[2]) * r(source[1], source[3])
        assert q == expected_q
        q_values[source] = q

        # F=p_0(x)p_0(x'), W F=p_1(x)p_1(x') for real p=A*C.
        relative = sum(
            p_left * p_right
            * left[0] * left[1] * left[2] * left[3]
            * right[0] * right[1] * right[2] * right[3]
            for left, p_left in table.items()
            for right, p_right in table.items()
        )
        assert relative == q**2
        relative_values[source] = relative

        assert sum(probability * (remote[0] * remote[1]) ** 2
                   for remote, probability in table.items()) == 1

    square_mean = sum(relative_values.values(), Fraction(0)) / len(sources)
    assert square_mean == alpha**4
    centered = {
        source: value - square_mean for source, value in relative_values.items()
    }
    for source, value in centered.items():
        _, _, h0, h1 = source
        expected = alpha**4 * (delta * (h0 + h1) + delta**2 * h0 * h1)
        assert value == expected
    norm_squared = sum((value**2 for value in centered.values()), Fraction(0)) / len(sources)
    assert norm_squared == alpha**8 * (2 * delta**2 + delta**4) > 0


def check_scope() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for marker in (
        "F(mathcal A)=p(x)conjugate(p(x'))",
        "G=F",
        "relative-square identity",
        "complete finite polarized catalogue",
        "P_eta",
        "P_m",
        "not claimed to be a cluster",
        "Nor does (4.7) show that every later adaptive packet",
        "G_direct-adaptive-relative-square-invariant-release",
        "No universal multiple-mixing theorem",
    ):
        assert marker in primary, marker

    for marker in (
        "PASS without primary repair",
        "placement of the conjugate",
        "nontrivial two-point extension",
        "For every `L` and `epsilon>0`",
        "F(x,x')=p(x)conjugate(p(x'))",
        "three pair-product marginals",
        "not a WOT cluster",
        "NOT CLAIMED",
        "No primary file was modified by this audit",
    ):
        assert marker in audit, marker

    forbidden = (
        "R-794 proves universal multiple mixing",
        "the PI stress is a graph-origin counterexample",
        "literal same-row graph origin\n -> cancellation of E_d^inv;                               PROVED",
    )
    for marker in forbidden:
        assert marker not in primary
        assert marker not in audit


def main() -> None:
    check_pins_and_manifest()
    check_complex_recursion_and_orbit_formula()
    check_complex_eta_product_mean_ergodic_identity()
    check_exact_positive_pi_full_top_stress()
    check_scope()
    print("Hostile R794 direct physical-diagonal audit checks: PASS")
    print("Certified: complex orbit/norm typing, eta-minus-product invariant, exact positive PI stress")
    print("Scope: conditional closure valid; literal same-row graph invariant release remains OPEN")


if __name__ == "__main__":
    main()

