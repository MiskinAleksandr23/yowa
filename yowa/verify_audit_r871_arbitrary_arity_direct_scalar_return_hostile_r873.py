#!/usr/bin/env python3
"""Independent exact checks for the R-873 hostile audit of frozen R-871."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r871_arbitrary_arity_direct_scalar_return_reduction.md"
AUDIT = ROOT / "audit_r871_arbitrary_arity_direct_scalar_return_hostile_r873.md"
PRIMARY_MANIFEST = ROOT / "arbitrary_arity_direct_scalar_return_reduction_r871.sha256"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        assert digest(ROOT / name.strip()) == expected, (path.name, name)


def check_pins() -> None:
    check_manifest(PRIMARY_MANIFEST)
    check_manifest(ROOT / "audit_direct_triple_scalar_return_r869.sha256")
    check_manifest(ROOT / "attained_graph_decoder_reroot_audited_r823.sha256")
    assert digest(PRIMARY_MANIFEST) == (
        "52525f421e880de0385547dbb1bd36e174360505651d121842d103f46ce432e1"
    )


def sign_product(values):
    out = 1
    for value in values:
        out *= value
    return out


def marginal(law, coordinates):
    out = {}
    for point, mass in law.items():
        key = tuple(point[i] for i in coordinates)
        out[key] = out.get(key, F(0)) + mass
    return out


def parity_law(s: int, rho: F):
    law = {}
    for ys in product((-1, 1), repeat=s):
        parity = sign_product(ys)
        for noise in (-1, 1):
            p_noise = (1 + rho * noise) / 2
            x = noise * parity
            point = (x,) + ys
            law[point] = law.get(point, F(0)) + F(1, 2**s) * p_noise
    return law


def conditional_expectation(law, x: int, function):
    denominator = sum(mass for point, mass in law.items() if point[0] == x)
    numerator = sum(mass * function(point)
                    for point, mass in law.items() if point[0] == x)
    return numerator / denominator


def check_parity_and_channel_scope() -> None:
    rho = F(2, 5)
    for s in range(2, 8):
        law = parity_law(s, rho)
        assert sum(law.values()) == 1
        all_coordinates = tuple(range(s + 1))

        for q in range(s + 1):
            for coordinates in combinations(all_coordinates, q):
                got = marginal(law, coordinates)
                assert set(got.values()) == {F(1, 2**q)}

        for x in (-1, 1):
            full = conditional_expectation(
                law, x, lambda point: sign_product(point[1:])
            )
            assert full == rho * x

            # Every proper centered Walsh response vanishes.
            for q in range(1, s):
                for subset in combinations(range(1, s + 1), q):
                    response = conditional_expectation(
                        law, x,
                        lambda point, subset=subset:
                        sign_product(point[i] for i in subset),
                    )
                    assert response == 0

            # But the full missing-role Markov channel is not zero.
            assert conditional_expectation(law, x, lambda point: F(1)) == 1
            # A noncentered function 1+Y_1 maps to its constant part 1.
            assert conditional_expectation(
                law, x, lambda point: 1 + point[1]
            ) == 1


def exclusion_products_are_positive_constants(tables) -> bool:
    s = len(tables)
    for omitted in range(s):
        values = set()
        for point in product((0, 1), repeat=s):
            value = 1
            for role in range(s):
                if role != omitted:
                    value *= tables[role][point[role]]
            values.add(value)
        if len(values) != 1 or next(iter(values)) <= 0:
            return False
    return True


def check_conditional_modulus_lemma() -> None:
    tables = tuple(product((0, 1, 2), repeat=2))
    for s in range(2, 6):
        for choice in product(tables, repeat=s):
            if exclusion_products_are_positive_constants(choice):
                assert all(row[0] == row[1] and row[0] > 0 for row in choice)


def distribution(samples):
    out = {}
    mass = F(1, len(samples))
    for sample in samples:
        out[sample] = out.get(sample, F(0)) + mass
    return out


def translated(law, shift: int, modulus: int):
    return {(x + shift) % modulus: mass for x, mass in law.items()}


def stabilizer(law, modulus: int):
    return {shift for shift in range(modulus)
            if translated(law, shift, modulus) == law}


def pair_is_independent(samples, modulus: int) -> bool:
    joint = distribution(samples)
    first = {}
    second = {}
    for (a, b), mass in joint.items():
        first[a] = first.get(a, F(0)) + mass
        second[b] = second.get(b, F(0)) + mass
    return all(joint.get((a, b), F(0)) == first.get(a, 0) * second.get(b, 0)
               for a in range(modulus) for b in range(modulus))


def check_common_haar_stabilizer() -> None:
    modulus = 12
    subgroup = {0, 4, 8}
    for s in range(2, 7):
        shifts = tuple((2 * i + 1) % modulus for i in range(s))
        cosets = [tuple(sorted((shift + h) % modulus for h in subgroup))
                  for shift in shifts]
        samples = []
        for values in product(*cosets):
            c = sum(values) % modulus
            samples.append(values + (c,))

        c_law = distribution([sample[-1] for sample in samples])
        assert stabilizer(c_law, modulus) == subgroup

        for i in range(s):
            triples = []
            for sample in samples:
                a = sample[i]
                b = sum(sample[k] for k in range(s) if k != i) % modulus
                c = sample[-1]
                triples.append((a, b, c))
            assert pair_is_independent([(a, b) for a, b, _ in triples], modulus)
            assert pair_is_independent([(a, c) for a, _, c in triples], modulus)
            assert pair_is_independent([(b, c) for _, b, c in triples], modulus)
            # Every split sees the same C law, hence the same exact stabilizer.
            assert stabilizer(distribution([c for _, _, c in triples]), modulus) == subgroup


def check_signed_full_separation() -> None:
    # A concrete arbitrary-signed selector: within and across rows all packet
    # addresses become separated without imposing an order type.
    for s in range(2, 7):
        coefficients = tuple((-1 if a % 2 else 1) * (a + 1)
                             for a in range(s))
        rows = []
        for j in range(1, 7):
            scale = 10 ** ((s + 2) * j)
            row = tuple(c * scale for c in coefficients)
            assert min(abs(x) for x in row) >= j
            assert min(abs(a - b) for a, b in combinations(row, 2)) >= j
            for old in rows:
                assert min(abs(a - b) for a in row for b in old) >= j
            rows.append(row)


def check_schur_tree_and_span() -> None:
    for theta in (F(1, 6), F(3, 8), F(7, 9)):
        assert theta - theta * theta == theta * (1 - theta) > 0
        for length in range(0, 11):
            amplitudes = []
            for word in product((0, 1), repeat=length):
                p_count = sum(word)
                q_count = length - p_count
                amplitudes.append(theta ** (p_count + 1)
                                  * (1 - theta) ** q_count)
            assert sum(amplitudes) == theta
            assert sum(a * a for a in amplitudes) == (
                theta * theta
                * (theta * theta + (1 - theta) ** 2) ** length
            )

        for n in range(1, 40):
            captured = n * theta * theta / (1 + (n - 1) * theta)
            residual = 1 - captured
            assert residual == ((1 - theta) * (1 + n * theta)
                                / (1 + (n - 1) * theta))
            assert residual > 1 - theta


def check_scope_and_repair() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for phrase in (
        "Equation (3.2) uses the already known `s`-fold mixing",
        "no unproved\n`2s`-fold mixing is invoked",
        "L_i=L for all i",
        "theta=1 is impossible for every finite s>=2",
        "G_graph-origin-s-packet-scalar-Schur-release",
        "Every channel using fewer than all `s` remote signs is zero",
        "grouping / Cartesian-power / moving-reader shortcut;              REJECTED",
        "unconditional arbitrary-arity induction / universal theorem;      OPEN",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "REPAIR — CORE REDUCTION ACCEPTED",
        "The conditional Markov channel is never the zero operator",
        "K_A|_(L2_0(mu^A))=0",
        "L_i=Stab(law(C))=L",
        "crossed tail Gram uses weak convergence, not 2s-mixing",
        "correct centered/full-top version",
        "G_graph-origin-s-packet-scalar-Schur-release                        OPEN",
        "universal multiple mixing                                           OPEN",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_parity_and_channel_scope()
    check_conditional_modulus_lemma()
    check_common_haar_stabilizer()
    check_signed_full_separation()
    check_schur_tree_and_span()
    check_scope_and_repair()
    print("R-873 hostile audit of R-871: REPAIR (wording-only); core PASS")


if __name__ == "__main__":
    main()
