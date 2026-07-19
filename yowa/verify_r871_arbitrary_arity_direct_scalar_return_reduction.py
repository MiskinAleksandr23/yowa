#!/usr/bin/env python3
"""Finite exact checks for R-871's arbitrary-arity scalar normal form."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r871_arbitrary_arity_direct_scalar_return_reduction.md"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        assert digest(ROOT / name.strip()) == expected, (path.name, name)


def check_pins() -> None:
    check_manifest(ROOT / "audit_direct_triple_scalar_return_r869.sha256")
    check_manifest(ROOT / "attained_graph_decoder_reroot_audited_r823.sha256")
    assert digest(ROOT / "direct_triple_scalar_return_reduction_r865.sha256") == (
        "a24689874f0b49ecd1896590ac35f2c883f2b5335ebb3e87f3183af7daf8cabb"
    )


def marginal(law, subset):
    out = {}
    for point, mass in law.items():
        key = tuple(point[i] for i in subset)
        out[key] = out.get(key, F(0)) + mass
    return out


def check_noisy_parity_arity_wall() -> None:
    rho = F(1, 3)
    for s in range(2, 7):
        law = {}
        for ys in product((-1, 1), repeat=s):
            parity = 1
            for y in ys:
                parity *= y
            for b in (-1, 1):
                pb = (1 + rho * b) / 2
                x = b * parity
                point = (x,) + ys
                law[point] = law.get(point, F(0)) + F(1, 2**s) * pb
        assert sum(law.values()) == 1

        # Every proper marginal is the fair product law.
        coordinates = tuple(range(s + 1))
        for q in range(s + 1):
            for subset in combinations(coordinates, q):
                got = marginal(law, subset)
                assert len(got) == 2**q
                assert all(mass == F(1, 2**q) for mass in got.values())

        # Full top conditional response is rho*x.
        for x in (-1, 1):
            px = sum(m for point, m in law.items() if point[0] == x)
            num = F(0)
            for point, mass in law.items():
                if point[0] != x:
                    continue
                char = 1
                for y in point[1:]:
                    char *= y
                num += mass * char
            assert num / px == rho * x

        # Every nonempty proper remote character has zero conditional output.
        for q in range(1, s):
            for remote_subset in combinations(range(1, s + 1), q):
                for x in (-1, 1):
                    px = sum(m for point, m in law.items() if point[0] == x)
                    num = sum(
                        mass * product_sign(point[i] for i in remote_subset)
                        for point, mass in law.items() if point[0] == x
                    )
                    assert num / px == 0


def product_sign(values):
    out = 1
    for value in values:
        out *= value
    return out


def exclusion_products_constant(moduli) -> bool:
    s = len(moduli)
    for omitted in range(s):
        values = set()
        for point in product((0, 1), repeat=s):
            value = 1
            for a in range(s):
                if a != omitted:
                    value *= moduli[a][point[a]]
            values.add(value)
        if len(values) != 1:
            return False
    return True


def check_modulus_normalization() -> None:
    # On two-point role spaces, the conditional second-moment identities
    # force every positive modulus to be constant.  Exhaust all {1,2} tables.
    possible_role_tables = ((1, 1), (1, 2), (2, 1), (2, 2))
    for s in range(2, 7):
        for moduli in product(possible_role_tables, repeat=s):
            if exclusion_products_constant(moduli):
                assert all(row[0] == row[1] for row in moduli)


def joint_distribution(samples):
    out = {}
    mass = F(1, len(samples))
    for sample in samples:
        out[sample] = out.get(sample, F(0)) + mass
    return out


def independent_pair(joint, first_values, second_values) -> bool:
    p1 = {}
    p2 = {}
    for (a, b), mass in joint.items():
        p1[a] = p1.get(a, F(0)) + mass
        p2[b] = p2.get(b, F(0)) + mass
    return all(joint.get((a, b), F(0)) == p1[a] * p2[b]
               for a in first_values for b in second_values)


def check_phase_grouping_pattern() -> None:
    # Finite cyclic Haar model of C=A_i+B_i: the three variables are pairwise
    # independent and all use the same translation stabilizer.
    for modulus in (2, 3, 5, 7):
        for s in range(2, 6):
            tuples = list(product(range(modulus), repeat=s))
            for i in range(s):
                samples = []
                for values in tuples:
                    a = values[i]
                    b = sum(values[k] for k in range(s) if k != i) % modulus
                    c = (a + b) % modulus
                    samples.append((a, b, c))
                ab = joint_distribution([(a, b) for a, b, _ in samples])
                ac = joint_distribution([(a, c) for a, _, c in samples])
                bc = joint_distribution([(b, c) for _, b, c in samples])
                universe = range(modulus)
                assert independent_pair(ab, universe, universe)
                assert independent_pair(ac, universe, universe)
                assert independent_pair(bc, universe, universe)


def check_scalar_schur_and_tree() -> None:
    for theta in (F(1, 7), F(2, 5), F(3, 4), F(9, 10)):
        # Ideal three-row residual.
        residual = theta - theta * theta
        assert residual == theta * (1 - theta) > 0

        # Sum of all P/Q word limits and their squared masses.
        for intermediate in range(0, 10):
            amplitudes = []
            for word in product((0, 1), repeat=intermediate):
                p_count = sum(word)
                q_count = intermediate - p_count
                amplitudes.append(theta ** (p_count + 1)
                                  * (1 - theta) ** q_count)
            assert sum(amplitudes) == theta
            assert sum(x * x for x in amplitudes) == (
                theta * theta
                * (theta * theta + (1 - theta) * (1 - theta)) ** intermediate
            )

        previous_residual = F(1)
        for n in range(1, 30):
            captured = F(n) * theta * theta / (1 + (n - 1) * theta)
            span_residual = 1 - captured
            assert span_residual == (
                (1 - theta) * (1 + n * theta) / (1 + (n - 1) * theta)
            )
            assert span_residual <= previous_residual
            previous_residual = span_residual
        assert previous_residual > 1 - theta


def check_common_private_gram() -> None:
    # The abstract Gram is PSD in every size, so Hilbert geometry alone cannot
    # exclude it.  Sylvester eigenvalues are 1-theta and 1+(N-1)theta.
    for theta in (F(1, 5), F(1, 2), F(4, 5)):
        for n in range(2, 20):
            assert 1 - theta > 0
            assert 1 + (n - 1) * theta > 0


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "r>=3` be the least failed mixing order",
        "K:L2(mu^s)->L2(mu)",
        "lambda!=mu^(s+1) iff K_top!=0",
        "sup_(N<=i<k)|<xi_i,xi_k>-theta| ->0",
        "theta(1-theta)>0",
        "G_graph-origin-s-packet-scalar-Schur-release",
        "R-823 states its rank-one theorem for two remote roles",
        "L_i=L for all i",
        "theta=1 is impossible for every finite s>=2",
        "For `s=2`, (5.6) is precisely the corrected zero-entropy centered syntax",
        "every proper-face channel is expectation onto",
        "every centered/full-top response using fewer than all `s`",
        "restriction to centered responses",
        "proper lower faces",
        "NO ARROW",
        "universal theorem;      OPEN",
        "same-one-T counterexample;                                        NONE.",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "R-870 proves",
        "grouping closes",
        "R-871 proves universal multiple mixing",
        "every channel using fewer than all `s` remote roles is\nzero",
        "Every channel using fewer than all `s` remote signs is zero",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_noisy_parity_arity_wall()
    check_modulus_normalization()
    check_phase_grouping_pattern()
    check_scalar_schur_and_tree()
    check_common_private_gram()
    check_scope()
    print("R-871 arbitrary-arity direct scalar reduction checks: PASS")


if __name__ == "__main__":
    main()
