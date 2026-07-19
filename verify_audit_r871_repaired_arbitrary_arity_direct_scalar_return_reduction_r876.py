#!/usr/bin/env python3
"""Independent checks for the R-876 re-audit of repaired R-871."""

from __future__ import annotations

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r871_arbitrary_arity_direct_scalar_return_reduction.md"
PRIMARY_CHECKER = ROOT / "verify_r871_arbitrary_arity_direct_scalar_return_reduction.py"
OLD_MANIFEST = ROOT / "arbitrary_arity_direct_scalar_return_reduction_r871.sha256"
REPAIRED_MANIFEST = ROOT / "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256"
R873_MANIFEST = ROOT / "audit_arbitrary_arity_direct_scalar_return_r873.sha256"
AUDIT = ROOT / "audit_r871_repaired_arbitrary_arity_direct_scalar_return_reduction_r876.md"


PINNED = {
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "r871_arbitrary_arity_direct_scalar_return_reduction.md":
        "bb604bcb749e3786cef81bb54552dd29d85e6d5921a156388d1029136a740d5d",
    "verify_r871_arbitrary_arity_direct_scalar_return_reduction.py":
        "3a5e69cd7ecf8ba1d9ecb6cb6b0f0fbe99d3d5243bdcc7910d1f1328104dff19",
    "audit_arbitrary_arity_direct_scalar_return_r873.sha256":
        "99b2073b2a0c072212cf4ec6bc305e701c4fc2026474deabf3cea1db3555986b",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        actual = digest(ROOT / name.strip())
        assert actual == expected, (path.name, name, actual, expected)


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)
    check_manifest(REPAIRED_MANIFEST)
    check_manifest(R873_MANIFEST)
    check_manifest(ROOT / "direct_triple_scalar_return_reduction_audited_r865.sha256")
    check_manifest(ROOT / "attained_graph_decoder_reroot_audited_r823.sha256")


def replace_once(text: str, new: str, old: str) -> str:
    assert text.count(new) == 1, new
    return text.replace(new, old)


def old_manifest_hashes() -> dict[str, str]:
    out = {}
    for raw in OLD_MANIFEST.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        out[name.strip()] = expected
    return out


def check_exact_repair_surface() -> None:
    current = PRIMARY.read_text()
    corrected_summary = """opposite typing fact: every proper-face channel is expectation onto
constants, hence every centered/full-top response using fewer than all `s`
remote roles is zero.  Grouping roles produces a moving observable or
changes the carrier to a Cartesian-power graph; neither is the
fixed-observable two-packet syntax of R-870.  The noisy `s`-parity law in
Section 7 is an exact finite firewall to any descent based only on proper
faces."""
    original_summary = """opposite typing fact: every channel using fewer than all `s` remote roles is
zero.  Grouping roles produces a moving observable or changes the carrier to
a Cartesian-power graph; neither is the fixed-observable two-packet syntax
of R-870.  The noisy `s`-parity law in Section 7 is an exact finite firewall
to any descent based only on proper faces."""
    corrected_firewall = """Every proper-face conditional channel is expectation onto constants, so its
restriction to centered responses (and in particular to every nonempty
Hoeffding sector) is zero.  Hence static proper faces and a strict scalar top
channel coexist with no centered two-role descendant."""
    original_firewall = """Every channel using fewer than all `s` remote signs is zero.  Hence static
proper faces and a strict scalar top channel coexist with no two-role
descendant."""

    reconstructed = replace_once(current, corrected_summary, original_summary)
    reconstructed = replace_once(
        reconstructed, corrected_firewall, original_firewall
    )

    old_hashes = old_manifest_hashes()
    assert sha256(reconstructed.encode()).hexdigest() == old_hashes[PRIMARY.name]

    checker = PRIMARY_CHECKER.read_text()
    added_lines = (
        '        "every proper-face channel is expectation onto",\n',
        '        "every centered/full-top response using fewer than all `s`",\n',
        '        "restriction to centered responses",\n',
        '        "every channel using fewer than all `s` remote roles is\\nzero",\n',
        '        "Every channel using fewer than all `s` remote signs is zero",\n',
    )
    reconstructed_checker = checker
    for line in added_lines:
        assert reconstructed_checker.count(line) == 1, line
        reconstructed_checker = reconstructed_checker.replace(line, "")
    assert sha256(reconstructed_checker.encode()).hexdigest() == old_hashes[
        PRIMARY_CHECKER.name
    ]


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def parity_law(s: int, rho: Q):
    law = {}
    for ys in product((-1, 1), repeat=s):
        parity = sign_product(ys)
        for noise in (-1, 1):
            p_noise = (1 + rho * noise) / 2
            point = (noise * parity,) + ys
            law[point] = law.get(point, Q(0)) + Q(1, 2**s) * p_noise
    assert sum(law.values(), Q(0)) == 1
    return law


def conditional_face_law(law, x: int, face: tuple[int, ...]):
    denominator = sum(mass for point, mass in law.items() if point[0] == x)
    out = {}
    for point, mass in law.items():
        if point[0] != x:
            continue
        key = tuple(point[i] for i in face)
        out[key] = out.get(key, Q(0)) + mass / denominator
    return out


def check_proper_face_expectation_operator() -> None:
    rho = Q(4, 11)
    for s in range(2, 8):
        law = parity_law(s, rho)
        for size in range(s):
            for face in combinations(range(1, s + 1), size):
                uniform = Q(1, 2**size)
                for x in (-1, 1):
                    conditional = conditional_face_law(law, x, face)
                    assert len(conditional) == 2**size
                    assert set(conditional.values()) == {uniform}

                    # Constants survive: the Markov channel is not zero.
                    assert sum(conditional.values(), Q(0)) == 1

                    # An arbitrary point-function maps to its uniform mean;
                    # after centering, its output is zero.
                    values = {
                        key: Q(index * index + 3 * index - 2, 7)
                        for index, key in enumerate(sorted(conditional))
                    }
                    mean = sum(values.values(), Q(0)) / len(values)
                    output = sum(
                        conditional[key] * values[key] for key in conditional
                    )
                    centered_output = sum(
                        conditional[key] * (values[key] - mean)
                        for key in conditional
                    )
                    assert output == mean
                    assert centered_output == 0

                    # Every nonempty Walsh/Hoeffding character is centered.
                    for degree in range(1, size + 1):
                        for positions in combinations(range(size), degree):
                            response = sum(
                                mass * sign_product(key[i] for i in positions)
                                for key, mass in conditional.items()
                            )
                            assert response == 0

        # The full top is deliberately different: E[prod Y_a | X]=rho X.
        full_face = tuple(range(1, s + 1))
        for x in (-1, 1):
            conditional = conditional_face_law(law, x, full_face)
            response = sum(
                mass * sign_product(key) for key, mass in conditional.items()
            )
            assert response == rho * x


def distribution(samples):
    out = {}
    mass = Q(1, len(samples))
    for sample in samples:
        out[sample] = out.get(sample, Q(0)) + mass
    return out


def stabilizer(law, modulus: int):
    return {
        shift for shift in range(modulus)
        if {(x + shift) % modulus: mass for x, mass in law.items()} == law
    }


def independent_pair(samples, modulus: int) -> bool:
    joint = distribution(samples)
    first = {}
    second = {}
    for (a, b), mass in joint.items():
        first[a] = first.get(a, Q(0)) + mass
        second[b] = second.get(b, Q(0)) + mass
    return all(
        joint.get((a, b), Q(0)) == first.get(a, Q(0)) * second.get(b, Q(0))
        for a in range(modulus) for b in range(modulus)
    )


def check_common_haar_stabilizer() -> None:
    modulus = 15
    subgroup = {0, 5, 10}
    for s in range(2, 7):
        shifts = tuple((2 * role + 1) % modulus for role in range(s))
        cosets = [tuple(sorted((shift + h) % modulus for h in subgroup))
                  for shift in shifts]
        samples = []
        for values in product(*cosets):
            c = sum(values) % modulus
            samples.append(values + (c,))
        common_law = distribution([sample[-1] for sample in samples])
        assert stabilizer(common_law, modulus) == subgroup
        for role in range(s):
            triples = []
            for sample in samples:
                a = sample[role]
                b = sum(sample[k] for k in range(s) if k != role) % modulus
                triples.append((a, b, sample[-1]))
            assert independent_pair([(a, b) for a, b, _ in triples], modulus)
            assert independent_pair([(a, c) for a, _, c in triples], modulus)
            assert independent_pair([(b, c) for _, b, c in triples], modulus)
            c_law = distribution([c for _, _, c in triples])
            assert stabilizer(c_law, modulus) == subgroup


def check_signed_full_separation() -> None:
    for s in range(2, 8):
        coefficients = tuple(((-1) ** role) * (2 * role + 1)
                             for role in range(s))
        rows = []
        for index in range(1, 7):
            scale = 13 ** ((s + 1) * index)
            row = tuple(coefficient * scale for coefficient in coefficients)
            assert min(abs(value) for value in row) >= index
            assert min(abs(a - b) for a, b in combinations(row, 2)) >= index
            for old in rows:
                assert min(abs(a - b) for a in row for b in old) >= index
            rows.append(row)


def check_strict_scalar_algebra() -> None:
    for theta in (Q(2, 13), Q(5, 12), Q(8, 9)):
        residual = theta - theta * theta
        assert residual == theta * (1 - theta) > 0
        for length in range(0, 10):
            amplitudes = []
            for word in product((0, 1), repeat=length):
                retained = sum(word)
                complements = length - retained
                amplitudes.append(
                    theta ** (retained + 1) * (1 - theta) ** complements
                )
            assert sum(amplitudes, Q(0)) == theta
            assert sum((a * a for a in amplitudes), Q(0)) == (
                theta * theta
                * (theta * theta + (1 - theta) * (1 - theta)) ** length
            )
        for n in range(1, 35):
            captured = n * theta * theta / (1 + (n - 1) * theta)
            span_residual = 1 - captured
            assert span_residual == (
                (1 - theta) * (1 + n * theta) / (1 + (n - 1) * theta)
            )
            assert span_residual > 1 - theta


def check_scope() -> None:
    primary = PRIMARY.read_text()
    checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()

    for phrase in (
        "every proper-face channel is expectation onto\nconstants",
        "every centered/full-top response using fewer than all `s`",
        "Every proper-face conditional channel is expectation onto constants",
        "restriction to centered responses",
        "lambda!=mu^(s+1) iff K_top!=0",
        "theta=1 is impossible for every finite s>=2",
        "G_graph-origin-s-packet-scalar-Schur-release",
        "unconditional arbitrary-arity induction / universal theorem;      OPEN",
        "same-one-T counterexample;                                        NONE.",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "every channel using fewer than all `s` remote roles is\nzero",
        "Every channel using fewer than all `s` remote signs is zero",
        "R-870 proves",
        "grouping closes",
        "R-871 proves universal multiple mixing",
    ):
        assert phrase not in primary, phrase
    for phrase in (
        '"every proper-face channel is expectation onto"',
        '"every centered/full-top response using fewer than all `s`"',
        '"restriction to centered responses"',
        '"every channel using fewer than all `s` remote roles is\\nzero"',
        '"Every channel using fewer than all `s` remote signs is zero"',
    ):
        assert phrase in checker, phrase
    for phrase in (
        "PASS / R-873 WORDING DEFECT REPAIRED EXACTLY",
        "K_A 1=1",
        "no other byte of the primary report or checker changed",
        "G_graph-origin-s-packet-scalar-Schur-release",
        "universal multiple mixing",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_exact_repair_surface()
    check_proper_face_expectation_operator()
    check_common_haar_stabilizer()
    check_signed_full_separation()
    check_strict_scalar_algebra()
    check_scope()
    print("R-876 repaired R-871 independent re-audit: PASS")


if __name__ == "__main__":
    main()
