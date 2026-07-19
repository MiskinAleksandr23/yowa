#!/usr/bin/env python3
"""Independent hostile audit for frozen R-742."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "word_gap_additive_energy_r742.md":
        "aceb415794653b4d3bc323be83a8f67c32a4c46f06eb49074e0a58636b42bfbf",
    "verify_r742_word_gap_additive_energy.py":
        "0a123d714020a099decac6635e49139415f23c4af5fddb0ee429110453a82938",
    "word_gap_additive_energy_r742.sha256":
        "9638765f765f20d3538acd3ba79781ded0a74d4666a4de837dea541ff3c386e5",
}

DEPENDENCY_MANIFESTS = {
    "one_t_interleaved_lower_frame_attack_r730.sha256":
        "618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256":
        "3d177fee118111ccd372867a218bc1fd369bd2826c67959ac8b7a18d219283ae",
    "collective_gap_average_attack_r736.sha256":
        "8a8c83b3db4a04112d67e6f7d2edc42c1cd8e4fad78d879911d37b28471defab",
    "audit_r736_collective_gap_average_attack.sha256":
        "401327c7aedaddc21406af1927bbb0291841bccb483e77e1ac17140ed5fa2632",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        target = ROOT / name.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target, digest(target), expected)


def dependency_integrity():
    for name, expected in FROZEN.items():
        target = ROOT / name
        assert target.exists(), target
        assert digest(target) == expected, (name, digest(target), expected)
    check_manifest(ROOT / "word_gap_additive_energy_r742.sha256")

    for name, expected in DEPENDENCY_MANIFESTS.items():
        manifest = ROOT / name
        assert manifest.exists(), manifest
        assert digest(manifest) == expected, (name, digest(manifest), expected)
        check_manifest(manifest)

    result = subprocess.run(
        ["python3", "verify_r742_word_gap_additive_energy.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    assert "PASS" in result.stdout


def strict_class_deficit():
    # A full partial matching is a permutation.  If all its affine gap slopes
    # agree, telescoping makes the common slope zero; distinct role slopes
    # then force the identity permutation.
    for slopes in (
        tuple(range(2, 8)),
        (0, 2, 7, 15, 31),
        (-8, -3, 1, 10, 24, 41),
    ):
        r = len(slopes)
        for sigma in permutations(range(r)):
            gap_slopes = tuple(slopes[sigma[a]] - slopes[a] for a in range(r))
            assert sum(gap_slopes) == 0
            if len(set(gap_slopes)) == 1:
                assert gap_slopes[0] == 0
                assert sigma == tuple(range(r))

    # The affine row p_a(m)=a*m+a^2 has constant offsets within every
    # nonzero slope class, so this is not the offset-free p_a=a*m example.
    for r in range(2, 9):
        classes = defaultdict(list)
        for a in range(r):
            for b in range(r):
                slope = b - a
                offset = b * b - a * a
                classes[slope].append((a, b, offset))
        assert len(classes[0]) == r
        assert all(a == b and offset == 0 for a, b, offset in classes[0])
        assert max(len(edges) for slope, edges in classes.items() if slope) == r - 1
        assert sum(len(edges) for slope, edges in classes.items() if slope) == r * r - r
        universal = r**3 - r**2 + r
        assert sum(len(edges) ** 2 for edges in classes.values()) <= universal


def gap_multiplicity(times):
    return Counter(right - left for left in times for right in times)


def shifted(counter, amount):
    return Counter({key + amount: value for key, value in counter.items()})


def add_counters(counters):
    result = Counter()
    for counter in counters:
        result.update(counter)
    return result


def separated_affine_energy_recursion():
    # Reconstruct R-730's class-support recursion with genuine same-class
    # constant offsets.  Scales are chosen so distinct slope classes have
    # disjoint translated lower-gap supports.
    final_instances = []
    for r in (3, 4, 5):
        classes = defaultdict(list)
        for a in range(r):
            for b in range(r):
                classes[b - a].append((a, b))

        previous_m = 0
        lower_times = (0,)
        lower_multiplicity = Counter({0: 1})
        previous_energy = 1
        chosen_scales = []

        for depth in range(1, 5):
            support = tuple(lower_multiplicity)
            diameter = max(support) - min(support)
            max_offset_difference = 2 * (r - 1) ** 2
            m = max(previous_m + 1, diameter + max_offset_difference + 10)

            def p(a):
                return a * m + a * a

            # Increase m only if needed; distinct class slopes make this
            # terminate and mirror the R-730 finite separation choice.
            while True:
                class_supports = {}
                for slope, edges in classes.items():
                    contributions = [
                        shifted(lower_multiplicity, p(b) - p(a))
                        for a, b in edges
                    ]
                    class_supports[slope] = set(add_counters(contributions))
                supports = tuple(class_supports.items())
                disjoint = all(
                    not (left & right)
                    for i, (_, left) in enumerate(supports)
                    for _, right in supports[i + 1:]
                )
                if disjoint:
                    break
                m += 1

            chosen_scales.append(m)
            previous_m = m
            class_counters = {}
            for slope, edges in classes.items():
                edge_counters = [
                    shifted(lower_multiplicity, p(b) - p(a))
                    for a, b in edges
                ]
                class_counter = add_counters(edge_counters)
                class_counters[slope] = class_counter
                class_energy = sum(value * value for value in class_counter.values())
                assert class_energy <= len(edges) ** 2 * previous_energy

            # Orthogonality is literal disjointness of class supports.
            values = tuple(class_counters.values())
            for i, left in enumerate(values):
                for right in values[i + 1:]:
                    assert set(left).isdisjoint(right)

            recursive = add_counters(values)
            new_times = tuple(old + p(a) for a in range(r) for old in lower_times)
            direct = gap_multiplicity(new_times)
            assert recursive == direct
            assert direct[0] == len(new_times)
            assert len(set(new_times)) == len(new_times)

            energy = sum(value * value for value in direct.values())
            sum_class_squares = sum(len(edges) ** 2 for edges in classes.values())
            universal = r**3 - r**2 + r
            assert energy == sum(
                sum(value * value for value in counter.values())
                for counter in class_counters.values()
            )
            assert energy <= sum_class_squares * previous_energy
            assert sum_class_squares <= universal
            assert energy <= universal * previous_energy
            assert Fraction(energy, len(new_times) ** 3) <= Fraction(
                universal, r**3
            ) ** depth

            lower_times = new_times
            lower_multiplicity = direct
            previous_energy = energy

        assert all(chosen_scales[j] < chosen_scales[j + 1]
                   for j in range(len(chosen_scales) - 1))
        final_instances.append((r, chosen_scales, lower_times, lower_multiplicity))
    return final_instances


def spectral_parseval_and_bernoulli(instances):
    # Test Parseval with both Haar density and the nonconstant positive density
    # rho(z)=1+(z^k+z^-k)/4, whose pointwise upper bound is L=3/2.
    for r, scales, times, multiplicity in instances:
        n = len(times)
        energy = sum(value * value for value in multiplicity.values())
        haar_norm_squared = Fraction(energy, n**3)

        frequency = min(abs(gap) for gap in multiplicity if gap)
        weighted_raw = Fraction(energy)
        weighted_raw += Fraction(1, 4) * sum(
            value * multiplicity.get(gap - frequency, 0)
            for gap, value in multiplicity.items()
        )
        weighted_raw += Fraction(1, 4) * sum(
            value * multiplicity.get(gap + frequency, 0)
            for gap, value in multiplicity.items()
        )
        weighted_norm_squared = weighted_raw / n**3
        assert weighted_norm_squared >= 0
        assert weighted_norm_squared <= Fraction(3, 2) * haar_norm_squared

        # In Haar/Bernoulli spectrum the coefficient of U^{-g} is
        # N^{-3/2}M(g), giving equality E/N^3.
        coefficient_norm_squared = sum(
            Fraction(value * value, n**3) for value in multiplicity.values()
        )
        assert coefficient_norm_squared == haar_norm_squared

        # Exact reverse-word autocorrelation sign:
        # supp(F)={-s}; supp(U^hF)={h-s}.
        reverse_support = {-time for time in times}
        tested_lags = {0, min(multiplicity), max(multiplicity)}
        tested_lags.update(list(multiplicity)[:25])
        for h in tested_lags:
            count = multiplicity[h]
            shifted_support = {h - time for time in times}
            direct_intersection = len(reverse_support & shifted_support)
            assert direct_intersection == count
            assert Fraction(direct_intersection, n) == Fraction(count, n)

        newest = scales[-1]
        # For p_a(m)=a*m+a^2, the 0->1 newest gap is m+1.
        top_gap = newest + 1
        assert multiplicity[top_gap] >= n // r
        assert Fraction(multiplicity[top_gap], n) >= Fraction(1, r)


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(ROOT / "word_gap_additive_energy_r742.md")
    audit = normalized_text(ROOT / "audit_r742_word_gap_additive_energy.md")

    primary_needles = (
        "every nonzero digit-gap equivalence class has size at most `r-1`",
        "e_d=sum_g m_d(g)^2",
        "r^3-r^2+r",
        "f_d=sqrt(n_d) a_d^*f",
        "<=l n_d^(-3)sum_g m_d(g)^2",
        "||a_df_d||_2^2=e_d/n_d^3",
        "the family `(f_d)` is not uniformly rajchman",
        "r-445 remains outside the theorem",
        "singular rajchman spectrum is allowed",
        "no full multiple-mixing proof or dynamical counterexample is claimed",
    )
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = (
        "**accept.**",
        "it does not claim that the universal upper bound",
        "the integer divisibility in (2.4) causes no issue",
        "same-class translates need not have disjoint support",
        "r^2+(r-1)(r^2-r)",
        "parseval introduces no extra `2pi` factor",
        "because `f_d` uses the reverse word support",
        "uniform rajchman control is sufficient in r-736 but not necessary",
        "r-445 vector is also differently typed",
        "final audit status: accept",
    )
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    dependency_integrity()
    strict_class_deficit()
    instances = separated_affine_energy_recursion()
    spectral_parseval_and_bernoulli(instances)
    scope_markers()
    print("R-742 independent hostile audit: ACCEPT")
    print("strict class deficit and support-orthogonal recursion: PASS")
    print("Parseval normalization and Bernoulli sign ledger: PASS")
    print("R-445 matched-span/origin typing remains OPEN")


if __name__ == "__main__":
    main()
