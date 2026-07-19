#!/usr/bin/env python3
"""Independent adversarial checks for the R-691 configuration-ghost audit.

The finite checks below do not purport to decide multiple mixing.  They
reconstruct the exact algebraic and integer identities used to delimit the
operator route, and exhibit finite sections of each forbidden inference.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SOURCE_FILES = (
    "configuration_ghost_operator_r691.md",
    "verify_r691_configuration_ghost.py",
)
FREEZE_FILE = "audit_r691_configuration_ghost.sha256"


def partitions(items):
    items = tuple(items)
    if not items:
        yield ()
        return
    first = items[0]
    for tail in partitions(items[1:]):
        yield ((first,),) + tail
        for index, old_block in enumerate(tail):
            new_block = tuple(sorted((first,) + old_block))
            yield tail[:index] + (new_block,) + tail[index + 1 :]


def canonical_partition(partition):
    return tuple(sorted((tuple(sorted(block)) for block in partition), key=lambda b: b[0]))


def all_partitions(size):
    return tuple(
        sorted(
            {canonical_partition(p) for p in partitions(range(size))},
            key=lambda p: (len(p), p),
        )
    )


def mean(values):
    values = tuple(values)
    return sum(values, Fraction(0)) / len(values)


def joint_cumulant(columns):
    total = Fraction(0)
    for partition in all_partitions(len(columns)):
        coefficient = Fraction(
            (-1) ** (len(partition) - 1) * factorial(len(partition) - 1)
        )
        term = Fraction(1)
        for block in partition:
            term *= mean(
                prod(columns[index][atom] for index in block)
                for atom in range(len(columns[0]))
            )
        total += coefficient * term
    return total


def test_signed_chambers_and_common_translation():
    # Every role ordering is audited through r=7.  Negative/interlaced labels
    # do not alter the equality between full pair separation and the least
    # adjacent ordered gap.
    sites_by_r = {
        3: (-19, 2, 31),
        4: (-41, -7, 13, 58),
        5: (-80, -23, 0, 37, 101),
        6: (-131, -70, -11, 19, 83, 170),
        7: (-211, -109, -44, 3, 67, 151, 263),
    }
    for role_count, sites in sites_by_r.items():
        expected_minimum = min(
            abs(sites[i] - sites[j])
            for i in range(role_count)
            for j in range(i)
        )
        for role_times in permutations(sites):
            ordered = sorted((time, role) for role, time in enumerate(role_times))
            gaps = tuple(
                ordered[index][0] - ordered[index - 1][0]
                for index in range(1, role_count)
            )
            assert min(gaps) == expected_minimum
            assert tuple(role for _, role in ordered) == tuple(
                sorted(range(role_count), key=lambda role: role_times[role])
            )
            translated = tuple(time - ordered[0][0] for time, _ in ordered)
            assert translated[0] == 0
            assert tuple(translated[i] - translated[i - 1] for i in range(1, role_count)) == gaps

    # Literal finite cyclic system: simultaneous translation of every time
    # leaves every joint moment unchanged, including signed times.
    modulus = 17
    functions = tuple(
        tuple(Fraction(((role + 2) * x * x + 3 * role * x + 1) % 11 - 5) for x in range(modulus))
        for role in range(5)
    )
    times = (-31, 4, 19, -7, 53)

    def moment(offset):
        return mean(
            prod(
                functions[role][(x + times[role] + offset) % modulus]
                for role in range(len(times))
            )
            for x in range(modulus)
        )

    assert all(moment(offset) == moment(0) for offset in range(-25, 26))


def test_cumulants_faces_and_top_defects():
    bell_numbers = {3: 5, 4: 15, 5: 52, 6: 203, 7: 877}
    for role_count, bell in bell_numbers.items():
        assert len(all_partitions(role_count)) == bell

        # Uniform parity law: all proper marginals are product, yet the top
        # moment and top cumulant are one.  This is a finite countermodel to
        # every purported order-descent argument using proper moments alone.
        atoms = tuple(product((-1, 1), repeat=role_count - 1))
        columns = [
            [Fraction(atom[index]) for atom in atoms]
            for index in range(role_count - 1)
        ]
        columns.append(
            [prod(Fraction(value) for value in atom) for atom in atoms]
        )
        for size in range(1, role_count):
            for chosen in combinations(range(role_count), size):
                assert mean(
                    prod(columns[index][atom] for index in chosen)
                    for atom in range(len(atoms))
                ) == 0
        assert mean(
            prod(columns[index][atom] for index in range(role_count))
            for atom in range(len(atoms))
        ) == 1
        assert joint_cumulant(columns) == 1

    # Variables belonging to two nonempty independent cluster families can
    # be internally dependent in arbitrary ways, but their joint cumulant is
    # zero.  This is the exact finite product-coupling limit on a proper face.
    for left_size, right_size in ((1, 2), (2, 2), (2, 3), (3, 4)):
        atoms = tuple(product((-1, 1), repeat=4))
        columns = []
        for index in range(left_size):
            columns.append(
                [Fraction(atom[0] * (atom[1] if index % 2 else 1)) for atom in atoms]
            )
        for index in range(right_size):
            columns.append(
                [Fraction(atom[2] * (atom[3] if index % 2 else 1)) for atom in atoms]
            )
        assert joint_cumulant(columns) == 0


def test_fixed_faces_do_not_imply_joint_c0():
    # Infinite model: h is supported on (2^j,...,2^j).  The finite prefix
    # checks show every fixed coordinate slice has at most one hit, while
    # the escaping diagonal retains value one.  The argument is identical
    # in every configuration dimension r-1.
    spikes = tuple(2**index for index in range(2, 13))
    for dimension in range(2, 7):
        support = tuple((site,) * dimension for site in spikes)
        for coordinate in range(dimension):
            for fixed_value in range(1, 5000):
                hits = [point for point in support if point[coordinate] == fixed_value]
                assert len(hits) <= 1
        assert all(min(point) == site for point, site in zip(support, spikes))
        assert all(point[index] == point[0] for point in support for index in range(dimension))


def property_a_interval_kernel(x, y, radius):
    overlap = max(0, 2 * radius + 1 - abs(x - y))
    return Fraction(overlap, 2 * radius + 1)


def test_property_a_and_ghost_conventions():
    # Exact interval Gram expansion gives positivity, finite support, and
    # the quantitative near-diagonal estimate used in the proof.
    points = (-17, -4, 0, 6, 19)
    coefficient_lists = (
        (2, -3, 1, 4, -2),
        (1, 1, -5, 2, 3),
        (-4, 0, 7, -1, 2),
    )
    for radius in (3, 8, 25):
        denominator = 2 * radius + 1
        for coefficients in coefficient_lists:
            quadratic = sum(
                Fraction(coefficients[i] * coefficients[j])
                * property_a_interval_kernel(points[i], points[j], radius)
                for i in range(len(points))
                for j in range(len(points))
            )
            feature_energy = Fraction(0)
            for site in range(min(points) - radius, max(points) + radius + 1):
                total = sum(
                    coefficients[i]
                    for i, point in enumerate(points)
                    if abs(site - point) <= radius
                )
                feature_energy += Fraction(total * total, denominator)
            assert quadratic == feature_energy >= 0
        for distance in range(0, 2 * radius + 4):
            value = property_a_interval_kernel(0, distance, radius)
            if distance > 2 * radius:
                assert value == 0
            if distance <= radius:
                assert value >= 1 - Fraction(distance, 2 * radius + 1)

    # For a bounded operator, finitely many exceptional rows and columns are
    # c0.  A concrete l2 row illustrates why the weak two-outside convention
    # can be upgraded after enlarging the finite exceptional set.
    row = {index: Fraction((-1) ** index, index + 1) for index in range(1, 1000)}
    threshold = Fraction(1, 50)
    exceptional_tail = {index for index, value in row.items() if abs(value) >= threshold}
    assert exceptional_tail == set(range(1, 50))

    # A propagation-R tail with entries <=epsilon has at most 2R+1 entries
    # per row and column, exactly the Schur-test combinatorial constant.
    for propagation in range(0, 8):
        for row_index in range(-20, 21):
            count = sum(
                abs(row_index - column_index) <= propagation
                for column_index in range(-30, 31)
            )
            assert count <= 2 * propagation + 1


def test_schur_symbol_is_not_scalar_operator():
    # m_ij=1 has the one-dimensional Hilbert factorization <1,1>.  Its
    # Schur action is the identity (norm and cb norm one), whereas the same
    # N by N scalar matrix has operator norm N.  Thus no dimension-free
    # scalar boundedness follows from the factorization.
    for size in (1, 2, 5, 17, 64):
        vector = tuple(Fraction(1, 1) for _ in range(size))
        image = tuple(sum(vector) for _ in range(size))
        rayleigh = sum(vector[i] * image[i] for i in range(size)) / sum(
            value * value for value in vector
        )
        assert rayleigh == size
        sample_matrix = tuple(
            tuple(Fraction((3 * i - 2 * j) % 7 - 3) for j in range(size))
            for i in range(size)
        )
        assert tuple(tuple(1 * entry for entry in row) for row in sample_matrix) == sample_matrix

    # Unbounded-propagation matching needed to query far symbol entries.
    pairs = tuple((10**index, 10**index + 3**index) for index in range(1, 8))
    assert len({left for left, _ in pairs}) == len(pairs)
    assert len({right for _, right in pairs}) == len(pairs)
    assert [right - left for left, right in pairs] == [3**index for index in range(1, 8)]
    assert max(right - left for left, right in pairs) > 1000


def shift_array(values, exponent):
    modulus = len(values)
    return tuple(values[(index + exponent) % modulus] for index in range(modulus))


def crossed_product_multiply(left, right):
    left_coefficient, left_exponent = left
    right_coefficient, right_exponent = right
    shifted_right = shift_array(right_coefficient, left_exponent)
    return (
        tuple(left_coefficient[i] * shifted_right[i] for i in range(len(left_coefficient))),
        left_exponent + right_exponent,
    )


def test_crossed_product_cancellation_scope():
    modulus = 23
    one = tuple(Fraction(1) for _ in range(modulus))
    functions = tuple(
        tuple(Fraction(((role + 1) * x + x * x + 2) % 13 - 6) for x in range(modulus))
        for role in range(3)
    )
    for first_gap, second_gap in ((2, 5), (17, 29), (101, 307)):
        word = (functions[0], 0)
        for factor in (
            (one, first_gap),
            (functions[1], 0),
            (one, second_gap),
            (functions[2], 0),
            (one, -(first_gap + second_gap)),
        ):
            word = crossed_product_multiply(word, factor)
        expected = tuple(
            functions[0][x]
            * functions[1][(x + first_gap) % modulus]
            * functions[2][(x + first_gap + second_gap) % modulus]
            for x in range(modulus)
        )
        assert word == (expected, 0)
        path = (0, first_gap, first_gap + second_gap, 0)
        assert max(path) - min(path) == first_gap + second_gap


def test_spectral_finite_sections_and_slow_decay():
    # Fejer Toeplitz forms have exact Rayleigh quotients growing linearly,
    # despite every individual finite matrix being well-defined.
    previous = Fraction(0)
    for size in (4, 8, 16, 32, 64):
        total = sum(
            Fraction(size - abs(i - j), size)
            for i in range(size)
            for j in range(size)
        )
        quotient = total / size
        closed_form = Fraction(2 * size * size + 1, 3 * size)
        assert quotient == closed_form
        assert quotient > Fraction(size, 2)
        assert quotient > previous
        previous = quotient

    # A positive bounded density can place prescribed slowly shrinking
    # Fourier coefficients at arbitrarily remote frequencies.
    frequencies = (10**3, 10**7, 10**12, 10**18)
    amplitudes = tuple(Fraction(1, 2**index) for index in range(1, 5))
    assert sum(amplitudes) < 1
    proposed_denominators = (10, 100, 10_000, 1_000_000)
    for frequency, amplitude, denominator in zip(
        frequencies, amplitudes, proposed_denominators
    ):
        fourier_coefficient = amplitude / 2
        proposed_rate = Fraction(1, denominator)
        assert frequency >= denominator**3
        assert fourier_coefficient > proposed_rate


def test_block_dilution_and_capacity_constants():
    # For first/last thirds, audit every integer rounding case rather than
    # only multiples of three.
    for length in range(4, 301):
        third = length // 3
        separation = length - 2 * third + 1
        assert separation > Fraction(length, 3)
        corner_norm = Fraction(third, length)
        if length >= 6:
            assert corner_norm >= Fraction(1, 4)
        for propagation in range((length - 1) // 3 + 1):
            assert 3 * propagation < length
            assert separation > propagation
        # Constant rank-one vector: norm one, entries 1/L, and corner norm
        # sqrt(q*q)/L=q/L.
        assert sum(Fraction(1, length) for _ in range(length)) == 1
        assert Fraction(third * third, length * length) == corner_norm**2

    # Exact bounded-geometry capacity.  The displayed sample squared masses
    # sum to one, so at least one is >=1/N; the uniform vector attains it.
    for dimension in range(1, 5):
        for radius in range(0, 8):
            capacity = (2 * radius + 1) ** dimension
            uniform_squared_mass = Fraction(1, capacity)
            assert capacity * uniform_squared_mass == 1
            weights = tuple(range(1, capacity + 1))
            denominator = sum(value * value for value in weights)
            squared_masses = tuple(Fraction(value * value, denominator) for value in weights)
            assert sum(squared_masses, Fraction(0)) == 1
            assert max(squared_masses) >= Fraction(1, capacity)


def parse_freeze_manifest():
    entries = {}
    for line in (ROOT / FREEZE_FILE).read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        assert len(digest) == 64
        assert name not in entries
        entries[name] = digest
    return entries


def test_frozen_inputs_and_hygiene():
    manifest = parse_freeze_manifest()
    required = set(SOURCE_FILES) | {
        "audit_r691_configuration_ghost.md",
        Path(__file__).name,
    }
    assert set(manifest) == required
    for name, expected in manifest.items():
        payload = (ROOT / name).read_bytes()
        assert sha256(payload).hexdigest() == expected, f"freeze mismatch: {name}"
        text = payload.decode("utf-8")
        assert "\t" not in text
        assert all(line == line.rstrip() for line in text.splitlines())

    report = (ROOT / SOURCE_FILES[0]).read_text(encoding="utf-8")
    anchors = (
        "min_(i<j)|n_i-n_j|=min_j g_j",
        "k_sigma in c_0(N^(r-1))",
        "property A kills uniform-Roe ghosts",
        "a Schur multiplier, not an operator matrix",
        "The membership condition in (3.4) cannot be omitted",
        "No order descent or unrestricted multiple-mixing conclusion is claimed.",
    )
    assert all(anchor in report for anchor in anchors)


def main():
    test_signed_chambers_and_common_translation()
    test_cumulants_faces_and_top_defects()
    test_fixed_faces_do_not_imply_joint_c0()
    test_property_a_and_ghost_conventions()
    test_schur_symbol_is_not_scalar_operator()
    test_crossed_product_cancellation_scope()
    test_spectral_finite_sections_and_slow_decay()
    test_block_dilution_and_capacity_constants()
    test_frozen_inputs_and_hygiene()
    print("R691 independent configuration/ghost hostile audit: PASS")


if __name__ == "__main__":
    main()
