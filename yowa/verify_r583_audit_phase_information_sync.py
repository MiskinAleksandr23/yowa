#!/usr/bin/env python3
"""Independent finite ledgers for the R-583 audit of R-580."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, log


def entropy(dist):
    return -sum(float(p) * log(float(p)) for p in dist.values() if p)


def marginal(dist, coords):
    coords = tuple(coords)
    out = {}
    for word, probability in dist.items():
        key = tuple(word[i] for i in coords)
        out[key] = out.get(key, Fraction(0)) + probability
    return out


def h_of(dist, coords):
    return entropy(marginal(dist, coords))


def conditional_mi(dist, a, b, c=()):
    a, b, c = set(a), set(b), set(c)
    return (
        h_of(dist, sorted(a | c))
        + h_of(dist, sorted(b | c))
        - h_of(dist, sorted(c))
        - h_of(dist, sorted(a | b | c))
    )


def delta(t):
    t = float(t)
    ans = 0.0
    if 1 + t:
        ans += (1 + t) * log(1 + t) / 2
    if 1 - t:
        ans += (1 - t) * log(1 - t) / 2
    return ans


def phase_law(r, values, probabilities):
    joint = {}
    row = {}
    root = {}
    fibers = []
    for theta, (g, pg) in enumerate(zip(values, probabilities)):
        fiber = {}
        for bits in product((-1, 1), repeat=r):
            parity = 1
            for bit in bits:
                parity *= bit
            conditional = Fraction(1 + g * parity, 2**r)
            fiber[bits] = conditional
            joint[(theta,) + bits] = pg * conditional
            row[bits] = row.get(bits, Fraction(0)) + pg * conditional
            root[(theta, parity)] = root.get((theta, parity), Fraction(0)) + pg * conditional
        fibers.append(fiber)
    assert sum(joint.values()) == 1
    return joint, row, root, fibers


def all_role_partitions(r):
    for labels in product((0, 1, 2), repeat=r):
        a = tuple(i for i, label in enumerate(labels) if label == 0)
        b = tuple(i for i, label in enumerate(labels) if label == 1)
        c = tuple(i for i, label in enumerate(labels) if label == 2)
        if a and b:
            yield a, b, c


def check_disintegration_cmi_and_jensen():
    for r in (3, 4, 5):
        values = (Fraction(-3, 4), Fraction(1, 4), Fraction(1))
        probabilities = (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10))
        joint, row, root, fibers = phase_law(r, values, probabilities)
        rho = sum(p * g for p, g in zip(probabilities, values))
        second = sum(p * g * g for p, g in zip(probabilities, values))
        beta = second - rho * rho

        # The phase is independent of every proper role set.
        for size in range(r):
            for roles in combinations(range(r), size):
                got = marginal(joint, (0,) + tuple(i + 1 for i in roles))
                for theta, ptheta in enumerate(probabilities):
                    for bits in product((-1, 1), repeat=size):
                        assert got[(theta,) + bits] == ptheta / 2**size

        expected_unconditional = delta(rho)
        expected_conditional = sum(
            float(p) * delta(g) for p, g in zip(probabilities, values)
        )
        for a, b, c in all_role_partitions(r):
            assert abs(conditional_mi(row, a, b, c) - expected_unconditional) < 2e-12
            fiber_average = sum(
                float(p) * conditional_mi(fiber, a, b, c)
                for p, fiber in zip(probabilities, fibers)
            )
            assert abs(fiber_average - expected_conditional) < 2e-12

        h_phase = entropy({(i,): p for i, p in enumerate(probabilities)})
        i_phase_row = h_phase + entropy(row) - entropy(joint)
        i_phase_root = h_phase + entropy(marginal(root, (1,))) - entropy(root)
        jensen = expected_conditional - expected_unconditional
        assert abs(i_phase_row - i_phase_root) < 2e-12
        assert abs(i_phase_row - jensen) < 2e-12
        assert jensen + 2e-12 >= float(beta) / 2

        # Layer cake gives a positive threshold covariance, and the
        # corresponding {root=+1} event coefficient is half as large.
        candidates = []
        ordered = sorted(values)
        for left, right in zip(ordered, ordered[1:]):
            candidates.append((left + right) / 2)
        best = Fraction(-10)
        for threshold in candidates:
            eb = sum(p for p, g in zip(probabilities, values) if g > threshold)
            ebz = sum(p * g for p, g in zip(probabilities, values) if g > threshold)
            covariance = ebz - eb * rho
            best = max(best, covariance)
            set_coefficient = covariance / 2
            assert set_coefficient == (
                sum(
                    p * Fraction(1 + g, 2)
                    for p, g in zip(probabilities, values)
                    if g > threshold
                )
                - eb * Fraction(1 + rho, 2)
            )
        assert best >= beta / 2

    # The universal 1/2 Jensen constant is locally sharp at rho=0.
    epsilon = 1e-3
    ratio = delta(epsilon) / epsilon**2
    assert 0.5 <= ratio < 0.500001


def check_block_influence_in_event_form():
    r = 4
    phase_probability = Fraction(3, 5)
    joint = {}
    for phase in (-1, 1):
        p_phase = phase_probability if phase == 1 else 1 - phase_probability
        for tail in product((-1, 1), repeat=r - 1):
            first = phase
            for bit in tail:
                first *= bit
            bits = (first,) + tail
            joint[(phase,) + bits] = p_phase / 2 ** (r - 1)

    # Every proper role set is fair product and independent of the phase.
    for missing in range(r):
        roles = tuple(i for i in range(r) if i != missing)
        got = marginal(joint, (0,) + tuple(i + 1 for i in roles))
        for phase in (-1, 1):
            p_phase = phase_probability if phase == 1 else 1 - phase_probability
            for bits in product((-1, 1), repeat=r - 1):
                assert got[(phase,) + bits] == p_phase / 2 ** (r - 1)

    # C={full parity=+1} is exactly the invariant event A={phase=+1}.
    variance = phase_probability * (1 - phase_probability)
    for missing in range(r):
        others = tuple(i for i in range(r) if i != missing)
        groups = {}
        for key, probability in joint.items():
            bits = key[1:]
            other_bits = tuple(bits[i] for i in others)
            parity_positive = int(product_sign(bits) == 1)
            mass, positive_mass = groups.get(other_bits, (Fraction(0), Fraction(0)))
            groups[other_bits] = (mass + probability, positive_mass + probability * parity_positive)
        residual = Fraction(0)
        for mass, positive_mass in groups.values():
            conditional = positive_mass / mass
            residual += mass * conditional * (1 - conditional)
        assert residual == variance


def product_sign(bits):
    ans = 1
    for bit in bits:
        ans *= bit
    return ans


def check_fejer_and_indicator_translation():
    values = (Fraction(0), Fraction(1))
    probabilities = (Fraction(1, 2), Fraction(1, 2))
    rho = sum(p * g for p, g in zip(probabilities, values))
    second = sum(p * g * g for p, g in zip(probabilities, values))
    beta = second - rho * rho
    c_zero = 1 - rho * rho

    # In the iid-within-phase model, c(k)=beta off zero.  The worst interval
    # average differs from beta by at most the one zero-lag exceptional term.
    for length in range(1, 30):
        for start in range(-35, 36):
            average = sum(
                c_zero if start + j == 0 else beta for j in range(length)
            ) / length
            assert abs(average - beta) <= (c_zero - beta) / length

    # Sign covariance c translates to indicator covariance c/4.
    for covariance in (beta / 2, beta / 3):
        assert covariance / 4 == (
            Fraction(1 + 2 * rho + rho * rho + covariance, 4)
            - Fraction(1 + rho, 2) ** 2
        )


def majority(bits):
    return 1 if sum(bits) > 0 else -1


def majority_shift_correlation(m, shift=1):
    sites = tuple(range(-m, m + shift + 1))
    total = Fraction(0)
    for bits in product((-1, 1), repeat=len(sites)):
        table = dict(zip(sites, bits))
        left = majority(tuple(table[j] for j in range(-m, m + 1)))
        right = majority(tuple(table[j] for j in range(-m + shift, m + shift + 1)))
        total += Fraction(left * right, 2 ** len(sites))
    return total


def check_m_before_n_majority_wall():
    fixed_covariances = []
    moving_covariances = []
    for m in range(1, 8):
        tie = Fraction(comb(2 * m, m), 2 ** (2 * m))
        moving_covariances.append(tie / 4)
        fixed_covariances.append(majority_shift_correlation(m) / 4)
    assert all(a > b for a, b in zip(fixed_covariances[1:], fixed_covariances[:-1]))
    assert all(a < b for a, b in zip(moving_covariances[1:], moving_covariances[:-1]))
    assert float(fixed_covariances[-1]) > 0.19
    assert float(moving_covariances[-1]) < 0.06


def poly_mul_mod2(a, b):
    out = set()
    for x in a:
        for y in b:
            site = x + y
            if site in out:
                out.remove(site)
            else:
                out.add(site)
    return out


def overlap(a, shift):
    return len(set(a) & {x + shift for x in a})


def check_exact_overlap_ledger_and_corrections():
    generic = {0, 101, 307, 701}
    shift = 307 - 101
    h = overlap(generic, shift)
    assert h == 1
    assert len(poly_mul_mod2({0, shift}, generic)) == 2 * (len(generic) - h)

    # A nonzero bounded correction can be another exact internal difference.
    m = 1000
    near_collision = {0, m, 2 * m + 1}
    corrected_shift = m + 1
    assert overlap(near_collision, corrected_shift) == 1
    assert len(poly_mul_mod2({0, corrected_shift}, near_collision)) == 4

    # High-overlap arithmetic progressions can descend all the way to weight 2.
    r = 6
    progression = {j * m for j in range(r)}
    assert overlap(progression, m) == r - 1
    assert poly_mul_mod2({0, m}, progression) == {0, r * m}
    assert len(poly_mul_mod2({0, m}, progression)) < r

    # An old-stage internal difference need not overlap a later shape.
    old = {0, 101, 307, 701}
    later = {0, 100_000, 300_000, 700_000}
    old_shift = 307 - 101
    assert overlap(later, old_shift) == 0
    assert len(poly_mul_mod2({0, old_shift}, later)) == 2 * len(later)


def product_law(values, probabilities, copies):
    out = {}
    for choices in product(range(len(values)), repeat=copies):
        value = Fraction(1)
        probability = Fraction(1)
        for choice in choices:
            value *= values[choice]
            probability *= probabilities[choice]
        out[value] = out.get(value, Fraction(0)) + probability
    return out


def check_shared_independent_and_resonant_phases():
    q = Fraction(2, 5)
    values = (Fraction(0), Fraction(1))
    probabilities = (1 - q, q)
    for s in (2, 3, 5):
        independent = product_law(values, probabilities, s)
        shared = {Fraction(0): 1 - q, Fraction(1): q}
        assert independent[1] == q**s
        assert shared[1] == q
        assert shared != independent
        # Shared-label equality G=G^s is soft and nondecisive.
        assert all(value**s == value for value in shared)

    # The independent-law fixed point has only zero or hard magnitudes.
    for s in (2, 3, 4):
        for a in (Fraction(0), Fraction(1, 10), Fraction(1, 2), Fraction(9, 10), Fraction(1)):
            if a == a**s:
                assert a in (0, 1)

    # Period-three resonance: the input invariant phase is the constant 1/3,
    # but the invariant phase of the two-copy convolution is random.
    pattern = (1, 1, -1)
    invariant_means = {}
    for phase_1, phase_2 in product(range(3), repeat=2):
        output = tuple(
            pattern[(t + phase_1) % 3] * pattern[(t + phase_2) % 3]
            for t in range(3)
        )
        invariant_mean = Fraction(sum(output), 3)
        invariant_means[invariant_mean] = invariant_means.get(invariant_mean, 0) + 1
    assert invariant_means == {Fraction(1): 3, Fraction(-1, 3): 6}
    g = Fraction(1, 3)
    labelled_parameter = g * g
    actual_mean = sum(value * count for value, count in invariant_means.items()) / 9
    actual_second = sum(value * value * count for value, count in invariant_means.items()) / 9
    assert actual_mean == labelled_parameter == Fraction(1, 9)
    assert actual_second == Fraction(11, 27)
    assert actual_second > labelled_parameter**2


def check_abstract_hard_root_dependency():
    r = 5
    p_positive = Fraction(3, 5)
    joint = {}
    for hard_phase in (-1, 1):
        p_phase = p_positive if hard_phase == 1 else 1 - p_positive
        for tail in product((-1, 1), repeat=r - 1):
            first = hard_phase * product_sign(tail)
            row = (first,) + tail
            joint[(hard_phase,) + row] = p_phase / 2 ** (r - 1)
            assert product_sign(row) == hard_phase

    for size in range(r):
        for roles in combinations(range(r), size):
            got = marginal(joint, (0,) + tuple(i + 1 for i in roles))
            for hard_phase in (-1, 1):
                p_phase = p_positive if hard_phase == 1 else 1 - p_positive
                for bits in product((-1, 1), repeat=size):
                    assert got[(hard_phase,) + bits] == p_phase / 2**size

    # The proper-product table and hard invariant root coexist abstractly.
    assert sum(
        probability
        for key, probability in joint.items()
        if product_sign(key[1:]) == key[0]
    ) == 1


def main():
    check_disintegration_cmi_and_jensen()
    check_block_influence_in_event_form()
    check_fejer_and_indicator_translation()
    check_m_before_n_majority_wall()
    check_exact_overlap_ledger_and_corrections()
    check_shared_independent_and_resonant_phases()
    check_abstract_hard_root_dependency()
    print("R-583 independent phase-information audit checks: PASS")


if __name__ == "__main__":
    main()
