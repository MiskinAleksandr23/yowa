#!/usr/bin/env python3
"""Exact finite stresses for recurrence at a pure-top boundary.

The script is deliberately self-contained and uses ``Fraction`` throughout.
It checks five proxy families which separate finite recurrence from a
uniform recurrent-boundary conclusion:

1. periodic sparse markers converging locally to a transient marker;
2. killed lazy walks on growing finite bad intervals;
3. primitive finite-state Markov completions of an arbitrary noisy-parity
   shape;
4. pairwise-independent temporal noisy-parity joinings on a finite torus; and
5. moment-curve superlacunary markers with exact diagonal sum matrices.

These are finite countermodels to *finite-horizon inference principles*, not
counterexamples to a one-fixed-system multiple-mixing statement.  The scale
which forces recurrence (period, register length, or torus size) changes in
the family.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from typing import Iterable


Matrix = list[list[Fraction]]
Word = tuple[int, ...]
Law = dict[Word, Fraction]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    """Multiply two small exact matrices."""
    assert a and b and len(a[0]) == len(b)
    out = [[Fraction(0) for _ in b[0]] for _ in a]
    for i, row in enumerate(a):
        for k, aik in enumerate(row):
            if not aik:
                continue
            for j, bkj in enumerate(b[k]):
                if bkj:
                    out[i][j] += aik * bkj
    return out


def identity(n: int) -> Matrix:
    return [
        [Fraction(int(i == j)) for j in range(n)]
        for i in range(n)
    ]


def matpow(a: Matrix, exponent: int) -> Matrix:
    assert exponent >= 0 and len(a) == len(a[0])
    answer = identity(len(a))
    base = a
    while exponent:
        if exponent & 1:
            answer = matmul(answer, base)
        exponent //= 2
        if exponent:
            base = matmul(base, base)
    return answer


def row_times_matrix(row: tuple[Fraction, ...], matrix: Matrix) -> tuple[Fraction, ...]:
    assert matrix and len(row) == len(matrix)
    return tuple(
        sum(row[i] * matrix[i][j] for i in range(len(row)))
        for j in range(len(matrix[0]))
    )


def tv_distance(law: Law, reference: Law) -> Fraction:
    support = set(law) | set(reference)
    return sum(
        abs(law.get(x, Fraction(0)) - reference.get(x, Fraction(0)))
        for x in support
    ) / 2


def uniform_law(alphabet_size: int, length: int) -> Law:
    mass = Fraction(1, alphabet_size**length)
    return {
        word: mass
        for word in product(range(alphabet_size), repeat=length)
    }


def marginal(law: Law, coordinates: tuple[int, ...]) -> Law:
    answer: defaultdict[Word, Fraction] = defaultdict(Fraction)
    for word, mass in law.items():
        answer[tuple(word[i] for i in coordinates)] += mass
    return dict(answer)


# ---------------------------------------------------------------------------
# 1. Sparse transient marker and finite recurrent completions
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SparseCycleCertificate:
    period: int
    first_return: int
    bad_mass: Fraction
    fixed_window_mass: Fraction
    local_agreement_radius: int


def check_absorbing_transient(length: int) -> None:
    """Exhaust a finite semigroup proxy: one path ending at product."""
    assert length >= 2
    successor = tuple(i + 1 if i < length else length for i in range(length + 1))

    orbit = [0]
    for _ in range(2 * length):
        orbit.append(successor[orbit[-1]])
    assert orbit[: length + 1] == list(range(length + 1))
    assert all(x == length for x in orbit[length:])
    assert [n for n, x in enumerate(orbit) if x == 0] == [0]

    # Exhaust the functional graph.  Its only periodic state is the product
    # sink, so every invariant probability is supported there.
    periodic = []
    for start in range(length + 1):
        x = start
        for _ in range(length + 1):
            x = successor[x]
        if successor[x] == x:
            periodic.append(x)
    assert set(periodic) == {length}


def check_sparse_cycles() -> list[SparseCycleCertificate]:
    """Finite cycles whose pointed marker limit is the transient delta_0."""
    check_absorbing_transient(9)
    certificates = []
    fixed_radius = 2

    for period in (5, 7, 11, 17):
        assert period > 2 * fixed_radius
        marker = lambda n, p=period: int(n % p == 0)
        transient = lambda n: int(n == 0)
        local_radius = (period - 1) // 2

        # Exact local agreement after representing Z/pZ by balanced residues.
        assert all(
            marker(n) == transient(n)
            for n in range(-local_radius, local_radius + 1)
        )
        positive_returns = [n for n in range(1, 2 * period + 1) if marker(n)]
        assert positive_returns == [period, 2 * period]

        # The invariant orbit measure is uniform.  Under the common
        # Alexandroff embedding, every fixed finite detector loses its mass.
        bad_mass = Fraction(sum(marker(n) for n in range(period)), period)
        assert bad_mass == Fraction(1, period)
        fixed_window_mass = Fraction(2 * fixed_radius + 1, period)

        certificates.append(
            SparseCycleCertificate(
                period=period,
                first_return=positive_returns[0],
                bad_mass=bad_mass,
                fixed_window_mass=fixed_window_mass,
                local_agreement_radius=local_radius,
            )
        )

    assert [c.first_return for c in certificates] == [5, 7, 11, 17]
    assert all(
        certificates[i + 1].bad_mass < certificates[i].bad_mass
        for i in range(len(certificates) - 1)
    )
    return certificates


# ---------------------------------------------------------------------------
# 2. Killed lazy walk on a finite bad interval
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class KilledWalkCertificate:
    length: int
    escape_horizon: int
    center_survival: Fraction
    uniform_one_step_survival: Fraction
    perron_gap_upper_bound: Fraction


def killed_lazy_walk(length: int) -> Matrix:
    """Restriction of the lazy walk to {0,...,length-1}; exits are killed."""
    assert length >= 2
    q = [[Fraction(0) for _ in range(length)] for _ in range(length)]
    for state in range(length):
        q[state][state] = Fraction(1, 2)
        if state > 0:
            q[state][state - 1] = Fraction(1, 4)
        if state + 1 < length:
            q[state][state + 1] = Fraction(1, 4)
    return q


def survival_from(q: Matrix, state: int, steps: int) -> Fraction:
    return sum(matpow(q, steps)[state])


def check_killed_lazy_walks() -> list[KilledWalkCertificate]:
    # The two-point interval has a rational quasi-stationary distribution.
    q_two = killed_lazy_walk(2)
    qsd = (Fraction(1, 2), Fraction(1, 2))
    perron = Fraction(3, 4)
    assert row_times_matrix(qsd, q_two) == tuple(perron * x for x in qsd)
    for steps in range(1, 7):
        survived = sum(row_times_matrix(qsd, matpow(q_two, steps)))
        assert survived == perron**steps

    certificates = []
    for length in (3, 5, 9, 17):
        q = killed_lazy_walk(length)
        row_sums = tuple(sum(row) for row in q)

        # Q is symmetric and substochastic: only the two boundary rows lose
        # mass, by 1/4 each.  A finite power is strictly contractive below.
        assert all(q[i][j] == q[j][i] for i in range(length) for j in range(length))
        assert row_sums[0] == row_sums[-1] == Fraction(3, 4)
        assert all(row_sums[i] == 1 for i in range(1, length - 1))
        assert all(0 <= entry <= 1 for row in q for entry in row)
        assert all(total <= 1 for total in row_sums)

        # Every starting point has suffered a strict loss by `length` steps.
        # This proves rho(Q)<1 without evaluating an irrational eigenvalue.
        q_length = matpow(q, length)
        assert all(sum(row) < 1 for row in q_length)

        # From the center of an odd interval, the earliest exit time is
        # r+1.  At that time exactly the all-left and all-right paths exit.
        radius = (length - 1) // 2
        escape_horizon = radius + 1
        center_survival = survival_from(q, radius, escape_horizon)
        expected_survival = 1 - Fraction(2, 4**escape_horizon)
        assert center_survival == expected_survival

        # For the uniform vector, the exact Rayleigh quotient is also its
        # one-step survival.  Symmetry gives
        #   1-rho(Q) <= 1/(2*length),
        # while the strict-power check above gives rho(Q)<1.  This is only a
        # family-dependent upper certificate on the gap, not a universal
        # spectral-gap assertion.
        uniform = tuple(Fraction(1, length) for _ in range(length))
        uniform_one_step = sum(row_times_matrix(uniform, q))
        rayleigh = sum(sum(row) for row in q) / length
        assert uniform_one_step == rayleigh == 1 - Fraction(1, 2 * length)
        perron_gap_upper = 1 - rayleigh

        certificates.append(
            KilledWalkCertificate(
                length=length,
                escape_horizon=escape_horizon,
                center_survival=center_survival,
                uniform_one_step_survival=uniform_one_step,
                perron_gap_upper_bound=perron_gap_upper,
            )
        )

    assert all(
        certificates[i].center_survival < certificates[i + 1].center_survival
        for i in range(len(certificates) - 1)
    )
    assert all(
        certificates[i].perron_gap_upper_bound
        > certificates[i + 1].perron_gap_upper_bound
        for i in range(len(certificates) - 1)
    )
    return certificates


# ---------------------------------------------------------------------------
# 3. Primitive finite-state Markov completion of noisy parity/quasigroup law
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class MarkovCertificate:
    q: int
    theta: Fraction
    shape: tuple[int, ...]
    states: int
    transition_floor: Fraction
    kth_power_floor: Fraction
    selected_tv: Fraction
    top_contrast: Fraction
    mean_state_return: int


def noisy_sum_law(q: int, arity: int, theta: Fraction) -> Law:
    """lambda(x)=q^-r [1+theta(q 1_{sum x=0}-1)]."""
    assert q >= 2 and arity >= 2
    assert Fraction(-1, q - 1) <= theta <= 1
    answer = {}
    for word in product(range(q), repeat=arity):
        contrast = q * int(sum(word) % q == 0) - 1
        answer[word] = Fraction(1, q**arity) * (1 + theta * contrast)
    assert sum(answer.values()) == 1
    assert all(mass >= 0 for mass in answer.values())
    return answer


def completion_transition(
    q: int, shape: tuple[int, ...], theta: Fraction
) -> tuple[tuple[Word, ...], Matrix, Law]:
    """Return states, transition matrix, and the selected shape law."""
    assert len(shape) >= 3
    assert shape[0] == 0 and tuple(sorted(shape)) == shape
    assert len(set(shape)) == len(shape)
    memory = shape[-1]
    assert memory >= 1

    states = tuple(product(range(q), repeat=memory))
    index = {state: i for i, state in enumerate(states)}
    transition = [
        [Fraction(0) for _ in states]
        for _ in states
    ]
    selected: defaultdict[Word, Fraction] = defaultdict(Fraction)
    stationary_mass = Fraction(1, len(states))

    for i, state in enumerate(states):
        tapped_sum = sum(state[d] for d in shape[:-1])
        for appended in range(q):
            relation = int((tapped_sum + appended) % q == 0)
            probability = Fraction(1, q) * (
                1 + theta * (q * relation - 1)
            )
            assert probability > 0
            target = state[1:] + (appended,)
            transition[i][index[target]] += probability
            selected_word = tuple(state[d] for d in shape[:-1]) + (appended,)
            selected[selected_word] += stationary_mass * probability

    return states, transition, dict(selected)


def check_markov_completion(
    q: int, shape: tuple[int, ...], theta: Fraction
) -> MarkovCertificate:
    states, transition, selected = completion_transition(q, shape, theta)
    memory = shape[-1]
    arity = len(shape)

    # Stochasticity and strict transition floor.
    assert all(sum(row) == 1 for row in transition)
    positive_edges = [entry for row in transition for entry in row if entry]
    transition_floor = min(positive_edges)
    predicted_floor = min(
        Fraction(1 - theta, q),
        Fraction(1 + theta * (q - 1), q),
    )
    assert transition_floor == predicted_floor > 0

    # Uniform stationarity is checked column by column, without appealing to
    # the construction's predecessor-sum proof.
    assert all(
        sum(transition[i][j] for i in range(len(states))) == 1
        for j in range(len(states))
    )

    # The de Bruijn graph is primitive in exactly K steps.
    transition_k = matpow(transition, memory)
    assert all(entry > 0 for row in transition_k for entry in row)
    assert all(
        transition_k[i][i] > 0
        for i in range(len(states))
    )
    kth_power_floor = min(entry for row in transition_k for entry in row)
    assert kth_power_floor >= transition_floor**memory

    expected = noisy_sum_law(q, arity, theta)
    assert selected == expected

    # Exhaust every proper coalition, not merely pairs.
    coordinate_set = tuple(range(arity))
    for size in range(arity):
        for coalition in combinations(coordinate_set, size):
            assert marginal(selected, coalition) == uniform_law(q, size)

    product_law = uniform_law(q, arity)
    selected_tv = tv_distance(selected, product_law)
    assert selected_tv == abs(theta) * Fraction(q - 1, q)

    top_contrast = sum(
        mass * (q * int(sum(word) % q == 0) - 1)
        for word, mass in selected.items()
    )
    assert top_contrast == theta * (q - 1)

    # A stationary register is exactly uniform on q^K words.  Thus every
    # K-letter local block is iid although the selected (K+1)-span law has a
    # nonzero top contrast.  Primitivity makes every state positive recurrent;
    # Kac's exact mean return is q^K.
    stationary_register = uniform_law(q, memory)
    assert len(stationary_register) == len(states)
    assert all(mass == Fraction(1, len(states)) for mass in stationary_register.values())
    mean_state_return = len(states)

    return MarkovCertificate(
        q=q,
        theta=theta,
        shape=shape,
        states=len(states),
        transition_floor=transition_floor,
        kth_power_floor=kth_power_floor,
        selected_tv=selected_tv,
        top_contrast=top_contrast,
        mean_state_return=mean_state_return,
    )


def check_markov_completions() -> list[MarkovCertificate]:
    cases = (
        (2, (0, 1, 3), Fraction(1, 3)),
        (2, (0, 2, 5), Fraction(1, 3)),
        (3, (0, 1, 3), Fraction(1, 4)),
    )
    return [check_markov_completion(q, shape, theta) for q, shape, theta in cases]


# ---------------------------------------------------------------------------
# 4. Pairwise-independent temporal noisy parity on a finite torus
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TorusCertificate:
    roles: int
    period: int
    rho: Fraction
    root_shift: tuple[int, ...]
    root_order: int
    full_orbit_size: int
    local_window: tuple[int, ...]
    local_tv_along_orbit: tuple[Fraction, ...]
    staggered_moments: tuple[Fraction, ...]


def sign_at(configuration: Word, role: int, time: int, period: int) -> int:
    bit = configuration[role * period + (time % period)]
    return 1 if bit == 0 else -1


def temporal_noisy_parity_law(roles: int, period: int, rho: Fraction) -> Law:
    assert roles >= 3 and period >= 2 and abs(rho) < 1
    normalizer = Fraction(1, 2**roles)
    answer = {}
    for configuration in product(range(2), repeat=roles * period):
        mass = Fraction(1)
        for time in range(period):
            parity = 1
            for role in range(roles):
                parity *= sign_at(configuration, role, time, period)
            mass *= normalizer * (1 + rho * parity)
        answer[configuration] = mass
    assert sum(answer.values()) == 1
    assert all(mass > 0 for mass in answer.values())
    return answer


def shift_configuration(
    configuration: Word, shifts: tuple[int, ...], period: int
) -> Word:
    roles = len(shifts)
    return tuple(
        configuration[role * period + ((time + shifts[role]) % period)]
        for role in range(roles)
        for time in range(period)
    )


def shift_law(law: Law, shifts: tuple[int, ...], period: int) -> Law:
    # The coordinate shift is a bijection, so no two keys collide.
    answer = {
        shift_configuration(configuration, shifts, period): mass
        for configuration, mass in law.items()
    }
    assert len(answer) == len(law) and sum(answer.values()) == 1
    return answer


def process_role_coordinates(
    roles: Iterable[int], period: int
) -> tuple[int, ...]:
    return tuple(role * period + time for role in roles for time in range(period))


def local_coordinates(
    roles: int, times: tuple[int, ...], period: int
) -> tuple[int, ...]:
    return tuple(
        role * period + (time % period)
        for role in range(roles)
        for time in times
    )


def sign_moment(law: Law, sites: tuple[tuple[int, int], ...], period: int) -> Fraction:
    return sum(
        mass
        * product_of_signs(configuration, sites, period)
        for configuration, mass in law.items()
    )


def product_of_signs(
    configuration: Word, sites: tuple[tuple[int, int], ...], period: int
) -> int:
    answer = 1
    for role, time in sites:
        answer *= sign_at(configuration, role, time, period)
    return answer


def quotient_order(shifts: tuple[int, ...], period: int) -> int:
    differences = tuple((x - shifts[0]) % period for x in shifts[1:])
    for n in range(1, period + 1):
        if all(n * d % period == 0 for d in differences):
            return n
    raise AssertionError("finite quotient element must have finite order")


def count_complete_local_edges(
    shifts: tuple[int, ...], window: tuple[int, ...], period: int
) -> int:
    observed = set(window)
    return sum(
        all((base_time - shift) % period in observed for shift in shifts)
        for base_time in range(period)
    )


def check_temporal_noisy_parity_torus() -> TorusCertificate:
    roles, period, rho = 3, 5, Fraction(1, 3)
    root_shift = (0, 1, 3)
    window = (0, 1)
    base = temporal_noisy_parity_law(roles, period, rho)

    # Exhaust all proper *process-role* marginals.  They are iid fair across
    # both roles and time, a stronger fact than pairwise coordinate independence.
    for size in range(roles):
        for selected_roles in combinations(range(roles), size):
            coordinates = process_role_coordinates(selected_roles, period)
            assert marginal(base, coordinates) == uniform_law(2, len(coordinates))

    # Diagonal time shifts stabilize the law modulo the period.  Exhaust all
    # normalized root shifts to prove the stabilizer in the finite root
    # quotient is trivial when rho != 0.  Its integer lift is period*G.
    for diagonal in range(period):
        assert shift_law(base, (diagonal,) * roles, period) == base
    for tail in product(range(period), repeat=roles - 1):
        normalized = (0,) + tail
        returns = shift_law(base, normalized, period) == base
        assert returns == all(x == 0 for x in tail)

    root_order = quotient_order(root_shift, period)
    assert root_order == period
    full_orbit_size = period ** (roles - 1)

    local_tv = []
    moving_moments = []
    seen_laws = set()
    uniform_local = uniform_law(2, roles * len(window))

    for n in range(root_order + 1):
        shifts = tuple((n * x) % period for x in root_shift)
        shifted = shift_law(base, shifts, period)
        seen_laws.add(tuple(shifted.items()))

        local = marginal(shifted, local_coordinates(roles, window, period))
        local_tv.append(tv_distance(local, uniform_local))

        # The defect has not disappeared; its detecting sites move with n.
        witness_sites = tuple(
            (role, -shifts[role])
            for role in range(roles)
        )
        moving_moments.append(sign_moment(shifted, witness_sites, period))

        # Combinatorial factor elimination predicts exactly when a whole
        # noisy-parity edge lies in the fixed window.
        complete_edges = count_complete_local_edges(shifts, window, period)
        if complete_edges == 0:
            assert local == uniform_local
        else:
            assert local != uniform_local

    assert len(seen_laws) == root_order
    assert local_tv[0] > 0 and local_tv[-1] == local_tv[0]
    assert local_tv[1:-1] == [Fraction(0)] * (root_order - 1)
    assert moving_moments == [rho] * (root_order + 1)

    # Exhaust all one-site-per-role moments in one nontrivial translate.  A
    # moment is rho exactly on the staggered parity edge and zero otherwise.
    shifts = root_shift
    shifted = shift_law(base, shifts, period)
    for times in product(range(period), repeat=roles):
        underlying = tuple((times[i] + shifts[i]) % period for i in range(roles))
        expected = rho if len(set(underlying)) == 1 else Fraction(0)
        sites = tuple((role, times[role]) for role in range(roles))
        assert sign_moment(shifted, sites, period) == expected

    # Integer-line audit: the same direction has no nonzero exact return.
    # Every radius-R fixed window is product once |n| > 2R, while the moving
    # staggered witness remains available.  The checks below are exhaustive
    # on explicit finite ranges; d_1=1 proves the no-return statement for all n.
    assert root_shift[1] - root_shift[0] == 1
    for radius in range(6):
        integer_window = set(range(-radius, radius + 1))
        for n in range(2 * radius + 1, 2 * radius + 8):
            translated_windows = [
                {t + n * shift for t in integer_window}
                for shift in root_shift
            ]
            assert not set.intersection(*translated_windows)

    return TorusCertificate(
        roles=roles,
        period=period,
        rho=rho,
        root_shift=root_shift,
        root_order=root_order,
        full_orbit_size=full_orbit_size,
        local_window=window,
        local_tv_along_orbit=tuple(local_tv),
        staggered_moments=tuple(moving_moments),
    )


# ---------------------------------------------------------------------------
# 5. Moment-curve/superlacunary marker and diagonal-versus-Fubini matrices
# ---------------------------------------------------------------------------


Point = tuple[int, int]


@dataclass(frozen=True)
class MarkerCertificate:
    scales: tuple[int, ...]
    difference_set_size: int
    unique_nonzero_differences: int
    local_radius: int
    local_profile_sizes: tuple[int, ...]
    synchronized_sum_value: Fraction
    independent_pair_averages: tuple[Fraction, ...]


def add_points(a: Point, b: Point) -> Point:
    return a[0] + b[0], a[1] + b[1]


def subtract_points(a: Point, b: Point) -> Point:
    return a[0] - b[0], a[1] - b[1]


def scale_point(multiplier: int, point: Point) -> Point:
    return multiplier * point[0], multiplier * point[1]


def check_moment_curve_marker() -> MarkerCertificate:
    # M_(k+1)=M_k^2 is the concrete superlacunary choice 2^(2^k).
    scales = tuple(2 ** (2**k) for k in range(1, 6))
    assert all(scales[k + 1] == scales[k] ** 2 for k in range(len(scales) - 1))
    points = tuple((m, m * m) for m in scales)
    point_set = set(points)
    count = len(points)

    # The first coordinate of v_i-v_j gives M_i-M_j; the second then gives
    # (M_i-M_j)(M_i+M_j).  Exhaustively, every nonzero ordered difference
    # has one representation.
    difference_counts: defaultdict[Point, int] = defaultdict(int)
    for left in points:
        for right in points:
            difference_counts[subtract_points(left, right)] += 1
    assert difference_counts[(0, 0)] == count
    assert all(
        multiplicity == 1
        for difference, multiplicity in difference_counts.items()
        if difference != (0, 0)
    )
    assert len(difference_counts) == count * (count - 1) + 1
    unique_nonzero = count * (count - 1)

    # The moment curve is sum-free and no nonzero pair difference returns to
    # the marker.  These are the finite zero-recurrence/IP ledgers.
    for i, left in enumerate(points):
        for j, right in enumerate(points):
            assert add_points(left, right) not in point_set
            if i != j:
                assert subtract_points(left, right) not in point_set

    # Center the finite marker at each v_i and restrict to one fixed box.
    # Only actual marker differences can be nonzero, so enumerating the
    # finite support is an exhaustive local-profile computation.
    local_radius = 300
    local_profiles = []
    for anchor in points:
        profile = {
            subtract_points(candidate, anchor): 1
            for candidate in points
            if all(
                abs(coordinate) <= local_radius
                for coordinate in subtract_points(candidate, anchor)
            )
        }
        local_profiles.append(profile)
    delta_profile = {(0, 0): 1}
    first_gap = subtract_points(points[1], points[0])
    assert first_gap == (12, 240)
    assert local_profiles[0] == {(0, 0): 1, first_gap: 1}
    assert local_profiles[1] == {(0, 0): 1, (-12, -240): 1}
    assert all(profile == delta_profile for profile in local_profiles[2:])

    # A finite dilation marker F(q v_k)=epsilon_q.  Dilation labels are
    # unique.  For the sum matrix F(v_i+v_j), strict convexity of x^2 makes
    # the synchronized diagonal land on 2v_i and every independent/off-
    # diagonal sum miss the marker.
    dilation_profile = {
        1: Fraction(1, 2),
        2: Fraction(1, 3),
        3: Fraction(1, 5),
        4: Fraction(1, 7),
    }
    dilation_marker: dict[Point, Fraction] = {}
    for multiplier, value in dilation_profile.items():
        for point in points:
            marked = scale_point(multiplier, point)
            assert marked not in dilation_marker
            dilation_marker[marked] = value

    synchronized_value = dilation_profile[2]
    sum_matrix = [
        [dilation_marker.get(add_points(left, right), Fraction(0)) for right in points]
        for left in points
    ]
    assert sum_matrix == [
        [synchronized_value if i == j else Fraction(0) for j in range(count)]
        for i in range(count)
    ]

    # The synchronized average stays epsilon_2.  Independent N-by-N pair
    # averages are epsilon_2/N and hence lose the diagonal as N grows.
    independent_pair_averages = []
    for prefix in range(2, count + 1):
        block_total = sum(
            sum(row[:prefix])
            for row in sum_matrix[:prefix]
        )
        independent_average = block_total / (prefix * prefix)
        synchronized_average = sum(sum_matrix[i][i] for i in range(prefix)) / prefix
        assert synchronized_average == synchronized_value
        assert independent_average == synchronized_value / prefix
        independent_pair_averages.append(independent_average)

    # The exact inverse-cancellation matrix from the unique origin marker is
    # also delta_ij: same-index cancellation is not an independent limit.
    inverse_matrix = [
        [int(subtract_points(right, left) == (0, 0)) for right in points]
        for left in points
    ]
    assert inverse_matrix == [
        [int(i == j) for j in range(count)]
        for i in range(count)
    ]

    return MarkerCertificate(
        scales=scales,
        difference_set_size=len(difference_counts),
        unique_nonzero_differences=unique_nonzero,
        local_radius=local_radius,
        local_profile_sizes=tuple(len(profile) for profile in local_profiles),
        synchronized_sum_value=synchronized_value,
        independent_pair_averages=tuple(independent_pair_averages),
    )


def fmt(value: object) -> str:
    if isinstance(value, Fraction):
        return str(value)
    return str(value)


def print_sparse_report(certificates: list[SparseCycleCertificate]) -> None:
    print("[1] Sparse transient marker versus recurrent finite cycles")
    print("    period  first-return  bad-mass  mass(|k|<=2)  exact-local-radius")
    for c in certificates:
        print(
            f"    {c.period:>6}  {c.first_return:>12}  "
            f"{fmt(c.bad_mass):>8}  {fmt(c.fixed_window_mass):>12}  "
            f"{c.local_agreement_radius:>18}"
        )
    print(
        "    PASS: each finite marker is recurrent, but return time escapes; "
        "the local limit has return set {0}."
    )


def print_killed_walk_report(certificates: list[KilledWalkCertificate]) -> None:
    print("[2] Killed lazy nearest-neighbor walk on finite bad intervals")
    print(
        "    length  first-exit-horizon  center-survival  "
        "uniform-1-step  certified-gap-upper"
    )
    for c in certificates:
        print(
            f"    {c.length:>6}  {c.escape_horizon:>18}  "
            f"{fmt(c.center_survival):>15}  "
            f"{fmt(c.uniform_one_step_survival):>14}  "
            f"{fmt(c.perron_gap_upper_bound):>19}"
        )
    print(
        "    PASS: Q is substochastic and a finite power is strictly "
        "contractive, so rho(Q)<1 at every finite length; the exact "
        "two-state QSD has eigenvalue 3/4.  The rational "
        "Rayleigh certificates approach 1, so no uniform gap is asserted."
    )


def print_markov_report(certificates: list[MarkovCertificate]) -> None:
    print("[3] Primitive finite-state noisy-parity completions")
    print(
        "    q  theta  shape       states  min-positive(P)  min(P^K)  "
        "TV(shape,product)  top-contrast  mean-return"
    )
    for c in certificates:
        print(
            f"    {c.q:>1}  {fmt(c.theta):>5}  {str(c.shape):<11}  "
            f"{c.states:>6}  {fmt(c.transition_floor):>15}  "
            f"{fmt(c.kth_power_floor):>8}  {fmt(c.selected_tv):>17}  "
            f"{fmt(c.top_contrast):>12}  {c.mean_state_return:>11}"
        )
    print(
        "    PASS: P^K is strictly positive, the register is uniform/iid, "
        "all proper shape marginals are product, and only the full shape "
        "carries the displayed contrast."
    )


def print_torus_report(c: TorusCertificate) -> None:
    print("[4] Pairwise-independent temporal noisy parity on a finite torus")
    print(
        f"    roles={c.roles}, L={c.period}, rho={c.rho}, "
        f"root shift={c.root_shift}, quotient orbit={c.full_orbit_size}"
    )
    print(
        f"    selected root direction first returns at n={c.root_order}; "
        f"fixed window W={c.local_window}"
    )
    print(
        "    local TV for n=0..L: "
        + ", ".join(fmt(x) for x in c.local_tv_along_orbit)
    )
    print(
        "    moving staggered top moment for n=0..L: "
        + ", ".join(fmt(x) for x in c.staggered_moments)
    )
    print(
        "    PASS: every proper-role process marginal is iid product; the "
        "fixed two-site window is product throughout the nonreturning orbit, "
        "although a moving triple retains moment rho."
    )


def print_marker_report(c: MarkerCertificate) -> None:
    print("[5] Moment-curve/superlacunary marker")
    print(f"    scales M_k={c.scales}")
    print(
        f"    |S-S|={c.difference_set_size}; unique nonzero ordered "
        f"differences={c.unique_nonzero_differences}"
    )
    print(
        f"    centered profile sizes in the radius-{c.local_radius} box: "
        + ", ".join(str(x) for x in c.local_profile_sizes)
    )
    print(
        f"    F(v_i+v_j)={c.synchronized_sum_value} delta_ij; independent "
        "prefix-pair averages: "
        + ", ".join(fmt(x) for x in c.independent_pair_averages)
    )
    print(
        "    PASS: nonzero differences are unique, the translated marker "
        "has an exact delta tail locally, and synchronized sums survive "
        "while every off-diagonal/independent matrix entry vanishes."
    )


def main() -> None:
    print("Exact recurrent-boundary finite proxy checker")
    print("=" * 47)
    sparse = check_sparse_cycles()
    print_sparse_report(sparse)
    print()
    killed = check_killed_lazy_walks()
    print_killed_walk_report(killed)
    print()
    markov = check_markov_completions()
    print_markov_report(markov)
    print()
    torus = check_temporal_noisy_parity_torus()
    print_torus_report(torus)
    print()
    marker = check_moment_curve_marker()
    print_marker_report(marker)
    print()
    print("ALL EXACT FINITE CHECKS PASSED")
    print(
        "Boundary finding: finite recurrence/compactness alone supplies no "
        "uniform return.  Period, killed-walk lifetime, memory, and detecting "
        "window can all escape; synchronized indices are not independent limits."
    )


if __name__ == "__main__":
    main()
