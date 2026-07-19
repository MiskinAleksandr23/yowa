#!/usr/bin/env python3
"""Exact finite certificate for the R-719 origin-to-response audit."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path


SIGNS = (-1, 1)


def quadratic_form(matrix, vector):
    return sum(
        Fraction(vector[i]) * matrix[i][j] * Fraction(vector[j])
        for i in range(len(vector))
        for j in range(len(vector))
    )


def positive_posterior_angle_stress() -> None:
    # A rank-one orthogonal projection can retain an inherited response
    # while killing the flat direction exactly.
    posterior = (
        (Fraction(1, 2), Fraction(-1, 2)),
        (Fraction(-1, 2), Fraction(1, 2)),
    )
    inherited = (1, -1)
    flat = (1, 1)

    assert posterior[0][0] + posterior[1][1] == 1
    assert posterior[0][0] * posterior[1][1] == posterior[0][1] ** 2
    assert quadratic_form(posterior, inherited) == 2
    assert quadratic_form(posterior, flat) == 0
    for vector in product(range(-3, 4), repeat=2):
        assert quadratic_form(posterior, vector) >= 0

    # The complete-disjoint mask alone has no positivity.
    disjoint_mask = ((Fraction(0), Fraction(1)), (Fraction(1), Fraction(0)))
    assert quadratic_form(disjoint_mask, (1, -1)) == -2
    assert quadratic_form(disjoint_mask, (1, 1)) == 2


def parity_conditional_projection() -> None:
    # For s=3 roles and N=3 cells, exhaust all 2^(sN) sign arrays.
    # With S_l=prod_j R_(j,l), the exact unnormalized identity is
    # E[prod_j sum_l R_(j,l) | (S_l)_l] = sum_l S_l.  It remains true
    # after conditioning only on sum_l S_l.
    s = 3
    n = 3
    by_syndrome = defaultdict(lambda: [0, 0])
    by_sum = defaultdict(lambda: [0, 0])

    for raw in product(SIGNS, repeat=s * n):
        roles = tuple(tuple(raw[j * n : (j + 1) * n]) for j in range(s))
        syndrome = tuple(
            roles[0][ell] * roles[1][ell] * roles[2][ell]
            for ell in range(n)
        )
        diagonal_word = 1
        for role in roles:
            diagonal_word *= sum(role)
        syndrome_sum = sum(syndrome)

        by_syndrome[syndrome][0] += diagonal_word
        by_syndrome[syndrome][1] += 1
        by_sum[syndrome_sum][0] += diagonal_word
        by_sum[syndrome_sum][1] += 1

    assert len(by_syndrome) == 2**n
    for syndrome, (total, count) in by_syndrome.items():
        assert Fraction(total, count) == sum(syndrome)
    for syndrome_sum, (total, count) in by_sum.items():
        assert Fraction(total, count) == syndrome_sum

    # Restoring N^(-s/2) and N^(-1/2) gives coefficient
    # N^((1-s)/2)=1/N at s=3.
    assert Fraction(1, n) == Fraction(1, 3)


def parity_quadratic_decay_and_collision() -> None:
    r = 6
    rho = Fraction(2, 3)
    values = []
    for n in range(2, 65):
        value = rho**2 * 2 ** (r - 1) * Fraction(n - 1, n ** (r - 1))
        values.append(value)
        assert value > 0
        assert value <= rho**2 * 2 ** (r - 1) * Fraction(1, n ** (r - 2))
    assert all(values[i + 1] < values[i] for i in range(len(values) - 1))
    assert values[-1] < Fraction(1, 10000)

    # R-457's fully matched edge has only two source words among 2r
    # occurrences.  An R-510 absolute square can duplicate an otherwise
    # injective R-tuple, leaving at most R distinct words among 2R.
    matched_occurrences = tuple(x for _ in range(r) for x in (0, 1))
    assert len(matched_occurrences) == 2 * r
    assert len(set(matched_occurrences)) == 2

    one_arm = tuple(range(r))
    squared_occurrences = one_arm + one_arm
    complete_injective = tuple(range(2 * r))
    assert len(squared_occurrences) == 2 * r
    assert len(set(squared_occurrences)) == r
    assert len(set(complete_injective)) == 2 * r


def grouped_history_loss() -> None:
    # A depth-d word has a local replica bit and one of s old-cell labels
    # at every level.  Histories with one global replica bit are only a
    # 2^(1-d) fraction of all words.
    s = 3
    previous_fraction = None
    for depth in range(1, 9):
        total = (2 * s) ** depth
        coherent = 2 * s**depth
        fraction = Fraction(coherent, total)
        assert fraction == Fraction(1, 2 ** (depth - 1))
        if previous_fraction is not None:
            assert fraction < previous_fraction
        previous_fraction = fraction

        if depth >= 2:
            pair_projection_sq = Fraction(comb(coherent, 2), comb(total, 2))
            assert 0 < pair_projection_sq < fraction

    # At depth two, interleaving and grouping differ by the middle swap.
    interleaved = ("a1", "b1", "a2", "b2")
    grouped = ("a1", "a2", "b1", "b2")
    assert interleaved != grouped
    assert interleaved[1:3] == tuple(reversed(grouped[1:3]))


def finite_markov_prefix_firewall() -> None:
    r = 6
    k = 11
    shape = (0, 2, 4, 6, 8, 11)
    theta = Fraction(1, 3)
    states = tuple(product(SIGNS, repeat=k))

    assert len(shape) == r
    assert shape[0] == 0 and shape[-1] == k
    assert all(shape[i] < shape[i + 1] for i in range(r - 1))

    def transition(state, output):
        interaction = output
        for position in shape[:-1]:
            interaction *= state[position]
        return Fraction(1, 2) * (1 + theta * interaction)

    def advance(state, output):
        return state[1:] + (output,)

    for state in states:
        probabilities = tuple(transition(state, output) for output in SIGNS)
        assert all(probability > 0 for probability in probabilities)
        assert sum(probabilities) == 1

    # Exact uniform stationarity of the K-block chain.
    uniform_state = Fraction(1, 2**k)
    for target in states:
        incoming = Fraction(0)
        for oldest in SIGNS:
            predecessor = (oldest,) + target[:-1]
            incoming += uniform_state * transition(predecessor, target[-1])
        assert incoming == uniform_state

    # Exact selected r-symbol law.
    selected_law = defaultdict(Fraction)
    for state in states:
        selected_old = tuple(state[position] for position in shape[:-1])
        for output in SIGNS:
            selected_law[selected_old + (output,)] += (
                uniform_state * transition(state, output)
            )

    assert len(selected_law) == 2**r
    for selected in product(SIGNS, repeat=r):
        top_sign = 1
        for value in selected:
            top_sign *= value
        expected = Fraction(1, 2**r) * (1 + theta * top_sign)
        assert selected_law[selected] == expected

    # Every proper selected marginal is exactly fair product.
    positions = tuple(range(r))
    for width in range(r):
        for subset in combinations(positions, width):
            marginal = defaultdict(Fraction)
            for selected, probability in selected_law.items():
                marginal[tuple(selected[position] for position in subset)] += probability
            assert len(marginal) == 2**width
            assert set(marginal.values()) == {Fraction(1, 2**width)}

    top_coefficient = sum(
        probability
        * (-1 if sum(value == -1 for value in selected) % 2 else 1)
        for selected, probability in selected_law.items()
    )
    assert top_coefficient == theta

    # Positive de Bruijn edges make every prescribed output path legal;
    # K outputs overwrite the starting state.  The all-plus state also
    # has a positive self-loop, so the chain is primitive.
    targets = (states[0], states[-1], tuple(SIGNS[i % 2] for i in range(k)))
    for start in states:
        for target in targets:
            current = start
            path_probability = Fraction(1)
            for output in target:
                path_probability *= transition(current, output)
                current = advance(current, output)
            assert current == target
            assert path_probability > 0
    all_plus = states[-1]
    assert advance(all_plus, 1) == all_plus
    assert transition(all_plus, 1) > 0


def report_scope_markers() -> None:
    report = Path(__file__).with_name("origin_to_response_audit_r719.md").read_text()
    required = (
        "B0 remains open",
        "positive conditional-square energy",
        "at most R distinct words among 2R occurrences",
        "Grouped and interleaved limits are different",
        "<x_d,P_d^arm x_d>",
        "limited finite-prefix firewall",
        "collision estimate--R-478/R-516",
        "already close every fixed quadratic",
        "origin-sensitive localization",
        "forced additive/sum-grid relations",
        "does not prove that only an infinite-recurrence",
    )
    for marker in required:
        assert marker in report

    malformed = (
        "`calC_0)",
        "`r)-shape",
        "`T)",
        "`K_d)",
        "`2r)",
        "`v<2r)",
        "`Z)-orbit",
        "`epsilon>0)",
    )
    for marker in malformed:
        assert marker not in report


def main() -> None:
    positive_posterior_angle_stress()
    parity_conditional_projection()
    parity_quadratic_decay_and_collision()
    grouped_history_loss()
    finite_markov_prefix_firewall()
    report_scope_markers()
    print("R719 origin-to-response audit certificate: PASS")
    print("posterior stress: inherited energy positive, flat angle exactly zero")
    print("parity: role-top regression survives while quadratic response decays")
    print("R510/R519: square diagonal has <=R distinct words, not 2R")
    print("chronology: grouped and interleaved replica orders are distinct")
    print("finite Markov stress: isolated top shape plus freely placed later tests")
    print("scope firewall: no claim against forced finite additive/sum-grid catalogues")
    print("verdict: no certified origin-weighted lower frame; B0 remains open")


if __name__ == "__main__":
    main()
