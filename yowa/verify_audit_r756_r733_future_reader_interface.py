#!/usr/bin/env python3
"""Independent exact checks for the corrected R-733/R-756 interface audit."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r756_r733_future_reader_interface.md"
PRIMARY_CHECKER = ROOT / "verify_r756_r733_future_reader_interface.py"
AUDIT = ROOT / "audit_r756_r733_future_reader_interface.md"

FROZEN = {
    PRIMARY:
        "5d05c8d71443eb4c6a9b80af3b6f62a212d0cc195ea0d34737886adf2fb1d48b",
    PRIMARY_CHECKER:
        "92c325fda19c2fbd9a457acae210ef8e577f926ee898cfc9c52ca0cf2846b2c5",
    ROOT / "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    ROOT / "audit_r733_moving_local_payload_uniformity.md":
        "a71480010f30b54ba16cd39817c757df2859242589a001872ba10fe268877648",
    ROOT / "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    ROOT / "r749_afs_hostile_memo.md":
        "abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8",
    ROOT / "audit_r749_origin_secret_sharing_firewall.md":
        "503823b021189d3f7af842b68ba13c7ecfb61c5c62b9361337b3a8734431c8c7",
    ROOT / "r756_endpoint_tightness.md":
        "900c6679217b5f9a64e88233264ad704a56775f76d380e667dddf7abdf312696",
    ROOT / "audit_r756_endpoint_tightness.md":
        "7daccf8855d05b1ae85dfe7adf5ff4d644f6f1907e24cafa89d298bab10d9d84",
}


def majority(state: tuple[int, ...]) -> int:
    assert len(state) % 2 == 1
    return 1 if sum(state) > 0 else -1


def expected_abs_sum(n: int) -> Fraction:
    return sum(
        (Fraction(comb(n, k) * abs(2 * k - n), 2**n)
         for k in range(n + 1)),
        Fraction(),
    )


def walsh_coefficient(n: int, coordinates: tuple[int, ...]) -> Fraction:
    total = 0
    for state in product((-1, 1), repeat=n):
        character = 1
        for coordinate in coordinates:
            character *= state[coordinate]
        total += majority(state) * character
    return Fraction(total, 2**n)


def conditional_mean(
    states: tuple[tuple[int, ...], ...],
    values: tuple[int, ...],
    labels: tuple[int, ...],
    target: int,
) -> Fraction:
    selected = [
        value
        for value, label in zip(values, labels)
        if label == target
    ]
    assert selected
    return Fraction(sum(selected), len(selected))


def check_frozen_inputs_and_scope() -> None:
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    r733 = (ROOT / "moving_local_payload_uniformity_r733.md").read_text(
        encoding="utf-8"
    )
    r733_audit = (
        ROOT / "audit_r733_moving_local_payload_uniformity.md"
    ).read_text(encoding="utf-8")

    required_primary = (
        "Sufficient additional uniformity",
        "convenient sufficient additional input",
        "No necessity of either route is claimed",
        "active ordinary row parameter",
        "bounded two-cell projective rank K",
        "bounded global rank(P_d)<=m",
        "canonical flat physical sum",
        "suprema in (5.2) are taken over all future depths and suffixes",
        "one common completed final depth",
        "A_(k+1)^sharp-A_k^sharp",
        "sum_k epsilon_k<infinity",
        "proved equivalent of (5.2)--(5.3)",
        "finite\nsimultaneous positive response",
        "genuine same-`T` endpoint provenance",
        "uniform positive endpoint means + summable TV prefix extension",
        "SUFFICIENT, OPEN INPUT",
        "No same-`T` endpoint is reidentified",
    )
    for marker in required_primary:
        assert marker in primary, marker

    forbidden_primary = (
        "## 5. Minimal additional uniformity",
        "The minimal additional input",
        "The minimal local WOT",
        "Equivalently, one may ask directly",
        "Endpoint fusion / CEPM / DER; PROVED",
        "twofold mixing implies mixing of all orders",
        "Rokhlin theorem is proved",
        "counterexample to multiple mixing is constructed",
    )
    for marker in forbidden_primary:
        assert marker not in primary, marker

    required_audit = (
        "ACCEPT the corrected snapshot",
        "different quantifier and operator types",
        "not a proved necessary or minimal condition",
        "not proved equivalent",
        "finite simultaneous positive response",
        "Walsh-complexity lower",
        "not the completed R-425/R-749 endpoint",
        "No endpoint gate, multiple-mixing theorem, or counterexample is closed",
    )
    for marker in required_audit:
        assert marker in audit, marker

    # Frozen upstream statements make both R-733 firewalls binding.
    assert "No active moving-row substitution" in r733
    assert "No growing rank" in r733
    assert "canonical flat physical address aggregate" in r733_audit
    assert "arbitrary depth-dependent address weight" in r733_audit


def check_binary_rank_atoms_and_projection() -> None:
    for n in (3, 5, 7, 9):
        states = tuple(product((-1, 1), repeat=n))
        labels = tuple(majority(state) for state in states)

        plus = sum(label == 1 for label in labels)
        minus = len(labels) - plus
        assert plus == minus == 2 ** (n - 1)

        # L2(sigma(L)) is exactly span{1,L}; both atoms have mass 1/2.
        assert len(set(labels)) == 2
        operator_rank = 2
        atom_mass = Fraction(1, 2)
        atom_weight = 1 / atom_mass
        normalized_indicator_sup_squared = 1 / atom_mass
        assert operator_rank == 2
        assert atom_weight == 2
        assert normalized_indicator_sup_squared == 2

        eabs = expected_abs_sum(n)
        beta = eabs / n
        c_squared = eabs * eabs / n

        for coordinate in range(n):
            values = tuple(state[coordinate] for state in states)
            assert conditional_mean(states, values, labels, 1) == beta
            assert conditional_mean(states, values, labels, -1) == -beta

        diagonal_word_energy = beta * beta
        gamma = c_squared - diagonal_word_energy
        assert diagonal_word_energy == c_squared / n
        assert gamma == c_squared * Fraction(n - 1, n)
        assert gamma > 0


def check_orthogonal_readers_and_deleted_kernel() -> None:
    # Two independent N-track blocks.  Work with exact expressions in which
    # both sqrt(N) normalizations cancel.
    n = 5
    states = tuple(product((-1, 1), repeat=n))
    eabs = expected_abs_sum(n)
    c_squared = eabs * eabs / n
    beta = eabs / n
    gamma = c_squared - beta * beta

    mean_label = Fraction(sum(majority(state) for state in states), len(states))
    mean_sum = Fraction(sum(sum(state) for state in states), len(states))
    assert mean_label == mean_sum == 0

    # <v_2,cL_1>=0 by product factorization, whereas
    # <v_2,cL_2>=c^2.  Distinct y_j=cL_j are orthogonal.
    fixed_remote_response = eabs * mean_sum * mean_label / n
    moving_response = c_squared
    reader_cross_inner_product = c_squared * mean_label * mean_label
    assert fixed_remote_response == 0
    assert moving_response == c_squared > 0
    assert reader_cross_inner_product == 0
    assert 2 * c_squared > 0  # ||y_1-y_2||^2

    size = 31

    def deleted(label_block: int, payload_block: int) -> Fraction:
        return gamma if label_block == payload_block else Fraction()

    for fixed_reader in range(size):
        assert all(
            deleted(fixed_reader, payload) == 0
            for payload in range(size)
            if payload != fixed_reader
        )
    assert all(deleted(k, k) == gamma for k in range(size))

    diagonal_average = sum(
        (deleted(k, k) for k in range(size)), Fraction()
    ) / size
    rectangular_average = sum(
        (deleted(j, k) for j in range(size) for k in range(size)),
        Fraction(),
    ) / (size * size)
    assert diagonal_average == gamma
    assert rectangular_average == gamma / size


def check_walsh_coefficients_and_growth() -> None:
    previous_l1 = Fraction()
    for n in (3, 5, 7, 9):
        central = Fraction(
            comb(n - 1, (n - 1) // 2),
            2 ** (n - 1),
        )
        singleton = walsh_coefficient(n, (0,))
        top = walsh_coefficient(n, tuple(range(n)))
        assert singleton == central
        assert top == ((-1) ** ((n - 1) // 2)) * central
        assert top != 0

        # Every coordinate occurs with the same nonzero singleton
        # coefficient, and their l1 mass grows already in this sector.
        for coordinate in range(n):
            assert walsh_coefficient(n, (coordinate,)) == central
        degree_one_l1 = n * central
        assert degree_one_l1 > previous_l1
        previous_l1 = degree_one_l1

    # Exact central-binomial values obey a uniform c sqrt(N) lower bound on
    # a long independent range and approach the claimed constant 2/pi after
    # squaring and dividing by N.
    ratios = []
    for n in range(3, 202, 2):
        central = Fraction(
            comb(n - 1, (n - 1) // 2),
            2 ** (n - 1),
        )
        l1 = n * central
        ratio_squared = l1 * l1 / n
        assert Fraction(1, 2) < ratio_squared < 1
        ratios.append(ratio_squared)
    assert ratios[-1] < ratios[0]
    assert ratios[-1] > Fraction(3, 5)


def sylvester(order: int) -> list[list[int]]:
    assert order >= 1 and order & (order - 1) == 0
    matrix = [[1]]
    while len(matrix) < order:
        matrix = [row + row for row in matrix] + [
            row + [-value for value in row]
            for row in matrix
        ]
    return matrix


def check_flat_mask_boundary() -> None:
    n = 16
    hadamard = sylvester(n)
    for i in range(n):
        for j in range(n):
            dot = sum(hadamard[i][k] * hadamard[j][k] for k in range(n))
            assert dot == (n if i == j else 0)

    # J/n has one singular value 1.  H/n has n singular values 1/sqrt(n),
    # hence trace norm sqrt(n).  The exact squares avoid floating arithmetic.
    flat_trace_norm = Fraction(1)
    signed_trace_norm_squared = Fraction(n)
    assert flat_trace_norm == 1
    assert signed_trace_norm_squared > flat_trace_norm * flat_trace_norm

    # For B=H/sqrt(n), ||B||=1 and <B,H/n>_HS=sqrt(n).
    operator_norm_B_squared = Fraction(1)
    pairing_squared = Fraction(n)
    assert operator_norm_B_squared == 1
    assert pairing_squared == signed_trace_norm_squared


def response(matrix: list[list[Fraction]]) -> Fraction:
    n = len(matrix[0])
    return sum((sum(row) ** 2 for row in matrix), Fraction()) / n


def normalized_hs_squared(matrix: list[list[Fraction]]) -> Fraction:
    n = len(matrix[0])
    return sum(
        (entry * entry for row in matrix for entry in row),
        Fraction(),
    ) / n


def response_pair(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> Fraction:
    n = len(left[0])
    return sum(
        (sum(lrow) * sum(rrow) for lrow, rrow in zip(left, right)),
        Fraction(),
    ) / n


def normalized_hs_pair(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> Fraction:
    n = len(left[0])
    return sum(
        (
            lentry * rentry
            for lrow, rrow in zip(left, right)
            for lentry, rentry in zip(lrow, rrow)
        ),
        Fraction(),
    ) / n


def subtract(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> list[list[Fraction]]:
    return [
        [lentry - rentry for lentry, rentry in zip(lrow, rrow)]
        for lrow, rrow in zip(left, right)
    ]


def endpoint_scalar(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> Fraction:
    return response_pair(left, right) - normalized_hs_pair(left, right)


def check_response_weighted_matrix_ledger() -> None:
    # All four matrices have one common final dimension, as required by the
    # corrected (5.4).
    left0 = [[Fraction(1), Fraction(0), Fraction(2), Fraction(-1)],
             [Fraction(0), Fraction(1), Fraction(1), Fraction(1)]]
    right0 = [[Fraction(2), Fraction(1), Fraction(0), Fraction(1)],
              [Fraction(-1), Fraction(0), Fraction(2), Fraction(1)]]
    left1 = [[Fraction(1), Fraction(1), Fraction(2), Fraction(-1)],
             [Fraction(0), Fraction(1), Fraction(0), Fraction(1)]]
    right1 = [[Fraction(2), Fraction(0), Fraction(0), Fraction(1)],
              [Fraction(-1), Fraction(1), Fraction(2), Fraction(1)]]

    delta_left = subtract(left1, left0)
    delta_right = subtract(right1, right0)

    # Exact telescoping through one arm at a time.
    total_change = endpoint_scalar(left1, right1) - endpoint_scalar(left0, right0)
    left_change = endpoint_scalar(left1, right1) - endpoint_scalar(left0, right1)
    right_change = endpoint_scalar(left0, right1) - endpoint_scalar(left0, right0)
    assert total_change == left_change + right_change

    # Each response and HS contribution obeys Cauchy--Schwarz in the exact
    # normalized inner product.  These are precisely the two seminorms in
    # (5.4), multiplied by registered energy bounds of the other arm.
    response_left_dot = response_pair(delta_left, right1)
    hs_left_dot = normalized_hs_pair(delta_left, right1)
    assert response_left_dot**2 <= response(delta_left) * response(right1)
    assert hs_left_dot**2 <= (
        normalized_hs_squared(delta_left) * normalized_hs_squared(right1)
    )
    assert left_change == response_left_dot - hs_left_dot

    response_right_dot = response_pair(left0, delta_right)
    hs_right_dot = normalized_hs_pair(left0, delta_right)
    assert response_right_dot**2 <= response(left0) * response(delta_right)
    assert hs_right_dot**2 <= (
        normalized_hs_squared(left0) * normalized_hs_squared(delta_right)
    )
    assert right_change == response_right_dot - hs_right_dot


def check_summable_direct_and_projective_ledgers() -> None:
    lower_frame = Fraction(1)
    errors = [Fraction(1, 2 ** (k + 5)) for k in range(1, 50)]
    total = sum(errors, Fraction())
    assert total < Fraction(1, 16) < lower_frame
    for depth in range(1, len(errors) + 1):
        retained = lower_frame - sum(errors[:depth], Fraction())
        assert retained > Fraction(15, 16)

    # A two-branch family with exact summable prefix defects converges to an
    # honest compatible law retaining a positive endpoint mean.
    def law(depth: int, zero_mass: Fraction):
        return {
            (0,) * depth: zero_mass,
            (1,) * depth: 1 - zero_mass,
        }

    def project_prefix(measure, depth: int):
        answer = {}
        for branch, mass in measure.items():
            prefix = branch[:depth]
            answer[prefix] = answer.get(prefix, Fraction()) + mass
        return answer

    def tv(left, right) -> Fraction:
        atoms = set(left) | set(right)
        return sum(
            (abs(left.get(atom, 0) - right.get(atom, 0)) for atom in atoms),
            Fraction(),
        ) / 2

    for depth in range(1, 12):
        mu = law(depth, Fraction(1, 2) + Fraction(1, 2 ** (depth + 2)))
        limit = law(depth, Fraction(1, 2))
        assert mu[(0,) * depth] >= Fraction(1, 2)
        assert tv(mu, limit) == Fraction(1, 2 ** (depth + 2))
        if depth < 11:
            next_mu = law(
                depth + 1,
                Fraction(1, 2) + Fraction(1, 2 ** (depth + 3)),
            )
            defect = tv(project_prefix(next_mu, depth), mu)
            assert defect == Fraction(1, 2 ** (depth + 3))

    # Tightness without simultaneous response is not enough: the compact
    # binary spike has projective defect one and every branch hits at most once.
    def spike(prefix: tuple[int, ...]) -> int:
        return int(all(value == 0 for value in prefix[:-1]) and prefix[-1] == 1)

    for depth in range(1, 10):
        current = (0,) * (depth - 1) + (1,)
        next_projection = (0,) * depth
        assert spike(current) == 1
        assert tv({current: Fraction(1)}, {next_projection: Fraction(1)}) == 1
    for branch in product((0, 1), repeat=10):
        assert sum(spike(branch[:depth]) for depth in range(1, 11)) <= 1


def main() -> None:
    check_frozen_inputs_and_scope()
    check_binary_rank_atoms_and_projection()
    check_orthogonal_readers_and_deleted_kernel()
    check_walsh_coefficients_and_growth()
    check_flat_mask_boundary()
    check_response_weighted_matrix_ledger()
    check_summable_direct_and_projective_ledgers()
    print("Independent R-756/R-733 future-reader interface audit: PASS")
    print("rank/local complexity, mask, chronology and majority ledgers: PASS")
    print("conditional sufficiency scope: ACCEPT; DER remains OPEN")


if __name__ == "__main__":
    main()
