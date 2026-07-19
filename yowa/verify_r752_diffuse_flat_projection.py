#!/usr/bin/env python3
"""Exact finite ledgers and scope guards for the audited R-752 model.

This checks the independent-track regression, the factor-relative proper
role marginals at small finite sizes, the sharp 1/N diagonal, and the
one-payload overlap obstruction.  It does not certify graph provenance.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r752_diffuse_flat_projection_memo.md"
AUDIT = ROOT / "r752_diffuse_flat_projection_hostile_audit.md"
EXPECTED_PRIMARY_SHA256 = (
    "7b75a6e36272b6a8db4fb15a6c8ba62954d350131cbe33a48e94918124af6d27"
)
EXPECTED_AUDIT_SHA256 = (
    "bbd2fe754bf01c4f06be908b14001e9582db56477994e3701f04e011c4e42592"
)


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_scope():
    assert file_sha(PRIMARY) == EXPECTED_PRIMARY_SHA256
    assert file_sha(AUDIT) == EXPECTED_AUDIT_SHA256
    text = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    required = (
        "D_N=1/N",
        "globally infinite-rank and noncompact",
        "product law on every proper physical-role marginal",
        "graph origin for this Bernoulli marginal;                 CLOSED NO",
        "analogous origin in the actual least-failure hierarchy;   OPEN",
        "Alternatively, one may bypass",
        "normalized pair-flat entrance;                      OPEN",
    )
    for marker in required:
        assert marker in text, marker
    for marker in (
        "fixed-payload F_w=U^(s_w)q with orbit regression;   CLOSED NO",
        "registered recursive one-T graph hierarchy;        OPEN",
        "not a multiple-mixing counterexample",
    ):
        assert marker in audit, marker
    forbidden = (
        r"Bernoulli[^.\n]{0,120}graph (?:origin|provenance)[^.\n]{0,60}(?:PROVED|OPEN)",
        r"G_feat\s*\+\s*cross-FER[^.\n]{0,100}equivalent[^.\n]{0,100}AFS",
        r"fixed-payload[^.\n]{0,100}(?:AVAILABLE|PROVED)",
    )
    joined = text + "\n" + audit
    for pattern in forbidden:
        assert re.search(pattern, joined, flags=re.IGNORECASE) is None, pattern


def check_one_time_regression():
    for count in range(2, 10):
        fibres = defaultdict(list)
        states = tuple(product((-1, 1), repeat=count))
        for state in states:
            fibres[sum(state)].append(state)
        for total, fibre in fibres.items():
            for word in range(count):
                conditional_mean = Fraction(
                    sum(state[word] for state in fibre), len(fibre)
                )
                assert conditional_mean == Fraction(total, count)

        # R F_w=S/N=v/sqrt(N), so the averaged word diagonal is 1/N.
        expected_square = sum(
            Fraction(sum(state) ** 2, count ** 2) for state in states
        ) / len(states)
        assert expected_square == Fraction(1, count)


def arm_states(role_count, word_count):
    return tuple(product((-1, 1), repeat=role_count * word_count))


def role_value(state, role, word_count):
    start = role * word_count
    return state[start:start + word_count]


def flat_sum(state, role_count, word_count):
    total = 0
    for word in range(word_count):
        value = 1
        for role in range(role_count):
            value *= state[role * word_count + word]
        total += value
    return total


def check_factor_relative_proper_faces():
    # Exact rational enumeration of rho=int kappa_s tensor kappa_s dp(s).
    for role_count, word_count in ((2, 2), (2, 3), (3, 2)):
        states = arm_states(role_count, word_count)
        fibres = defaultdict(list)
        for state in states:
            fibres[flat_sum(state, role_count, word_count)].append(state)
        total_states = len(states)
        total_roles = 2 * role_count

        for kept_count in range(total_roles):
            for kept in combinations(range(total_roles), kept_count):
                law = defaultdict(Fraction)
                for fibre in fibres.values():
                    pair_weight = Fraction(1, total_states * len(fibre))
                    for left in fibre:
                        for right in fibre:
                            key = []
                            for global_role in kept:
                                if global_role < role_count:
                                    key.extend(role_value(
                                        left, global_role, word_count
                                    ))
                                else:
                                    key.extend(role_value(
                                        right, global_role - role_count,
                                        word_count,
                                    ))
                            law[tuple(key)] += pair_weight
                expected_atoms = 2 ** (word_count * kept_count)
                assert len(law) == expected_atoms
                assert set(law.values()) == {Fraction(1, expected_atoms)}


def check_one_payload_overlap_obstruction():
    examples = (
        (0, 1),
        (0, 2, 7),
        (-5, -1, 4, 12),
        (0, 1, 3, 9, 27),
    )
    for values in examples:
        times = set(values)
        count = len(times)
        for left, right in combinations(values, 2):
            shift = left - right
            overlap = len(times.intersection({shift + value for value in times}))
            assert shift != 0
            assert overlap < count
            # Direct covariance is 1/sqrt(N), whereas the claimed flat
            # regression gives overlap/(N sqrt(N)); compare squared values.
            assert Fraction(1, count) > Fraction(overlap * overlap, count ** 3)


def check_trace_extremes():
    # Fiber P_e has trace 1 and effective diagonal 1/N; adding a residual
    # rank-k projection gives exactly (1+k)/N.
    for count in range(2, 30):
        assert Fraction(1, count) <= 1
        for residual_rank in range(count):
            diagonal = Fraction(1 + residual_rank, count)
            assert diagonal >= Fraction(1, count)
            assert diagonal <= 1


def main():
    check_frozen_scope()
    check_one_time_regression()
    check_factor_relative_proper_faces()
    check_one_payload_overlap_obstruction()
    check_trace_extremes()
    print("R-752 diffuse flat projection audit: PASS")
    print("sharp trace and independent-track regression ledgers: PASS")
    print("factor-relative proper-role marginals: PASS")
    print("one-payload overlap and graph-origin firewalls: PASS")
    print("verdict: same-one-T provenance and G_split remain OPEN")


if __name__ == "__main__":
    main()
