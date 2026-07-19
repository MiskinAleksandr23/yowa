"""Exact integer audit for the finite transition counts in R-520.

This script is only a reproducibility check.  The proof is the coefficient
recurrence (4.8) in higher_cell_endpoint_r520.md.
"""

from collections import defaultdict
from itertools import product


def transition_ledger(r, profile):
    coefficients = {(0,) * r: 1}
    for block_size in profile:
        allocations = defaultdict(int)
        for word in product(range(r), repeat=block_size):
            if len(set(word)) == 1:
                continue
            count = [0] * r
            for color in word:
                count[color] += 1
            allocations[tuple(count)] += 1

        updated = defaultdict(int)
        for old, old_weight in coefficients.items():
            for allocation, allocation_weight in allocations.items():
                new = tuple(x + y for x, y in zip(old, allocation))
                updated[new] += old_weight * allocation_weight
        coefficients = updated

    ledger = defaultdict(int)
    for fiber_sizes, weight in coefficients.items():
        positive = [x for x in fiber_sizes if x]
        if len(positive) == r:
            if min(positive) >= 2:
                ledger["small"] += weight
            elif max(positive) >= r:
                ledger["heavy"] += weight
            else:
                ledger["light_terminal"] += weight
        elif len(positive) == 2 and min(positive) >= r:
            ledger["proper_two_image"] += weight
        else:
            ledger["proper_zero"] += weight
    ledger["active"] = (
        ledger["small"] + ledger["heavy"] + ledger["proper_two_image"]
    )
    return dict(ledger)


def main():
    cases = [
        ((3, 2, 2, 2, 2, 2), 6**11, 146_623_680),
        ((4, 2, 2, 2, 2, 2), 6**12, 2_278_518_720),
        ((3, 3, 2, 2, 2, 2), 6**12, 2_551_262_400),
    ]
    for profile, threshold, expected in cases:
        ledger = transition_ledger(6, profile)
        assert ledger["active"] == expected
        print(profile, ledger, "threshold", threshold)

    matrix_14 = [
        [90726, 907200, 907200, 2721600, 453600, 3628800, 2721600, 0, 0, 2790, 1080],
        [40320, 302406, 201600, 604800, 50400, 403200, 302400, 0, 0, 870, 240],
        [15120, 75600, 25206, 75600, 0, 0, 0, 0, 0, 210, 30],
        [15120, 75600, 25200, 75606, 0, 0, 0, 0, 0, 210, 30],
        [4320, 10800, 0, 0, 6, 0, 0, 0, 0, 30, 0],
        [4320, 10800, 0, 0, 0, 6, 0, 0, 0, 30, 0],
        [4320, 10800, 0, 0, 0, 0, 6, 0, 0, 30, 0],
        [0, 1382400, 11750400, 36403200, 34905600, 311500800, 245721600,
         354700806, 1282147200, 3840, 2880],
        [0, 1555200, 13478400, 41472000, 40936320, 358594560, 280350720,
         394994880, 1419871686, 4320, 4320],
        [40320, 302400, 201600, 604800, 50400, 403200, 302400, 0, 0, 876, 240],
        [1441440, 32432400, 86486400, 259459200, 151351200, 1210809600,
         908107200, 681080400, 2270268000, 90090, 51486],
    ]
    weight = [1006, 1001, 1001, 1001, 1001, 1000, 1001,
              11252, 12378, 1001, 20208]
    certificate = 1_902_000_000
    for row, coordinate in zip(matrix_14, weight):
        assert sum(x * y for x, y in zip(row, weight)) <= certificate * coordinate
    assert certificate < 6**12

    matrix_15_small = [
        [910972806, 8787744000, 8337600000],
        [1044610560, 9911687046, 9318205440],
        [1172931840, 11067114240, 10358072646],
    ]
    assert min(map(sum, matrix_15_small)) > 6**13
    print("M14 weighted certificate", certificate, "<", 6**12)
    print("M15 minimum row sum", min(map(sum, matrix_15_small)), ">", 6**13)


if __name__ == "__main__":
    main()
