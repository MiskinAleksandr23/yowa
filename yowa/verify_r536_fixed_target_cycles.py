#!/usr/bin/env python3
"""Exact fixed-target averaging countercycles for R-536.

The rational lower endpoints are emitted by
``r536_degree15_pair_mask_spectra.py``.  This script checks the three
two-cycles of exact partitions and multiplies the certified lower endpoints
over every physical pair target.
"""

from fractions import Fraction
from functools import lru_cache
from math import prod


def profile(partition):
    return tuple(sorted((len(block) for block in partition), reverse=True))


def block_index(partition):
    answer = {}
    for index, block in enumerate(partition):
        for point in block:
            assert point not in answer
            answer[point] = index
    assert set(answer) == set(range(15))
    return answer


def nonconstant_on(source, successor):
    successor_index = block_index(successor)
    return all(len({successor_index[point] for point in block}) >= 2 for block in source)


def alignment(partition, target):
    index = block_index(partition)
    first, second = target
    first_block = index[first]
    second_block = index[second]
    first_size = len(partition[first_block])
    second_size = len(partition[second_block])
    if first_block == second_block:
        return f"same-{first_size}"
    if first_size == second_size:
        return f"distinct-{first_size}"
    return "+".join(str(size) for size in sorted((first_size, second_size), reverse=True))


PHYSICAL_C = {
    "pairs": ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9)),
    "p": ((0, 2), (1, 4), (6, 8), (3, 5, 10), (7, 11, 12), (9, 13, 14)),
    "q": ((0, 3), (1, 5), (7, 9), (2, 6, 10), (4, 8, 11), (12, 13, 14)),
    "wanted": ("distinct-2", "3+2", "3+2", "3+2", "3+2"),
}

PHYSICAL_D = {
    "pairs": ((0, 1), (2, 3), (4, 5), (6, 7)),
    "p": ((0, 2), (1, 4), (3, 6), (5, 7), (8, 9, 10, 11), (12, 13, 14)),
    "q": ((0, 4), (1, 6), (2, 5), (3, 7), (8, 9, 12, 13), (10, 11, 14)),
    "wanted": ("distinct-2",) * 4,
}

PHYSICAL_E = {
    "pairs": ((0, 1), (2, 3), (4, 5)),
    "p": ((0, 2), (1, 4), (3, 5), (6, 7, 8), (9, 10, 11), (12, 13, 14)),
    "q": ((0, 4), (1, 3), (2, 5), (6, 9, 12), (7, 10, 13), (8, 11, 14)),
    "wanted": ("distinct-2",) * 3,
}


# Certified lower/upper numerators with common denominator 10^9.  Trailing
# zeroes are restored here when the reduced fractions printed by the main
# certificate script have smaller denominators.
BOUNDS = {
    "active": {
        "C:same-5": (878_833_654, 878_833_657),
        "C:same-2": (753_566_108, 753_566_110),
        "C:5+2": (1_103_909_482, 1_103_909_486),
        "C:distinct-2": (1_191_164_099, 1_191_164_103),
        "D:same-4": (942_179_409, 942_179_411),
        "D:same-3": (940_952_349, 940_952_352),
        "D:same-2": (808_654_836, 808_654_838),
        "D:4+3": (1_050_842_522, 1_050_842_527),
        "D:4+2": (1_186_148_413, 1_186_148_417),
        "D:3+2": (1_196_872_511, 1_196_872_514),
        "D:distinct-2": (1_277_433_682, 1_277_433_685),
        "E:same-3": (1_000_189_791, 1_000_189_793),
        "E:same-2": (859_247_256, 859_247_257),
        "E:distinct-3": (1_144_913_346, 1_144_913_350),
        "E:3+2": (1_271_710_053, 1_271_710_056),
        "E:distinct-2": (1_356_685_228, 1_356_685_232),
    },
    "small": {
        "C:same-5": (694_656_162, 694_656_165),
        "C:same-2": (624_208_665, 624_208_666),
        "C:5+2": (878_238_284, 878_238_289),
        "C:distinct-2": (970_127_056, 970_127_060),
        "D:same-4": (739_955_776, 739_955_779),
        "D:same-3": (748_238_971, 748_238_975),
        "D:same-2": (663_635_024, 663_635_026),
        "D:4+3": (797_627_533, 797_627_542),
        "D:4+2": (934_669_516, 934_669_521),
        "D:3+2": (946_463_582, 946_463_587),
        "D:distinct-2": (1_030_559_085, 1_030_559_089),
        "E:same-3": (791_799_310, 791_799_313),
        "E:same-2": (701_771_361, 701_771_362),
        "E:distinct-3": (869_200_678, 869_200_685),
        "E:3+2": (1_001_096_091, 1_001_096_096),
        "E:distinct-2": (1_089_466_867, 1_089_466_871),
    },
}


INNER_PROFILES = {
    "C": (5, 2, 2, 2, 2, 2),
    "D": (4, 3, 2, 2, 2, 2),
    "E": (3, 3, 3, 2, 2, 2),
}


def alignment_name(letter, sizes, first_block, second_block):
    first_size = sizes[first_block]
    second_size = sizes[second_block]
    if first_block == second_block:
        return f"{letter}:same-{first_size}"
    pair = tuple(sorted((first_size, second_size), reverse=True))
    if pair[0] == pair[1]:
        return f"{letter}:distinct-{pair[0]}"
    return f"{letter}:{pair[0]}+{pair[1]}"


def worst_matching(letter, number_of_pairs, language):
    sizes = INNER_PROFILES[letter]
    bounds = BOUNDS[language]

    @lru_cache(None)
    def recurse(capacities, pairs_left):
        if pairs_left == 0:
            return Fraction(1), ()
        if sum(capacities) < 2 * pairs_left:
            return Fraction(-1), ()
        first = next(index for index, capacity in enumerate(capacities) if capacity)

        skipped = list(capacities)
        skipped[first] -= 1
        best_value, best_types = recurse(tuple(skipped), pairs_left)

        for second in range(first, len(capacities)):
            if capacities[second] - (second == first) <= 0:
                continue
            successor = list(capacities)
            successor[first] -= 1
            successor[second] -= 1
            value, types = recurse(tuple(successor), pairs_left - 1)
            name = alignment_name(letter, sizes, first, second)
            value *= Fraction(bounds[name][1], 10**9)
            if value > best_value:
                best_value = value
                best_types = (name,) + types
        return best_value, best_types

    upper, types = recurse(tuple(sizes), number_of_pairs)
    lower = prod(Fraction(bounds[name][0], 10**9) for name in types)
    return lower, upper, types


def check(name, data):
    expected_profile = {"C": (3, 3, 3, 2, 2, 2), "D": (4, 3, 2, 2, 2, 2), "E": (3, 3, 3, 2, 2, 2)}[name]
    p = tuple(tuple(block) for block in data["p"])
    q = tuple(tuple(block) for block in data["q"])
    assert profile(p) == expected_profile
    assert profile(q) == expected_profile
    assert nonconstant_on(p, q)
    assert nonconstant_on(q, p)
    assert tuple(alignment(p, target) for target in data["pairs"]) == data["wanted"]
    assert tuple(alignment(q, target) for target in data["pairs"]) == data["wanted"]

    inner_letter = "D" if name == "D" else "E"
    for language, bounds in BOUNDS.items():
        numerators = [bounds[f"{inner_letter}:{kind}"][0] for kind in data["wanted"]]
        numerator = prod(numerators)
        denominator = 10 ** (9 * len(numerators))
        assert numerator > denominator
        print(
            name,
            language,
            f"product lower={numerator}/{denominator}",
            f"slack={numerator - denominator}",
        )


def main():
    physical_pair_counts = {"C": 5, "D": 4, "E": 3}
    for language in ("active", "small"):
        print("WORST MATCHINGS", language)
        for inner in ("C", "D", "E"):
            for physical, number_of_pairs in physical_pair_counts.items():
                lower, upper, types = worst_matching(inner, number_of_pairs, language)
                print(
                    " inner", inner,
                    "physical", physical,
                    "types", types,
                    "lower/upper", float(lower), float(upper),
                )
    check("C", PHYSICAL_C)
    check("D", PHYSICAL_D)
    check("E", PHYSICAL_E)


if __name__ == "__main__":
    main()
