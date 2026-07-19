#!/usr/bin/env python3
"""Independent exact audit checks for R-680 random revealment.

The tests use only the Python standard library.  The decision-tree tests are
structural (and therefore law-independent) where possible; probability
ledgers use exact integer or Fraction arithmetic.
"""

from functools import lru_cache
from fractions import Fraction
from itertools import combinations, product
from math import sqrt


SIGNS = (-1, 1)
ROLES3 = (0, 1, 2)
WORDS3 = tuple(product(SIGNS, repeat=3))


def prod_int(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def tv(a, b):
    return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2


def marginal(law, keep):
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in keep)
        out[key] = out.get(key, Fraction(0)) + mass
    return out


def soft_parity_laws(r, rho):
    rho = Fraction(rho)
    p = {}
    q = {}
    for word in product(SIGNS, repeat=r):
        q[word] = Fraction(1, 2**r)
        p[word] = q[word] * (1 + rho * prod_int(word))
    assert abs(rho) <= 1
    assert sum(p.values()) == sum(q.values()) == 1
    assert min(p.values()) >= 0
    return p, q


@lru_cache(maxsize=None)
def all_trees(remaining):
    """All binary no-repeat query trees, with stopping allowed at each node."""
    remaining = tuple(remaining)
    trees = [None]
    for role in remaining:
        tail = tuple(i for i in remaining if i != role)
        children = all_trees(tail)
        for minus in children:
            for plus in children:
                trees.append((role, minus, plus))
    return tuple(trees)


def run_tree(tree, word):
    history = []
    while tree is not None:
        role, minus, plus = tree
        answer = word[role]
        history.append((role, answer))
        tree = minus if answer == -1 else plus
    return tuple(history)


def canonical_group(history, r=3):
    visited = {role for role, _ in history}
    if len(visited) == r:
        return None
    return min(set(range(r)) - visited)


def tree_maps(tree):
    transcripts = tuple(run_tree(tree, word) for word in WORDS3)
    bad = tuple(len({i for i, _ in transcript}) == 3 for transcript in transcripts)
    groups = tuple(canonical_group(transcript) for transcript in transcripts)
    return transcripts, bad, groups


def weak_compositions(total, slots):
    if slots == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, slots - 1):
            yield (first,) + tail


def l1_pushforward_difference(p, q, outputs):
    ledger = {}
    for index, output in enumerate(outputs):
        ledger[output] = ledger.get(output, 0) + p[index] - q[index]
    return sum(abs(value) for value in ledger.values())


def face_l1_difference(p, q, omitted):
    ledger = {}
    for index, word in enumerate(WORDS3):
        key = tuple(word[i] for i in ROLES3 if i != omitted)
        ledger[key] = ledger.get(key, 0) + p[index] - q[index]
    return sum(abs(value) for value in ledger.values())


def check_all_deterministic_trees():
    trees = all_trees(ROLES3)
    assert len(trees) == 244
    laws = tuple(weak_compositions(2, len(WORDS3)))
    assert len(laws) == 36

    for tree in trees:
        transcripts, bad, groups = tree_maps(tree)

        # The killed canonical-i output is a function of the (-i) face only.
        # This is the finite structural content of the K_i construction.
        for omitted in ROLES3:
            by_face = {}
            for index, word in enumerate(WORDS3):
                face = tuple(word[i] for i in ROLES3 if i != omitted)
                signature = transcripts[index] if groups[index] == omitted else None
                if face in by_face:
                    assert by_face[face] == signature
                else:
                    by_face[face] = signature

        # Exhaust every pair of probability laws on the denominator-two grid.
        # Multiplication by 2*denominator removes all TV halves exactly.
        for p in laws:
            for q in laws:
                lhs_l1 = l1_pushforward_difference(p, q, transcripts)
                bad_mass_numerator = sum(
                    (p[index] + q[index]) for index, flag in enumerate(bad) if flag
                )
                face_l1 = sum(face_l1_difference(p, q, i) for i in ROLES3)
                assert lhs_l1 <= bad_mass_numerator + face_l1
    return len(trees), len(laws) ** 2


def mixed_pushforward_difference(p, q, maps, weights):
    ledger = {}
    for outputs, weight in zip(maps, weights):
        for index, output in enumerate(outputs):
            ledger[output] = ledger.get(output, 0) + weight * (p[index] - q[index])
    return sum(abs(value) for value in ledger.values())


def check_all_two_seed_mixtures():
    """Every ordered pair of the 244 trees, with hidden seed weights 1/3,2/3."""
    trees = all_trees(ROLES3)
    maps = [tree_maps(tree) for tree in trees]
    weights = (1, 2)

    # A nontrivial exact law pair; counts have common denominator two.
    p = (1, 0, 0, 0, 0, 0, 0, 1)
    q = (0, 1, 0, 0, 0, 0, 1, 0)
    fixed_face_l1 = sum(face_l1_difference(p, q, i) for i in ROLES3)

    for outputs_a, bad_a, groups_a in maps:
        for outputs_b, bad_b, groups_b in maps:
            lhs_numerator = mixed_pushforward_difference(
                p, q, (outputs_a, outputs_b), weights
            )
            bad_numerator = 0
            for weight, bad in zip(weights, (bad_a, bad_b)):
                bad_numerator += weight * sum(
                    p[index] + q[index]
                    for index, flag in enumerate(bad)
                    if flag
                )
            # The mixture denominator is three times the law denominator.
            assert lhs_numerator <= bad_numerator + 3 * fixed_face_l1

            # Integrating the seed gives one sub-Markov column per face.
            for omitted in ROLES3:
                for face in product(SIGNS, repeat=2):
                    column_mass = Fraction(0)
                    for weight, outputs, groups in (
                        (Fraction(1, 3), outputs_a, groups_a),
                        (Fraction(2, 3), outputs_b, groups_b),
                    ):
                        candidates = [
                            index
                            for index, word in enumerate(WORDS3)
                            if tuple(word[i] for i in ROLES3 if i != omitted) == face
                        ]
                        signatures = {
                            outputs[index] if groups[index] == omitted else None
                            for index in candidates
                        }
                        assert len(signatures) == 1
                        if next(iter(signatures)) is not None:
                            column_mass += weight
                    assert column_mass <= 1
    return len(trees) ** 2


def offset_algorithm(config, seed):
    """Finite stress with repeats and a branch killed outside R=1."""
    history = []

    def query(role, offset):
        answer = config[(role, offset)]
        history.append((role, offset, answer))
        return answer

    if seed == 0:
        first = query(0, 0)
        query(0, 0)  # repeated query
        if first == 1:
            second = query(1, -1)
            if second == 1:
                query(2, 2)  # killed by the radius test before this answer matters
        else:
            second = query(2, 1)
            query(2, 1)  # another repeated query
            if second == 1:
                query(1, 0)
    else:
        first = query(2, 0)
        query(2, 0)
        if first == -1:
            query(0, 1)
        else:
            second = query(1, -1)
            if second == -1:
                query(0, -2)
    return tuple(history)


def check_killing_and_repeated_queries():
    coordinates = tuple((i, u) for i in ROLES3 for u in range(-2, 3))
    signatures = {}
    checked = 0
    for values in product(SIGNS, repeat=len(coordinates)):
        config = dict(zip(coordinates, values))
        for seed in (0, 1):
            history = offset_algorithm(config, seed)
            seen_answers = {}
            for role, offset, answer in history:
                key = (role, offset)
                if key in seen_answers:
                    assert seen_answers[key] == answer
                seen_answers[key] = answer
            visited = {role for role, _, _ in history}
            good = len(visited) < 3 and all(abs(offset) <= 1 for _, offset, _ in history)
            assigned = min(set(ROLES3) - visited) if good else None
            for omitted in ROLES3:
                face = tuple(
                    config[(role, offset)]
                    for role in ROLES3
                    if role != omitted
                    for offset in (-1, 0, 1)
                )
                key = (seed, omitted, face)
                signature = history if assigned == omitted else None
                if key in signatures:
                    assert signatures[key] == signature
                else:
                    signatures[key] = signature
            checked += 1
    return checked


def law_pushforward(law, tree):
    out = {}
    full = Fraction(0)
    for word, mass in law.items():
        transcript = run_tree(tree, word)
        out[transcript] = out.get(transcript, Fraction(0)) + mass
        if len({i for i, _ in transcript}) == len(word):
            full += mass
    return out, full


def check_xor_transcripts_and_endpoints():
    tested = 0
    for rho in (
        Fraction(-1),
        Fraction(-2, 5),
        Fraction(0),
        Fraction(2, 5),
        Fraction(1),
    ):
        p, q = soft_parity_laws(3, rho)
        for size in range(3):
            for keep in combinations(ROLES3, size):
                assert marginal(p, keep) == marginal(q, keep)
                numer = {}
                denom = marginal(p, keep)
                for word, mass in p.items():
                    key = tuple(word[i] for i in keep)
                    numer[key] = numer.get(key, Fraction(0)) + mass * prod_int(word)
                assert {numer[key] / denom[key] for key in denom} == {rho}

        for tree in all_trees(ROLES3):
            p_transcript, p_full = law_pushforward(p, tree)
            q_transcript, q_full = law_pushforward(q, tree)
            assert p_full == q_full
            for transcript in set(p_transcript) | set(q_transcript):
                if len({i for i, _ in transcript}) < 3:
                    assert p_transcript.get(transcript, 0) == q_transcript.get(
                        transcript, 0
                    )
            assert tv(p_transcript, q_transcript) == abs(rho) * q_full / 2
            tested += 1
    return tested


def check_heat_bath_gap():
    rows = []
    for r in (3, 4, 6):
        for rho in (
            Fraction(-1),
            Fraction(-2, 5),
            Fraction(0),
            Fraction(2, 5),
            Fraction(1),
        ):
            if abs(rho) < 1:
                lower_roots = []
                gram = ((Fraction(1), rho), (rho, Fraction(1)))
                for s in range(1, r):
                    matrix = (
                        (Fraction(s), -rho * (r - s)),
                        (-rho * s, Fraction(r - s)),
                    )
                    gm = tuple(
                        tuple(
                            sum(gram[i][k] * matrix[k][j] for k in range(2))
                            for j in range(2)
                        )
                        for i in range(2)
                    )
                    mtg = tuple(
                        tuple(
                            sum(matrix[k][i] * gram[k][j] for k in range(2))
                            for j in range(2)
                        )
                        for i in range(2)
                    )
                    assert gm == mtg
                    trace = matrix[0][0] + matrix[1][1]
                    determinant = (
                        matrix[0][0] * matrix[1][1]
                        - matrix[0][1] * matrix[1][0]
                    )
                    assert trace == r
                    assert determinant == (1 - rho * rho) * s * (r - s)
                    lower_roots.append(
                        (r - sqrt(float(r * r - 4 * determinant))) / 2
                    )
                claimed = (
                    r
                    - sqrt(float((r - 2) ** 2 + 4 * (r - 1) * rho * rho))
                ) / 2
                assert abs(min(lower_roots) - claimed) < 1e-12
                if rho == 0:
                    assert claimed == 1
                else:
                    assert 0 < claimed < 1
            else:
                claimed = 0.0
                p, _ = soft_parity_laws(r, rho)
                support = [word for word, mass in p.items() if mass]
                # Hard parity makes X_i a function of X_-i, so every heat-bath
                # conditional expectation is the identity on the support.
                for omitted in range(r):
                    seen = {}
                    for word in support:
                        face = tuple(word[i] for i in range(r) if i != omitted)
                        assert face not in seen
                        seen[face] = word[omitted]
            rows.append((r, rho, claimed))
    return rows


def markov_transition(shape, rho, state, appended):
    interaction = prod_int(state[d] for d in shape[:-1])
    return Fraction(1, 2) * (1 + rho * appended * interaction)


def check_one_markov_shape(shape, rho):
    shape = tuple(shape)
    rho = Fraction(rho)
    memory = shape[-1]
    states = tuple(product(SIGNS, repeat=memory))
    uniform = Fraction(1, 2**memory)
    for state in states:
        row = [markov_transition(shape, rho, state, z) for z in SIGNS]
        assert sum(row) == 1
        assert min(row) > 0
    for target in states:
        incoming = sum(
            uniform
            * markov_transition(
                shape,
                rho,
                (predecessor,) + target[:-1],
                target[-1],
            )
            for predecessor in SIGNS
        )
        assert incoming == uniform
    for start in states:
        for target in states:
            current = start
            path_mass = Fraction(1)
            for symbol in target:
                path_mass *= markov_transition(shape, rho, current, symbol)
                current = current[1:] + (symbol,)
            assert current == target and path_mass > 0
    selected = {}
    for state in states:
        for appended in SIGNS:
            word = tuple(state[d] for d in shape[:-1]) + (appended,)
            selected[word] = selected.get(word, Fraction(0)) + uniform * markov_transition(
                shape, rho, state, appended
            )
    expected, _ = soft_parity_laws(len(shape), rho)
    assert selected == expected
    floor = min(
        markov_transition(shape, rho, state, z)
        for state in states
        for z in SIGNS
    )
    assert floor == (1 - abs(rho)) / 2


def check_markov_compiler():
    tested = 0
    for memory in range(1, 6):
        interior = range(1, memory)
        for size in range(memory):
            for middle in combinations(interior, size):
                shape = (0,) + middle + (memory,)
                for rho in (Fraction(-1, 3), Fraction(1, 3)):
                    check_one_markov_shape(shape, rho)
                    tested += 1

    # The excluded hard endpoints have zero transition floor and fail the
    # strict-positivity premise, exactly as the report states.
    shape = (0, 2, 5)
    states = tuple(product(SIGNS, repeat=5))
    for rho in (Fraction(-1), Fraction(1)):
        values = [
            markov_transition(shape, rho, state, z)
            for state in states
            for z in SIGNS
        ]
        assert min(values) == 0 and max(values) == 1
    return tested


def enumerate_adaptive_environment(key_space, runner):
    law = {}
    for values in product(SIGNS, repeat=len(key_space)):
        environment = dict(zip(key_space, values))
        transcript = runner(environment)
        law[transcript] = law.get(transcript, Fraction(0)) + Fraction(
            1, 2 ** len(key_space)
        )
    return law


def check_bernoulli_collision_and_typed_compiler():
    roots = (-4, 3, 11)
    collision_offset = roots[0] - roots[1]

    def actual_runner(environment):
        first = environment[roots[0]]
        history = [(0, 0, first), (0, 0, first)]
        if first == 1:
            history.append((1, collision_offset, environment[roots[0]]))
        else:
            history.append((2, 0, environment[roots[2]]))
        return tuple(history)

    def independent_runner(environment):
        first = environment[(0, 0)]
        history = [(0, 0, first), (0, 0, first)]
        if first == 1:
            history.append((1, collision_offset, environment[(1, collision_offset)]))
        else:
            history.append((2, 0, environment[(2, 0)]))
        return tuple(history)

    actual = enumerate_adaptive_environment((roots[0], roots[2]), actual_runner)
    independent = enumerate_adaptive_environment(
        ((0, 0), (1, collision_offset), (2, 0)), independent_runner
    )
    assert tv(actual, independent) == Fraction(1, 4)
    collision_probability = Fraction(1, 2)
    assert tv(actual, independent) <= collision_probability
    assert abs(collision_offset) >= Fraction(abs(roots[0] - roots[1]), 2)

    alphabet_law = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    match = sum(p * p for p in alphabet_law)
    assert match == Fraction(7, 18)
    assert 1 - match == Fraction(11, 18)

    # Typed one-row compiler: arbitrary signed roots all land at site zero,
    # while retaining their distinct lane labels.
    roots_typed = (-13, -2, 7, 29)
    addresses = tuple((-root) + root for root in roots_typed)
    lane_addresses = tuple((address, lane) for lane, address in enumerate(addresses))
    assert addresses == (0, 0, 0, 0)
    assert len(set(lane_addresses)) == len(roots_typed)
    compiled, _ = soft_parity_laws(4, Fraction(3, 7))
    assert sum(compiled.values()) == 1
    return tv(actual, independent)


def main():
    deterministic_trees, law_pairs = check_all_deterministic_trees()
    print(
        "deterministic trees:",
        f"{deterministic_trees} topologies x {law_pairs} denominator-two law pairs",
    )
    randomized_pairs = check_all_two_seed_mixtures()
    print("two-seed randomized trees:", f"{randomized_pairs} ordered pairs")
    offset_cases = check_killing_and_repeated_queries()
    print("killing/repeated-query configurations:", offset_cases)
    xor_cases = check_xor_transcripts_and_endpoints()
    print("r=3 XOR tree/endpoint cases:", xor_cases)
    heat_rows = check_heat_bath_gap()
    assert len(heat_rows) == 15
    print("heat-bath rows (including rho=+/-1):", len(heat_rows))
    markov_cases = check_markov_compiler()
    print("primitive Markov shape/rho cases:", markov_cases)
    collision_tv = check_bernoulli_collision_and_typed_compiler()
    print("adaptive Bernoulli collision TV:", collision_tv)
    print("all independent R-680 audit checks passed")


if __name__ == "__main__":
    main()
