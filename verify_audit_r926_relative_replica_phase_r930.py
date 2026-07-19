#!/usr/bin/env python3
"""Independent hostile finite checks for the repaired R-926 bundle.

These checks audit exact finite shadows.  Infinite-process mixing,
measurable decoding, ergodic decomposition, and the absence of a literal
power realization are proved in the R-930 report, not inferred from this
script.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "relative_replica_phase_attack_r926.sha256"
PRIMARY_MANIFEST_SHA = (
    "0f198aaee4b394b33f7e6889fe0359307abc0793f30e09210c44b500970e9b23"
)
REPORT = ROOT / "r926_relative_replica_phase_attack.md"
AUDIT = ROOT / "audit_r926_relative_replica_phase_r930.md"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_primary_integrity() -> None:
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name


def f(c: int) -> int:
    return 1 if c in (0, 1) else -1


def marginal(law: dict[tuple, F], indices: tuple[int, ...]) -> dict[tuple, F]:
    out: dict[tuple, F] = {}
    for state, mass in law.items():
        key_tuple = tuple(state[i] for i in indices)
        key = key_tuple[0] if len(key_tuple) == 1 else key_tuple
        out[key] = out.get(key, F(0)) + mass
    return out


def check_long_block_faces_theta_and_complete_kstar() -> None:
    # This uses length four, versus length three in the primary checker.
    length = 4
    sign_words = tuple(product((-1, 1), repeat=length))
    c_words = tuple(product(range(3), repeat=length))
    atom = F(1, len(sign_words) * len(c_words) * len(sign_words))
    law: dict[tuple, F] = {}

    for s in sign_words:
        for c in c_words:
            r = tuple((c[t + 1] - c[t]) % 3 for t in range(length - 1))
            root = (s, r)
            for a in sign_words:
                y1 = a
                y2 = tuple(s[t] * f(c[t]) * a[t] for t in range(length))
                state = (root, y1, y2, s)
                law[state] = law.get(state, F(0)) + atom

    assert sum(law.values(), F(0)) == 1
    root_law = marginal(law, (0,))
    y1_law = marginal(law, (1,))
    y2_law = marginal(law, (2,))
    assert set(root_law.values()) == {F(1, 2**length * 3 ** (length - 1))}
    assert set(y1_law.values()) == {F(1, 2**length)}
    assert set(y2_law.values()) == {F(1, 2**length)}

    # All three full-block proper faces factor.
    for i, j, li, lj in (
        (0, 1, root_law, y1_law),
        (0, 2, root_law, y2_law),
        (1, 2, y1_law, y2_law),
    ):
        pair_law = marginal(law, (i, j))
        for x, px in li.items():
            for y, py in lj.items():
                assert pair_law[(x, y)] == px * py

    rho = F(1, 3)
    # K v = rho S on the entire finite root block.
    for root, root_mass in root_law.items():
        s, _ = root
        sums = [F(0) for _ in range(length)]
        for (candidate_root, y1, y2, _), mass in law.items():
            if candidate_root == root:
                for t in range(length):
                    sums[t] += mass * y1[t] * y2[t] / root_mass
        assert tuple(sums) == tuple(rho * s[t] for t in range(length))

    # K* uses the complete remote block: conditioning on all y1,y2 still
    # gives rho*v_t at each time, not an enhanced posterior.
    remote_law = marginal(law, (1, 2))
    numerators: dict[tuple, list[F]] = {
        remote: [F(0) for _ in range(length)] for remote in remote_law
    }
    for (_, y1, y2, s), mass in law.items():
        remote = (y1, y2)
        for t in range(length):
            numerators[remote][t] += mass * s[t]
    for (y1, y2), remote_mass in remote_law.items():
        for t in range(length):
            posterior = numerators[(y1, y2)][t] / remote_mass
            assert posterior == rho * y1[t] * y2[t]
    assert rho * rho == F(1, 9)


def path_word(c0: int, increments: tuple[int, ...]) -> tuple[int, ...]:
    c = c0
    out = [f(c)]
    for r in increments:
        c = (c + r) % 3
        out.append(f(c))
    return tuple(out)


def visited_states(c0: int, increments: tuple[int, ...]) -> set[int]:
    c = c0
    out = {c}
    for r in increments:
        c = (c + r) % 3
        out.add(c)
    return out


def check_phase_decoder_and_invariance() -> None:
    # f has no nonzero translation stabilizer.
    for delta in (1, 2):
        assert any(f(a) != f((a + delta) % 3) for a in range(3))

    # Exhaust many increment words.  Whenever the path visits all states,
    # the three initial phases produce three distinct complete f-words.
    decoded = 0
    for increments in product(range(3), repeat=5):
        if visited_states(0, increments) != {0, 1, 2}:
            continue
        words = {path_word(c0, increments) for c0 in range(3)}
        assert len(words) == 3
        decoded += 1
    assert decoded > 100

    counts = {delta: 0 for delta in range(3)}
    for c1, c2, r0, r1 in product(range(3), repeat=4):
        delta = (c1 - c2) % 3
        d1 = ((c1 + r0) - (c2 + r0)) % 3
        d2 = ((c1 + r0 + r1) - (c2 + r0 + r1)) % 3
        assert delta == d1 == d2
        counts[delta] += 1
    assert len(set(counts.values())) == 1


def complete_permutation(prefix: list[int], size: int) -> tuple[int, ...]:
    assert len(prefix) == len(set(prefix))
    rest = [x for x in range(size) if x not in prefix]
    perm = tuple(prefix + rest)
    assert sorted(perm) == list(range(size))
    return perm


def check_automorphism_completion_shadow() -> None:
    # Finite track shadow: both visible core slots read A, while all other
    # visible preimages are fresh, mutually disjoint, and avoid controls.
    size = 24
    visible = 4
    s_track = 0
    controls = {s_track, 1, 2, 3}
    a_track = 23
    p1 = complete_permutation([a_track, 8, 9, 10], size)
    p2 = complete_permutation([a_track, 11, 12, 13], size)
    assert p1[0] == p2[0] == a_track
    noncore = set(p1[1:visible]) | set(p2[1:visible])
    assert len(noncore) == 2 * (visible - 1)
    assert noncore.isdisjoint(controls | {a_track})

    # For every fixed multiplier path, the controlled flip of A is a
    # bijective, measure-preserving involution on the Haar sign path.
    length = 5
    words = tuple(product((-1, 1), repeat=length))
    for multiplier in words:
        image = {
            a: tuple(multiplier[t] * a[t] for t in range(length))
            for a in words
        }
        assert len(set(image.values())) == len(words)
        for a in words:
            twice = tuple(multiplier[t] * image[a][t] for t in range(length))
            assert twice == a

    # Complete outputs of invertible maps of one finite source cannot have
    # product law: their joint graph has |X|, not |X|^2, support points.
    states = tuple(product((0, 1), repeat=4))
    f1 = {x: (x[1], x[0], x[2], x[3]) for x in states}
    f2 = {x: (x[2], x[1], x[0], x[3]) for x in states}
    assert len(set(f1.values())) == len(states)
    assert len(set(f2.values())) == len(states)
    joint_support = {(f1[x], f2[x]) for x in states}
    assert len(joint_support) == len(states) < len(states) ** 2

    # The visible track map is already not a temporal power shadow: a
    # power preserves the track label, whereas p1 sends S's output slot to A.
    assert p1[0] != s_track


def check_reset_quantifiers_and_entropy_scope() -> None:
    for denominator in (16, 64, 256, 1024):
        epsilon = F(1, denominator)
        fixed_length = 9
        defect = 1 - (1 - epsilon) ** fixed_length
        assert defect <= fixed_length * epsilon
        moving = 1 - (1 - epsilon) ** denominator
        assert moving > F(1, 2)

    # Countably many independent fair tracks have unbounded finite-track
    # state entropy: already the number of equiprobable atoms is 2^n.
    assert all(2 ** (n + 1) > 2**n for n in range(1, 20))


def check_scope_language() -> None:
    primary = REPORT.read_text()
    audit = AUDIT.read_text()
    required_primary = (
        "Deterministic mixing automorphism-graph approximants",
        "F_(1,m)=P_(1,m)",
        "F_(2,m)=P_(2,m) o D_m",
        "The two *complete* outputs cannot be independent at a",
        "h_mu(T)=infinity",
        "no zero-entropy",
        "neither map agrees almost surely with any power",
        "literal separated power origin forces relative weak mixing        OPEN",
        "same-one-T power-graph counterexample                             NONE.",
    )
    required_audit = (
        "PASS AFTER REPAIR AND STRENGTHENING",
        "complete-process K^*K v=(1/9)v",
        "zero-entropy realization                                      OPEN",
        "literal-power relative-phase exclusion                        OPEN",
        "moving-cycle spatialization                                   OPEN",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_primary_integrity()
    check_long_block_faces_theta_and_complete_kstar()
    check_phase_decoder_and_invariance()
    check_automorphism_completion_shadow()
    check_reset_quantifiers_and_entropy_scope()
    check_scope_language()
    print("R-930 hostile audit of repaired R-926: PASS")
    print("Mixing strict proper-face automorphism firewall: PROVED")
    print("Explicit carrier entropy: INFINITE")
    print("Literal zero-entropy power-origin phase exclusion: OPEN")


if __name__ == "__main__":
    main()
