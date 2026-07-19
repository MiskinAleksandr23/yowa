#!/usr/bin/env python3
"""Independent finite checks for the R-881 theorem-wide route audit.

The computations below audit algebra, arity typing, provenance and scope.
They do not prove any of the open same-T graph-origin gates.
"""

from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r881_current_direct_scalar_route_dependency_audit.md"

PINNED = {
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "scalar_return_decoherence_direct_attack_audited_r870.sha256":
        "fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b",
    "arbitrary_arity_direct_scalar_return_reduction_audited_r871.sha256":
        "eea891b338b235b443504835fb42daca4b5bf500c1f2f611e7088e1b74bfaa94",
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "r850_theorem_wide_dependency_audit.md":
        "171c3373c9ffde7962d5b5de85cd0979b08bc8afa335f086062427bb4fd34a52",
    "r865_direct_triple_scalar_return_reduction.md":
        "25d6bea0a6f6cea79727ae97401b1f135c66033c03c93315275fde84fb08bfac",
    "r870_scalar_return_decoherence_direct_attack.md":
        "414acb7490684d886955f6c4e9cc52f6c8a0a919dc3bc7f08c1832639a7fd261",
    "r871_arbitrary_arity_direct_scalar_return_reduction.md":
        "bb604bcb749e3786cef81bb54552dd29d85e6d5921a156388d1029136a740d5d",
    "r875_arbitrary_arity_strict_gate_direct_attack.md":
        "834a3d457572f0cfe6dcd17942bd082b7185d62423cc89cdbade793e1733a47b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        name = name.strip()
        actual = digest(ROOT / name)
        assert actual == expected, (path.name, name, actual, expected)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)
    for name in PINNED:
        if name.endswith(".sha256"):
            check_manifest(ROOT / name)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def marginal(law, indices):
    out = {}
    for point, mass in law.items():
        key = tuple(point[i] for i in indices)
        out[key] = out.get(key, Q(0)) + mass
    return out


def one_row_parity_law(s: int, rho: Q):
    law = {}
    for point in product((-1, 1), repeat=s + 1):
        x, ys = point[0], point[1:]
        law[point] = Q(1, 2 ** (s + 1)) * (
            1 + rho * x * sign_product(ys)
        )
    assert sum(law.values(), Q(0)) == 1
    assert min(law.values()) > 0
    return law


def check_proper_faces_and_full_top() -> None:
    rho = Q(5, 13)
    for s in range(2, 6):
        law = one_row_parity_law(s, rho)
        variables = range(s + 1)

        # Every proper marginal is the fair product law.
        for size in range(s + 1):
            for face in combinations(variables, size):
                got = marginal(law, face)
                assert len(got) == 2**size
                assert set(got.values()) == {Q(1, 2**size)}

        # Proper remote-face channels preserve 1 and kill centered Walsh
        # characters; the full top responds by rho*x.
        for x in (-1, 1):
            fiber_mass = sum(m for p, m in law.items() if p[0] == x)
            assert fiber_mass == Q(1, 2)
            for size in range(s):
                for face0 in combinations(range(s), size):
                    response = Q(0)
                    constant = Q(0)
                    for point, mass in law.items():
                        if point[0] != x:
                            continue
                        ys = point[1:]
                        constant += mass / fiber_mass
                        if face0:
                            response += mass / fiber_mass * sign_product(
                                ys[a] for a in face0
                            )
                    assert constant == 1
                    if face0:
                        assert response == 0
            full = sum(
                mass / fiber_mass * sign_product(point[1:])
                for point, mass in law.items() if point[0] == x
            )
            assert full == rho * x


def biased_sign_mass(value: int, rho: Q) -> Q:
    return (1 + rho * value) / 2


def multirow_law(s: int, rows: int, rho: Q):
    """Coordinates are X followed by each complete remote row."""
    out = {}
    mask_count = rows * (s - 1)
    for x in (-1, 1):
        for bs in product((-1, 1), repeat=rows):
            p_b = Q(1)
            for b in bs:
                p_b *= biased_sign_mass(b, rho)
            for masks in product((-1, 1), repeat=mask_count):
                point = [x]
                cursor = 0
                for row in range(rows):
                    aa = masks[cursor:cursor + s - 1]
                    cursor += s - 1
                    point.extend(aa)
                    point.append(x * bs[row] * sign_product(aa))
                mass = Q(1, 2 ** (1 + mask_count)) * p_b
                key = tuple(point)
                out[key] = out.get(key, Q(0)) + mass
    assert sum(out.values(), Q(0)) == 1
    return out


def moment(law, indices) -> Q:
    return sum(
        mass * sign_product(point[i] for i in indices)
        for point, mass in law.items()
    )


def cumulant_factory(law):
    @lru_cache(None)
    def kappa(indices: tuple[int, ...]) -> Q:
        if not indices:
            return Q(0)
        total = moment(law, indices)
        first = indices[0]
        rest = indices[1:]
        # moment(S)=sum_{A contains first} kappa(A) moment(S\A).
        for size in range(len(rest)):
            for chosen in combinations(rest, size):
                block = (first,) + chosen
                complement = tuple(i for i in rest if i not in chosen)
                total -= kappa(tuple(sorted(block))) * (
                    moment(law, complement) if complement else Q(1)
                )
        return total
    return kappa


def row_indices(s: int, row: int) -> tuple[int, ...]:
    start = 1 + row * s
    return tuple(range(start, start + s))


def check_multirow_cumulant_and_schur() -> None:
    rho = Q(3, 8)
    theta = rho * rho
    for s in (2, 3):
        law = multirow_law(s, 3, rho)
        total_variables = 1 + 3 * s

        # Global lower-order marginal table.
        for size in range(s + 1):
            for face in combinations(range(total_variables), size):
                got = marginal(law, face)
                assert len(got) == 2**size
                assert set(got.values()) == {Q(1, 2**size)}

        rows = [row_indices(s, j) for j in range(3)]
        for row in rows:
            assert moment(law, row + row) == 1
        crossed = {}
        for i, k in combinations(range(3), 2):
            crossed[i, k] = moment(law, rows[i] + rows[k])
            assert crossed[i, k] == theta
        residual = crossed[0, 2] - crossed[0, 1] * crossed[1, 2]
        assert residual == theta * (1 - theta) > 0

        # The crossed full moment is the pure 2s-cumulant.  Every proper
        # partition contribution vanishes because a <=s block is product.
        kappa = cumulant_factory(law)
        two_rows = tuple(sorted(rows[0] + rows[1]))
        assert kappa(two_rows) == moment(law, two_rows) == theta


def check_strict_gram_algebra() -> None:
    theta = Q(16, 49)
    for n in range(2, 10):
        # Exact determinant and eigenvalue shadows for
        # (1-theta)I+theta*11^*.
        determinant = (1 - theta) ** (n - 1) * (1 + (n - 1) * theta)
        assert determinant > 0
        captured = n * theta * theta / (1 + (n - 1) * theta)
        residual = 1 - captured
        assert residual > 0
    schur = theta - theta * theta
    assert schur == theta * (1 - theta) > 0


def check_modulus_rigidity_shadow() -> None:
    # Finite two-point shadow of: if every product omitting one factor is
    # constant and positive, every factor is constant.
    candidates = tuple(product((Q(1), Q(2)), repeat=2))
    for s in range(2, 6):
        for functions in product(candidates, repeat=s):
            hypotheses = True
            for omitted in range(s):
                values = set()
                for xs in product((0, 1), repeat=s):
                    values.add(sign_product(
                        functions[a][xs[a]] for a in range(s)
                        if a != omitted
                    ))
                hypotheses &= len(values) == 1
            if hypotheses:
                assert all(f[0] == f[1] for f in functions)


def distribution(samples):
    out = {}
    mass = Q(1, len(samples))
    for sample in samples:
        out[sample] = out.get(sample, Q(0)) + mass
    return out


def pair_independent(samples, modulus: int) -> bool:
    joint = distribution(samples)
    left = {}
    right = {}
    for (a, b), mass in joint.items():
        left[a] = left.get(a, Q(0)) + mass
        right[b] = right.get(b, Q(0)) + mass
    return all(
        joint.get((a, b), Q(0)) == left.get(a, Q(0)) * right.get(b, Q(0))
        for a in range(modulus) for b in range(modulus)
    )


def stabilizer(law, modulus: int):
    return {
        shift for shift in range(modulus)
        if {(x + shift) % modulus: mass for x, mass in law.items()} == law
    }


def check_common_haar_stabilizer_shadow() -> None:
    modulus = 35
    subgroup = {0, 7, 14, 21, 28}
    for s in range(2, 6):
        offsets = tuple((3 * i * i + 2 * i + 1) % modulus for i in range(s))
        cosets = [tuple(sorted((offset + h) % modulus for h in subgroup))
                  for offset in offsets]
        samples = []
        for aa in product(*cosets):
            c = sum(aa) % modulus
            samples.append(aa + (c,))
        c_law = distribution([sample[-1] for sample in samples])
        assert stabilizer(c_law, modulus) == subgroup
        for i in range(s):
            triples = [
                (sample[i],
                 sum(sample[a] for a in range(s) if a != i) % modulus,
                 sample[-1])
                for sample in samples
            ]
            assert pair_independent([(a, b) for a, b, _ in triples], modulus)
            assert pair_independent([(a, c) for a, _, c in triples], modulus)
            assert pair_independent([(b, c) for _, b, c in triples], modulus)
            assert stabilizer(
                distribution([c for _, _, c in triples]), modulus
            ) == subgroup


def check_scope_and_dependency_wording() -> None:
    text = REPORT.read_text()
    required = (
        "C1` compiler/exhaustiveness | **BYPASSED**",
        "C2` one response-minimal fixed payload | **BYPASSED**",
        "C3` response-minimal saturation / strict-channel elimination | **REPLACED, OPEN**",
        "C4` abstract attainment to one finite graph decoder | **BYPASSED**",
        "C5` arbitrary-arity terminal and induction closure | **REPLACED, OPEN**",
        "theta=1 at every finite arity;                                  CLOSED",
        "strict two-packet gate G_2 / triple mixing;                      OPEN",
        "strict s-packet gates G_s for every s>=3;                        OPEN",
        "threefold mixing from current proved inputs;                    OPEN",
        "universal multiple mixing from current proved inputs;           OPEN",
        "same-one-T zero-entropy graph counterexample;                    NONE",
        "sufficient local lemma",
        "potentially stronger",
        "Proper-face conditional channel is expectation onto",
    )
    # The last phrase occurs with lower-case initial in the report.
    for phrase in required[:-1]:
        assert phrase in text, phrase
    assert "proper-face conditional channel is expectation onto" in text.lower()
    forbidden = (
        "threefold mixing from current proved inputs;                    PROVED",
        "universal multiple mixing from current proved inputs;           PROVED",
        "C5` arbitrary-arity terminal and induction closure | **BYPASSED**",
        "G_2 implies G_s",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_proper_faces_and_full_top()
    check_multirow_cumulant_and_schur()
    check_strict_gram_algebra()
    check_modulus_rigidity_shadow()
    check_common_haar_stabilizer_shadow()
    check_scope_and_dependency_wording()
    print("R-881 independent dependency audit checks: PASS")


if __name__ == "__main__":
    main()
