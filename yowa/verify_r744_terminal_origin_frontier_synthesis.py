#!/usr/bin/env python3
"""Dependency, arithmetic, and logic checks for R-744's terminal synthesis."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

# Pin every primary and hostile-audit manifest used by the synthesis.
MANIFESTS = {
    "diagonal_independent_noise_interpolation_r737.sha256":
        "784f924b5b9abcb879781910ce51419538263f35572641e348c82594a24b0b12",
    "audit_r737_diagonal_independent_noise_interpolation.sha256":
        "24af49bb936567375adc7750daa3b71eb71416556ea696ded9ba03a92f182348",
    "set_partition_address_ladder_r738.sha256":
        "46095a74296848e2924ed61f23ad3162d62c84f749d8d52242346b426056d7c7",
    "audit_r738_set_partition_address_ladder.sha256":
        "f786717f90d8a921e34e23bd9f31f89755c075cc9e8af080b7fe00dda1b4f6d2",
    "digit_wreath_split_commutant_r739.sha256":
        "89c040e006e9b8e7416084163ffa886bd7da8b6efa370c529dc569527f74b785",
    "audit_r739_digit_wreath_split_commutant.sha256":
        "12ca2e12dc1f82a712d7994875f9d8e17df76a8275716a8c45796b8b9819908c",
    "licensed_rolewise_address_symmetry_r740.sha256":
        "4fdf3ed5067bfcb2410e31b1f82e4338b50ecd6d694c609906ef0dc00c4cdfd6",
    "audit_r740_licensed_rolewise_address_symmetry.sha256":
        "3d61fb1e67f0b64ba5ca23416e0d28c5d479f87076f1692fefe65b36bf0882e7",
    "fixed_base_spectral_riesz_attack_r741.sha256":
        "14c92dc5ef244976cdff1dea0ad3caf59cf0c61cdd9cc72f110a06e98bcf32ba",
    "audit_r741_fixed_base_spectral_riesz_attack.sha256":
        "7bdfe01bac5514d6747badadd82bc2006cee9c88a1fe06dd86af6e33e0a52963",
    "word_gap_additive_energy_r742.sha256":
        "9638765f765f20d3538acd3ba79781ded0a74d4666a4de837dea541ff3c386e5",
    "audit_r742_word_gap_additive_energy.sha256":
        "d0f1a8c649b5f19782c98cc8c899172ca66893b2328d5e4fb5a45b22f7b57382",
    "nonzero_cochannel_stationary_spectral_stress_r743.sha256":
        "96da85a983f1b7af4346275c713b97d81d1e0e0ab3bd70b7c4b9f420e9f9afa9",
    "audit_r743_nonzero_cochannel_stationary_spectral.sha256":
        "72cf44c18fd5f7b2a3406797a6554586133943ce4d87a2fa1525545ac8ce5b13",
}

CHECKERS = (
    "verify_r737_diagonal_independent_noise_interpolation.py",
    "verify_audit_r737_diagonal_independent_noise_interpolation.py",
    "verify_r738_set_partition_address_ladder.py",
    "verify_audit_r738_set_partition_address_ladder.py",
    "verify_r739_digit_wreath_split_commutant.py",
    "verify_audit_r739_digit_wreath_split_commutant.py",
    "verify_r740_licensed_rolewise_address_symmetry.py",
    "verify_audit_r740_licensed_rolewise_address_symmetry.py",
    "verify_r741_fixed_base_spectral_riesz_attack.py",
    "verify_audit_r741_fixed_base_spectral_riesz_attack.py",
    "verify_r742_word_gap_additive_energy.py",
    "verify_audit_r742_word_gap_additive_energy.py",
    "verify_r743_nonzero_cochannel_stationary_spectral.py",
    "verify_audit_r743_nonzero_cochannel_stationary_spectral.py",
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        target = ROOT / name.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target.name, digest(target), expected)


def dependency_integrity():
    for name, expected in MANIFESTS.items():
        manifest = ROOT / name
        assert manifest.exists(), manifest
        assert digest(manifest) == expected, (name, digest(manifest), expected)
        check_manifest(manifest)

    def run_checker(checker):
        result = subprocess.run(
            ["python3", checker], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
        assert "PASS" in result.stdout or "ACCEPT" in result.stdout, checker
        return checker

    with ThreadPoolExecutor(max_workers=4) as executor:
        assert set(executor.map(run_checker, CHECKERS)) == set(CHECKERS)


def partition_and_split_normalizations():
    for n in (8, 16, 31):
        m = n * (n - 1) // 2
        for t in (3, 4):
            roles = 2 * t
            # One cumulative block split has amplitude M^{-1/2} and energy M^{-1}.
            assert Fraction(1, m) == Fraction(m ** (2 * t), m ** (2 * t + 1))

            # Q(pi)=M^((R-k)/2)S(pi): squared scale changes by M per split.
            squared_scales = {
                k: m ** (roles - k) for k in range(t, roles + 1)
            }
            for k in range(t, roles):
                assert squared_scales[k] == m * squared_scales[k + 1]

            # Exact physical terminal scale, checked after squaring to avoid roots.
            sigma_squared = Fraction(3, 7)
            c_n_squared = Fraction(4 * m, n * n)
            terminal_squared = (
                c_n_squared**roles
                * sigma_squared ** (2 * roles)
                * Fraction(1, m**roles)
            )
            physical_squared = (Fraction(2, n) * sigma_squared) ** (2 * roles)
            assert terminal_squared == physical_squared


def symmetry_loss_constants():
    for m in (15, 120, 496):
        # R-739/R-740: one-slot Haar amplitude squared and compensated norm.
        haar_direction_energy = Fraction(1, m)
        assert m * haar_direction_energy == 1
        compensated_operator_norm_squared = m
        assert compensated_operator_norm_squared > 1

        for t in (3, 4, 7):
            dbar_norm_squared = Fraction(m + t - 1, t * m * m)
            gram_computation = (
                Fraction(t, m) + Fraction(t * (t - 1), m * m)
            ) / (t * t)
            assert dbar_norm_squared == gram_computation
            normalized_start_energy = Fraction(t, m + t - 1)
            assert normalized_start_energy < 1
            assert normalized_start_energy == Fraction(t * t, m) / (
                t + Fraction(t * (t - 1), m)
            )

        # A d-class independently twirled Hamming witness has norm^2=d/M.
        for depth in (2, 3, 5):
            assert sum(Fraction(1, m) for _ in range(depth)) == Fraction(depth, m)


def additive_energy_class():
    for r in range(5, 11):
        digit_factor = r**3 - r**2 + r
        class_ledger = r**2 + (r - 1) * (r**2 - r)
        assert digit_factor == class_ledger
        theta = Fraction(digit_factor, r**3)
        assert theta == 1 - Fraction(1, r) + Fraction(1, r * r)
        assert 0 < theta < 1
        for depth in (1, 2, 5, 12):
            assert Fraction(digit_factor**depth, (r**depth) ** 3) == theta**depth

    # A literal dissociated arithmetic word set: direct gap energy obeys R-742.
    r, base = 5, 23
    for depth in range(1, 4):
        words = tuple(
            sum(digit * base ** (q + 1) for q, digit in enumerate(address))
            for address in product(range(r), repeat=depth)
        )
        assert len(set(words)) == r**depth
        counts = Counter(right - left for left in words for right in words)
        energy = sum(multiplicity * multiplicity for multiplicity in counts.values())
        assert energy <= (r**3 - r**2 + r) ** depth
        newest_gap = base**depth
        assert counts[newest_gap] == (r - 1) * r ** (depth - 1)


def completed_intertwiner_correction():
    # A finite exact model of I V=W I: the embedded vector has precisely the
    # original autocorrelation, rather than a new polynomial multiplier.
    size = 5
    vector = (Fraction(1), Fraction(-2), Fraction(3), Fraction(-1), Fraction(-1))
    assert sum(vector) == 0
    embedded = vector + (Fraction(0),) * size

    def shift_cycle(values, amount, offset, length):
        answer = list(values)
        old = values[offset:offset + length]
        for index in range(length):
            answer[offset + index] = old[(index + amount) % length]
        return tuple(answer)

    def inner(left, right):
        return sum(a * b for a, b in zip(left, right))

    for lag in range(-9, 10):
        base_shift = tuple(vector[(i + lag) % size] for i in range(size))
        completed_shift = shift_cycle(embedded, lag, 0, size)
        completed_shift = shift_cycle(completed_shift, lag, size, size)
        assert inner(base_shift, vector) == inner(completed_shift, embedded)


def hypergraph_partial_order():
    # Only registered conditional arrows are encoded.  Open origin arrows
    # are deliberately absent, so closure cannot manufacture them.
    hyperedges = (
        (frozenset(("OA_flat", "R733_bounds")), "contradiction"),
        (frozenset(("P0", "P1", "R737_compiler")), "contradiction"),
        (frozenset(("R742_matched", "bounded_density")), "collective_decay"),
        (frozenset(("completed_common_Y",)), "fixed_spectrum_sigma_y"),
    )

    def closure(seed):
        known = set(seed)
        changed = True
        while changed:
            changed = False
            for antecedents, conclusion in hyperedges:
                if antecedents <= known and conclusion not in known:
                    known.add(conclusion)
                    changed = True
        return known

    assert closure({"beta"}) == {"beta"}
    assert "contradiction" in closure({"OA_flat", "R733_bounds"})
    assert "contradiction" in closure({"P0", "P1", "R737_compiler"})
    assert "contradiction" not in closure({"P0"})
    assert "P1" not in closure({"P0", "R737_compiler"})
    assert "OA_flat" not in closure({"P0", "P1", "R737_compiler"})
    assert "P0" not in closure({"OA_flat", "R733_bounds"})
    assert "collective_decay" in closure({"R742_matched", "bounded_density"})
    assert "OA_flat" not in closure({"R742_matched", "bounded_density"})
    assert "fixed_spectrum_sigma_y" in closure({"completed_common_Y"})
    assert "nonlinear_H_tail" not in closure({"completed_common_Y"})


def normalized_text(name):
    return " ".join((ROOT / name).read_text(encoding="utf-8").lower().split())


def dependency_scope_markers():
    markers = {
        "audit_r737_diagonal_independent_noise_interpolation.md": (
            "exact **conditional** diagonal-to-independent closure",
            "one finite canonical-flat r-519 pair-local compiler",
            "marked beta -> the three physical hypotheses: open",
        ),
        "audit_r738_set_partition_address_ladder.md": (
            "p0 + p1 + the audited r-737 compiler hypotheses",
            "proper combined frontier is a partial order",
            "p0/p1 comparable to the direct r-730 oa target; not proved",
        ),
        "audit_r739_digit_wreath_split_commutant.md": (
            "full commutant does not select",
            "generic symmetry/positivity/decoupling to the first normalized split",
            "gate p1 remains open",
        ),
        "audit_r740_licensed_rolewise_address_symmetry.md": (
            "g_forced=delta z times c_2",
            "external one-slot haar",
            "p0 and p1 remain open along the pair route",
        ),
        "audit_r741_fixed_base_spectral_riesz_attack.md": (
            "d sigma_(b_[d]y)=d sigma_y",
            "completed y_d=b_[d]y has the same multiplier formula; false",
            "corresponding formula or uniform tail for nonlinear h_(d,k); open",
        ),
        "audit_r742_word_gap_additive_energy.md": (
            "f_d=sqrt(n_d)a_d^*f",
            "<=l(1-1/r+1/r^2)^d",
            "r445 nonlinear response -> matched reverse-polynomial span; open",
        ),
        "audit_r743_nonzero_cochannel_stationary_spectral.md": (
            "are stationary finite-prelimit surrogate vectors",
            "sigma_(b_[d]y)=sigma_y",
            "same conclusion for the completed r-445 nonlinear response; not proved",
            "lambda_alpha is an off-diagonal graph cluster; false",
        ),
    }
    for name, required in markers.items():
        text = normalized_text(name)
        for marker in required:
            assert marker in text, (name, marker)

    r742 = normalized_text("word_gap_additive_energy_r742.md")
    assert "fixed finite family whose matrix of cross-spectral densities is essentially bounded" in r742


def report_scope_markers():
    report = normalized_text("terminal_origin_frontier_synthesis_r744.md")
    required = (
        "two incomparable conditional route families",
        "not an exhaustive list of every registered sufficient certificate",
        "oa-weighted",
        "tight-ci `ob`",
        "p0/p1 are sequential gates only after the protected-pair route has been chosen",
        "sigma_(b_[d]y)=sigma_y",
        "completed common direction already has a uniform rajchman tail",
        "surviving spectral question concerns the nonlinear completed response",
        "oa-flat -> p0 or p1",
        "p0 or p1 -> oa-flat",
        "common/granted symmetry + generic positivity + generic decoupling",
        "g_forced=delta z times c_2",
        "not an off-diagonal graph cluster",
        "fixed finite vector of matched reverse word polynomials",
        "cleanest minimal **direct route-a** input",
        "not asserted to be globally logically weakest",
        "flat squared mass on k exact gap orbits",
        "does **not** construct or identify the finite canonical-flat r-519 pair-local compiler",
        "p0 without p1 stays on a repeated-edge diagonal",
        "spectral control of `h_(d,k)` without physical lower-frame retention would still be insufficient",
        "r743 finite stress -> a claim about completed h_(d,k); no arrow",
        "full multiple-mixing theorem; not proved",
        "bad one-t off-diagonal graph row; not constructed",
        "no proof or counterexample is claimed",
    )
    for marker in required:
        assert marker in report, marker
    forbidden = (
        "stationary proper faces + cf!=0 -> completed-h compactness; false in type",
        "weakest single sufficient direct lemma",
        "weakest surviving genuinely off-diagonal-origin lemmas",
        "noise stability or bounded boolean degree can make the compiler finite",
    )
    for marker in forbidden:
        assert marker not in report, marker


def main():
    dependency_integrity()
    partition_and_split_normalizations()
    symmetry_loss_constants()
    additive_energy_class()
    completed_intertwiner_correction()
    hypergraph_partial_order()
    dependency_scope_markers()
    report_scope_markers()
    print("R-744 terminal origin-frontier synthesis: PASS")
    print("R-737--R-743 primary/audit dependency chain: PASS")
    print("OA versus P0/P1 partial order and normalization: PASS")
    print("R-741 completed-spectrum correction and R-743 firewall: PASS")
    print("R-742 matched bounded-density class: PASS")
    print("status: surviving completed nonlinear origin lemmas remain OPEN")


if __name__ == "__main__":
    main()
