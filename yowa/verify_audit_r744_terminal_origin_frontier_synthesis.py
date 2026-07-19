#!/usr/bin/env python3
"""Independent hostile audit for frozen R-744."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "terminal_origin_frontier_synthesis_r744.md":
        "c787de49c637a7542b9c761b6f58076fee82ffbc613a2092a2a5c54f39bd38f7",
    "verify_r744_terminal_origin_frontier_synthesis.py":
        "7d81b91817354e188c3df34ae9907b58f63138e15fbb32726f6651edfd55590d",
    "terminal_origin_frontier_synthesis_r744.sha256":
        "2d403866f1c8ccef2056feaa084bc8bc500fb204fed1ab37300979fed9520010",
}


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


def frozen_integrity():
    for name, expected in FROZEN.items():
        target = ROOT / name
        assert target.exists(), target
        assert digest(target) == expected, (name, digest(target), expected)
    check_manifest(ROOT / "terminal_origin_frontier_synthesis_r744.sha256")
    result = subprocess.run(
        ["python3", "verify_r744_terminal_origin_frontier_synthesis.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    assert "R-744 terminal origin-frontier synthesis: PASS" in result.stdout
    assert "R-743 firewall: PASS" in result.stdout


def partial_order_has_no_fabricated_origin_arrow():
    hyperedges = (
        (frozenset(("OA_flat", "R733_bounds")), "contradiction"),
        (frozenset(("P0", "P1", "R737_compiler")), "contradiction"),
        (frozenset(("OA_weighted_certificate",)), "contradiction"),
        (frozenset(("OB_tight_CI_certificate",)), "contradiction"),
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
    assert "contradiction" not in closure({"P0", "R737_compiler"})
    assert "P1" not in closure({"P0", "physical_chronology"})
    assert "P0" not in closure({"OA_flat", "R733_bounds"})
    assert "OA_flat" not in closure({"P0", "P1", "R737_compiler"})
    assert "contradiction" in closure({"OA_weighted_certificate"})
    assert "contradiction" in closure({"OB_tight_CI_certificate"})
    assert "collective_decay" in closure({"R742_matched", "bounded_density"})
    assert "nonlinear_H_tail" not in closure({"completed_common_Y"})


def exact_normalization_ledgers():
    # R-730 exact-gap capacity is a squared flat-mass statement.
    for n in (8, 17, 32):
        pair_count = n * (n - 1) // 2
        for k in (1, 3, 7):
            bound = Fraction(k * n, pair_count)
            assert bound == Fraction(2 * k, n - 1)

        m = pair_count
        for roles in (6, 8):
            # Q(pi)=M^((R-k)/2)S(pi): squared scales differ by M per split.
            squared_scale = {blocks: m ** (roles - blocks)
                             for blocks in range(roles // 2, roles + 1)}
            for blocks in range(roles // 2, roles):
                assert squared_scale[blocks] == m * squared_scale[blocks + 1]

        for t in (3, 4, 7):
            dbar = Fraction(m + t - 1, t * m * m)
            gram = (Fraction(t, m) + Fraction(t * (t - 1), m * m)) / (t * t)
            assert dbar == gram
            assert Fraction(t, m + t - 1) < 1


def spectral_and_energy_ledgers():
    # R-742's contraction base is strictly below one.
    for r in range(5, 12):
        theta = 1 - Fraction(1, r) + Fraction(1, r * r)
        assert theta == Fraction(r**3 - r**2 + r, r**3)
        assert 0 < theta < 1
        for depth in (1, 4, 9):
            assert Fraction((r**3 - r**2 + r) ** depth, r ** (3 * depth)) == theta**depth

    # Finite model of an equivariant isometry I: correlations are inherited,
    # rather than multiplied by a moving word polynomial.
    vector = (Fraction(2), Fraction(-1), Fraction(3), Fraction(-4))
    embedded = vector + (Fraction(0),) * len(vector)

    def cycle(values, lag):
        n = len(values)
        return tuple(values[(index + lag) % n] for index in range(n))

    def completed_cycle(values, lag):
        n = len(values) // 2
        return cycle(values[:n], lag) + cycle(values[n:], lag)

    def inner(left, right):
        return sum(a * b for a, b in zip(left, right))

    for lag in range(-10, 11):
        assert inner(cycle(vector, lag), vector) == inner(
            completed_cycle(embedded, lag), embedded
        )


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def dependency_corrections_are_binding():
    r741 = normalized_text(ROOT / "audit_r741_fixed_base_spectral_riesz_attack.md")
    r743 = normalized_text(ROOT / "audit_r743_nonzero_cochannel_stationary_spectral.md")
    assert "d sigma_(b_[d]y)=d sigma_y" in r741
    assert "completed y_d=b_[d]y has the same multiplier formula; false" in r741
    assert "corresponding formula or uniform tail for nonlinear h_(d,k); open" in r741
    assert "are stationary finite-prelimit surrogate vectors" in r743
    assert "same conclusion for the completed r-445 nonlinear response; not proved" in r743
    assert "lambda_alpha is an off-diagonal graph cluster; false" in r743


def scope_firewall():
    report = normalized_text(ROOT / "terminal_origin_frontier_synthesis_r744.md")
    audit = normalized_text(ROOT / "audit_r744_terminal_origin_frontier_synthesis.md")

    report_required = (
        "two incomparable conditional route families",
        "not an exhaustive list of every registered sufficient certificate",
        "oa-weighted",
        "tight-ci `ob`",
        "not a claim of global logical minimality",
        "p0/p1 are sequential gates only after the protected-pair route has been chosen",
        "flat squared mass on k exact gap orbits",
        "does **not** construct or identify the finite canonical-flat r-519 pair-local compiler",
        "oa-flat -> p0 or p1",
        "p0 or p1 -> oa-flat",
        "sigma_(b_[d]y)=sigma_y",
        "completed common direction already has a uniform rajchman tail",
        "surviving spectral question concerns the nonlinear completed response",
        "r743 finite stress -> a claim about completed h_(d,k); no arrow",
        "fixed finite vector of matched reverse word polynomials",
        "not globally ordered here",
        "full multiple-mixing theorem; not proved",
        "bad one-t off-diagonal graph row; not constructed",
    )
    for marker in report_required:
        assert marker in report, marker

    report_forbidden = (
        "weakest single sufficient direct lemma",
        "weakest surviving genuinely off-diagonal-origin lemmas",
        "stationary proper faces + cf!=0 -> completed-h compactness; false in type",
        "noise stability or bounded boolean degree can make the compiler finite",
    )
    for marker in report_forbidden:
        assert marker not in report, marker

    audit_required = (
        "**accept.**",
        "partial-order statement",
        "not asserted to exhaust the r-735 certificates",
        "flat squared mass on k exact gap orbits",
        "p0 precedes p1 only after the protected-pair route has been chosen",
        "no multiplier from (4.1) survives on that completed vector",
        "r743 finite stationary stress -> completed h_(d,k) claim: no arrow",
        "not globally ordered against r-736's uniform-tail class",
        "oa-flat globally weakest among all r735 certificates; not claimed",
        "final audit status: accept",
    )
    for marker in audit_required:
        assert marker in audit, marker


def main():
    frozen_integrity()
    partial_order_has_no_fabricated_origin_arrow()
    exact_normalization_ledgers()
    spectral_and_energy_ledgers()
    dependency_corrections_are_binding()
    scope_firewall()
    print("R-744 independent hostile audit: ACCEPT")
    print("frozen R-737--R-744 dependency cascade: PASS")
    print("OA/P0/P1 partial order and normalization firewalls: PASS")
    print("R-741/R-743 completed-hierarchy typing firewalls: PASS")
    print("R-742 structured class and surviving origin frontier: PASS")


if __name__ == "__main__":
    main()
