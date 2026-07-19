#!/usr/bin/env python3
"""Consistency checks for the audited R-699--R-701 synthesis."""

from __future__ import annotations

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def check_manifest(name: str) -> int:
    count = 0
    for raw in (ROOT / name).read_text().splitlines():
        if not raw.strip():
            continue
        digest, filename = raw.split(maxsplit=1)
        path = ROOT / filename.strip()
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        assert actual == digest, (name, path.name, digest, actual)
        count += 1
    return count


def main() -> None:
    manifests = [
        "fixed_response_spine_r699.sha256",
        "audit_r699_fixed_response.sha256",
        "same_source_face_sandwich_r700.sha256",
        "same_source_face_sandwich_r700_scope_addendum.sha256",
        "audit_r700_face_sandwich.sha256",
        "audit_r700_face_sandwich_second.sha256",
        "nonlinear_soft_orbit_lp_r701.sha256",
        "audit_r701_nonlinear_soft_lp.sha256",
    ]
    checked = sum(check_manifest(name) for name in manifests)

    registry = (ROOT / "registry.md").read_text()
    reservations = (ROOT / "RESERVATIONS.md").read_text()
    synthesis = (ROOT / "synthesis_r699_r701.md").read_text()
    addendum = (ROOT / "same_source_face_sandwich_r700_scope_addendum.md").read_text()

    for round_id in ("R-699", "R-700", "R-701"):
        assert f"### {round_id}" in registry
        assert round_id in reservations
    assert "proper-product `r`-joining" in addendum
    assert "fixed remote" in addendum
    assert "R-700 face sandwich + R-697 thin moments" in synthesis
    assert "full honest soft optimum < 1" in synthesis
    assert "No statement in this synthesis weakens the arbitrary signed" in synthesis

    print(f"PASS: {checked} frozen files checked across {len(manifests)} manifests")


if __name__ == "__main__":
    main()
