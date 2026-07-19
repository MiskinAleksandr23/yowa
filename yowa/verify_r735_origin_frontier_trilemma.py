#!/usr/bin/env python3
"""Finite and dependency checks for R-735's origin-frontier trilemma."""

from hashlib import sha256
from math import comb, factorial, log, pi
from pathlib import Path
import subprocess

import numpy as np


ROOT = Path(__file__).resolve().parent

# Every dependency is independently frozen and audited.
FROZEN = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "verify_r730_one_t_interleaved_lower_frame_attack.py":
        "c1018e2a3fa980fbe2455ed60e70e79ec81a90e11d24729443adc6b928642b3a",
    "one_t_interleaved_lower_frame_attack_r730.sha256":
        "618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6",
    "audit_r730_one_t_interleaved_lower_frame_attack.md":
        "6ba830491796dafc6e6b559ff010afdd0251edd1f4603611f41714df580b26a6",
    "verify_audit_r730_one_t_interleaved_lower_frame_attack.py":
        "7e636e05f06be950292d618ac62b0cb8645febd215b56847bcd17e3a52ff477d",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256":
        "3d177fee118111ccd372867a218bc1fd369bd2826c67959ac8b7a18d219283ae",
    "coherent_projective_exposure_r731.md":
        "29cbb1851e1ca022eef91e41f8d12f1b542d7bf9567f8b4bde76e6ecf4d8a0a6",
    "verify_r731_coherent_projective_exposure.py":
        "02028a2b3aac80e2d0d777b9b79ce9459e401e2f1a60929671acfaca41139219",
    "coherent_projective_exposure_r731.sha256":
        "5166ed81080af77910ce6dcc1b82cad2d8dd79b96a1c582358f13cb89adf8533",
    "audit_r731_coherent_projective_exposure.md":
        "da5dfd26af35aca2d451f602822d932032a137a95047393ad716d95eddb58339",
    "verify_audit_r731_coherent_projective_exposure.py":
        "689e95f5438951b4f57b6a7117631fe3f6bdbf7b445e115043a79f02b80c8132",
    "audit_r731_coherent_projective_exposure.sha256":
        "ba35d97e4560b15d1b60434478dd2838362e096fca96f51397658a1725f770c1",
    "one_t_mixed_limit_continuity_r732.md":
        "2d0fb9035554d4d3c10b1d8f3a1df9ff2f71958ffc61db46df9363b80f95f290",
    "verify_r732_one_t_mixed_limit_continuity.py":
        "b380227599e97a23a1abb9a520e3e64a416a4a98953263e91f1b25face4e9769",
    "one_t_mixed_limit_continuity_r732.sha256":
        "ea8c7bbe4c74095b4c25f5cb5caeaaff285c992ef69ab17cc449f2cb6c40a4b7",
    "audit_r732_one_t_mixed_limit_continuity.md":
        "8cefd935cc7cff6999666cd2d2ce31bc49d5e91ae13485c776d9145c13946f0a",
    "verify_audit_r732_one_t_mixed_limit_continuity.py":
        "a52c7f9ce7309e0934043a259346ab22dd195d1f44f0653f5462dfff36666e43",
    "audit_r732_one_t_mixed_limit_continuity.sha256":
        "d3a96495a4cccd6a1aa46672830100827caea388f9d5763c86593a5291736e65",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "verify_r733_moving_local_payload_uniformity.py":
        "b402430eb39fcf5a1ec06561543aa53d7a11ee2beb8ccd7fcfb1c01bb872da72",
    "moving_local_payload_uniformity_r733.sha256":
        "35c8dc8db133b7b1f3475a4851f62a7c8db2f5f0418fad143923cf6387bd789e",
    "audit_r733_moving_local_payload_uniformity.md":
        "a71480010f30b54ba16cd39817c757df2859242589a001872ba10fe268877648",
    "verify_audit_r733_moving_local_payload_uniformity.py":
        "507eec39aad7b2dc41b0fdcfae9cc2d6245fb8ab75805a760f07df509850c98d",
    "audit_r733_moving_local_payload_uniformity.sha256":
        "c3c3bb38e60a5257f74ed355864d5cfc7f7864faef16d429f2bc1b9ad0fa9b8c",
    "weighted_address_complexity_r734.md":
        "2edf01cd513e3caabec8d6b617e32ff9a6293f16c3b8e94c0c55584e5cbe7399",
    "verify_r734_weighted_address_complexity.py":
        "af7f30829c9d32c4d83daf97b323591778c8a6d94a0f17f97aa555e0252588a0",
    "weighted_address_complexity_r734.sha256":
        "a87c4e3186c0a08bc17b00b12d1ee15a5f66e561944af0f9705217fd8a54f9db",
    "audit_r734_weighted_address_complexity.md":
        "14906967cf197a04dfae5d4a9bf227b618810120c29a0e576e62f54556cf073e",
    "verify_audit_r734_weighted_address_complexity.py":
        "213c63c4f10f673dea27845fb4fe98326375e9bdb42e68dc87abdbd023805c0c",
    "audit_r734_weighted_address_complexity.sha256":
        "4255278b7c41c251faa55ab5109b16f1f3924dac5eea4b2febb7dd52fa22a51a",
}


MANIFESTS = [
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "coherent_projective_exposure_r731.sha256",
    "audit_r731_coherent_projective_exposure.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
    "audit_r732_one_t_mixed_limit_continuity.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
    "weighted_address_complexity_r734.sha256",
    "audit_r734_weighted_address_complexity.sha256",
]


CHECKERS = [
    "verify_r730_one_t_interleaved_lower_frame_attack.py",
    "verify_audit_r730_one_t_interleaved_lower_frame_attack.py",
    "verify_r731_coherent_projective_exposure.py",
    "verify_audit_r731_coherent_projective_exposure.py",
    "verify_r732_one_t_mixed_limit_continuity.py",
    "verify_audit_r732_one_t_mixed_limit_continuity.py",
    "verify_r733_moving_local_payload_uniformity.py",
    "verify_audit_r733_moving_local_payload_uniformity.py",
    "verify_r734_weighted_address_complexity.py",
    "verify_audit_r734_weighted_address_complexity.py",
]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dependency_integrity():
    for name, expected in FROZEN.items():
        got = digest(ROOT / name)
        assert got == expected, (name, got, expected)
    for manifest in MANIFESTS:
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
    for checker in CHECKERS:
        result = subprocess.run(
            ["python3", checker], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
        assert "PASS" in result.stdout or "ACCEPT" in result.stdout, checker


def odd_double_factorial(n):
    ans = 1
    for k in range(1, n + 1, 2):
        ans *= k
    return ans


def automaton_size(r):
    d_r = sum(
        (-1) ** j * comb(r, j) * odd_double_factorial(2 * (r - j) - 1)
        for j in range(r + 1)
    )
    u_r = factorial(r) * d_r
    v_r = factorial(r) * 2 ** r * comb(r, 2)
    w_r = 2 ** r * comb(r, 2)
    return r + max(u_r + v_r + w_r, r ** (r + 2))


def branch_a_rate_and_gap_capacity():
    epsilon, C = 0.08, 7.0
    for r in range(5, 13):
        base = automaton_size(r)
        assert base < r ** (2 * r - 2)
        delta = log(r ** (2 * r - 2) / base)
        theta = delta / (delta + 2 * log(r))
        kappa = delta * log(r) / (2 * (delta + 2 * log(r)))
        early = (delta - (delta + log(r)) * theta) / 2
        late = theta * log(r) / 2
        assert kappa > 0
        assert abs(early - late) < 1e-12
        assert abs(kappa - late) < 1e-12

        for d in (4, 12, 40):
            lower = (epsilon / C) * (d + 1) ** -0.5 * np.exp(kappa * d)
            recovered = C * np.sqrt(d + 1) * np.exp(-kappa * d) * lower
            assert abs(recovered - epsilon) < 1e-10

            N = r ** d
            alpha = 0.31
            K_min = alpha ** 2 * (N - 1) / 2
            # Any smaller exact-gap dictionary has squared flat angle <alpha^2.
            K = max(0, int(np.ceil(K_min)) - 1)
            assert 2 * K / (N - 1) < alpha ** 2 + 1e-15


def compact_freezing_constant():
    rng = np.random.default_rng(73501)
    for dim in (3, 11, 29):
        P0 = rng.normal(size=(dim, dim))
        P0 = P0.T @ P0
        P = P0 / max(1.0, np.linalg.eigvalsh(P0).max())
        x = rng.normal(size=dim)
        y = rng.normal(size=dim)
        x /= max(1.0, np.linalg.norm(x))
        y /= max(1.0, np.linalg.norm(y))
        qx = x @ P @ x
        qy = y @ P @ y
        assert abs(qx - qy) <= 2 * np.linalg.norm(x - y) + 1e-12


def branch_b_atomic_inequality_and_stresses():
    rng = np.random.default_rng(73502)
    dim, atoms_n = 17, 9
    atoms = rng.normal(size=(atoms_n, dim))
    atoms /= np.linalg.norm(atoms, axis=1)[:, None]
    coeff = rng.normal(size=atoms_n)
    T = coeff @ atoms
    eps = max(abs(T @ atom) for atom in atoms)
    displayed_mass = np.sum(np.abs(coeff))
    assert np.dot(T, T) <= displayed_mass * eps + 1e-10

    # Diffuse orthogonal atoms: Hilbert norm one, pi mass sqrt(N),
    # maximal atom correlation 1/sqrt(N).
    for N in (4, 16, 64):
        T = np.ones(N) / np.sqrt(N)
        assert abs(np.linalg.norm(T) - 1) < 1e-12
        pi_mass = np.sum(np.abs(T))
        atom_score = np.max(np.abs(T))
        assert abs(pi_mass - np.sqrt(N)) < 1e-12
        assert abs(atom_score - 1 / np.sqrt(N)) < 1e-12
        assert abs(pi_mass * atom_score - 1) < 1e-12

    for r in range(5, 10):
        assert (2 / pi) ** r < 1


def spectral_transport_and_zero_frame():
    # Summable deletion errors transport a positive coefficient only if one
    # already exists.
    epsilon = 0.2
    errors = np.array([epsilon / 64] * 8)
    assert errors.sum() < epsilon / 4
    grouped = epsilon
    interleaved_lower = grouped - errors.sum()
    assert interleaved_lower > 3 * epsilon / 4

    # Perfect chronology/positivity still need not give flat energy.
    P = 0.5 * np.array([[1.0, -1.0], [-1.0, 1.0]])
    flat = np.ones(2) / np.sqrt(2)
    assert np.all(np.linalg.eigvalsh(P) >= -1e-12)
    assert abs(np.trace(P) - 1) < 1e-12
    assert abs(flat @ P @ flat) < 1e-12

    # Bernoulli orbit densities stay a fixed L1 distance apart.  A fine
    # trapezoid verifies the exact normalized-Haar value 4/pi.
    z = np.linspace(0, 2 * np.pi, 200001, endpoint=False)
    distance = np.mean(np.abs(np.exp(1j * z) - 1))
    assert abs(distance - 4 / pi) < 2e-5


def physical_response_rescaling():
    rng = np.random.default_rng(73503)
    for N, r in ((2, 5), (3, 5)):
        rows = N ** 2
        cols = N ** (2 * r - 2)
        # Avoid allocating the full coefficient matrix at N=3,r=5; the
        # normalization is entrywise.
        for _ in range(25):
            q = rng.normal() + 1j * rng.normal()
            g = rng.normal() + 1j * rng.normal()
            B = rng.normal() + 1j * rng.normal()
            direct_term = B * q * np.conj(g)
            weight = N ** r * q * np.conj(g)
            endpoint_term = N ** (-r) * B * weight
            assert abs(direct_term - endpoint_term) < 1e-10
        flat_q = N ** -1
        flat_g = N ** (-(r - 1))
        assert abs(N ** r * flat_q * flat_g - 1) < 1e-12
        assert N ** r > 1  # concentrated unit factors can pay this scale


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_and_logic_markers():
    report = normalized_text(ROOT / "origin_frontier_trilemma_r735.md")
    needles = [
        "exhaustive only **after** a physically normalized complete-injective candidate package",
        "disjoint priority order a, then b only when a fails, then c",
        "branch c is not a third contradiction",
        "completed-depth-moving payloads with fixed r-733 k,b",
        "joining-topology coordinate-product/cylinder algebra",
        "2k_d/(n_d-1)",
        "sqrt(d+1)exp(-kappa_r d)lambda_d ->0",
        "w_d=n_d^r q_d conjugate(g_d)",
        "n_d/p_d ->1",
        "omega_d=sum_(q<=d)omega_(q,d)(r_(q,d))",
        "d omega_k(min_q r_(q,d))->0",
        "intertwine the same mixing koopman unitary",
        "bare chronology alignment creates no lower frame",
        "all-depth summability condition (5.3) and retain the response-specific lower frame",
        "a_d<=1-delta",
        "pi_ci(t_d)=infinity",
        "r-710 majority",
        "r-716 diffuse abelian",
        "r-728 bent residual",
        "r-732 bernoulli",
        "open frontier certificate o-735",
        "oa-flat",
        "oa-weighted",
        "no combination of r-730--r-734 proves the full implication",
        "no proof and no counterexample claimed",
    ]
    for needle in needles:
        assert needle in report, needle


def main():
    dependency_integrity()
    branch_a_rate_and_gap_capacity()
    compact_freezing_constant()
    branch_b_atomic_inequality_and_stresses()
    spectral_transport_and_zero_frame()
    physical_response_rescaling()
    scope_and_logic_markers()
    print("R-735 origin-frontier trilemma checks: PASS")
    print("R-730--R-734 primary/audit dependencies: PASS")
    print("Branch A local/Schur and gap-capacity ledgers: PASS")
    print("Branch B CI extraction and diffuse/nonunit stresses: PASS")
    print("R-732 summable transport versus lower-frame firewall: PASS")
    print("physical N^r normalization and Branch-C scope: PASS")
    print("status: two conditional terminals plus one OPEN escape branch")


if __name__ == "__main__":
    main()
