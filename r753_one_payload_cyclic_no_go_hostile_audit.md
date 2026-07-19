# Hostile audit of R-753 one-payload cyclic no-go

## Verdict

**ACCEPT.**  The theorem and its stated scope in
`r753_one_payload_cyclic_no_go_memo.md` are correct.  The Fourier-measure
density argument closes the multiplicity-one/full-orbit-factor proposal
exactly, including for singular Rajchman spectrum.  It does not apply to
the persistent multiple-copy vectors `J_wq`, and the memo says so.

No correction to the source memo is required.

---

## 1. Cyclic-space proof

Let

```text
P_S(z)=|S|^(-1/2)sum_(s in S)z^s.
```

The two easy inclusions and the only possible failure point are as follows.

1. Since `v_S=P_S(U)q`, one automatically has `H(v_S) subset H(q)`.
2. In the cyclic representation `H(q)=L2(sigma_q)`, the opposite inclusion
   is equivalent to density of `{z^nP_S:n in Z}`.
3. A nonzero Laurent polynomial has finitely many circle zeros.  Mixing of
   the centered nonzero vector makes `sigma_q` Rajchman, hence atomless, so
   `P_S!=0` `sigma_q`-almost everywhere.

If `h in L2(sigma_q)` annihilates every `z^nP_S`, then

```text
d tau=h conjugate(P_S) d sigma_q
```

is a finite complex measure: `P_S` is bounded and `h` is `L1(sigma_q)` by
Cauchy--Schwarz because `sigma_q` is finite.  All Fourier coefficients of
`tau` vanish.  Uniqueness of Fourier--Stieltjes coefficients for finite
circle measures gives `tau=0`; the almost-everywhere nonvanishing of `P_S`
then gives `h=0`.  Thus the orthogonal complement is trivial and

```text
H(v_S)=H(q).
```

The proof needs continuity, not absolute continuity or a bounded density.
There is therefore no singular-spectrum loophole.

---

## 2. Conditional-expectation consequence

The sigma-algebra

```text
G_S=sigma(U^n v_S:n in Z)
```

contains every finite linear combination of orbit vectors as an
`L2(G_S)` function.  Since `L2(G_S)` is closed, it contains `H(v_S)` and
hence `H(q)`.  Therefore every `F_s=U^s q` is `G_S`-measurable and

```text
E(F_s|G_S)=F_s.
```

The effective diagonal is consequently exactly `||q||_2^2`, not
`||q||_2^2/|S|`.  This deduction uses only Hilbert closure inside the fixed
ambient probability space and does not require a Gaussian assumption.

---

## 3. Scope checks

The following distinctions are necessary and are correctly present in the
memo.

- The result assumes the **full invariant orbit factor**.  A finite-window
  factor need not recover `H(q)` exactly.
- The result closes the realization `F_w=U^(s_w)q` in one cyclic spectral
  copy.  It is independent of how sparse or Sidon-like the finite set `S`
  is and independent of its additive energy.
- It does not identify the completed-arm vectors `J_wq` with powers of one
  scalar payload.  The `J_wq` are orthogonal equivariant copies and carry
  spectral multiplicity `|W_d|`; collapsing them to one cyclic orbit would
  destroy the registered object.
- R-752's exact `1/N` regression belongs to its independent-track Bernoulli
  model.  Spectral multiplicity alone in an arbitrary graph-origin model
  does not automatically prove that nonlinear full-factor regression.
- The note is therefore a no-go for one proposed bridge, not an AFS no-go,
  not a Rokhlin counterexample, and not a proof of multiple mixing.

The handoff is exact: the surviving route must retain the completed
multiple-copy word sector and prove its same-one-`T` graph/address
provenance, or establish direct endpoint response by another mechanism.
