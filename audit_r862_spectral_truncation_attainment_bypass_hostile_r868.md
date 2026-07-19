# R-868 hostile audit of R-862: spectral truncation and attainment bypass

## 0. Verdict

**PASS, with one mandatory inherited-provenance reading and one manifest
hardening note.  No mathematical repair of R-862 is required.**

The global spectral measure, the bounded filter, the defect-band split, the
high-power estimate, the scalar firewall, and the abstract R-817 application
are correct.  The expanding-compression argument also is correct with the
quantifier order stated in R-862.

The phrase “the C1 bounded leaf family” must retain its full R-788/R-791
meaning:

```text
at each completed depth the leaf set is finite, and every leaf is an actual
bounded legal finite-projective graph leaf.                         (0.1)
```

Mere boundedness and pure-topness would not suffice for Section 6.3.  A
bounded pure-top function can have infinite tensor rank, in which case a
finite-dimensional space containing it is not a catalogue on which literal
finite-projective graph substitution is available.  In the cited C1 normal
form (0.1) is inherited, so this is a scope condition, not a counterexample
to the claimed conditional route.

The frozen R-862 manifest pins the audited R-817 bundle but not the repaired
R-859 bundle whose Sections 3--4 provide the finite-row Gram/path calculus.
This audit pins both.  That is provenance hardening rather than a mathematical
failure, because the needed finite-dimensional path algebra is independently
rechecked below and does not use the rejected old R-859 Section 5 endpoint
formula.

The exact remaining gate is unchanged:

```text
G_visible-strict-graph-decoherence-release                         OPEN.
```

R-862 does not prove C3, attainment from the present graph premises, or the
multiple-mixing theorem.

---

## 1. Global measure and operator typing

Let `S=Q^*Q` on the remote pure-top Hilbert space and

```text
K_d=sum_x w_(d,x)|h_(d,x)><h_(d,x)|,       Tr K_d<=M.            (1.1)
```

For a spectral projection `E_S(B)`,

```text
tilde(nu)_d(B)=Tr[K_d E_S(B)]                                 (1.2)
```

is a positive finite measure even when `K_d` and `S` do not commute.  Thus

```text
Tr[K_d f(S)]=int f(t)dtilde(nu)_d(t)                            (1.3)
```

for bounded Borel `f`.  This is the global measure, not the spectral measure
of `P_(E_d)S|E_d`.  Only their first moment is automatically identical.
Higher moments contain excursions out of `E_d` and back, so R-862 correctly
rejects the unexpanded-compression shortcut.

Both `Q` and `Q^*` are positive unital contractions on `L_infinity`; hence
`S` is Markov and an `L_infinity` contraction.  If `h` is pure top, then for
every proper remote-face function `a_I`,

```text
<Sh,a_I>=<Qh,Qa_I>=0,                                          (1.4)
```

because proper-face independence makes `Qa_I` constant and `Qh` centered.
Therefore `S` preserves the pure-top sector.  This justifies all later
boundedness and top-preservation assertions.

---

## 2. The bounded polynomial filter

For

```text
p_N(t)=1-(1-t)^N                                               (2.1)
```

the coefficient triangle gives

```text
||p_N(S)h||_infinity <=(2^N-1)||h||_infinity.                  (2.2)
```

This bound can grow with `N`, but R-862 fixes `N` before sending depth to
infinity, which is precisely what R-817 needs.

Writing `e=Q(I-S)^Nh`, spectral calculus yields

```text
sum_x w_x||e_x||_2^2
 =int t(1-t)^(2N)dtilde(nu)_d(t)
 <=M/(2N+1).                                                   (2.3)
```

The displayed constant is safe because
`max_[0,1] t(1-t)^(2N)<=1/(2N+1)`.  If `q=Qp_N(S)h`, the response difference
is

```text
2Re(conjugate(c)e)+Center(2Re(conjugate(q)e)+|e|^2).           (2.4)
```

Weighted Cauchy--Schwarz, `sum w||q||_2^2<=M`, and the fixed `L_infinity`
mark bound give `O(N^(-1/2))+O(N^(-1))`.  Hence one fixed sufficiently large
`N` preserves a nonzero marked phase uniformly in all later depths.  There
is no hidden normalization or moving-phase step.

The hard spectral cutoff calculation is also correct: its removed output
energy is at most `eta M`, and (2.4) with that energy gives the claimed
`O(sqrt(eta)+eta)` mark loss.  R-862 correctly does not claim that the hard
spectral projection preserves `L_infinity`.

---

## 3. Defect split and high powers

The filtered average defect is exactly

```text
Delta_(N,d)=int (1-t)p_N(t)^2dtilde(nu)_d(t).                   (3.1)
```

Since `p_N(t)<=Nt`,

```text
int_[0,eta)(1-t)p_N(t)^2dtilde(nu)_d <=N^2 eta^2M.             (3.2)
```

On `(1-epsilon,1]` the contribution is at most `epsilon M`.  Thus a fixed
positive liminf in (3.1), after choosing `eta` and `epsilon`, leaves a fixed
positive contribution on `[eta,1-epsilon]`.  This is exactly a visible
strict-band certificate; it is not yet its cancellation.

For `g_k=S^kh`,

```text
sum_xw_x<g_(k,x),(I-S)g_(k,x)>
 =int(1-t)t^(2k)dtilde(nu)_d(t)
 <=M/(2k+1).                                                   (3.3)
```

The powers remain uniformly bounded in `L_infinity` and pure top.  Therefore
if the same fixed linear/quadratic mark survived for any `k_d->infinity`,
the marked-leaf selection and square-lift theorem in audited R-817 would
produce a nonzero equality vector.  R-862 does not infer that survival.

The scalar channel `S=rho^2I`, `0<rho<1`, proves why it cannot be inferred:
`p_N(S)` tends to the identity and retains phase but retains relative
defect, whereas `S^k` has vanishing absolute defect and vanishing phase.
This is a valid Markov/proper-face firewall even though, as explicitly
stated, it is not a one-transformation separated graph counterexample.

---

## 4. R-817 is applied with the right hypotheses

The positive branch needs no graph representative of `p_N(S)h`.  For fixed
`N`, the modes are uniformly bounded, pure top, and their response is
measured by the same fixed source mark.  If `Delta_(N,d)->0`, the average
defect and positive marked barycenter occur on the same finite leaf family.
R-817 then selects one marked low-defect leaf; its linear branch is a bounded
pure-top approximate equality sequence, while its quadratic branch uses the
audited pure-top square lift.  Weak compactness plus the fixed mark prevents
escape.  No graph restriction of an abstract product-`L2` class is used.

Thus there is no missing R-817 hypothesis.  The conclusion is only abstract
attainment, exactly as R-862 says.

---

## 5. Expanding finite catalogues and graph paths

Fix a completed `d`.  Under (0.1), `E_d=ran K_d` is the finite span of legal
bounded leaves.  Adjoin the first `R` elements of a fixed dense algebra of
bounded finite-projective pure-top probes and take their finite span
`F_(d,R)`.  Every vector in a chosen finite basis is again bounded and legal.
The nested projections satisfy

```text
P_(d,R)->I strongly.                                             (5.1)
```

Extending the compression by zero as `A_R=P_(d,R)SP_(d,R)`, uniform
contractivity and induction give, for fixed `j` and `h in E_d`,

```text
A_R^j h ->S^j h.                                                (5.2)
```

Finite rank of `K_d` then gives

```text
Tr[K_d q(A_R)] ->Tr[K_d q(S)]                                  (5.3)
```

for every fixed polynomial `q`.  This includes the exact filtered-defect
polynomial `(1-t)[1-(1-t)^N]^2`.

After `(d,R)` is frozen, literal substitutions of the finite legal basis
have same-row Gram tending to `I` and distinct-row Gram tending to the
compression `A_R`.  Inserting the corresponding finite-rank range
projections gives a word with `p` retained and `q` complementary intermediate
projections the limit

```text
A_R^(p+1)(I-A_R)^q.                                             (5.4)
```

This is the repaired R-859 Sections 3--4 path algebra.  It neither constructs
`p_N(S)h` pointwise nor invokes any Moore--Penrose simultaneous-span limit.

The legal order is

```text
fix N and accuracy
 ->fix completed d
 ->choose finite R
 ->freeze its finite legal catalogue
 ->choose finitely many separated graph rows
 ->then continue d.                                             (5.5)
```

Moving bounds for auxiliary probes are harmless under (5.5).  Standard
diagonalization makes these finite choices along one cofinal construction.
What (5.3)--(5.4) gives is detection of a visible certificate.  A new graph
origin theorem is still needed to make it vanish.

If (0.1) were dropped, Section 5 would fail: for example a bounded pure-top
kernel of infinite Schmidt rank is not an algebraic finite-projective probe,
so no finite legal catalogue can contain its one-dimensional span.  This is
why the full C1 provenance, not merely the words “bounded pure top”, is
material.

---

## 6. Final hostile ledger

```text
global tilde(nu), not compression measure                         PASS
S Markov / L_infinity contraction / top preservation              PASS
p_N output error and fixed-phase bound                             PASS
low / visible / near-one defect split                              PASS
high-power absolute saturation                                    PASS
strict scalar phase-escape firewall                               PASS
R-817 hypotheses on the abstract positive branch                  PASS
C2 fixed-payload interpolation needed on this marked route         NO
finite expanding-compression moment recovery                       PASS
finite graph path detection, with full C1 leaf legality            PASS
Moore--Penrose endpoint formula imported                           NO
visible strict-band graph decoherence                              OPEN
C3 / attainment from current premises / whole theorem              OPEN
```

So R-862 is a genuine conditional narrowing: it removes the exact and
approximate-null response sectors from the marked obstruction.  It does not
remove the visible strict sector, which remains precisely where saturation
and phase preservation pull in opposite directions.
