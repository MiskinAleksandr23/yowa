# R-753 note: one-payload orbit flats have maximal, not minimal, leakage

## 0. Verdict

R-752 attains the optimal word diagonal `1/N` by using `N` independent
spectral-multiplicity tracks.  There is an exact obstruction to replacing
those tracks by finitely many powers of one fixed mixing payload.

Let `U` be a mixing Koopman unitary, let `q` be centered and nonzero, and
for a finite nonempty set `S subset Z` put

```text
F_s=U^s q,
v_S=|S|^(-1/2)sum_(s in S)F_s,
G_S=sigma(U^n v_S:n in Z).                          (0.1)
```

Then the cyclic spaces satisfy exactly

```text
H(v_S)=H(q).                                        (0.2)
```

Consequently every `F_s` is `G_S`-measurable in `L2` and

```text
E(F_s|G_S)=F_s,
|S|^(-1)sum_(s in S)||E(F_s|G_S)||_2^2=||q||_2^2.  (0.3)
```

Thus the full invariant orbit factor has maximal effective diagonal, not
the R-752 value `||q||_2^2/|S|`.  Sparse/Sidon word times, small additive
energy and pairwise separation do not alter this exact cyclic conclusion.

This closes only the forced multiplicity-one identification
`F_w=U^(s_w)q`.  The registered persistent vectors `J_wq` are orthogonal
equivariant copies in a completed arm and carry spectral multiplicity
`|W_d|`; (0.2) does not apply to them.  Their missing input remains the
same-one-`T` graph provenance of the complete-arm coupling, not a
multiplicity-one polynomial representation.

No AFS theorem, multiple-mixing theorem, or counterexample is claimed.

---

## 1. Exact cyclic-space proof

Write `N=|S|` and define the nonzero Laurent polynomial

```text
P_S(z)=N^(-1/2)sum_(s in S)z^s.                    (1.1)
```

In the cyclic spectral representation of `q`,

```text
H(q)=L2(sigma_q),       q <-> 1,       U <-> M_z,
v_S <-> P_S.                                         (1.2)
```

Mixing makes `sigma_q` Rajchman and therefore nonatomic.  A nonzero Laurent
polynomial has only finitely many zeros on the circle, so

```text
P_S(z)!=0                         sigma_q-a.e.       (1.3)
```

Suppose `h in L2(sigma_q)` is orthogonal to every `z^nP_S`, `n in Z`.
The finite complex measure

```text
d tau=h-bar P_S d sigma_q                              (1.4)
```

has every Fourier coefficient zero.  Uniqueness of Fourier coefficients
for finite measures on the circle gives `tau=0`.  By (1.3), `h=0`
`sigma_q`-almost everywhere.  Hence the Laurent translates of `P_S` are
dense in `L2(sigma_q)`, proving (0.2).

Every linear combination of the orbit `(U^n v_S)` is `G_S`-measurable.
The closed subspace `L2(G_S)` contains their `L2` closure, namely `H(q)`.
Therefore each `F_s=U^s q` is fixed by `E(.|G_S)`, and (0.3) follows.

The argument needs only continuity of `sigma_q`, not bounded spectral
density.  It is therefore immune to the singular-Rajchman loophole which
limits R-742.

---

## 2. Why finite-window regression looked plausible

At one time, independent exchangeable signs satisfy

```text
E(F_s|sum_(a in S)F_a)=N^(-1)sum_(a in S)F_a.       (2.1)
```

R-752 uses independent tracks over all times, so the other flat times add no
information and (2.1) remains true after conditioning on the full orbit.

For one payload orbit, the shifted sums overlap.  If `s!=a` and `n=s-a`,
then `F_s` occurs in `U^n v_S`.  The covariance test from the R-752 hostile
audit gives

```text
<F_s,U^n v_S>=||q||_2^2/sqrt(N),                   (2.2)
```

in the orthogonal Bernoulli case, whereas the putative regression
`E(F_s|G_S)=v_S/sqrt(N)` would give the strictly smaller overlap count

```text
||q||_2^2 |S intersect(n+S)|/(N sqrt(N)).           (2.3)
```

Equation (0.2) is the general spectral form of this overlap obstruction.  It
shows that eliminating any fixed collection of overlaps is insufficient:
closing the flat under *all* time translates recovers the whole cyclic
payload space.

---

## 3. Additive energy does not repair the invariant factor

R-742 proves a strong but differently typed estimate.  For the word average

```text
A_S=N^(-1)sum_(s in S)U^s
```

and the matched reverse polynomial `H_S=sqrt(N)A_S^*f`, bounded Haar
spectral density plus low word-time additive energy can force

```text
||A_SH_S||_2=o(1).                                  (3.1)
```

This controls one prescribed convolution.  Conditional expectation onto
`G_S` instead uses the closed span of every translate of `P_S`; multiplication
by the nonzero polynomial has dense cyclic range.  Hence, for the one-payload
family (0.1),

```text
E(F_s|G_S)=F_s                                      (3.2)
```

regardless of the additive energy of `S`.  A small matched average cannot be
promoted to a small invariant conditional projection.

R-742 may still control a correctly typed finite physical scalar or a
residual component before invariant closure.  What it cannot do is turn the
multiplicity-one orbit factor (0.1) into the rank-one multiplicity projector
of R-752.

---

## 4. Exact handoff

The three objects must remain distinct:

```text
independent word tracks + full flat orbit:
    optimal projection P_(e_N), diagonal 1/N;              FEASIBLE

one fixed payload translates + full flat orbit:
    cyclic recovery, diagonal 1;                           CLOSED NO

completed persistent copies J_wq + physical graph history:
    spectral multiplicity N is present, graph provenance missing; OPEN.
```

Therefore the surviving R-753 bridge must act on the actual completed
multiple-copy word sector and retain its multiplication/address history.  It
cannot identify those copies with a sparse set of powers of one scalar
payload and appeal only to word-time additive energy.  Direct endpoint AFS
or a physically typed diffuse `G_feat+cross-FER` construction remains
necessary, followed separately by `G_split`.

No full proof and no dynamical counterexample is known.
