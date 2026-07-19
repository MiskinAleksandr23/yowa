# Hostile audit of R-781: antidiagonal midpoint graph release

## 0. Verdict

**PASS after two material corrections and one quantitative scope repair.**

The audited package now correctly isolates, but does not solve, the
fixed-payload antidiagonal midpoint gate.  Its exact midpoint gauge,
orientation rule, tensor Blum--Hanson calculation, Hilbert--Schmidt
sufficient lemma, compact-secret projection, complement tree, translated
cycles, typed stationary stresses, and `3/32` arithmetic are valid.

The hostile pass found the following defects in the pre-audit primary and
required them to be repaired before freezing.

1. **Role/payload typing.**  The old four-sign model called `X` and `Y` two
   dynamical roles but also used them as two observables in one symmetric
   tensor payload; adjoining unnamed dummies did not make those two uses
   compatible with one common role alphabet.  Section 6.1 now uses three
   literal copies of `Omega_0={-1,1}^2`, common observables
   `f(a,b)=a,g(a,b)=b`, and

   ```text
   S(X,Y)=(X_1Y_2+X_2Y_1)/2.
   ```

   This is an actual symmetric R-733-type pair payload, not a
   role-dependent shorthand.
2. **Actual-reader overclaim.**  The old Section 7 called the actual
   graph-cluster reader non-Schatten.  The registered information proves
   only that no Schatten bound is available.  `Q=I` is an abstract firewall
   showing that the soft axioms permit a non-Schatten reader; it says
   nothing decisive about the actual graph-origin `Q`.  The primary now
   states exactly this weaker conclusion.
3. **Stagewise channel constants.**  A finite mixing-channel formula does
   not by itself give a uniform unweighted Bessel bound on the literal
   complement packet, which contains bounded differences.  The repaired
   Section 4.2 explicitly assumes depth-uniform Bessel/Gram control.  A
   merely finite-row constant `C_d` closes the normalized complement trace
   only if `C_d=o(N_d)` and gives the literal R-774 square-sum gate when
   `C_d=O(1)`.

With these corrections, the exact surviving assertion remains
`G_antidiagonal-midpoint-graph-release`.  The package proves neither the
universal multiple-mixing implication nor a graph counterexample.

---

## 1. Midpoint gauge and orientation

For

```text
C_d=sum_(ell<d)3^ell,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
k=M_d-s,
t=C_d-s,
```

direct substitution gives

```text
s=M_d-k,
t=M_d+k+epsilon_d,
t-s=2k+epsilon_d.
```

All exponents are integral.  One common physical shift by `-M_d` sends

```text
(U^s f)(U^t g)
 ->(U^(-k)f)(U^(k+epsilon_d)g).
```

Covariance `QU^n=V^nQ` and simultaneous unitary translation of both slots
in the marked inner product give

```text
<m,|QK_(s,t)xi|^2>
 =<V^(-M_d)m,|QA_k^xi|^2>.
```

Thus the mark is the common midpoint mark `V^(-M_d)m`, not the old
edge-dependent mark `V^(-s)m`.  Conversely, the two factors inside `A_k`
move in opposite directions, so this is not the one-orbit R-780 family.

Endpoint reversal sends `k` to `-k-epsilon_d`.  For the symmetric payload,
commutativity gives

```text
S_(-k-epsilon_d)(f,g)=S_k(f,g).
```

There is no orientation sign and no `00/11` reader cancellation.  The
mirror-tail gate of R-779 remains independent of this identity.

---

## 2. Tensor Blum--Hanson and the diagonal firewall

For `W=U^(-1) tensor U`, mixing of `U` implies mixing of `W`, and

```text
U^(-k)f tensor U^(k+epsilon)g
 =W^k(f tensor U^epsilon g).
```

On a complement matching, `J=N/2`, `P=binom(N,2)`, and the critical weights
are `alpha=P^(-1/2)`.  Hence

```text
sum alpha=J/sqrt(P)->1/sqrt(2),
max alpha=P^(-1/2)->0.
```

For distinct integral indices, each index has at most `2L+1` neighbors at
distance at most `L`.  The near part of the squared norm is bounded by

```text
(2L+1)(max alpha)(sum alpha)||v||^2,
```

and the far part tends to zero by mixing.  This proves the coherent tensor
average for a centered tensor vector and for a fixed finite-projective sum.

It cannot be pushed through physical multiplication: diagonal evaluation
has no bounded map from `L2(mu times mu)` to `L2(mu)` on a nonatomic space.
Moreover the target is the sum of individual quadratic diagonals, not the
square of the coherent average.  The coefficient is

```text
<A_k,B_dA_k>,
B_d=Q^*M_(V^(-M_d)m)Q.
```

The actual `B_d` is only known to be bounded.  No identity `QQ^*=I` is
available, and neither compactness nor noncompactness of the actual reader
is proved.  The example `Q=I` only refutes an implication from the abstract
Markov/covariance axioms to a Schatten bound.  Centering causes no abstract
rescue: with `m=1_E-1_(E^c)` and orthonormal inputs supported on `E`, every
diagonal equals one.

---

## 3. Hilbert--Schmidt and finite-channel branches

Let `Z_d e_k=A_k`.  If the family has Bessel bound `C_A`, then
`||Z_d||^2<=C_A`.  For Hilbert--Schmidt `B_d`,

```text
sum_k|<A_k,B_dA_k>|^2
 <=||Z_d^*B_dZ_d||_(S_2)^2
 <=||Z_d||^4||B_d||_(S_2)^2
 <=C_A^2 C_B^2.
```

The first inequality is the fact that the diagonal of an HS matrix is in
`ell2`; the second is the two-sided ideal inequality.  This branch is exact
and sufficient, but its HS premise is not supplied by graph-WOT
provenance.

Likewise, a fixed finite physical channel formula is useful only together
with a uniform Bessel bound for the resulting centered-square family.  If
that bound is `C_sq`, the common midpoint mark gives

```text
sum_k|<V^(-M_d)m,|QA_k|^2>|^2<=C_sq||m||_2^2.
```

Qualitative mixing alone proves the critically weighted coherent
Blum--Hanson average, not this unweighted Bessel estimate.

---

## 4. Compact/eigen-secret projection

Let `E_0` be conditional expectation from an invariant joining to its
mixing marked marginal.  It intertwines the diagonal joining Koopman
operator with the marginal Koopman operator.  Therefore a joining
eigenfunction `Z` with eigenvalue `lambda` satisfies

```text
V E_0Z=lambda E_0Z.
```

A mixing marginal has no nonconstant eigenfunctions.  Thus `E_0Z=0` for
`lambda!=1` and is constant for `lambda=1`; either way a centered marginal
mark pairs to zero.  Taking closed spans gives the same conclusion for the
compact part of the joining representation.  This argument does not say
that the secret is absent from the joining, does not require the joining to
be ergodic, and does not control its weakly mixing or singular-continuous
part.

---

## 5. Complement tree and translation cycles

Embedding the depth-`d` word set as the newest-zero half of depth `d+1`,
the new complement matching attaches exactly one new vertex to each old
vertex.  The union through depth `d` has `2^d` vertices and `2^d-1` edges
and is connected, hence is a tree.  Root sign plus all edge characters
determine all vertex signs bijectively, so the selected edge Walsh
characters are jointly independent.

Stationarity adds translated copies.  For gaps `g,h`, the four edges of a
parallelogram have symmetric difference zero, so their pair characters
multiply to one.  These cycles forbid modeling every translated edge by a
fresh coordinate, but they do not imply decay: a common slope satisfies all
cycles.  Bringing all four translated readers into one licensed graph-WOT
chart is precisely additional origin information.

---

## 6. Typed proper-role stress and the `3/32` check

The corrected coupling has three identical role alphabets.  With

```text
S=(X_1Y_2+X_2Y_1)/2,
beta(1)=1,
beta(-1)=1/2,
dlambda/dlambda_0=1+beta(M)ZS,
```

`S` takes values `-1,0,1`; hence the density is in `[0,2]`.  Deleting either
remote role kills both terms of `S`, and deleting the source kills `Z`, so
every proper grouped-role marginal is the product marginal.  No dummies or
role-specific observable identifications remain.

The two Walsh terms in `S` are orthogonal and `E[S^2]=1/2`.  Consequently

```text
Q(S)=beta(M)Z/2,
E[M|Q(S)|^2]
 =(1/2)(1/4)-(1/2)(1/16)
 =3/32.
```

The source-internal caveat is real: deleting only `M` leaves density
`1+(3/4)ZS`.  In particular `E[ZS]=3/8`.  Deleting `M` is not deletion of
the entire source role.  Replacing the perturbation by the full six-sign
parity makes every proper internal-variable marginal product but is
orthogonal to `S`, so its marked response is zero.

Identity actions make the same response occur for every depth and every
edge, and orientation symmetry is literal.  They are also the exact defect:
the model has nonmixing marginals and is not a graph-WOT counterexample.

---

## 7. Slope stress and its defect

In the separate slope model,

```text
U(A,R,S)=(A,RA,SA)
```

and density `1+rho(M)BRS` is invariant because `(RA)(SA)=RS`.  The fixed
symmetric payload satisfies

```text
K_(s,t)xi=RS A^(s+t),
QK_(s,t)xi=rho(M)B A^(s+t).
```

Thus all complement edges at one depth share the same slope phase, all
translated pair-character cycles hold, and the marked square is again
`3/32`.  But source and remote share the invariant sign `A` literally:
their `A` coordinates agree with probability one instead of the product
value `1/2`.  This is an improper source--remote face.  It cannot be merged
with the proper-role identity stress, and it is not mixing graph
provenance.

---

## 8. Exact scope of the open gate

`G_antidiagonal-midpoint-graph-release` concerns one actual previsible,
fully typed, same-`T` graph-WOT full-top term after all outer choices have
been frozen.  It asks for one of:

1. a uniform antidiagonal square-reader/Bessel bound;
2. release of the same marked mass, with gauge and weight intact, to a
   licensed proper-face, collision, compact/common-root, or reader-last
   endpoint; or
3. a completely typed R-779 `P/Q` mirror-tail transfer.

The soft stationary models refute weaker statements based only on
positivity, covariance, proper grouped-role faces, chronology, or local
PSD.  They do not refute the graph-origin gate.  Conversely, tensor
Blum--Hanson and compact-secret projection do not prove the gate.  The
status is therefore exactly **OPEN**.

## Frozen audited primary

```text
r781_antidiagonal_midpoint_graph_release_attack.md
verify_r781_antidiagonal_midpoint_graph_release_attack.py
antidiagonal_midpoint_graph_release_attack_r781.sha256
```

