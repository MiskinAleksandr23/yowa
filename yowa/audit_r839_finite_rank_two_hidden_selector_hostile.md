# R-846: hostile audit of the finite-rank two-hidden-selector attack

## 0. Verdict

**ACCEPTED UNCHANGED / SWITCH-RANK ENTROPY, MIXED-FOURIER FIREWALL,
TWO-STAGE HAAR EXCLUSION, AND ADJACENT-PHASE REDUCTION ALL PASS.**

R-839 correctly sharpens the non-Latin rank-two branch without claiming to
close it.  Its finite-window switch space acts freely on the decoded sign
cube and gives the stated entropy lower bound.  Its Fourier conclusion stops
exactly at coordinate frequencies `0,+/-1`; the displayed strictly positive
law really has an invisible mixed `(2,1)` mode.  The decomposition
`D=2C+E` and both conditional-entropy identities are exact.  If the hidden
parity `E` is private as a complete process, two successive common-Haar-coset
arguments exclude the branch under mixing and zero entropy.  Finally, one
fixed adjacent phase along the same attained graph rows would expose a
centered rank-one tensor and invoke R-823.

The hostile audit found no required primary repair.  The accepted boundary is

```text
positive asymptotic antipodal switch rank  -> positive entropy;

complete sign privacy                       -/-> selector +2 invariance;

private hidden parity + mixing + h=0        -> trivial selectors;

one fixed adjacent attained phase           -> forbidden rank one;

mixing alone -> switch richness/private E/adjacent phase: OPEN.
```

Thus the finite-valued circulant rank-two attained branch and the literal
same-one-`T` graph-origin gate remain open.  R-839/R-846 prove neither
multiple mixing nor a graph-origin counterexample.

---

## 1. Frozen provenance

The audited primary bundle is frozen by
`finite_rank_two_hidden_selector_r839.sha256`:

```text
e0b20df7b9659327007fe1c5ad69a12909fd254e1e783d6ebdb6ca32b24e0d52
  r839_finite_rank_two_hidden_selector_attack.md

f9e9c3c99b198b744c7b3373e2fba486377785b8b9c0e1039df535a4e8e93362
  verify_r839_finite_rank_two_hidden_selector_attack.py
```

The manifest itself has SHA-256

```text
0fe951f0a3d5e2af4de8acc45037bf8809074c9a20e01cf24724d5f4252f2776.
```

The primary also pins the audited R-834 selector-process bundle, R-823's
attained rank-one theorem, and R-487's compact-abelian entropy input.  R-846
did not edit any R-839 primary artifact.

---

## 2. Switch masks and the entropy-rate quantifier

For a finite window `F`, a mask lies in the genuine binary vector space
`F_2^F`, while selector words lie in `(Z/4Z)^F`.  If both `i` and
`i+2delta` occur in the row-word support, then

```text
kappa_(i+2delta)(j)=(-1)^delta kappa_i(j).                (2.1)
```

Complete section privacy says that the two pushforwards in (2.1) are both
`R_F`.  Therefore `R_F` is invariant under the sign mask `delta`.  The
column-supported version is identical.  Invariance is stable under
composition, so it holds for the span

```text
L_F=span_F2(D_F^I union D_F^J).                           (2.2)
```

No closure or almost-everywhere issue is hidden here: all alphabets and the
window are finite, and support means positive mass.

The action of `L_F` on `{+/-1}^F` is free.  A nonzero mask changes at least
one sign, so every orbit has exactly `2^dim L_F` elements.  An invariant law
is uniform conditional on its orbit, whence the exact decomposition

```text
H(R_F)=H(orbit(R_F))+dim(L_F) log 2                       (2.3)
```

and the claimed lower bound follows.

For `F_N=[0,N)`, stationarity of the finite-alphabet process gives the
ordinary limit

```text
H(K_[0,N))/N -> h(K).                                    (2.4)
```

Since every term on the left dominates
`dim(L_[0,N))/N log 2`, taking a limsup on the latter side is legal:

```text
h(K)>=limsup_N dim(L_[0,N))/N log 2.                     (2.5)
```

Thus `h(K)=0` forces normalized switch rank to converge to zero.  If all
coordinate unit masks occur, the sign action is transitive on the entire
cube, so every finite output word has mass `2^(-|F|)` and the complete
output is iid fair.  R-839 correctly keeps the key converse open: mixing
does not by itself put any homoclinic single-site pair into selector-word
support.

---

## 3. Exact Fourier scope and the mixed `(2,1)` firewall

With `chi(t)=i^t`, both coefficients in

```text
s(t)=((1-i)/2)chi(t)+((1+i)/2)chi(t)^(-1)                (3.1)
```

are nonzero.  A multilinear output moment indexed by `E subset F` therefore
contains exactly the selector characters with coordinates `+1` or `-1` on
`E` and zero off `E`.  Under full row-word support, complete privacy makes
this moment constant on every `i in (Z/4Z)^F`; Fourier uniqueness then kills
every nonconstant coefficient in precisely that family.  Taking all `E`
gives

```text
Qhat(k)=0 when k!=0 and every k_n lies in {0,+/-1}.       (3.2)
```

It gives no equation with a coordinate frequency `2`.  Squaring an output
sign supplies only the constant `1`, not the parity character
`chi(2J_n)`.

For the R-839 two-site law

```text
q(j_1,j_2)=1/16[1+epsilon (-1)^(j_1) Re(i^(j_2))],
0<epsilon<1,                                             (3.3)
```

the perturbation takes values in `{-epsilon,0,+epsilon}`.  Hence the law is
strictly positive and both one-site marginals are uniform.  Its nonconstant
Fourier support is `(2,+1)` and `(2,-1)`.  Indicators of the two decoded
signs are spanned by `1`, the two signs, and their product; direct character
orthogonality makes the perturbation invisible to all four functions after
every row translation.  Consequently the translated decoded pair is
exactly iid fair.  Meanwhile translation of the second selector coordinate
by `2` changes the sign of the perturbation, so the selector law is not
invariant.

This is a valid finite-window obstruction to a false invariance lift.  It is
not asserted to be a consistent stationary, mixing, or zero-entropy process.

---

## 4. The bit ledger and the conditional entropy identities

For the canonical representative `D in {0,1,2,3}`, define

```text
C=floor(D/2),             E=D mod 2.                     (4.1)
```

Then `D=2C+E mod 4` uniquely, and the half-circle code is
`K=(-1)^C`.  On every finite window, after conditioning on `(I_F,C_F)`,
the maps

```text
J_F -> E_F,              J_F=I_F+2C_F+E_F mod 4          (4.2)
```

are inverse bijections.  Since `I_F` and `J_F` are independent and complete
privacy makes `C_F` independent of each selector window,

```text
H(E_F|I_F,C_F)
 =H(J_F|I_F,C_F)
 =H(I_F,J_F)-H(I_F,C_F)
 =H(J_F)-H(C_F).                                        (4.3)
```

The symmetric identity with `I` and `J` exchanged follows the same way.
Both right sides are nonnegative.  At zero entropy their normalized rates
vanish, but the unnormalized quantities may grow sublinearly; R-839 makes no
invalid cancellation from zero rate.

Writing `I=2X+A` and `J=2Y+B` gives the symbolwise identities

```text
E=A+B,
C=X+Y+A(1-B)                    mod 2.                   (4.4)
```

Only `C`, not `E`, is automatically private.

---

## 5. Private `E`: two legal Haar exclusions

Assume now that the complete process `E=A+B` is independent of `A` and,
separately, of `B`.  The selector independence already gives
`A independent B`, so the three path-group variables in
`(Z/2Z)^Z` are pairwise independent and obey an exact sum relation.  R-823's
common-Haar-coset lemma applies without a same-law assumption: their laws
are Haar measures on three cosets of one closed subgroup `L`.

Stationarity makes `L` shift invariant and makes the shift affine on every
coset.  A coset process is a factor of a mixing zero-entropy selector
process.  Taking two independent copies of one coset process and subtracting
them exposes `(L,Haar,shift)` as a factor of its Cartesian square.  It is
therefore mixing and zero entropy.  R-487's compact metrizable abelian
entropy theorem forces `L` to be trivial.  Stationarity then makes `A` and
`B` deterministic constant paths.

With those constants fixed, (4.4) reduces to

```text
C=X+Y+constant mod 2.                                   (5.1)
```

The high bits `X,Y` are independent factors of the independent selectors.
Because complete privacy makes `C` independent of the full `I` path and of
the full `J` path, it makes `C` independent of `X` and of `Y`.  The same
Haar-coset/difference-factor argument applies a second time and forces
`X,Y,C` to be constant.  Hence both selector processes are trivial; a
centered finite coefficient field would be zero.

The mixing hypothesis is essential.  In the R-834 period-eight firewall,
`E` is in fact independent of both parity paths and its Haar subgroup is
nontrivial and periodic.  That model has entropy zero but is not mixing, so
it confirms rather than contradicts the exact scope of the argument.

---

## 6. Adjacent phase and rank-one typing

Let

```text
B(i,j)=s(j-i),             B'(i,j)=s(j-i-1).             (6.1)
```

The four-symbol table gives

```text
-B(i,j)B'(i,j)=(-1)^(j-i)=(-1)^i(-1)^j.                 (6.2)
```

Thus the product matrix is the outer product of the two parity signs and
has real Schmidt rank one.  If the selector one-time marginals are uniform
on `Z/4Z`, each parity factor has mean zero and norm one, so (6.2) is a
nonzero centered remote top tensor.

Suppose both `B` and `B'` were fixed bounded attained decoders along the
same separated graph rows.  Their two `L2` approximation errors and uniform
bounds imply `L2` convergence of the product decoder.  The row separation
and ordinary twofold mixing make the root-side product centered, matching
the centered tensor in (6.2).  It therefore satisfies R-823's attained
rank-one hypotheses and is impossible when the source is mixing with zero
entropy.

The hypothesis is deliberately stronger than equality of section laws.
One needs the joint pair `(K,K')` on the same rows to multiply them.  The
six actual reroot identities have moving outputs `U^(-a_j)f` and
`U^(-b_j)f`; they do not supply a fixed adjacent phase.  Hence
`G_graph-origin-adjacent-coarse-phase` remains open.

---

## 7. Hostile scope ledger

```text
switch-mask space/invariance and free orbit entropy:        PASS

stationary entropy limit and limsup direction:               PASS

Fourier frequencies 0,+/-1 only:                            PASS

strictly positive mixed-(2,1) finite-window firewall:        PASS

D=2C+E, bit carries, and both entropy identities:            PASS

private-E first Haar reduction on parity paths:              PASS

private-E second Haar reduction on high-bit paths:           PASS

adjacent phase product is centered rank one under fair marginals: PASS

period-eight firewall: entropy zero and nonmixing:            PASS

iid endpoint: mixing and positive entropy:                   PASS

mixing -> switch richness or private E:                      OPEN

literal graph origin -> fixed adjacent phase:                OPEN

mixing zero-entropy coarse-code process construction:        NONE

multiple mixing theorem:                                    OPEN

graph-origin counterexample:                                 NONE.
```
