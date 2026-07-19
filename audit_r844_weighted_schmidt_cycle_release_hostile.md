# R-849: hostile audit of the weighted Schmidt-cycle release attack

## 0. Verdict

**ACCEPTED UNCHANGED / SPHERICAL FRAMES, PURITY SPLIT, DEFECT DENSITY,
REPLICA GRID, ENTROPY SCOPE, AND BALANCED RANK TWO ALL PASS.**

The frozen R-844 bundle survives the requested independent hostile audit.
Its two pointwise frame identities have the correct Schmidt weights and the
literal packet operators have the same Koopman and conjugation conventions as
R-838.  The weighted crossed limit is an iterated, subsequently diagonalized
limit and equals `s^2 Tr(Theta^2)`, not zero.  Expanding the moving defect in
weak `L1` gives exactly the stated nonnegative carrier.  The replica grid
realizes both conditional readers, both same/cross Grams, the exact `1/N`
van-der-Corput rate, and all inherited diagonal time translates.

The two dynamical scope statements are also correct.  A countable diagonal
product of a mixing zero-entropy base is mixing and zero entropy.  A shift of
the independent row label instead has a nontrivial iid factor and positive
entropy.  Neither operation turns replica labels into separated scalar powers
of one base coordinate while retaining all the required properties.

Finally, the balanced rank-two table has

```text
s=1,       theta=(1/2,1/2),       purity=1/2,
```

and both its common and defect weighted energies are pointwise `1/2` on both
reverse arms.  R-844 correctly calls this a conditional-replica firewall, not
a same-one-`T` graph counterexample.  No primary repair is required.

The audited boundary is therefore

```text
spherical section laws + literal packet typing  -> exact total energy s^2;

nested reverse readers                          -> common energy s^2 purity;

replica polarization / van der Corput           -> retains that common core;

independent replica row = scalar power row       FALSE;

ordinary twofold mixing releases crossed trace  OPEN.
```

R-844/R-849 prove neither multiple mixing nor a graph-origin counterexample.

---

## 1. Frozen provenance

The audited primary bundle is frozen by
`weighted_schmidt_cycle_release_r844.sha256`:

```text
24dd922264732b47f3137c0cb1eccaba2997f5b6ffcdb5263e6fb3943ffa8b73
  r844_weighted_schmidt_cycle_release_attack.md

48128da1dafbb313ded6e804ee566ebbef0c8b4fb7646bb52d0ad537c4abeb0d
  verify_r844_weighted_schmidt_cycle_release_attack.py
```

The manifest itself has SHA-256

```text
4cce6097b7ee8ebb7bdce316811cfe5dafbc073f2f6305c6f255680599344627.
```

The manifest also pins the frozen R-838 primary and hostile audit, R-830,
and R-823.  Both the primary manifest and primary checker pass unchanged.
R-849 did not edit any R-844 primary artifact.

---

## 2. Spherical identities and literal operator conventions

Use the frozen Schmidt convention

```text
v(y,z)=sum_r sigma_r conjugate(phi_r(y)) psi_r(z),
<phi_r,phi_t>=<psi_r,psi_t>=delta_(r,t).                 (2.1)
```

Integrating the square first in `z` and first in `y` respectively gives

```text
int |v(y,z)|^2 dmu(z)=sum_r sigma_r^2 |phi_r(y)|^2,
int |v(y,z)|^2 dmu(y)=sum_r sigma_r^2 |psi_r(z)|^2.      (2.2)
```

Complete section privacy makes both left sides equal to
`s=||f||_2^2`.  Thus R-844's two spherical identities are exact almost
everywhere; no limit, phase choice, or pointwise orthogonality is being used.

With `d_j=b_j-a_j` and `U^n g=g compose T^n`, the packet definitions are

```text
Z_j=M_(U^(-b_j)f) U^(-d_j),
Y_j=M_(U^(-a_j)conjugate(f)) U^(d_j).                   (2.3)
```

The multiplication rule `U^n M_g=M_(U^n g)U^n` gives

```text
Z_j^*=U^(d_j)M_(U^(-b_j)conjugate(f))
     =M_(U^(-a_j)conjugate(f))U^(d_j)=Y_j,              (2.4)

Y_jZ_j=M_(U^(-a_j)|f|^2),
Z_jY_j=M_(U^(-b_j)|f|^2).                              (2.5)
```

Here `d_j-b_j=-a_j` and `-d_j-a_j=-b_j`; both signs and both conjugations
are correct.  Substitution of (2.2) at the translated point then gives

```text
sum_r sigma_r^2 |Z_j phi_r|^2=s|U^(-b_j)f|^2,
sum_r sigma_r^2 |Y_j psi_r|^2=s|U^(-a_j)f|^2.           (2.6)
```

After integration each side has weighted energy exactly `s^2`, for every
row, not merely asymptotically.  The hostile checker separately verifies
(2.4)--(2.6) on a genuinely complex finite cyclic model.

---

## 3. Purity and the nested crossed quantifier

R-838 supplies

```text
Z_j phi_r ->sigma_r psi_r weakly,
Y_j psi_r ->sigma_r phi_r weakly.                       (3.1)
```

For fixed `j`, first send `k` to infinity in the second packet of a crossed
Gram and only afterwards send `j` to infinity.  This gives

```text
lim_j lim_k <Z_j phi_r,Z_k phi_t>
 =sigma_r sigma_t delta_(r,t).                          (3.2)
```

The same formula holds on the `Y` arm.  Since there are finitely many
Schmidt entries, R-838's triangular selection chooses `k=k(j)` which both
approximates (3.2) and makes all six pairwise differences of the four literal
packet times escape.  R-844 preserves this order; it never substitutes a
synchronized weak limit.

Weighting the diagonal of (3.2) by `sigma_r^2` gives

```text
sum_r sigma_r^2 <Z_j phi_r,Z_(k(j))phi_r>
 ->sum_r sigma_r^4=s^2 p,

p=Tr(Theta^2)=sum_r theta_r^2,
theta_r=sigma_r^2/s.                                   (3.3)
```

Every `theta_r` is positive and sums to one.  Consequently, for `R>=2`,

```text
1/R<=p<1,                                               (3.4)
```

with equality on the left exactly for equal weights.  The total weighted
energy is `s^2`; hence the remaining energy is the strictly positive number
`s^2(1-p)`.  Formula (3.3) is an all-separated four-time same-sequence
correlation.  Sending it to the product value is the missing release, not an
application of assumed twofold mixing.

---

## 4. Weak `L1` defect density

Put

```text
D_(j,r)=Z_j phi_r-sigma_r psi_r,
q_j=sum_r sigma_r^2 |D_(j,r)|^2.                        (4.1)
```

For a fixed bounded test `h`, expand `int h q_j`.  The packet-square term is

```text
int h sum_r sigma_r^2|Z_jphi_r|^2
 =s int h U^(-b_j)|f|^2 ->s^2 int h                    (4.2)
```

by ordinary twofold mixing.  Each cross term is legal because weak `L2`
convergence of `Z_jphi_r` may be tested against the fixed `L2` function
`conjugate(h)psi_r` (with the harmless conjugation adjusted to the inner
product convention).  The two cross copies contribute
`-2 sum_r sigma_r^4|psi_r|^2`, while the fixed common square contributes one
copy back.  Therefore

```text
q_j ->s^2-sum_r sigma_r^4|psi_r|^2                     (4.3)
```

weakly in `L1` against `L-infinity`.  Boundedness of the finite Schmidt
catalogue and of `f` gives the required uniform `L1` control.

The limit in (4.3) is pointwise nonnegative, since

```text
sum_r sigma_r^4|psi_r|^2
 <=s sum_r sigma_r^2|psi_r|^2=s^2.                     (4.4)
```

Its integral is `s^2-sum_r sigma_r^4=s^2(1-p)`, agreeing with the Hilbert
norm calculation.  The dual `Y` formula is identical with `phi` in place of
`psi`.  Thus no hidden sign contradiction is present in the defect carrier.

---

## 5. Exact conditional-replica Grams and van der Corput

On independent arrays `(Y_j)` and `(Z_k)`, put

```text
F_(j,k)=v(Y_j,Z_k),
A_(j,r)=F_(j,0)phi_r(Y_j),
B_(k,r)=conjugate(F_(0,k))psi_r(Z_k).                   (5.1)
```

The conjugation in the second arm is essential.  Direct Schmidt integration
gives

```text
E[A_(j,r)|Z_0]=sigma_r psi_r(Z_0),
E[B_(k,r)|Y_0]=sigma_r phi_r(Y_0).                       (5.2)
```

For the same `A` row, integrate `|v(y,z)|^2` in `z` and then use
orthonormality of the `phi` family.  For distinct rows, condition on `Z_0`
and use independence plus (5.2).  This proves

```text
<A_(j,r),A_(j,t)>=s delta_(r,t),
<A_(j,r),A_(k,t)>=sigma_r^2 delta_(r,t),  j!=k.          (5.3)
```

The same proof, with the integration order reversed, gives the two `B`
identities.  The pointwise spherical identities also give

```text
sum_r sigma_r^2|A_(j,r)|^2=s|F_(j,0)|^2,
sum_r sigma_r^2|B_(k,r)|^2=s|F_(0,k)|^2.                (5.4)
```

Let `Delta_j=A_j-(sigma_r psi_r(Z_0))_r`.  Conditional independence and
zero conditional means make distinct defects orthogonal, including all
coordinate polarizations.  Their weighted squared norm is

```text
||Delta_j||_(2,sigma)^2=s^2-sum_r sigma_r^4.            (5.5)
```

It follows exactly that

```text
||N^(-1)sum_(j=1)^N Delta_j||_(2,sigma)^2
 =[s^2-sum_r sigma_r^4]/N.                              (5.6)
```

Thus row averaging removes only the orthogonal defects.  The packet average
converges strongly to the nonzero common reader, whose weighted energy is
`sum_r sigma_r^4`.  R-844's wording and its `1/N` rate are correct.

For a finite time window, conditioning on the root path still leaves the
different base points `Y_j` independent.  Therefore every replica identity
which follows from the assumed complete section law persists after any
common diagonal time translate.  This is an inherited identity statement,
not a claim that the replica index is a time power.

---

## 6. Diagonal product and horizontal-shift entropy

Let `T^(infinity)` apply `T` to every coordinate of the two independent
arrays.  If `T` is mixing, correlations of cylinder functions under
`T^(infinity)` reduce to correlations in a finite Cartesian power of `T` and
therefore converge to products.  Cylinder functions are dense in `L2`, so
`T^(infinity)` is mixing.

For entropy, let `F_n` be the factor generated by the first `n` coordinates.
It is a finite product of zero-entropy transformations and hence has entropy
zero.  These factors increase to the full product sigma algebra.  The standard
increasing-factor formula gives

```text
h(T^(infinity))=sup_n h(T|F_n)=0.                        (6.1)
```

This proves exactly the zero-entropy conclusion needed in R-844; no finite
positive entropy is being hidden in the infinite product.

By contrast, extend the row labels to `Z` and shift `Y_j` to `Y_(j+1)`.
For every nontrivial finite base partition `alpha`, the name
`(alpha(Y_j))_(j in Z)` is iid.  It is a factor of the horizontal shift and
has entropy `H(alpha)>0`.  Composing the horizontal shift with the diagonal
base action does not remove this independent label factor.  Therefore the
direct consecutive-row implementation cannot have zero entropy.  This says
nothing about a sparse scalar-power selection from one zero-entropy orbit,
which R-844 correctly leaves open.

---

## 7. Balanced rank-two constants

For the R-823 table, `G` is uniform on the four signed coordinate vectors
and `H` is uniform on the four sign corners.  Hence

```text
E(GG^T)=(1/2)I_2,       E(HH^T)=I_2.                    (7.1)
```

With `phi=sqrt(2)G`, `psi=H`, and
`sigma_1=sigma_2=1/sqrt(2)`, both families are orthonormal,
`s=1`, and

```text
v(y,z)=G_y^T H_z=B(y,z) in {+1,-1}.                    (7.2)
```

Thus `theta=(1/2,1/2)` and `p=1/2`.  Since
`B(y,z)G_y` is the coordinate projection of `H_z` onto the signed axis
`G_y`, direct subtraction gives

```text
(1/2)sum_r |B phi_r-2^(-1/2)psi_r|^2=1/2.              (7.3)
```

Similarly, `B(y,z)H_z-G_y` is the other signed coordinate and

```text
(1/2)sum_r |B psi_r-2^(-1/2)phi_r|^2=1/2.              (7.4)
```

The common readers in (7.3)--(7.4) also have weighted energy `1/2` at every
state.  Thus the claimed half/half split is pointwise on both arms, not just
an integrated or weak-limit assertion.  The exhaustive hostile checker
verifies every state, both conditional means, both same/cross Grams, and the
replica-average rate.

The iid time lift of this table has complete process privacy and positive
entropy.  The diagonal grid inherited from a hypothetical zero-entropy base
has zero entropy but independent row labels.  These are two different scope
stresses; neither is a literal scalar-power graph counterexample.

---

## 8. Hostile scope ledger

```text
two Schmidt spherical identities:                           PASS

Z/Y adjoint, product, sign, and conjugation conventions:    PASS

weighted same-row energy exactly s^2:                       PASS

nested/diagonal crossed energy s^2 Tr(Theta^2):              PASS

purity bounds 1/R<=p<1:                                     PASS

weak L1 defect expansion and pointwise nonnegativity:        PASS

both exact conditional-replica arms and pointwise frames:    PASS

orthogonal-defect van-der-Corput rate 1/N:                   PASS

countable diagonal product mixing and zero entropy:          PASS

horizontal iid row shift has positive entropy:               PASS

balanced rank-two common/defect energies pointwise 1/2:      PASS

replica grid has literal one-coordinate scalar-power origin: FALSE

ordinary twofold mixing releases the four-time purity core:  OPEN

G_graph-origin-Schmidt-cycle-release:                        OPEN

multiple mixing theorem:                                    OPEN

same-one-T graph-origin counterexample:                      NONE.
```

The exact gain of R-844 is therefore a sharper energy ledger, not a release
theorem.  The remaining attained finite-rank obstruction is still the
compression of independent-looking replica rows into pairwise-separated
scalar powers of one transformation.
