# R-844: weighted Schmidt energy isolates a positive purity core but does not release it

## 0. Verdict

**EXACT WEIGHTED PURITY SPLIT / CONDITIONAL-REPLICA GRID FIREWALL /
CONSTANT-MODULUS BALANCED RANK TWO STILL OPEN AT THE GRAPH-ORIGIN GATE.**

Retain the zero-entropy mixing attained branch and the bounded orthonormal
Schmidt presentation from R-838:

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y)) psi_r(z),

s=||f||_2^2=sum_r sigma_r^2,
theta_r=sigma_r^2/s,       Theta=diag(theta_1,...,theta_R),

Z_j phi_r ->sigma_r psi_r weakly,
Y_j psi_r ->sigma_r phi_r weakly,                         (0.1)
```

where `R>=2`, every coefficient is bounded and centered, and every
`theta_r` is positive with sum one.  Complete section privacy supplies the
two exact spherical identities

```text
sum_r sigma_r^2 |phi_r(y)|^2=s,
sum_r sigma_r^2 |psi_r(z)|^2=s                            (0.2)
```

almost everywhere.  These identities make the graph packet energy much
more rigid than the unweighted Gram ledger:

```text
sum_r sigma_r^2 |Z_j phi_r|^2=s |U^(-b_j)f|^2,
sum_r sigma_r^2 |Y_j psi_r|^2=s |U^(-a_j)f|^2             (0.3)
```

pointwise and for every row `j`.

The gain of (0.3) is an exact purity split.  With

```text
p=Tr(Theta^2)=sum_r theta_r^2,
```

the weighted same-row energy is exactly `s^2`, whereas the nested crossed
core is

```text
sum_r sigma_r^2 <Z_j phi_r,Z_k phi_r>
   ->sum_r sigma_r^4=s^2 p.                              (0.4)
```

Thus

```text
1/R<=p<1,
common weighted energy=s^2 p,
wanderer weighted energy=s^2(1-p)>0.                     (0.5)
```

The new scalar is strictly smaller than the same-row energy, but it is
also strictly positive.  It therefore does not give the desired product
release.

There is an exact common-plus-wanderer firewall which preserves both
spherical identities, both reverse conditional readers, the pointwise
weighted packet identities, all row translations, and every conditional
replica polarization.  Take countably many independent copies `(Y_j)` and
`(Z_k)` of the base and put

```text
F_(j,k)=v(Y_j,Z_k).
```

Fix the root column `Z_0` and root row `Y_0`, and define

```text
A_(j,r)=F_(j,0) phi_r(Y_j),                    j>=1,
B_(k,r)=conjugate(F_(0,k)) psi_r(Z_k),         k>=1.      (0.6)
```

Conditionally on `Z_0`, the `A_j` are independent replicas with common
mean `(sigma_r psi_r(Z_0))_r`; conditionally on `Y_0`, the `B_k` are
independent replicas with common mean `(sigma_r phi_r(Y_0))_r`.  Hence,
exactly rather than asymptotically,

```text
<A_(j,r),A_(j,t)>=s delta_(r,t),
<A_(j,r),A_(k,t)>=sigma_r^2 delta_(r,t),       j!=k,

<B_(j,r),B_(j,t)>=s delta_(r,t),
<B_(j,r),B_(k,t)>=sigma_r^2 delta_(r,t),       j!=k,      (0.7)
```

and both versions of (0.3) hold pointwise.  The conditional defects are
orthogonal between distinct rows, so van der Corput averages converge
strongly to the nonzero common reader; averaging isolates the purity core
instead of killing it.

The balanced rank-two secret from R-823 saturates this firewall with

```text
|f|=|v|=1,       theta_1=theta_2=1/2,       p=1/2.        (0.8)
```

In that model both the common and defect weighted energies are pointwise
equal to `1/2`.  Thus even constant modulus, equal Schmidt weights, both
pointwise frames, and both reverse arms do not close the release by a
trace, purity, conditional-expectation, or van der Corput argument.

The grid can be equipped with the diagonal product transformation.  If
the base `T` is mixing and has zero entropy, its countable product is again
mixing and has zero entropy; every shifted identity above remains exact.
What the grid deliberately lacks is the literal graph-origin typing:
different packet rows use independent coordinates `Y_j`, not scalar
powers `T^(-d_j)Y` of one coordinate.  The explicit iid balanced lift has
all complete process laws but positive entropy.  Neither construction is
a graph counterexample.

Consequently the residual remains

### `G_graph-origin-Schmidt-cycle-release`

The weighted attack sharpens it as follows: one must use the fact that all
conditionally replicated rows in (0.6) are compressed, in the actual
problem, into scalar-power packets of one transformation.  The spherical
identities, purity gap, conditional readers, zero entropy, mixing of the
ambient replica grid, and all ordinary time translations do not by
themselves perform that compression or release its positive common core.

---

## 1. The two pointwise weighted frame identities

From the two section second moments,

```text
int |v(y,z)|^2 dmu(z)=s,
int |v(y,z)|^2 dmu(y)=s,                                 (1.1)
```

and orthonormality of the Schmidt families,

```text
int |v(y,z)|^2 dmu(z)
 =sum_r sigma_r^2 |phi_r(y)|^2,

int |v(y,z)|^2 dmu(y)
 =sum_r sigma_r^2 |psi_r(z)|^2.                          (1.2)
```

This proves (0.2).  No limiting argument and no choice of Schmidt phases
is involved.

Recall the literal packet formulae

```text
(Z_j phi_r)(x)=f(T^(-b_j)x) phi_r(T^(-d_j)x),
(Y_j psi_r)(x)=conjugate(f(T^(-a_j)x)) psi_r(T^(d_j)x),

d_j=b_j-a_j.                                             (1.3)
```

Substituting (0.2) at the translated point gives (0.3) exactly.  In
particular,

```text
sum_r sigma_r^2 ||Z_j phi_r||_2^2=s^2,
sum_r sigma_r^2 ||Y_j psi_r||_2^2=s^2                    (1.4)
```

for every `j`.  This is stronger than the asymptotic unweighted same-row
Gram in R-838.

For the nested crossed order of R-838,

```text
<Z_j phi_r,Z_k phi_t> ->sigma_r sigma_t delta_(r,t),
```

first `k` and then `j`.  Weighting the diagonal by `sigma_r^2` gives
(0.4).  The same calculation applies to the `Y` arm.  Since `(theta_r)`
is a full-support probability vector and `R>=2`, Cauchy--Schwarz and
strict positivity give

```text
1/R<=sum_r theta_r^2<1.                                  (1.5)
```

The lower endpoint occurs exactly for equal Schmidt weights.  Therefore
the balanced rank-two value `p=1/2` is already the smallest possible
purity in rank two; the weighted common core cannot be made zero at fixed
finite rank.

---

## 2. Common and wanderer energy

Put

```text
D_(j,r)=Z_j phi_r-sigma_r psi_r.                         (2.1)
```

The weak reader says `D_(j,r)->0` weakly.  Combining that reader with the
same-row Gram gives

```text
<D_(j,r),D_(j,t)> ->(s-sigma_r^2)delta_(r,t).            (2.2)
```

In the legal nested crossed order, the defect cross Gram tends to zero.
Consequently

```text
sum_r sigma_r^2 ||D_(j,r)||_2^2
 ->s^2-sum_r sigma_r^4=s^2(1-p).                         (2.3)
```

The pointwise identity describes where this nonzero energy can go.  Let

```text
q_j=sum_r sigma_r^2 |D_(j,r)|^2.
```

Testing against fixed bounded functions, ordinary mixing of the translate
`|f|^2` and weak convergence in (0.1) give

```text
q_j -> s^2-sum_r sigma_r^4 |psi_r|^2                    (2.4)
```

weakly in `L^1` against `L^infinity`.  The limiting density is
nonnegative for the elementary pointwise reason

```text
sum_r sigma_r^4 |psi_r|^2
 <=s sum_r sigma_r^2 |psi_r|^2=s^2.                     (2.5)
```

Thus (2.4) supplies no sign contradiction.  The dual defects

```text
E_(j,r)=Y_j psi_r-sigma_r phi_r
```

have the identical ledger with `phi` in place of `psi`.

This also explains why a direct van der Corput attack stalls.  After a
standard further diagonal selection, distinct defect rows can have
arbitrarily small pairwise inner products, so their Cesaro averages can
vanish.  The packet averages then converge to the fixed common vectors
`sigma_r psi_r`, not to zero.  The positive number `s^2p` is exactly the
energy which van der Corput cannot remove.

---

## 3. The conditional-replica grid

The preceding split is not merely compatible with an abstract positive
Gram.  It has a canonical pointwise realization made from the section law
itself.

On

```text
Omega=(product_(j>=0) X_j) times (product_(k>=0) X_k)
```

take independent base-distributed variables `(Y_j)` and `(Z_k)` and set

```text
F_(j,k)=v(Y_j,Z_k).                                      (3.1)
```

Only the two independent base arrays are used.  Define `A,B` by (0.6).
For fixed `z`, Schmidt orthonormality gives

```text
E_Y[v(Y,z)phi_r(Y)]=sigma_r psi_r(z).                    (3.2)
```

For fixed `y`, the dual formula is

```text
E_Z[conjugate(v(y,Z))psi_r(Z)]=sigma_r phi_r(y).          (3.3)
```

Hence

```text
E[A_(j,r)|Z_0]=sigma_r psi_r(Z_0),
E[B_(k,r)|Y_0]=sigma_r phi_r(Y_0).                        (3.4)
```

The section second moment and coefficient orthonormality give the same-row
part of (0.7).  Conditional independence of distinct replicas given the
root gives the crossed part.  Moreover, (0.2) gives pointwise

```text
sum_r sigma_r^2 |A_(j,r)|^2=s |F_(j,0)|^2,
sum_r sigma_r^2 |B_(k,r)|^2=s |F_(0,k)|^2.               (3.5)
```

Thus the new R-844 information is present exactly, not merely at the level
of integrated Grams.

Let

```text
Delta_(j,r)=A_(j,r)-sigma_r psi_r(Z_0).
```

The conditional defects have mean zero and different rows are orthogonal:

```text
<Delta_(j,r),Delta_(k,t)>=0,                    j!=k.     (3.6)
```

Their weighted energy is exactly

```text
sum_r sigma_r^2 ||Delta_(j,r)||_2^2
   =s^2-sum_r sigma_r^4.                                 (3.7)
```

Therefore the weighted vector Cesaro average has the exact rate

```text
||N^(-1)sum_(j=1)^N Delta_j||_(2,sigma)^2
   =[s^2-sum_r sigma_r^4]/N,                             (3.8)
```

where `||u||_(2,sigma)^2=sum_r sigma_r^2||u_r||_2^2`.
Equations (3.4) and (3.8) show that conditional expectation and van der
Corput recover the nonzero common reader with increasing accuracy.

There is also a dynamical version.  Let the diagonal product
transformation act by `T` on every `Y_j` and every `Z_k`.  Then (3.2)--(3.5)
hold after every common time translation.  Every finite-window
conditional-replica identity inherited from the complete section law is
preserved.  A countable product of a mixing probability transformation is
mixing, by checking cylinder functions and using density.  Its entropy is
the sum of the coordinate entropies, so it is zero when `h(T)=0`.

This is a particularly sharp scope check:

```text
pointwise frames and packet energy;                         YES
both reverse conditional arms;                              YES
exact same/cross Grams and purity;                           YES
all ordinary time translations;                             YES
conditional replica finite-window polarization;             YES
mixing and zero entropy when inherited from the base;        YES

one row equals scalar powers of one base coordinate;         NO
literal Z_j=M_(U^-b_j f)U^-d_j on one copy;                 NO
same-one-T graph counterexample;                             NO.            (3.9)
```

The last two lines are exactly the information still available to a
successful proof.

There is a small entropy obstruction to the most naive attempt to repair
those last lines.  Extend the row indices to all integers and let a
horizontal shift send `Y_j` to `Y_(j+1)`.  Then the row name `(Y_j)` is
iid.  Every nontrivial finite partition `alpha` of the base produces the
iid factor `(alpha(Y_j))`, so the horizontal shift has entropy at least
`H(alpha)>0`.  Thus an **exact consecutive** conversion of independent
replica labels into powers destroys zero entropy.  This does not exclude
a fully lacunary conversion: zero-entropy mixing processes can have very
weak dependence along sparse subsequences.  The actual graph problem is
precisely in that remaining sparse regime.

---

## 4. Exact constant-modulus balanced rank-two saturation

Use the R-823 factorization

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1),

B(y,z)=G_y^T H_z in {+1,-1}.                             (4.1)
```

Put

```text
phi=sqrt(2)G,       psi=H,
sigma_1=sigma_2=1/sqrt(2),       s=1.                    (4.2)
```

Then the two coefficient families are orthonormal and centered,

```text
B(y,z)=sum_(r=1)^2 sigma_r phi_r(y)psi_r(z),
sum_r sigma_r^2 phi_r(y)^2=1,
sum_r sigma_r^2 psi_r(z)^2=1.                            (4.3)
```

Every entry of `B` has modulus one.  The reverse means are

```text
E_y[B(y,z)phi_r(y)]=sigma_r psi_r(z),
E_z[B(y,z)psi_r(z)]=sigma_r phi_r(y).                    (4.4)
```

For the grid packets

```text
A_(j,r)=B(Y_j,Z_0)phi_r(Y_j),
B'_(k,r)=B(Y_0,Z_k)psi_r(Z_k),                            (4.5)
```

the same-row Gram is `I_2`, every distinct-row Gram is `(1/2)I_2`, and
the pointwise weighted energy is one on both arms.  More strongly, with
the common readers subtracted,

```text
(1/2)sum_r |A_(j,r)-2^(-1/2)psi_r(Z_0)|^2=1/2,

(1/2)sum_r |B'_(k,r)-2^(-1/2)phi_r(Y_0)|^2=1/2           (4.6)
```

for every state, not only after integration.  The other half of the
pointwise energy is the common purity core.

This is the strongest elementary subcase proposed in the R-844 attack:
constant `|f|`, constant `|v|`, equal Schmidt weights, minimal rank two,
both exact pointwise frames, and an exact half/half common-wanderer split.
It still does not produce a twofold-mixing release.  The iid time lift has
the complete process privacy ledger but positive entropy and independent
row labels.  It is a firewall, not a counterexample to the graph theorem.

---

## 5. Why the proposed release routes stop

### 5.1 Trace plus purity

The unweighted crossed trace is `s`; the weighted crossed trace is
`sum sigma_r^4`.  These are two positive moments of the already known
probability vector `(theta_r)`.  They identify more of its shape but do
not force either moment to vanish.  Higher iterated conditional cycles
would give higher power sums, all positive at finite rank.

### 5.2 Pointwise energy plus ordinary mixing

Ordinary mixing sends the fixed translate `U^(-b_j)|f|^2` weakly to the
constant `s`.  In (2.4), the moving defect square absorbs the remaining
energy.  Pairing (0.3) with another moving row is again a four-time
same-sequence correlation; the pointwise equality does not make either
moving block fixed.

### 5.3 Conditional expectation

The conditional reader is exactly the common component in (3.4).
Conditional expectation contracts the row energy from `s^2` to
`s^2p`; it does not annihilate it.  The conditional-replica grid attains
equality in this interpretation for arbitrarily many rows.

### 5.4 Van der Corput

Van der Corput removes the mutually orthogonal defects and leaves the
common conditional mean.  Formula (3.8) is an exact model of the best
possible conclusion from that strategy without scalar-power origin.

### 5.5 Both reverse arms

The two arms are adjoint strict channels with singular values
`sqrt(theta_r)`.  The grid realizes both arms simultaneously using a root
row and a root column.  Their composition is `Theta`, just as in R-838;
adjointness does not upgrade a strict channel to a deterministic inverse.

### 5.6 Constant modulus

If `|f|^2=s`, then each normalized literal packet operator is unitary.
A weak limit or a convex average of unitaries may nevertheless be a strict
contraction.  In the equal-weight case the pointwise total and common
densities are exactly `s^2` and `s^2/R`; for the literal graph packets the
defect density converges only weakly to `s^2(1-1/R)`, because its cross
term need not vanish pointwise.  Equations (4.1)--(4.6) attain the stronger
exact pointwise split in the balanced replica grid at rank two.

### 5.7 Turning replica labels into time

Keeping the diagonal action preserves mixing and zero entropy but fixes
the replica label.  Shifting the independent replica label makes the
packets literal consecutive powers but exposes a nontrivial iid factor and
hence positive entropy.  This rules out only the direct horizontal-shift
implementation.  It gives no entropy lower bound for a sparse selector
`j -> d_j`, so it does not close the fully lacunary graph branch.

---

## 6. Final ledger

```text
both Schmidt spherical identities (0.2);                    PROVED

both pointwise weighted graph-packet identities (0.3);      PROVED

weighted same-row energy exactly s^2;                       PROVED

weighted crossed core exactly sum sigma_r^4=s^2 purity;     PROVED

purity lies in [1/R,1) for finite rank R>=2;                PROVED

weighted wanderer energy s^2(1-p)>0;                        PROVED

weak defect-energy carrier (2.4) is nonnegative;            PROVED

conditional-replica grid realizes both arms and frames;     PROVED

van der Corput kills the common purity core;                  FALSE
                                              exact grid firewall

constant-modulus balanced rank two closes the release;       FALSE
                                     exact half/half firewall

replica grid preserves scalar-power graph origin;             FALSE

consecutive iid replica shift can have zero entropy;           FALSE

weighted four-time trace follows from ordinary mixing;        OPEN

G_graph-origin-Schmidt-cycle-release;                         OPEN

multiple mixing theorem;                                     OPEN

same-one-T graph-origin counterexample;                       NONE.
```

R-844 therefore narrows the remaining proof obligation but does not close
it.  The exact pointwise frames reveal how much packet energy is common:
the Schmidt purity `Tr(Theta^2)`.  A conditional-replica grid, including an
exact constant-modulus balanced rank-two instance, preserves every new
identity while retaining that common component.  A proof must still use
the compression of independent replica rows into all-separated scalar
powers of one transformation; treating that compression as ordinary
mixing would silently assume the release being sought.

---

## 7. Frozen provenance

```text
2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237  r823_attained_graph_decoder_reroot_attack.md
0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75  r830_finite_rank_section_law_rigidity_attack.md
56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59  r838_graph_origin_protected_feature_elimination_attack.md
b0f8013426b6154b04b1f16ebb92e33897a6c344f3d4794704ccc8ac247d47ff  audit_r838_graph_origin_protected_feature_elimination_hostile.md
```
