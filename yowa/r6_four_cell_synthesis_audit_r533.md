# R-533: independent adversarial audit of the R-528 four-cell endpoint

## 0. Verdict

R-528 is correct in its stated physical scope.  In particular, the audit
finds no counterexample to, and verifies the complete implication chain

```text
low-cardinality rerooting
  => operator-valued K4 Gram support
  => depth-uniform K4 synthesis
  => pair-target early/late decay for A and B
  => degree-14 cumulant closure at r=6,
```

and also verifies the adjacent `r=7` lift to degree sixteen.

Two points which were implicit in the initial draft have been made explicit
in the audited version of R-528.

1. In the all-`r`-slab branch of Theorem 2.1, **every** slab load is at most
   `r-2`, not merely the selected heavy load.  Thus every within-slab product
   is centered and the pure-top cochannel pairing is licensed.
2. The quartic Appell polynomial is taken after subtraction of its scalar
   mean.  Equivalently, all displayed identities may be read modulo the
   scalar sector.  This removes a notational ambiguity but changes none of
   the estimates or complete-role defects.

Neither clarification adds a hypothesis or uses the desired endpoint.
There is therefore no false lemma requiring a weakened replacement.  The
strongest audited theorem is the theorem claimed in R-528: all joint
physical Gaussian moments hold through degree fourteen at arity six and
through degree sixteen at arity seven, for every fixed marked hierarchy and
every fixed bounded polarized payload assignment.

The audit used R-520, R-525, the corrected R-526, and their independent
audits only for the inputs explicitly cited below.  The local `K_4` argument
was also checked independently of the moment endpoint by R-530.

---

## 1. Licensed hypotheses and quantifiers

Write

```text
W_d=[r]^d,             N=r^d,             H_d=L2_0(eta_d).
```

The proof uses the following exact finite-depth facts.

1. Fewer than `r` distinct persistent cells have product law.
2. Every proper family of the `r` innermost slabs is a product family.
3. In every physical target orientation,

   ```text
   C_(a,d)J_v=J_v^(tensor(r-1))C_(a,0).
   ```

4. An arbitrary-payload centered correlation on exactly `r` persistent
   cells is zero unless the cells form one complete coordinate-axis line.

The row, hierarchy, arity, role orientation, and bounded payloads are fixed
before `d` tends to infinity.  The slab decomposition and common-word
identity are identities of the already completed finite-depth hierarchy.
No outer row parameter is chosen as a function of `d`, and no two ordinary
limits are interchanged.

The moving functions which occur in the repeated-source regrouping are a
different matter.  There the outer row limit is taken at each fixed depth,
and multilinear Banach--Steinhaus supplies a bound uniform over their fixed
`L^infinity` balls.  This uses only the already proved moment range through
degree thirteen.

---

## 2. The low-cardinality rerooting theorem

### 2.1 The short-product projection

For distinct cells `u_1,...,u_s`, `2<=s<=r-2`, and centered bounded
payloads, put

```text
P=product_(i=1)^s J_(u_i)f_i.
```

For a word `v`, test `J_v^*P` against centered `g`.

* If `v` is new, at most `s+1<=r-1` cells occur and all factors are
  centered.
* If `v=u_j`, there are `s<r` cells; the payload `gf_j` need not be
  centered, but one of the other `s-1` cells still carries a centered
  factor.

Subcritical productness gives zero in both cases.  Density then gives

```text
J_v^*P=0                                             (2.1)
```

for arbitrary `L2` tests.  This proves R-528 Lemma 1.1 in exactly the
operator form used later.

### 2.2 The `q<r` branch

Let `U` have `r<k<=2r-3` cells and group it by innermost slab.  If `q<r`
slabs are occupied, those slabs are independent.

* For `q=1`, deleting the common digit leaves the same value of `k` at
  depth `d-1`, so induction applies.
* For `q>=2`, not all occupied loads can be at least `r`, because that
  would use at least `2r` cells.  Some slab has load in `[1,r-1]`; its
  internal correlation is zero, and slab factorization kills the full
  correlation.

There is no assumption here that every occupied slab is centered.  One
zero factor is enough.

### 2.3 The `q=r` branch and tensor centering

Now all `r` slabs occur.  Since `k<2r`, one slab is a singleton.  Since
`k>r`, another slab has load `s>=2`.  More strongly, for every slab load
`s_i`,

```text
s_i<=k-(r-1)<=r-2.                                  (2.2)
```

Thus every within-slab product has zero mean.  This observation is needed:
the pure-top cochannel is paired with a tensor of centered remote factors,
not with arbitrary uncentered slab functions.

Choose a singleton target `J_vf`.  The forward identity puts its response
inside

```text
tensor_(i!=a)J_vH_0.                                (2.3)
```

Choose a remote slab of load `2<=s<=r-2`.  Its factor is orthogonal to
`J_vH_0` by (2.1), so its tensor pairing with (2.3) is zero.  This proves

```text
r<k<=2r-3  =>  E product_(u in U)J_uf_u=0.          (2.4)
```

The argument uses the forward common-word identity in one fixed physical
orientation.  It does not use the adjoint diagonal-support theorem, select
a new target after a digit is read, or exchange row limits.

### 2.4 Finite countermodel attempts and sharpness

The common-word identity is essential.  At `r=6`, place seven signs across
the six slabs with load profile `(2,1,1,1,1,1)` and condition their total
product to be one.  Every proper family of slabs has product marginal,
every set of at most six signs is independent, and hence every six-cell
correlation is zero; nevertheless the seven-cell correlation is one.  The
same construction with eight signs works at `r=7`.  These finite static
models violate (2.3): the singleton response points to a two-cell product
in the heavy slab rather than to the common-word range.  They therefore do
not contradict Theorem 2.1, but they show that the theorem is not a hidden
consequence of subcritical productness and the `r`-cell axis theorem alone.

At the upper endpoint, the hard row/column parity hierarchy gives a genuine
sharp stress.  The symmetric difference of two axis lines meeting in one
cell has weight `2r-2` and character one.  An exhaustive enumeration of the
dual row/column parity code at depth two gave

```text
r=6: no weights 7,8,9; first post-line weight 10;
r=7: no weights 8,9,10,11; first post-line weight 12.
```

Thus the proved gap is compatible with a concrete hierarchy and cannot be
extended to `2r-2` from the licensed structural inputs.

---

## 3. Complete operator-valued four-cell Gram audit

For four-sets `F!=G`, put `s=|F intersect G|`.  At a shared cell expand

```text
conjugate(h_(F,u))h_(G,u)=scalar + centered.
```

This is first done for bounded pure tensors.  Those tensors are dense, and
the cross block `K_F^*K_G` is a contraction between two isometric
four-cell fibers, so every zero identity extends to the completed polarized
fiber.

### 3.1 Arity six

All four intersection types are as follows.

| `s` | surviving centered-cell count | conclusion |
|---:|---:|---|
| 3 | at most 5, with a symmetric-difference singleton | zero |
| 2 | 4, 5, or 6 | only the 6-cell term can survive, and only when `F union G` is an axis line |
| 1 | 6 or 7 | scalar shared part requires `F triangle G` to be an axis line; centered part is zero by (2.4) |
| 0 | 8 | zero by (2.4) |

In the `s=2` line component, a fixed four-subset `F` of a six-line `L`
has neighbours

```text
G=(L\F) union E,              E in binom(F,2),
```

so its degree is six.  There are fifteen vertices on the line.

In the `s=1` component, write `F={z} union A`, where `A` is a three-subset
of a six-line and `z` lies outside it.  The only neighbour is

```text
G={z} union (L\A).
```

This is a matching.  A four-set cannot contain triples on two different
axis lines: two of its three-subsets meet in two points, whereas distinct
axis lines meet in at most one.  A line four-set cannot also be an
external-point vertex.  Therefore no omitted cross-component edge raises
the maximum degree above six.

### 3.2 Arity seven

For `s=3,2`, subcritical productness kills every term.  For `s=1`, the
scalar shared part leaves six centered cells and is zero, while the
centered shared part has seven cells and can survive only when `F union G`
is one seven-line.  For `s=0`, the eight-cell term is zero by (2.4).

On a seven-line, choose the common point of `F` and `G` in four ways; `G`
must then contain all three points of the complement of `F`.  The degree is
four.

### 3.3 Polarization and the Schur bound

Four-cell productness makes every diagonal fiber map an isometry.  Every
allowed off-diagonal block is a contraction and every other block is
exactly zero.  The operator-valued row and column Schur sums are therefore
at most seven at `r=6` and five at `r=7`.  Hence

```text
||K_(4,d)||^2<=7       (r=6),
||K_(4,d)||^2<=5       (r=7),                        (3.1)
```

uniformly in depth.  Ordering or symmetrizing the four payload slots adds
only a fixed `4!`-dependent norm factor.  No count of the
`d r^(d-1)` axis lines enters (3.1).

As an adversarial cross-check, R-530 constructs seven-wise independent
finite sign arrays with isometric `K_2,K_3`, bounded flat canonical
statistics through degree fifteen, and `||K_4||^2>=floor(N/4)`.  Those
arrays fail the literal slab/common-word recursion.  Thus (3.1) genuinely
comes from Theorem 2.1 and the physical typing; it is not being smuggled in
through the lower moment theorem or a false pair-of-pairs multiplication.

---

## 4. Quartic Appell and the six-cell exception

Let `X_u=J_uh`, `A_u=X_u^2-sigma^2`, `B_u=X_u^3-mu_3`, and
`S=N^(-1/2)sum_uX_u`.  After subtracting its scalar mean, take

```text
R_4(S)=S^4-6sigma^2S^2-4(mu_3/sqrt(N))S+3sigma^4.   (4.1)
```

The equality patterns of four occurrences have multiplicities

```text
1+1+1+1: 24,      2+1+1: 12,      2+2: 6,
3+1: 4,           4: 1.
```

Expanding these five cases gives R-528 (4.5).  In particular, the
`-4mu_3S/sqrt(N)` term cancels all but a coefficient `N^-2` in the
one-cell skew projection.  The resulting one-cell line is

```text
N^-2 sum_i [X_i^4-Eh^4-6sigma^2A_i-4mu_3X_i],      (4.2)
```

whose norm is `O(N^-3/2)` by persistent-cell orthogonality.

The three-cell term has coefficient `N^-2`.  In its squared norm:

* equal supports give `O(N^3)` pairs;
* distinct supports with union of at most five cells vanish;
* at `r=6`, disjoint triples can survive only when they split one axis
  line, giving `O(dN)` pairs;
* at `r=7`, the disjoint six-cell union is subcritical and vanishes.

Therefore

```text
N^-4[O(N^3)+O(dN)]=O(N^-1).                         (4.3)
```

Every two-cell term has only `O(N^2)` matching supports and `L2` norm
`O(N^-1)`.  Together with (4.2), this proves

```text
||R_4-R_4^[4]||_2=O(N^-1/2).                       (4.4)
```

Every component using at least two cells has zero projection onto
`J_wH_0`: after testing by `J_wg`, at most five cells occur and one other
cell remains centered.  This proves the exact cell-Hoeffding projection
used in the singleton argument.  The same calculation polarizes by a
finite multilinear expansion.

Replacing one role by the remainder in a complete-role form costs its
`L2` norm times the product of the individual remote-role `L2` norms.
Those norms require degrees at most eight and are uniformly bounded by the
already established range through thirteen.  Thus the reduction to the
four-distinct and three-distinct profiles does not assume degree fourteen.

---

## 5. Pair-target typing and the weighted Perron lift

For a fixed polarized payload assignment, target a pair role.  The address
domain then has `|E_d|=binom(N,2)` dimensions.

* In profile `A=(4,2^5)`, the remote synthesis is one `K_4` and four pair
  isometries.  Hence

  ```text
  ||B_A||<=sqrt(7),             ||B_A||_(S2)^2<=7|E_d|.
  ```

* In profile `B=(3,3,2^4)`, the two triple syntheses each have norm at
  most `sqrt(2)` and the three remaining pair syntheses are isometries.
  Hence

  ```text
  ||B_B||<=2,                   ||B_B||_(S2)^2<=4|E_d|.
  ```

The Hilbert--Schmidt statement is for the finite address operator after
the fixed payloads have been inserted.  The universal polarized fiber is
used to prove the uniform operator norm; no infinite-dimensional fiber
rank is counted.  Ordered occurrences cost only

```text
sqrt(4!(2!)^5)=16sqrt(3),       sqrt((3!)^2(2!)^4)=24.
```

Thus the squared support threshold is exactly `6^(14-2)=6^12`.

### 5.1 Exact Perron certificate

Direct execution of `verify_r528_k4_incidence.py` reproduces

```text
M_14 w <= 1902000000 w < 6^12 w,
min_i [1902000000 w_i-(M_14w)_i]=18057500982.       (5.1)
```

The script verifies the multiplication and strict integer gap.  The
construction of `M_14` itself was independently checked in R-520/R-525;
the R-528 verifier does not purport to regenerate it.

### 5.2 Why the weight lifts to refinements

For a refined state `s`, set

```text
w_tilde(s)=w_(profile(s)).                           (5.2)
```

In every actual refined one-digit transition, the number of successors of
profile `j` is bounded by `M_14(profile(s),j)`.  Target alignments and
canonical matching states are deterministic refinements of a digit map;
they do not clone it.  Consequently

```text
(T w_tilde)(s)
 <=sum_j M_14(profile(s),j)w_j
 <=1902000000 w_tilde(s).                           (5.3)
```

Canonical relabeling only permutes states with the same profile weight.
Equation (5.3) therefore iterates for arbitrary refined histories.  This
is an entrywise nonnegative support argument, not the false local
trace-norm tensorization ruled out in R-525.

The `K_4` estimate is applied once, after all digits have been assembled,
to the completed depth-`d` cochannel.  It is not included in `T` and is not
multiplied once per digit.  Combining (5.1)--(5.3) gives the early bound

```text
|D_(d,ell,pi)|
 <=C sqrt(d+1)
   exp{-1/2[delta d-(delta+log 6)ell]},             (5.4)
delta=log(6^12/1902000000)>0.
```

### 5.3 Late exact-kernel bound

Let `q=14-|pi|>=1`.  If `c_a(pi)` counts blocks crossing the cut of a
pair target, summing over the five pair roles of A or the four pair roles
of B gives

```text
sum_a c_a(pi)<=q+t<=2q,
```

where `t<=q` is the number of nonsingleton blocks.  Hence a target fixed
from `pi` satisfies

```text
c_a<=floor(2q/5)  (A),       c_a<=floor(2q/4)  (B),
c_a<=q-1.                                           (5.5)
```

The normalized equality digit has exact trace norm

```text
6^-7 6^((|pi|+c_a)/2)=6^(-(q-c_a)/2)<=6^-1/2.      (5.6)
```

The separating digit costs at most six and exact-kernel Möbius inversion
costs `|pi|!` once for the whole suffix.  The target is not changed inside
the suffix pairing.  This gives

```text
|D_(d,ell,pi)|<=C 6 |pi|! 6^(-(ell-1)/2).           (5.7)
```

Splitting at `theta=delta/(delta+2log 6)` makes the early and late rates
equal to

```text
kappa=delta log 6/[2(delta+2log 6)]>0.
```

Only finitely many partitions of fourteen occurrences occur, so the
disjoint sector decays exponentially.

---

## 6. Repeated-source sectors and exact degree budget

Fix a noninjective incidence pattern with `v<14` source vertices and let
`t` be the number incident with all six physical roles.  The degree-thirteen
moment theorem and partition-lattice inversion uniformly bound canonical
injective sums of at most thirteen centered line payloads.

At a fixed outer row parameter, center each vertex payload.  In the
licensed outer row limit, a scalar mean from a non-full vertex is zero by
proper-productness.  If `q<=t` full vertices are scalarized, the centered
injection costs `O(N^((v-q)/2))` and extending it to the scalar vertices
costs `O(N^q)`.  The unnormalized bound is

```text
O(N^((v+q)/2)).                                     (6.1)
```

After the physical normalization `N^-7`, the exhaustive ledger is

| full vertices `t` | incidence bound | worst exponent |
|---:|---:|---:|
| 0 | `v<=13` | `(13-14)/2=-1/2` |
| 1 | `v<=9` | `(9+1-14)/2=-2` |
| 2 | `v<=4` | `(4+2-14)/2=-4` |

Three full vertices would consume eighteen incidences.  Every exponent is
strictly negative, and the injection order never exceeds thirteen.  This
removes all repeated-source sectors without a degree-fourteen moment bound.

---

## 7. Singleton sectors and cumulant closure

A positive composition of fourteen into six roles containing a singleton
either has every load at most five, when R-446 Lemma 3.3 applies, or has a
unique heavy load `m in {6,7,8,9}`.  After removing the baseline singleton
from each non-heavy role, the possibilities are exactly

```text
m=9: empty;
m=8: (2);
m=7: (3) or (2,2);
m=6: (4), (3,2), or (2,2,2).                       (7.1)
```

Reroot first at a singleton.  Every higher-cell component of a non-heavy
quadratic, cubic, or quartic role has zero projection on every forced
`J_wH_0` leg, so only its one-cell component remains.  Their coefficients
are at worst

```text
N^-1/2,              N^-1,              N^-3/2      (7.2)
```

for degrees two, three, and four.  Reroot next at the heavy role.  All
remote roles are now complete-grid one-cell averages, so the exact R-442
adjoint identity contributes

```text
N^((2-6)/2)=N^-2.                                   (7.3)
```

The remaining inner product expands into at most `m+1<=10` complete-grid
factors.  Degree thirteen therefore bounds it uniformly.  No use of the
desired fourteenth moment is hidden in Hölder or Banach--Steinhaus.

In the one-row order-fourteen cumulant recursion:

* proper nonconstant label images vanish by role independence;
* constant maps contribute `6^-6 kappa_(14,d)`;
* smaller cumulant blocks are controlled through degree thirteen;
* (7.1)--(7.3) remove all surjective singleton profiles;
* subtracting two from each remaining positive load leaves excess two,
  hence precisely `A` and `B`, already removed in Section 5.

Thus the recursion has a strict coefficient `6^-6` and an `o(1)` error.
Iteration, polarization, and the moment--cumulant formula give all joint
moments through degree fourteen.

The passage from Appell/Wick role polynomials to raw products is triangular:
every correction lowers total degree and is already controlled through
thirteen.  Therefore the endpoint conclusion is a raw joint Gaussian
moment theorem, not merely a statement about two selected Wick forms.

---

## 8. The arity-seven extension

The independent R-532 audit of corrected R-526 verifies that its entire
endpoint proof remains valid at `r=7` once type A has a depth-uniform
four-cell synthesis.  The relevant checks are

```text
||K_4||<=sqrt(5)                         (Section 3),
647824247077 < 7^14=678223072849         (exact alphabet count),
canonical injections used only through degree 15,
late equality loss at least 7^-1/2 per digit.
```

Type A has six pair targets and type B has five, so the crossing average
still gives `c_a<=q-1`.  The quartic remainder at `r=7` has no six-cell
axis exception.  In the singleton ledger the heavy load is at most ten;
the final scalar product has at most eleven factors, and the least even
Hölder degree needed is twelve, below the available degree fifteen.

Therefore the `sqrt(5)` estimate is exactly the sole missing type-A input
in R-526, and all joint moments extend through degree sixteen at `r=7`.

---

## 9. Verifier scope and final claim ledger

Running `verify_r528_k4_incidence.py` gives

```text
r=6 line block:             (15 vertices, degree 6)
r=6 external matching:      (20 vertices, degree 1)
r=7 line block:             (35 vertices, degree 4)
Gram Schur bounds:           7 and 5
PF bound:                    1902000000 < 2176782336
minimum PF slack:            18057500982.
```

These are exact finite checks.  They do not prove the analytic rerooting
theorem, the operator-valued zero blocks, the construction of `M_14`, or
the cumulant implication; those implications were audited above from their
stated hypotheses.  Conversely, none of those implications relies on a
floating-point eigenvalue or an unverified line count.

The final status is therefore:

```text
Theorem 2.1 through 2r-3:                  accepted;
polarized K4 bounds at r=6,7:              accepted;
quartic Appell/Hoeffding reduction:        accepted;
R-525 weighted refined-history lift:       accepted;
repeated and singleton sectors:            accepted;
degree 14 at r=6:                          accepted;
degree 16 at r=7:                          accepted.
```

No all-orders conclusion, origin-positive comparison, or claim for a
nonphysical flat cell array follows from this audit.

