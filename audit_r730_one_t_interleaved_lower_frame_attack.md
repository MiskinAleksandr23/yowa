# Independent hostile audit of R-730

Frozen primary artifacts:

```text
one_t_interleaved_lower_frame_attack_r730.md
SHA-256 83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98

verify_r730_one_t_interleaved_lower_frame_attack.py
SHA-256 c1018e2a3fa980fbe2455ed60e70e79ec81a90e11d24729443adc6b928642b3a

one_t_interleaved_lower_frame_attack_r730.sha256
SHA-256 618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6
```

The frozen manifest is exact.  The primary checker and every frozen
R-721--R-729/R-732--R-734 dependency manifest invoked by it pass.

## Verdict: ACCEPT

R-730 is a correctly scoped direct one-`T` boundary result.  Its strongest
new unconditional statement is the signed-gap capacity theorem:

```text
M_d(g):=#{(u,v) in [r]^d times [r]^d:s_v-s_u=g}
 <=r^d=N_d                                               (0.1)
```

for one recursively chosen infinite scale sequence and every depth and
signed integer `g`.  The proof survives persistent same-class constants.
It does **not** use, and explicitly rejects, a false uniqueness claim for
the vector of digit-gap classes.

Consequently a union of `K` exact common-translation gap orbits contains at
most `K N_d` unordered physical edges, and its squared projection mass in
the unit flat edge vector is at most

```text
K N_d/binom(N_d,2)=2K/(N_d-1).                         (0.2)
```

The quantifiers are honest: the finite joining-test catalogue is selected
before the next row index; the gap thinning is performed once; the scales
are then chosen recursively; and the same infinite prefix works at every
depth.  No compactness is used in this construction.

The two positive localization statements are conditional in exactly the
right places.  The finite-net lemma assumes one fixed totally bounded
parameter space and a uniform synthesis modulus.  The stronger R-733 route
assumes a moving positive arm already lies in one uniformly bounded
cell-projective class.  The marked coefficient `beta` is not shown to
supply either premise.  The physically normalized, complete-injective
bounded-complexity local-arm statement R-730 (4.9) remains the minimal open
input for this Route-A closure.

The Bernoulli calculation only refutes uniform mixing over a test chosen at
the same moving time.  It is one transformation and the correct moving-test
operator type, but it is mixing of all orders and is neither a bad PI
cluster nor a counterexample to multiple mixing.

No rejection finding was found.  In particular, the frozen repair limiting
Lemma 2.1 to the licensed joining-topology cylinder algebra is necessary and
correct.

---

## 1. Finite relative-orbit tables

For a common diagonal shift `q=(c,...,c)`, source invariance gives

```text
int Phi o S_q dnu_m=int Phi dnu_m.                    (1.1)
```

The cluster joining `lambda` is invariant under the same diagonal action,
so the corresponding equality also holds at the limit.  This exact
stationarity says nothing about coordinate-relative perturbations.

The frozen Lemma 2.1 uses the correct test class: finite linear combinations
of bounded coordinate products

```text
Phi(x_0,...,x_(r-1))=product_i f_i(x_i).              (1.2)
```

It is stable under a fixed coordinate action `S_q`, since the new factors
are `f_i o T^(q_i)`.  Convergence of the graph joinings in joining topology
therefore applies to every fixed `Phi o S_q` in the finite catalogue.

For stage `j`, the catalogue and the finite box
`q in[-L_j,L_j]^r` are fixed first.  Taking the maximum of finitely many
convergence thresholds and the finitely many required row-gap thresholds
then chooses `m_j`.  A catalogue at a later stage may contain products
built from the already frozen earlier choices; it is still fixed before its
new index moves.

This is a finite diagonal extraction, not compactness and not a uniform
mixing rate.  A graph joining is singular, so joining-topology convergence
would not justify an arbitrary entangled `L-infinity(X^r)` test.  R-730 now
states that firewall explicitly and never uses such a test later.

---

## 2. The mandatory bounded-oscillation thinning

There are only finitely many oriented digit edges and hence finitely many
integer sequences

```text
Delta_e(m)-Delta_f(m).                                (2.1)
```

For any one integer sequence, either it is bounded, in which case some
integer value occurs on an infinite subsequence, or it is unbounded, in
which case a subsequence has absolute value tending to infinity.  Applying
this dichotomy successively to the finite family yields one common
subsequence on which every sequence in (2.1) is either eventually constant
or escapes in absolute value.  Previously obtained alternatives survive
further thinning.

This step cannot be omitted.  For example,

```text
p_0(m)=0,
p_1(m)=m,
p_2(m)=2m+(-1)^m                                    (2.2)
```

is pairwise separated, but the two gaps `p_1-p_0` and `p_2-p_1` differ by
the bounded nonconstant sequence `(-1)^m`.  Restricting to one parity makes
the difference constant; merely declaring nonconstant differences to be
separate classes would not provide the later dominance estimate.

After the common thinning, define `e~f` when (2.1) is eventually constant.
Distinct classes now have differences escaping in absolute value.

---

## 3. Gap classes and the all-depth recursion

### 3.1 Every class is a partial matching

If `(a,b)~(a,c)`, then

```text
Delta_(a,b)-Delta_(a,c)=p_b-p_c                     (3.1)
```

is eventually constant.  Pairwise separation forces `b=c`.  Sharing the
terminal endpoint similarly forces the starting endpoints to agree.  Thus
both coordinate projections are injective on one class, and the class has
at most `r` oriented edges.  The class containing the loops has exactly the
`r` loops: no off-diagonal row gap is eventually constant.

This proof is valid for signed gaps and requires no affine model of the row.

### 3.2 One recursive sequence works at every depth

After choosing the first `j-1` scales, the lower gap set `G_(j-1)` is
finite.  Let its diameter be `B_(j-1)`.  Since every interclass difference
escapes, choose the next index so that

```text
|Delta_e(m_j)-Delta_f(m_j)|>B_(j-1)                 (3.2)
```

for all edges in distinct classes.  There are finitely many constraints,
and the new index can simultaneously meet the finite table requirements of
Section 1.  Repeating forever gives one scale sequence; depth `d` always
uses its first `d` members.  No scale is reselected after the final depth is
known.

Let `M_j(g)` count ordered word pairs with signed gap `g` through level `j`.
Decomposition by the last digit edge is exact:

```text
M_j(g)=sum_e M_(j-1)(g-Delta_e(m_j)).                (3.3)
```

If two nonzero summands in (3.3) came from distinct classes, their two lower
targets `a,b` would lie in `G_(j-1)` and satisfy

```text
Delta_e(m_j)-Delta_f(m_j)=b-a,                      (3.4)
```

contradicting (3.2).  Therefore at most one class contributes to a fixed
`g`.  It contains at most `r` edges, and induction from `M_0(0)=1` gives
(0.1).

### 3.3 Why same-class constants do not break the proof

The separated row

```text
{0,n,2n+1}                                           (3.5)
```

has gaps `n` and `n+1` in the same class.  Across sufficiently many later
digits, their constant differences can cancel an earlier numerical gap.
Thus the full digit-class vector need not be unique.

That phenomenon does not create a second class in any one sum (3.3).
Different edges inside the single contributing class merely request up to
`r` different lower target gaps, each already bounded by the induction
hypothesis.  This is why the multiplicity result is genuinely recursive
rather than a mixed-radix uniqueness statement.  No cocycle normalization
or splitting of the mod-constant quotient is assumed.

For `g=0`, the `N_d` diagonal word pairs already attain the upper bound in
(0.1).  Hence no two distinct word addresses have the same time.

---

## 4. Exact flat-orbit normalization

Let

```text
z_d=binom(N_d,2)^(-1/2)sum_(e in E_d)delta_e.        (4.1)
```

For `g>0`, every unordered pair with absolute time gap `g` has exactly one
orientation with signed gap `g`.  Word-time injectivity excludes gap zero,
so (0.1) gives

```text
|O_g|<=N_d.                                         (4.2)
```

A common time translation changes neither signed nor absolute gap.  Thus
`O_g` already contains the complete available common-translation orbit.
If a coordinate subspace is supported on the union of `K` such orbits,
then

```text
||Proj z_d||_2^2
 <=|union O_g|/binom(N_d,2)
 <=K N_d/[N_d(N_d-1)/2]
 =2K/(N_d-1).                                       (4.3)
```

Overlap only lowers the numerator.  The statement concerns exact gap-orbit
support; it does not say that every finite-dimensional nonlinear physical
dictionary is of this form.  The frozen theorem fixes the finite set of
gaps before depth moves, although the counting bound itself is uniform over
any `K` chosen gap values at a given depth.  A fixed positive projection
angle needs `K=Omega(N_d)`.

This is an arithmetic no-go for the most direct stationarity catalogue, not
a lower frame for the actual response coefficients.

---

## 5. Conditional positive closures and the precise open input

### 5.1 Projective approximation

If


```text
H=sum_a gamma_a v_a+E,
sum_a|gamma_a|<=L,
||v_a||<=1,
||E||<=delta<||H||,
```

then pairing with `H` gives

```text
max_a|<H,v_a>|
 >=[||H||^2-||H||delta]/L.                          (5.1)
```

This is exact and assumes the bounded projective approximation; a Hilbert
lower bound alone does not imply it.  The selected atom still needs the
physical pair-arm, chronology, complete-injective, and normalization typing.

### 5.2 Compact freezing

For a positive contraction `P` and unit-bounded syntheses `x(xi),x(zeta)`
in the **same depth space**,

```text
|<x(xi),Px(xi)>-<x(zeta),Px(zeta)>|
 <=2||x(xi)-x(zeta)||.                              (5.2)
```

The assumed Lipschitz synthesis therefore turns one finite net in the fixed
totally bounded parameter space into a uniform response net.  Pigeonhole
over that net and the finite physical cut set freezes one parameter/cut
with positive limsup.  No vectors from different depth Hilbert spaces are
compared.  Cross-depth precompactness would require the extra canonical
face isometries which R-730 lists but does not assume.

Total boundedness and the uniform synthesis modulus are explicit additional
hypotheses.  They are not inferred from graph convergence or stationarity.

### 5.3 Bounded moving local complexity

R-733 removes literal payload freezing after a stronger local statement has
been reached.  The sufficient premise is exactly R-730 (4.9): on infinitely
many completed depths there are physically normalized arm payloads with
positive response and common depth-independent bounds on cell-projective
rank, coefficient `ell1` mass, and factor `L-infinity` norms.  R-478/R-506/
R-516 then make both collision and complete-injective endpoints vanish.

R-734 adds the independent address-flatness firewall: a nondecaying weighted
complete-injective endpoint must have exponentially growing correctly
rescaled full-depth Schur complexity.  A unit abstract Hilbert product need
not have that physical scaling or whole-rectangle CI support.

The marked role-top coefficient (R-730 (1.4)) supplies neither R-730 (4.9)
nor the corresponding flat address control.  This beta-to-local-arm arrow,
not a compactness bookkeeping step, is the exact remaining lemma in this
route.

---

## 6. Bernoulli stress scope

In the two-sided Bernoulli shift, with `f=x_0` and `f_n=U^(-n)f`, one has

```text
<U^n f_n,f>=1.                                       (6.1)
```

For fixed centered tests, mixing still gives decay.  The moving
cross-spectral densities are `z^(-n)` over Haar measure; they are individually
Rajchman and uniformly integrable but are pairwise separated in `L1` by
`4/pi`.  Equivalently, `M_(f_n)->0` in WOT while `M_(f_n)^2=I`.

This stress shows that a test chosen with the currently moving time is not
controlled by qualitative mixing.  It supplies no nonproduct PI cluster,
no positive R-519 arm, and no failure of a complete-injective endpoint.  The
Bernoulli shift is mixing of all orders.  Thus R-730 uses it only to block a
uniform-moving-test shortcut.

---

## 7. Final dependency and status audit

R-721--R-727 are used only as mandatory implication stresses.  R-728 keeps
the projective-approximation hypothesis in (5.1) explicit.  The accepted
R-732 theorem supplies the matching spectral compactness boundary.  The
accepted R-733 and R-734 endpoints justify the two conditional upper
closures after physical localization.  No finite/static/grouped model is
called a one-`T` counterexample.

The final ledger is therefore:

```text
finite joining-topology tables                              PROVED
one all-depth signed-gap multiplicity sequence              PROVED
fixed-K exact-gap orbit flat mass ->0                       PROVED
compact or bounded-complexity positive arm -> Route A zero  CONDITIONAL
marked beta -> normalized bounded-complexity positive arm   OPEN
full multiple-mixing theorem or counterexample              NOT CLAIMED.
```

