# R-544: independent adversarial audit of the higher-excess induction R-539

## 0. Verdict and scope

I audited `higher_excess_induction_r539.md` independently, without using
the root agent's preliminary assessment as evidence.  The audit covered:

* the exhaustion and exact enumeration of the four raw digit classes;
* the finite and infinite arithmetic proving the strict raw-alphabet gap;
* the low-load Gram bound and the cellwise Wick-to-distinct expansion;
* the pair-target Hilbert--Schmidt and chronological trace-class estimates;
* all repeated-source incidence exponents;
* the all-light, heavy, and endpoint singleton profiles;
* the triangular cumulant recurrence; and
* the starting windows and every induction endpoint.

The result **survives the audit**.  More precisely, conditional only on the
already certified physical-hierarchy identities used explicitly in R-539
(proper-product slabs, the arbitrary-payload axis-line theorem, the R-442
forward/adjoint identities, and the R-516 exact-kernel Schur multiplier),
R-539 proves:

```text
moments through 3r-5,  7<=r<=13;
moments through 3r-4,  r>=14;
moments through 3r-3,  r>=16.
```

The second line is of course superseded by the third when `r>=16`.  All
statements are for every fixed finite polarization of bounded centered
payloads in a marked proper-product physical hierarchy.  No order descent
or multiple-mixing conclusion follows from this finite window.

Two sentences in R-539 benefit from the clarifications supplied below:

1. `L_(r,e)` is the exact cardinality of the four-class **raw
   majorant**, not a claim that every counted digit has a physically
   admissible successor.
2. In the heavy singleton proof, scalar Hoeffding pieces vanish because a
   constant role kills the complete-role defect; multi-cell pieces vanish
   after rerooting at a singleton; only then are the surviving one-cell
   pieces written as `O(N^-1/2) A_[d]q`.  This is a consequence of the
   coefficient proof of Lemma 2.1, rather than of the displayed estimate
   (2.8) alone.

These are expository clarifications, not missing hypotheses or gaps.

---

## 1. Raw active alphabet

Let `n<=3r-3` and let `alpha:[n]->[r]` be one address digit after the
inner suffix has become injective.

### 1.1 Exhaustion

For a surjective digit there are two cases.

* If every fibre has size below `r`, the small-fibre theorem makes a
  singleton terminal.  Therefore a recurrent digit of this kind has all
  fibres at least two, which is class `A`.
* If a fibre has size at least `r`, it is unique, because two such fibres
  and the remaining `r-2` positive fibres would require at least
  `3r-2>n` occurrences.  This is class `H`.

The classes are disjoint: a heavy fibre and `r-1` fibres of size at least
two would again require `3r-2` occurrences.

For a proper-image digit, proper-slab factorization kills every positive
fibre of size below `r`.  Since `n<3r`, at most two positive fibres
remain.  One gives class `C`, and two give class `P`.  Thus the four
classes exhaust every nonterminal recurrent digit.  The argument is an
upper-language argument: transition splitting can remove maps from the
four classes but cannot add any map outside them.

### 1.2 Counts

Inclusion--exclusion over boxes constrained to have load zero or one
gives

```text
A_(r,n)=sum_(j=0)^r (-1)^j binom(r,j)
          sum_(t=0)^j binom(j,t)(n)_t(r-j)^(n-t).
```

For class `H`, fix the unique heavy label, its size `h`, and require the
complement to map onto the remaining `r-1` labels:

```text
H_(r,n)=r sum_(h=r)^(n-r+1) binom(n,h) Onto(r-1,n-h).
```

For an unordered pair of used labels in class `P`, designate one of the
two labels by the fixed ordering of that pair.  Its inverse-image size is
then unique, so there is no factor-of-two error:

```text
P_(r,n)=binom(r,2) sum_(h=r)^(n-r) binom(n,h).
```

Finally `C_(r,n)=r`.  These four sets are disjoint in the stated range,
so their sum is the exact size of the raw majorant.

I checked the formulas by an independent labelled-occupancy dynamic
program, not by reusing the inclusion--exclusion code in R-539.  It agrees
for every `4<=r<=7` and every `0<=e<=r-3`.  A second independent exact
scan through `r=60` gives precisely the requested-strip failures

```text
(4,0), (5,0), (5,1), (6,1), (6,2),
(r,r-4), 7<=r<=13,
```

and no others.  Restricting to the theorem's range `r>=6` leaves exactly
the failures stated in R-539.  The endpoint `e=r-3` passes for every
`16<=r<=60` and for no `r<16`.

---

## 2. Infinite arithmetic tail

Put `m=3r-3`.  The events

```text
every box has load at least two,
every box is nonempty and some box has load at least r
```

are increasing under the addition of a ball.  Hence the normalized `A`
and `H` probabilities at `n<=m` are bounded by those at `m`.

For `g=e^2-3`, positivity of the coefficients of
`(e^z-1-z)^r` gives

```text
A_(r,n)/r^(n-2)
 <= r^2 m! g^r/(2^m r^m)=B_r.
```

The Taylor/geometric certificate in the verification script proves
`g<22/5`, and direct integer comparison proves `B_30<4/5`.  Exact
factorial cancellation gives

```text
B_(r+1)/B_r
 < (27g/8)(r/(r+1))^(3r-2).
```

For completeness, if
`f(x)=(x/(x+1))^(3x-2)`, then

```text
d/dx log f(x)
 =3 log(1-1/(x+1))+(3x-2)/(x(x+1))<0
```

by `log(1-y)<=-y-y^2/2`.  The exact rational check at `r=30`
therefore makes `B_r` decreasing for all later `r`.

The heavy contribution satisfies

```text
H_(r,n)/r^(n-2)
 <=r^3 P(Bin(n,1/r)>=r)
 <=r^3(3e/r)^r<r^3(9/r)^r.
```

The two remaining contributions satisfy

```text
P_(r,n)/r^(n-2)<=(r^4/2)(2/r)^(2r),
C_(r,n)/r^(n-2)<=r^(3-2r).
```

Their consecutive ratios are already below one at `r=30` and decrease
thereafter; direct rational evaluation there puts each below `1/100`.
Consequently the four normalized contributions sum to less than
`4/5+3/100<1` for all `r>=30`.  Exact arithmetic covers the finite bridge
to `r=30`.  Thus no numerical extrapolation is present in the claimed
infinite ranges.

---

## 3. Low-load synthesis

Fix two `ell`-sets `F,G`, with `ell<=r-2` and `j=|F intersect G|`.
After splitting the product at each shared cell into scalar and centered
parts, a term indexed by `E subset F intersect G` has centered support

```text
S_E=(F triangle G) union E,
|S_E|=2(ell-j)+|E|<=2r-4.
```

For `F!=G`, subcritical productness removes nonempty support below `r`,
the arbitrary-payload axis theorem classifies support of size `r`, and
the certified vanishing theorem removes `r<|S_E|<=2r-3`.  Thus a
cross term requires `S_E` to be one axis line.  Solving the cardinality
constraint gives

```text
e_j=|E|=r-2ell+2j,
a_j=|F intersect S_E|=r-ell+j.
```

Here `a_j>=2`; hence `F intersect S_E` determines at most one axis line.
The nested choices

```text
E subset A=F intersect S_E subset F
```

determine `G`.  Therefore the number of off-diagonal operator blocks in
one Gram row is at most

```text
D_(r,ell)
 =sum_j binom(ell,a_j)binom(a_j,e_j)<=3^ell.
```

The diagonal blocks are isometries and the off-diagonal blocks are
contractions.  The operator-valued Schur test proves

```text
||K_(ell,d)||^2<=1+D_(r,ell)<=1+3^ell,
```

uniformly in depth and for arbitrary polarized payload tensors.  There is
no hidden scalar-sign polarization.

At load `r-1`, the separate two-axis classification gives
`||K_(r-1,d)||^2<=d+D_r`.  The proof uses the `2r-2` support theorem, so
it is invoked only at the optional endpoint and never in the uniform
low-load strip.

---

## 4. Cellwise Wick-to-distinct reduction

This was the most important possible independence leak, so I rewrote the
argument coefficient by coefficient.

Let

```text
S=N^(-1/2)sum_u X_u,
X_u=J_uh,
```

where only the common one-cell marginal and the synthesis bounds are
assumed.  The pointwise identity

```text
exp(tS-sigma^2t^2/2)
 =product_u exp(tX_u/sqrt(N)-sigma^2t^2/(2N))
```

does **not** use independence.  Write one factor as `m_N(t)+Z_u(t)`,
where `m_N` is its scalar expectation and `Z_u` is centered.  The first
two nonconstant scalar coefficients vanish, by centering and the exact
variance subtraction.  A scalar nonconstant coefficient therefore has
degree at least three, while a centered coefficient has degree at least
one.

Consider a total degree `k` coefficient with centered factors on `s`
cells and scalar corrections on `q` other cells.  If the chosen degrees
are `a_1,...,a_s` and `b_1,...,b_q`, then

```text
sum a_i+sum b_j=k,
a_i>=1,
b_j>=3.
```

The scalar choices contribute at most `N^q`; the coefficient array over
the centered supports has Euclidean size at most `N^(s/2)`; and the
normalization is `N^(-k/2)`.  Applying the corresponding `K_s` gives

```text
N^(q+s/2-k/2)<=N^(-q/2).
```

If `q>=1` this is `O(N^-1/2)`.  If `q=0`, the only term with `s=k`
uses the linear coefficient at every cell and is exactly the distinct-cell
top form.  Every other term has `s<=k-1` and again loses at least
`N^-1/2`.  For `k=r-1`, a remainder can never have `s=r-1`; thus only
the uniform syntheses `K_s`, `s<=r-2`, enter the remainder estimate.

The same proof with finitely many formal variables gives the polarized
version, because the covariance quadratic removes every scalar coefficient
of total degree two.  No factorization of the cell law has been used at
any point.  This proves R-539 Lemma 2.1 with its exact hypotheses.

Pure scalar remainder terms (`s=0`) obey the same power inequality and
are harmless.  In a complete-role defect, a scalar term in one role in
fact vanishes exactly by proper marginal productness.

---

## 5. No-singleton profiles and the pair target

For `n=2r+e`, write a no-singleton role load as
`lambda_i=2+m_i`, with `sum_i m_i=e`.  Then

```text
max_i lambda_i<=e+2,
# {i:lambda_i=2}>=r-e.
```

Thus every load is at most `r-2` for `e<=r-4`.  At `e=r-3`, every load
is at most `r-1`, and a load `r-1` forces all other loads to be two.
There are at least four pair roles in the first strip and at least three
at the endpoint.

Choose a pair role `a` and compress the physical cochannel by the target
pair synthesis and the remote load syntheses.  The target coefficient
space has dimension `Theta(N^2)`.  Hence

```text
||B_(a,d)||=O_r(1),
||B_(a,d)||_(S_2)^2=O_r(N^2)
```

in the uniform strip, and both bounds acquire only the factor `d+1` in
their squares at the endpoint.  Ordered occurrence lifts introduce fixed
factorials only.  This verifies the critical normalization power
`N^(n-2)`.

### 5.1 Early histories

If the inner `ell-1` suffix has `v<n` equality blocks, it has at most
`r^(v(ell-1))` labelings.  The separating digit costs at most `r^n`, and
each later recurrent digit lies in the raw majorant of size `L_(r,e)`;
one terminal digit and the endpoint synthesis loss cost only a fixed
polynomial in `d`.  Cauchy--Schwarz against the Hilbert--Schmidt budget
has squared exponent

```text
(d-ell)log L_(r,e)+v ell log r-(n-2)d log r+O_r(1).
```

The worst case is `v=n-1`, giving exactly R-539 (3.12).

### 5.2 Late histories

Let `q=n-|pi|>=1`, and let `p` be the number of pair roles.  A
nonsingleton partition block contributes to `c_a(pi)` for at most as many
pair targets as the number of its occurrences.  Therefore

```text
sum_(a pair)c_a(pi)
 <=sum_(B:|B|>=2)|B|=q+t_pi<=2q.
```

Since `p>=3`, a target chosen once from the fixed partition satisfies

```text
c_a(pi)<=floor(2q/p)<=q-1.
```

In that fixed flattening the normalized equality digit has exact nuclear
norm

```text
r^(-n/2)r^((|pi|-c_a)/2)r^c_a
 =r^(-(q-c_a)/2)<=r^(-1/2).
```

The unrestricted digit has nuclear norm one.  The separating digit has
Hilbert--Schmidt norm at most one and rank at most `r^2`, hence nuclear
norm at most `r`.  Möbius inversion on the quotient partition has Schur
norm at most `|pi|!`.  All crossing selectors are disjoint common-label
rectangles in the same target cut.  Thus no digitwise target realignment
or product of weak operator limits is used.

Balancing this late factor against the early entropy bound at

```text
theta=delta/(delta+2log r)
```

gives the strictly positive decay rate

```text
kappa=delta log r/[2(delta+2log r)].
```

The polynomial `sqrt(d+1)` at load `r-1` is absorbed by this strict
exponential rate.

---

## 6. Repeated-source sectors

After the Wick reduction, a source vertex is incident at most once with
each physical role.  If it is not incident with all `r` roles, its scalar
mean vanishes by the proper-product marginal law.  Suppose a pattern has
`v<n` vertices and `t` full vertices.  Scalarizing `s<=t` full vertices
and applying the canonical-injection bound to the remaining centered
vertices gives the unnormalized power

```text
O(N^((v+s)/2)).
```

The injection bound uses only moments of order at most `v-s<=n-1`.
Partition inversion is uniform for bounded moving payloads: for a
partition with `a` address blocks and `s_0` singleton blocks,

```text
k>=2a-s_0,
a-(k+s_0)/2<=0.
```

If `t=0`, then `v<=n-1`, giving at least `N^-1/2` after normalization.
If `t>=1`, full vertices consume `tr` incidences, and all other vertices
at least one, so

```text
v<=n-t(r-1),
v+t-n<=-t(r-2)<0.
```

Replacing `t` by the actual `s<=t` only improves the bound.  Therefore
every repeated-source sector decays, and the order-`n` moment is not used.

---

## 7. Singleton profiles

### 7.1 All-light profiles

If every role load is at most `r-1`, reroot at a singleton.  The aggregate
Bessel estimate gives

```text
|Delta(A_[d]h_b,(P_i)_(i!=b))|
 <=N^-1/2 ||C_(b,0)h_b||_2 product_(i!=b)||P_i||_2.
```

Every remote squared norm uses a moment of degree at most `2r-2<=n-1`.
Thus this sector tends to zero with no degree-`n` input.

### 7.2 Unique heavy role

In the requested strip, a heavy role is unique.  The other loads total at
most `2r-4`, so a singleton exists and every nonheavy nonlinear load is at
most `r-2`.

Reroot temporarily at a singleton.  A centered component supported on
`k>=2` distinct cells in a nonheavy role has zero projection onto every
`J_wH_0`:

* if `w` is absent, the test involves `k+1<=r-1` cells;
* if `w` is present, another centered independent cell remains.

Scalar components kill the complete-role defect.  The coefficient audit
in Section 4 shows that every remaining one-cell component is

```text
gamma_d A_[d]q_d,
gamma_d=O(N^-1/2),
```

with `q_d` bounded in a fixed finite span.  Rerooting at the heavy role
then invokes the exact R-442 adjoint coefficient

```text
beta_d=N^((2-r)/2).
```

The remaining scalar product contains the heavy polynomial and one
additional complete-grid average.  In the requested strip `h<=2r-3`, so
the least even moment required is at most `2r-2<=n-1`.  Hence the scalar
product is uniformly bounded and the sector decays.

### 7.3 Endpoint profile

At `n=3r-3`, a heavy role together with a nonheavy load `r-1` forces the
unique profile

```text
(r,r-1,1^(r-2)).
```

It is handled directly by the aggregate Bessel estimate at a singleton.
The needed squared degrees are `2r` and `2r-2`, both at most
`n-1=3r-4`.  Every other endpoint heavy profile has nonheavy nonlinear
loads at most `r-2`, so the preceding adjoint proof applies.  Its last
Hölder bound needs at most degree `2r<=3r-4`.  This exhausts the positive
role-load compositions; no endpoint singleton profile is omitted.

---

## 8. Cumulant recurrence

Compare the order-`n` cumulant of the physical row with that of the
product of its proper role marginals.  If a set-partition block misses a
role, its block moment is identical in the two laws.  Therefore a
nonproduct term contains a block meeting all `r` roles.  Every such block
of size below `n` is controlled by the polarized induction hypothesis;
products of several lower full-role blocks are handled by a finite
telescoping expansion and uniform boundedness.

For the sole top block, expand each within-role product in its triangular
Wick basis.  A lower Wick choice lowers total degree.  A constant choice
in one role makes the complete-role defect zero.  The top choices are
exactly the singleton and no-singleton sectors already treated.

In the next-depth digit expansion, the `r` constant label maps contribute

```text
alpha_n kappa_(n,d),
alpha_n=r^(1-n/2).
```

Every nonconstant proper-image label map splits the variables into at
least two independent proper slab families, so its joint cumulant is
zero.  All remaining surjective contributions form the `o(1)` term proved
above.  Hence

```text
kappa_(n,d+1)=alpha_n kappa_(n,d)+epsilon_d,
epsilon_d->0,
|alpha_n|<1.
```

The elementary stable-recursion lemma gives `kappa_(n,d)->0`.  Finite
polarization and the moment--cumulant formula then give all joint moments
at total degree `n`.

---

## 9. Starting-window and quantifier audit

The already certified endpoint results give moments through `2r+2` for
every marked arity `r>=6`.  Therefore the new induction begins at `e=3`;
it never needs to reprove a failed lower raw layer.

* For `r=7`, the base endpoint is `2r+2=3r-5`.
* For `8<=r<=13`, every layer from `e=3` through `e=r-5` has the strict
  raw gap, and `e=r-4` is the first failed raw layer.  The endpoint is
  `3r-5`.
* For `r=14,15`, every layer through `e=r-4` is strict, giving `3r-4`.
* For `r>=16`, the preceding layers and `e=r-3` are strict.  The endpoint
  synthesis contributes only a polynomial loss, giving `3r-3`.

At each step all remainder norms, collision injections, singleton
estimates, and lower cumulant blocks use moments through `n-1` only.  The
role profile, finite polarization, and bounded payload list are fixed
before `d` tends to infinity.  A late pair target is fixed once per
suffix partition, and no target is changed from digit to digit.

---

## 10. Abstract and finite-model falsification attempts

I tested the proof against the following extremal models.

1. **Labelled occupancy.**  A direct dynamic program on occupancy vectors
   reproduces the four exact counts and the failure table independently
   of R-539's formulas.
2. **Parity cells.**  Uniform signs subject to an `r`-fold parity relation
   have every proper cell marginal product and a maximal `r`-cell
   correlation.  They saturate axis-line cross blocks but do not violate
   the Wick remainder: all nonleading terms still use `K_s`, `s<=r-2`,
   and retain the explicit `N^-1/2` loss.
3. **Schur extremizer.**  Taking every allowed off-diagonal Gram block to
   be a norm-one partial isometry can saturate `1+D_(r,ell)`.  The bound
   remains depth-uniform because the support row degree is `D_(r,ell)`.
4. **Hilbert--Schmidt extremizer.**  An isometry on the full
   `Theta(N^2)` target pair space saturates the early `N^2` budget.  It
   gives exactly the exponent `N^(n-2)` and no stronger one, but the strict
   raw gap still proves early decay.
5. **Injection extremizer.**  An abstract moment functional can saturate
   the canonical-injection exponent zero for all-pair address partitions.
   Even then, `v+t-n<=-t(r-2)` is strictly negative in every repeated
   source sector.
6. **Bessel extremizer.**  Concentrating all remote projection sequences
   on one common word saturates the aggregate `N^-1/2` estimate.  It still
   tends to zero, and the heavy adjoint supplies the stronger
   `N^((2-r)/2)` factor.

Thus none of the intermediate conclusions relies on a strict inequality
which fails in an abstract contraction model satisfying the stated
hypotheses.  Several estimates are sharp, but every place requiring decay
retains either a strict exponential address gap or an explicit negative
power of `N`.

## Final audit classification

```text
Raw enumeration and infinite threshold:       accepted.
Low-load and endpoint synthesis inputs:        accepted.
Wick-to-distinct reduction:                    accepted; no independence leak.
Repeated-source ledger:                        accepted; degree n not used.
Early/late pair-target chronology:              accepted; target fixed per pi.
Singleton/heavy ledger:                         accepted with clarification above.
Cumulant recursion and polarization:            accepted.
Claimed finite moment windows:                  accepted exactly as stated.
All-orders or multiple-mixing implication:      not claimed and not obtained.
```

Status: completed independent audit.
