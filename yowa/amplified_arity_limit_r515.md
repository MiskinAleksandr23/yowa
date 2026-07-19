# R-515: amplified arity versus the late-collision chamber

## 0. Scope and verdict

Let `lambda_0` be a marked proper-product off-diagonal defect of arity
`r_0>=3`.  Iterating the R-425 anchor-deleted conditional square gives
marked defects of the same transformation at arities

```text
r_(n+1)=2(r_n-1),
r_n=2^n(r_0-2)+2.                                      (0.1)
```

R-510 licenses the full R-438--R-506 hierarchy separately at every one of
these arities.  Since R-506's one-collision threshold `tau_r` tends to one,
it is tempting to let the amplified arity grow with the hierarchy depth.
This note carries out that calculation with the response, automaton, and
fourth-law constants retained.

The verdict is negative for arity amplification by itself, but there are
two exact positive statements.

1. A normalized top witness can be propagated through the tower with
   exact one-step strength

   ```text
   t_(n+1)=||Q_n F_n||_2^2,
   t_n^2<=t_(n+1)<=Gamma_n^2.                         (0.2)
   ```

   Here `F_n` is the product of the remote coordinate tests and `Gamma_n`
   is the largest individual-cut maximal correlation.  Consequently

   ```text
   t_n>=t_0^(2^n),             Gamma_n<=Gamma_0^(2^n). (0.3)
   ```

   Noisy parity has equality throughout.  Thus amplification preserves a
   per-role exponential response scale; it does not give a response lower
   bound independent of the original defect.

2. At one joining level there is an exact cross-arity reflection
   inequality.  If `rho` is the deleted square of `lambda`, then

   ```text
   |lambda(f tensor F)|^2
      <=||f||_2^2 rho(F tensor conjugate(F)).          (0.4)
   ```

   For a full remote tensor `F`, the right side is a genuine full-top
   coefficient at arity `2(r-1)`.  This is the strongest licensed
   conditional-square comparison found here.

Neither fact eliminates the late chamber.  Put

```text
b_r=r+L_r,
delta_r=log(r^(2r-2)/b_r),
tau_r=delta_r/(delta_r+log r).                        (0.5)
```

The exact large-arity behavior is

```text
c=2-log 2=log(e^2/2),
delta_r=cr-(5/2)log r+O(1),
1-tau_r~(log r)/(cr).                                 (0.6)
```

Writing `k=d-ell` for the number of axes outside the first separating
suffix, the R-506 one-collision exponent is

```text
-1/2[(delta_r+log r)k-d log r].                       (0.7)
```

Thus the formal choice `d~a r/log r`, `a<c`, gives a strict exponential
gain for every fixed `k>=1` before fixed-`r` constants are restored.  Two
boundaries survive.

* `k=0` has exponent `+(d log r)/2`; increasing the arity makes this bound
  worse.
* A terminal light/proper-image letter costs essentially one entire
  `delta_r` step.  From an inner all-two matching there are exactly

  ```text
  r^r(r-1)^r                                          (0.8)
  ```

  outer digit maps which split every matching edge, whereas only
  `u_r+v_r+w_r` of them enter the recurrent R-506 states.  The rest may be
  a final nonconstant letter.  Their ratio to `b_r` is
  `exp(cr+O(log r))`.  After the square root in the Hilbert--Schmidt bound,
  this cancels the nominal `exp(-delta_r/2)` gain at `k=1`.

There is also a decisive quantifier boundary.  The hierarchy of the
amplified row and the conditional square of the old hierarchy have
different interleavings of their ordered row limits.  Identifying them in
order to turn one old collision into two new collisions is an unproved WOT
product/filtered-square interchange.  The old collision otherwise sits
inside a moving block payload and is not an equality block of the new
R-506 word addresses.

Finally, the independent nuclear-mask theorems R-511/R-516 now prove the
complete quadratic endpoint `K_d->0` for every fixed marked row in the
relevant range.  Their exact downstream strength is to extend the physical
Gaussian moment theorem from degree `2r-1` to degree `2r`.  They do not
construct the positive common-word to independent-word rematching forbidden
by R-438, do not give all moments in one fixed hierarchy, and do not by
themselves contradict the existence of the marked PI row.  They close the
late chamber directly by a one-cochannel nuclear equality mask, not by the
variable-arity mechanism rejected here.

---

## 1. Exact response strength along the R-425 tower

Let `lambda` be a PI defect of arity `r`.  Bounded product tests detect its
full top sector.  After centering and normalization, choose real functions

```text
f_i in L_infinity(mu),       int f_i dmu=0,
||f_i||_2=1,                 i<r,                    (1.1)
```

such that

```text
t=|int product_(i<r) f_i(x_i)d lambda|>0.             (1.2)
```

Indeed, bounded rectangles determine the measure, and every term omitting
one coordinate has the same integral under `lambda` and `mu^r`.  Hence a
nonzero difference is detected after applying the coordinatewise
Hoeffding projections.

Fix an anchor `a`, disintegrate

```text
lambda(dx_a,dy)=mu(dx_a)kappa_(x_a)(dy),              (1.3)
```

and put

```text
F(y)=product_(i!=a)f_i(y_i),
q(x_a)=QF(x_a)=int F(y)kappa_(x_a)(dy).               (1.4)
```

The remote proper marginal is product, so `||F||_2=1`.  Also `q` is
centered and

```text
t=|<f_a,q>|.                                         (1.5)
```

Delete the anchor from two conditionally iid arms.  On the two copies of
every remote coordinate, use the inherited tests `(f_i,f_i)`.  Their full
coefficient in the lifted law is exactly

```text
t'=int F(y^0)F(y^1)d rho
   =int q(x)^2dmu(x)=||q||_2^2.                      (1.6)
```

### Proposition 1.1 (inherited-witness recursion)

Starting from (1.1)--(1.2), at every R-425 stage one may retain normalized
bounded individual coordinate tests so that

```text
t_(n+1)=||Q_nF_n||_2^2,
t_n^2<=t_(n+1)<=gamma_(n,a_n)^2<=Gamma_n^2.          (1.7)
```

Consequently

```text
t_n>=t_0^(2^n).                                      (1.8)
```

#### Proof

Equation (1.6) is the exact coefficient of the new test family.  Cauchy--
Schwarz in (1.5) gives `t^2<=||q||_2^2`.  On centered spaces
`Q=J_a^*`, where `J_a` is the individual-cut cochannel, so
`||q||_2<=gamma_a||F||_2=gamma_a`.  The output tests are precisely two
copies of the old remote tests and retain unit `L2` norm.  Thus the same
argument iterates.  QED.

R-448 supplies, for arbitrary choices of the successive anchors,

```text
Gamma_(n+1)<=Gamma_n^2,
Gamma_n<=Gamma_0^(2^n).                              (1.9)
```

Combining (1.8)--(1.9) gives the useful two-sided ledger

```text
t_0^(2^n)<=t_n<=Gamma_n<=Gamma_0^(2^n).              (1.10)
```

Put `q_0=r_0-2` and define the response exponent

```text
alpha_n=-log(t_n)/(r_n-2).                           (1.11)
```

Because `r_(n+1)-2=2(r_n-2)`, (1.7) shows

```text
alpha_(n+1)<=alpha_n,
t_n>=exp[-alpha_0(r_n-2)],
alpha_0=-log(t_0)/q_0.                               (1.12)
```

This is a lower bound for one deliberately inherited witness, not a
uniform lower bound over PI defects.  Pure noisy parity is sharp:

```text
t_n=Gamma_n=|rho|^(2^n)
   =exp[-alpha_rho(r_n-2)],
alpha_rho=-log|rho|/q_0.                             (1.13)
```

Since `rho` may be arbitrarily small, the per-role exponent in (1.12) may
be arbitrarily large.  Qualitative mixing gives no normalization which
forces it below a universal constant.

---

## 2. Exact large-arity hierarchy constants

Use the R-506 notation

```text
mathfrak n_r=(2r)!/2^r,
u_r=r! sum_(j=0)^r(-1)^j binom(r,j)(2(r-j)-1)!!,
v_r=r!2^r binom(r,2),
w_r=2^r binom(r,2),                                  (2.1)

L_r=max(u_r+v_r+w_r,r^(r+2)),
b_r=r+L_r.                                           (2.2)
```

Here `mathfrak n_r` is the total number of labeled all-two letters and
`u_r` counts those which split a fixed inner all-two matching.

### Proposition 2.1 (asymptotic automaton gap)

As `r->infinity`,

```text
u_r~e^(-1/2)mathfrak n_r,
v_r+w_r+r^(r+2)=o(mathfrak n_r),
b_r~e^(-1/2)mathfrak n_r.                            (2.3)
```

Consequently, with `c=2-log 2`,

```text
delta_r=log(r^(2r-2)/b_r)
 =cr-(5/2)log r+(1/2)-(1/2)log(4pi)+o(1),            (2.4)

1-tau_r=log r/(delta_r+log r)
 ~(log r)/(cr),                                      (2.5)

gamma_r=sqrt(b_r)/r^(r-1)
 =(4pi)^(1/4)e^(-1/4)r^(5/4)e^(-cr/2)(1+o(1)).       (2.6)
```

The older all-two constants obey

```text
beta_r=sqrt(mathfrak n_r)/r^(r-1)
 =(4pi)^(1/4)r^(5/4)e^(-cr/2)(1+o(1)),
a_r=r^(1-r)=o(beta_r),
gamma_r~e^(-1/4)beta_r.                              (2.7)
```

#### Proof

Divide the inclusion--exclusion formula for `u_r` by `mathfrak n_r`.
For each fixed `j`, its absolute `j`th term tends to

```text
1/(2^j j!).                                          (2.8)
```

These are the factorial moments of the number of edges shared by a
uniform perfect matching and one fixed matching.  Bonferroni truncation,
followed by letting the truncation grow, gives the no-shared-edge limit
`e^(-1/2)`.  This proves the first assertion of (2.3).

Stirling's formula directly gives

```text
log mathfrak n_r
 =2r log r-(2-log 2)r+(1/2)log(4pi r)+o(1).          (2.9)
```

The logarithms of `v_r` and `r^(r+2)` have leading term only `r log r`,
and `w_r<=v_r`; hence they are negligible relative to `mathfrak n_r`.
Equations (2.4), (2.6), and (2.7) follow from (2.3) and (2.9), and (2.5)
is the definition of `tau_r`.  QED.

For the amplified sequence beginning at arity six, the exact values start
as follows.

```text
r       delta_r       tau_r       beta_r          gamma_r
6       2.4844864     0.5809971   0.351821        0.288736
10      6.5678066     0.7404190   0.0487430       0.0374817
18     15.5436625     0.8432046   0.000544961     0.000421441
34     34.8577620     0.9081297   3.47468e-8      2.69608e-8
66     75.0158078     0.9471040   6.60577e-17     5.13481e-17. (2.10)
```

Thus the numerical support base becomes extraordinarily favorable.  The
remaining issue is not the sign of `delta_r`; it is which boundary layers
actually receive this per-axis gain.

---

## 3. Rewriting the late chamber and restoring terminal entropy

For the dominant equality state `v=2r-1`, R-506 gives

```text
|D_(d,ell,2r-1)|
 <=C_(r,h)sqrt(d+1)
   exp{-1/2[delta_r d-(delta_r+log r)ell]}.           (3.1)
```

Put

```text
k=d-ell.                                             (3.2)
```

Then (3.1) becomes

```text
|D_(d,d-k,2r-1)|
 <=C_(r,h)sqrt(d+1)
   exp{-1/2[(delta_r+log r)k-d log r]}.               (3.3)
```

For a triangular choice

```text
d_r=floor(a r/log r),                                (3.4)
```

the displayed exponential, without its fixed-`r` constant, is

```text
exp{-1/2[(ck-a)r+o(r)]}.                             (3.5)
```

This is the genuine source of the amplified-arity idea.  If `a<c`, every
fixed `k>=1` appears to decay exponentially, while the nominal unresolved
width `(1-tau_r)d_r` stays bounded.

### 3.1 The outer-boundary state `k=0`

At `k=0`, (3.3) reads

```text
C_(r,h)sqrt(d+1) r^(d/2).                            (3.6)
```

There is no `delta_r` gain.  This is the family whose unique collision is
split by the outermost digit of the entire depth word.  No choice of
`r=r(d)` removes it: `ell=d` always lies beyond `tau_r d` because
`tau_r<1` at every finite arity.

### 3.2 A terminal letter consumes one recurrent step

There is a second exact boundary hidden when the fixed-`r` constant in
(3.1) is treated as harmless.  Fix an inner all-two matching `P` on the
`2r` occurrences.  The number of outer digit maps which split every edge
of `P` is

```text
S_r=r^r(r-1)^r.                                      (3.7)
```

To see this, orient the `r` edges.  Color the first endpoint arbitrarily
and the second endpoint by any different color, independently on every
edge.

R-506's recurrent transitions out of `P` are exactly the all-two,
`H_0`, and balanced two-fiber states, in numbers `u_r`, `v_r`, and `w_r`.
An `H_+` letter cannot split every matching edge.  Every other split
nonconstant letter is allowed as the outermost nonconstant letter of a
surviving history; it is terminal rather than recurrent.  Hence the
terminal alphabet has size

```text
T_r=S_r-(u_r+v_r+w_r).                               (3.8)
```

By Proposition 2.1,

```text
T_r~S_r,
log(T_r/b_r)=cr-(1/2)log r+O(1).                     (3.9)
```

Indeed `log S_r=2r log r-1+o(1)`, whereas (2.3)--(2.9) give
`log b_r=2r log r-cr+(1/2)log r+O(1)`.

The path estimate behind R-506 Proposition 4.1 therefore has, in addition
to recurrent paths of size `b_r^k`, terminal paths of size at least the
scale

```text
T_r b_r^(k-1).                                       (3.10)
```

After Cauchy--Schwarz, their extra multiplier relative to `b_r^k` is

```text
sqrt(T_r/b_r)=exp(cr/2+O(log r)).                    (3.11)
```

This is asymptotically the inverse of one `gamma_r` gain, up to powers of
`r`.  Inserting (3.11) into (3.3) replaces `k` by `k-1`, modulo polynomial
factors:

```text
exp{-1/2[(delta_r+log r)(k-1)-d log r]+O(log r)}.    (3.12)
```

In particular, the existing support/HS proof gives no triangular decay at
`k=1`.  This is not merely an unspecified-factor objection: (3.7)--(3.11)
identify the exact terminal entropy which the fixed-`r` constant absorbs.

The factor `2^(r/2)` from the `2^r` oriented lifts in the same Hilbert--
Schmidt estimate is another exponential fixed-`r` constant.  It is harmless
when `r` is fixed and `d->infinity`, but it cannot be discarded in an
arity-depth diagonal.

Thus `tau_r->1` localizes the problem but does not close it.  Amplification
alone leaves at least the `k=0` shell and the terminal `k=1` shell, exactly
where no recurrent automaton step remains from which to earn the entropy
gap.

---

## 4. Response strength and the finite-depth fourth-law scale

The response loss in Section 1 must be compared with the depth needed to
see the R-438 Gaussian/chaos gap.  The following quantitative form is
useful independently of the diagonal audit.

Let `s=r-1`, let `y` be a real bounded Hoeffding-top response on `X^s`, and
suppose that unit vectors `f_1,...,f_s` satisfy

```text
F=f_1 tensor ... tensor f_s,
|<y,F>|=t.                                           (4.1)
```

### Lemma 4.1 (coefficientwise fourth-gap lower bound)

For the decoupled Gaussian chaos `Z_y`,

```text
E Z_y^4-3||y||_2^4>=6t^4.                            (4.2)
```

#### Proof

Condition on the first `s-1` Gaussian blocks.  The last block makes `Z_y`
conditionally Gaussian with random variance `V`, so the left side of
(4.2) is `3 Var(V)`.  Flatten `y` in the first role as a Hilbert--Schmidt
operator `L`.  Conditional expectation with respect to the first Gaussian
block gives

```text
Var(V)>=2||L^*L||_HS^2.                              (4.3)
```

If `g=f_2 tensor ... tensor f_s`, then

```text
t=|<Lf_1,g>|<=||Lf_1||,
||L^*L||_HS^2>=<L^*Lf_1,f_1>^2>=t^4.                (4.4)
```

Equations (4.3)--(4.4) prove (4.2).  QED.

There is also an explicit finite-depth error which is not recorded in the
qualitative statement of R-438.  Put `x=r^(-d)`.  Polarizing R-438's exact
scalar fourth identity gives the one-role four-linear form

```text
m_d=G+x kappa_4,                                     (4.5)
```

where `G` is the sum of the three Wick pairings.  On `L4`, the three
pairings have total form norm at most three and `kappa_4=m_0-G` has norm at
most four.

### Lemma 4.2 (finite-depth fourth errors)

For the physical common-word and independent-word statistics of R-438,

```text
|E(B_[d]y)^4-3||y||_2^4|
 <=4x||y||_4^4,                                      (4.6)

|E(D_[d]y)^4-E Z_y^4|
 <=[(3+4x)^s-3^s]||y||_4^4.                         (4.7)
```

#### Proof

Equation (4.6) is R-438's exact common-word formula and
`|kappa_4(y)|<=4||y||_4^4`.

For an algebraic top tensor, independence of the `s` role systems writes
the fourth moment of `D_[d]y` as `m_d^(tensor s)(y,y,y,y)`.  Expand
`(G+x kappa_4)^(tensor s)-G^(tensor s)`.  A choice with `j` cumulant roles
has at most `4^j3^(s-j)` signed partition terms.  Each term identifies
and/or independently integrates some of four copies of each coordinate;
the resulting four full `X^s` points have marginal law `mu^s`.  Holder
therefore bounds its integral by `||y||_4^4`.  Summing over the nonempty
choices of cumulant roles gives (4.7).  Bounded rectangle approximation
and the coordinatewise top projection extend the result to bounded
`y`.  QED.

Now take the inherited amplified witness of Section 1.  Conditional
expectation gives a response `y_n=J_(n,a)f_(n,a)` with

```text
||y_n||_4<=||f_(n,a)||_infinity<=M,                  (4.8)
```

where `M` is the maximum of the finitely many initial test bounds.  Also
`|<y_n,F_n>|=t_n`.  If

```text
alpha=-log(t_0)/(r_0-2),
d_r~a r/log r,                                       (4.9)
```

then Lemmas 4.1--4.2 guarantee that the finite-depth fourth gap is still
positive on the scale `t_n^4` under the sufficient inequality

```text
a>log 3+4alpha.                                      (4.10)
```

Indeed, the dominant right side of (4.7) is at most

```text
O(r) exp[(log 3-a)r]M^4,                             (4.11)
```

whereas (1.12) and (4.2) give the lower scale
`6 exp[-4alpha r+O(1)]`.

This makes the optimistic diagonal window completely explicit.  If all
fixed-`r` constants were `exp(o(r))` and the `k=0` shell were absent, then
absolute R-506 decay for `k>=1` and fourth-law stabilization could coexist
only if

```text
log 3+4alpha<a<c.                                    (4.12)
```

Even this sufficient window requires

```text
alpha<(c-log 3)/4=0.052060... .                      (4.13)
```

If the endpoint error must be little-oh of the fourth gap, (3.5) instead
requires `(c-a)/2>4alpha`.  Combining this with (4.10) gives the still
stronger necessary window for this estimate,

```text
12alpha<c-log 3,
alpha<0.017353... .                                  (4.14)
```

For a constant prefactor `C_r=exp(kappa r+o(r))`, (4.14) becomes

```text
12alpha+2kappa<c-log 3.                              (4.15)
```

The current R-506 proof contains the oriented-lift factor
`2^(r/2)`, already giving `kappa=(log 2)/2` in this direct bookkeeping;
then (4.15) has no solution even at `alpha=0`.  The terminal factor
(3.11) is larger still and removes a whole recurrent step.  A sharper
origin-specific mask estimate may avoid these triangle-inequality costs,
but that would be a new theorem, not a consequence of `tau_r->1`.

Most importantly, PI nonproductness places no upper bound on `alpha`.
Noisy parity realizes every positive value of `alpha`.  Thus even the
optimistic, constant-free window could never prove the desired theorem for
an arbitrary marked defect.

---

## 5. The licensed cross-arity inequality

The conditional-square origin does give one exact comparison, which is
worth isolating because it states precisely how far a collision response
can be promoted without multiplying WOT limits.

Let `lambda`, `Q`, and `rho` be as in (1.3)--(1.4), now allowing complex
tests.  For `F,G in L2(mu^(r-1))`,

```text
int F(y^0)conjugate(G(y^1))d rho
 =<QF,QG>_(L2(mu)).                                  (5.1)
```

### Proposition 5.1 (one-level reflection inequality)

For `f in L2(mu)` and `F in L2(mu^(r-1))`,

```text
|int f(x)F(y)d lambda|^2
 <=||f||_2^2 int F(y^0)conjugate(F(y^1))d rho.       (5.2)
```

If `F=product_(i!=a)f_i` with every `f_i` centered, the last integral is
the full individual-coordinate top coefficient of the R-425 output at
arity `2(r-1)`.

#### Proof

The left side is `|<conjugate(f),QF>|^2`.  Apply Cauchy--Schwarz and then
(5.1).  Conditional privacy of every incomplete arm makes the displayed
coefficient a full top coefficient.  QED.

This includes the R-457 estimate for one fixed factorable pair-flat
response.  It is also peculiar to conditional-square origin: the right
side is a positive Gram diagonal, not an arbitrary top coefficient.

### 5.1 Why the full one-collision mask is not one such response

After rerooting away from a chosen collision pair, a fixed coefficient can
be written in the form on the left of (5.2).  The complete physical shell,
however, sums target addresses and global injectivity masks.  Abstractly it
has the shape

```text
L=sum_(alpha in A)<f_alpha,QF_alpha>,                (5.3)
```

where `F_alpha` depends on the target address through the requirement that
all other occurrence words avoid it.  Applying (5.2) term by term and one
global Cauchy--Schwarz gives only

```text
|L|^2
 <=(sum_alpha||f_alpha||_2^2)
    (sum_alpha||QF_alpha||_2^2).                     (5.4)
```

The second factor is a sum of amplified top diagonals, while the first
factor pays the target-address multiplicity.  It is not one normalized
top coefficient of `rho`.  Combining the `F_alpha` into one vector inserts
the uncontrolled Gram cross terms

```text
<QF_alpha,QF_beta>,             alpha!=beta.         (5.5)
```

Random signs can isolate the diagonal only in expectation and produce a
depth-dependent entangled block test.  They do not turn (5.4) into a fixed
individual-coordinate tensor to which the amplified hierarchy can be
applied.

### 5.2 A duplicated old collision is not a new address collision

Suppose a target role is chosen disjoint from the unique old collision.
In the static square (5.1), two copies of the remote test indeed contain
two copies of that old collision.  This does not place the amplified
physical coefficient in R-506's `v<=2R-2` address sector at
`R=2(r-1)`.

The reason is chronological.  At depth two, building the hierarchy of the
amplified row nests two R-425 row pairs level by level.  Schematically its
ordered limits are interleaved,

```text
(a_1,b_1) before (a_2,b_2),                          (5.6)
```

whereas taking the conditional square after building the old depth-two
hierarchy groups the complete grids,

```text
(a_1,a_2) before (b_1,b_2).                          (5.7)
```

The exact convention for writing inner versus outer limits reverses both
lists simultaneously; the essential fact is that passing from (5.6) to
(5.7) interchanges at least one pair of moving row limits.  Finite Koopman
powers commute, but their WOT limits need not multiply continuously.  The
standard `U^m->0` weakly with `(U^m)^*U^m=I` already forbids that inference.

Consequently the old duplicated collision is internal to a moving payload
when the new amplified hierarchy is formed.  R-506's equality partition
counts equality of the **new hierarchy word addresses**, not internal
coincidences inside that payload.  Promoting one to the other would be the
ordered-limit compatibility explicitly excluded by R-425 Section 6 and
R-510 Section 5.

Thus (5.2) is a precise new cross-arity inequality, but it supplies no
cross-depth collision-multiplicity inequality.

---

## 6. Fixed-arity quantifiers and the diagonal no-go

The licensed R-506 assertion has the order

```text
for each fixed r, fixed marked row, fixed payload, and fixed epsilon,
let d tend to infinity.                              (6.1)
```

The constants may depend on every object fixed before `d`.  Amplification
instead produces a triangular family

```text
(lambda_n, eta_d^(n), h_n),                          (6.2)
```

in which the joining, row subsequence, hierarchy, cochannel, tests, and
response all change with `n`.  A diagonal choice `d=d_n` is legitimate as
a statement about this triangular family, but it has no backward
consequence for `lambda_0`.

In particular:

1. `lambda_n` is not a marginal extension of `lambda_(n-1)`.  Every proper
   marginal of `lambda_n`, including either incomplete sibling family, is
   product.  The old defect was deleted with the anchor and cannot be
   recovered by coordinate projection.
2. Nonproductness gives `t_n>0` at every finite stage, but permits
   `t_n->0` exponentially in `r_n`, as (1.13) shows.
3. `tau_(r_n)->1` does not remove `ell=d_n`; the `k=0` shell exists at
   every finite stage.
4. Even convergence of the triangular laws to product is compatible with
   every finite `lambda_n` being nonproduct.  There is no closed-set
   contradiction because product belongs to the closure of nonproduct PI
   laws.

R-446's diagonal CLT across amplified arities has exactly this form: one
may choose `d_n` so that more and more moments are Gaussian, but the
response and hierarchy change with `n`.  The construction proves a
triangular-array limit, not all moments for one fixed response and not
order descent.

---

## 7. Exact strength of the R-511/R-516 fixed-`r` endpoint

It is useful to separate the failure of amplification from the value of
the now completed direct late-mask theorem.  R-511/R-516 prove, for one
fixed marked PI row of arity `r>=5`, one bounded centered observable `h`,
and its literal hierarchy, that the full quadratic disjoint endpoint tends
to zero.  R-478 removes the repeated-address sectors, so in the R-457
notation this gives `K_d->0`.  R-457 gives the degree-`2r` cumulant
recursion

```text
kappa_(2r,d+1)
 =r^(1-r)kappa_(2r,d)+c_rK_d+E_d,
E_d->0.                                              (7.1)
```

All other multiplicity profiles at this degree are already controlled.

### Proposition 7.1 (exact downstream consequence)

The R-511/R-516 endpoint theorem, followed by polarization, gives
convergence of all joint moments of total degree `2r` to their Gaussian
values.  Together with R-446/R-459, the physical hierarchy therefore has
Gaussian joint moments through degree `2r`.

It does not follow from this conclusion that the marked PI row is product
or that `T` is mixing of all orders.

#### Proof

With `K_d->0`, (7.1) is a stable affine recursion with multiplier
`r^(1-r)<1` and vanishing forcing, so the degree-`2r` cumulant tends to
zero.  Applying the same statement to linear combinations of a fixed
finite family and polarizing gives all joint degree-`2r` cumulants.  Lower
moments are R-446/R-459.  This proves the first assertion.

The remaining assertions do not follow for the reasons below.  QED.

### 7.1 No hidden positive-rematching bridge

R-438 proves that a state-preserving positive unital map carrying the
common-word statistic to the independently rematched statistic would
contradict their fourth moments.  It does **not** construct such a map.
The physical cochannel identities instead preserve the common address:

```text
C_d A_[d]f=B_[d]C_0f.                               (7.2)
```

Applying the adjoint to the independently rematched statistic returns to
the common sector with the small address coefficient `beta_d`; it does not
give a nonattenuating common-to-independent Markov map.  Vanishing of
`K_d` is a scalar moment statement and supplies no new positive operation.

### 7.2 One additional degree is not the all-moment theorem

R-436's attenuation conclusion first fixes an arbitrary even moment `p`,
lets the copy number/depth tend to infinity in one hierarchy, and only
then sends `p->infinity`.  Gaussian moments through one finite degree
`2r` do not permit that last step.  Higher cumulant orders have new
multiplicity partitions; (7.1) does not inductively control all of them.

Amplifying the arity does not repair this quantifier.  It supplies larger
finite moment ranges in different hierarchies with different response
payloads.  Taking `p_n->infinity` together with `r_n` is the triangular
CLT of Section 6, not an all-moment comparison for one fixed positive
alignment.

Therefore the R-511/R-516 nuclear/trace-mask proof is a genuine and useful
advance: it closes the first unknown moment degree.  It must not be
registered as a multiple-mixing contradiction without a separately
constructed, origin-preserving, state-preserving positive rematching or
another new argument converting that finite moment theorem into order
descent.

---

## 8. Quantifier and provenance audit

1. Every R-425 lift is an ordinary separated one-`T` graph cluster.  No
   relative-product continuity is used in Sections 1 or 5.
2. The response recursion (1.7) uses fixed bounded individual-coordinate
   tests at each finite stage.  It does not choose a test depending on a
   hierarchy row parameter.
3. The maximal-correlation upper recursion and the inherited-witness lower
   recursion concern different extrema and are not reversed.
4. The asymptotics in Section 2 are arity asymptotics only.  They are not
   inserted into an R-506 theorem until the fixed-`r` constants are audited
   in Section 3.
5. The terminal count (3.7) is an exact digit count.  It explains why a
   factor hidden harmlessly in `C_(r,h)` at fixed arity becomes decisive
   in a variable-arity diagonal.
6. No estimate is claimed for the `k=0` shell.  Declaring it negligible
   because its relative width tends to zero would confuse counting depth
   levels with bounding their signed coefficient.
7. Proposition 5.1 squares one fixed response after the joining limit.  It
   is not applied to same-index products of weakly convergent row
   operators.
8. Old payload collisions are never counted as new hierarchy address
   collisions.  That promotion would exchange the ordered limits
   (5.6)--(5.7).
9. The finite-depth fourth error in Lemma 4.2 is an exact partition-form
   bound.  The numerical windows (4.12)--(4.15) are explicitly conditional
   diagnostics, not a contradiction theorem.
10. The R-511/R-516 endpoint vanishing is assigned only the degree-`2r`
    consequence proved by (7.1).  No positive rematching map, all-moment
    theorem, order descent, or unrestricted multiple-mixing conclusion is
    inferred.

## 9. Registered status

The exact outputs are the inherited response recursion (1.7), the
large-arity constants (2.3)--(2.7), the terminal-entropy correction
(3.7)--(3.12), the quantitative fourth-gap/error ledger (4.2),
(4.6)--(4.7), and the licensed one-level cross-arity reflection inequality
(5.2).

They rigorously reject the proposed use of `tau_r->1` as a standalone
closure of R-506's late chamber.  A variable-arity diagonal leaves the
outermost `k=0` collision, pays essentially one full contraction step for
a terminal `k=1` letter, changes the defect strength and hierarchy, and
cannot turn duplicated old collisions into new address collisions without
an unlicensed WOT product.

Status: completed/registered as an exact amplified-arity limit audit and a
new one-level cross-arity inequality.  R-511/R-516's independent direct
nuclear proof closes the quadratic endpoint; the variable-arity mechanism
does not, and no multiple-mixing contradiction is claimed.
