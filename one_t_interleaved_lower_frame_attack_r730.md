# R-730: direct one-`T` interleaved lower-frame attack

## 0. Verdict

This attack does not close the origin bridge, and it does not construct a
counterexample to multiple mixing.  It does isolate, inside the literal
one-transformation geometry, both the strongest positive freezing statement
available from the present inputs and an exact obstruction to the most direct
stationarity argument.

Three statements are proved.

1. **Finite relative-orbit tables can be synchronized.**  Along one common
   subsequence of a marked off-diagonal row, every preassigned finite catalogue
   of bounded coordinate perturbations and signed common-orbit tests can be
   made accurate.  The perturbation radius may tend to infinity, but the
   radius and the finite catalogue at stage `j` must be fixed before the row
   index `m_j` is chosen.  A literal diagonal common shift is already trivial
   by stationarity.
2. **A fixed finite signed-gap dictionary is asymptotically orthogonal to the
   physical flat pair vector.**  After a licensed thinning of the marked row
   and a recursively separated choice of hierarchy scales, every exact signed
   word gap at depth `d` is realized by at most `r^d` ordered word pairs.  With
   `N=r^d`, a union of `K` common-translation gap orbits therefore captures at
   most

   ```text
   2K/(N-1)                                             (0.1)
   ```

   of the squared norm of the unit flat unordered-edge vector.  Thus a fixed
   `K` loses all flat mass; a response of fixed angle requires `Omega(N)`
   distinct exact gap types.  The proof uses actual integer time differences,
   including persistent near-equalities such as gaps `n` and `n+1`.
3. **Compact or bounded-complexity localization would finish Route A.**  A
   quantitative finite-net lemma freezes any positive moving R-519 arm
   response whose payload parameters live in one fixed totally bounded space
   and whose depthwise physical syntheses are uniformly Lipschitz.  More
   strongly, the separately certified R-733 uniform endpoint permits the
   bounded cell-local factors themselves to move with depth: it is enough to
   derive a positive response with uniformly bounded cell-projective rank,
   coefficient mass, and factor `L-infinity` norms.  R-734 similarly kills a
   complete-injective weighted endpoint when its correctly rescaled
   full-depth Schur complexity is subexponential below the certified decay
   rate.

The missing arrow is still the first one:

```text
marked PI coefficient beta
  -> positive mass in a physically normalized, complete-injective,
     bounded-cell-complexity pair arm
  -> R-478/R-506/R-516 (uniformized in R-733) gives zero.   (0.2)
```

R-445 supplies a lower bound in the whole role-top Hoeffding sector.  It does
not supply bounded cell degree, bounded projective mass, the R-519 arm
provenance, or a physically flat address weight.  Stationarity and ordinary
mixing do not add those properties.  The Bernoulli shift gives an exact
one-`T` moving-test stress showing why: `f_n=U^{-n}f` satisfies
`<U^n f_n,f>=1` although every fixed pair mixes.  This is a functional-analytic
stress, not a bad PI cluster and not a counterexample to the target theorem.

Accordingly the outcome is a proved positive conditional closure, a proved
no-go for finite exact-gap localization, and an honest open origin-to-local-
arm step.  No finite/static model from R-721--R-727 is promoted to a one-`T`
counterexample.

---

## 1. Exact input and normalization

Let the marked PI off-diagonal cluster have arity `r` and row times

```text
p_0(m),...,p_(r-1)(m),
min_(a!=b)|p_a(m)-p_b(m)| ->infinity.                 (1.1)
```

After passing to the marked subsequence, its graph joinings

```text
nu_m=(x |->(T^(p_0(m))x,...,T^(p_(r-1)(m))x))_*mu    (1.2)
```

converge to a nonproduct proper-product law `lambda`.  R-445 starts with
bounded centered role tests and a marked coefficient

```text
beta=|int product_(i<r) f_i(x_i) dlambda|>0.          (1.3)
```

Its fixed clipping argument gives, in the notation of that report, a uniform
role-top response bound

```text
||Pi_(role-top) H_d||_2 >= tau^2/(4 sigma)>0.         (1.4)
```

The constants and role tests in (1.4) are fixed before the hierarchy depth
moves.  The space in (1.4), however, contains arbitrarily high physical cell
degree.  It is not the pair arm of R-519.

For the literal ordered hierarchy, a finite depth-`d` unfolding uses

```text
W_d=[r]^d,                 N_d=r^d,
s_u=sum_(j=1)^d p_(u_j)(m_j),       u in W_d.        (1.5)
```

All times are signed integers and the order `m_1,...,m_d` is the chronological
order of the iterated ordinary limits.  No independent transformations are
introduced.

At an amplified even row of arity `R=2t`, R-519 uses

```text
E_d=binom(W_d,2),
A_d={labeled t-tuples of edges with all R endpoints distinct},
x_d=(2 sigma^2/N_d)^t sum_(bold e in A_d)v_(bold e), (1.6)
0<=P_d^arm<=I,
U_d=<x_d,P_d^arm x_d>
   =(2 sigma^2/N_d)^R
     sum_(bold e,bold f in A_d)G_d(bold e,bold f)>=0. (1.7)
```

This normalization is fixed throughout this report.  R-478 removes the
collision completion and R-516 removes the complete-injective part, so for
every already licensed bounded local payload

```text
U_d ->0.                                               (1.8)
```

The issue is not positivity or the upper estimate.  It is the absent lower
bound connecting (1.4) to (1.7).

---

## 2. What one common subsequence really gives

Write

```text
S_q(x_0,...,x_(r-1))
  =(T^(q_0)x_0,...,T^(q_(r-1))x_(r-1)),
q in Z^r.                                             (2.1)
```

The diagonal choice `q=(c,...,c)` is a common translation of the source
point and hence

```text
int Phi o S_(c,...,c) dnu_m=int Phi dnu_m,
int Phi o S_(c,...,c) dlambda=int Phi dlambda.        (2.2)
```

Thus literal common-shift uniformity is exact but contains no localization
information.  The nontrivial finite data are **relative coordinate
perturbations**, namely `q` modulo the diagonal subgroup.

### Lemma 2.1 (finite expanding relative-orbit tables)

Fix:

- a sequence `L_j<infinity`, chosen in advance;
- tolerances `epsilon_j downarrow 0`;
- at stage `j`, a finite catalogue `C_j` in the licensed joining-topology
  test algebra: finite linear combinations of bounded coordinate products
  `prod_i f_i(x_i)`, including any desired finite products of earlier
  coordinate-perturbed role tests.

There is a cofinal subsequence `m_j` such that

```text
max_(Phi in C_j, q in [-L_j,L_j]^r)
 |int Phi o S_q dnu_(m_j)-int Phi o S_q dlambda|
 <=epsilon_j,                                          (2.3)
```

and simultaneously the row-gap lower bounds required at stage `j` may be
made arbitrarily large.

#### Proof

For fixed `j`, the set of pairs `(Phi,q)` in (2.3) is finite.  The declared
test algebra is stable under every fixed `S_q`, so each `Phi o S_q` is a
licensed fixed joining-topology test and (1.2) makes its error tend to zero.
Take the maximum of finitely many convergence thresholds and also the finite
threshold required by (1.1).  Choose `m_j` beyond that maximum and beyond
`m_(j-1)`.  Repeat.  QED.

No convergence for an arbitrary entangled `L-infinity(X^r)` test is asserted.
Graph joinings are singular, so such a strengthening would require a separate
common approximation argument and is not part of Lemma 2.1.

The quantifier order is essential:

```text
(L_j,C_j,epsilon_j fixed) -> choose m_j.              (2.4)
```

There is no rate uniform over an observable or perturbation selected as a
function of the currently moving row index.  Lemma 2.1 therefore synchronizes
all finite calculations needed at each completed depth, but it gives neither
a depth-independent finite dictionary nor control of a fresh moving response.
Ordinary mixing may subsequently remove a fixed pair of tests at a sufficiently
large signed separation; it supplies no uniform threshold over the unbounded
moving unit ball.

---

## 3. Exact signed-gap capacity

This section uses only the marked row (1.1), the integer-valued additive
geometry (1.5), and allowed subsequence thinning.

For an oriented digit edge `e=(a,b)` (loops included), put

```text
Delta_e(m)=p_b(m)-p_a(m).                             (3.1)
```

There are finitely many differences `Delta_e-Delta_f`.  Pass once to a
common subsequence on which each such integer sequence is either eventually
constant or has absolute value tending to infinity.  This extraction is
mandatory: merely being nonconstant would not exclude bounded oscillation.
Define

```text
e~f  iff  Delta_e(m)-Delta_f(m) is eventually constant. (3.2)
```

### Lemma 3.1 (gap classes are partial matchings)

Every class in (3.2) contains at most `r` oriented digit edges.  The zero
class consists of the `r` loops.

#### Proof

If `(a,b)` and `(a,c)` are in one class, then

```text
Delta_(a,b)-Delta_(a,c)=p_b-p_c                      (3.3)
```

is eventually constant.  By (1.1), this forces `b=c`.  The same argument
with a shared endpoint forces the starting roles to agree.  Thus a nonzero
class is a partial matching from the set of starting roles to the set of
ending roles and has size at most `r`.  A nonloop cannot be in the zero
class by (1.1), while all `r` loops have gap zero.  QED.

The relation deliberately retains persistent near-equalities.  For example,
the legal separated row

```text
{0,n,2n+1}                                             (3.4)
```

has digit gaps `n` and `n+1` in the same class.  They are not silently
declared equal.

Choose one infinite sequence of hierarchy scales recursively.  Having chosen
`m_1,...,m_(j-1)`, let `G_(j-1)` be the finite set of all signed lower word
gaps

```text
G_(j-1)
 ={sum_(ell<j) Delta_(e_ell)(m_ell): e_ell digit edges},
B_(j-1)=max_(g,h in G_(j-1))|g-h|.                   (3.5)
```

Choose `m_j` so late that

```text
|Delta_e(m_j)-Delta_f(m_j)|>B_(j-1)                  (3.6)
```

whenever `e` and `f` lie in distinct classes.  This is possible because
there are finitely many interclass pairs and every one escapes.  The same
choice may satisfy the finite orbit-table requirements of Lemma 2.1.

### Theorem 3.2 (signed-gap multiplicity)

For the depth-`d` word times

```text
s_u=sum_(j=1)^d p_(u_j)(m_j),                        (3.7)
```

and every signed integer `g`,

```text
#{(u,v) in W_d^2:s_v-s_u=g}<=r^d=N_d.                (3.8)
```

In particular the word times are pairwise distinct.

#### Proof

Let `M_j(g)` be the multiplicity in (3.8) using the first `j` levels and
put `M_0(0)=1`.  For a fixed target gap `g`,

```text
M_j(g)=sum_e M_(j-1)(g-Delta_e(m_j)).                (3.9)
```

Suppose nonzero summands in (3.9) came from edges `e,f` in distinct classes.
Then there would be lower gaps `a,b in G_(j-1)` with

```text
g=Delta_e(m_j)+a=Delta_f(m_j)+b,
|Delta_e(m_j)-Delta_f(m_j)|=|b-a|<=B_(j-1),          (3.10)
```

contradicting (3.6).  Hence at most one top gap class contributes.  By
Lemma 3.1 that class has at most `r` edges, and induction gives

```text
M_j(g)<=r max_h M_(j-1)(h)<=r^j.                     (3.11)
```

For `g=0`, the `N_d` diagonal pairs already attain the upper bound, leaving
no room for a collision between distinct words.  QED.

The proof does **not** claim that the entire vector of digit-gap classes is
unique.  In (3.4), same-class constants from later levels can cancel a
difference at an earlier level.  Recursion (3.9), not a false mixed-radix
uniqueness claim, is what proves (3.8).

### Corollary 3.3 (finite common-translation dictionaries are flat-null)

Let

```text
E_d=binom(W_d,2),       M_d=|E_d|=N_d(N_d-1)/2,
z_d=M_d^(-1/2)sum_(e in E_d)delta_e.                 (3.12)
```

For a positive integer `g`, let the exact unoriented gap orbit be

```text
O_g={{u,v}:|s_u-s_v|=g}.                             (3.13)
```

It already contains every additive common translate of an available pair;
adding both signs does not enlarge the unoriented orbit.  By (3.8),
`|O_g|<=N_d`.  If `V_D` is any coordinate subspace supported on the union of
`K` such orbits, with the set `D` of gaps fixed before depth moves, then

```text
||Proj_(V_D) z_d||_2^2
 <=K N_d/M_d=2K/(N_d-1) ->0.                         (3.14)
```

Overlaps only improve the estimate.  Conversely, a projection norm at least
`alpha>0` requires

```text
K>=alpha^2(N_d-1)/2.                                 (3.15)
```

This is an exact one-`T` obstruction to a proof which tries to turn
stationarity into finitely many representative pair gaps.  It is not a
no-go theorem for every Route-A argument: a genuinely collective lower frame
may couple `Omega(N_d)` moving gaps, and a nonlinear identity could use more
than pair-gap support.

---

## 4. Positive localization lemmas

### 4.1 Projective extraction from the role-top response

The following elementary estimate identifies one sufficient quantitative
input.  Let `H` be a Hilbert vector with `||H||>=c`, and suppose

```text
H=sum_(a=1)^K gamma_a v_a+E,
||v_a||<=1,      sum_a|gamma_a|<=L,      ||E||<=delta<c. (4.1)
```

Then

```text
max_a |<H,v_a>|
 >=[||H||^2-||H||delta]/L
 >=c(c-delta)/L.                                     (4.2)
```

Indeed, pair (4.1) with `H` and use the triangle inequality.  For
`delta<=c/2`, one product atom has coefficient at least `c^2/(2L)`.

Applied to (1.4), this would extract a product witness if the role-top
response admitted a uniformly bounded projective approximation.  That is
precisely an extra hypothesis, not a consequence of the Hilbert lower bound.
R-728's diffuse-character stress shows that the required projective mass can
diverge while the Hilbert norm stays nonzero.

Even (4.2) is only a role-product coefficient.  To enter (1.7) one must also
prove that the selected atom has centered two-cell payloads, the required
physical cut and chronology, complete-injective provenance after collision
removal, and the exact `N_d^(-R)` flat address normalization.  This second
typing step is open.

### 4.2 A correctly typed compact freezing lemma

Compactness across unrelated depth Hilbert spaces is meaningless.  We use one
fixed parameter space instead.

Let `C` be a finite set of physical cuts/states, let `(K,dist)` be one fixed
totally bounded admissible payload-parameter space, and for every depth and
cut let

```text
S_(d,c):K ->H_(d,c)^arm,
x_(d,c)(xi)=S_(d,c)(xi),
||x_(d,c)(xi)||<=1,
||x_(d,c)(xi)-x_(d,c)(zeta)||<=L dist(xi,zeta).       (4.3)
```

The different spaces `H_(d,c)^arm` are never compared to one another.
Comparison occurs only after the two parameters have been synthesized into
the same depth space.  In the actual hierarchy, `K` may be the fixed
one-cell payload space and `S_(d,c)` the canonical physical pair/arm
synthesis.  If one instead wishes to say that depthwise response vectors
themselves are precompact, one must first specify the canonical face
isometries

```text
I_(d,c):H_(d,c)^arm ->H_infinity                    (4.4)
```

into a common inductive-limit Hilbert space and assert precompactness there.
No such cross-depth assertion is assumed below.

Let `0<=P_(d,c)<=I` and define the normalized arm form

```text
q_(d,c)(xi)=<x_(d,c)(xi),P_(d,c)x_(d,c)(xi)>.        (4.5)
```

For all parameters,

```text
|q_(d,c)(xi)-q_(d,c)(zeta)|
 <=(||x(xi)||+||x(zeta)||)||x(xi)-x(zeta)||
 <=2L dist(xi,zeta).                                 (4.6)
```

Suppose on an infinite set `J` there are moving choices `(c_d,xi_d)` with

```text
q_(d,c_d)(xi_d)>=epsilon>0.                          (4.7)
```

Choose a finite `epsilon/(4L)`-net in `K` (with the case `L=0` trivial),
using net points from the admissible class.  Replace every `xi_d` by a net
point.  Equation (4.6) leaves response at least `epsilon/2`.  Pigeonhole over
the finite net and finite `C`; one fixed pair `(c_*,xi_*)` satisfies

```text
limsup_(d in J) q_(d,c_*)(xi_*)>=epsilon/2.           (4.8)
```

For the unnormalized exact R-519 vector (1.6), the same proof has constant
`2AL` when `||x_d(xi)||<=A`; alternatively normalize the synthesis and retain
its explicit scalar outside the form.  No `N_d` factor may be dropped.

Lemma (4.8) is a complete compact closure, but its hypotheses include the
moving lower bound (4.7) and a uniform synthesis modulus.  The raw coefficient
`beta` supplies neither.

### 4.3 The stronger bounded-complexity endpoint now available

R-733 proves that literal freezing of the one-cell functions is unnecessary.
If, at each completed depth, every role-pair payload is a sum of at most `K`
centered bounded elementary tensors, with coefficient `ell1` mass and factor
`L-infinity` norms bounded by one depth-independent `B`, then both the
collision and complete-injective aggregates tend to zero uniformly.  The
functions, coefficients, target role, and finite cut state may move with
depth, provided they do not move with the currently active row parameter.

Therefore the sufficient Route-A premise can now be stated as

```text
there exist fixed K,B,epsilon>0 and completed-depth payloads xi_d
in the R-733 class whose exactly normalized physical arm response
is at least epsilon on infinitely many depths.        (4.9)
```

No compactness or fixed dictionary is needed after (4.9).  What remains open
is deriving (4.9) from (1.4).

The weighted extension R-734 gives a complementary address statement.  If a
surviving complete-injective endpoint has full-depth occurrence weight `w_d`,
then in the exact normalization

```text
|D_d^inj[w_d]|
 <=C sqrt(d+1)exp(-kappa_r d)Lambda_S(w_d).           (4.10)
```

Thus a nondecaying endpoint must have exponentially growing Schur multiplier
complexity.  The rescaling firewall is decisive: a unit Hilbert response
`q_d tensor g_d` corresponds to a physical occurrence weight multiplied by
`N_d^r`, and it may also leak outside the complete-injective rectangle.
Neither stationarity nor (1.4) supplies a subexponential `Lambda_S`.

---

## 5. A genuine one-`T` moving-test stress

Let `T` be the two-sided Bernoulli shift and let `f(x)=x_0` be the centered
unit coordinate sign.  With `U h=h o T`, put

```text
f_n=U^(-n)f.                                         (5.1)
```

Then

```text
<U^n f_n,f>=<f,f>=1                                  (5.2)
```

for every signed `n`, although mixing gives

```text
<U^n h,k> ->0                                        (5.3)
```

for every two fixed centered tests `h,k`.  On the cyclic coordinate
subspace the maximal spectral measure is Haar measure and the moving
cross-spectral densities are `z^(-n)`.  They satisfy

```text
||z^(-n)||_1=1,
||z^(-n)-z^(-m)||_1=4/pi       (n!=m),               (5.4)
```

so they are uniformly integrable and individually Rajchman but have no
norm-precompact subsequence.  Equivalently, the multiplication operators
`M_(f_n)` converge to zero in WOT while `M_(f_n)^2=I`.

This is exactly one transformation, not a finite joining compiler.  It proves
that ordinary mixing cannot be applied uniformly to a response selected at
the same moving time.  It does **not** produce a nonproduct PI off-diagonal
cluster, violate any R-519 endpoint, or disprove multiple mixing.  A Route-A
proof must extract additional compactness, bounded cell-projective complexity,
or a new physical identity from the marked coefficient.

---

## 6. Mandatory stress audit R-721--R-727

| Input | What it tests here | Outcome |
|---|---|---|
| R-721 finite origin catalogue | Any finite list of relative-orbit moments can be compiled near iid | Lemma 2.1 is finite at each stage and claims no lower frame, so there is no conflict; finite catalogues alone cannot yield (4.9) |
| R-722 minimal scalar tomography | A rigid scalar terminal still lacks physical provenance | The signed-gap and compact lemmas do not infer a typed pair arm from scalar data |
| R-723/R-724 all-anchor Gram data | Simultaneous positive finite tables need not expose the flat direction | Equations (3.14) and (4.2) require support/projective information not contained in those Gram tables |
| R-725 grouped conditional tower | Repeated positive grouped histories can survive while coherent histories are rare | No grouped-to-interleaved exchange is used |
| R-726 first `01/10` histories | One-axis Gram laws do not identify opposite nested orders | Exact common translation preserves a signed configuration; it does not exchange the `01` and `10` ordinary limits |
| R-727 all-depth zero-angle Gram stress | Licensed PSD marginals can annihilate the flat history vector | This is consistent with (1.8); the missing premise remains the positive local lower bound (4.9) |

R-728 adds the projective-mass firewall used after (4.2): residual energy may
remain diffuse with no bounded coherent decomposition.  R-732 supplies the
matching spectral statement: norm-precompact cross-spectral densities would
license uniform Rajchman decay, while (5.1)--(5.4) show common one-`T` origin
does not imply that compact envelope.

None of the finite/static/grouped stresses is cited as a dynamical
counterexample.  The only dynamical stress in this report is the Bernoulli
moving-test identity, and its deliberately limited conclusion is nonuniformity
over moving observables.

---

## 7. Exact proof-status handoff

The direct attack establishes the following arrows:

```text
ordinary graph convergence
  -> one common subsequence for every prescribed finite expanding
     relative-coordinate orbit catalogue;                         PROVED

signed additive one-T row geometry
  -> each exact word gap has multiplicity <=N
  -> fixed K gap orbits have flat squared mass <=2K/(N-1);         PROVED

moving positive normalized arm + fixed totally bounded payload
parameter space + uniform physical synthesis modulus
  -> one fixed payload/cut has positive limsup;                    PROVED

moving positive arm in fixed bounded cell-projective class
  -> contradiction by the uniform R-733 endpoint;                 SUFFICIENT

marked coefficient beta
  -> either of the preceding moving positive local-arm premises;  OPEN
```

In particular, stationarity is exact only along the diagonal translation
action, and ordinary mixing is pointwise only for fixed tests.  These facts do
not turn (1.4) into (4.9).  The gap-capacity theorem rules out one tempting
finite-orbit implementation, not every possible collective lower frame.

There is therefore no complete proof and no one-`T` PI counterexample in
R-730.  The useful remaining target is narrower than R-729's original fixed-
dictionary formulation: derive depth-independent **bounds on cell-projective
complexity and physical address flatness**, not literal equality of the
depthwise payload functions.
