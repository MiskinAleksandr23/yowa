# R-756: endpoint tightness, projective response, and the uniform-prefix gate

## 0. Verdict

The registered R-425/R-730/R-749 identities do not presently prove the
Endpoint fusion lemma of R-755.  The obstruction has two logically distinct
parts.

1. The separately rebuilt fixed-depth endpoint measures can escape in an
   early natural scale.  This is the non-tight stress
   `1_(m_1>=d)` from R-755.
2. Even after early-scale escape is removed, tightness alone does not preserve
   a response whose test changes with the depth.  On a compact binary tree,
   the depth-`d` spike

   ```text
   J_d(epsilon_1,...,epsilon_d)
    =1_(epsilon_1=...=epsilon_(d-1)=0, epsilon_d=1)   (0.1)
   ```

   has a probability measure of mean one at every depth, while every branch
   meets its support at most once.  The depth measures are tight but their
   prefix defects have total-variation norm one.

The second firewall has an exact finite-stage same-`T` realization.  In one
Bernoulli shift, put the R-749 majority label at a literal additive word time
`s_d(epsilon)` and its payload at a fixed depth-`d` time `q_d`.  A
superincreasing marked row can be chosen so that

```text
s_d(epsilon)=q_d  iff
epsilon_1=...=epsilon_(d-1)=0, epsilon_d=1.          (0.2)
```

The exact majority conditional-square kernel is then a positive constant
times (0.1).  The underlying main-word times have the R-730 signed-gap bound
on one fixed finitely branching additive binary tree.  No full R-730
proper-face-legal hierarchy is asserted for the auxiliary payload.  This
strengthens the abstract
compactness warning: positivity, finite branching, literal additive
histories, one transformation, a self-generated binary label, and a finite
conditional square still do not manufacture compatible endpoint measures.

The construction is deliberately finite-stage and moving-reader typed.  Its
positive value is created by a marked coordinate coincidence; it is not the
completed R-425/R-749 endpoint of a least-failure hierarchy, not a common
collision-free proper-face graph compiler, and not a counterexample to
multiple mixing.  The Bernoulli shift used below mixes of all orders.

In short: this is not a counterexample to multiple mixing.

There is, however, a precise sufficient estimate.  It is enough to construct
positive depth measures whose successive prefix marginals differ by a
summable amount in total variation.  Exact uniform-prefix extension is the
zero-defect version.  More generally, finite simultaneous endpoint response
plus uniform prefix tightness gives the same conclusion by a diagonal
Prokhorov argument.  Neither estimate follows from the current conditional-
square identities:

```text
R-425: fixed-test WOT diagonal;                     PROVED
R-730: one recursively legal arithmetic hierarchy; PROVED
R-749: positive completed grouped scalar per depth; PROVED

future-reader uniform WOT / uniform-prefix extension; OPEN
summably projective positive endpoint measures;       OPEN
Endpoint fusion / CEPM / DER;                          OPEN.   (0.3)
```

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. What the conditional-square diagonal actually fixes

Use the notation of R-425.  If the marked row is `p(m)` and

```text
Q_m h(x)=h(T^(p_1(m))x,...,T^(p_s(m))x),             (1.1)
```

then, for each fixed bounded `h`,

```text
Q_m h -> Qh weakly in L2.                            (1.2)
```

For fixed bounded `a,h_1,h_2`, the two-star calculation is

```text
lim_m lim_n int a Q_m h_1 Q_n h_2 dmu
 =int a (Qh_1)(Qh_2)dmu.                            (1.3)
```

The R-425 diagonal first chooses `a_M` far enough for finitely many outer
tests and then `b_M` far enough for the corresponding finitely many inner
tests.  At stage `M` the catalogue and its tolerance are fixed before the
two natural indices are selected.  Countably many fixed tests are handled
by letting the selected pair change with `M`.

That last sentence is exactly why (1.3) does not freeze the first endpoint
prefix for all later depths.  At depth `d`, the completed quantized R-749
label depends on the full flat and hence on the suffix levels
`2,...,d`.  When the first coupled R-425 index is exposed, the effective
test against `Q_m h-Qh` is therefore a depth- and suffix-dependent reader.
Choosing a new first pair after that reader is known proves the fixed-depth
rectangle statement of R-755.  Keeping one old pair for all future readers
requires a uniform statement not contained in weak convergence.

One convenient response-specific form of the missing estimate is the
following.  For a frozen prefix length `k`, let `F_k` denote the bounded
family of `L2` readers produced by all later retained endpoint catalogues and
all legal suffixes after the first `k` coupled scales.  A sufficient
future-reader modulus is

```text
omega_k(M)
 :=sup_{m>=M} sup_{h in H_k, psi in F_k}
      |<Q_mh-Qh,psi>| ->0,                           (1.4)
```

where `H_k` is the finite frozen cylinder catalogue at that prefix and the
reader norms are uniformly bounded.  A two-sided version is used when both
arms move.  Relative compactness of `F_k` in `L2` would imply (1.4) from
weak convergence and uniform boundedness.  R-749 proves neither that
compactness nor (1.4).

The distinction is unavoidable for Koopman operators.  In a Bernoulli
shift, with centered coordinate signs `f_j=U^j f_0`,

```text
U^m ->0 weakly on L2_0,
<U^m f_(-m),f_0>=1.                                  (1.5)
```

Thus fixed-test weak convergence gives no bound on a reader chosen after
the moving index.  Formula (1.5) is a functional-analytic quantifier stress,
not an identification of the R-425 endpoint.

### 1.1 Why a martingale shortcut is not available

The exact R-749 frozen-face identity goes in the opposite direction.  If
`A_(k,d)` is the canonical depth-`k` prefix face, then

```text
E(v_d|A_(k,d))
 =r^(-(d-k)/2) iota_(k,d)v_k,

||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (1.6)
```

Consequently every label genuinely factoring through a fixed prefix has
response at most the second line of (1.6), which tends to zero for fixed
`k`.  The response-retaining labels `L_d` are instead functions of the
completed `v_d`; their sigma-fields are not a nested filtration and the
projections `E(.|sigma(L_d))` are not a Doob martingale.  Rescaling (1.6)
does not create a probability-preserving conditional-expectation tower.

There is another typing point.  The compatible marginals of the R-425
conditional laws are probability measures on state coordinates.  Endpoint
fusion asks for probability measures on natural **scale prefixes**.  The
first kind of projectivity does not push forward to the second without a
selection kernel.  Treating the disintegration variable `x` as a law on
R-730 indices would be a category error.

---

## 2. Exact projective criteria which would close the endpoint gate

Let `L_d subset N^d` be the legal coupled prefixes of length `d`, assumed
prefix-closed, and let

```text
K_d:L_d->C,                |K_d|<=B.                 (2.1)
```

All statements below apply to the real part.  The sets `L_d` may incorporate
the R-730 signed-gap recursion and every frozen finite proper-face test.

### Proposition 2.1 (summable prefix fusion)

Let `d_1<d_2<...`.  Suppose there are probability measures `mu_j` on
`L_(d_j)`, a constant `c>0`, and numbers `epsilon_j>=0` such that

```text
int Re K_(d_j) dmu_j >=c,                            (2.2)

|| (pi_(d_j))_*mu_(j+1)-mu_j ||_TV <=epsilon_j,     (2.3)

sum_j epsilon_j<infinity.                           (2.4)
```

Here `pi_(d_j)` deletes the suffix after depth `d_j`, and total variation is
`sup_A|alpha(A)-beta(A)|`.  Then there are compatible probability measures
`nu_j` on `L_(d_j)` satisfying

```text
||nu_j-mu_j||_TV <=sum_(i>=j)epsilon_i.              (2.5)
```

In particular, for every sufficiently large `j`,

```text
int Re K_(d_j)dnu_j>=c/2.                            (2.6)
```

Their projective law on infinite natural branches gives positive endpoint
response at infinitely many depths on a set of positive measure.  Hence at
least one legal branch satisfies DER along an infinite subsequence.

#### Proof

For `ell>j`, push `mu_ell` down to depth `d_j`.  Contraction of total
variation under a measurable map and telescoping (2.3) give

```text
|| (pi_(d_j))_*mu_ell-mu_j ||_TV
 <=sum_(i=j)^(ell-1)epsilon_i.                       (2.7)
```

For fixed `j` these marginals are Cauchy in total variation, so they converge
to a probability `nu_j`; (2.5) follows.  Passing to the limit in the exact
finite-level projection identities makes the `nu_j` projectively
compatible.  Kolmogorov extension gives a countably additive law `nu` on
infinite branches, supported on legal prefixes.

For a real function bounded in absolute value by `B`, changing the measure
by total variation `eta` changes its expectation by at most `2B eta`.
Thus (2.2) and (2.5) imply (2.6) after discarding finitely many `j`.  Put

```text
E_j={Re K_(d_j)>=c/4}.
```

The bound `Re K<=B` and (2.6) give

```text
nu(E_j)>= (c/4)/(B-c/4)=c/(4B-c)>0.                 (2.8)
```

The elementary limsup argument from R-755 then gives
`nu(limsup_j E_j)>0`.  QED.

Exact uniform-prefix extension is simply (2.3) with `epsilon_j=0`: after a
positive law has been chosen at depth `d_j`, extend that very law to a later
legal level while retaining a positive new endpoint mean.  Proposition 2.1
shows that a summable error is enough.  Fixed-depth rectangles give (2.2)
separately but give no estimate at all in (2.3).

### Proposition 2.2 (finite simultaneous response plus tight prefixes)

A weaker compactness formulation is also useful.  Suppose that for every
`L` there is a probability `theta_L` on `L_(d_L)` such that

```text
int Re K_(d_j)(pi_(d_j)m)dtheta_L(m)>=c
                 for every j<=L.                   (2.9)
```

Assume, in addition, uniform prefix tightness: for every fixed `k` and
`eta>0` there is a finite `F_(k,eta) subset L_k` with

```text
theta_L{pi_k m notin F_(k,eta)}<=eta
                 whenever d_L>=k.                  (2.10)
```

Then a diagonal subsequence of all fixed-prefix marginals converges in total
variation to a compatible system.  Passing (2.9) to the limit and applying
the last paragraph of Proposition 2.1 again selects a legal DER branch.

#### Proof

On a countable discrete space, uniform tightness plus diagonal pointwise
convergence gives a probability limit and total-variation convergence.
Apply this successively to prefix lengths `1,2,...` and take one diagonal
subsequence.  Projection identities pass to the limit.  For each fixed
`j`, boundedness of `K_(d_j)` and total-variation convergence preserve the
inequality in (2.9).  The rest is Proposition 3.1 of R-755.  QED.

The two hypotheses in Proposition 2.2 are separate.  Tightness without
simultaneous response is insufficient, and current fixed-depth selection
supplies current-depth response without either uniform tightness or
simultaneous response.

---

## 3. Two independent compactness firewalls

### 3.1 Natural-prefix escape

For

```text
H_d(m_1,...,m_d)=1_(m_1>=d),                        (3.1)
```

every depth admits arbitrarily late legal boxes of mean one, but every
natural branch has `H_d=0` for `d>m_1`.  If `mu_d` is supported where
`H_d=1`, its first marginal satisfies `mu_d{m_1>=d}=1`; the family is not
uniformly tight.  Thus (3.1) violates (2.10) exactly at the first prefix.
No free invariant mean repairs this, since it supplies no countably additive
law on natural branches.

### 3.2 Tight measures can still lose the moving response

Let the legal tree be the compact binary tree and define `J_d` by (0.1).
Put

```text
mu_d=delta_(0,...,0,1) on {0,1}^d.                  (3.2)
```

Then

```text
int J_d dmu_d=1,                                    (3.3)
```

and all prefix laws are automatically tight.  Nevertheless

```text
(pi_d)_*mu_(d+1)=delta_(0,...,0),
|| (pi_d)_*mu_(d+1)-mu_d ||_TV=1.                  (3.4)
```

Every branch has a first `1` or is identically zero, so it belongs to the
support of `J_d` for at most one depth.  In particular

```text
limsup_d {J_d=1}=empty.                              (3.5)
```

This example is important because Prokhorov compactness does hold.  Extending
`mu_d` by zero tails gives weak convergence to the all-zero branch, but the
events `{J_d=1}` move to a new coordinate and disappear in the limit.
Portmanteau does not apply to this changing family of cylinder events.
What fails is (2.9), or equivalently the projective extension estimate
(2.3), not tightness.

---

## 4. A literal additive one-`T` realization of the compact spike

This section puts (3.2)--(3.5) into the exact majority kernel while retaining
one additive hierarchy and the R-730 gap capacity.

Fix an odd `N` and take one two-sided fair Bernoulli shift with independent
tracks

```text
X_(w,n),              1<=w<=N, n in Z.
```

Let

```text
S_n=sum_w X_(w,n),
v_n=N^(-1/2)S_n,
L_n=sign(S_n),
P_n=E(.|sigma(L_n)).                                (4.1)
```

Permutation symmetry gives

```text
beta_N=E|S_n|/N,
c_N=E|S_n|/sqrt(N),

e_N(n,k)
 :=||P_n v_k||_2^2
   -N^(-1)sum_w||P_nX_(w,k)||_2^2
 =gamma_N 1_(n=k),                                  (4.2)

gamma_N=c_N^2(1-1/N)>0.                             (4.3)
```

All the variables in (4.1) are powers of fixed bounded readers under this
one transformation.

Now fix the actual marked-row arity `r>=2`.  Choose positive integers `C_j`
recursively so that, with

```text
P_j(epsilon)=C_j+2^(j-1)epsilon,
```

one has

```text
min_epsilon P_j(epsilon)
 >2(r-1)sum_(i<j) max_epsilon P_i(epsilon).          (4.4)
```

At the two row indices `m=2j+epsilon`, define the literal role times

```text
p_a(2j+epsilon)=a P_j(epsilon),
                 a=0,...,r-1.                       (4.5)
```

The unused first indices may be filled arbitrarily.  Since `P_j(epsilon)`
tends to infinity, (4.5) is a pairwise-separated marked row.  A branch
`epsilon=(epsilon_j)` chooses the increasing natural scale sequence

```text
m_j=2j+epsilon_j.                                   (4.6)
```

Its depth-`d` word times are

```text
s_u(epsilon)=sum_(j<=d)u_jP_j(epsilon_j),
                  u in {0,...,r-1}^d.               (4.7)
```

Condition (4.4) makes every signed digit-difference vector uniquely
recoverable from its integer gap.  For a fixed vector
`delta_j=v_j-u_j`, there are `r-|delta_j|` choices of `(u_j,v_j)`.
Consequently

```text
#{(u,v):s_v-s_u=g}
 =product_j(r-|delta_j|)<=r^d                       (4.8)
```

whenever `g` is realized, and the multiplicity is zero otherwise.  In
particular all word times are distinct.  This is the exact R-730 signed-gap
capacity for the main word row on one fixed binary additive tree, not a
separately rebuilt arithmetic row and not a proof of full proper-face
legality for the auxiliary marked payload below.

Let `1^d` denote the constant role-one history and put

```text
s_d(epsilon):=s_(1^d)(epsilon)
 =sum_(j<=d)C_j+sum_(j<=d)2^(j-1)epsilon_j,

q_d:=sum_(j<=d)C_j+2^(d-1).                         (4.9)
```

Uniqueness of binary expansion gives exactly

```text
s_d(epsilon)=q_d
 iff epsilon_1=...=epsilon_(d-1)=0, epsilon_d=1.    (4.10)
```

Therefore the literal marked finite-stage scalar

```text
K_d(epsilon)
 :=e_N(s_d(epsilon),q_d)
 =gamma_N J_d(epsilon)                              (4.11)
```

has positive mean `gamma_N` under (3.2) at every depth.  Equations
(4.5)--(4.11) use actual integer sums and one common transformation; the
spike is not inserted by an abstract invariant mean.  Yet no branch has
positive `K_d` infinitely often, and the projection defect remains one.

### 4.1 Scope of the stress

The positive value in (4.11) occurs because the majority label block and
payload block coincide.  The main word row (4.7) is collision-free, but
this marked coincidence has not been compiled into the final collision-free
R-425 deleted endpoint with all proper faces.  Moreover, away from the
displayed equality with `s_d`, the auxiliary `q_d` may collide with other
main-word histories; no collision accounting for that enlarged marked
family is asserted.  Also, `q_d` and the tested
payload change with `d`; they are a finite-stage moving catalogue, not the
fixed completed reader of a multiple-mixing counterexample.

Thus (4.11) proves only the following implication firewall:

```text
one fixed binary additive tree with the R-730 signed-gap capacity
+ exact additive same-T histories
+ exact finite conditional-square positivity
+ compact/tight prefix alphabet

does not imply compatible positive endpoint measures.        (4.12)
```

It does not prove that the genuine R-425/R-749 endpoint equals (4.11).  In
fact the Bernoulli transformation used here is mixing of every finite order.

---

## 5. Why the registered physical properties do not exclude the stresses

The chronology ledger is now exact.

1. **R-425 conditional squares.**  Equation (1.3) handles every fixed
   catalogue and produces a changing diagonal sequence.  It supplies no
   future-reader modulus such as (1.4), no law on scale choices, and no
   estimate of the projection defect (2.3).
2. **R-730 signed-gap control.**  Its recursive choice controls signed integer gaps
   once a scale sequence is chosen.  It does not say that endpoint-positive
   children extend an endpoint-positive parent.  The row (4.5) satisfies the
   exact gap capacity while its positive nodes fail this extension maximally.
3. **R-749 grouped positivity.**  The positive scalar is reconstructed after
   completing the whole depth and then quantizing its flat.  The labels at
   different depths are not a filtration.  Formula (1.6) shows that forcing
   them through one fixed prefix destroys, rather than retains, the response.
4. **Diagonal or martingale fusion.**  Enumerating all future catalogues in
   the R-425 determining algebra merely chooses later and later first-scale
   indices.  It recreates the non-tight behavior (3.1).  Holding the first
   index fixed changes the quantifier and requires (1.4).
5. **Weak compactification of graph laws.**  Natural indices escaping to a
   completed joining may have a compact weak limit, but the moving endpoint
   readers need not be equicontinuous at that boundary.  The spike (3.2)
   is the elementary compact warning: weakly convergent laws do not control
   cylinder functions whose depth grows with the law.

Accordingly, the quantifier stress `H_d=1_(m_1>=d)` can be excluded only by
uniform natural-prefix tightness.  Excluding it is not enough: the compact
spike `J_d` additionally requires simultaneous response or projective
extension.  Neither exclusion is a consequence of stationarity, an invariant
mean, conditional-square positivity, or the signed-gap recursion.

---

## 6. Exact handoff

The shortest operational missing lemma is now:

> **Uniform-prefix endpoint extension.**  Along infinitely many depths,
> every already chosen positive legal endpoint law has a legal later
> extension with the same prefix marginal and a uniformly positive new
> endpoint mean.

The summable-error version (2.2)--(2.4) is sufficient and is likely the more
robust target.  A response-weighted proof may replace full total variation
by simultaneous control of a determining cylinder catalogue, but then it
must also prove uniform prefix tightness so that the limiting marginals are
countably additive.  Merely preserving the current moving scalar is not
enough, as (3.2)--(3.5) show.

In the actual conditional-square notation, a practical sufficient route is
future-reader uniformity (1.4), on both arms, strong enough to freeze each
early R-730 scale once and then extend through all later retained catalogues
with summable loss.  That estimate would construct (2.3), hence Endpoint
fusion and DER.  It is not registered.

```text
fixed-depth physical rectangle identity;                   PROVED (R-755)
one-tree signed-gap capacity;                               PROVED (R-730)
projective positive laws -> DER branch;                     PROVED
summable approximate projectivity -> projective laws;       PROVED here

tightness alone -> moving endpoint response;                CLOSED NO
conditional-square WOT -> future-reader uniformity;         OPEN
R-425/R-749 provenance -> uniform-prefix extension;         OPEN
Endpoint fusion / origin-sensitive CEPM or direct DER;      OPEN.   (6.1)
```

The stress in Section 4 is finite-stage and moving-reader only.  No completed
counterexample and no all-orders-mixing theorem is asserted.
