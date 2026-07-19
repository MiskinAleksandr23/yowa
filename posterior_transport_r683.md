# R-683: martingale transport of chronological posteriors

Status: **completed audit; no order descent**.

The unrestricted Rokhlin multiple-mixing assertion is not proved here, and
no counterexample to it is constructed.  The strongest literal one-source
statement is a common-tail martingale-transport star: after an arbitrary
signed bad row is put in one fixed chronological order, every posterior at
every reveal cut is, up to an ordinary `L1` error tending to zero, a
conditional expectation of one fixed tail posterior.  This is compatible
across different rows because all conditional expectations live on the same
source.

That statement does **not** order the posteriors from two different rows.
Their observation sigma-fields are not nested.  It gives neither a cross-row
peacock nor a bicausal coupling between the row filtrations.  Standard
strictly convex martingale costs are also exhausted by their endpoint laws:
all Bregman costs telescope.  Fair hard and soft parity make the one-row
posterior energy a single final jump and make every interior moving-parity
cut an equality case.  A primitive finite-state Markov compiler realizes the
same complete law on every one prescribed finite signed shape.

The first statement that would make the route descend is therefore a
cross-row **fixed proper-role** localization theorem.  In an exact form it
already produces a bad correlation with fewer than the least number of roles
and is solution-strength.  Martingale optimal transport, convex order, and
strict convexity do not supply it.

## 1. Target and quantifier ledger

Let `(X, B, mu, T)` be an invertible probability-preserving system.  Write

```text
U^n f = f o T^n.
```

Suppose `r>=3` is a least failed order.  Thus there are fixed measurable
sets `A_0,...,A_(r-1)`, integer rows `a_i(m)`, and `rho!=0` such that

```text
min_(i!=j) |a_i(m)-a_j(m)| -> infinity,                 (1.1)

mu(intersection_i T^(-a_i(m)) A_i)-product_i mu(A_i)
    -> rho                                                (1.2)
```

along an ordinary subsequence.  There are only `r!` order types.  Pass once
to a subsequence on which a single permutation `sigma` orders every row,
carry the fixed role sets through that permutation, and apply one common
translation to every entry of a row.  Then

```text
0=n_0(m)<n_1(m)<...<n_(r-1)(m),
min_j (n_(j+1)(m)-n_j(m)) -> infinity.                  (1.3)
```

This is the only sorting used below.  It does not replace an arbitrary row
by its increasing rearrangement separately at every `m`; the permutation is
fixed on the retained subsequence.  Negative and interlaced original times
are therefore retained exactly up to a legal common translation and a
finite-permutation subsequence.

Put `B_j=A_(sigma(j))`, `p_j=mu(B_j)`, and

```text
S=1_(B_0),                 p=p_0,
X_(j,m)=U^(n_j(m)) 1_(B_j),       1<=j<=r-1.             (1.4)
```

All readers, the system, and `r` remain fixed as `m->infinity`.  Passing to
finite joined names instead of the displayed binary readers changes none of
the arguments.  No Cesaro averaging, density-one replacement, rate of
mixing, positive-time hypothesis on the original rows, or moving reader is
used in the positive lemmas.

## 2. The exact least-order posterior jump

For `I subseteq {1,...,r-1}`, let

```text
G_(m,I)=sigma(X_(j,m):j in I),
M_(m,I)=E(S | G_(m,I)).                                  (2.1)
```

Let `I_k={1,...,k}` and abbreviate `G_(m,k),M_(m,k)`.  The following is the
fixed-secret version of the pure full-reveal ledger.

**Lemma 2.1 (proper posteriors vanish and the full posterior spreads).**
For every proper `I subsetneq {1,...,r-1}`,

```text
||M_(m,I)-p||_1 -> 0.                                    (2.2)
```

For the full coalition, after retaining the bad subsequence,

```text
liminf_m ||M_(m,r-1)-p||_1 >= 2|rho|.                    (2.3)
```

Here `rho` is the set-intersection defect in (1.2), after the harmless
`o(1)` lower-order correction described in the proof.

**Proof.**  For proper `I`, every atom of `(S,(X_(j,m))_(j in I))` is a
correlation of at most `|I|+1<=r-1` fixed events at pairwise-separated
times.  Least-order minimality makes its finite joint table converge to the
product table.  On a fixed finite alphabet this is total-variation
convergence, and the denominator-free identity

```text
||E(S-p | G)||_1 = sum_(C atom of G) |E((S-p)1_C)|        (2.4)
```

gives (2.2).

Let `D_m={X_(1,m)=...=X_(r-1,m)=1}`.  Lower-order mixing on the remote
`r-1` roles gives `P(D_m)->product_(j>=1)p_j`, so (1.2) implies

```text
c_m:=E((S-p)1_(D_m)) -> rho.                             (2.5)
```

Since `E(M_(m,r-1)-p)=0`,

```text
E|M_(m,r-1)-p|
 =2 sup_(C in G_(m,r-1)) |E((M_(m,r-1)-p)1_C)|
 >=2|c_m|.                                                (2.6)
```

This proves (2.3).  `square`

For the chronological reveal filtration, `M_(m,k)` is a bounded martingale
in `k`.  Consequently its laws form a finite peacock:

```text
Law(M_(m,k)) <=_cx Law(M_(m,k+1)).                       (2.7)
```

Equation (2.2) says that, in the least-order limit, every step before the
last is the point mass `delta_p`; (2.3) says the final law has nonzero
spread.  Convex order permits exactly this behavior.  It does not require
some earlier reveal to carry information.

## 3. The strongest one-`T` lemma: a common-tail transport star

Take one fixed finite partition `alpha` containing the level sets of all the
fixed role readers.  Define the decreasing remote-future filtration

```text
F_N^+ = join_(ell>=N) U^ell alpha,
T_+   = intersection_(N>=1) F_N^+,
Z_N   = E(S | F_N^+),
H     = E(S | T_+).                                      (3.1)
```

The reverse martingale theorem gives `Z_N->H` in `L1` and, since all
variables lie in `[0,1]`, also in every `Lq`, `1<=q<infinity`.

**Theorem 3.1 (simultaneous common-tail posterior transport).**  Let the
rows and readers satisfy (1.3)--(1.4), and put `N_m=n_1(m)`.  For every
finite `r`, every row `m`, and every chronological cut `0<=k<=r-1`, define

```text
tilde M_(m,k)=E(H | G_(m,k)).                             (3.2)
```

Then:

1. `G_(m,k) subseteq F_(N_m)^+`, and exactly

   ```text
   M_(m,k)=E(Z_(N_m) | G_(m,k)).                          (3.3)
   ```

2. Uniformly over the finitely many cuts,

   ```text
   ||M_(m,k)-tilde M_(m,k)||_1
       <= ||Z_(N_m)-H||_1 -> 0.                          (3.4)
   ```

3. For a fixed row the variables `tilde M_(m,k)` form a martingale in
   `k`, so

   ```text
   Law(tilde M_(m,k)) <=_cx Law(tilde M_(m,k+1))
                         <=_cx Law(H).                    (3.5)
   ```

4. All rows and all cuts in (3.5) use the **same** terminal variable `H`
   on the same probability space.  In particular `(tilde M_(m,k),H)` is an
   actual martingale coupling:

   ```text
   E(H | tilde M_(m,k))=tilde M_(m,k).                   (3.6)
   ```

5. For the quadratic cost,

   ```text
   E H^2-E tilde M_(m,k)^2
      =E(H-tilde M_(m,k))^2.                             (3.7)
   ```

   More generally, if `phi` is strictly convex on `[0,1]`, conditional
   Jensen gives

   ```text
   E phi(tilde M_(m,k)) <= E phi(H),                     (3.8)
   ```

   with equality exactly when `H=tilde M_(m,k)` almost surely.

**Proof.**  Every observation time in `G_(m,k)` is at least `N_m`, which
proves the containment.  The tower property for
`G_(m,k) subseteq F_(N_m)^+` gives (3.3).  Conditional expectation is an
`L1` contraction, so

```text
||E(Z_(N_m)-H | G_(m,k))||_1
    <=||Z_(N_m)-H||_1,                                  (3.9)
```

which is (3.4).  The sigma-fields `G_(m,k)` are nested in `k`; another use
of the tower property proves the martingale assertion and (3.5).  Since
`sigma(tilde M_(m,k)) subseteq G_(m,k)`, (3.6) follows by conditioning (3.2)
again.  Expanding the square and using
`E(H tilde M)=E(tilde M)^2` proves (3.7).  Conditional Jensen proves (3.8),
and strictness gives the equality classification.  `square`

The coupling in (3.6) is an origin-sensitive improvement over looking only
at a cluster law: the fixed terminal `H` comes from the literal containment
of every remote row in one decreasing tail of the one transformation.
Combining Lemma 2.1 with (3.4) shows

```text
liminf_m ||tilde M_(m,r-1)-p||_1 >=2|rho|,
||H-p||_1>=2|rho|.                                       (3.10)
```

This is the exact strongest lemma of R-683.

### What Theorem 3.1 does not say

For different rows `m` and `ell`, neither

```text
G_(m,r-1) subseteq G_(ell,r-1)
```

nor its reverse is available.  A common convex-order upper bound does not
compare two children.  Thus Theorem 3.1 does **not** imply

```text
Law(tilde M_(m,r-1)) <=_cx Law(tilde M_(ell,r-1))         (3.11 false)
```

in either chronological direction.  The common-source coupling of the two
posteriors is not automatically a martingale coupling between them, and a
bicausal coupling of their full reveal processes is an even stronger extra
condition.  Kellerer/Strassen terminology does not create the missing
nestedness.

On a finite zero-entropy generator the remote future tail can be the whole
factor.  Then `H=S`, (3.5) merely says that every experiment is less
informative than observing the secret itself, and (3.10) has no rigidity
content.

## 4. Powers alone do not order cross-row posterior laws

There is a direct one-transformation stress against any generic claim that
later powers yield a cross-row peacock.

For `k>=1`, set

```text
a_(2k-1)=16^(-k),       a_(2k)=2*16^(-k).                (4.1)
```

The continuous spectral density

```text
w(t)=1+2 sum_(n>=1) a_n cos(nt)                          (4.2)
```

satisfies

```text
sum_n |a_n|=1/5,             w(t)>=3/5.                  (4.3)
```

It therefore defines a nondegenerate stationary centered real Gaussian
process `(G_n)` with `E G_0^2=1` and `E(G_0G_n)=a_n`.  Since `a_n->0`, finite
Gaussian blocks at mutually escaping translates have vanishing
cross-covariance matrices and hence product limits.  Its shift is mixing of
all finite orders.

Use the one fixed binary reader

```text
S=sign(G_0),        Y_n=sign(G_n).                       (4.4)
```

The bivariate Gaussian sign formula and symmetry give

```text
c_n=E(SY_n)=(2/pi)arcsin(a_n),
E(S | Y_n)=c_n Y_n.                                      (4.5)
```

Thus the posterior-mean law is the symmetric two-point law on
`{-c_n,c_n}`.  Its quadratic convex energy increases from time `2k-1` to
the later time `2k`, then decreases from `2k` to `2k+1`.  No chronological
convex-order direction holds across all rows.

This example is deliberately **not** a least-order counterexample: all its
posterior spreads tend to zero and the Gaussian system is mixing of every
order.  Its role is exact and narrower.  It proves that stationarity,
mixing, common powers, and a fixed reader do not by themselves supply the
cross-row peacock or bicausal hypothesis which the transport route would
need.

## 5. Strict martingale costs add no coupling rigidity

The following elementary identity covers the usual quadratic and entropy
posterior energies.

**Lemma 5.1 (Bregman martingale-cost identity).**  Let `(V,W)` be bounded
real random variables with `E(W|V)=V`.  Let `phi` be convex and
differentiable on an open interval containing the essential ranges of
`V,W`, and put

```text
D_phi(w,v)=phi(w)-phi(v)-phi'(v)(w-v).                   (5.1)
```

Then

```text
E D_phi(W,V)=E phi(W)-E phi(V).                          (5.2)
```

For a finite martingale `(V_k)_(k=0)^q`,

```text
sum_(k<q) E D_phi(V_(k+1),V_k)
    =E phi(V_q)-E phi(V_0).                              (5.3)
```

If `phi` is strictly convex, one increment has zero cost exactly when its
endpoints agree almost surely.

**Proof.**  The missing linear term has expectation

```text
E[phi'(V)(W-V)]
 =E[phi'(V) E(W-V|V)]=0.                                 (5.4)
```

This proves (5.2); summing telescopes.  Strict convexity gives the equality
case pointwise.  `square`

Consequences:

* for `phi(v)=v^2`, every martingale coupling of fixed marginals has the
  same quadratic cost `E W^2-E V^2`;
* for binary posterior probabilities in `(0,1)` and
  `phi(v)=v log v+(1-v)log(1-v)`, `D_phi` is the Bernoulli KL Bregman
  divergence, so expected information gain also telescopes.  At `v=0,1`
  use the usual lower-semicontinuous extended convention: the martingale
  condition forces `W=V` on those endpoint fibers, and the same identity
  follows by conditioning on `V` (equivalently, by a smooth endpoint
  regularization and passage to the limit);
* making the cost strictly convex does not expose a unique graph-origin
  coupling.  Strictness only says that zero gain means no posterior move;
* summing over reveal orders merely reallocates the same endpoint energy.

Thus an optimal-transport objective of Bregman type is constant on the
martingale-coupling constraint set once the endpoint laws are fixed.  It
cannot be the missing origin-sensitive selector.

## 6. A different all-cut identity: weighted posterior transport

There is one exact identity naturally attached to every adjacent cut.  It
is useful for locating the parity equality case, but it holds for every
joint law and is not a one-`T` constraint.

Let `(Y_0,...,Y_(r-1))` have any joint law and let `h_i(Y_i)` be bounded.
For `0<=k<=r`, define

```text
L_k=product_(i<k) h_i(Y_i),
R_k=sigma(Y_k,...,Y_(r-1)),
Q_k=E(L_k | R_k),                                        (6.1)
```

where `R_r` is trivial.  Then

**Lemma 6.1 (adjacent-cut weighted transport).**  For `0<=k<r`,

```text
Q_(k+1)=E(h_k(Y_k) Q_k | R_(k+1)),                       (6.2)
```

and the exact projection identity is

```text
||h_k Q_k||_2^2-||Q_(k+1)||_2^2
   =||h_k Q_k-Q_(k+1)||_2^2.                             (6.3)
```

If `|h_k|=1`, this becomes

```text
||Q_k||_2^2-||Q_(k+1)||_2^2
   =||h_k Q_k-Q_(k+1)||_2^2.                             (6.4)
```

**Proof.**  Since `R_k=sigma(Y_k) join R_(k+1)`,

```text
E(L_k h_k|R_(k+1))
 =E(h_k E(L_k|R_k)|R_(k+1)),                             (6.5)
```

which proves (6.2).  Conditional expectation is the orthogonal projection
from `L2(R_k)` onto `L2(R_(k+1))`; Pythagoras gives (6.3), and `|h_k|=1`
gives (6.4).  `square`

The targets `L_k` change with `k`.  Therefore `(Q_k)` is not a Doob
martingale and its laws need not have a common mean or be ordered in convex
order.  Calling (6.2) a martingale optimal transport without retaining the
multiplier `h_k` is an invalid step.

## 7. Hard and soft parity saturate every generic ledger

Let `x=(x_0,...,x_(r-1)) in {-1,+1}^r` and, for `|theta|<=1`, put

```text
nu_theta(x)=2^(-r)(1+theta product_i x_i).               (7.1)
```

Every proper marginal is fair product and

```text
E_(nu_theta) product_i X_i=theta.                        (7.2)
```

The endpoints `theta=+/-1` are hard parity fibers; `0<|theta|<1` is
full-support soft parity.

### Fixed-secret reveal peacock

Take `S=X_0` and reveal `X_1,...,X_(r-1)`.  For `k<r-1`,

```text
E(S | X_1,...,X_k)=0,                                   (7.3)
```

whereas

```text
E(S | X_1,...,X_(r-1))
   =theta product_(j=1)^(r-1) X_j.                       (7.4)
```

Every convex/Bregman energy may therefore sit in the final reveal.  Hard
parity makes the terminal posterior equal the secret; soft parity leaves a
two-point posterior of magnitude `|theta|`.  Averaging reveal permutations
changes which role is charged but not the full-role nature of the score.

### Every adjacent moving-parity cut is an equality case

Use `h_i(X_i)=X_i` in Lemma 6.1.  Direct summation gives

```text
Q_0=1,
Q_k=theta product_(i=k)^(r-1) X_i        (1<=k<r),
Q_r=theta.                                               (7.5)
```

Consequently

```text
X_k Q_k=Q_(k+1)                 for every 1<=k<r,        (7.6)
```

so every interior projection gap in (6.4) is exactly zero.  The only loss
is the initial `1-theta^2`.  Equivalently, for every interior cut the left
parity is a fair binary secret whose posterior mean given the right block
has the same two-point law `{-theta,+theta}`.  No strict convex functional of
these cut-posterior laws distinguishes one cut from another.

Biased binary alphabets can make (6.3) strict even for a pure-top law because
the standardized one-site score does not have constant modulus.  That
strictness records marginal skew, not graph origin; the balanced parity
model removes it completely.

## 8. Realizability stresses

### 8.1 Primitive compiler for every one finite signed shape

Let a fixed finite signed shape be sorted by one permutation and translated
to

```text
D={0=d_0<d_1<...<d_(r-1)=K}.                             (8.1)
```

For `|theta|<1`, consider the order-`K` sign chain whose state is
`x=(x_0,...,x_(K-1))` and whose appended sign `z` has transition law

```text
P(z|x)=1/2 [1+theta z product_(j<r-1)x_(d_j)].           (8.2)
```

All de Bruijn edges have positive probability.  The uniform law on
`{-1,+1}^K` is stationary: for a fixed successor, summing (8.2) over the two
possible predecessor values `x_0` cancels the parity term and gives one.
After `K` steps every target word can be appended from every initial word,
so the `K`th transition power is strictly positive.  The chain is primitive
and hence mixing of all finite orders.

Under the stationary law, its `D`-coordinate table is exactly

```text
P(X_(d_0)=e_0,...,X_(d_(r-1))=e_(r-1))
 =2^(-r)[1+theta product_j e_j].                         (8.3)
```

Thus stationarity, positivity, aperiodicity, the Markov property, literal
powers of one mixing transformation, all proper posterior tables, every
adjacent-cut identity, and every strict-convex energy can coexist with a
nonzero pure-top coefficient at one arbitrary finite shape.

The memory `K` and transition rule depend on the shape.  This proposition
does not put an infinite escaping bad row into one fixed chain.  At
`|theta|=1` some transitions vanish; the static hard-parity stress remains
valid, but primitivity is asserted only for the soft range `|theta|<1`.

### 8.2 Bernoulli fitted rows

A still simpler one-shape stress lives in an all-orders-mixing Bernoulli
shift.  At one base site take independent fair signs
`A_1,...,A_(r-1)` and an independent sign `N` of mean `theta`.  For any
chosen times `t_0<...<t_(r-1)`, choose cylinder readers, fitted to that one
shape, whose translates read

```text
A_1,...,A_(r-1),        N product_j A_j                 (8.4)
```

Explicitly, on `Omega=({-1,+1}^r)^Z` take the left shift
`(T x)_q=x_(q+1)`.  For `i<r-1`, let the `i`th reader inspect component
`A_(i+1)` at site `-t_i`; let the last reader inspect
`N product_j A_j` at site `-t_(r-1)`.  Applying `U^(t_i)` moves each of
these sites to the common site `0`, giving (8.4) literally.

from the same base block.  Their displayed row law is (7.1).  This is a
literal graph row in a mixing `Z`-automorphism, but the cylinder offsets in
the readers depend on the chosen shape.  It rules out every proposed
one-row graph-origin inequality and does not meet the fixed-reader
quantifier of an infinite bad row.

### 8.3 Common-terminal bouquets and moving-kernel noncompactness

There is also an exact abstract stress against adding the common terminal
`H` to generic transport theory.  Let `S` be a fair sign.  For every row
index `m`, independently choose fair masks
`U_(m,1),...,U_(m,r-2)` and a sign `N_m` of mean `theta`.  Define the
`r-1` shares

```text
Y_(m,j)=U_(m,j)                         (j<r-1),
Y_(m,r-1)=S N_m product_(j<r-1)U_(m,j).                 (8.5)
```

Every proper share coalition is independent of `S`, while

```text
E(S | Y_(m,1),...,Y_(m,r-1))
 =theta product_j Y_(m,j)=:P_m.                         (8.6)
```

All `P_m` are martingale projections of the same terminal `H=S`.  Yet, for
`m!=ell`,

```text
E P_m^2=theta^2,
E(P_m P_ell)=theta^4,
E(P_m-P_ell)^2=2theta^2(1-theta^2).                     (8.7)
```

For `0<|theta|<1`, the physical posterior functions have no `L2`-precompact
subsequence.  The strict quadratic gap to the terminal is

```text
E(S-P_m)^2=1-theta^2                                    (8.8)
```

for every `m`, so summing these nonnested transport costs diverges.  There
is no analogue of orthogonal martingale-increment summability across rows.
At the hard endpoint `theta=1`, every full coalition recovers `S` exactly
while every proper coalition remains trivial; strict convexity is then an
equality at every full row.

The bouquet has one common source and one common terminal but is not claimed
to be an escaping off-diagonal family of fixed readers in one mixing
automorphism.  A fixed Bernoulli source can realize arbitrarily many such
tables with row-dependent cylinder readers on disjoint blocks, making the
same nonuniformity visible, but that moving-reader realization is likewise
outside the target quantifiers.  These examples identify precisely what a
successful origin theorem must exclude.

## 9. Overlap with prior mechanism families

The mechanism was developed above before this comparison.  The comparison
shows that its surviving statements do not justify a separate closing
family.

| Prior entry | Exact overlap and difference |
|---|---|
| R-102, random restrictions/full reveal | Lemma 2.1 and (7.3)--(7.4) are the posterior-martingale form of the full-reveal theorem.  R-683 adds no deletion of a role; a nonzero transcript still uses every role. |
| R-393, stochastic localization | A coordinatewise localization is a product tilt and conserves all original role weights.  Bregman martingale transport is another bookkeeping of the same arity conservation.  The weighted cut identity (6.2) explicitly retains the transferred role multiplier. |
| R-648, Boolean Hodge/Shapley flux | Quadratic Bregman increments reproduce its reveal energy.  Pure parity again puts all energy at the terminal role; permutation averaging allocates a scalar to a role label but not a role-measurable reader.  R-648's fixed-cost multi-marginal OT compactness lemma is different from posterior martingale transport, but both fail at the missing fixed cost/kernel. |
| R-677, chronological Hellinger jump | Replacing `phi` by square-root affinity gives its telescoping affinity drop.  The last-jump and finite Bernoulli stresses are the same obstruction.  Lemma 5.1 explains why changing from Hellinger to another Bregman cost cannot repair the missing rowwise summability. |
| R-636, Blackwell--Le Cam | Theorem 3.1 is the convex-order/martingale-coupling form of the fixed tail upper experiment and its literal parameter-independent garbling.  This is the principal overlap and already contains the strongest one-`T` content of R-683. |
| R-224, deletion martingales | The fixed remote-tail posterior `H` is the same remote-tail envelope, now stated simultaneously for all chronological cuts.  Zero-entropy maximal tails remain the sharp obstruction. |
| R-183, noise-semigroup entropy | Negative-entropy Bregman costs telescope to one endpoint information budget.  Soft parity realizes the whole scalar curve; there is no cross-row additive entropy production. |
| R-592 and R-675, joint/sparse entropy | Their one-stream and moving-reader obstructions reappear in (8.7): repeated posterior transports need not provide fresh entropy, and an informative kernel can escape every fixed physical template.  Span-free entropy control does not make the reader cardinality or kernel family uniform. |
| R-593, simultaneous all-cut profiles | Lemma 6.1 is the conditional-expectation analogue of its adjacent prefix/suffix flag ledger.  Balanced parity makes both all-cut matrices diagonal/equality cases, and moving multiplication has no compactness. |

Accordingly, the genuinely new packaging is limited to stating all cuts and
all rows as one common-terminal martingale-transport star and recording the
general Bregman-cost identity beside the weighted cut recurrence.  The
origin-sensitive substance is already the Blackwell/deletion tail theorem;
the remaining operations are generic posterior geometry.

## 10. Exact frontier and strength classification

The route separates into four levels.

1. **One-row peacock and Bregman ledger — proved, generic, strictly weaker
   than the target.**  Lemmas 2.1 and 5.1 hold for ordinary finite
   experiments.  Parity saturates them.

2. **Common-tail martingale-transport star — proved, origin-sensitive, but
   still strictly weaker.**  Theorem 3.1 uses the one-`T` containment and
   is compatible across all rows.  In zero entropy its terminal can be the
   whole secret.

3. **Cross-row peacock or bicausal gluing — not available and false as a
   generic powers-of-`T` assertion.**  The Gaussian example in Section 4
   already prevents chronological convex ordering.  The actual common-source
   coupling is not a martingale coupling between nonnested row posteriors.

4. **Fixed proper-role posterior transport — unresolved and
   solution-strength.**  A closing assertion would have to use the infinite
   fixed-reader off-diagonal provenance to transform the nonzero terminal
   posteriors into fixed bounded observables `g_1,...,g_q`, with `q<r`, and
   a signed pairwise-separated row `u_1(m),...,u_q(m)` such that

   ```text
   limsup_m |
      integral product_(j=1)^q U^(u_j(m)) g_j dmu
      -product_(j=1)^q integral g_j dmu| >0.              (10.1)
   ```

   At a least failed order, (10.1) contradicts the already known lower
   mixing orders.  Thus a universal theorem deriving it from Theorem 3.1 is
   target-sufficient.  In the least-order contradiction setup its conclusion
   is exactly the missing order descent, not a consequence of martingale
   optimal transport.

There is no honestly proved intermediate claim that makes (10.1) closer.
One would need, for example, a fixed parameter-independent cross-row kernel
whose bicausal equality structure omits a physical role, or a uniformly
precompact bounded-support tail simulator.  Pure parity defeats the static
version; the arbitrary-shape primitive compiler defeats every finite
catalogue version; the common-terminal bouquet defeats an abstract
cross-row summability version; and moving readers defeat a compactness claim
which forgets the fixed-observable quantifier.  Asserting uniformity only for
hypothetical persistent bad rows is precisely the unproved origin theorem.

**Recommendation.**  Freeze R-683 as a completed posterior-transport audit,
not as an independent active mechanism family.  Reopen only with a concrete
cross-row identity that is both:

* invariant under the fixed-permutation/common-translation normalization of
  arbitrary signed rows; and
* strong enough to produce a fixed proper-role reader without assuming a
  common mixing rate, a moving kernel, or a finite-shape compiler.

## 11. Hostile proof audit

The following points were checked explicitly.

* **Signed rows.**  Sorting occurs only after one fixed-permutation
  subsequence.  A common translation then puts the earliest retained role at
  zero.  No argument assumes the originally named role was earliest.
* **Ordinary convergence.**  All limits are ordinary limits on the retained
  bad subsequence.  Convex order is asserted exactly for each fixed row; the
  approximation to the fixed tail is ordinary `L1` convergence.
* **Fixed readers and system.**  Sections 1--5 use one fixed `T`, one fixed
  finite joined name, and fixed role readers.  The Bernoulli and moving-reader
  examples are labeled stresses and are not passed off as target
  realizations.
* **All finite orders.**  Every lemma is stated for arbitrary fixed finite
  `r>=3`.  No constant depends on a hidden small-order enumeration.  The
  Gaussian no-ordering stress already works for a two-coordinate experiment
  and is used only to refute a generic powers theorem, not as a least-order
  model.
* **Tail direction.**  After the chronological normalization every remote
  role is in `F_(N_m)^+`; this is why Theorem 3.1 uses the earliest role as
  secret.  Other anchor choices require the corresponding past or exterior
  tail and do not create a common finite quotient.
* **Convex order.**  It is used only for nested sigma-fields or for the
  explicit coupling `(tilde M,H)`.  No order is inferred between two
  incomparable row fields.
* **Bicausality.**  No bicausal coupling is claimed.  Sharing an underlying
  sample is weaker than either the martingale or bicausal constraints.
* **Strict convexity.**  Equality is used only after conditional Jensen.
  Positive energy is not converted into measurability or a proper-role
  projection.
* **Parity endpoints.**  Soft parity has full support for `|theta|<1`; hard
  parity is allowed in the static law.  The primitive compiler is not called
  primitive at `|theta|=1`.
* **Compiler scope.**  The Markov memory and transition rule depend on the
  one prescribed shape.  No diagonal limit over these compilers is asserted.
* **Tail nontriviality.**  Equation (3.10) proves only that `H` is nonconstant.
  It does not prove that `H` is a compact, finite-window, or proper-role
  factor.  Zero-entropy delayed reconstruction makes that distinction
  essential.

## 12. Verification artifact and hashes

Run

```text
python3 math/rokhlin/verify_r683_posterior_transport.py
```

The expected final line is

```text
all exact R-683 posterior-transport checks passed
```

The checker uses exact rational arithmetic for:

* all proper marginals and every reveal posterior of hard and soft parity for
  several `r`;
* the complete adjacent-cut recurrence (6.2), projection gaps, and parity
  equality cases;
* the Bregman martingale-cost identity for two strictly convex polynomial
  costs;
* signed-shape normalization, uniform stationarity, primitivity, and the
  exact selected-shape law of the Markov compiler;
* proper privacy, common-terminal projection, repeated quadratic gaps, and
  nonprecompact posterior distances in the bouquet; and
* the positive spectral-density bound and zigzag covariance ledger in the
  Gaussian cross-row stress.

SHA-256 at completion:

```text
b945b1e2d4c36fe5b155916e3228a95f18e7422ff02c7719cdd30b9bf589237f  verify_r683_posterior_transport.py
c277286f6e5daafb6682a728e25cf499b4ecb702bd3edfd5be9a0c198e074083  random_restriction_influences.md
fdaa52f7888788f9befa9d9fd1a9179b5bc815ae8db5d39396d521d4ff366944  stochastic_localization_r393.md
2df93a0ecf3af4c19dd8ff3e092a361bda067011df7f6c182e96943c8ce80056  boolean_coalition_shapley_flux_r648.md
2d8d283fe87a8347ab0a7211014915a7cc3a8159458ac4f2e5b2877707c8e9c4  independent_mechanism_r677.md
9e88e52f4ef081d0c409c3fa939facb355e69c16099355911269a7e38bcb7296  blackwell_lecam_experiment_r636.md
3e14aec6ddffde8b5ea36ea06022bfde0316e0cfc9e40135a61eb9cd311e77f2  noise_semigroup_entropy_r183.md
62f131762058b4f33055abfeb7055465059f1bc53ef460dca35c6eb57d031361  joint_syndrome_entropy_r592.md
33e902d4a4528fe3afcb407287d70d67503dd93e0daabc4846fbbd0bf0886746  sparse_entropy_stability_r675.md
```

The report's own hash is necessarily recorded in the external handoff after
the final byte is written; embedding it here would change the hash.
