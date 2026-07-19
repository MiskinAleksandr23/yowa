# R-577 — Ordered information flow and the moving-block wall

## 0. Outcome

This route does not prove order descent.  It gives an exact description of
what a least-order defect looks like after the times have been ordered, and it
isolates the uniformity which would be needed to turn that description into a
fixed two-block contradiction.

Let `r>=3` be the least failed mixing order, and pass to an ordered separated
row.  A finite-alphabet subsequential row law `lambda` has product marginal on
every proper set of roles.  Put

```text
Delta = D(lambda || q^r) = r H(q)-H(lambda)>0.             (0.1)
```

The following facts are exact.

1. Every nontrivial ordered cut carries precisely `Delta` mutual information.
   More generally, for any two nonempty role sets `A,B`, conditioned on all
   remaining roles `C`,

   ```text
   I(X_A;X_B | X_C)=Delta.                                 (0.2)
   ```

   In particular every individual pair is unconditionally independent, while
   every pair has conditional mutual information `Delta` after all other roles
   are revealed.  The information is pure `r`-way synergy; it need not flow
   through any adjacent pair.

2. If the original rectangular correlation defect has magnitude `eta`, then

   ```text
   Delta >= 8 eta^2                                      (0.3)
   ```

   with natural logarithms.  Across every ordered cut, the process
   alpha-mixing coefficient at the corresponding adjacent gap is at least
   `eta-o(1)`.  Hence a hypothetical least-order counterexample is necessarily
   non-alpha-mixing.  This does not contradict ordinary twofold mixing: the
   prefix and suffix events realizing the alpha coefficient change with the
   row.

3. Finite-partition reverse martingales localize the whole defect to the
   deterministic tail, hence to a zero-entropy factor.  The lemma is
   quantitative in the minimum adjacent gap.  It supplies no uniform cylinder
   radius for the moving suffix events, and zero entropy supplies enough
   temporal redundancy to retain all the conditional information in (0.2).

4. Translating one bad shape at every integer gives the exact weighted-Shearer
   saving

   ```text
   H(X_(S+I)) <= |S+I| H(q)-(|I|/r) Delta_S.             (0.4)
   ```

   The saving is real, but it is an entropy-rate deficit rather than a
   lower-order dependence.  Conditional versions cannot be iterated without a
   new lower bound because conditional total-correlation deficits have no
   monotonicity.

5. There is a sharp stationary stress.  For every finite shape

   ```text
   S={0=s_1<...<s_r=D}
   ```

   and every `0<|rho|<1`, a primitive binary `D`-step Markov process satisfies

   ```text
   xor_(s in S) X_(t+s)=E_t,                              (0.5)
   E_t iid,  E(-1)^E_t=rho.
   ```

   Every translate `S+t` has the full-support pure-parity law

   ```text
   P(X_(t+S)=x)=2^(-r)[1+rho(-1)^(sum x)],                (0.6)
   ```

   all its proper marginals are product, and all translated syndromes are
   independent.  Nevertheless the process is exponentially alpha-mixing and
   therefore mixing of all orders.  Taking

   ```text
   S_L={0,L,...,(r-1)L}
   ```

   makes every adjacent gap arbitrarily large while keeping the same local
   synergy.  The mixing modulus deteriorates with `L`.  Thus no argument based
   on one finite row, any finite or infinite collection of its common
   translates, Shannon/Shearer inequalities, or an unproved uniform
   strong-data-processing constant can force a fixed escaping two-block
   dependence.

The first unresolved assertion is consequently a **same-process tightness
theorem**: along the infinitely many bad shapes of one fixed transformation,
one must make an anchored moving suffix (or prefix) family precompact in
`L2`, or obtain an equivalent uniform finite-window approximation.  Once that
is available, ordinary mixing gives the contradiction immediately.  Neither
ordering, stationarity, finite alphabet, proper marginal mixing, entropy
chain rules, Pinsker, martingale convergence, nor translated-copy Shearer
supplies this tightness.  Proving it from the fact that all roles are powers
of one fixed transformation is the original theorem-strength step.

All logarithms below are natural.  Total variation is
`d_TV(P,Q)=(1/2)||P-Q||_1`.

---

## 1. Finite-symbol reduction and ordering

### 1.1 Exact quantifiers

Suppose `r` is the least order at which mixing fails.  Thus mixing holds at
every order `2,...,r-1`, and there are measurable sets `A_1,...,A_r`, a
number `eta>0`, and times `n_i(m)` such that

```text
min_(i!=j)|n_i(m)-n_j(m)| -> infinity                  (1.1)
```

and, after taking a subsequence,

```text
c_m := mu(intersection_i T^(-n_i(m)) A_i)
       - product_i mu(A_i) -> c,
|c|>=eta.                                               (1.2)
```

There are only `r!` relative orderings.  Pass to one ordering subsequence,
permute the roles once, and translate all times by the same amount.  We may
therefore write

```text
0=t_1(m)<t_2(m)<...<t_r(m),
g_j(m):=t_(j+1)(m)-t_j(m) -> infinity.                 (1.3)
```

This loses neither negative original times nor an exceptional ordering.  It
does **not** turn the tuple into an arithmetic progression.

Let

```text
P = join_(i=1)^r {A_i,A_i^c}                           (1.4)
```

and code the stationary process by `Z_t=P(T^t x)`, with finite alphabet
`K` and one-symbol law `q`.  Let `lambda_m` be the law of
`(Z_(t_1(m)),...,Z_(t_r(m)))`.  On a further subsequence, compactness of the
finite simplex gives `lambda_m->lambda`.

### Lemma 1.1 (pure-top row limit)

Every proper role marginal of `lambda` equals the corresponding product
law, while `lambda` is not `q^r`.  More precisely,

```text
lambda^J=q^J                         (J proper [r]),     (1.5)
lambda(A_1 x ... x A_r)-product_iq(A_i)=c.             (1.6)
```

#### Proof

For a proper set `J`, every atom of the `J`-marginal is an intersection of
`|J|<r` fixed partition atoms translated to pairwise diverging times.
Mixing of order `|J|` gives its product probability.  There are finitely many
atoms, so the whole marginal converges in total variation.  Equation (1.6)
is (1.2) on the distinguished rectangle.  QED.

If one starts from bounded observables rather than events, first approximate
the finitely many observables in `L1` by simple functions.  For functions
bounded by one, replacing `f_i` by `f_i'` changes every translated product
expectation by at most

```text
sum_i ||f_i-f_i'||_1,                                  (1.7)
```

uniformly in all times.  Thus the event/finite-partition reduction loses no
quantifier.

### 1.2 Quantitative entropy retained by the defect

Put

```text
Delta = D(lambda || q^r)
      = sum_i H(X_i)-H(X_[r])
      = rH(q)-H(lambda).                                (1.8)
```

Fix any cut `1<=j<r`, and define the binary events

```text
L={X_i in A_i for i<=j},
R={X_i in A_i for i>j}.                                (1.9)
```

Both are proper-role events, so their marginals under `lambda` equal their
product-law marginals.  Their covariance is exactly `c`.  The difference
between the `2 by 2` joint table of `(1_L,1_R)` and the product of its
marginals has entries

```text
(c,-c,-c,c).                                           (1.10)
```

Its total variation is `2|c|`.  Relative entropy decreases under the map
`X_[r] -> (1_L,1_R)`, and Pinsker in the convention above is
`D(P||Q)>=2d_TV(P,Q)^2`.  Hence

```text
Delta >= 8c^2 >= 8eta^2.                               (1.11)
```

This is stronger than applying Pinsker only to the top rectangle, because
proper marginal independence supplies all four signed cells in (1.10).

---

## 2. The exact ordered information ledger

The next lemma is finite and uses no dynamics.

### Lemma 2.1 (all-cut and conditional-pair identity)

Let `(X_1,...,X_r)` be finite-valued.  Assume every proper marginal is the
product of its one-coordinate marginals.  Set

```text
Delta=sum_i H(X_i)-H(X_1,...,X_r).                     (2.1)
```

If `A,B,C` partition `[r]` and `A,B` are nonempty, then

```text
I(X_A;X_B | X_C)=Delta.                                (2.2)
```

Here `C` may be empty.

#### Proof

Every entropy below except the full entropy is a proper-marginal entropy and
therefore a sum of one-coordinate entropies.  Thus

```text
I(X_A;X_B|X_C)
 =H(X_(A union C))+H(X_(B union C))-H(X_C)-H(X_[r])
 =sum_i H(X_i)-H(X_[r])
 =Delta.                                                (2.3)
```

QED.

### Consequences for ordered times

For every ordered cut,

```text
I(X_1,...,X_j ; X_(j+1),...,X_r)=Delta.                (2.4)
```

For every `i!=j`,

```text
I(X_i;X_j)=0,                                          (2.5)
I(X_i;X_j | X_([r] minus {i,j}))=Delta.                (2.6)
```

The ordinary total-correlation chain rule may be written

```text
Delta=sum_(j=2)^r I(X_j;X_1,...,X_(j-1)).              (2.7)
```

All terms with `j<r` vanish, and the final term is `Delta`.  Reversing the
order puts the whole amount at the other endpoint.  Therefore there is no
valid pigeonhole step from top total correlation to a positive adjacent-pair
mutual information.  Ordering says where the variables lie; it does not make
them a Markov chain.

### 2.1 A fully quantified conditional cell

The conditional information in (2.6) can be converted into an explicit
conditional correlation, but the conditioning context moves with the row.
Let every one-role alphabet have size at most `M`, and after deleting null
symbols suppose

```text
q_*:=min_(i,a) P(X_i=a)>0.                              (2.8)
```

Fix `i!=j` and put `W=X_([r] minus {i,j})`.  Since

```text
Delta=sum_w P(W=w)
 D(P_(X_i,X_j|w) || P_X_i product P_X_j),              (2.9)
```

some context `w` has conditional relative entropy at least `Delta`.  It has
probability at least `q_*^(r-2)`.  For a distribution `P` and a reference
`Q` whose atoms are at least `q_*^2`,

```text
D(P||Q) <= chi^2(P,Q)
         <= 4 d_TV(P,Q)^2/q_*^2.                       (2.10)
```

Consequently, at that context,

```text
d_TV(P_(X_i,X_j|w),P_X_i product P_X_j)
   >= (q_*/2)sqrt(Delta).                               (2.11)
```

At least one singleton rectangle `(a,b)` therefore satisfies

```text
|P(X_i=a,X_j=b|w)-P(X_i=a)P(X_j=b)|
   >= q_* sqrt(Delta)/M^2.                              (2.12)
```

This is a genuine endpoint dependence, but it is conditional on the other
`r-2` moving sites.  It is still an order-`r` test, not an order-two test.

### 2.2 Conditioning on intervening intervals is not monotone

Conditional mutual information has no monotonicity when the conditioning
sigma-algebra is enlarged.  The exact difference identity is

```text
I(X;Y|C)-I(X;Y|C,W)
 =I(X;W|C)-I(X;W|C,Y),                                  (2.13)
```

whose right side can have either sign.

An explicit four-bit model shows both the creation and destruction relevant
to an interval argument.  Let `X,Y` be independent fair bits,

```text
Z=X xor Y,   W=X.                                      (2.14)
```

Then, in bits,

```text
I(X;Y)=0,
I(X;Y|Z)=1,
I(X;Y|Z,W)=0.                                          (2.15)
```

Thus (2.6) cannot simply be enlarged from the sampled middle roles to the
whole coordinate interval between the endpoints.  The example is a finite
information countermodel, not a stationary mixing counterexample: `W=X`
would itself violate remote pair mixing if reproduced at escaping distances.
Its precise purpose is to rule out the purported entropy monotonicity.

Similarly, no strong data-processing inequality is available merely because
the sites are ordered.  Such an inequality requires a proved Markov channel
or contraction coefficient.  In the pure-parity law below every adjacent
unconditional channel is the product channel (contraction coefficient zero),
yet the top synergy is nonzero.  Applying those adjacent channels in series
would therefore be applying data processing to a Markov chain that does not
exist.

---

## 3. What uniform alpha mixing would prove, and what ordinary mixing does not

For the stationary symbol process define

```text
alpha(n)=sup |P(A intersect B)-P(A)P(B)|,               (3.1)
```

where the supremum is over

```text
A in sigma(Z_t:t<=0),
B in sigma(Z_t:t>=n).                                  (3.2)
```

This is the time-series alpha coefficient.  It is stronger than the
pointwise statement that every **fixed** pair of measurable events decorrelates
under an escaping translate.  In ergodic-theory terminology the latter is
often itself called strong mixing; the two meanings must not be conflated.

### Lemma 3.1 (alpha mixing gives arbitrary multiple mixing)

For events `B_i in sigma(Z_0)` and ordered times `t_1<...<t_r`,

```text
|P(intersection_i {Z_(t_i) in B_i})-product_iq(B_i)|
 <= sum_(j=1)^(r-1) alpha(t_(j+1)-t_j).                (3.3)
```

#### Proof

Put `Q_j=P(intersection_(i<=j){Z_(t_i) in B_i})`.  The first `j`
events form a past event at time `t_j`, while the next event is a future
event at time `t_(j+1)`.  Hence

```text
|Q_(j+1)-Q_j q(B_(j+1))|<=alpha(t_(j+1)-t_j).          (3.4)
```

Iterating the triangle inequality proves (3.3).  QED.

The same argument handles fixed cylinder blocks after subtracting their
fixed widths from the gaps.  In particular `alpha(n)->0` implies mixing of
all orders along arbitrary pairwise-separated tuples, not only along APs.

### Proposition 3.2 (a least-order defect is an alpha obstruction)

For every cut `j` in (1.3), define

```text
L_(j,m)=intersection_(i<=j) T^(-t_i(m)) A_i,
R_(j,m)=intersection_(i>j) T^(-t_i(m)) A_i.            (3.5)
```

Lower-order mixing gives

```text
mu(L_(j,m))mu(R_(j,m))->product_i mu(A_i),             (3.6)
```

so

```text
mu(L_(j,m) intersect R_(j,m))
 -mu(L_(j,m))mu(R_(j,m)) -> c.                         (3.7)
```

Translate the cut time `t_j(m)` to zero.  The left event belongs to the past
sigma-algebra and the right event begins at gap `g_j(m)`.  Therefore

```text
alpha(g_j(m))>=|c|-o(1).                               (3.8)
```

Since `alpha` is nonincreasing and `g_j(m)->infinity`,

```text
lim_(n->infinity) alpha(n)>=|c|>=eta.                  (3.9)
```

If one defines the past-future information coefficient as the supremum of
mutual information over finite past and future variables, the binary events
in (3.5) and (1.10) similarly give the lower bound `8eta^2`.

Equation (3.9) is not a contradiction to ordinary twofold mixing.  After the
cut is anchored, at least one of `L_(j,m),R_(j,m)` changes with `m`; at an
extreme cut one side is a fixed one-symbol event but the other is a moving
`(r-1)`-site event of diverging diameter.  Pointwise mixing gives a threshold
after the two events have been fixed.  It gives no common threshold for this
moving family.

### 3.1 The exact compactness statement that would close the route

Let `U` be a mixing unitary on `L2_0`.  If `a_m` and `b_m` range over
precompact subsets of `L2`, and `n_m->infinity`, then

```text
<a_m,U^(n_m)b_m> ->0.                                  (3.10)
```

Indeed, approximate both precompact sets by finite epsilon-nets.  Mixing is
uniform after a sufficiently large time over the finitely many pairs in the
nets, and Cauchy--Schwarz controls the approximation errors.  If `a_m=a` is
fixed, precompactness of only `{b_m}` suffices.

At the first ordered cut the bad correlation has exactly the form

```text
<a,U^(g_1(m)) b_m>,                                    (3.11)
```

where `a` is a fixed centered one-site indicator and `b_m` is the suffix
event anchored at its first site.  Hence precompactness of `{b_m}` would
contradict (3.7).

Weak compactness is insufficient.  On `ell2(Z)`, the bilateral shift is a
mixing unitary, but with

```text
a=e_0,  b_m=U^(-n_m)e_0
```

one has `<a,U^(n_m)b_m>=1`; the vectors `b_m` escape orthogonally.  Finite
alphabet does not prevent the analogous escape of cylinder supports.  A
uniform martingale radius for `b_m` would make the family finite-dimensional
and therefore precompact, but ordinary finite-partition martingale
convergence supplies a radius only after `m` has been fixed.

---

## 4. What the finite-partition martingale does prove

Let `P` be a finite partition, `U f=f composed with T`, and

```text
F_k=sigma(U^j P:j<=k),
D_P=intersection_(k in Z) F_k.                         (4.1)
```

The sigma-algebra `D_P` is invariant and lies in the Pinsker sigma-algebra;
in particular its factor has entropy zero.  The following version records a
uniform error bound in terms of the actual minimum gap.

### Lemma 4.1 (quantitative deterministic-tail replacement)

Let `f_1,...,f_r` be `P`-measurable with `||f_i||_infinity<=1`, and put

```text
d_i=E(f_i|D_P),
a_i(d)=||E(f_i-d_i | F_(-d))||_1.                      (4.2)
```

For ordered times `t_1<...<t_r` with minimum adjacent gap at least `d`,

```text
|E product_i U^(t_i)f_i-E product_i U^(t_i)d_i|
 <= sum_i a_i(d).                                      (4.3)
```

Moreover `a_i(d)->0` as `d->infinity`.

#### Proof

Telescope the product, replacing one `f_j` at a time by `d_j`.  For `j>1`,
all factors other than `U^(t_j)(f_j-d_j)` are measurable with respect to
`F_(t_(j-1))`: earlier `f` factors lie in that past and every later `d`
factor is measurable in the invariant tail.  Hence

```text
E(U^(t_j)(f_j-d_j) | F_(t_(j-1)))
 =U^(t_j) E(f_j-d_j | F_(t_(j-1)-t_j)),                (4.4)
```

whose `L1` norm is at most `a_j(d)`.  For `j=1`, condition on
`F_(t_1-d)`; the coefficient made from later tail factors is still
measurable there, and the same bound applies.  Sum the terms.  Reverse
martingale convergence along `F_(-d) decreasing D_P` proves
`a_i(d)->0`.  QED.

For bounds `||f_i||_infinity<=M`, the right side in (4.3) is multiplied by
`M^(r-1)`.

### Corollary 4.2 (zero-entropy localization)

A least-order defect persists, along the same ordinary separated sequence,
after every witness is replaced by its conditional expectation on `D_P`.
Approximating the finitely many tail functions in `L1` by simple functions
inside `D_P` retains, say, at least half the defect.  Thus a mixing
zero-entropy finite factor has the same least failed order.

This proves the usual positive result when the deterministic tail is trivial.
It does not settle the zero-entropy case.  In a zero-entropy finite process,

```text
H(Z_[0,N))=o(N),
NH(Z_0)-H(Z_[0,N))=NH(Z_0)-o(N),                        (4.5)
```

so there is a linear reservoir of temporal redundancy.  Conditional
endpoint information can move to ever larger prediction radii without
producing a fixed pair correlation.

---

## 5. Translating the same configuration

Let `X` be a stationary finite-alphabet process with one-symbol law `q`.
For a finite shape `S` of size `r`, define its one-row total-correlation
deficit

```text
Delta_S=rH(q)-H(X_S).                                  (5.1)
```

### Lemma 5.1 (weighted-Shearer translate ledger)

For every finite start set `I subset Z`, put `V=S+I`.  Then

```text
H(X_V)<=|V|H(q)-(|I|/r)Delta_S.                        (5.2)
```

#### Proof

Give every translated edge `S+t`, `t in I`, weight `1/r`.  A vertex belongs
to at most `r` such edges, because for each `s in S` there is at most one
start `t=v-s`.  Complete the weight at vertex `v` to one with a singleton of
weight

```text
1-#{t in I:v in S+t}/r.                                (5.3)
```

Weighted Shearer gives the entropy of `X_V` at most the weighted sum of all
edge and singleton entropies.  Stationarity makes the edge entropy
`rH(q)-Delta_S`.  The total singleton completion weight is `|V|-|I|`.
Substitution gives (5.2).  QED.

Normalize `min S=0`, `max S=D`, and take `I=[0,N)`.  Since `S+I` contains a
length-`N` interval and has at most `N+D` sites,

```text
H(X_[0,N)) <= (N+D)H(q)-(N/r)Delta_S.                  (5.4)
```

Sending `N->infinity` with this one shape fixed gives

```text
h(X)<=H(q)-Delta_S/r.                                  (5.5)
```

Thus translated copies really force an entropy-rate loss.  The loss does
not depend on `D` after the `N` limit, but it is entirely compatible with the
zero-entropy localization in Section 4.

### 5.1 Why several deficits cannot simply be added

For shape families `S_a`, start sets `I_a`, and weights `theta_a>=0` with
`sum_a theta_a<=1`, the same cover gives

```text
H(X_V)<=|V|H(q)
 -sum_a (theta_a |I_a|/|S_a|) Delta_(S_a).             (5.6)
```

The coefficients form a subprobability budget.  Assigning full weight to
every family overcovers every vertex and also multiplies the baseline
entropy, so no unweighted sum of deficits results.

Conditioning does not repair this.  For a fixed sigma-algebra `C`, define
the conditional shape deficit in the evident way.  The exact identity

```text
Delta_S-Delta_S(C)
 =sum_(s in S) I(C;X_s)-I(C;X_S)                      (5.7)
```

has no fixed sign.  For independent fair `X,Y` and `C=X xor Y`, unconditional
pair mutual information is zero and conditional mutual information is one
bit.  For `X=Y` fair and `C=X`, it decreases from one bit to zero.  Therefore
a sequential Shearer proof needs a new conditional-deficit lower bound; it
cannot get one from submodularity alone.

---

## 6. Exact finite and stationary stress models

### 6.1 The finite full-support pure-parity law

For `rho in [-1,1]`, define a law on `{0,1}^r` by

```text
lambda_rho(x)=2^(-r)[1+rho(-1)^(x_1+...+x_r)].         (6.1)
```

Every proper marginal is uniform product.  Its top sign moment is `rho`, and

```text
Delta_rho
 =D(lambda_rho || uniform)
 =log 2-h_2((1-rho)/2),                                (6.2)
```

where `h_2` uses natural logarithms.  Lemma 2.1 applies, while every
unconditional pair mutual information is zero.  For `|rho|<1` the law has
full support.  It is an actual entropic vector, so no universal Shannon,
Shearer, or non-Shannon information inequality applied only to this one row
can rule it out.

### 6.2 Primitive recurrence realizing every common translate

The static model also has a one-dimensional stationary realization for any
one prescribed shape.

### Theorem 6.1 (soft parity recurrence)

Fix

```text
S={0=s_1<s_2<...<s_r=D},   r>=3,                       (6.3)
rho in (-1,1),
epsilon=(1-rho)/2,
varepsilon=min(epsilon,1-epsilon)>0.                   (6.4)
```

There is a stationary binary process such that

```text
xor_(s in S)X_(t+s)=E_t,                               (6.5)
```

where `(E_t)` are iid Bernoulli(`epsilon`).  It has the following
properties.

1. The `D`-block state is uniform on `{0,1}^D`.
2. Its state chain is primitive and obeys the `D`-step minorization

   ```text
   P^D(z,z')>=varepsilon^D
             =(2varepsilon)^D 2^(-D).                  (6.6)
   ```

   Hence, with `kappa=(2varepsilon)^D`,

   ```text
   sup_z ||P^(qD)(z,.)-pi||_TV <=(1-kappa)^q.           (6.7)
   ```

3. The coordinate process is exponentially alpha-mixing and mixing of all
   orders.
4. For every `t`, `X_(t+S)` has law `lambda_rho` in (6.1).
5. Its entropy rate and exact translated-syndrome block entropy are

   ```text
   h(X)=h_2(epsilon),                                   (6.8)
   H(X_[0,N+D))=D log2+N h_2(epsilon)
                =(N+D)log2-N Delta_rho.                (6.9)
   ```

#### Proof

Given a state `z=(X_t,...,X_(t+D-1))`, draw an independent innovation
`E_t` and append the unique bit `X_(t+D)` satisfying (6.5).  Both possible
appended bits have positive probability.  In `D` steps any target block can
be appended; the required innovation word is unique and its probability is
at least `varepsilon^D`.  This proves primitivity and (6.6).

The transition matrix is doubly stochastic.  For a fixed target state its
two possible predecessor bits require the two different innovation values,
whose probabilities sum to one.  Thus the uniform state law is stationary;
primitivity makes it unique.  Minorization gives (6.7), and the standard
coupling proof of Doeblin contraction gives alpha mixing for the state chain
and its coordinate factor.  Lemma 3.1 then gives mixing of all orders.

Under the uniform state, the `r-1` selected lower coordinates in `S minus
{D}` are independent fair bits.  The endpoint is their xor plus `E_t`.
This gives exactly (6.1).  Finally, the map

```text
(X_[0,D),E_[0,N)) -> X_[0,N+D)                        (6.10)
```

is bijective: evolution gives the forward map and the translated parities
recover every innovation.  Entropy additivity proves (6.8)-(6.9).  QED.

### 6.3 Arbitrarily large adjacent gaps and the nonuniform modulus

Take the AP shape

```text
S_L={0,L,2L,...,(r-1)L},   D=(r-1)L.                   (6.11)
```

Every adjacent gap equals `L`, and the local law and `Delta_rho` do not
depend on `L`.  Across any cut, the all-zero prefix and suffix events have
covariance

```text
rho 2^(-r).                                            (6.12)
```

Consequently the process built for this `L` satisfies

```text
alpha(L)>=|rho|2^(-r),                                 (6.13)
```

while (6.7) still makes `alpha(n)->0` for this fixed process.  Its explicit
Doeblin constant is

```text
kappa_L=(2varepsilon)^((r-1)L),                        (6.14)
```

which can be exponentially small in the chosen gap.

This family makes the pointwise/uniform distinction exact.  For every
requested finite gap there is a binary, primitive, all-orders-mixing process
with a fixed soft top synergy on that shape and on every common translate.
There is no mixing threshold depending only on `r`, `rho`, and the alphabet.

It is not a Rokhlin counterexample.  For each `L` it is a different process,
and within any one fixed process the correlations along shapes whose gaps
tend to infinity do converge to product.  The theorem refutes local-to-global
steps which use only one row shape and its translations, or which silently
insert a uniform mixing/SDPI modulus independent of the moving shape.

---

## 7. Invalid inferences and their exact countermodels

| Proposed inference | Countermodel | Exact failure |
|---|---|---|
| Positive top total correlation forces a dependent individual pair | `lambda_rho`, (6.1) | `Delta_rho>0` but every proper marginal, hence every pair, is product |
| Information must be distributed across adjacent ordered edges | `lambda_rho` and (2.7) | every early chain-rule term is zero; all information appears only at the last complete-role term |
| Endpoint CMI survives conditioning on the whole intervening interval | `(X,Y,Z,W)` in (2.14) | CMI changes `0 -> 1 -> 0` bit as the conditioning algebra grows |
| Ordering licenses a Markov/strong-data-processing chain | `lambda_rho` | each adjacent unconditional channel is product, yet the non-Markov top interaction remains |
| Translating one soft bad shape eventually forces a pair defect | Theorem 6.1 | every translate has the same synergy and independent syndrome, while the process is alpha-mixing |
| A sufficiently large adjacent gap gives a universal mixing threshold | `S_L` recurrence | (6.13) stays fixed but the valid Doeblin modulus (6.14) deteriorates with `L` |
| Finite-partition martingales give one cylinder radius for all moving suffixes | orthogonal shift family after (3.11) | each member is a finite cylinder, but the required radii/supports escape and the family is not precompact |
| Conditional Shearer deficits can be summed sequentially | pair examples after (5.7) | conditional deficit can either increase or decrease |

The recurrence is the important stationary stress: it satisfies stationarity,
finite alphabet, full support, every common-translate identity, a proved
Doeblin contraction, and all-orders mixing.  Its only deliberately missing
property is an infinite bad-shape sequence inside one fixed process.

---

## 8. Ordinary limits, Cesaro limits, and APs

### 8.1 Ordinary versus Cesaro

Every use of lower-order mixing in Lemma 1.1 is an ordinary limit along the
given arbitrary separated sequence.  A Cesaro statement cannot replace it.
The scalar array

```text
a(n)=1_(n is a power of two)                            (8.1)
```

has Cesaro mean zero but equals one on an escaping selected sequence.  The
same quantifier issue persists for correlation arrays: averaging relative
shifts may show that most shifts are good while saying nothing about the
selected bad diagonal.

Common translations are different.  Stationarity makes

```text
E product_i f_i(T^(t_i+s)x)                            (8.2)
```

exactly independent of `s`; averaging `s` repeats the same constraint and is
already accounted for by Section 5.  Averaging one half relative to the other
changes the shape and no longer preserves the bad law.  There is no licensed
exchange between a Cesaro limit in that new relative shift and the original
ordinary limit in the row index.

### 8.2 APs versus arbitrary pairwise-separated tuples

Sorting and common translation replace a tuple by its adjacent-gap vector

```text
(g_1(m),...,g_(r-1)(m)).                                (8.3)
```

They do not make these gaps equal or commensurable.  Common translations of
one shape preserve the vector exactly.  Therefore convergence on arithmetic
progressions

```text
(0,n,2n,...,(r-1)n)                                    (8.4)
```

does not prove convergence on arbitrary separated tuples.  Conversely, the
stationary stress in Section 6 already uses AP shapes, so AP overlap by itself
does not improve the local entropy argument.  Lemmas 3.1 and 5.1 are stated
for arbitrary ordered shapes and use no AP property.

---

## 9. Surviving proof target

At the first cut, after anchoring its first suffix site, a least-order defect
provides

```text
|<a,U^(g_m)b_m>|>=eta-o(1),
g_m->infinity,                                           (9.1)
```

with one fixed finite-alphabet function `a` and moving suffix functions
`b_m`, each made from only `r-1` fixed role tests but at offsets whose
diameters diverge.  A valid ordered-information proof would be complete if it
established any one of the following from the one-transformation provenance:

1. `{b_m}` is precompact in `L2` along an infinite bad subsequence;
2. for every `epsilon>0`, all those `b_m` admit `L2` approximations within
   `epsilon` in one fixed finite-dimensional cylinder space;
3. the alpha maximizers in (3.8) are tight in fixed past/future sigma-algebras;
4. after exposing finitely many translated rows, a conditional information
   increment `kappa(r,eta)>0` survives in a fixed bounded window.

Items 1 and 2 contradict ordinary mixing by (3.10); item 3 extracts fixed
past/future events by martingale compactness; item 4 would make translated
entropy deficits genuinely additive until a bounded lower-order circuit
appears.

Theorem 6.1 refutes versions of these statements based only on one shape and
stationarity, even with a proved strong mixing modulus for that fixed model.
The finite parity law refutes versions based only on a single-row entropy
vector.  Lemma 4.1 gives pointwise tail approximation but no uniform radius.
Thus the remaining assertion must compare **infinitely many moving shapes in
one fixed process** and retain their common power origin.  That assertion is
weaker in form than the full conclusion (it is a compactness/tightness
criterion), but no derivation from the stated hypotheses is known; in this
context it is theorem-strength relative to least-order descent.

---

## 10. Computational audit

`verify_r577_ordered_information_flow.py` performs exact rational checks of:

- all proper marginals of `lambda_rho`;
- equality of every cut MI and every pair-given-rest CMI with `Delta`;
- the all-zero cut covariance `rho/2^r`;
- the nonmonotonic conditional-information example;
- double stochasticity and `D`-step positivity of the recurrence state
  chain;
- the recurrence local law `lambda_rho`;
- bijectivity of the finite initial-state/innovation map and exact recovery of
  every translated syndrome;
- the exact block-entropy and weighted-Shearer ledgers.

Run:

```text
python3 verify_r577_ordered_information_flow.py
```

It prints:

```text
R-577 ordered-information-flow checks: PASS
```

---

## 11. Registry summary

**Mechanism.** Order a least failed separated row, regard its pure top
relative entropy as information crossing every temporal cut, condition on
intervening roles, localize by finite-partition martingales, and translate the
same configuration in an attempt to force a fixed prefix-suffix dependence.

**Strongest proved lemmas.** The all-cut identity (2.2), the quantitative
Pinsker bound (1.11), the alpha obstruction (3.9), the quantitative
deterministic-tail replacement (4.3), the weighted-Shearer translate ledger
(5.2), and the primitive arbitrary-shape recurrence theorem (6.1)-(6.14).

**First unresolved assertion.** Prove same-process `L2` precompactness or a
uniform finite-window approximation for one anchored moving suffix family
along infinitely many bad shapes.  Ordinary martingale convergence gives
only row-dependent windows.

**Strength relative to the target.** Such compactness would immediately
settle least-order descent by ordinary twofold mixing.  No entropy inequality
proved here implies it, and the explicit stresses show that any version which
forgets the infinitely-many-shapes/one-fixed-process provenance is false.

**Stress models.** Full-support finite noisy parity; the four-bit
conditional-CMI nonmonotonicity model; a primitive exponentially alpha-mixing
binary recurrence realizing noisy parity on every translate of an arbitrary
finite shape; and the orthogonal bilateral-shift compactness stress.

**Quantifier audit.** All dynamical row limits are ordinary, all times are
sorted only after a finite-permutation subsequence, arbitrary gap vectors are
kept distinct from APs, alpha mixing is never inferred from pointwise mixing,
and the only strong data-processing estimate used is the explicitly proved
Doeblin minorization for the recurrence stress.

**Status.** Completed/registered as a sharp boundary for the ordered
information-flow route.  It proves no Rokhlin counterexample and no
unrestricted multiple-mixing theorem.
