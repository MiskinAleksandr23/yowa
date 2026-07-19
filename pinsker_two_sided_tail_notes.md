# R-075: two-sided Pinsker predictors and the endpoint-cancellation barrier

## 1. Verdict

There is an exact two-sided construction attached to an ordered least bad
tuple.  Its earliest endpoint has a nonzero predictor in a remote future
coalition, its latest endpoint has a nonzero predictor in the reflected
remote past coalition, and an interior endpoint has a predictor in the
remote exterior algebra.  For binary role observables the two endpoint
coalitions also satisfy a pointwise cancellation identity: after translating
the past coalition back to the original tuple, every interior sign cancels
and only the two endpoint signs remain.

This does not prove multiple mixing.  In a finite zero-entropy coding, every
remote future and every remote past half-line is already the entire coded
factor, at every finite cutoff.  Thus one-sided and two-sided tail
measurability is tautological after the Pinsker reduction.  Finite-window
recovery takes an iterated limit: first the window endpoint tends to infinity
at a fixed cutoff, and only afterward may the cutoff move.  Along a bad
tuple this produces moving decoder templates of uncontrolled length.  The
endpoint-cancellation identity evaluates their shifted product by twofold
mixing, but the two predictors concern different endpoints; it gives no
positive lower bound for that shifted product.

The precise sufficient missing statement is a compact-template alignment of
one endpoint predictor at the first remaining tuple site.  That statement
would genuinely reduce the number of remote clusters and contradict the
least-order hypothesis.  Neither zero entropy, membership in both one-sided
tails, nor the simultaneous future/past tuple identities imply it.  A
mixing rank-one zero-entropy probability algebra with a fair binary generator
is an explicit countermodel to every version which uses only the tail
algebras.

The derivation in Sections 2--9 was made before comparison with R-057.  The
comparison is recorded in Section 10.

## 2. Exact reduction and what “binary generator” permits

Let `(X,B,mu,T)` be an invertible standard probability-preserving system.
Write `Pi(T)` for its completed Pinsker algebra.

The factor theorem used here is the following standard relative-K theorem.

> **Pinsker characteristic-factor theorem.**  The extension of `T` over
> `Pi(T)` is relatively K and hence relatively mixing of every finite order.
> In particular, for bounded `f_0,...,f_(s-1)` and integer vectors with
> `min_(i!=j)|n_i-n_j|->infinity`, relative mixing of order `s` gives
> ```text
> || E(product_i U^(n_i)f_i | Pi(T))
>       - product_i U^(n_i)E(f_i|Pi(T)) ||_2 ->0,       (2.1)
> ```
> where `Uf=f o T`.  Consequently `T` is mixing of order `s` whenever its
> Pinsker factor is mixing of order `s`.

This is the relative Rokhlin--Sinai/K theorem, not an inference from the
tail of one arbitrarily chosen partition.  It is stated in the standard
Lebesgue category and does not assume that `h(T)` is finite.

Suppose `r>=3` is the least failed order for a mixing `T`.  Factors inherit
all lower-order mixing properties.  By (2.1), the factor

```text
(X,Pi(T),mu,T)                                         (2.2)
```

also fails order `r`, is mixing through order `r-1`, and has entropy zero.
It is nontrivial.  This is the only point at which the general system is
replaced by a zero-entropy system.

The generator theorem used after (2.2) is also precise.

> **Krieger finite-generator theorem (prescribed-distribution form).**  If
> an ergodic aperiodic invertible standard probability system has
> `h(T)<H(p_1,...,p_k)`, it has a generating `k`-set partition with atom
> measures `p_1,...,p_k`.

A nontrivial mixing factor is aperiodic.  Taking `p=(1/2,1/2)` after (2.2)
therefore gives a fair binary generator `P`, or equivalently a fair sign
generator `S in {+-1}`.  No finite generator is asserted for the original
possibly infinite-entropy system.

There is a second important limitation.  Krieger's theorem does **not** say
that a failure is witnessed by the same one-time sign `S` in all roles.
The original factor witnesses may be approximated by cylinder sets in

```text
P^[-L,L]=join_(|k|<=L)T^(-k)P.                        (2.3)
```

Equivalently, after putting `Q=P^[-L,L]`, there are different fixed
`Q`-measurable role functions.  They may be taken to be signs
`Z_i=2 1_(A_i)-1`, but generally `Z_i!=Z_j` and the cylinder events need not
have measure `1/2`.

The approximation is uniform over every integer tuple.  For sets `A_i,B_i`,

```text
|mu(intersection_i T^(-n_i)A_i)
   -mu(intersection_i T^(-n_i)B_i)|
 <=sum_i mu(A_i triangle B_i),                         (2.4)
```

and the products of the one-coordinate measures have the same bound.  For
bounded functions, telescoping gives

```text
| integral product_i U^(n_i)f_i
       -integral product_i U^(n_i)g_i |
 <=sum_i ||f_i-g_i||_1 product_(j!=i) M_j,             (2.5)
```

where `M_j=max(||f_j||_infinity,||g_j||_infinity)`.
Thus a fixed cylinder approximation retains a fixed fraction of the defect,
uniformly for positive and negative configurations.  Since the reduced
factor has entropy zero, every finite block partition `Q` in (2.3) also has
`h(T,Q)=0`.

Reducing further to one identical sign in every role is not legitimate.
At the level of limiting laws, a small bounded alternating top tensor has all
proper marginals product and is invisible on every diagonal tensor
`f tensor ... tensor f`.  Positivity is retained by adding a sufficiently
small alternating density to product measure.  Hence diagonal polarization
recovers only the symmetrized interaction and can erase a genuine ordered
defect.

## 3. The exact one-sided and exterior tail theorem

Let `Q` be any finite partition and set

```text
Q_n=T^(-n)Q,
B_Q=join_(n in Z)Q_n,
F_N^+=join_(n>=N)Q_n,
F_N^-=join_(n<=-N)Q_n,
E_N=F_N^- join F_N^+,
T_Q^+=intersection_(N>=1)F_N^+,
T_Q^-=intersection_(N>=1)F_N^-,
D_Q=intersection_(N>=1)E_N.                           (3.1)
```

All algebras are completed.  The finite-process Rokhlin--Sinai theorem says

```text
T_Q^+=T_Q^-=Pi(B_Q,T).                                (3.2)
```

The right side is the Pinsker algebra of the factor generated by `Q`.  It is
not automatically the global Pinsker algebra, although it is contained in
it.  The only entropy hypothesis in (3.2) is `H(Q)<infinity`; the ambient
system can have infinite entropy.  In contrast, `D_Q` can strictly contain
`T_Q^- join T_Q^+` and need not be contained in the Pinsker algebra.

For arbitrary `f in L^2(B)`, the decreasing reverse-martingale identities are

```text
E(f|F_N^+) -> E(f|T_Q^+),
E(f|F_N^-) -> E(f|T_Q^-),
E(f|E_N)   -> E(f|D_Q)                                (3.3)
```

in `L^2`.  If `G_m subset F_(a_m)^+`, `a_m->infinity`, then the exact tower
identity and error estimate are

```text
E(f|G_m)=E(E(f|F_(a_m)^+)|G_m),
||E(f|G_m)-E(E(f|T_Q^+)|G_m)||_2
 <=||E(f|F_(a_m)^+)-E(f|T_Q^+)||_2 ->0.               (3.4)
```

There are past analogues.  If `G_m subset E_(a_m)`, the two-sided version is

```text
E(f|G_m)=E(E(f|E_(a_m))|G_m),
||E(f|G_m)-E(E(f|D_Q)|G_m)||_2
 <=||E(f|E_(a_m))-E(f|D_Q)||_2 ->0.                   (3.5)
```

These formulas require no mixing rate and remain valid for arbitrary signed
time sets.

There is also a weak-limit form.  If `g_m` is bounded in `L^2`,
`g_m in L^2(F_(a_m)^+)`, and `g_m` converges weakly to `g`, then
`g in L^2(T_Q^+)`: for every fixed `N`, the tail of the sequence lies in the
weakly closed subspace `L^2(F_N^+)`.  The analogous conclusions are
`g in L^2(T_Q^-)` and `g in L^2(D_Q)` for past and exterior escape.

## 4. Zero entropy makes both half-lines the whole factor

The special zero-entropy conclusion is stronger than merely taking the
intersection in (3.2).

> **Proposition 4.1 (exact deterministic half-lines).**  If `Q` is finite
> and `h(T,Q)=0`, then, modulo null sets, for every integer `N>=1`,
> ```text
> F_N^+=F_N^-=E_N=B_Q.                                (4.1)
> ```
> Hence
> ```text
> T_Q^+=T_Q^-=D_Q=B_Q                                (4.2)
> ```
> and for every `f in L^2(B)`,
> ```text
> E(f|F_N^+)=E(f|F_N^-)=E(f|E_N)=E(f|B_Q)             (4.3)
> ```
> exactly, at every cutoff `N`.

**Proof.**  The entropy-rate formulas for an invertible process give

```text
H(Q_0|F_1^+)=h(T,Q)=H(Q_0|F_1^-).                    (4.4)
```

Conditional entropy zero means `Q_0 subset F_1^+` and
`Q_0 subset F_1^-`.  Shifting gives

```text
Q_k subset join_(j>=k+1)Q_j,
Q_k subset join_(j<=k-1)Q_j.                          (4.5)
```

For fixed `N`, start with `Q_(N-1) subset F_N^+` and apply finite downward
induction in (4.5).  Every `Q_k`, including each fixed `k<N`, belongs to
`F_N^+`; coordinates `k>=N` belong by definition.  Thus
`B_Q subset F_N^+`, and the reverse inclusion is immediate.  The past proof
is the same.  Equations (4.2)--(4.3) follow.  QED.

Finite windows still involve a nonuniform second limit.  For fixed `N`,

```text
Q^[N,L]=join_(n=N)^L Q_n increases to F_N^+,
E(f|Q^[N,L]) ->E(f|B_Q)            as L->infinity.    (4.6)
```

The analogous past windows are `Q^[-L,-N]`.  If `f` is `B_Q`-measurable,
one may choose `L=L(N,epsilon)` so that the error is below `epsilon`, but
(4.4) supplies no bound on this length as `N` varies.

For a sign `Z in {+-1}` and a finite window algebra `A`, the entropy and
prediction errors obey the useful exact ledger

```text
||Z-E(Z|A)||_2^2=E Var(Z|A)
                <=H_2(Z|A),                           (4.7)
```

because `4p(1-p)<=h_2(p)`.  Thus the conditional entropies in (4.6) tend to
zero at each fixed cutoff, but again with no diagonal rate.

## 5. Ordered least-bad tuples and their tail predictors

Let `f_0,...,f_(r-1)` be bounded centered functions measurable with respect
to one finite partition `Q`.  Suppose

```text
sep(n^m)=min_(i!=j)|n_i^m-n_j^m| ->infinity,
integral product_i U^(n_i^m)f_i ->delta!=0,            (5.1)
```

and `r` is the least failed order.  Pass to one of the finitely many order
types and relabel the roles so that

```text
n_0^m<...<n_(r-1)^m.                                  (5.2)
```

Translation invariance permits `n_0^m=0`.  Put
`d_m=min_i(n_(i+1)^m-n_i^m)`.  Original negative times have disappeared only
by a common translation; no positivity assumption was made.

For an endpoint define

```text
R_m=product_(i=1)^(r-1) U^(n_i^m)f_i.                 (5.3)
```

Then `R_m in L^2(F_(d_m)^+)`.  It is bounded, has mean tending to zero by
the lower-order hypothesis, and satisfies

```text
<f_0,R_m> ->delta.                                    (5.4)
```

Every weakly convergent subsequence therefore has a nonzero centered limit
`h_0 in L^2(T_Q^+)`.  Normalizing at the last endpoint gives a nonzero
`h_(r-1) in L^2(T_Q^-)` correlated with `f_(r-1)`.

For an interior role `j`, put

```text
C_(j,m)=product_(i!=j)U^(n_i^m-n_j^m)f_i.             (5.5)
```

It belongs to `L^2(E_(d_m))`, and every weak cluster point is a nonzero
element of `L^2(D_Q)` correlated with `f_j`.  If

```text
G_(j,m)=sigma(Q_(n_i^m-n_j^m):i!=j),                  (5.6)
```

then (3.5) gives the exact predictor identity

```text
E(f_j|G_(j,m))
 =E(E(f_j|E_(d_m))|G_(j,m))                           (5.7)
```

and its reverse-martingale approximation by `E(f_j|D_Q)`.  At zero entropy,
(4.3) turns (5.7) into the tautology `E(f_j|G)=E(f_j|G)`; it supplies no
extra control on the sparse conditional expectation.

The information form is also exact.  If `A` is an anchor event,
`q=1_A-mu(A)`, and a `G_m`-measurable `v_m` with `||v_m||_2<=1` satisfies
`|<q,v_m>|>=c`, then

```text
||E(q|G_m)||_2>=c,
I(1_A;G_m)>=2||E(q|G_m)||_2^2>=2c^2                  (5.8)
```

with natural logarithms; the second inequality is conditional Pinsker.
This positive information lands in the remote Pinsker tail by (3.4), but in
the zero-entropy factor that tail is the full algebra.

## 6. A genuinely tuple-origin two-sided sign identity

The preceding tail membership is sigma-algebra bookkeeping.  Binary role
observables retain one additional identity coming from the fact that the two
coalitions are complementary products of the *same ordered tuple*.

Let `Z_i in {+-1}` be fixed role signs, not necessarily equal or fair, and
let `t_0^m=0<t_1^m<...<t_(r-1)^m` be the ordered tuple.  Put

```text
R_m=product_(i=1)^(r-1)U^(t_i^m)Z_i,
L_m=product_(i=0)^(r-2)U^(t_i^m-t_(r-1)^m)Z_i.        (6.1)
```

Thus `R_m` is a future coalition at the earliest endpoint and `L_m` is a
past coalition at the latest endpoint.  Both preserve the full tuple
moment:

```text
E[Z_0 R_m]=E[Z_(r-1)L_m]
           =E product_i U^(t_i^m)Z_i.                 (6.2)
```

More importantly, `Z_i^2=1` gives the pointwise boundary identity

```text
R_m . U^(t_(r-1)^m)L_m
 =Z_0 . U^(t_(r-1)^m)Z_(r-1).                         (6.3)
```

Every interior role cancels.  This is not a generic two-tail statement and
is not shared by arbitrary remote block reconstructions.

Let `a_i=E Z_i`.  At a least failed order, all proper separated role laws
tend to product.  If

```text
kappa=lim_m(E product_i U^(t_i^m)Z_i-product_i a_i)
       !=0,                                           (6.4)
```

then

```text
Cov(Z_0,R_m)->kappa,
Cov(Z_(r-1),L_m)->kappa.                              (6.5)
```

Thus (6.1) gives simultaneous, nontrivial tuple-origin future and past
predictors.  Nevertheless (6.3) and ordinary twofold mixing give only

```text
E[R_m U^(t_(r-1)^m)L_m] ->a_0 a_(r-1),                (6.6)
```

which contains no positive term forced by `kappa`.

There is an exact conditional-law description.  For nonconstant binary
roles set `e_i=(Z_i-a_i)/sqrt(Var Z_i)`.  Every limiting `r`-site law with
product proper marginals has density

```text
d lambda/d(product_i nu_i)=1+theta product_i e_i,     (6.7)
```

because each centered one-site `L^2` space is one-dimensional.  Hence

```text
E_lambda[e_0|Z_1,...,Z_(r-1)]
   =theta product_(i=1)^(r-1)e_i,                     (6.8)
```

with the reflected formula at the last endpoint.  Finite-alphabet
convergence makes (6.8) an `L^2` asymptotic identity along the graph tuples.
For fair roles `e_i=Z_i`, so (6.3) is also an exact identity between the two
conditional-predictor monomials.  For biased roles, the standardized squares
do not cancel; raw signs retain (6.3), while standardized predictors retain
(6.8).

If all endpoint roles are the same fair sign, both `R_m` and `L_m` predict
the same fixed sign at their respective normalized origins.  At the common
origin their joint support consists of `2r-2` pairwise-separated sites, and
their covariance is an uncontrolled order-`2r-2` correlation.  Translating
`L_m` to make the interior signs cancel changes its predicted target from the
origin sign to the last sign, after which (6.6) is exactly what mixing says.
This is the two-sided alignment obstruction in its shortest form.

## 7. The exact endpoint-replacement lemma that would work

The phrase “replace the first endpoint by its future predictor” becomes a
valid reduction only with a fixed or compact family of normalized decoder
templates.

> **Proposition 7.1 (compact-template cluster reduction).**  Assume (5.1)--
> (5.3), and let
> `G_m=sigma(Q_(n_i^m):1<=i<=r-1)` and
> `p_m=E(f_0|G_m)`.  Suppose there is an `L^2`-compact set `K` and
> `v_m in K` such that
> ```text
> ||p_m-U^(n_1^m)v_m||_2 ->0.                          (7.1)
> ```
> Then `delta=0`.  Thus (7.1) rules out a least-order bad tuple.

**Proof.**  Pass to a subsequence with `v_m->v` in `L^2`.  Since the other
factors are bounded,

```text
delta=lim_m integral U^(n_1^m)(v f_1)
                     product_(i=2)^(r-1)U^(n_i^m)f_i. (7.2)
```

This is an `(r-1)`-cluster correlation of fixed observables.  Least-order
mixing makes it the product of their means.  At least one of
`f_2,...,f_(r-1)` is present and centered, so the product is zero.  QED.

The same proof works when a decoder is aligned at any remaining tuple site,
or when `K` is replaced by a family uniformly approximable by finitely many
`L^2` templates.  This is a genuine order reduction rather than a
restatement of the desired conclusion.

Zero entropy gives nothing resembling (7.1).  If a finite-window decoder
`c_m` reconstructs a nonconstant centered `f_0` from a window beginning at
`n_1^m`, then its normalized template
`U^(-n_1^m)c_m` must escape every `L^2`-compact set.  Indeed, mixing is
uniform on a compact set by a finite-net argument, so

```text
sup_(v in K)|<f_0,U^n v>| ->0                         (7.3)
```

for every compact `K subset L^2_0`.  Strong reconstruction would instead
make this inner product tend to `||f_0||_2^2`.

Even a fixed window length cannot work.  For fixed `L`, the unit ball of the
finite-dimensional space `L^2(Q^[0,L])` is compact, and mixing gives

```text
||E(f_0|Q^[N,N+L])||_2 ->0                            (7.4)
```

for centered `f_0`.  Hence zero-entropy reconstruction forces the decoder
length or its normalized complexity to diverge.  There is no theorem relating
that divergence to the arbitrary gaps of (5.2); the recovery window can run
through all later tuple sites.

## 8. Two other terminal implications and why they are extra hypotheses

If a nontrivial event `A` belonged to two genuinely asymptotically
independent remote algebras, there would be an immediate contradiction.  More
precisely, if

```text
alpha_N=sup{|mu(B intersect C)-mu(B)mu(C)|:
             B in F_N^-, C in F_N^+} ->0,             (8.1)
```

then `A in intersection_N(F_N^- intersection F_N^+)` would give
`mu(A)(1-mu(A))<=alpha_N` for every `N`, so `A` would be trivial.  Ordinary
mixing does not imply (8.1); it controls each fixed pair of events, not the
supremum over moving half-line events.

Likewise, a nonzero centered tail shadow in a `T`-invariant compact factor
would contradict mixing.  A relatively compact orbit has a strongly
convergent subsequence `U^(n_j)h`, whereas mixing makes every such sequence
with `|n_j|->infinity` converge weakly to zero.  Norm preservation then forces
`h=0`.  What is missing is a tuple-origin theorem forcing relative
compactness.  Tail membership itself supplies only a closed invariant
zero-entropy factor, which can be mixing and have no compact vectors.

## 9. Explicit probability-algebra countermodel to tail-only promotion

Take a nontrivial restricted-growth staircase rank-one automorphism.  In the
standard construction the spacer vector at stage `j` is
`(0,1,...,r_j-1)`, with `r_j->infinity` and `r_j^2/h_j->0`.  The staircase
mixing theorem makes the resulting probability automorphism mixing, and
rank one gives entropy zero.  This supplies a concrete standard
mixing zero-entropy probability algebra `(B,mu,T)`.

By the prescribed-distribution Krieger theorem choose a fair binary
generator `Q={A,A^c}`.  Proposition 4.1 gives, for every `N`,

```text
F_N^+=F_N^-=B.                                        (9.1)
```

In particular the fixed event `A`, of measure `1/2`, belongs simultaneously
to both remote half-lines at every cutoff, and

```text
alpha(F_N^-,F_N^+)=1/4                                (9.2)
```

for every `N`.  The upper bound `1/4` is universal, and equality follows by
testing `(A,A)`.

For any `epsilon_N->0`, upward martingale convergence provides finite moving
blocks

```text
c_N^+=E(1_A|Q^[N,L_N]),
c_N^-=E(1_A|Q^[-L'_N,-N])                             (9.3)
```

with both `L^2` errors below `epsilon_N`.  Hence

```text
||c_N^+-c_N^-||_2->0,
Cov(c_N^+,c_N^-)->1/4.                                (9.4)
```

The two supporting blocks recede in opposite directions and are separated
by `2N`; their lengths and decoder rules move.  This is an actual mixing
probability system, not an abstract coupling, and it falsifies all of the
following tail-only claims:

```text
mixing makes remote half-line algebras asymptotically independent;
a fixed variable in both one-sided tails is trivial;
two remote finite-block reconstructions yield a compact orbit template.
```

It is not a counterexample to multiple mixing and need not realize the
internally pairwise-sparse tuple coalitions of Section 6.  Its exact role is
to show that the missing assertion must use the tuple-origin cancellation or
another graph identity, not only tail measurability.

## 10. Comparison with R-057 and exact remaining gap

After the independent derivation above, R-057 was checked.  Its general
one-sided weak-shadow theorem, finite-process Rokhlin--Sinai identification,
exterior-tail warning, and moving-block zero-entropy test agree with Sections
3--5 and 9.  Those facts are not a new mechanism under a new name.

The additional R-075 ledger is the simultaneous ordered-endpoint construction
(6.1)--(6.5), its exact sign boundary cancellation (6.3), and the precise
compact-template order-reduction criterion (7.1).  They retain more of the
single-tuple origin than bare Pinsker membership.  The cancellation identity,
however, lands on the already-mixing endpoint pair exactly when one predictor
is translated into cancellation position.  Keeping both predictors at one
anchor instead creates an uncontrolled separated `2r-2` correlation.

The first unresolved assertion is therefore:

> From the actual ordered off-diagonal tuples, prove either a compact-template
> alignment of the form (7.1), or a positive lower bound for the shifted
> endpoint-coalition product in (6.6) which survives the exact pointwise
> cancellation (6.3), without assuming the order-`2r-2` conclusion or a
> uniform mixing coefficient for moving half-line/block algebras.

The first alternative would imply the order-`r` result by Proposition 7.1.
The second must contain genuinely new information, since (6.3) and twofold
mixing already force its actual limit to the endpoint product.  Zero entropy,
Pinsker membership, conditional Pinsker information, two-sided remote
measurability, and finite-window martingales do not supply either alternative.
Thus the affirmative route is blocked at tuple-origin compact alignment, not
at an entropy or martingale calculation.
