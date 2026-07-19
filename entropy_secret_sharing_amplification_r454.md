# R-454 — Entropy and secret-sharing amplification under off-diagonal provenance

## 0. Scope and outcome

Let `r>=3` be a least failed mixing order and let `lambda` be a
nonproduct off-diagonal cluster of a mixing automorphism `T`, with every
proper role marginal equal to the corresponding product marginal.  This
note tests whether the following operations can turn the finite top-order
information in `lambda` into a positive entropy density:

1. translating a fixed finite block to many separated locations;
2. packing many translated copies of the bad configuration;
3. taking independent Cartesian copies and rematching their roles;
4. applying the origin-preserving R-425 conditional-square arity lift;
5. combining these operations with Shearer, Han, or ordinary Shannon
   submodularity.

There is a common exact obstruction.  For a finite block of one role, put
`h=H(W)` and let `delta` be the top total correlation of the corresponding
`r`-role block.  For `M` common translates, let `R_M` be the temporal total
correlation of the `M` copies of `W`, and let `D_M` be the total correlation
between the `r` complete role arrays.  Proper independence of the complete
role processes gives the sharp budget

```text
M delta-R_M <= D_M <= M h-R_M.                         (0.1)
```

Twofold mixing permits a recursively selected, arbitrarily sparse sequence
for which `R_M=o(M)`, and hence `D_M>=M delta-o(M)`.  This is genuine linear
secret amplification in the number of selected translates.  It has zero
integer-time density.  On the other hand, for every fixed sampling step
`q`, zero entropy gives

```text
H(W,T^qW,...,T^((M-1)q)W)=o(M),
R_M=Mh-o(M),
D_M=o(M).                                               (0.2)
```

Thus the same temporal redundancy which makes the Pinsker factor have zero
entropy absorbs all densely packed copies of the secret.  Passing from
fixed `M` to a remote next translate and passing from fixed `q` to
`M->infinity` occur in the hostile order.  Interchanging them would require
a uniform mixing estimate against a growing past, which is not supplied by
twofold mixing.

Cartesian copies do not improve this ledger.  Total correlation is relative
entropy, so every product of rolewise Markov channels maps `N` copies of a
defect `delta` to a defect at most `N delta`.  In the complete Cartesian
cell grid, only the `N` cells belonging to the original perfect matching
are nonproduct; all other `N^r-N` cells are exactly product.  Role
permutations merely relabel that matching.

For a finite proper-product law, conditional-square deletion changes the
defect from

```text
delta=I(A;Y)
```

to

```text
delta_square=I(Y^0;Y^1)
            =delta-I(A;Y^1|Y^0)<=delta.               (0.3)
```

Hard parity preserves one secret bit while the arity grows as
`r_n=2^n(r_0-2)+2`; noisy parity sends its Fourier coefficient `theta` to
`theta^(2^n)` and its information to `d(theta^(2^n))`.  Hence the lift
amplifies arity, not independent secret entropy.

There is an essential finite-observation qualification.  The genuine
R-425 lift conditions on the **complete anchor state**.  Projecting to a
finite anchor block before taking a conditional square is a different
operation.  If `U` is the observed anchor block and `V` the observed
complete remote block, the genuine lifted block satisfies only

```text
I(V^0;V^1)
 <= I(A;V)
 = I(U;V)+I(A;V|U).                                    (0.4)
```

The last term has no uniform same-block bound.  It can be the entire
lifted defect even when `I(U;V)=0`.  For each fixed remote block it vanishes
when the anchor observation is allowed to grow to the complete state, but
the required anchor window then depends on the remote block.  This is
another forbidden diagonal exchange.

After the valid Pinsker reduction, every R-425 iterate `lambda_n` is a
nonproduct invariant proper-product joining on
`r_n=2^n(r_0-2)+2` roles.  For a finite generator and symmetric blocks
`F_L`, its block defect satisfies

```text
Delta_(n,L) -> infinity       as L->infinity for fixed n,
0<=Delta_(n,L)<=E_L=o(L).                              (0.5)
```

Thus every finite lift still contains unbounded information, but only at
zero time density.  No bound is uniform in `n`; finite projection and
conditional squaring do not commute.

The parity and noisy-parity models below show that all Shannon inequalities,
all complementary-cut identities, and the arity recursion can be saturated
by one repeatedly counted secret.  The iid versions are stationary and
mixing but have positive entropy.  The finite-rotation versions have zero
entropy but are not mixing.  Neither is asserted to be an off-diagonal
cluster of one automorphism.  They audit the entropy inference; they do not
furnish a counterexample to multiple mixing.

The strongest new result of this branch is therefore the exact budget
(0.1), together with the Cartesian and conditional-square no-amplification
theorems and the precise limit-order obstruction (0.4)--(0.5).  A positive
entropy contradiction would require an origin-sensitive estimate forcing
`R_M<=M(delta-epsilon)` on a positive-density family, or a uniform bound on
`I(A;V_L|U_L)`.  Either assertion is absent from qualitative twofold mixing
and zero entropy and is not supplied by submodularity.

All finite entropies below use natural logarithms.  Completed sigma-algebras
are understood modulo null sets.

---

## 1. The proper-product cluster and its zero-entropy localization

Let `T` be mixing through order `r-1` and suppose a separated `r`-tuple
fails to mix.  After a finite permutation, a common translation of the
times, and passage to a subsequence, write

```text
0=p_0(m)<p_1(m)<...<p_(r-1)(m),
min_(i<j)|p_i(m)-p_j(m)| -> infinity,                  (1.1)
```

and let

```text
lambda_m=(x |->(T^(p_0(m))x,...,T^(p_(r-1)(m))x))_*mu
        ->lambda.                                      (1.2)
```

Then `lambda` is invariant under `T^(times r)`, is nonproduct, and

```text
(pi_J)_*lambda=mu^J
for every proper J subset [r].                         (1.3)
```

The proper-marginal assertion uses only the already known orders at most
`r-1`, with fixed cylinder tests.  Negative original times cause no issue:
the normalization in (1.1) is a common translation and uses invertibility.

The relative Pinsker theorem gives the following valid reduction.  If
`Pi(T)` is the Pinsker factor, then for every fixed finite separated array
and every fixed bounded observables, the product differs in `L2` from the
product of the conditional expectations on `Pi(T)` by a term tending to
zero.  Consequently a least-order defect descends to the Pinsker factor at
the same order.  Factors inherit all already known lower mixing orders.
We may therefore replace the system by a nontrivial mixing zero-entropy
factor and assume

```text
h_mu(T)=0.                                             (1.4)
```

Fix a finite generator `P`; a finite subpartition and a fixed orbit window
detecting the defect suffice if one first works with a countable generator.
For a finite set `F subset Z`, put

```text
P_F=join_(t in F)T^(-t)P,
E(F)=H_mu(P_F).                                        (1.5)
```

Let `Y_i^F` be the `P_F`-name of role `i` under `lambda`, and define

```text
Delta(F)=sum_(i<r)H(Y_i^F)-H(Y_[r]^F)
        =rE(F)-H_lambda(Y_[r]^F).                      (1.6)
```

### Proposition 1.1 (one secret on every complementary cut)

For every nonempty proper `A subset [r]`,

```text
Delta(F)=I_lambda(Y_A^F;Y_(A^c)^F).                   (1.7)
```

In particular,

```text
0<=Delta(F)<=min_(i<r)H(Y_i^F)=E(F).                  (1.8)
```

#### Proof

By (1.3), the variables in every proper family of roles are mutually
independent as **complete processes**, hence also after every finite
observation.  Therefore

```text
H(Y_A^F)=|A|E(F),
H(Y_(A^c)^F)=|A^c|E(F).                               (1.9)
```

Subtracting the entropy of the full vector gives (1.7).  Mutual information
is nonnegative and is bounded by the entropy of either side; take a
singleton side to obtain (1.8).  QED.

The exponentially many identities (1.7) do not describe exponentially
many independent secrets.  They may all be the same top-order constraint;
Section 7 gives exact parity examples.

Take nested symmetric intervals `F_L=[-L,L]` and put `E_L=E(F_L)`,
`Delta_L=Delta(F_L)`.  Since `P` generates, the finite product partitions
increase to the full product sigma-algebra.  The product measure `mu^r` is
ergodic under `T^(times r)` because `T` is mixing.  A nonproduct invariant
`lambda` cannot be absolutely continuous with respect to `mu^r`: the
Radon--Nikodym density of an absolutely continuous invariant probability
would be invariant and hence constant.  Thus `lambda` has a nonzero
singular component, and

```text
D(lambda||mu^r)=infinity.                              (1.10)
```

Monotone convergence of relative entropy over generating finite
partitions, together with (1.6), gives

```text
Delta_L increases to infinity.                        (1.11)
```

On the other hand, (1.8) and zero entropy imply

```text
Delta_L<=E_L=o(L).                                    (1.12)
```

This is the basic infinite-secret/zero-rate ledger.

---

## 2. Exact temporal secret budget

The next identity is purely finite and will be applied to translated
blocks of the role processes.

Let `Z_i^j`, `i in [r]`, `j in [M]`, be finite random variables.  Write

```text
Z_i^J=(Z_i^1,...,Z_i^M),
C_j=(Z_0^j,...,Z_(r-1)^j).                            (2.1)
```

Assume that every proper family of complete row vectors is product:

```text
Law((Z_i^J)_(i in A))=tensor_(i in A)Law(Z_i^J)
for every proper A subset [r].                         (2.2)
```

Define the column defects, the full role-array defect, and the temporal
redundancies by

```text
delta_j =sum_i H(Z_i^j)-H(C_j),
D_J     =sum_i H(Z_i^J)-H((Z_i^J)_(i<r)),
R_i     =sum_j H(Z_i^j)-H(Z_i^J),
R_*     =sum_j H(C_j)-H(C_1,...,C_M).                 (2.3)
```

### Theorem 2.1 (time-versus-secret identity)

One has the exact identity

```text
sum_(j=1)^M delta_j
 =D_J+sum_(i<r)R_i-R_*.                               (2.4)
```

Moreover, for every `k in [r]`,

```text
R_*>=sum_(i!=k)R_i,                                   (2.5)
D_J=I(Z_k^J;Z_(-k)^J)<=H(Z_k^J).                      (2.6)
```

Consequently

```text
sum_j delta_j-min_i R_i
 <=D_J
 <=min_i H(Z_i^J).                                    (2.7)
```

#### Proof

Expand the right side of (2.4):

```text
D_J+sum_i R_i-R_*
 =sum_(i,j)H(Z_i^j)-sum_jH(C_j)
 =sum_j delta_j.                                      (2.8)
```

For (2.5), view `R_*` as the total correlation between the `M` column
vectors.  Project every column to the proper role set `[r]\{k}`.  Total
correlation is relative entropy and decreases under this coordinatewise
projection.  By (2.2), the projected complete role rows are independent,
so their temporal total correlation is

```text
sum_j H(Z_(-k)^j)-H(Z_(-k)^J)
 =sum_(i!=k)R_i.                                      (2.9)
```

This proves (2.5).  Proper independence of the `r-1` complementary row
vectors also gives

```text
H(Z_(-k)^J)=sum_(i!=k)H(Z_i^J),                       (2.10)
```

and (2.6) follows by expanding mutual information.  Insert (2.5) in
(2.4), choose a role with minimal `R_i`, and use (2.6) for the upper bound.
QED.

### Corollary 2.2 (stationary equal-role budget)

Suppose every column has the same proper-product law, every one-role
column has entropy `h`, and every complete role row has the same marginal
law.  Put

```text
delta_j=delta,
R_i=R_M=Mh-H(Z_i^J).                                  (2.11)
```

Then

```text
Mdelta-R_M<=D_J<=Mh-R_M.                              (2.12)
```

Both inequalities can be equalities.  In a hard group-parity process the
same group-valued secret is recoverable across every complementary cut;
then `delta=h` and

```text
D_J=H(Z_i^J)=Mh-R_M.                                  (2.13)
```

Thus temporal redundancy pays for repeated uses of exactly the same
secret, one nat for one nat.  No Shannon inequality can count those uses as
independent messages without first proving a conditional innovation bound.

---

## 3. Sparse amplification versus positive-density packing

Apply Theorem 2.1 under `lambda`.  Fix a finite set `F` and write

```text
W_t=P_F(T^t x),       h=H_mu(W_0),
Z_i^j=Y_i^(F+t_j).                                    (3.1)
```

Because every proper family of complete role processes is product, (2.2)
holds for every finite list of translations.  Diagonal invariance of
`lambda` makes every column defect equal to

```text
delta=Delta(F)>0.                                     (3.2)
```

The common one-role temporal redundancy is

```text
R_M(t_1,...,t_M)
 =Mh-H_mu(W_(t_1),...,W_(t_M)).                       (3.3)
```

### Theorem 3.1 (rate-free sparse secret amplification)

For every positive summable or sublinear error schedule
`epsilon_j>0`, and every prescribed lower bounds on the successive gaps,
there are integers `t_1,t_2,...` obeying those lower bounds such that

```text
I(W_(t_j);W_(t_1),...,W_(t_(j-1)))<=epsilon_j,        (3.4)
R_M<=sum_(j=2)^M epsilon_j,                           (3.5)
D_M>=Mdelta-sum_(j=2)^M epsilon_j.                    (3.6)
```

#### Proof

After `t_1,...,t_(j-1)` have been fixed, their joint finite-valued name is
a single fixed finite measurable partition.  Twofold mixing of `T` says
that this partition and the translate of the fixed finite partition
generated by `W_0` become independent atom by atom.  Since there are only
finitely many atoms, the joint law converges in total variation to the
product law, and hence its mutual information tends to zero.  Choose `t_j`
far enough to obtain (3.4) and the prescribed gap.  The chain rule for
temporal total correlation gives

```text
R_M=sum_(j=2)^M I(W_(t_j);W_(t_1),...,W_(t_(j-1))),  (3.7)
```

which proves (3.5).  Formula (3.6) is (2.12).  QED.

This theorem uses twofold mixing only in the legitimate order

```text
finite past fixed -> choose one new remote translate.             (3.8)
```

The chosen gaps can grow faster than any prescribed sequence.  Therefore
(3.6) is positive **sequence entropy** for the top secret, not positive KS
entropy.

### Theorem 3.2 (every fixed-density arithmetic sampling has zero rate)

Assume `h_mu(T)=0`.  For every fixed nonzero integer `q`, take
`t_j=jq`, `0<=j<M`.  Then

```text
H_mu(W_0,W_q,...,W_((M-1)q))=o(M),                   (3.9)
R_M=Mh-o(M),                                          (3.10)
D_M=o(M).                                             (3.11)
```

#### Proof

Regard the finite partition generated by `W_0` as a partition for the
transformation `T^q`.  Since

```text
h_mu(T^q)=|q|h_mu(T)=0,                               (3.12)
```

its entropy rate is zero, which is (3.9).  Equation (3.10) is the
definition of `R_M`, and the upper bound in (2.12) gives (3.11).  QED.

Theorems 3.1 and 3.2 expose the exact noncommuting limits.  For every fixed
finite past one may choose a sufficiently remote next time, but for every
fixed sampling step the growing past eventually consumes `Mh-o(M)` nats of
temporal redundancy.  A conclusion of the form

```text
there exist q and epsilon<delta such that
R_M(q)<=M epsilon for all M                            (3.13)
```

would contradict (3.10).  It is a uniform mixing assertion against all
finite pasts generated along the progression.  It does not follow from
twofold mixing; using it here would import the desired higher-order
uniformity.

More generally, a positive-density set of translates could give a
contradiction only if one first proved a uniform conditional-information
increment on that set.  Pairwise mutual informations, even if uniformly
small at its distinct lags, do not control the growing-past terms in
(3.7).

---

## 4. Translated configurations and the Shearer cancellation

There is a complementary hypergraph form of the same obstruction.  Let
`(X_v)_(v in V)` be finite random variables and let `E` be a hypergraph on
`V` with maximum vertex degree at most `d`.  Write

```text
TC(X_A)=sum_(v in A)H(X_v)-H(X_A).                    (4.1)
```

### Proposition 4.1 (fractional-cover total-correlation ledger)

```text
sum_(e in E)TC(X_e)<=d TC(X_V).                       (4.2)
```

#### Proof

Add `d-deg(v)` copies of the singleton `{v}` to the edge family.  Every
vertex is then covered exactly `d` times.  Shearer's entropy inequality
gives

```text
dH(X_V)
 <=sum_(e in E)H(X_e)+sum_v(d-deg(v))H(X_v).          (4.3)
```

Rearranging (4.3) is exactly (4.2).  QED.

For all translates of one fixed `r`-site shape in a long cyclic interval,
the number of edges is linear in `|V|` and `d<=r`.  A defect `delta` on
each edge therefore forces only a positive density of **global entropy
deficit**.  A zero-entropy name on the consecutive/Folner vertex sets
arising from a fixed translated family already has

```text
TC(X_V)=sum_v H(X_v)-o(|V|),                          (4.4)
```

so (4.2) is compatible with, rather than contrary to, zero entropy.  If
`K` different translated shape families are added, both the number of
edges and the maximum degree grow by the factor `K`; the apparent sum of
the defects cancels against the cover multiplicity.

The conditional version does not create a sequential gain.  For a fixed
conditioning variable `C` and an edge `e`,

```text
TC(X_e)-TC(X_e|C)
 =sum_(v in e)I(C;X_v)-I(C;X_e),                     (4.5)
```

which has no fixed sign.  Thus an unconditional top defect need not remain
after conditioning on the constraints already packed.  Hard parity makes
this loss exact: once the shared parity syndrome has been learned, every
additional occurrence of the same syndrome has zero conditional secret
entropy.

For physical off-diagonal rows, all limit uses must retain the order

```text
finite block F and finite translate family I fixed
 -> m->infinity in the row p(m).                      (4.6)
```

Only then does the joint law converge to the corresponding finite
`lambda`-law.  If `|I|` or the block length grows with `m`, a new freezing
diagonal is required.  The resulting translation set can be made sparse,
as in Theorem 3.1, but qualitative mixing supplies no density bound.

Let `Q_I=P_(F+I)` be the one-role union name.  Under `lambda`, projection
to any `r-1` complete roles gives

```text
H_lambda(all r role Q_I-names)>=(r-1)H_mu(Q_I).       (4.7)
```

At a fixed physical row, the same joint name is a partition of the one
source orbit on

```text
union_(i<r)(p_i(m)+F+I).                              (4.8)
```

After a legitimate fixed-complexity approximation, (4.7) therefore becomes
a lower bound on the entropy of this sparse source union.  Its hull may be
arbitrarily larger than `F+I`.  Zero entropy controls entropy divided by
the hull length, whereas the selected blocks may have zero density in that
hull.  This is precisely why the graph origin does not turn (4.2) into an
entropy-rate contradiction.

---

## 5. Cartesian copies and rematching cannot amplify total information

Let `nu` be a finite proper-product law on `A_0 times...times A_(r-1)` and
put

```text
delta=TC(nu)=D(nu||tensor_i nu_i).                    (5.1)
```

Take `N` independent copies and group the `N` variables belonging to the
same role.  The resulting role law is `nu^(tensor N)` and has total
correlation `Ndelta`.

### Theorem 5.1 (rolewise data-processing budget)

For arbitrary Markov kernels

```text
K_i:A_i^N -> B_i,
K=tensor_(i<r)K_i,                                    (5.2)
```

let `zeta=K_*(nu^(tensor N))`.  Then every proper role marginal of `zeta`
is product and

```text
TC(zeta)<=Ndelta.                                     (5.3)
```

#### Proof

Proper role independence is preserved by independent rolewise kernels.
Moreover,

```text
TC(zeta)
 =D(K_*nu^(tensor N)||K_*tensor_i nu_i^(tensor N))
 <=D(nu^(tensor N)||tensor_i nu_i^(tensor N))
 =Ndelta,                                             (5.4)
```

by data processing and additivity of relative entropy.  QED.

This includes arbitrary deterministic rolewise statistics, random
permutations chosen independently in the roles, finite quantizations, and
forgetting copy labels.  A common random seed shared visibly between roles
is not a product kernel; it can inject dependence and must separately be
shown to preserve all proper role products.

There is also an exact cell-grid audit.  Write `X_(i,k)` for role `i` in
copy `k`.  For a cell

```text
a=(a_0,...,a_(r-1)) in [N]^r,                         (5.5)
```

the law of `(X_(0,a_0),...,X_(r-1,a_(r-1)))` is `nu` if all `a_i` are
equal and is product otherwise.  Indeed, in a nonconstant cell, each
source copy contributes only a proper subset of roles, and those subsets
are product independently across copies.  Hence

```text
sum_(a in [N]^r) TC(cell a)=Ndelta.                   (5.6)
```

Rolewise permutations replace the diagonal cells by the perfect matching

```text
{(pi_0(k),...,pi_(r-1)(k)):1<=k<=N};                 (5.7)
```

there are still exactly `N` nonproduct cells.  Counting all `N^r` cells,
or all permutations, only repeats the same matching edges with the same
vertex-cover multiplicity.  It does not create `N^r` independent secrets.

For an off-diagonal cluster, `lambda^(tensor N)` is a same-row cluster for
the Cartesian power `T^(times N)`.  This is a genuine standard mixing
automorphism, but it is not a new cluster of the original `T`; projection
onto one Cartesian coordinate retains the old failed row.  In either
system (5.3) shows that the entropy resource grows only linearly with the
number of copies.

---

## 6. Conditional-square arity lift: exact information accounting

Let a finite proper-product `r`-law be written across one anchor cut as

```text
lambda(da,dy)=p(da)kappa_a(dy),
Y=(X_i)_(i!=a).                                       (6.1)
```

Given `A`, sample `Y^0,Y^1` independently with law `kappa_A`, and delete
`A`.  R-425 proves that the resulting `2(r-1)` individual coordinates have
product law on every proper subset.

### Theorem 6.1 (conditional-square information loss)

If

```text
delta=TC(lambda)=I(A;Y),                              (6.2)
```

then the total correlation of the deleted square is

```text
delta_square
 =I(Y^0;Y^1)
 =I(A;Y)-I(A;Y^1|Y^0)
 =2I(A;Y)-I(A;Y^0,Y^1)
 <=delta.                                             (6.3)
```

#### Proof

Each arm is a product of its `r-1` individual coordinates.  Therefore the
total correlation of the two-arm law is exactly the mutual information
between the complete arms.  Conditional independence gives

```text
I(A,Y^0;Y^1)=I(A;Y^1),                               (6.4)
```

while the chain rule gives

```text
I(A,Y^0;Y^1)=I(Y^0;Y^1)+I(A;Y^1|Y^0).               (6.5)
```

This proves the first identity and the inequality.  Expanding
`I(A;Y^0,Y^1)` in the other order gives the second identity.  QED.

Conditional square commutes with independent Cartesian products.  Hence
for `N` copies the old and new defects are `Ndelta` and
`Ndelta_square`; no superlinear gain appears by combining Sections 5 and
6.

Iterating R-425 on finite laws yields

```text
r_(n+1)=2(r_n-1),
r_n=2^n(r_0-2)+2,
delta_(n+1)<=delta_n.                                 (6.6)
```

The number of complementary cuts grows exponentially, but every cut sees
the same single number `delta_n` by Proposition 1.1.  Summing those cut
informations counts the same latent syndrome repeatedly.

### 6.1 Hard and noisy parity

For signs, let

```text
nu_(r,theta)(x_0,...,x_(r-1))
 =2^(-r)(1+theta product_i x_i),       |theta|<=1.    (6.7)
```

Every proper marginal is uniform product.  Its total correlation is

```text
d(theta)
 =((1+theta)/2)log(1+theta)
  +((1-theta)/2)log(1-theta).                         (6.8)
```

The R-425 lift sends

```text
(r,theta) |->(2r-2,theta^2),                          (6.9)
```

so after `n` steps

```text
theta_n=theta^(2^n),
delta_n=d(theta^(2^n)).                               (6.10)
```

For `0<|theta|<1`,

```text
d(u)=u^2/2+O(u^4)        as u->0,                    (6.11)
```

and the information decays superexponentially.  For `|theta|=1`, the law
is hard parity, `delta_n=log 2` for every `n`.  The arity tends to infinity
while exactly one parity bit survives.  Taking
`N_n` Cartesian copies to compensate the soft decay requires
`N_n` of order `1/d(theta_n)` and increases the available coordinate
entropy by the same factor.  The ratio does not improve.

### 6.2 Finite observation does not commute with the lift

The genuine R-425 construction for a standard-space cluster disintegrates
over the complete anchor state `A`.  Let

```text
U=alpha(A),       V=beta(Y)                           (6.12)
```

be finite observations, and let `V^0,V^1` be the observations in the two
conditionally independent arms.  The observed old and new informations
are

```text
delta_obs=I(U;V),
delta_lift=I(V^0;V^1).                                (6.13)
```

Theorem 6.1 applied before observing gives

```text
delta_lift
 <=I(A;V)
 =I(U;V)+I(A;V|U).                                   (6.14)
```

There is no comparison between `delta_lift` and `delta_obs` alone.

There is, however, an exact Hilbert-space comparison which identifies the
hidden-anchor contribution.  Let

```text
Kf=E(f(V)|A),
P_Ug=E(g|U).                                            (6.14a)
```

For bounded centered functions `f,g` of `V`, the actual complete-anchor
square and the square formed only after coarsening the anchor to `U` have
covariances

```text
Cov_complete(f(V^0),g(V^1))=<Kf,Kg>,
Cov_coarse(f(V^0),g(V^1))=<P_UKf,P_UKg>.               (6.14b)
```

Consequently their Gram operators differ by

```text
K^*(I-P_U)K>=0.                                        (6.14c)
```

In particular the complete-anchor square has at least as much diagonal
`L2` response energy for every test `f`.  This positive operator statement
does not order the two mutual informations in general, but it proves
exactly where finite projection loses the sibling dependence.

For an exact proper-product example, take independent fair bits `U,S,R`,
put

```text
A=(U,S),       Y_1=R,       Y_2=R xor S.              (6.15)
```

Every pair among `A,Y_1,Y_2` is independent, while the full triple is
nonproduct.  Observe only `U` at the anchor and take
`V=(Y_1,Y_2)`.  Then

```text
I(U;V)=0,                                              (6.16)
```

but two arms sharing the complete anchor have equal parity `S`, so

```text
I(V^0;V^1)=log 2.                                     (6.17)
```

At the opposite extreme, if the complete anchor is observed in the noisy
parity law, (6.10) gives a strict decrease.  Thus projection before
conditional squaring can either hide the entire new defect or display the
usual contraction.

If `alpha_K(A)` is an increasing finite sequence generating the complete
anchor sigma-algebra, then for every **fixed** finite `V`, martingale
convergence gives

```text
I(A;V|alpha_K(A))->0       as K->infinity.            (6.18)
```

The licensed quantifiers are

```text
for every remote block V_L and epsilon>0,
there exists K=K(L,epsilon).                          (6.19)
```

They do not imply the same-window diagonal
`I(A;V_L|alpha_L(A))->0`.  Zero entropy supplies remote reconstruction but
no bound on the required window `K(L,epsilon)`.  Replacing (6.19) by a
uniform diagonal estimate is precisely an additional compatibility theorem.

### 6.3 The actual off-diagonal iterates

Let `lambda_n` be the genuine one-`T` R-425 iterates of a nonproduct
proper-product cluster.  Then

```text
r_n=2^n(r_0-2)+2,                                    (6.20)
lambda_n!=mu^(r_n),
(lambda_n)_J=mu^J for every proper J.                 (6.21)
```

Each `lambda_n` is invariant and has ordinary pairwise-separated
off-diagonal origin.  As in Section 1, its full cut mutual information is
infinite, not a finite quantity to which (6.6) can be applied:

```text
I_(lambda_n)(X_A;X_(A^c))
 =D(lambda_n||mu^(r_n))=infinity.                     (6.22)
```

For the finite generator and symmetric block `F_L`, define

```text
Delta_(n,L)
 =D((lambda_n)_(F_L)||mu_(F_L)^(tensor r_n)).         (6.23)
```

For every fixed `n`, generating-partition monotonicity and (6.22) give

```text
Delta_(n,L)->infinity.                                (6.24)
```

Every complementary cut again equals `Delta_(n,L)`, and a singleton cut
gives

```text
0<=Delta_(n,L)<=E_L=o(L).                             (6.25)
```

Consequently one may choose `L_n` so large that
`Delta_(n,L_n)` exceeds any prescribed finite threshold, but the chosen
`L_n` has no controlled relation to `n`, the physical gaps witnessing
`lambda_n`, or the entropy profile `E_L`.  This is the exact limit table:

```text
n fixed, L->infinity:       Delta_(n,L)->infinity;
finite projected channel fixed, n->infinity:
                             soft modes may decay to zero;
same-window diagonal n,L->infinity:
                             no uniform estimate.     (6.26)
```

Thus R-425 preserves one-`T` provenance and creates arbitrarily high arity,
but the entropy defect remains an unbounded zero-rate boundary quantity.

---

## 7. Exact secret-sharing stress tests

### 7.1 Stationary mixing iid noisy parity

At each `t in Z`, independently sample the sign law (6.7), and let the
diagonal shift move all role sequences.  Then every proper family of
complete role processes is iid product, the full joining system is
Bernoulli and hence mixing of all orders, and

```text
E_L=L log 2,
Delta_L=L d(theta).                                   (7.1)
```

Conditional square acts independently at every time and gives
`Ld(theta^2)`.  This model shows that stationarity, mixing of the joining
system, proper role-process products, Shannon inequalities, and the exact
conditional-square identities are all compatible with positive top
information rate.  Its role processes have positive entropy, and no claim
is made that this joining is an off-diagonal cluster of one role shift.

### 7.2 Zero-entropy additive rotation

Let `s=r-1`, choose a prime `q>s`, and choose nonzero
`c_1,...,c_s in F_q` with `sum_i c_i=1`.  Let

```text
X_1,...,X_s iid uniform on F_q,
N independent with law kappa,
X_0=sum_(i=1)^s c_iX_i+N.                             (7.2)
```

Act on every role by the rotation `x |->x+1`.  The coefficient identity
makes (7.2) invariant.  Omitting any input leaves a uniform mask, so every
proper role marginal is product.  Every nonempty temporal block of one
role is determined by one phase, and

```text
E_L=log q,
Delta_L=log q-H(kappa)                                (7.3)
```

for every `L`.  If `kappa` is a point mass, one hard `q`-ary secret is
repeated at all times and (2.12) is an equality.  If `kappa` has full
support and is nonuniform, the defect is soft and no nontrivial
deterministic common factor need be present.  The system has zero entropy
but is not mixing, and finite rotations cannot produce separated
off-diagonal product marginals.  It audits the zero-rate information
ledger, not the target dynamical origin.

### 7.3 General finite-group process ledger

The preceding examples are instances of one exact construction.  Let
`G` be a finite-group-valued stationary process whose path law `m` is Haar
measure on a closed shift-invariant subgroup, let
`X_1,...,X_s` be independent Haar paths, let `N` be an independent
stationary noise path supported on that subgroup with law `kappa`, and put

```text
X_0=c_1X_1+...+c_sX_s+N                              (7.4)
```

in an additive notation for a compatible abelian model.  Whenever a
missing Haar input masks the output, every proper role-process marginal is
product.  For every finite time set `F`,

```text
Delta(F)=H(m_F)-H(kappa_F).                           (7.5)
```

Thus one stationary noise process can absorb all repeated top constraints;
its temporal redundancy is exactly the correction in Theorem 2.1.  The
existence of an appropriate mixing zero-entropy group process, and still
more its occurrence as an off-diagonal limit of one fixed automorphism, is
not assumed here.  Formula (7.5) is a stress for the information inference,
not a construction of a Rokhlin counterexample.

### 7.4 Why hard parity defeats cut counting

For `r` fair signs conditioned by

```text
product_(i<r)X_i=1,                                   (7.6)
```

the joint entropy is `(r-1)log 2`.  Nevertheless, for every nonempty
proper `A subset [r]`,

```text
I(X_A;X_(A^c))=log 2.                                 (7.7)
```

There are `2^(r-1)-1` unordered complementary cuts, but (7.7) is one
parity syndrome viewed from different coalitions.  R-425 replaces it by
one parity syndrome on `2r-2` leaves.  Shearer weights charge every share
with the same exponential cut multiplicity, so summing (7.7) yields no
share-size contradiction.

---

## 8. Off-diagonal-origin and quantifier audit

1. **What preserves one `T`.**  The original cluster (1.2) and every
   R-425 iterate in (6.20) are ordinary weak limits of unweighted graph
   joinings along genuinely pairwise-separated integer times of the same
   automorphism `T`.  Common translations and negative times are handled
   by invariance and invertibility.

2. **What moves to another system.**  Cartesian amplification produces a
   cluster of `T^(times N)`, not of the original `T`.  The Cartesian power
   is still mixing, but it retains the old failure through coordinate
   projection and its information budget is exactly linear.

3. **What is only an audit model.**  The iid and rotation parity joinings
   are invariant proper-product joinings.  They are not asserted to be
   off-diagonal clusters of a single mixing automorphism.  They may refute
   an entropy or submodularity lemma which uses only their stated
   properties; they do not refute a lemma exploiting additional graph
   identities peculiar to (1.2).

4. **Fixed tests before limits.**  Cluster convergence applies to a fixed
   finite block and a fixed finite family of translates.  Growing either
   object with the row index requires a diagonal freezing argument.  No
   mixing rate bounds how sparse that diagonal becomes.

5. **Ordinary versus averaged convergence.**  The sparse choice in Theorem
   3.1 is an ordinary recursively constructed sequence, but it yields no
   density statement.  No Cesaro, density-one, IP, or Ramsey convergence is
   substituted for the target ordinary limit.

6. **No pairwise-to-joint inference.**  Small pair mutual informations do
   not control `R_M`; the exact growing-past chain rule (3.7) is used
   throughout.  Replacing it by a sum of pairwise terms would assume the
   missing higher-order independence.

7. **No finite-projection functoriality.**  The conditional square of a
   projected law is not the projection of the complete-state conditional
   square.  The missing term is exactly `I(A;V|U)` in (6.14), and example
   (6.15)--(6.17) shows that it can carry the whole defect.

8. **No entropy-density conclusion from arity.**  For every fixed R-425
   depth the block information diverges, but (6.25) bounds it by the
   zero-rate entropy of a single role.  The arity and the observation scale
   have no controlled relation.

## 9. Classification and reopen criterion

- **Mechanism tested.**  Replicate a finite top-order secret across many
  translated configurations, Cartesian copies, complementary cuts, and
  conditional-square descendants, then use stationarity and entropy
  submodularity to force linear information density.

- **Strongest proved lemmas.**  The exact temporal budget (2.4)--(2.12),
  sparse amplification (3.4)--(3.6), fixed-density collapse (3.9)--(3.11),
  Cartesian data-processing bound (5.3), conditional-square loss (6.3),
  and the genuine-cluster zero-rate divergence (6.24)--(6.25).

- **Exact unresolved step for the entropy contradiction.**  Prove from
  one-`T` off-diagonal origin

  ```text
  R_M<=M(delta-epsilon)
  ```

  on a positive-density translate family with fixed `epsilon>0`.  A
  separate compatibility needed before conditional-square information can
  even be inserted into that ledger is a same-window bound

  ```text
  I(A;V_L|U_L)=o(Delta_L)
  ```

  uniform along the physical row/lift hierarchy.  No such estimate follows
  from qualitative mixing, zero entropy, Shannon submodularity, or the
  current R-425 identities.

- **Strength of the gaps.**  A universal positive-density
  conditional-innovation estimate of the displayed form would directly
  contradict the Pinsker-localized least-order defect and is therefore
  conjecture-strength in this setting.  The same-window conditional-square
  estimate is only a necessary compatibility for the combined lift route;
  by itself it would not prove multiple mixing.  Neither estimate is a
  consequence of the entropy inequalities proved here.

- **Status.**  Completed entropy/secret-sharing audit.  The route gives a
  sharp sparse amplification theorem and exact no-superlinear results, but
  no unrestricted order descent and no proof of multiple mixing.
