# R-102: random restrictions, influences, and the full-reveal barrier

## 0. Verdict

Random restrictions and discrete derivatives expose a least-order defect,
but they do not lower its orbit arity.

After one fixed finite-alphabet coding, a least failed order `r` gives a law
`lambda` with product proper marginals.  Relative to the product of its
one-role marginals it has the exact density

```text
dlambda/dpi=1+K,
K in tensor_(i=1)^r L^2_0(pi_i).                       (0.1)
```

Thus `K` has only the full Hoeffding component.  Every fixed proper-role
coefficient is zero.  The exact restriction, derivative, influence, and
noise formulas are

```text
E_i K=0,                    (I-E_i)K=K,
Inf_i(K)=||K||_2^2,
N_theta^(tensor r)K=theta^r K,                         (0.2)

Law(X_L|X_F=a_F) has density 1+K(a_F,.),
E_(a_F)K(a_F,.)=0,
E_(a_F)||K(a_F,.)||_2^2=||K||_2^2.                    (0.3)
```

Formula (0.3) is the tempting order reduction: fixing one role leaves a
nonzero lower-arity slice.  It is only a conditional law.  Multiplying it
by the conditioning probability restores the omitted role, and averaging
over the frozen symbols cancels the slice exactly.  In the binary case the
discrete derivative is literally a signed difference of the two
conditional laws.  It is not a marginal or an unweighted off-diagonal
joining.

There is a stronger adaptive statement.  Let a randomized decision tree
reveal role symbols under the product reference law.  On every leaf which
does not reveal all `r` roles,

```text
E[K|transcript]=0.                                      (0.4)
```

On a full-reveal leaf it equals `K`.  Hence every nonzero detector of the
defect pays a full-row selector.  If `|K|<=M` and a normalized transcript
function has correlation at least `c` with `K`, the probability of a
full-reveal leaf is at least `c^2/M^2`.  No revealment theorem can turn this
into a coefficient on fewer orbit clusters.

Independent Bernoulli masks can be added honestly.  On the fixed mixing
product extension `T^(times k) times Bernoulli`, coordinatewise resampling
retains the defect only when every role keeps the same defective copy.  A
Bernoulli keep probability `p` gives exactly `p^r` times the original
coefficient.  If `r` roles independently choose among `k` copies, the exact
collision factor is `k^(1-r)`.  A common selector avoids this loss only if
the separated role sites see the same tag.  A time-invariant tag is a
nonmixing factor; a Bernoulli tag gives independent labels; a slowly varying
tag uses a growing, hence moving, observable.

KKL sees that top parity has large influences, not a lower-degree Fourier
coefficient.  OSSS charges all surviving signal to full-reveal leaves.
Friedgut gives at best an `r`-role junta: every function of a proper role set
is exactly orthogonal to `K`.  On networks with a growing number `M` of
sites, the generic KKL/OSSS guarantee can be only of order `log M/M` or
`1/M`, and both the chosen site and the derivative witness move with the
network.

Parity, noisy parity, exact quasigroup/MDS fibers, and stationary translated
noisy-recurrence networks attain these formulas.  None yields a fixed
nonzero coefficient on fewer than `r` clusters along the original arbitrary
separated tuple.  Such a conclusion would be the desired order reduction,
not a consequence of influence or hypercontractivity.

## 1. Exact finite-alphabet and pure top-Hoeffding reduction

Let `T` be mixing and suppose that `r>=3` is the least order at which mixing
fails.  Refine the finitely many witness functions to fixed finite
partitions.  After a common time translation, a finite permutation
subsequence, and a further subsequence, there are finite alphabets `A_i`,
fixed one-site observables `X_i`, and pairwise-separated signed times
`n_i(m)` such that the laws

```text
lambda_m=Law(X_1 o T^(n_1(m)),...,X_r o T^(n_r(m)))
```

converge to a nonproduct law `lambda`.  Every proper marginal of `lambda`
is

```text
lambda_S=tensor_(i in S)pi_i,                          (1.1)
```

where `pi_i` is the one-role law.  Delete null alphabet symbols so every
`pi_i` has full support, and put

```text
pi=tensor_i pi_i,
K=dlambda/dpi-1.                                       (1.2)
```

### Lemma 1.1 (pure top density)

One has

```text
E_pi[K|X_S]=0              for every proper S subset [r],
K in tensor_i H_i,         H_i=L^2_0(A_i,pi_i),
1+K>=0.                                                   (1.3)
```

Conversely, every `K` satisfying (1.3) defines a law with all proper
marginals product.  Moreover, for centered role functions `f_i`,

```text
E_lambda product_i f_i
 =<K,tensor_i f_i>_(L^2(pi)).                           (1.4)
```

**Proof.**  The density of a marginal on `S` is
`1+E_pi[K|X_S]`.  Equation (1.1) therefore gives the first assertion.
The product-space Hoeffding decomposition is the orthogonal sum over role
sets; vanishing of every proper conditional expectation leaves only the
full role set.  The converse follows by integrating over any omitted role,
and (1.4) follows by expanding the density.  QED.

Choose orthonormal bases `1,phi_(i,a)` in each `L^2(pi_i)`.  Then

```text
K=sum_(a_1,...,a_r) Khat(a_1,...,a_r)
       product_i phi_(i,a_i)(X_i),                     (1.5)
```

where every displayed basis index is nonconstant.  Since `K!=0`, some
fixed top coefficient is nonzero.  This recovers fixed finite-alphabet
witnesses; it does not produce a coefficient supported on a proper set of
roles.

All finite-stage lower Hoeffding components tend to zero.  Ordinary
least-order mixing supplies this convergence for each fixed proper tuple,
not a rate uniform over growing restrictions, networks, or decision-tree
outputs.

## 2. Exact random restrictions

Let `F` be a nonempty set of frozen roles, `L=[r]\F`, and let
`a_F` lie in the support of `pi_F`.  Define

```text
K_(a_F)(x_L)=K(a_F,x_L).                               (2.1)
```

### Lemma 2.1 (slice ledger)

The conditional law of the live roles is

```text
d lambda_(L|a_F)/d pi_L=1+K_(a_F).                    (2.2)
```

For every proper `J subset L`,

```text
E[K_(a_F)|X_J]=0,                                     (2.3)
```

and

```text
E_(a_F)K_(a_F)(x_L)=0,
E_(a_F)||K_(a_F)||_(L^2(pi_L))^2=||K||_2^2.           (2.4)
```

**Proof.**  The frozen marginal is `pi_F`, so evaluating the joint density
at `a_F` gives (2.2).  Integrating a live coordinate in `K` gives zero
pointwise in all the others, proving (2.3).  Integrating all frozen
coordinates gives the first identity in (2.4); Fubini gives the second.
QED.

Thus some restriction has a large lower-arity norm.  The price is exact:
for a bounded live test `G`,

```text
E_lambda[1_(X_F=a_F)G(X_L)]
 =pi_F(a_F) E_(pi_L)[(1+K_(a_F))G].                   (2.5)
```

The left side still uses every frozen orbit role through its indicator.
The unconditioned live marginal is product:

```text
sum_(a_F)pi_F(a_F)lambda_(L|a_F)=pi_L.                (2.6)
```

Randomly drawing the frozen symbols from `pi_F` therefore cancels the
defect.  Selecting a favorable value is conditioning/reweighting, not a new
unweighted lower-order joining.

For centered witnesses define the restricted coefficient

```text
c(a_F)=int K(a_F,x_L) product_(i in L)f_i(x_i)dpi_L.  (2.7)
```

Then `E c(a_F)=0`, while the original top coefficient is

```text
int c(a_F) product_(i in F)f_i(a_i)dpi_F(a_F).        (2.8)
```

Aligning the signs of favorable slices inserts the frozen-role contrast in
(2.8), which restores all `r` roles.

### Bernoulli parity audit

For fair signs, (1.3) is one-dimensional:

```text
K(x)=rho product_(i=1)^r x_i.                         (2.9)
```

Fixing `F` gives

```text
K_(a_F)(x_L)=rho (product_(i in F)a_i)
                  product_(j in L)x_j.                (2.10)
```

The magnitude is unchanged and the sign is exactly the parity of the
frozen roles.  Averaging that sign gives zero.  Multiplying by it recreates
the original `r`-role parity.  This is the sharp model of the restriction
loss.

## 3. Derivatives and influences do not lower orbit arity

Let `E_i` denote averaging in product coordinate `i` and let

```text
D_i=I-E_i.                                             (3.1)
```

From (1.3), for every `i` and every nonempty role set `S`,

```text
E_iK=0,                 D_iK=K,
product_(i in S)D_iK=K.                                (3.2)
```

The Efron--Stein role influence is therefore

```text
Inf_i(K):=||D_iK||_2^2=||K||_2^2,
sum_i Inf_i(K)=r||K||_2^2.                            (3.3)
```

If `X_i'` is an independent resample,

```text
E|K(X)-K(X_(i->X_i'))|^2=2||K||_2^2.                 (3.4)
```

Every role is maximally necessary in this ANOVA sense.  A theorem which
finds an influential role has not removed it.

For a centered contrast `g_i`, contraction gives a genuine lower-order
function

```text
C_(i,g)K(x_(-i))=int K(x_i,x_(-i))g_i(x_i)dpi_i.      (3.5)
```

But it is a signed conditional contrast.  For every test `G` on the other
roles,

```text
<C_(i,g)K,G>_(pi_(-i))
 =E_lambda[g_i(X_i)G(X_(-i))]                          (3.6)
```

after subtracting the product term.  The allegedly removed coordinate
appears on the right as the fixed contrast `g_i` at its orbit site.

In the binary parity case, with the convention

```text
partial_i K(x_(-i))=(K(1,x_(-i))-K(-1,x_(-i)))/2,
```

one gets

```text
partial_iK=rho product_(j!=i)x_j.                     (3.7)
```

This is also

```text
(1/2)[d lambda_(-i|X_i=1)/dpi_(-i)
     -d lambda_(-i|X_i=-1)/dpi_(-i)].                 (3.8)
```

It is a signed difference of conditional probabilities, not the density of
the proper marginal, which is exactly one.

## 4. Honest noise and tag extensions

Let `B` be the two-sided Bernoulli shift.  For each fixed `k`, put

```text
S=T^(times k) times B.                                (4.1)
```

### Lemma 4.1 (verified mixing product)

If `T` is mixing, then `S` is mixing.  If `T` is mixing of order `s`, then
so is `S`.

**Proof.**  For rectangles, every two-point or `s`-point correlation is the
product of the corresponding correlations in the finitely many `T` factors
and in the Bernoulli factor.  Each factor converges to the product of its
marginals.  Finite linear combinations and uniform `L^1` approximation
give the general statement.  QED.

This is the only tag extension used below.  The number `k` is fixed before
the off-diagonal limit.  Taking `k=k_m` changes the system and the
observables.

On a product space let

```text
N_(theta,i)=theta I+(1-theta)E_i,       0<=theta<=1.  (4.2)
```

This is the channel which retains role `i` with probability `theta` and
otherwise resamples it independently.  Equations (1.3) give the exact noise
formula

```text
(tensor_i N_(theta,i))K=theta^rK,                     (4.3)
||tensor_i N_(theta,i)K||_2=theta^r||K||_2,
<K,tensor_iN_(theta,i)K>=theta^r||K||_2^2.            (4.4)
```

Equivalently, the noised joint density is `1+theta^rK`.  In the random-mask
representation, every mask except the all-retained mask contains a resampled
coordinate and kills the top component.  The surviving mask has probability
`theta^r`.

This formula is realized dynamically on (4.1).  Let every role use the
distinguished `T` copy when its Bernoulli tag is one and a private independent
`T` copy otherwise.  For centered witnesses, every term with a private copy
has a singleton centered factor of mean zero.  The all-distinguished term is
the original correlation and has tag probability `theta^r`.  The observable
is fixed, and Bernoulli coordinates at distinct signed times are exactly
independent.

Keeping the mask in the output merely records that all roles were retained;
conditioning on that event undoes the factor `theta^r` but retains the
full-row selector.  It does not give a lower-role off-diagonal law.

## 5. The full-reveal decision-tree theorem

Let `X~pi` and allow a randomized adaptive decision tree to query role
coordinates.  Its random coins are independent of `X`.  Let `Tcal` be the
complete transcript sigma-algebra and let `F_full` be the event that all
`r` roles were queried.

### Theorem 5.1 (pure synergy is invisible before full reveal)

For every pure top kernel `K`,

```text
E_pi[K|Tcal]=1_(F_full)K.                              (5.1)
```

Consequently

```text
||E[K|Tcal]||_2^2=E[K^2 1_(F_full)].                  (5.2)
```

If `Z` is transcript-measurable with `||Z||_2<=1`, then

```text
|E[KZ]|<=sqrt(E[K^2 1_(F_full)]).                     (5.3)
```

If `|K|<=M` and `|E[KZ]|>=c`, then

```text
P(F_full)>=c^2/M^2.                                   (5.4)
```

If `delta_i` is the probability role `i` is revealed, then

```text
sum_i delta_i=E(number of distinct queried roles)
             >=r P(F_full).                           (5.5)
```

**Proof.**  Fix the random coins.  A leaf which queried the role set `S`
is a cylinder event measurable in `X_S`.  If `S` is proper, (1.3) says the
conditional expectation of `K` on that entire coordinate sigma-algebra is
zero, hence it is zero on the leaf.  A full leaf determines `X`, so its
conditional expectation is `K(X)`.  Averaging over the coins proves (5.1).
The remaining assertions are conditional-expectation orthogonality,
Cauchy--Schwarz, the bound by `M`, and counting queries on full leaves.  QED.

The theorem also has a hypothesis-testing interpretation.  Until a tree
reads every role, its transcript has exactly the same law under `lambda`
and under `pi`.  Every proper-coordinate cylinder has zero integral against
`K`.  Adaptive selection does not bypass proper-marginal independence.

For noisy parity, `|K|=|rho|` is constant and the captured score energy is
exactly

```text
rho^2 P(F_full).                                       (5.6)
```

For exact parity or an exact MDS relation, a tree testing whether the tuple
lies on the relation must inspect the entire tuple; every proper transcript
is uniform under both the fiber law and product law.

## 6. KKL, OSSS, Friedgut, and hypercontractivity

### 6.1 KKL

For binary noisy parity,

```text
K=rho chi_[r],       Inf_i(K)=rho^2 for every i.       (6.1)
```

After normalization, parity has influence one in every coordinate.  KKL is
satisfied with room to spare.  Its conclusion is a large derivative such
as (3.7), not a nonzero unconditioned coefficient on `r-1` roles.

If KKL is applied to a Boolean threshold or selector `Phi(K)`, only the full
Hoeffding projection of that selector can correlate with `K`:

```text
<K,Phi>=<K,P_[r]Phi>.                                  (6.2)
```

All lower Fourier levels are irrelevant to the defect.  In a network with
`M` primitive sites, the generic KKL scale `log M/M` tends to zero, the
chosen site may change with the stage, and its derivative is a function of
the other `M-1` moving sites.  This supplies neither a fixed positive
coefficient nor a fixed witness.

### 6.2 OSSS

For a Boolean product-input function, OSSS states schematically

```text
Var(Phi)<=sum_i delta_i Inf_i(Phi).                    (6.3)
```

Applied to a top parity detector, an exact algorithm reveals all roles and
`delta_i=1`.  Applied to an approximate detector, Theorem 5.1 identifies
the part of (6.3) which can see `K`: it is supported on full-reveal leaves.
The inequality does not delete a queried coordinate.

On a growing translated-row algorithm with expected query cost `Q_m`, the
pigeonhole consequence of (6.3) is at best a derivative/influence of order
`Var(Phi)/Q_m`.  If `Q_m->infinity`, this tends to zero.  The associated
tree and derivative are chosen after the stage-`m` geometry is known, so
ordinary mixing cannot test them as fixed observables.

### 6.3 Friedgut juntas

Let `J` be any function measurable with respect to a proper role subset.
Then

```text
<K,J>=0.                                               (6.4)
```

If a detector `Phi` satisfies `|<K,Phi>|=c`, every proper-role junta obeys

```text
||Phi-J||_2>=c/||K||_2.                                (6.5)
```

Thus a junta approximation accurate enough to retain a fixed part of the
defect must use all `r` roles.  Friedgut's general bound for parity, whose
total influence is `r`, does not force a junta smaller than the original
`r` variables and gives no order reduction.  For many-row functions the
total influence and the permitted junta size grow with the network.

For fair parity, the best arbitrary real function of any proper role set is
zero in `L^2`; the approximation error is one after normalization.

### 6.4 Hypercontractivity

Every product noise semigroup diagonalizes the Hoeffding levels.  The top
kernel is an eigenfunction with eigenvalue `theta^r`, as in (4.3).
Bonami--Beckner or finite-space log-Sobolev inequalities can bound its
higher norms or the tail probability of restriction slices, but they do not
move energy to a lower Hoeffding support.

For a fixed live set `L`, (2.4) says the mean squared norm of the restricted
slice is exactly `||K||_2^2`.  Hypercontractivity may prove that a large
slice is not too rare.  Choosing that slice still conditions on the frozen
symbols; averaging the slices gives zero.  The loss is provenance and
selector weight, not a missing moment bound.

## 7. Many copies and the exact selector-collision formula

Take `k` iid copies of the one-cell law.  This is realized off-diagonally in
the fixed product system `T^(times k)` for every fixed `k`.  Let
`X_i^(j)` be role `i` in copy `j`, let centered fixed witnesses satisfy

```text
delta=E_lambda product_i f_i(X_i),                     (7.1)
```

and let role `i` choose an independent label `J_i` with probabilities
`q_(i,j)`.

### Lemma 7.1 (independent selector collision)

One has

```text
E product_i f_i(X_i^(J_i))
 =delta sum_(j=1)^k product_(i=1)^r q_(i,j).           (7.2)
```

For iid uniform labels this is

```text
delta k^(1-r).                                         (7.3)
```

**Proof.**  Condition on the label tuple.  If all labels equal `j`, the
selected variables form one full copy and contribute `delta`.  Otherwise,
in each used copy only a proper nonempty role set appears.  Its centered
moment is zero by the proper-product marginal, and independence between
copies factors the whole term to zero.  Average over labels.  QED.

This is the many-copy form of (4.3).  Local functions of all copies do not
evade it by a hidden low-degree term: the complete Hoeffding identity of
R-095 says that a term survives only when every role uses the same nonempty
sample subset.

A common label `J_1=...=J_r` would remove the collision factor.  A fixed
Bernoulli tag observable at the separated role times gives independent
labels, not a common one.  A tag fixed by the transformation is an invariant
nontrivial factor and the extension is not ergodic or mixing.  A block tag
whose correlation length grows beyond the tuple gaps changes with `m` and
is a moving observable.  These are the exact selector alternatives.

## 8. Translated-row networks

The same calculation applies to the hybrid row arrays obtained by thinning
many bad shapes.  In the ideal limiting selector law, for row labels
`j_1,...,j_r`,

```text
E product_i f_i(W_(i,j_i))
 =delta,       j_1=...=j_r,
 =0,           otherwise.                             (8.1)
```

Independent uniform labels among `N` rows therefore leave
`N^(1-r)delta`.  A common label retains `delta` but requires a common
long-range selector.  At finite graph stages, choosing label `j` for role
`i` chooses a different orbit time.  Encoding that choice in a decoder
after seeing the row geometry makes the time tuple or observable depend on
the stage.

An adaptive algorithm can search for a favorable row.  Theorem 5.1 says it
must inspect all roles of every row from which it extracts top-order signal.
The resulting selector is a function of complete moving rows.  It is not a
fixed function on fewer than `r` orbit clusters, even if its revealment per
primitive site is small.

### A stationary one-dimensional test

Let `d=r-1`, let `N_n` be iid signs of mean `rho`, `0<|rho|<1`, and define
the finite-state recurrence

```text
X_(n+d)=N_n product_(j=0)^(d-1)X_(n+j).               (8.2)
```

The uniform law on the `2^d` states is stationary, irreducible and
aperiodic, hence mixing.  Every translated length-`r` row has density

```text
1+rho product_(j=0)^d x_j                              (8.3)
```

relative to its uniform product marginal.  Every proper subrow is exactly
product.  Restriction and derivative formulas (2.10), (3.7) are nonzero,
yet every unweighted proper-row coefficient is zero.

Multiplying adjacent checks gives only a noisy endpoint:

```text
X_n X_(n+d+1)=N_nN_(n+1),                             (8.4)
```

whose correlation is `rho^2`.  The model is mixing of all orders; it is not
a bad separated-tuple counterexample.  It is a common stationary translated
network showing that local influences and exact derivatives can coexist
with complete vanishing of all proper-row coefficients.

For a sparse finite shape with solvable endpoints the same construction is
a finite-state noisy recurrence.  Exact noise-free translated constraints
would instead be periodic and nonmixing.  Noise makes every local
restriction informative while preventing a deterministic lower-order
consequence.

## 9. Quasigroup and MDS stress test

Let `A` have `q` symbols and let `R subset A^r` be the graph of an
`(r-1)`-ary quasigroup.  The uniform fiber law has density

```text
dlambda/dpi=1+K=q 1_R,
K=q1_R-1.                                               (9.1)
```

relative to uniform product.  It has all proper marginals product and

```text
||K||_2^2=q-1,
Inf_i(K)=q-1                 for every i.              (9.2)
```

Fixing any role gives a lower-arity Latin slice with the same squared top
norm `q-1`.  Averaging the `q` slices gives product law.  The identity of the
slice, and in a nonassociative quasigroup even its induced operation, depends
on the frozen symbol.

A decision tree distinguishing the quasigroup fiber from product sees
identical uniform transcripts until it has read every role.  Thus exact
determinism does not evade Theorem 5.1.  It merely makes the full-reveal
test decisive.  Abelian characters can diagonalize special group fibers;
generic quasigroups have no character derivative, and replacing their
Latin divisions by Fourier addition would add structure.

Applying independent product noise gives `1+theta^rK`, a full-support soft
law for `theta<1`.  Hypercontractivity sees the factor `theta^r`, not a
lower-arity MDS relation.

## 10. The fixed-witness and arbitrary-time audit

The preceding formulas separate three quantifier regimes.

1. **One fixed restriction.**  The frozen value and the lower-arity slice
   can be fixed because the alphabet is finite.  Its dynamical realization
   is nevertheless the weighted correlation (2.5), which retains every
   frozen orbit site.  The issue is not witness compactness.
2. **One fixed number of copies or rows.**  The product extension is mixing,
   all tag observables are fixed, and (7.2) is exact.  The signal is diluted
   by selector collision unless a nonmixing common tag is inserted.
3. **Growing networks.**  A KKL coordinate, decision tree, restriction
   value, junta, common block tag, or row label may depend on the network and
   on the stage-`m` orbit geometry.  Its guaranteed coefficient can tend to
   zero, while its decoder dimension and internal span grow.  Ordinary
   mixing cannot test that moving family as one fixed observable.

Starting from arbitrary signed times causes no change.  Subtract one common
time and pass to one of finitely many role orders; all absolute gaps remain
divergent.  Bernoulli coordinates at distinct positive or negative times
are independent.  The finite product extension uses the identical signed
tuple.  Every statement is uniform in the fixed order `r`, but none is
uniform in a growing number of copies, queried sites, or restriction cells.

## 11. Strongest surviving lemma and gap strength

The rigorous chain is

```text
least failed order
 -> fixed finite pure top kernel K
 -> exact slice/derivative/influence/noise formulas
 -> zero posterior on every proper-role decision-tree leaf
 -> collision attenuation for independent mixing tags and copies.        (11.1)
```

This rules out the proposed generic order-reduction mechanisms:

* random restriction yields a conditional weighted lower law;
* discrete differentiation yields a signed conditional contrast;
* KKL finds a necessary role, not a removable one;
* OSSS charges a full-row revealment selector;
* Friedgut cannot approximate a signal-bearing detector by a proper-role
  junta below the explicit error (6.5);
* hypercontractivity attenuates the top eigenlevel by `theta^r`;
* independent tags or copies pay the exact collision factor (7.2);
* common tags either destroy mixing or move with the tuple scale.

A positive conclusion would have to turn one of the conditioned/signed
objects above into an **unweighted** off-diagonal coefficient of fixed
functions on a fixed proper subset of the original arbitrary separated
tuple.  Such a coefficient is zero by the least-order hypothesis.  Producing
it from the common one-generator origin would therefore prove the desired
order reduction directly and is theorem-strength.

The parity, noisy-parity, quasigroup, MDS, iid-copy, hybrid-row, and noisy
recurrence examples satisfy the exact analytic ledgers while retaining the
full-role selector.  They are tests of the restriction/influence inference,
not bad off-diagonal limits of a fixed mixing transformation.  Reopen this
route only with an origin-sensitive theorem that deconditions a full-reveal
leaf with a uniform positive coefficient and keeps both the witness and its
orbit geometry fixed.
