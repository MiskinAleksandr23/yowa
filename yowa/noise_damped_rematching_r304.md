# R-304 — Noise-damped role rematching and the low replica-degree obstruction

## 0. Outcome

Let `r=s+1>=3` be a least failed order, and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y=(y_1,...,y_s),
```

be a nonproduct off-diagonal cluster whose proper marginals are product.
Conditional replication gives complete arms `Y^1,Y^2,...` which are iid
with law `kappa_X` given the root `X`.  This note adds one fixed strictly
positive full-rank finite-alphabet channel to every cell and studies the
effect of independently permuting the arm labels in the different roles.

There are five exact conclusions.

1. A matched empirical row statistic is a **replica-degree-one** bounded
   symmetric statistic of the complete-row histogram.  Full rank supplies
   output scores for which this statistic converges in `L2` to every
   nonzero top response `q(X)`.
2. After independent role permutations, the same statistic has conditional
   mean equal to the common-label density times `q`.  Its conditional
   variance is `O(1/N)`.  Averaging the permutations makes its second moment
   tend to zero.  Hence the matched and independently rematched complete-row
   histogram laws stay a fixed positive distance apart in total variation,
   even without retaining the root coordinate.
3. The separate role histograms are exactly unchanged, pointwise, by every
   rolewise permutation.  The complete-row histogram is not.  Averaging the
   matched decoder over the rolewise symmetric group gives exactly the
   product of the `s` separate empirical role means, which tends to zero.
   Thus the decoder is supported by the matching and is not a function of
   the invariant role histograms.
4. A finite-channel singular-value expansion does attenuate replica degree
   `d` by at most `rho^d`, uniformly in the number of arms.  This does not
   affect the matched decoder because it already lies in replica degree
   one.  In the soft-parity model the calculation is completely explicit:
   a transitive rematching moves the signal to degree `N`, and fixed noise
   kills that carrier exponentially, while the matched degree-one
   coefficient remains nonzero.  Hidden independent random permutations
   admit an exact chi-square bound obtained by summing all Fourier degrees.
5. A triangular attenuation `alpha_N->0` has a sharp scale.  Matched recovery
   requires

   ```text
   N alpha_N^(2s) -> infinity.
   ```

   In precisely that regime a bounded statistic still separates matched
   and rematched arms.  If `N alpha_N^(2s)->0`, the matched parity experiment
   itself converges to complete noise and cannot recover the response.  Zero
   Kolmogorov--Sinai entropy supplies no missing dimension bound: every
   nontrivial finite partition of a mixing transformation has maximal
   entropy along a suitably chosen sparse sequence.

Consequently fixed or triangular noise does not make the matched complete-
row histogram asymptotically invariant under independent role rematching.
The only exact invariants are the separate role histograms and full-orbit
products.  The former lose the matching; the latter have high replica
degree.  Order-`s` mixing and the literal finite graph identities used to
construct the replicas do not compare these two sectors.

All probability spaces below are standard.  The finite-alphabet statements
are literal finite-dimensional identities.  Every use of qualitative
mixing is made with a fixed number of arms and fixed observables before the
arm number is allowed to grow.

---

## 1. Proper-product replicas and a full-rank observation channel

Let `E_i` be finite alphabets with probability laws `nu_i`.  Given `X=x`,
let

```text
Y^a=(Y_1^a,...,Y_s^a),       a=1,2,...,              (1.1)
```

be iid with common law `kappa_x` on `E=prod_i E_i`.  The least-failed-order
replica theorem gives

```text
(pi_I)_*kappa_x=prod_(i in I)nu_i
                    for every proper I subsetneq [s],              (1.2)
integral kappa_x dmu(x)=prod_(i=1)^s nu_i.                          (1.3)
```

The second identity holds because the complete remote row, after deleting
the root, is a proper marginal of the original `(s+1)`-fold cluster.

Choose bounded centered real functions `f_i` such that

```text
int f_i dnu_i=0,
q(x)=int product_(i=1)^s f_i(y_i) dkappa_x(y),
||q||_2>0.                                                        (1.4)
```

Such a finite-valued witness is obtained by approximating a bounded tensor
witness on the standard role spaces and recentering.  Equation (1.3) gives

```text
int q dmu=0,                                                       (1.5)
```

so a nonzero response is nonconstant.

For each role let `K_i(a|y)` be a strictly positive finite observation
channel from `E_i` to a finite alphabet `A_i`.  We use the convention that
full rank means

```text
rank(K_i)=|E_i|,                                                   (1.6)
```

where `K_i` is viewed as the matrix whose rows are indexed by inputs.
Thus the map

```text
K_i^*h(y)=sum_(a in A_i)K_i(a|y)h(a)                               (1.7)
```

is onto the functions on `E_i`.  Choose `h_i:A_i->R` with

```text
K_i^*h_i=f_i.                                                      (1.8)
```

Let `beta_i=nu_iK_i`.  Then

```text
int h_i dbeta_i=int f_i dnu_i=0.                                  (1.9)
```

Put

```text
M_i=int h_i^2 dbeta_i,
H_i=||h_i||_infinity,
H=product_i H_i.                                                   (1.10)
```

Apply the channels independently over all cells and arms, and denote the
outputs by `Z_i^a`.  Conditional on `X`, the complete observed arms `Z^a`
remain iid.

---

## 2. The matched decoder is already of replica degree one

Define

```text
V_a=product_(i=1)^s h_i(Z_i^a),
D_N^id=N^(-1)sum_(a=1)^N V_a.                                     (2.1)
```

### Theorem 2.1 (fixed-noise matched recovery)

For every `N`,

```text
E(D_N^id|X)=q(X),                                                   (2.2)
||D_N^id-q||_2^2
 =N^(-1)E Var(V_1|X)
 <=N^(-1)product_(i=1)^s M_i.                                    (2.3)
```

In particular `D_N^id->q` strongly in `L2`.

#### Proof

Conditional independence of the cell noises and (1.8) give

```text
E(V_a|X=x)
 =int product_i K_i^*h_i(y_i) dkappa_x(y)
 =q(x).                                                            (2.4)
```

The variables `V_a` are iid given `X`, which proves the equality in (2.3).
After integrating the root, (1.3) says that the hidden complete row has
law `prod_i nu_i`.  The observed complete row therefore has law
`prod_i beta_i`, and hence

```text
E V_1^2=product_i M_i.                                             (2.5)
```

This proves the inequality.  Notice that (2.5) is an integrated identity;
the roles need not be independent conditional on a fixed root.  QED.

Let

```text
J_N(z)=N^(-1)|{a:Z^a=z}|,        z in prod_i A_i,                  (2.6)
```

be the complete-row empirical histogram.  Then

```text
D_N^id=sum_z J_N(z) product_i h_i(z_i).                            (2.7)
```

Thus `D_N^id` is a bounded statistic of the **unlabelled complete-row
histogram**, invariant under a common permutation of the complete arms.
In the block Hoeffding decomposition over the `N` arm variables it belongs
entirely to degrees zero and one, and centering removes degree zero.  The
interaction has cell degree `s` inside one arm, but replica degree only one.
This distinction is decisive below.

---

## 3. Independent role rematching and an explicit total-variation defect

Fix permutations `pi_1,...,pi_s in S_N` and put

```text
V_a^pi=product_(i=1)^s h_i(Z_i^(pi_i(a))),
D_N^pi=N^(-1)sum_(a=1)^N V_a^pi,                                  (3.1)
alpha(pi)=N^(-1)|{a:pi_1(a)=...=pi_s(a)}|.                        (3.2)
```

### Lemma 3.1 (selector and variance bounds)

One has

```text
E(D_N^pi|X)=alpha(pi)q(X),                                        (3.3)
E Var(D_N^pi|X)<=2s^2H^2/N.                                      (3.4)
```

#### Proof

For a fixed output row `a`, partition the roles according to the source
labels `pi_i(a)`.  If all labels agree, (2.4) gives conditional expectation
`q(X)`.  Otherwise every nonempty block of roles is a proper subset of
`[s]`.  Conditional independence between source arms, (1.2), (1.8), and
the centering in (1.4) make the resulting product zero.  Averaging the rows
proves (3.3).

Given `X`, replace one complete source arm and all its channel outputs by an
independent copy.  Since every `pi_i` is a permutation, this changes at most
`s` summands in (3.1).  Each summand has absolute value at most `H`, so

```text
|D_N^pi-(D_N^pi)'|<=2sH/N.                                        (3.5)
```

The conditional Efron--Stein inequality gives

```text
Var(D_N^pi|X)
 <=(1/2)N(2sH/N)^2=2s^2H^2/N.                                    (3.6)
```

Integrating proves (3.4).  QED.

Now let the `pi_i` be independent uniform permutations, independent of the
replica experiment.  A direct fixed-point calculation gives, for `N>=2`,

```text
E_pi alpha(pi)=N^(1-s),                                           (3.7)
E_pi alpha(pi)^2
 =N^(-s)[1+(N-1)^(2-s)].                                         (3.8)
```

Indeed, one prescribed output label is common with probability
`N^(-(s-1))`; two distinct prescribed labels are common with probability
`[N(N-1)]^(-(s-1))`.  Summing diagonal and off-diagonal pairs proves
(3.8).  Lemma 3.1 therefore yields

```text
E_pi E(D_N^pi)^2
 <=2s^2H^2/N
   +N^(-s)[1+(N-1)^(2-s)]||q||_2^2
 ->0.                                                             (3.9)
```

Let `P_N^mat` be the law of the complete-row histogram (2.6), and let
`P_N^scr` be the law of the complete-row histogram after hidden independent
uniform role permutations.  The same functional

```text
F_N(J)=H^(-2)[sum_z J(z)product_i h_i(z_i)]^2                      (3.10)
```

takes values in `[0,1]` on both histogram spaces.  By Theorem 2.1 and
(3.9),

```text
E_(P_N^mat)F_N -> ||q||_2^2/H^2,
E_(P_N^scr)F_N ->0.                                               (3.11)
```

Consequently, with total variation normalized as `sup_(0<=F<=1)` of the
expectation difference,

```text
liminf_(N->infinity) TV(P_N^mat,P_N^scr)
 >=||q||_2^2/H^2>0.                                               (3.12)
```

This is an explicit obstruction to the proposed asymptotic invariance.  It
does not retain the root and it uses a bounded symmetric statistic.  The
statistic is allowed to depend on `N`, as it must in any total-variation or
uniform-statistic assertion; its formula and supremum bound are fixed.

---

## 4. Two different meanings of an unlabelled histogram

For each role define the separate histogram

```text
H_(i,N)(c)=sum_(a=1)^N 1_{Z_i^a=c}.                                (4.1)
```

Rolewise rematching preserves it pointwise:

```text
H_(i,N)(Z_i^1,...,Z_i^N)
 =H_(i,N)(Z_i^(pi_i(1)),...,Z_i^(pi_i(N))).                        (4.2)
```

Thus every function of the vector `(H_(1,N),...,H_(s,N))` is exactly
invariant.  This is not the complete-row histogram `J_N`: the latter keeps
which role entries share an arm.

The loss of the matching is already visible in the group average of the
linear decoder.  For a deterministic array `z=(z_i^a)`, put

```text
bar h_i(z)=N^(-1)sum_(a=1)^N h_i(z_i^a).                            (4.3)
```

Then the exact finite identity is

```text
(|S_N|^(-s))sum_(pi_1,...,pi_s) D_N^pi(z)
 =product_(i=1)^s bar h_i(z).                                     (4.4)
```

For each output row and each role, `pi_i(a)` is an independent uniform
label, so (4.4) follows by taking the product of the empirical means.
Conditional on the root, the sequence in each single role is iid with the
fixed law `beta_i`; hence

```text
||bar h_i||_2^2=M_i/N.                                             (4.5)
```

Using boundedness for all but one factor shows

```text
||product_i bar h_i||_2
 <=(product_(i!=j)H_i)(M_j/N)^(1/2)->0.                            (4.6)
```

Equations (2.2) and (4.4)--(4.6) say exactly what symmetrization does: it
projects the aligned empirical top interaction onto a separate-role
histogram statistic and removes the response.  Full rank makes the aligned
response observable after noise; it does not make that response invariant
under loss of the alignment.

There is also a high-degree pointwise invariant.  For every deterministic
array and every tuple of permutations,

```text
product_(a=1)^N V_a^pi=product_(a=1)^N V_a.                         (4.7)
```

Each role permutation merely reorders its `N` factors.  Thus the two exact
invariant sectors furnished by the finite combinatorics are:

* separate role histograms, which forget incidence; and
* full-orbit products, which have replica degree `N`.

The matched decoder lies between them: it uses incidence but has replica
degree one.  There is no finite permutation identity equating it with an
invariant statistic.

---

## 5. What uniform noise attenuation does, and what it does not do

The standard singular-value statement can be made dimension-free.  Let

```text
C_i:L2(A_i,beta_i)->L2(E_i,nu_i),
C_ih(y)=E(h(Z_i)|Y_i=y)                                            (5.1)
```

be the one-cell conditional-expectation operator.  Constants are fixed and
centered functions map to centered functions.  Strict positivity of the
finite channel implies

```text
rho_i=||C_i:L2_0(beta_i)->L2_0(nu_i)||<1                           (5.2)
```

unless the input role is trivial.  This is the finite-dimensional maximal-
correlation criterion: equality would give a nonconstant deterministic
common factor of input and output, impossible for a strictly positive
matrix.  Put `rho=max_i rho_i<1`.

On `N` output arms consider

```text
C_N=tensor_(a=1)^N tensor_(i=1)^s C_i.                             (5.3)
```

Use singular-vector bases for the centered parts of the `C_i`, tensor them
with the constant vectors, and define the replica degree of a tensor to be
the number of arm labels on which at least one cell factor is nonconstant.
Let `P_>d` denote the sum of components of replica degree greater than `d`.

### Lemma 5.1 (uniform high replica-degree damping)

For every `N,d` and every `Phi` in the output product space,

```text
||P_>d C_N Phi||_2
 <=rho^(d+1)||Phi||_2.                                             (5.4)
```

In particular, if `|Phi|<=1`, the right side is at most `rho^(d+1)`,
uniformly in `N`.

#### Proof

Every singular tensor of replica degree `k` contains at least one centered
cell factor on each of `k` arms.  Its singular multiplier under (5.3) is
therefore at most `rho^k`.  Distinct singular tensors are orthogonal before
and after applying `C_N`.  Parseval and summation over `k>d` prove (5.4).
QED.

Lemma 5.1 is the desired uniform Hoeffding/Fourier tail estimate, but it
does not imply role-rematching invariance.

First, `D_N^id` is of replica degree one, so every truncation retaining
degree one retains the separator in (3.10).  Noise damps its cellwise
coefficient by a fixed nonzero number; the inverse scores (1.8) restore it
with a fixed finite norm cost.

Second, (5.4) is an `L2` estimate for the product reference measures.  To
pair it uniformly with the conditional law `kappa_x^(tensor N)` would
require a likelihood norm bounded independently of `N`.  Proper-productness
does not provide such a bound; the likelihood is an `N`th product and its
`L2` norm may grow exponentially.  The explicit model below avoids this
issue by computing every Fourier coefficient.  It still leaves the
degree-one matched term intact.

---

## 6. Exact soft-parity Fourier calculation

This section is an abstract stress model for all the replica and rematching
identities.  It is not asserted to be an off-diagonal limit of a mixing
automorphism.

Let `E_i={-1,+1}` and, conditional on the root, let one hidden arm have law

```text
P(Y=y|X=x)=2^(-s)[1+q(x)product_i y_i],
|q(x)|<=1.                                                        (6.1)
```

All proper role marginals are fair product.  Pass role `i` through a BSC
with nonzero attenuation `rho_i`, where `|rho_i|<1`, and put

```text
theta=product_i rho_i,
U_a=product_i Z_i^a.                                               (6.2)
```

Conditional on `X=x`, the matched parities `U_a` are iid signs of mean

```text
t(x)=theta q(x).                                                   (6.3)
```

Relative to fair measure on `{-1,+1}^N`, their exact likelihood is

```text
L_id(u|x)
 =product_(a=1)^N[1+t(x)u_a]
 =sum_(A subset [N])t(x)^|A| product_(a in A)u_a.                  (6.4)
```

The degree-one coefficient is `t(x)`, and

```text
N^(-1)sum_a U_a ->t(X)                         in L2.              (6.5)
```

Division by the fixed nonzero `theta` recovers `q`.

For fixed role permutations let

```text
H_pi=<pi_j^(-1)pi_i:1<=i,j<=s> <=S_N.                              (6.6)
```

The same source-row factorization as in Lemma 3.1 gives, for every
`A subset [N]`,

```text
E[product_(a in A)U_a^pi|X=x]
 ={t(x)^|A|,  A is a union of H_pi-orbits,
    0,        otherwise.}                                        (6.7)
```

Fourier inversion therefore gives

```text
L_pi(u|x)
 =product_(O an H_pi-orbit)
    [1+t(x)^|O| product_(a in O)u_a].                             (6.8)
```

If `H_pi` is transitive, all dependence has been moved to replica degree
`N`:

```text
L_pi(u|x)=1+t(x)^N product_(a=1)^N u_a,                            (6.9)
TV(Law(U^pi|X=x),fair^N)=|t(x)|^N/2
 <=|theta|^N/2.                                                   (6.10)
```

Thus fixed noise kills the high-degree carrier exponentially, while (6.5)
shows that it does not kill the aligned degree-one signal.

There is also a complete calculation for hidden independent uniform role
permutations.  For a set `A` of size `k`, after normalizing by `pi_1`, the
set is a union of `H_pi`-orbits precisely when each of `s-1` independent
uniform permutations preserves `A`.  This has probability

```text
binom(N,k)^(-(s-1)).                                               (6.11)
```

The averaged parity likelihood is consequently

```text
L_scr(u|x)
 =sum_(A subset [N])
   t(x)^|A| binom(N,|A|)^(-(s-1)) product_(a in A)u_a.             (6.12)
```

Parseval gives the exact chi-square divergence

```text
chi^2(Law(U^scr|X=x)||fair^N)
 =sum_(k=1)^N t(x)^(2k) binom(N,k)^(3-2s).                        (6.13)
```

Since `binom(N,k)>=N` for `1<=k<=N-1`, putting `p=2s-3>=1` yields the
uniform bound

```text
chi^2
 <= |theta|^2/[(1-|theta|^2)N^p]+|theta|^(2N).                    (6.14)
```

Hence every bounded statistic of the **rematched parity vector** becomes
asymptotically fair.  This must not be silently upgraded to the full
scrambled cell array.  The latter still contains the separate role
histograms.  For example, when `s=2`, their normalized fluctuations can
retain a root-dependent covariance.  R-300 proves the exact Blackwell
equivalence between that full scrambled experiment and the separate role
histograms.  Formula (6.14) concerns only the row-parity image and is used
here to audit high-degree attenuation.

---

## 7. The triangular attenuation phase diagram

Let every cell in the `N`-arm experiment pass through a BSC of attenuation

```text
alpha_N in (0,1),          alpha_N->0,                               (7.1)
```

and put

```text
theta_N=alpha_N^s,
A_N=N theta_N^2=N alpha_N^(2s).                                   (7.2)
```

For the matched raw parities `U_a`, define the unbiased decoder

```text
D_N^id=(N theta_N)^(-1)sum_(a=1)^N U_a.                            (7.3)
```

Then

```text
E(D_N^id|X)=q(X),
||D_N^id-q||_2^2<=A_N^(-1).                                      (7.4)
```

For the independently uniformly rematched version, the same replacement
argument as Lemma 3.1 gives

```text
E_pi E(D_N^pi)^2
 <=2s^2/A_N
   +N^(-s)[1+(N-1)^(2-s)]||q||_2^2.                              (7.5)
```

Therefore, if

```text
A_N->infinity,                                                     (7.6)
```

the matched decoder converges to `q` and the rematched decoder converges to
zero.  To obtain a uniformly bounded separator despite the factor
`theta_N^(-1)`, take for example

```text
g(t)=t^2/(1+t^2).                                                  (7.7)
```

Then

```text
E g(D_N^id)->E g(q)>0,
E_pi E g(D_N^pi)->0.                                              (7.8)
```

Thus triangular high noise does not create rematching invariance anywhere
in the recovery regime.  A concrete admissible choice is

```text
alpha_N=N^(-1/(4s)),       A_N=N^(1/2)->infinity.                  (7.9)
```

At the opposite scale, conditional on `X=x`, (6.4) gives

```text
chi^2(Law(U^id|X=x)||fair^N)
 =[1+theta_N^2q(x)^2]^N-1
 <=exp(A_N)-1.                                                     (7.10)
```

If `A_N->0`, the whole matched parity experiment converges uniformly to
complete noise in total variation.  No decoder can then retain a
nonconstant response.  When `A_N` stays of constant order, one obtains a
finite-information local experiment, not consistent recovery.  Thus the
same quantity `A_N` controls both sides:

```text
matched recovery:             A_N->infinity,
matched noise-invariance:     A_N->0.                              (7.11)
```

There is no overlap between them.

The hidden-random-rematching Fourier estimate remains much smaller.  From
(6.14), with `theta=theta_N`,

```text
chi^2(Law(U^scr|X=x)||fair^N)
 <=theta_N^2/[(1-theta_N^2)N^(2s-3)]+theta_N^(2N).                 (7.12)
```

It tends to zero even for choices such as (7.9) for which the matched
experiment consistently recovers `q`.  This is scattering, not invariance:
the two experiments move in opposite directions.

The inverse score in (7.3) depends on `N`.  No qualitative mixing statement
is applied to this triangular family.  For each fixed `N`, one first fixes
`alpha_N`, the finite decoder, and all finite graph sites, and only then
takes the graph limit.  Choosing one sufficiently late graph stage for each
`N` gives an ordinary diagonal sequence of moving finite experiments, but
it is not a uniform mixing theorem and is not substituted for the target
off-diagonal correlation limit.

---

## 8. Zero entropy gives no dimension bound on sparse graph samples

One might try to combine the all-noise recovery conclusion of R-272 with
zero entropy and argue that a decoder cannot use the growing number of
sparse arm sites required by (7.6).  The following elementary lemma rules
out that inference.

### Lemma 8.1 (maximal entropy on a sparse sequence)

Let `T` be mixing and let `P` be a nontrivial finite measurable partition.
For every summable sequence `epsilon_j>0`, there are increasing integers
`n_j` such that

```text
H(T^(-n_j)P | join_(l<j)T^(-n_l)P)
 >=H(P)-epsilon_j.                                                (8.1)
```

Consequently

```text
lim_(k->infinity) k^(-1)
 H(join_(j=1)^k T^(-n_j)P)=H(P)>0.                               (8.2)
```

This remains true when the Kolmogorov--Sinai entropy of `T` is zero.

#### Proof

Suppose `n_1,...,n_(j-1)` have been chosen and put

```text
Q_(j-1)=join_(l<j)T^(-n_l)P.                                     (8.3)
```

This is one fixed finite partition.  Mixing implies that the joint atom
law of `T^(-n)P` and `Q_(j-1)` tends, as `n->infinity`, to the product of
their marginal atom laws.  Entropy is continuous on a finite probability
simplex.  Hence, for all sufficiently large `n`,

```text
H(T^(-n)P|Q_(j-1))>=H(P)-epsilon_j.                               (8.4)
```

Choose such an `n_j>n_(j-1)`.  The entropy chain rule and summability of the
errors give (8.2).  QED.

Kolmogorov--Sinai entropy controls Følner blocks of consecutive times.  It
does not control a recursively selected zero-density set.  The physical
replica sites are precisely of this sparse kind.  Thus zero entropy supplies
neither a uniform Fourier-degree cutoff nor a bound on the number of noisy
coordinates needed when `alpha_N` decreases.

---

## 9. Literal graph realization and quantifier audit

Let the fixed-anchor replica construction supply, for every fixed `N`,
pairwise-separated physical cells

```text
Z_(m,a,i)=observed name at T^(d_i^[a](m))x,
1<=a<=N, 1<=i<=s.                                                (9.1)
```

The channel noises may be adjoined independently at these finitely many
cells, or realized on one stationary iid-noise extension.  Passing a finite
channel through the fixed-`N` replica convergence gives the model of
Sections 1--4.  Therefore, for fixed `N`, all identities (2.2), (3.3), and
the second-moment calculations are ordinary limits of literal finite graph
statistics.

At every finite graph stage, before taking a limit,

```text
separate role histograms are identical under rematching,                (9.2)
product_(a=1)^N V_(m,a)^pi=product_(a=1)^N V_(m,a)^id.                  (9.3)
```

There is no corresponding identity for the empirical sum.  Indeed, taking
the fixed-`N` graph limit gives the different selector values in (3.3).
Thus order-`s` mixing confirms the hybrid-row cancellation; it does not
identify matched and rematched complete-row laws.

The order of quantifiers is:

```text
fix N, the channel, the scores, and the permutations;
take the ordinary separated graph limit m->infinity;
only afterwards let N->infinity.                                  (9.4)
```

No observable whose definition changes with `N` is inserted into one use
of qualitative mixing.  A diagonal choice `m=m(N)` merely realizes the
already proved finite experiments; it gives no rate uniform over separated
tuples.

The soft-parity law in Section 6 satisfies all proper-product replica
identities, the exact selector rule, the orbit product identity, and the
noise tensor identities.  It is an abstract probability stress test, not a
claimed dynamical counterexample.  It proves that those identities alone
cannot yield rolewise invariance.  Any successful dynamical argument must
supply a new one-generator identity which acts on the low replica-degree
matched incidence, not merely an estimate killing the high-degree carrier.

---

## 10. Relation to R-300 and final classification

R-300 proves that hidden independent role scrambling is Blackwell-equivalent
to observing the separate role histograms and, using a uniform lattice local
central limit theorem, that these histograms cannot consistently recover a
nontrivial finite root cut.  The present note is complementary:

* it exhibits the explicit replica-degree-one complete-row-histogram
  statistic which creates a positive total-variation defect;
* it proves the uniform channel singular-value tail estimate;
* it computes every Fourier degree in the soft-parity model; and
* it closes the triangular attenuation and sparse-zero-entropy variants.

The strongest surviving theorem is (3.12): fixed full-rank noise does not
make the matched and independently role-rematched complete-row histogram
laws asymptotically invariant.  In the parity model, (7.11) shows that no
vanishing-attenuation diagonal balances recovery with invariance.  The exact
missing statement needed for a contradiction would be a new dynamical
comparison forcing the low-degree matched statistic to be asymptotically
measurable from, or invariant under, the separate-role histogram sector.
That statement is not a consequence of order-`s` mixing, literal finite
reindexing, high-degree noise damping, or zero entropy; the matched decoder
itself is an explicit witness against it at the replica limit.

