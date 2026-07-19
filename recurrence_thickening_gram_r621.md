# R-621 — Recurrence thickening, Gram envelopes, and the arity-raising wall

## 0. Verdict

This route does not prove multiple mixing, but it gives an exact conditional
proof and identifies precisely why the condition is unavailable.

Let `r=d+1>=3` be the least possibly failed order.  After anchoring one
role at zero, suppose fixed bounded centered observables have

```text
c(v_m)=int f_0 product_(i=1)^d U^(v_(i,m))f_i dmu ->rho!=0,
sep(0,v_(1,m),...,v_(d,m))->infinity.                 (0.1)
```

The R-010/R-618 independent-direction theorem gives the ordinary iterated
difference limit

```text
lim_n lim_m c(v_m-v_n)=0.                              (0.2)
```

If `c` were positive definite on the root lattice, its GNS vectors would
instead give

```text
lim_n lim_m c(v_m-v_n)=||eta||^2
   >=|rho|^2/c(0)>0.                                   (0.3)
```

More strongly, after a subsequence all pair differences would have
coefficient arbitrarily close to `||eta||^2`.  Thus a genuine fixed-arity
positive-definite envelope whose recurrent diagonal entry is still a
controlled top coefficient would settle the problem immediately.

No such envelope is supplied by the correlation algebra.

1. The raw higher correlation `c`, and even `|c|^2`, need not be positive
   definite.  Fixed observables in a Bernoulli shift give `c(0)=0` and
   `c(g)=1` at another configuration.

2. The true physical Gram kernel is positive.  Put

   ```text
   h_m=product_(i=1)^d U^(v_(i,m))f_i.
   ```

   Along the bad cluster, `h_m ->h` weakly and

   ```text
   ||h||_2>=|rho|/||f_0||_2,
   lim_n lim_m <h_n,h_m>=||h||_2^2.                   (0.4)
   ```

   This yields an ordinary all-cross-separated sequence of nonzero
   correlations, and even a positive proportion of good pairs in every
   sufficiently late finite block.  But `<h_n,h_m>` is a
   `2d=2(r-1)`-point correlation.  Positivity has raised arity instead of
   thickening `c` at its original arity.

3. The Toeplitz tensor Gram is positive definite, but qualitative
   twofold mixing makes it tend to zero along `v_m`; pointwise
   multiplication is exactly the singular map which separates it from the
   physical Gram.  Exterior/determinantal envelopes are fixed tensor-sector
   coefficients and have the same defect.

4. A moment-curve marker `c(g)=rho 1_S(g)` has unit or noisy-parity spikes
   on a superlacunary separated sequence, zero on every nontrivial pair
   difference and every two-term finite sum, minimal additive energy, zero
   upper Banach density, and the exact two-step Ellis zero law.  It is WAP
   and embeds into genuine proper-product probability laws.  It lacks only
   realization as separated graphs of powers of one fixed mixing `T`.

5. A Bernoulli shift realizes arbitrary summable superlacunary spike
   profiles with fixed bounded observables.  The spike heights necessarily
   tend to zero.  Thus finite catalogues and nonuniform small spikes do not
   imply a fixed positive threshold, recurrence, IP mass, or density.

An Ellis idempotent argument is valid if a positive threshold survives on
all finite sums of a tail; then the idempotent cluster is demonstrably
nonproduct and two-step annihilation is contradictory.  The isolated row
in (0.1) supplies no such finite-sums threshold.  Selecting an idempotent
without first proving survival merely selects the product zero.

---

## 1. Root lattice and the exact independent-difference limit

Let

```text
G=Z^r/Z(1,...,1),
```

represented by vectors `(0,g_1,...,g_d)`.  Write

```text
Delta_g=(id,T^(g_1),...,T^(g_d))_*mu.                 (1.1)
```

At a least failed order, after passing to the graph cluster,

```text
Delta_(v_m)->lambda!=pi=mu^r,
lambda_I=mu^I             for every proper I subset [r]. (1.2)
```

For a fixed top test `F=f_0 tensor ... tensor f_d`, put

```text
c_F(g)=int F dDelta_g.                                 (1.3)
```

All `f_i` may be taken centered by least-order minimality.

### Proposition 1.1 (ordinary Fubini annihilation on differences)

For the same subsequence as (1.2),

```text
lim_n lim_m c_F(v_m-v_n)=0.                            (1.4)
```

The limits are ordinary limits in the displayed order, not Cesaro,
density-one, or a synchronized diagonal.

#### Proof

Let `A_g` denote coordinate translation of a joining by `g in G`.  For
fixed `n`,

```text
Delta_(v_m-v_n)=A_(-v_n)Delta_(v_m)
   ->A_(-v_n)lambda.                                   (1.5)
```

As `n->infinity`, the classes `-v_n` leave every finite subset of `G`.
The fixed-joining escape theorem of R-010/R-618 says

```text
A_(-v_n)lambda->pi,                                    (1.6)
```

using only twofold mixing and the proper-product marginals in (1.2).
Testing (1.5)--(1.6) against `F` gives the product of the means, which is
zero. `□`

The synchronized identity `v_m-v_m=0` has no bearing on (1.4).  Interchanging
it with either ordinary iterated limit is precisely the forbidden
nonuniform step.

### 1.1 Collision-free thinning

It is sometimes useful to make two selected rows jointly separated.  This
costs no generality.

### Lemma 1.2 (all-cross separation)

Every sequence satisfying (0.1) has a subsequence, still denoted `v_m`,
such that for distinct `m,n`, all remote times in row `m` are separated
from all remote times in row `n`, with the minimum cross-distance tending
to infinity as `min(m,n)->infinity`.

#### Proof

Each remote coordinate `|v_(i,m)|` tends to infinity because it is
separated from the anchored zero coordinate.  Recursively choose the next
row so that its finitely many coordinates are at distance at least the
new recursion index from every coordinate in every previously chosen row.
This is possible because each coordinate escapes every fixed finite set.
Internal separation is retained. `□`

For affine sums or differences one can additionally stabilize the finitely
many signs of the root gaps `v_i-v_j` and make their absolute values grow
with arbitrarily large successive gaps.  No ordering or positivity of the
original signed row is assumed before this finite thinning.

---

## 2. What true positive definiteness would force

The next lemma is the desired additive-combinatorial mechanism in its
exact form.

### Theorem 2.1 (PD spike forces an ordinary difference clique)

Let `G` be a countable abelian group, let `phi:G->C` be positive definite,
and suppose

```text
phi(g_m)->rho!=0.                                      (2.1)
```

After a subsequence there is a vector `eta` such that

```text
lim_n lim_m phi(g_m-g_n)=||eta||^2
   >=|rho|^2/phi(0)>0.                                 (2.2)
```

Moreover, for every `epsilon>0`, a further infinite subsequence
`g_(m_j)` satisfies

```text
|phi(g_(m_j)-g_(m_i))-||eta||^2|<epsilon
                       for every i<j.                 (2.3)
```

Thus one isolated persistent PD spike sequence thickens to the entire
oriented difference set of an infinite subsequence, using ordinary
pointwise coefficients.

#### Proof

Take a GNS representation

```text
phi(g)=<xi,pi(g)xi>,             ||xi||^2=phi(0),      (2.4)
```

and put `x_m=pi(g_m)xi`.  Pass to a weakly convergent subsequence
`x_m->eta`.  Equation (2.1) gives `<xi,eta>=rho`, so

```text
||eta||^2>=|rho|^2/||xi||^2.                           (2.5)
```

Since

```text
phi(g_m-g_n)=<x_n,x_m>,                                (2.6)
```

first letting `m` and then `n` tend to infinity gives (2.2).

For (2.3), first discard finitely many terms so that
`<x_m,eta>` is within `epsilon/2` of `||eta||^2`.  Having chosen
`m_1<...<m_k`, use weak convergence to choose `m_(k+1)` so large that
`<x_(m_i),x_(m_(k+1))>` is within `epsilon/2` of
`<x_(m_i),eta>` for all `i<=k`.  The triangle inequality completes the
recursion. `□`

### Corollary 2.2 (raw PD would prove the target)

The coefficient `c_F` in (1.3) cannot be positive definite if (0.1)
holds.  Indeed Theorem 2.1 contradicts Proposition 1.1.

This is a conditional proof, not a proof that `c_F` is PD.

### 2.1 Quantitative finite Gram thickening

If `phi(0)=M` and, after a phase choice,

```text
Re phi(g_m)>=delta>0,                                  (2.7)
```

then for every `N`,

```text
sum_(m,n<=N) Re phi(g_m-g_n)
 =||sum_(m<=N)pi(g_m)xi||^2
 >=delta^2 N^2/M.                                     (2.8)
```

Consequently a positive proportion of the `N^2` ordered differences have
real coefficient bounded below by a constant depending only on
`delta/M`.  This density is in the **index-pair square**.  It need not be
positive upper Banach density in `G`; a Sidon sequence has essentially
`N^2` distinct differences.

### Theorem 2.3 (matrix-valued envelope criterion)

Let `Phi:G->M_q(C)` be operator-valued positive definite.  Suppose for
fixed indices `a,b`,

```text
Phi_(a,b)(g_m)->rho!=0.                                (2.9)
```

Then, after a subsequence,

```text
lim_n lim_m Phi_(b,b)(g_m-g_n)=||eta||^2
 >=|rho|^2/Phi_(a,a)(0)>0.                            (2.10)
```

#### Proof

Kolmogorov/GNS factorization gives vectors `xi_1,...,xi_q` and one unitary
representation `pi` with

```text
Phi_(i,j)(g)=<xi_i,pi(g)xi_j>.                         (2.11)
```

Pass from `pi(g_m)xi_b` to a weak limit `eta`.  Then
`<xi_a,eta>=rho`, giving the norm bound, and the `(b,b)` difference entry
is its Gram coefficient. `□`

Therefore a matrix or polarization envelope would suffice only if:

1. its bad off-diagonal entry retains (0.1) at the *same escaping points*;
2. the forced recurrent diagonal entry is a fixed-arity centered graph
   coefficient to which Proposition 1.1 applies.

The post-limit Stinespring matrix of R-305 retains the defect at the
identity of a new outer action, not at `v_m`.  This is why its positive
diagonal causes no contradiction.

---

## 3. The raw coefficient is not positive definite

Positive definiteness is not an algebraic property of a higher
correlation.

### Proposition 3.1 (fixed Bernoulli failure)

Let `T` be the fair two-sided Bernoulli shift, write `x_j` for its coordinate
signs, and set

```text
f_0=x_0x_1,                  f_1=f_2=x_0.              (3.1)
```

Then

```text
c(n,m)=E[x_0x_1x_nx_m],
c(0,0)=0,                   c(0,1)=1.                 (3.2)
```

Neither `c` nor `|c|^2` is positive definite on `Z^2`.

#### Proof

A positive-definite scalar function obeys
`|phi(g)|<=phi(0)` by its two-by-two principal minor.  Equation (3.2)
violates this.  Since the displayed values are zero and one, squaring the
modulus does not change the violation. `□`

The example is mixing of all orders and uses fixed bounded centered
observables.  Its spike is a finite collision, not a separated bad
sequence; it refutes the proposed universal positivity identity.

Pointwise matrix positivity is also insufficient.  The matrix

```text
M(g)=[[1,c(g)],[conjugate(c(g)),1]]                   (3.3)
```

is positive at both values in (3.2), but it is not an operator-valued
positive-definite function: `||M(0,1)||=2>1=||M(0,0)||`, contrary to the
two-point contraction forced by group positive definiteness.

Argument translation does not repair this.  Translating a PD function is
not generally PD; only multiplication by a character preserves the
positive cone.  Nor does a positive majorant transfer recurrence: the
constant function one majorizes every bounded spike profile while saying
nothing about the original differences.

---

## 4. The sharp unconditional physical Gram theorem

Although `c_F` is not PD, the remote row products have a genuine Gram
kernel.

Put

```text
h_m=product_(i=1)^d U^(v_(i,m))f_i,
A=||f_0||_2,
B=product_(i=1)^d ||f_i||_infinity.                   (4.1)
```

### Theorem 4.1 (weak shadow and ordinary paired thickening)

After passing to the graph-cluster subsequence, there is a fixed bounded
centered `h` such that

```text
h_m->h weakly in L2,
<f_0,h>=rho,
||h||_2>=|rho|/A.                                     (4.2)
```

Consequently

```text
lim_n lim_m <h_n,h_m>=||h||_2^2>=|rho|^2/A^2.         (4.3)
```

After the all-cross thinning of Lemma 1.2, one can choose ordinary pairs
`n_j<m_j`, both tending to infinity, with

```text
Re <h_(n_j),h_(m_j)> >= |rho|^2/(2A^2)               (4.4)
```

for every sufficiently large `j`.  Every coefficient in (4.4) is a
pairwise-separated `2d`-point correlation of the fixed observables

```text
conjugate(f_1),...,conjugate(f_d),f_1,...,f_d.         (4.5)
```

#### Proof

Graph convergence tested against a fixed anchor function gives the weak
limit

```text
h(x_0)=E_lambda[product_i f_i(X_i)|X_0=x_0].          (4.6)
```

The remote marginal is product, so `h` is centered; conditional
expectation gives the uniform bound.  Equation (0.1) gives
`<f_0,h>=rho`, and Cauchy--Schwarz gives (4.2).  Weak convergence twice
gives (4.3).  A diagonal choice `m_j` made only after fixing `n_j` converts
the ordinary iterated limit into (4.4).  Lemma 1.2 makes all the times in
the two remote rows jointly separated.  Expanding the inner product gives
the fixed list (4.5). `□`

### Proposition 4.2 (positive pair-index density with constants)

Multiply `f_0` by one fixed phase and discard finitely many rows so that

```text
Re <f_0,h_m> >=delta:=|rho|/2.                         (4.7)
```

Put `gamma=delta^2/A^2`.  In every finite block of `N` late rows,

```text
sum_(m,n) Re<h_m,h_n> >=gamma N^2.                    (4.8)
```

If `N>=4B^2/gamma`, at least

```text
(gamma/(2B^2))N^2                                    (4.9)
```

ordered off-diagonal pairs satisfy

```text
Re<h_m,h_n> >=gamma/4.                                (4.10)
```

#### Proof

Cauchy--Schwarz applied to `sum_m h_m` proves (4.8).  Removing the diagonal
costs at most `B^2N`, leaving at least `3gamma N^2/4`.  If `H` pairs pass
the threshold, the off-diagonal sum is at most

```text
H B^2+(N^2-H)gamma/4.
```

Comparison gives (4.9). `□`

This is a genuine positive-density thickening, but only in the auxiliary
row-index square and only at arity `2(r-1)`.  Least-order mixing supplies no
vanishing theorem at that larger arity.  Applying Proposition 1.1 to the
original `r` roles therefore cannot use (4.4) or (4.10).

---

## 5. Toeplitz, tensor, and determinantal envelopes

The physical Gram kernel

```text
K(m,n)=<h_m,h_n>
 =int product_i conjugate(U^(v_(i,m))f_i)
                    U^(v_(i,n))f_i dmu               (5.1)
```

is positive as a two-index kernel.  It is not a function of
`v_n-v_m`: a single common translation of the physical variable cannot
independently return every role.  Treating (5.1) as Toeplitz is exactly the
unproved fixed-arity descent.

There is a true Toeplitz Gram on the tensor space.  With

```text
F=f_1 tensor ... tensor f_d,
W_g=U^(g_1) tensor ... tensor U^(g_d),                 (5.2)
```

the function

```text
kappa(g)=<F,W_gF>
 =product_i <f_i,U^(g_i)f_i>                           (5.3)
```

is positive definite on `Z^d`.  But every `|v_(i,m)|->infinity`, so
twofold mixing gives

```text
kappa(v_m)->0.                                         (5.4)
```

It has lost the defect before any additive argument begins.  The map from
`W_gF` to the physical product `h_g` is pointwise multiplication, which is
not bounded on the spatial Hilbert tensor in a diffuse system.

### Proposition 5.1 (determinants are fixed tensor coefficients)

For a unitary representation `pi` and fixed vectors `a_1,...,a_q`,

```text
D(g)=det[<a_i,pi(g)a_j>]_(i,j<=q)                     (5.5)
```

is positive definite because

```text
D(g)=<a_1 wedge ... wedge a_q,
          (wedge^q pi(g))(a_1 wedge ... wedge a_q)>.  (5.6)
```

If `pi(g_m)->0` in WOT, then `D(g_m)->0` for every fixed `q`.  Thus exterior
or determinantal amplification does not recover the missing physical
multiplication.

The determinant of a finite physical Gram matrix is nonnegative, but it
is indexed by an entire tuple of configurations and has no Toeplitz
covariance.  This distinction is sharp.  Vectors with Gram matrix

```text
K_(m,m)=1,                 K_(m,n)=a^2  (m!=n)        (5.7)
```

all have the same anchor coefficient `a`, while

```text
det K_N=(1-a^2)^(N-1)(1+(N-1)a^2).                   (5.8)
```

For `0<|a|<1` the determinant tends to zero exponentially; for hard parity
`|a|=1` it is zero from size two onward.  Determinants discard the common
component rather than converting it to recurrence.

---

## 6. Difference, IP, density, and Ellis quantifiers

Theorem 2.1 produces an infinite difference clique if a PD envelope exists.
It does not automatically produce an IP set: Riesz-product coefficients
can have values `a` on generators, `a^2` on pair differences, and `a^k` on
`k`-term sums.  Fixed positive mass can decay with IP length.

There is nevertheless a valid conditional Ellis argument.

### Proposition 6.1 (uniform IP survival would contradict annihilation)

Suppose `w_1,w_2,... in G` are thinned so every finite sum of a tail is a
separated root configuration.  Suppose a fixed centered graph detector
obeys, for some `delta>0`,

```text
Re c_F(sum_(j in E)w_j)>=delta                        (6.1)
```

for every nonempty finite `E`.  Then the two-step directional annihilation
law is contradictory.

#### Proof

The intersection of the closures in `beta G` of all tail finite-sums sets
is a nonempty compact subsemigroup.  Ellis's lemma supplies an idempotent
`p` in it.  Equation (6.1) proves before idempotence is used that

```text
Re p-lim_g c_F(g)>=delta,                              (6.2)
```

so the cluster selected by `p` is nonproduct.  But `p+p=p`, while the
R-010 two-independent-direction theorem sends the `p+p` cluster to product,
where the centered detector is zero. `□`

The survival statement (6.1) is essential.  An idempotent exists in the
whole directional compactification regardless of (0.1); without (6.1) it
may, and under the known two-step law does, select product.

Likewise, a positive-density conclusion is useful only after one proves a
fixed threshold set in the ambient group.  Proposition 4.2 gives density
in pairs of row labels, not upper Banach density in `G`.  No Cesaro or
density-one substitute changes the ordinary limit required in (0.1).

---

## 7. Sharp additive and probabilistic stresses

### 7.1 Moment-curve superlacunary marker

Let `d>=2`, choose rapidly increasing positive integers `M_k`, and put

```text
v_k=(M_k,M_k^2,...,M_k^d) in Z^d,
S={v_k:k>=1},
b(g)=rho 1_S(g),                 0<rho<=1.             (7.1)
```

The first two moment coordinates give the exact Sidon facts

```text
v_i-v_j=v_k-v_l!=0  => (i,j)=(k,l),
v_i+v_j=v_k          has no solution.                 (7.2)
```

Indeed equality of first differences and second differences gives both
the sum and difference of the underlying `M` values.  The sum equation
would give `2M_iM_j=0`.

Consequently, for `S_N={v_1,...,v_N}`,

```text
|S_N-S_N|=N(N-1)+1,
E(S_N):=#{a-b=c-d}=2N^2-N.                            (7.3)
```

This is minimal-order additive energy.  The set is translation-finite;
with superlacunary `M_k` it has zero upper Banach density and contains no
two-term IP pattern.  Its indicator is WAP, and

```text
b(v_k)=rho,
b(v_k-v_l)=0            (k!=l),
b(v_k+v_l)=0.                                         (7.4)
```

Thus it has isolated ordinary spikes and no difference, recurrence, IP, or
density thickening.  Its independent Ellis products are zero.

For `0<=rho<=1`, embed it into probability laws on `r` fair signs by

```text
lambda_g(x)=2^(-r)(1+b(g) product_(i<r)x_i).          (7.5)
```

Every proper marginal is product and the full top coefficient is exactly
`b(g)`.  `rho=1` is hard parity; `0<rho<1` is full-support noisy parity.
Taking iid copies over an ordinary time coordinate makes every role a
mixing Bernoulli process and preserves the root-marker ledger.  The root
translations are independent marker directions, not graph powers of that
one Bernoulli time shift.  This is the precise missing origin tag.

The more elaborate R-612 moment-curve WAP marker assigns an arbitrary
`c_0` profile to the dilates `s v_k` and still has every independent Ellis
product equal to zero.  It shows that adding finitely or countably many
fixed dilation labels does not create an idempotent with surviving mass.

### 7.2 The abstract sharp Gram model

In a Hilbert space with orthonormal `e_0,e_1,...`, put

```text
x_m=a e_0+sqrt(1-a^2)e_m,             0<a<1.          (7.6)
```

Then

```text
<e_0,x_m>=a,
<x_n,x_m>=a^2                    (m!=n).              (7.7)

```

This attains the PD/Gram thickening scale exactly.  Labelling the vectors
by the moment-curve `v_m` does not make their Gram Toeplitz: the marker top
coefficient at `v_m-v_n` is zero while the auxiliary Gram is `a^2`.  The
model separates what positivity forces in Hilbert space from what the
configuration labels are licensed to mean dynamically.

### 7.3 Fixed Bernoulli superlacunary spikes with vanishing heights

Let `(a_k,b_k)` be pairwise distinct superlacunary time pairs and let
`alpha_k>0` with `sum_k alpha_k<infinity`.  In one fair Bernoulli shift set

```text
f_0=sum_k alpha_k x_(a_k)x_(b_k),
f_1=f_2=x_0.                                           (7.8)
```

Then `f_0` is fixed, bounded, and centered, and Walsh orthogonality gives

```text
E[f_0 x_nx_m]
 =alpha_k  if {n,m}={a_k,b_k},
 =0        otherwise (apart from the symmetric ordering).    (7.9)
```

This is a genuine all-orders-mixing, one-`T`, fixed-observable realization
of an arbitrary summable isolated-spike profile.  Necessarily
`alpha_k->0`; it is not a failure of multiple mixing.  It adversarially
excludes arguments that promote infinitely many merely nonzero or
nonuniform finite-stage coefficients to one fixed positive threshold.

For a finite catalogue, primitive noisy recurrences can similarly realize
near-hard parity at arbitrarily large prescribed gaps.  The host or
observables then depend on the finite catalogue.  Passing to one fixed
system with a uniform infinite profile is exactly the target-scale issue.

---

## 8. Exact frontier

The additive-combinatorial route has one clean conditional completion:

```text
fixed-arity PD envelope retaining rho at v_m
 -> ordinary nonzero difference clique
 -> nonzero iterated difference limit
 -> contradiction with R-010/R-618.                   (8.1)
```

Every arrow in (8.1) is proved.  What is not proved is the premise.

The strongest unconditional substitute is

```text
bad r-point row
 -> fixed weak shadow h
 -> ordinary positive family of 2(r-1)-point Gram rows. (8.2)
```

The passage from (8.2) back to arity `r` would require a bounded covariant
multiplication, role deletion, or Toeplitzization theorem.  Bernoulli
collisions disprove it algebraically, and moment-curve parity markers
disprove it from all origin-free positivity, WAP, Sidon, and Ellis data.

A future continuation must therefore add a one-generator fact which forces
one of the following while keeping fixed observables and ordinary limits:

1. a prelimit operator-valued PD matrix satisfying both bullets after
   Theorem 2.3;
2. a fixed-arity contraction of the physical Gram coefficient in (5.1);
3. uniform IP survival as in (6.1); or
4. a genuine ambient positive-density threshold set, not pair-index
   density or a Cesaro average.

Any such theorem would exclude the moment-curve stress specifically by
using separated graph powers of one fixed `T`.  None is established here,
and no order descent or counterexample is claimed.

## 9. Checker coverage

`verify_r621_recurrence_thickening.py` checks:

* the finite PD Gram lower bound and difference-clique model;
* the determinant formula (5.8);
* failure of raw and pointwise-matrix positivity in the Bernoulli example;
* moment-curve difference uniqueness, sum-freeness, difference-set size,
  and exact additive energy;
* pure/noisy parity proper marginals and top coefficient;
* the zero difference/IP ledger of the marker; and
* the fixed Bernoulli summable-spike formula.

These are finite exact audits of the displayed identities, not a
computational proof of multiple mixing.
