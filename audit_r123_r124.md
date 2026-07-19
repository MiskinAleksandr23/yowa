# R-132: independent audit of R-123 and R-124

## 0. Scope and verdict

This is an independent line-by-line, quantifier/convergence, and circularity
audit of

```text
slow_selector_spectrum.md       (R-123),
singular_secret_decoder.md      (R-124).
```

The audit checked every displayed implication in the two notes, with special
attention to fixed versus moving tests, ordinary versus Cesaro convergence,
signed times, the use of least failed order, and the distinction between an
abstract proper-product joining and a limit of powers of one generator.

**Verdict.**  The proved conclusions of both notes survive.  Neither note
proves the conjecture, and neither silently uses its desired conclusion.
R-123 proves a genuine origin-sensitive spectral/derivative statement only
for a nonergodic cluster; its endpoint is a doubled complete-row covariance.
R-124 proves exact Markov/common-factor statements and sharp abstract stress
models; its endpoint is a moving-base identity, not a product-base identity.

One local order-of-quantifiers ambiguity was repaired in R-124, Section 6:
the full Hoeffding projection of the rectangular decoder must be made before
the two graph rows are chosen.  With that order, fixed-test graph convergence
controls the projected decoder on both singular bases.  Projecting only after
the rows had already been chosen would not be justified.  No numerical
formula or theorem statement had to be removed.

## 1. Audit of R-123

### 1.1 Pure-top invariant witness

Let `P_lambda` denote the invariant projection for the diagonal action on
`L2(lambda)`.  The proof of Lemma 1.1 is valid.

1. A nontrivial invariant event `E` gives
   `P_lambda(1_E-lambda(E))=1_E-lambda(E) !=0`.
   Rectangular simple functions are dense in `L2(lambda)`, and an orthogonal
   projection is contractive, so a sufficiently close fixed rectangular
   simple function still has nonzero centered invariant projection.
2. Expanding each coordinate factor into its mean and centered part gives a
   finite Hoeffding expansion.  For a proper coordinate set `J`, the
   `J`-marginal of `lambda` is exactly `mu^J`, not merely pairwise product.
3. The Cartesian power `T^J` is mixing: this follows first on rectangles by
   multiplying the ordinary two-point correlations of `T`, and then on all
   measurable sets by density.  This use does not require mixing of order
   `|J|` of the original system.
4. A centered proper-support term therefore has zero invariant projection.
   After the constant parts of all full-support terms are subtracted, the
   nonzero projection of the centered rectangular test must contain at least
   one fixed full tensor `g=product_i f_i` with
   `P_lambda(g-integral g dlambda) !=0`.

The last centering is important: it is the sum of
`P_lambda(g)-integral g dlambda`, not merely the sum of `P_lambda(g)`, which
detects the nonconstant invariant part.  R-123's stated `q` uses the correct
centered expression.

No countermodel based on an XOR/pairwise-independent joining attacks this
lemma: the lemma assumes all proper coordinate marginals are product and
only concludes existence of a top invariant witness when the joining itself
is nonergodic.  It does not conclude that the joining is product.

### 1.2 Fixed-lag graph convergence and the spectral atom

For fixed `L`, equivariance gives the exact identity

```text
A_L G_m=(A_L^S g) o Phi_m.
```

After expanding the squared norm, every term is a fixed finite coordinate
tensor.  Hence graph convergence applies.  The varying scalar
`a_m=integral g dDelta_m` converges to `a=integral g dlambda`, so

```text
||A_L H_m||_2^2 -> ||A_L^S(g-a)||_(L2(lambda))^2
```

for each fixed `L`.  The mean ergodic theorem is then applied on the limit
joining, before the slow diagonal is chosen.  Choosing `L_j` first and
`m_j` second, with both the fixed-`L_j` convergence threshold and
`delta_(m_j)>jL_j`, proves the ordinary diagonal limit.  There is no exchange
of two moving limits.

For every fixed signed integer `d`, the correlation of `H_m` is again an
integral of one fixed tensor, so all Fourier coefficients converge to those
of the limiting joining vector.  The masses (the coefficient at `d=0`) also
converge.  Fourier convergence on the compact circle therefore gives weak
convergence of the finite spectral measures.  The spectral theorem gives

```text
sigma_lambda({1})=||P_lambda(g-a)||_2^2=beta.
```

This is an atom of the weak limit, not of any finite-row measure.

The shrinking-arc estimate is also correct.  With
`D_L(z)=L^(-1)sum_(k<L)z^k`, for `K/L<=|t|<=pi`,

```text
|D_L(e^(it))| <= pi/K.
```

The total masses of `sigma_j` are uniformly bounded.  Taking fixed `K` with
`pi^2 M/K^2<=beta/4`, the lower bound
`integral |D_(L_j)|^2 dsigma_j>=beta/2` forces at least `beta/4` mass in
`|t|<=K/L_j`.  Since each `H_(m_j)` is one fixed centered `L2` vector once
`j` is fixed, ordinary mixing makes its spectral measure Rajchman.  Thus no
individual invariant vector or spectral gap is inferred.

The formal diagonal-multiplication discussion is conditional in exactly the
right way.  On concrete polynomial cyclic vectors, centered diagonal
multiplication sends `p(W)v_m` to `p(U)H_m`.  It need not descend to the
Hilbert quotient.  R-123 explicitly declares its best bound infinite when
it does not.  If it does descend boundedly, spectral domination
`sigma_m<=C_m^2 tau` follows, and the shrinking arcs force `C_m->infinity`
because the fixed convolution measure `tau` has no atom at `1`.  No bounded
restriction-to-the-diagonal operator is assumed.

### 1.3 Extraction of an ordinary remote lag

For

```text
C(d)=<g-a,(g-a)oS^d>_lambda,
```

the mean ergodic theorem gives the Cesaro limit `beta`.  This use of Cesaro
averaging is only a selection device: if all sufficiently large `d` had
`Re C(d)<beta/2`, the Cesaro limit could not be `beta`.  Hence arbitrarily
large ordinary integers satisfy `Re C(d)>=beta/2`.

At stage `j`, one first fixes such `d_j` with `j<=d_j<L_j`.  Only then is
the graph row `m_j` taken past the convergence threshold for the fixed test
`g conjugate(g o S^(d_j))`, and also past

```text
delta_(m_j)>j max(L_j,d_j).
```

Consequently `d_j->infinity` and `d_j/delta_(m_j)->0`.  For

```text
E_j={n_i(m_j),n_i(m_j)+d_j:0<=i<r},
```

within-pair distances equal `d_j`, while cross-pair distances are at least
`delta_(m_j)-d_j`.  Thus

```text
min_(s!=t in E_j)|s-t|
 >=min(d_j,delta_(m_j)-d_j)->infinity.
```

This remains true for negative and interlaced original times; only the new
common lag is chosen positive.

The exact derivative identity is correct with the convention
`<u,v>=integral u conjugate(v)`:

```text
<H_m,U^dH_m>
 = integral product_i U^(n_i(m))(f_i U^d conjugate(f_i)) dmu
   -|a_m|^2.
```

### 1.4 Weak-null blocks and noncompact joining channels

For every fixed `psi in L2(mu)`, boundedness of `f_i` and ordinary mixing
give

```text
integral psi f_i U^d conjugate(f_i)dmu ->0.
```

Hence `b_(i,d)=f_i U^d conjugate(f_i)` is weakly null, and its scalar mean
also tends to zero.  Expanding the product after subtracting these scalar
means introduces only finitely many terms, every new term containing at
least one vanishing scalar and uniformly bounded remaining factors.  The
centered derivative top form therefore retains a nonzero real part.

For `r=3`, proper product marginals make conditional expectation from the
last two coordinates to the first a contraction
`R_lambda:L2(mu^2)->L2(mu)`.  Bounded weak-null sequences
`c_(1,d) tensor c_(2,d)` are weakly null in `L2(mu^2)`, first on simple
tensors and then by density.  If `R_lambda` were compact, their images would
converge to zero in norm, contradicting the surviving pairing with the
bounded weak-null sequence in coordinate zero.  The `r=4` grouping into two
proper coordinate pairs gives the same valid argument on
`L2(mu^2)->L2(mu^2)`.

The conclusion is only noncompactness.  The identity operator paired on an
orthonormal sequence is the elementary countermodel to any attempted next
step saying boundedness should kill such a diagonal.  R-123 does not make
that false step.

### 1.5 Arity and Bernoulli-Walsh ledger

The site count is exact.  For `r=3`, the three derivative roles occupy six
separated sites.  The two pure transversals are the original row and its
common translate; all six other one-from-each-pair transversals are still
order-three configurations.  Two derivative roles already occupy four
sites, so twofold mixing cannot be applied to them as moving blocks.  For
`r=4`, two derivative roles occupy four sites, exactly the least failed
order; the counts are two pure and fourteen mixed transversals.  No induction
hypothesis controls either doubled correlation.

The Bernoulli majority model was checked directly.  Omitting the final role
leaves the independent pad processes.  Retaining the final role while
omitting any one pad leaves that omitted iid pad as a coordinatewise one-time
pad, so the retained whole role processes are independent fair Bernoulli
processes even though `N_L` itself has temporal dependence.  In a two-time
Walsh monomial, independence of every pad bit forces the selected role set at
each time to be either empty or all roles.  Hence the only nontrivial moments
are exactly the two full-row means and their joint moment.

For `d_L->infinity`, `d_L/L->0`, the overlapping block majorities agree with
probability tending to one.  The Chebyshev plus central-binomial calculation
in R-123 proves this without a rate assumption on a dynamical system.  The
resulting covariance tends to `alpha^2`, and the finite-dimensional laws of
the majority process converge to one invariant fair sign.  Thus the limit is
nonergodic and has precisely the advertised escaping atom.  Since the
finite-stage joining changes with `L` and is not a graph joining of powers of
one fixed automorphism, it is used only as an adversarial soft-model test.

### 1.6 R-123 circularity verdict

R-123 never applies mixing to a moving vector `H_m`, never treats the
derivative blocks as fixed observables, and never promotes its Cesaro
selection to a universal ordinary limit.  The proposed paired-row lemma in
its final section is explicitly unproved.  Even if supplied, it would only
exclude a nonergodic least-order cluster.  Therefore the proved spectral
escape theorem is noncircular, while the displayed missing lemma remains a
genuine additional assertion.

## 2. Audit of R-124

### 2.1 Multiplicative domain equals deterministic common algebra

For a joining kernel and its Markov map

```text
Qg(x)=integral g(y)deta_x(y),
```

conditional variance gives pointwise

```text
Q(|g|^2)-|Qg|^2
 =E(|g(Y)-Qg(X)|^2|X).
```

Thus equality in the Schwarz inequality for the unital completely positive
map is equivalent to `g(Y)=Qg(X)` almost surely.  In the commutative domain
the two standard multiplicative-domain equalities coincide.  Conversely an
exact deterministic identity gives equality immediately.  Hence
`MD(Q)` is exactly the remote algebra common with the anchor algebra; no
spectral or joining classification theorem is being imported.

If a nontrivial common event exists, countably many translates give equal
equivariant orbit codings on one conull set.  A factor of a mixing system is
mixing.  A nontrivial mixing standard probability system has no atoms: an
atom in an ergodic system generates a finite orbit, and a nontrivial finite
orbit is not mixing.  It therefore has a half-measure event, yielding the
centered common signs used in R-124.

### 2.2 Proper-face privacy and iid density model

For a proper set `I` of remote roles, the marginal on anchor plus `I` is a
proper marginal of the full joining and hence equals `mu tensor mu^I`.
Replacing the common decoder by its equal anchor observable proves
independence from `y_I`.  Applying this to every bounded function of the
common factor proves privacy of the whole factor, not just one scalar.
Orthogonal Hoeffding decomposition under `nu=mu^s` then places every centered
factor observable in the full sector `L2_0(mu)^tensor s`.

For the density

```text
1+delta u_0 h(a_1,...,a_s),
h=product_i u_i (-1)^(<v_1,v_2>),
```

the sign `h` has zero conditional mean after any remote role is omitted.
Averaging `u_0` handles omission of the anchor.  Therefore every proper
one-time marginal is product; taking the iid time product gives every proper
process marginal product.  The construction uses identical copies of the
same alphabet and bilateral Bernoulli shift.

Under the joining, `W_t=u_(0,t)h(y_t)` are iid with mean `delta`; under the
full product they are iid with mean zero.  The ordinary strong law therefore
proves mutual singularity.  Conditioned on a fixed anchor, the remote
coordinates are independent with density
`1+delta u_(0,t)h`.  For two typical anchors, their `u_0` sequences disagree
on a density-one-half set.  Along that fixed subsequence the statistic
`u_(0,t)h` has means `delta` and `-delta` under the two conditional laws,
respectively.  A second strong-law argument proves pairwise singularity of
the conditional laws.  These separators may depend on the pair of anchors,
which is legitimate for mutual singularity and is precisely why no single
composite decoder follows.

### 2.3 Exact centered norm and scalar multiplicative domain

At one time, in bases beginning with `1,h` remotely and `1,u_0` at the
anchor, the channel maps

```text
1 |->1,       h |->delta u_0,
```

and kills the orthogonal complement.  On a finite cylinder, a tensor with
`h` at a nonempty finite set `K` is multiplied by `delta^|K|`; a tensor with
an orthogonal vector at any site is killed.  Cylinder functions are dense in
the infinite product `L2`, so the largest singular value off constants is
exactly `delta`, attained at `|K|=1`.

If `g in MD(Q_delta)`, trace preservation and the multiplicative-domain
equality give `||Q_delta g||_2=||g||_2`.  Subtracting the mean stays inside
the deterministic algebra.  The strict bound `delta<1` then forces the
centered part to vanish.  Thus `MD(Q_delta)=C1`.  This computation is an
explicit countermodel to the tempting but false assertion that pairwise
singular conditional laws force a measurable decoder.

### 2.4 Deterministic endpoint and Schmidt rank

At `delta=1`, the one-time density is supported exactly on `u_0=h`, so the
secret process is common and deterministic.  Conditional expectation shows
that the multiplicative domain is the sigma-algebra generated by this
process; the unused anchor coordinates are independent and supply no extra
common data.

For `q=2^k`, the functions

```text
e_a=sqrt(q)u_1 1_{v_1=a},
phi_a=u_2(-1)^(<a,v_2>) product_(i=3)^s u_i
```

are orthonormal centered families.  Exactly one summand survives at the
realized `v_1`, giving

```text
h=q^(-1/2)sum_(a in F_2^k)e_a tensor phi_a.
```

Hence the Schmidt rank is exactly `q` and every coefficient is
`q^(-1/2)`.  Under the deterministic joining the coefficient against the
anchor sign is the same number, not one.  Tensoring `N` copies produces rank
`q^N` with coefficients `q^(-N/2)`.  The equality case belongs to the whole
phase `h`, not to an individual Schmidt term.  Thus invocation of the typed
norm-one theorem is explicitly conditional on a rank-one factorization and
is not hidden in the Schmidt calculation.

### 2.5 Fixed rectangular decoder quantifiers and null representatives

Let `g_k` be a bounded finite algebraic tensor chosen before the graph row.
For fixed `k`, expanding
`|g_k(R_mx)-f(x)|^2` produces only fixed rectangular tests (with fixed
anchor factors), so graph convergence gives

```text
lim_m ||g_k(R_mx)-f(x)||_2^2
 =integral |g_k(y)-f(x)|^2 dlambda
 =||g_k-g||_(L2(nu))^2.
```

Thus the order is `epsilon`, then one fixed decoder, then `m->infinity`.
A slow diagonal `k=k(m)` is legitimate but produces moving decoders, not one
exact finite-stage evaluation of `g`.

For `s>=2` and nonatomic `mu`, each remote graph lies in a `nu`-null graph of
a measurable coordinate map.  A nontrivial mixing standard system is
nonatomic, so this covers the least-failed-order setting.  The countable
union of the graph supports is still null.  Modifying an `L-infinity(nu)`
representative on that union changes all graph evaluations while preserving
the same `nu` class.  Therefore the stronger expression `g(R_mx)` is not
well-defined from the limiting decoder class.  R-124 correctly restricts
finite-stage claims to fixed rectangular representatives.

### 2.6 Cross-row identity and the repaired choice order

For two rows,

```text
A_(m,l)(y_i)_i=(T^(d_i(l)-d_i(m))y_i)_i
```

satisfies the pointwise identity `A_(m,l)R_m=R_l`.  From any internally
separated row sequence one may select successively two late rows whose
`2s` remote primitive times are all separated: after fixing the first row,
every time in a later row escapes every fixed finite time.  This also forces
every signed coordinate difference `|d_i(l)-d_i(m)|` to infinity.

The required quantifier order is:

1. choose `epsilon_j`;
2. choose one finite rectangular approximation;
3. take its centered full Hoeffding projection, still a fixed finite
   rectangular function and still `L2(nu)`-close to the exact top decoder;
4. only then choose both graph rows beyond all convergence thresholds and
   cross-separated.

With this order, the projected decoder approximates the anchor sign on both
rows, and the triangle inequality plus `A_(m,l)R_m=R_l` proves (6.3).
R-124 was patched to state this order explicitly.  If projection were made
after selecting the moving singular bases, small `L2(nu)` error alone would
not control it there.

For one fixed centered top `b`, product-base correlation against the
coordinatewise power map tends to zero.  On a simple top tensor it is a
product of ordinary two-point mixing coefficients; finite sums and then all
`L2` top functions follow by density and unitarity.  This argument handles
positive and negative coordinate powers because their absolute values
escape.  It does not apply to the moving `g_j` on the moving singular base.

The Bernoulli swap stress is exact.  On
`nu_m=(R^p,R^q)_*rho`, the coordinatewise powers `(q-p,p-q)` swap the two
source coordinates, so the symmetric rank-one phase is unchanged almost
surely.  On `rho^2`, the associated four distinct Bernoulli bits have zero
correlation and equality probability one half.  The example contains a
literal collision and is not a target counterexample; it refutes only the
invalid inference from weak base convergence plus a moving identity to a
product-base identity.

### 2.7 R-124 circularity verdict

The two possible closures are kept conditional:

* a rolewise factorization of the unit decoder would produce the exact typed
  norm-one identity to which R-105 applies;
* a fixed product-law coordinate-power identity for the autonomous secret
  would satisfy the hypotheses of R-087.

Neither factorization nor product-base identity is deduced.  The actual graph
statement uses moving rectangular approximants on moving singular measures.
The noisy iid joining shows that singularity, ergodicity, proper marginals,
and pairwise fiber singularity do not force `MD(Q)!=C1`; the Hadamard endpoint
shows that nontrivial MD does not force rank one; the swap shows weak
convergence does not transport the identity.  These are abstract stress
models, not alleged off-diagonal clusters of the Bernoulli shift.

Therefore R-124 contains no hidden use of higher mixing and no circular use
of R-105 or R-087.  Its remaining two-part cyclic-origin assertion is stated
as unproved and is theorem-strength within the singular branch.

## 3. Changes made by this audit

Exactly one local clarification was made:

* `singular_secret_decoder.md`, Section 6: moved the centered full Hoeffding
  projection before the choice of `m_j,l_j`, and stated that both row
  thresholds are chosen after that fixed projection.  This repairs the only
  place where the written order could otherwise suggest using small
  `L2(nu)` error uniformly on already chosen singular graph measures.

No change was made to R-123.  No displayed constant, separation estimate,
Markov norm, singularity claim, Schmidt coefficient, or Walsh moment was
found false.

## 4. Final classification

* R-123's strongest proved lemma is strictly weaker than the conjecture: it
  supplies spectral escape and a separated doubled-row derivative only when
  the cluster is nonergodic.  Its proposed paired-row vanishing is unproved.
* R-124's abstract theorems and countermodels are complete.  Its missing
  cyclic-origin statement would close the ergodic singular branch and is not
  supplied by the audited arguments.
* The two routes are complementary but do not combine into an induction from
  order `r-1` to order `r`: the ergodic/nonergodic dichotomy still leaves an
  unproved origin-sensitive assertion in each branch.

This audit therefore validates the local results and their stated limits; it
does not upgrade either note into a proof of unrestricted multiple mixing.
