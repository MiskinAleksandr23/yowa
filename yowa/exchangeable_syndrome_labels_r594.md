# R-594: Ramsey-exchangeable syndrome labels and the moving-code wall

**Status:** completed/registered no-go with an exact process-valued
extraction theorem (2026-07-15 UTC).

## 0. Verdict

Let `K={-1,1}^Z`, let `X` be one fixed stationary mixing fair sign
process, and write

```text
phi(a)=E chi_a(X),                  a in F_2[u,u^(-1)].
```

Assume

```text
phi(a)>=0 for every a,              phi(1)=0,
Y_m=Phi_(P_m)X,                     phi(P_m)>=rho>0,              (0.1)
```

where the `P_m` have one fixed weight and their supports are internally
separated.  There is a completely legal process-label compactness
statement.  One can retain labels `n_1<n_2<...` and obtain laws `lambda_k`
on `K^k` such that

```text
for every k and epsilon>0 there is J such that
d_w(Law(Y_(n_j1),...,Y_(n_jk)),lambda_k)<epsilon       (0.2)
whenever J<=j_1<...<j_k.
```

The physical retained family is only **asymptotically order-spreadable**.
The projective limit supplied by (0.2) is genuinely spreadable.  The
standard Ryll--Nardzewski sequence theorem then makes that limit
exchangeable.  Thus there is an exchangeable sequence of complete stationary
row processes `(Z_i)` whose finite laws are the `lambda_k`.

De Finetti gives a random probability measure `Theta` on `K`, with the
rows iid conditional on `Theta`.  If `S` is the time shift and

```text
V(theta)=S_*theta,
```

then the exact time statement is

```text
Theta(Dz)=V(Theta(z)),               V_*Law(Theta)=Law(Theta),    (0.3)
```

where `D` shifts every row.  It is **not** automatic that
`V(Theta)=Theta` almost surely.  The label tail is globally invariant under
time, but it can carry a nontrivial stationary or mixing time action.

The limit inherits more than its one-site bias.  With

```text
theta_hat(a)=integral chi_a(z)dtheta(z),
```

for every list of Laurent characters `a_1,...,a_k`, tested on distinct
labels,

```text
E product_(i=1)^k Theta_hat(a_i)
 =lim phi(sum_i P_(m_i)a_i)>=0,                       (0.4)
E Theta_hat(1)=b>=rho.                               (0.5)
```

The limit therefore has a globally nonnegative mixed Walsh moment table.
These are annealed constraints; they do not say
`Theta_hat(a)>=0` pointwise, nor do they give a pointwise conditional bias.

Internal separation has one further exact shadow.  A cluster `Gamma` of
the root-role processes has the appropriate product proper faces, to the
orders for which the source is mixing, and

```text
E Theta = Law(Z_1)=multiplication_* Gamma.            (0.6)
```

At a least failed order `r`, every proper face of `Gamma` is product.  This
still constrains only the barycenter of `Theta`, not its distribution.

The finite Laurent code gives no additional undecorated closed constraint.
For every physical finite catalogue, with `g=gcd(P_(m_1),...,P_(m_k))`,

```text
h(Y_(m_1),...,Y_(m_k))=h(X),                          (0.7)
Phi_(P_mi)Y_(m_j)=Phi_(P_mj)Y_(m_i).                 (0.8)
```

But the quotient maps, Bezout inverse, syzygies, and their radii move with
the labels.  Local weak convergence does not retain (0.8) as an operation
on the `Z_i`, and entropy upper semicontinuity points in the wrong
direction:

```text
h(lambda_k)>=limsup h(physical k-row law)=h(X).        (0.9)
```

Cross outputs can be added as decorated coordinates; then equality of the
two decorated names survives.  What does not survive is the assertion that
the decoration is obtained from a limiting row by one fixed Laurent map.

The stresses separate all quantifiers.

* Far shifts of one biased Bernoulli stream give an exact entropy jump from
  one stream of rate `h` to `k` independent streams of rate `kh`.
* Superlacunary two-tap filters give `Z_i=A B_i`; their directing law
  `Theta_A` evolves to `Theta_(SA)` and has positive conditional entropy.
  These two stresses use one fixed mixing source and have `phi>=0` and
  persistent bias, but deliberately violate fairness.
* A flat ideal mixture is fair, has `phi>=0`, fixed-weight internally
  separated filters, proper-row vanishing, and persistent bias under one
  fixed law.  Its directing measure has a fixed invariant phase, exactly
  because the source is nonergodic and nonmixing.
* A positive finite-range Gibbs law realizes every finite Frobenius prefix
  with fairness, mixing, `phi>=0`, and large bias.  The law and its range
  change with the prefix.
* An abstract noisy-parity label array realizes (0.3)--(0.5) with a mixing
  time action on a nonconstant directing tail and positive conditional
  entropy, but has no one-source Laurent-code provenance.

No stress has all hypotheses of the target.  Conversely, Ramsey compactness
does not manufacture the missing fixed factor from a hypothetical target.
A nonconstant `V`-invariant phase in the limit would still require a strong
pullback to the original source; weak convergence of moving empirical
measures is not such a pullback.  There is therefore no order descent.

---

## 1. Conventions and the exact metric extraction

Write a sign process as `x_t=(-1)^(xi_t)`.  For a Laurent polynomial

```text
p=sum_(s in supp p)u^s
```

put

```text
(Phi_p x)_t=product_(s in supp p)x_(t+s),
chi_a(Phi_p x)=chi_(pa)(x).                           (1.1)
```

Polynomial addition is multiplication of sign characters and polynomial
multiplication is composition of cellular maps.

Give `K` the explicit compact metric

```text
d_K(x,y)=sum_(t in Z) 2^(-|t|-2) 1_[x_t!=y_t].       (1.2)
```

For each `k`, give `Prob(K^k)` the bounded-Lipschitz metric `d_k`.  It is a
compact metric space.  The following lemma records all quantifiers which
are sometimes hidden under the word “Ramsey.”

### Lemma 1.1 (metric Ramsey diagonal)

For every sequence of `K`-valued random variables `(Y_m)`, there are
strictly increasing integers `(n_j)` and laws `lambda_k in Prob(K^k)` such
that (0.2) holds simultaneously for all `k`.

#### Proof

For every `s>=1` and `1<=k<=s`, cover `Prob(K^k)` by finitely many sets of
`d_k`-diameter at most `2^(-s)`.  Color each increasing `k`-subset
`{i_1<...<i_k}` by the first cover set containing
`Law(Y_(i_1),...,Y_(i_k))`.

Starting from an infinite set `I_(s-1)`, apply the infinite finite-color
Ramsey theorem successively for `k=1,...,s`.  This gives an infinite
`I_s subset I_(s-1)` homogeneous for all the stage-`s` colorings.  Choose
`n_s in I_s` larger than `n_(s-1)`, while choosing all later `n_j` from
`I_s`.  Thus, for fixed `k<=s`, any two retained increasing `k`-tuples whose
label positions are at least `s` have laws within `2^(-s)`.

For fixed `k` these tail laws are Cauchy, hence converge to a unique
`lambda_k`; the preceding diameter bound gives exactly (0.2).  Projection
of an increasing `(k+1)`-tuple to any increasing `k`-subtuple proves all
projective consistency identities.  QED.

The conclusion before taking the projective limit is not finite-label
exchangeability.  It compares only increasing tuples in the tail.  Let
`Lambda` be the Kolmogorov extension of the consistent `lambda_k`.  Its law
is invariant under every increasing injection of `N`, so it is
spreadable.

### Theorem 1.2 (Ryll--Nardzewski, imported sequence theorem)

Let `E` be a standard Borel space and let `(Z_i)_(i>=1)` be an `E`-valued
random sequence on an arbitrary probability space.  If, for every
strictly increasing map `f:N->N`,

```text
Law((Z_(f(i)))_(i>=1))=Law((Z_i)_(i>=1)),             (1.3)
```

then the law is invariant under every finite permutation of `N`; that is,
the sequence is exchangeable.

This is the classical Ryll--Nardzewski theorem for sequences, used here as
a standard probability theorem.  No array or partial-exchangeability
variant is being imported.  For orientation, its usual proof first reduces
to a countable determining algebra, averages increasing-tuple tests over
ordered U-statistics, and uses reverse-martingale/conditional-expectation
identities to show that their values are permutation symmetric; a monotone
class then gives the stated Borel result.  Merely invoking the mean ergodic
theorem without those conditional-expectation identities would not by
itself be a proof, so no such shortcut is claimed here.

The hypothesis (1.3) holds for the Kolmogorov law constructed after Lemma
1.1, by its arbitrary increasing-subtuple consistency.  The theorem is
special to one-dimensional sequences; order-spreadability of more general
arrays must not be silently promoted to the relevant separate or joint
exchangeability.

Every physical finite tuple of syndrome rows is invariant under the
diagonal time shift, because every `Phi_p` commutes with `S`.  This
invariance is closed under weak convergence.  Hence `Lambda` is both
label-exchangeable and diagonally time-stationary.

## 2. De Finetti and the time action on the tail

De Finetti on the standard Borel row space `K` supplies a random
`Theta in Prob(K)` such that

```text
Law((Z_i)_i | Theta)=Theta^tensor-infinity.            (2.1)
```

Canonically, for a countable convergence-determining family `(f_l)` on
`K`,

```text
Theta(f_l)=lim_(N->infinity) N^(-1)sum_(i=1)^N f_l(Z_i)
                                                               (2.2)
```

simultaneously almost surely.  Thus `sigma(Theta)` is the exchangeable
sigma-field and also the remote label tail modulo completion.

Let

```text
D(z_1,z_2,...)=(Sz_1,Sz_2,...),       V(theta)=S_*theta. (2.3)
```

Applying (2.2) to `f_l o S` proves pointwise

```text
Theta(Dz)=V(Theta(z)).                                 (2.4)
```

Diagonal stationarity therefore proves only

```text
V_*zeta=zeta,                   zeta=Law(Theta).       (2.5)
```

The tail sigma-field is mapped to itself by `D`, but a tail coordinate can
move inside it.  There are three different statements:

```text
zeta is V-invariant;                                  automatic
VTheta=Theta almost surely;                           extra
Theta is a fixed factor of the original X-system.     much stronger. (2.6)
```

Neither implication from the first line to a later line is valid.  Mixing
of the original source does not repair this: the `Z`-array is a local weak
limit of moving factor maps, not a fixed factor.  Mixing and ergodicity are
not closed under such limits.

One can see the missing pullback directly.  For the retained physical
labels define

```text
Theta_N(x)=N^(-1)sum_(i=1)^N delta_(Phi_(P_(n_i))x).  (2.7)
```

Each `Theta_N` is measurable on the original system and exactly equivariant,

```text
Theta_N(Sx)=V(Theta_N(x)).                             (2.8)
```

Ramsey/de Finetti identifies subsequential **laws** of (2.7); it gives no
convergence in probability or `L2` to a common measurable map.  Even such
strong convergence would initially give an equivariant mixing factor,
not a fixed invariant random variable.  A descent would need a nonconstant
`V`-invariant scalar of the limit and a strong original-source pullback of
that scalar.

## 3. What positivity, bias, and internal separation retain

For a finite set `a subset Z`, write the corresponding Laurent polynomial
also as `a`, and set `chi_a(z)=product_(t in a)z_t`.  For distinct physical
labels,

```text
E product_(i=1)^k chi_(a_i)(Y_(m_i))
 =phi(sum_(i=1)^k P_(m_i)a_i)>=0.                    (3.1)
```

Characters are continuous local tests on `K^k`.  Passing through (0.2) and
then conditioning with (2.1) gives the full inherited moment ledger

```text
E_zeta product_(i=1)^k Theta_hat(a_i)>=0              (3.2)
```

for every `k` and every Laurent list `a_1,...,a_k`.  Repetitions inside one
row are combined by Laurent addition before applying (3.2).  Thinning once
more makes `phi(P_(n_j))` converge to some `b in [rho,1]`, and

```text
E_zeta Theta_hat(1)=b.                                (3.3)
```

Important invalid strengthenings are

```text
Theta_hat(a)>=0 almost surely,
Theta_hat(1)>=rho almost surely,
Theta is supported on stationary laws.               (3.4)
```

Raw nonnegative moments in (3.2) do not imply any of (3.4).

Now suppose

```text
P_m=sum_(q=1)^r u^(s_(m,q)),
min_(q!=q')|s_(m,q)-s_(m,q')|->infinity.              (3.5)
```

After a subsequence the root-role laws

```text
Gamma_m=Law(S^(s_(m,1))X,...,S^(s_(m,r))X)           (3.6)
```

converge to a stationary joining `Gamma` on `K^r`.  Ordinary mixing gives
product two-role marginals.  If the source mixes through order `l`, every
face of size at most `l` is product; in the least-failed-order application,
every proper face is product.  With `M(x_1,...,x_r)=product_q x_q`
coordinatewise,

```text
bar theta:=integral theta dzeta(theta)
          =Law(Z_1)=M_*Gamma.                         (3.7)
```

This is the entire universal consequence of the proper-face root ledger
for the directing law.  It does not disintegrate face independence over
`Theta`.

Indeed, take any stationary row law `L` whose Walsh coefficients are all
nonnegative.  Both

```text
zeta_iid=delta_L,
zeta_same=Law(delta_Z),             Z distributed as L,          (3.8)
```

have barycenter `L`, satisfy all mixed nonnegativity tests (3.2), and have
the same bias.  The first gives iid label rows with conditional entropy
`h(L)`; the second gives identical label rows with conditional entropy
zero.  In the second model the directing point mass evolves as
`delta_Z -> delta_(SZ)`.  Thus even barycenter plus global positivity does
not decide the tail, the conditional entropy, or the existence of a fixed
phase.  Cross-label one-source origin is the missing datum.

## 4. The exact finite code and what fails to close

Fix physical labels `m_1,...,m_k` and put

```text
g=gcd(P_(m_1),...,P_(m_k)),       P_(m_i)=gq_i.       (4.1)
```

The R-592 code theorem gives

```text
ker(x |->(Phi_(P_mi)x)_i)=ker Phi_g,                  (4.2)
z |->(Phi_(q_1)z,...,Phi_(q_k)z)                     (4.3)
```

with (4.3) injective and possessing a finite-radius Bezout inverse on its
image.  Nonzero one-dimensional Laurent maps have finite fibers, so for
every stationary source

```text
h(Y_(m_i):i in I)=h(X)       for every nonempty I.    (4.4)
```

The exact cross-syzygies are

```text
Phi_(P_mi)Y_(m_j)=Phi_(P_mj)Y_(m_i)
                 =Phi_(P_mi P_mj)X.                  (4.5)
```

No fixed map occurs in (4.5) when `m_i,m_j` move down the Ramsey tail.
For a fixed time window, evaluating its left side asks for coordinates of
`Y_(m_j)` at the moving support of `P_(m_i)`.  This is not a continuous
local test in the topology used in Lemma 1.1.

There is a precise decorated statement.  For each physical pair add two
coordinates

```text
L_(ij)=Phi_(P_mi)Y_(m_j),       R_(ij)=Phi_(P_mj)Y_(m_i). (4.6)
```

They lie on the closed diagonal `L_(ij)=R_(ij)`.  A simultaneous marked
Ramsey extraction therefore retains one cross variable `W_(ij)` bearing
two equal names.  But it does not retain either graph assertion

```text
W_(ij)=Phi_q Z_j,             W_(ij)=Phi_q' Z_i       (4.7)
```

for fixed Laurent `q,q'`.  Higher operation trees similarly retain formal
equalities while acquiring new latent coordinates at every escaping subset
sum.  Equality of decorated names is strictly weaker than operational
closure.

The same issue affects the gcd code.  Exact polynomials are a countable
discrete set, not a compact family of bounded-radius maps.  A stable fixed
tail gcd `g` does give the fixed mixing syndrome `W=Phi_gX` and moving
quotients `Y_m=Phi_(q_m)W`; it does not identify `Theta` as a fixed phase of
`W`.  If a nonzero fixed Laurent family `q_i` really survived in a connected
limit graph with

```text
Phi_(q_i)Z_j=Phi_(q_j)Z_i,                            (4.8)
```

conditional independence would make every `(Phi_(q_i))_*Theta` a common
point mass.  The conditional row entropy would be zero; unit gcd would make
`Theta` itself a point mass.  This useful rigidity theorem applies only
after (4.8) is established with fixed operations.  The moving identities
(4.5) do not establish it.

## 5. Entropy semicontinuity and the conditional ledger

For stationary laws on a finite-alphabet full shift, entropy rate is upper
semicontinuous:

```text
mu_n ->mu locally       implies       h(mu)>=limsup_n h(mu_n). (5.1)
```

Thus (4.4) yields only (0.9).  It gives no uniform upper bound on
`h(lambda_k)`.  In a finite window the standard filter estimate has a
boundary proportional to the filter span.  Ramsey first sends the span to
infinity and only afterwards sends the entropy window to infinity, so this
boundary is uncontrolled.

The exchangeable tail `E=sigma(Theta)` is globally `D`-invariant.  Conditional
iid gives, exactly for every time length `N`,

```text
H((Z_1,...,Z_k)_[0,N) | E)
 =k H(Z_1[0,N) | E).                                 (5.2)
```

Because `zeta` is `V`-invariant, the averaged conditional block entropies
are subadditive.  Hence the relative rate

```text
h_rel=lim_N N^(-1) E_zeta H(theta_[0,N))             (5.3)
```

exists even when an individual `theta` is not stationary, and

```text
h_D(Z_1,...,Z_k | E)=k h_rel,
h(lambda_k)>=k h_rel.                                 (5.4)
```

If the physical one-stream cap `h(lambda_k)<=h(X)` passed for all `k`,
(5.4) would force `h_rel=0`.  Equation (5.1) is exactly why that tempting
argument is invalid.  The image code itself changes with `k` and the tail
labels; its deterministic codimension can escape every fixed window.

## 6. Bernoulli far-shift and far-filter stresses

Let `X_t` be iid signs of mean `beta in (0,1)` and set

```text
h_beta=H_2((1+beta)/2).                               (6.1)
```

Then `phi(a)=beta^wt(a)>=0`.  This is one fixed mixing-of-all-orders source,
but it is not fair.

### 6.1 Exact `h -> kh` under far monomial shifts

Take `P_m=u^(N_m)` with all differences `|N_i-N_j|` escaping in retained
tails.  Every physical finite tuple consists of time shifts of the same
complete path and has entropy rate `h_beta`.  On every fixed label/time
window the source coordinate sets become disjoint, so

```text
(Y_(m_1),...,Y_(m_k)) -> (Z_1,...,Z_k),
Z_i iid with law Law(X),                              (6.2)
h(physical tuple)=h_beta,       h(lambda_k)=k h_beta. (6.3)
```

This is the exact entropy jump prohibited by the false use of (4.4).
It has one fixed mixing source, `phi>=0`, and persistent bias `beta`, but
has weight one and violates source fairness.

The same mechanism with mutually dissociated internally separated
weight-`r` supports makes the limit rows iid Bernoulli signs of mean
`beta^r`; its limiting entropy is `k H_2((1+beta^r)/2)`, while every physical
catalogue still has rate `h_beta`.  It meets fixed weight and internal
separation, but still deliberately misses fairness.

### 6.2 A nonconstant directing law which evolves

Choose a superincreasing sequence, for example `N_m=3^(3^m)`, and

```text
P_m=1+u^(N_m).                                        (6.4)
```

All nonzero signed subset sums of a retained tail escape.  The process-row
limit is

```text
Z_i=A B_i,                                            (6.5)
```

where `A,B_1,B_2,...` are iid copies of the biased Bernoulli process.
For every finite set `F subset [k] times Z`, put

```text
c_t=|{i:(i,t) in F}|,
o(F)=|{t:c_t is odd}|.
```

Then all finite label/time Walsh moments are exactly

```text
E product_((i,t) in F) Z_i(t)=beta^(|F|+o(F))>=0.     (6.6)
```

This is also the eventual prelimit Hamming-weight formula for
`phi(sum_i P_(m_i)a_i)`: every selected cell contributes a distinct remote
coordinate and the common base coordinate at time `t` survives precisely
when `c_t` is odd.

The directing measure is

```text
Theta_A=Law(A B | A).                                 (6.7)
```

It is nonconstant because the empirical label mean at coordinate `t` is
`beta A_t`.  Its time action is

```text
V(Theta_A)=Theta_(SA),                                (6.8)
```

so `Law(Theta_A)` is stationary and indeed Bernoulli under `V`, while
`Theta_A` is not fixed.  Conditional row entropy is exactly `h_beta`, and

```text
h(lambda_k)=(k+1)h_beta-H(A_0 | A_0B_(1,0),...,A_0B_(k,0))
             >=k h_beta.                             (6.9)
```

The processes are iid over time, so the one-site formula is the entropy
rate formula.  The residual conditional entropy in (6.9) tends to zero as
`k->infinity`.

The cross polynomial has four subset-sum sites.  Its decorated limit is

```text
W_(ij)=A B_i B_j C_(ij),                              (6.10)
```

where `C_(ij)` is a fresh biased Bernoulli process.  Thus both names in
(4.6) remain equal, but `W_(ij)` is not a fixed local operation on
`Z_i,Z_j`.  This is the decisive moving-graph stress.

Neither Bernoulli construction is a counterexample to the target.  For a
fair Bernoulli source `beta=0`, every nonzero filter coefficient is zero.
More generally, a mixing-of-all-orders fair source makes every fixed-weight
internally separated coefficient tend to zero.  Producing the stipulated
persistent bias from one fair merely mixing source is the original
multiple-mixing obstruction, not a stress one may assume.

## 7. Fair, Gibbs, and abstract stresses

### 7.1 Flat ideal: a fixed phase paid for by nonmixing

Let

```text
d=1+u+u^2,       H=ker Phi_d,
nu_alpha=(1-alpha) m_Haar + alpha eta_H,      0<alpha<1, (7.1)
```

where `m_Haar` is fair Bernoulli Haar measure on the full shift and
`eta_H` is Haar measure on the finite algebraic subgroup `H`.  Its Fourier
transform is

```text
nu_hat(0)=1,
nu_hat(q)=alpha  if q is nonzero and q in (d),
nu_hat(q)=0      otherwise.                           (7.2)
```

Thus the process is fair and all Fourier coefficients are nonnegative.
For

```text
P_m=d(u^(2^m))=d^(2^m)
   =1+u^(2^m)+u^(2^(m+1)),                            (7.3)
```

the weight is three, internal gaps escape, every top bias equals `alpha`,
and every nonempty proper subrow coefficient is zero.

On the Haar component, bounded label/time windows of the outputs become
independent fair rows: distinct `d`-adic valuations prevent a bounded
coefficient syzygy.  On the `H` component every output is the all-plus row.
Consequently

```text
Theta = m_Haar with probability 1-alpha,
Theta = delta_(all-plus) with probability alpha.     (7.4)
```

Both values in (7.4) are fixed by `V`; the component label is a genuine
invariant phase.  The source is a nonergodic mixture and is not mixing.
Its physical finite catalogues have entropy rate `(1-alpha)log 2`, while
the `k`-label limit has entropy rate `(1-alpha)k log 2`, another exact code
escape.

### 7.2 Every finite Gibbs prefix, but no one source

For a finite tail of (7.3), all interactions have a common nonunit ideal.
Relative to fair Haar, put a positive finite-range interaction on every
translate of every selected `P_m`:

```text
dmu_(M,K,lambda)/dm_Haar
 proportional exp(lambda sum_(m=M)^(M+K-1) sum_t chi_(u^tP_m)). (7.5)
```

The positive expansion

```text
exp(lambda chi)=cosh(lambda)(1+tanh(lambda)chi)        (7.6)
```

makes every Fourier coefficient nonnegative.  The common nonunit ideal
keeps coordinate characters out of the expansion, hence gives exact
fairness.  Strictly positive finite-range transfer weights give a mixing
Markov/Gibbs process, and increasing `lambda` makes all selected
interaction means uniformly large.

This realizes every finite Ramsey and finite-code demand.  The process,
interaction range, and Markov state space change with `(M,K)`.  A compact
limit can retain the coefficients while losing mixing, as (7.1) illustrates.
Finite feasibility is not one fixed infinite source.

### 7.3 Abstract noisy-parity labels

Let `A` be an iid sign process of mean `a in (0,1)` and let `B_i` be iid
sign processes of mean `b in (0,1)`, independent of `A`.  Set

```text
Z_i=A B_i.                                            (7.7)
```

This is label-exchangeable and diagonally stationary.  Its directing tail
is `Theta_A=Law(AB|A)`, the `V`-action is Bernoulli, its annealed bias is
`ab`, its conditional row entropy is `H_2((1+b)/2)>0`, and for every finite
cell set `F`,

```text
E product_F Z_i(t)=a^o(F)b^|F|>=0.                   (7.8)
```

Thus stationarity, exchangeability, evolving directing law, persistent
bias, and the complete nonnegative moment ledger coexist with no fixed
time-invariant phase.  This array is not asserted to be
`(Phi_(P_m)X)_m` for one fair mixing sign process.  In particular its
finite label entropy grows linearly and it has no moving Bezout/code origin.
It proves that the abstract de Finetti package cannot supply that origin.

## 8. Exact obstruction and redirect

The route would close if one could prove at least one of the following from
the one-source hypotheses.

1. **Fixed operational closure:** after thinning, nonzero bounded-radius
   Laurent maps satisfy a connected identity such as (4.8).
2. **Uniform entropy closure:** the physical one-stream upper bound survives
   the moving-radius local limit for all label counts.
3. **Strong phase pullback:** a nonconstant `V`-invariant scalar of `Theta`
   is the probability/`L2` limit of fixed-source measurable variables.
4. **Quenched proper-face descent:** the proper-product root faces
   disintegrate over `Theta`, rather than merely determining its barycenter.

Ramsey, de Finetti, global Fourier positivity, internal separation, gcds,
Bezout identities, and KS entropy provide none of these.  Bernoulli far
filters refute the first two for arbitrary nonfair sources; the abstract
array refutes the inference from moment constraints; the flat/Gibbs pair
shows exactly where a fixed invariant phase or loss of mixing can enter.

The remaining assertion is consequently the original theorem-strength
one-transformation statement: a fixed fair mixing source with the whole
infinite persistent separated spectrum must force one of the four forms of
closure above.  It is not proved here.  No unrestricted order descent is
claimed.

## 9. Verification artifact

`verify_r594_exchangeable_syndrome_labels.py` checks finite exact versions
of:

1. nested finite Ramsey color thinning and the increasing-tuple quantifier;
2. all finite label/time moment formulas for the Bernoulli common-root
   limit and the abstract noisy-parity array;
3. the exact far-shift `h -> kh` entropy jump and the common-root conditional
   entropy identity;
4. moving cross-polynomial subset-sum noise and fixed-stage syzygy equality;
5. physical one-stream versus locally independent syndrome ranks;
6. the flat-ideal Fourier plateau, fairness, Frobenius filters, and local
   label independence on the Haar component;
7. a positive finite cyclic Gibbs prefix with stationarity, fairness,
   nonnegative Fourier transform, and positive selected biases.

Run:

```text
python3 verify_r594_exchangeable_syndrome_labels.py
```

It prints

```text
R-594 exchangeable syndrome-label ledgers: PASS
```

No web search was used.
