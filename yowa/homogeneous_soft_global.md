# R-148: homogeneous soft parity, response states, and oriented complements

## 0. Scope and outcome

Assume that `r>=3` is a least failed order.  After R-141 we may work with
one mixing automorphism `T`, one fair sign

```text
G:X->{-1,1},                 integral G dmu=0,             (0.1)
```

and binary Laurent rows

```text
p_m=sum_(a in A_m)u^a,       |A_m|=r,
gap(A_m)->infinity,          muhat(p_m)->rho!=0.            (0.2)
```

Here

```text
chi_q=product_(a in supp(q)) G o T^a,
muhat(q)=integral chi_q dmu,                               (0.3)
```

and every nonempty proper subcheck of `p_m` tends to zero.

This note attacks the remaining common-process problem using the full
positive-definite Laurent state, simultaneous translated constraints,
tail gcds, Frobenius products, and the self-dependent shifts licensed by
strong convergence.  The following exact statements survive.

1. R-141 actually gives a stronger rank-one tensor limit: in its notation
   every assignment coefficient except the identity assignment tends to
   zero.  With a separate parameter vector in every slot, the complete
   limiting multilinear form is

   ```text
   c product_i z_i^(i).                                    (0.4)
   ```

   This is not by itself an off-diagonal rigidity statement.  An explicit
   iid-in-time proper-product self-joining realizes exactly (0.4).
2. Every subsequential family `(p_m)` defines a **response state**

   ```text
   nuhat(q)=lim_m muhat(qp_m)                              (0.5)
   ```

   on the entire Laurent group.  It is positive definite, stationary, and
   is the local weak limit of finite-to-one cellular factors of the one
   common process.  For every fixed `q`, the pair
   `(muhat(q),nuhat(q))` satisfies an exact `r`-bit probability interval.
   In particular all cross-scale grid coefficients `muhat(p_jp_m)` obey
   simultaneous positivity constraints which are absent from a list of
   unrelated one-filter laws.
3. Tail gcd and Bezout algebra alone cannot turn (0.2) into a nonzero
   binomial coefficient.  A single stationary fair-sign process has
   `muhat(1+u^n)=0` for every `n!=0` and

   ```text
   muhat(1+u^(2^k)+u^(2^(k+1)))=1/32                    (0.6)
   ```

   for every `k`, although these trinomials form the Frobenius divisibility
   chain `(1+u+u^2)^(2^k)`.  The process has an invariant toral parameter
   and hence is not mixing.  Thus full transformation mixing, not lamp
   positivity, stationarity, coordinate-pair independence, gcd, or
   Frobenius compatibility separately, must be used in any propagation.
4. There is a new exact oriented-complement ledger.  Reroot one row at all
   of its sites and apply the literal difference shifts.  The resulting
   `r-1` aligned complement signs tend jointly to iid fair signs, while
   their full product is exactly the anchor sign when `r` is even and the
   remote complement when `r` is odd.  After adjoining the remaining
   complement, the transformed `r`-tuple has top coefficient `rho` for
   even `r`, but has deterministic top parity `+1` for odd `r`.

The last identity is peculiar to one homogeneous process and literal
integer rerooting.  It also audits the hoped-for strong-decoder descent:
these canonical shifts, which cancel all but two endpoints, simultaneously move
the anchor signal into the **full** transformed parity.  Every proper
transformed moment is already killed by lower-order mixing, so no
`<r`-order contradiction results.

The strongest new invariant is therefore the response state together with
the oriented-complement identities (Sections 3 and 7).  It is strictly
weaker than the desired conclusion: the toral model satisfies their scalar
Fourier consequences, the Reed--Muller/Ledrappier towers satisfy the finite
response diagrams, and the R-134 mixing Markov models approximate every
fixed finite portion.  A closing theorem would have to force one fixed
binomial coefficient from the **infinite response tower in one fixed
mixing process**.  No flat-ideal closure or bounded certificate is assumed
below.

All Laurent exponents are arbitrary integers.  Multiplication by a common
monomial handles every normalization, so negative and interlaced original
times cause no change.

---

## 1. The full coefficient collapse hidden in R-141

Use the notation of R-141.  Thus `S={s_0,...,s_(r-1)}` is a subset of
`Z/LZ` with trivial translation stabilizer, the ambient measure on `X^L`
is the product measure, and

```text
F_z(x)=sum_j z_j u_j(x_(s_j)),
N_i(m)=Ln_i(m)+s_i.                                        (1.1)
```

The original proof only needed the coefficient of
`z_0...z_(r-1)`.  The same track calculation treats every assignment.

### Proposition 1.1 (identity is the only surviving assignment)

Let `z^(0),...,z^(r-1)` be fixed real parameter vectors and put

```text
P_m(z^(0),...,z^(r-1))
 =integral product_i U_C^(N_i(m)) F_(z^(i)) dmu^L.        (1.2)
```

If the original typed coefficient tends to `c!=0`, then

```text
P_m(z^(0),...,z^(r-1))
 -> c product_(i=0)^(r-1) z_i^(i).                       (1.3)
```

In particular, with the same vector in every slot,

```text
P_m(z)->c z_0...z_(r-1).                                  (1.4)
```

#### Proof

An expansion term is indexed by an arbitrary map

```text
alpha:{0,...,r-1}->{0,...,r-1}.                          (1.5)
```

The factor selected in slot `i` lies, up to the fixed wrap correction of
R-141, on source track

```text
k_i=s_(alpha(i))-s_i mod L.                              (1.6)
```

Product measure factors the term over the level sets of `i|->k_i`.  If
there is more than one level set, every one has cardinality below `r`.
Within each level set the times remain pairwise separated after fixed wrap
offsets.  Mixing at the already known lower order sends its correlation to
the product of the centered means, hence to zero.  Therefore the whole
assignment term tends to zero.

If all `k_i` equal one value `k`, then

```text
s_(alpha(i))=s_i+k.                                      (1.7)
```

The right side is injective in `i`; hence `alpha` is a permutation and
`S+k=S`.  The trivial stabilizer gives `k=0`, and distinctness of the
`s_i` gives `alpha(i)=i` for every `i`.  This identity assignment is the
original typed correlation and has coefficient
`product_i z_i^(i)`.  It tends to (1.3).  QED.

The argument is coefficientwise and finite.  No extra subsequence and no
moving parameter vector is used.

### Corollary 1.2 (simultaneous sign rounding)

On the domain `sum_j|z_j|<=1`, one has `|F_z|<=1`.  Append an independent
iid uniform process and define the threshold sign `G_z` with conditional
mean `F_z`.  Since the physical row times are distinct, for every fixed
choice of parameter vectors

```text
integral product_i U_R^(N_i(m))G_(z^(i))
 ->c product_i z_i^(i).                                  (1.8)
```

This follows by conditional independence of the distinct threshold-noise
coordinates exactly at every stage.

---

## 2. The rank-one tensor constraint has a static Bernoulli model

The stronger conclusion (1.3) is useful only if it is coupled to graphical
origin across several scales.  It is not a contradiction at the level of
one limiting joining.

### Proposition 2.1 (static realization of the whole tensor)

Fix `|c|<=1`.  At each time independently, generate an `r` by `r` array of
fair signs

```text
(A_(i,j):0<=i,j<r)                                      (2.1)
```

with density, relative to the uniform law,

```text
1+c product_i A_(i,i).                                  (2.2)
```

Let role `i` observe the vector `A_i=(A_(i,0),...,A_(i,r-1))`.  Then every
proper role marginal is product Bernoulli, and for

```text
f_z(A_i)=sum_j z_j A_(i,j)                              (2.3)
```

one has

```text
E product_i f_(z^(i))(A_i)=c product_i z_i^(i).         (2.4)
```

#### Proof

Summing (2.2) over any omitted role kills the parity perturbation, proving
proper-role productness.  Expand (2.3).  Under the uniform part every term
has zero expectation.  Against the perturbation in (2.2), a monomial has
nonzero expectation only when role `i` selected its diagonal coordinate
`A_(i,i)` for every `i`; that term contributes (2.4).  QED.

The diagonal shift on the iid time product is Bernoulli and mixing of all
orders.  Thus positivity, diagonal mixing of the limiting joining, proper
process marginals, and the complete tensor (1.3) do not distinguish an
off-diagonal cluster.  The model is not claimed to be such a cluster; it
identifies exactly the extra origin statement still required.

---

## 3. A response state on the entire Laurent group

Let `Omega={-1,1}^Z` be the stationary `G`-name factor and retain the
notation `muhat` from (0.3).  Mixing of `T` gives the fixed-lamp cluster
law

```text
muhat(q+u^n s)->muhat(q)muhat(s)                       (3.1)
```

for fixed Laurent polynomials `q,s` as `|n|->infinity`.

Pass to a subsequence such that the following limit exists for every
`q in F_2[u,u^(-1)]`:

```text
nuhat(q)=lim_m muhat(qp_m).                             (3.2)
```

This is a countable diagonal extraction.

### Theorem 3.1 (common-process response state)

The function `nuhat` is the Fourier transform of a stationary probability
measure `nu` on `{-1,1}^Z`.  More precisely:

1. `nuhat(0)=1`, `nuhat(u^tq)=nuhat(q)`, and `nuhat` is positive definite
   on the additive Laurent group.
2. If `nu_m=(Phi_(p_m))_*mu`, where `Phi_p` is the binary cellular filter,
   then `nu_m->nu` locally weakly and

   ```text
   h(nu_m)=h(mu),             h(nu)>=h(mu).              (3.3)
   ```

3. For every fixed Laurent polynomial `q`, let

   ```text
   Z_i^(m,q)=chi_(u^(a_i(m))q),       a_i(m) in A_m.     (3.4)
   ```

   Every proper joint moment of the `r` signs tends to the corresponding
   product moment:

   ```text
   E product_(i in J)Z_i^(m,q)->muhat(q)^|J|
                    for J proper,                       (3.5)
   ```

   while their full moment tends to `nuhat(q)`.
4. Fixed cellular filters commute with response limits:

   ```text
   (Phi_q)_*nu=lim_m (Phi_(qp_m))_*mu                  (3.6)
   ```

   on every finite cylinder.

#### Proof

For each `m`, the function

```text
q |->muhat(qp_m)                                        (3.7)
```

is the Fourier transform of `nu_m`; in particular it is positive definite
and shift invariant.  Pointwise limits preserve every finite positivity
matrix, normalization, and shift invariance.  Bochner duality on the
compact binary full shift gives `nu`, and character convergence gives local
weak convergence.

After a monomial normalization, multiplication by a nonzero one-variable
Laurent polynomial has finite kernel on the full binary shift.  Hence
`Phi_(p_m)` is a finite-to-one factor and has zero relative entropy, proving
`h(nu_m)=h(mu)`.  Entropy is upper semicontinuous on the finite-alphabet
full shift, so `limsup h(nu_m)<=h(nu)`, which gives (3.3).

For a proper `J`, the left side of (3.5) is

```text
integral product_(i in J) U^(a_i(m))chi_q dmu.          (3.8)
```

The observable `chi_q` is fixed and the selected times are pairwise
separated.  Mixing at order `|J|<r` gives (3.5).  The full product is
`chi_(qp_m)` and converges by (3.2).  Finally (3.6) is the character identity

```text
widehat((Phi_q)_*nu)(s)=nuhat(qs)
 =lim_m muhat(qsp_m).                                   (3.9)
```

QED.

The state `nu` need not be mixing or even ergodic.  Weak limits of the
mixing factors `nu_m` can acquire a selector; R-121 and R-144 give explicit
versions of this escape.  Thus (3.3) cannot be supplemented by mixing of
`nu` through compactness.

### Process-joining interpretation

Let `lambda` be the `r`-row process joining obtained from the off-diagonal
graphs along `A_m`.  Every proper row marginal is product.  If

```text
Z_t=product_(i=0)^(r-1) G_t^(i),                       (3.10)
```

then the law of `Z` under `lambda` is exactly `nu`, since

```text
E_lambda chi_q(Z)=lim_m muhat(qp_m).                    (3.11)
```

Thus the response state records the entire coordinatewise top-Hoeffding
factor, not only the scalar `rho=nuhat(1)`.

---

## 4. Exact probability interval for every response coefficient

The full positivity content of (3.5) for one fixed character can be written
without operator notation.

### Proposition 4.1 (response interval)

Put

```text
a=muhat(q),                b=nuhat(q),
delta=b-a^r.                                             (4.1)
```

Then for every `x=(x_0,...,x_(r-1)) in {-1,1}^r`,

```text
P_q(x)=2^(-r)[product_i(1+a x_i)+delta product_i x_i]
                                                               (4.2)
```

is nonnegative.  Equivalently,

```text
- min_(product_i x_i=+1) product_i(1+a x_i)
 <=delta<=
  min_(product_i x_i=-1) product_i(1+a x_i).             (4.3)
```

In particular,

```text
|b-a^r|<=(1-|a|)^(r-1)(1+|a|).                         (4.4)
```

#### Proof

All proper Fourier moments of the limiting `r`-tuple in Theorem 3.1 are
`a^|J|`.  The product law of `r` independent signs of mean `a` has these
moments and full moment `a^r`, with mass
`2^(-r)product_i(1+a x_i)`.  Replacing only the full Fourier coefficient by
`b` adds `2^(-r)delta product_i x_i`, proving (4.2).  Nonnegativity in the
two parity classes is exactly (4.3).  The larger of the two parity-class
minima is `(1-|a|)^(r-1)(1+|a|)`, which gives (4.4).  QED.

For `q=1`, centeredness gives `a=0`, and (4.3) permits every
`b in [-1,1]`.  Thus positivity imposes no small-coefficient threshold on
the original defect.  For every fixed earlier row `p_j`, however,

```text
a=muhat(p_j),
b=lim_m muhat(p_jp_m)                                   (4.5)
```

must obey (4.3).  This is a genuine all-scale constraint of the one common
law.  It does not close to a binomial: when `|a|` is small, zero and a large
range of soft grid coefficients remain feasible.

Iterating separated response limits gives a hierarchy of such intervals.
The symmetric noisy-simplex towers of R-131/R-139 realize the corresponding
finite hierarchy, including the cases with zero next coefficient.  Hence
an induction which treats (4.3) as a strict contraction is false.

---

## 5. Gcd and Frobenius do not propagate soft means

For deterministic characters, Laurent ideal closure is valid: if
`|muhat(p)|=1`, every translate of `chi_p` is almost surely fixed and a
Bezout combination gives the gcd relation.  For `|muhat(p)|<1`, products
of translated characters have no expectation homomorphism.  The next
single-process example rules out a rate-free replacement based only on
positive definiteness and the Laurent gcd.

### Proposition 5.1 (common Frobenius family with every binomial zero)

There is a stationary fair-sign process `G_n` such that

```text
E G_nG_m=0                         for n!=m,             (5.1)
E G_0G_NG_(2N)=1/32                for every N!=0.       (5.2)
```

Consequently, for

```text
d=1+u+u^2,
p_k=1+u^(2^k)+u^(2^(k+1))=d^(2^k),                     (5.3)
```

one common positive-definite stationary Laurent state satisfies

```text
muhat(p_k)=1/32,
muhat(v)=0 for every nonempty proper v subset p_k,
muhat(1+u^n)=0 for every n!=0.                          (5.4)
```

#### Proof

Let `(a,b)` be Haar on `T^2`, let `(U_n)` be iid uniform on `[0,1]`, and
put

```text
S(a,b,U)=(a,b+a,shift(U)),
h(t)=(cos(2 pi t)+cos(4 pi t))/2.                       (5.5)
```

Define `G=+1` when `U_0<=(1+h(b))/2` and `G=-1` otherwise.  Conditional on
`(a,b)`, signs at distinct times are independent with means `h(b+na)`.
The Fourier support of `h` is `{+-1,+-2}`, every coefficient being `1/4`.

For two distinct times, the equations `k+l=0` and `nk+ml=0` force
`k=l=0`, outside that support, proving (5.1).  For `(0,N,2N)`, the only
solutions are `(1,-2,1)` and its negative.  Their two contributions are
`2(1/4)^3=1/32`, proving (5.2).  Frobenius in characteristic two gives
(5.3), and (5.4) follows.  QED.

The common tail ideal is highly nontrivial: from any starting index it is
generated by the first Frobenius power in that tail, and every generator
divides a binomial.  Nevertheless every binomial coefficient of the state
vanishes.  Thus the implications

```text
all p_m in one gcd ideal + common PD state
    => flat ideal spectrum
    => nonzero binomial coefficient                         (5.5a)
```

are false at the first arrow.

The transformation in (5.5) is not mixing: the coordinate `a` is
invariant.  This is exactly the missing hypothesis, not a counterexample to
the conjecture.  It shows that a successful argument must use mixing for
fixed **block observables** of the whole sign process, not merely
`muhat(1+u^n)->0`, stationarity, all translated row constraints, or
positive definiteness on the entire Laurent group.

The residue and flat-ideal completions of R-092 fail in the opposite way:
they expose an explicit nonzero binomial phase.  Proposition 5.1 shows that
this exposure is a feature of those completions, not a universal theorem
of soft Laurent states.

---

## 6. Finite response diagrams cannot detect the fixed generator

Two exact adversarial facts delimit any compactness argument.

1. The punctured Reed--Muller/tensor-simplex laws of R-131 have every proper
   row family product, a fixed top deficit, and dual distance tending to
   infinity.  Their total redundancy is sublinear, so neither a finite
   entropy circuit nor a finite collection of response intervals forces a
   bounded Laurent certificate.
2. R-134 proves that every prescribed finite tensor-simplex diagram,
   including fixed shears and translations, is approximated by orbit
   diagrams in an invertible mixing finite-state Markov shift at arbitrarily
   separated powers.  Thus every claim depending on only finitely many
   values of `muhat`, finitely many affine identities, and the statement
   that the approximating transformation is mixing has a mixing cyclic
   finite-diagram stress model.

The register length and the Markov mixing threshold escape with the
diagram.  R-144 quantifies this: a persistent separated top coefficient
forces the past--future alpha-mixing time of the approximants to diverge.
Therefore weak compactness does not produce a common mixing tail modulus.

For sparse/Sidon rows the geometric obstruction already appears at the
first nontrivial certificate.  If

```text
p=1+u^a+u^b                                             (6.1)
```

is not an arithmetic progression, then no multiplier of weight at most two
can reduce `p` below weight three.  A monomial leaves weight three.  A
binomial multiplier gives the symmetric difference of a three-point set
and one of its translates; an intersection of size two would force those
three points to be an arithmetic progression, and otherwise the product
has at least four terms.  Superlacunary versions with arbitrary fixed
multiplier cap are given in R-071/R-122.  Hence a bounded-depth conclusion
cannot be obtained by thinning the shapes.

---

## 7. Literal rerooting gives an oriented-complement identity

This section records the strongest exact identity found in the homogeneous
one-generator branch.

Fix one row and write

```text
p=sum_(k=0)^(r-1)u^(a_k),                               (7.1)
```

where all `a_k-a_l` escape along the row sequence.  For each origin `i`
define the remote complement polynomial and sign

```text
q_i=u^(-a_i)p+1,
V_i=chi_(q_i).                                          (7.2)
```

Thus `q_i` has the `r-1` row sites other than the chosen origin, rebased at
zero, and

```text
E(GV_i)=muhat(p).                                       (7.3)
```

Fix one origin `i`.  For `j!=i`, put

```text
d_j=a_j-a_i,
W_j=U^(d_j)V_j.                                         (7.4)
```

### Theorem 7.1 (oriented-complement ledger)

The following identities hold pointwise at every finite stage.

1. With `R=u^(-a_i)p=1+sum_(j!=i)u^(d_j)`, one has

   ```text
   W_j=chi_(R+u^(d_j)),
   V_i W_j=chi_(1+u^(d_j)).                             (7.5)
   ```

2. For every nonempty `J subset {0,...,r-1}\{i}`,

   ```text
   product_(j in J)W_j
    =chi_(((|J| mod 2)R)+sum_(j in J)u^(d_j)).          (7.6)
   ```

   Every such moment tends to zero.  Hence the `r-1` signs `(W_j:j!=i)`
   tend jointly to iid fair signs.
3. Their full product is exactly

   ```text
   product_(j!=i)W_j=G,       if r is even,
   product_(j!=i)W_j=V_i,     if r is odd.              (7.7)
   ```

4. If `r` is even, the `r`-tuple

   ```text
   (V_i,(W_j)_(j!=i))                                  (7.8)
   ```

   has every proper moment tending to zero and full moment tending to
   `rho`.
5. If `r` is odd, the same `r`-tuple has every proper moment tending to
   zero but satisfies the hard relation

   ```text
   V_i product_(j!=i)W_j=1                              (7.9)
   ```

   pointwise.

#### Proof

From (7.2)--(7.4),

```text
u^(d_j)q_j
 =u^(a_j-a_i)(u^(-a_j)p+1)
 =u^(-a_i)p+u^(d_j)=R+u^(d_j),                         (7.10)
```

which proves the first formula in (7.5).  Since `q_i=R+1`, the second is
immediate.  Summing the character polynomials of the `W_j` gives (7.6).

If `|J|` is even, the polynomial in (7.6) has exactly the sites
`{d_j:j in J}`.  If `|J|` is odd, it has the normalized row sites with
those `|J|` sites removed and therefore has weight `r-|J|`.  In either
case a nonempty `J` gives between one and `r-1` pairwise-separated sites.
The already known lower mixing orders make its expectation tend to zero.
Fourier inversion on `r-1` signs proves the iid limit.

For the full set of `r-1` indices,

```text
sum_(j!=i)(R+u^(d_j))
 =(r-1 mod 2)R+(R+1).                                   (7.11)
```

This equals `1` when `r` is even and `R+1=q_i` when `r` is odd, proving
(7.7).

It remains to audit moments after adjoining `V_i`.  For
`J` a proper subset, add `q_i=R+1` to the polynomial in (7.6).  If `|J|`
is even, the result is the remote complement with the sites of `J`
removed; if `|J|` is odd, it is `{0} union {d_j:j in J}`.  Except at the
full set in the parity indicated below, this has between one and `r-1`
separated sites and its expectation tends to zero.

When `r` is even, the full product is `V_iG=chi_R`, a translate of the
original row character, so its mean tends to `rho`.  When `r` is odd,
(7.7) gives the pointwise identity (7.9).  QED.

### What the strong licensed shifts do

The shifts `d_j` in (7.4) are exactly self-dependent internal row
differences.  They are pairwise separated and each escapes.  Formula (7.5)
shows that the analytically most favorable alignment really does collapse
two complete remote complements to a binomial, whose mean tends to zero by
twofold mixing.  But it simultaneously changes the anchor pairing:

```text
E(GW_j)->0                                               (7.12)
```

because `GW_j` is the proper subcheck obtained by deleting the origin and
site `j` from the row.  The nonzero signal reappears only in the full
transformed parity, items 4--5.

Thus the oriented shifts do not suffer from a missing algebraic
cancellation.  They suffer from an exact **signal-transfer identity**:

```text
pairwise aligned cancellation -> binomial coefficient 0,
all aligned complements       -> full-order soft/hard parity. (7.13)
```

For odd `r`, the hard relation (7.9) occurs even in an iid Bernoulli source;
it is a tautology among overlapping moving complements, not a fixed
norm-one off-diagonal sector.  For even `r`, item 4 reproduces the original
soft coefficient with no arity decrease.  Consequently replacing `V_i`
by a strongly decoded fixed limit in only one slot destroys the exact
multi-slot identity, while retaining all `r-1` slots again costs the full
least-failed order.  This is the precise obstruction to closing R-130 by
all-origin rerooting.

---

## 8. Registry ledger and remaining theorem

### Proposed mechanism

Use the common Laurent state and all its cellular responses, rather than
one limiting joining, to propagate a persistent sparse `r`-check into a
binomial.  Combine this with the literal reroot shifts which make
complementary rows cancel.

### Strongest rigorous lemmas

1. The full identity-only tensor collapse (1.3) in the R-141 cyclic root.
2. The response-state theorem (3.2)--(3.11), including entropy monotonicity
   under the local limit and the exact response interval (4.3).
3. The oriented-complement theorem (7.5)--(7.13), including the parity
   dichotomy between even and odd failed order.

### Exact unresolved step

One would need to prove that, for a response tower coming from one fixed
mixing `Z`-process, the infinite family of constraints in Sections 3--4
forces

```text
limsup_k |muhat(1+u^(L_k))|>0
for some |L_k|->infinity.                               (8.1)
```

No finite subfamily can do so by R-134.  Tail gcd does not do so by
Proposition 5.1.  The aligned strong shifts do not do so by Theorem 7.1:
their binomials already vanish and their retained signal has exactly full
arity.  Assuming flat closure of the response state on the gcd ideal, or
assuming a certificate with error times weight tending to zero, would be
the missing theorem rather than a proof of it.

### Stress tests

* R-092 residue and flat-ideal common measures: projectively consistent,
  but expose a nonzero two-point phase.
* Proposition 5.1: one common stationary PD law, Frobenius divisibility,
  all proper row moments zero, and every binomial zero; it fails full
  mixing through an invariant toral parameter.
* R-131/R-139 Reed--Muller and noisy-simplex towers: every bounded response
  depth and strong remote recovery without a `<r` boundary.
* R-134: mixing finite-state cyclic approximants to every fixed finite
  response/affine diagram.
* Sparse non-AP trinomials and the R-071 superlacunary families: no bounded
  multiplier descent.
* Theorem 7.1 itself: a hard composite parity at odd `r` exists even in a
  Bernoulli source, so a moving norm-one relation is not a fixed factor.

### Strength classification

The response state and oriented-complement identities are necessary
consequences of a homogeneous least-order defect and are weaker than the
conjecture.  A theorem proving (8.1) from their **infinite fixed-source
coherence plus transformation mixing** would close the homogeneous case
and, by R-141, the full induction.  A theorem stated merely as “every such
response state is product” or “some binomial survives” without deriving it
from that coherence is equivalent-strength restatement and has not been
used here.

### Quantifier audit

1. Every fixed polynomial `q` is selected before the limit in Theorem 3.1;
   no moving quotient is inserted into (3.5).
2. The response subsequence is diagonalized over the countable Laurent
   ring, so all stated coefficients coexist in one state `nu`.
3. The R-141 parameter vectors and the R-148 reroot labels are finite and
   fixed before each limit.
4. Every use of lower-order mixing involves at most `r-1` fixed compound
   observables at pairwise-separated integer times.
5. Formula (7.9) is a pointwise moving-block identity, not a claim of strong
   convergence to a fixed norm-one observable.
6. Proposition 5.1 is explicitly nonmixing and is used only to falsify
   algebraic/positive-definite propagation, not as a counterexample to the
   target theorem.
