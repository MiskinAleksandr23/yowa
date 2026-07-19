# R-404: multi-shape Fourier pressure, Bochner growth, and the Laurent boundary

## 0. Scope and verdict

This note audits a genuinely multi-shape version of R-403.  Work in the
homogeneous binary character model

```text
R=F_2[u,u^(-1)],
chi_p(x)=product_(n in supp p)x_n,
muhat(p)=E chi_p(X),
```

where `X` is a stationary centered sign process.  A common translation is
harmless:

```text
muhat(u^t p)=muhat(p).                                (0.1)
```

Suppose that `p_m` has `r` sites, its internal minimum gap tends to infinity,
and, after passing to one sign subsequence,

```text
muhat(p_m)>=rho>0.                                    (0.2)
```

There are four exact conclusions.

1. Bochner positivity has a real multi-shape consequence.  Among `M`
   biased checks, a positive density of pair sums has a coefficient bounded
   away from zero.  More generally, distinct even sums of `2k` checks have
   coefficient essentially at least `rho^(2k)`.  For separated rooted rows,
   however, these are new interactions of order `2k(r-1)`, not proper
   interactions.  Iterating the pair statement sends

   ```text
   (r,rho) -> (2r-2,rho^2)
             -> (4r-6,rho^4) -> ... .                (0.3)
   ```

   Thus positivity raises physical arity and attenuates the defect.
2. A large clique whose pair differences are already controlled *would*
   close the argument: if all off-diagonal cross coefficients are at most
   `epsilon<rho^2`, then

   ```text
   M<=(1-epsilon)/(rho^2-epsilon).                    (0.4)
   ```

   Arbitrary separated rows do not supply such cliques.  A superlacunary
   trinomial family is proved below to have no nonzero monomial or binomial
   boundary made from any bounded number of independently translated tail
   rows.  This includes negative translations and all bounded Laurent
   cycles, not just one chosen Bezout quotient.
3. Several translated filters still have only one Laurent rank per site.
   An exact finite-window gcd/Bezout sandwich gives rank `N+O(1)`, with the
   boundary constant equal to the actual quotient and Bezout radii.  A flat
   Fourier plateau realizes every nonzero character in that rank space with
   the same bias `a`; its KL cost is asymptotic to `a` times the rank, not to
   the number of listed interactions.
4. The canonical Riesz/noisy-recurrence class can be completely excluded.
   For a fixed nonmonomial gcd `g`, a separated multiple `p=ga` satisfies

   ```text
   wt(a)>=sep(p)/span(g).                              (0.5)
   ```

   Hence every fixed primitive noisy `g`-recurrence has exponentially
   vanishing separated coefficients.  More strongly, any mixture of those
   recurrences which retains a fixed coefficient on such a sequence must
   put at least that much mass at noise bias `+1` or `-1`.  The noise bias is
   an invariant empirical statistic, so this is a literal hard nonmixing
   phase (and every nontrivial parameter mixture is nonergodic), rather than
   a hidden mixing Riesz product.

These statements rule out the proposed mechanism in the canonical
finite-rank, regular Riesz, finite-pressure, and bounded-certificate
classes.  They do **not** rule out the original conjunction

```text
one fixed mixing law + infinitely many escaping soft checks.             (0.6)
```

The stationary flat plateau below realizes the infinite Fourier table but
is nonergodic.  The primitive models realize every fixed finite prefix but
change as the prefix grows.  Confusing either stress with (0.6) would assume
the open mixing-stable passage.

---

## 1. What Bochner positivity really forces

The next result permits a separate translation of every check.  This is
important: choosing `q_j=u^(t_j)p_j` may create cancellations, but it does
not change the individual means.

### Theorem 1.1 (Bochner density and clique bounds)

Let `q_1,...,q_M in R` and put

```text
Z_j=chi_(q_j),        E Z_j>=rho>0,
c_(ij)=muhat(q_i+q_j)=E Z_iZ_j.                       (1.1)
```

Then

```text
(1/(M(M-1))) sum_(i!=j)c_(ij)
   >=(M rho^2-1)/(M-1).                               (1.2)
```

For `eta<1`, let `H_eta` be the number of unordered pairs with
`c_(ij)>eta`.  Then

```text
H_eta >=
 [M^2 rho^2-M-eta M(M-1)]/[2(1-eta)].                (1.3)
```

The right side is understood as zero when its numerator is negative.  In
particular, if `|c_(ij)|<=epsilon<rho^2` for every `i!=j`, then

```text
M<=(1-epsilon)/(rho^2-epsilon).                       (1.4)
```

#### Proof

The Fourier kernel is positive definite because

```text
sum_(i,j) z_i conjugate(z_j)muhat(q_i+q_j)
 =E|sum_i z_i chi_(q_i)|^2>=0.                        (1.5)
```

Using only the all-one vector and Jensen gives

```text
M+sum_(i!=j)c_(ij)
 =E(sum_j Z_j)^2
 >=(E sum_jZ_j)^2
 >=M^2rho^2,                                          (1.6)
```

which proves (1.2).  There are `M(M-1)/2` unordered pairs.  Bound a pair in
`H_eta` by `1` and every other pair by `eta` in (1.6), then solve for
`H_eta`; this is (1.3).  Taking `eta=epsilon` when all absolute values are
at most `epsilon` gives (1.4).  QED.

Thus positivity closes any geometry that provides arbitrarily large
lower-order cross-sum cliques.  It does not say that a particular pair sum
is lower order.

### Theorem 1.2 (distinct even-sum consequence)

Under the hypotheses of Theorem 1.1, fix `k>=1` and let

```text
Q_(M,k)=(M)_(2k)/M^(2k),                              (1.7)
```

the probability that `2k` independent uniform indices are distinct.  The
average over ordered distinct tuples satisfies

```text
Avg_distinct muhat(q_(i_1)+...+q_(i_(2k)))
 >=[rho^(2k)-(1-Q_(M,k))]/Q_(M,k).                    (1.8)
```

Since

```text
1-Q_(M,k)<=k(2k-1)/M,                                 (1.9)
```

the lower bound tends to `rho^(2k)` at fixed `k`.

#### Proof

Put `F=M^(-1)sum_jZ_j`.  Convexity of `x |-> x^(2k)` gives

```text
E F^(2k)>=(E F)^(2k)>=rho^(2k).                       (1.10)
```

Expanding the left side averages the displayed Fourier coefficient over
all ordered `2k`-tuples.  Split that average according to distinctness.
Every collision contribution is at most one, so

```text
rho^(2k)<=Q_(M,k) Avg_distinct+(1-Q_(M,k)).           (1.11)
```

This is (1.8).  The union bound over the `choose(2k,2)` possible collisions
is (1.9).  QED.

If the original coefficients have only `|muhat(q_j)|>=rho`, pass to an
infinite common-sign subsequence.  Multiplying every `Z_j` by that one sign
does not change any even product, so both theorems remain valid.

### Corollary 1.3 (fully separated order raising)

Suppose `p_m` has exactly `r>=3` sites, its internal gaps tend to infinity,
and (0.2) holds.  There are pairs `i_l<j_l`, tending to infinity, such that

```text
s_l=p_(i_l)+p_(j_l)
```

has exactly `2r-2` sites, those sites are mutually separated as
`l->infinity`, and

```text
liminf_l muhat(s_l)>=rho^2.                           (1.12)
```

Here `rho^2` may be replaced in the construction by any increasing sequence
of thresholds converging to `rho^2`.

#### Proof

Choose one role as root and multiply each `p_m` by a monomial so that this
root is at zero.  Every other rooted displacement, and every difference of
two displacements in the same row, escapes to infinity.  Recursively select
finite blocks of rooted rows so far out that all nonroot sites occurring in
one block are distinct and mutually at distance at least the block number.
This is possible because at each stage only finitely many fixed integers
must be avoided.

Take the block size `M_l` so large that the right side of (1.2), with the
actual row means in that tail, is at least `rho^2-o(1)`.  Some pair in the
block has at least that coefficient.  The two common roots cancel in
`F_2`; no other sites cancel, so the boundary has `2r-2` separated sites.
QED.

Iterating the corollary gives, for every `d>=0`, separated character
sequences of order and bias

```text
r_d=2^d(r-2)+2,        rho_d>=rho^(2^d)-o(1).          (1.13)
```

This is a genuine nonlinear consequence of many shapes.  It is in the
wrong direction for order descent.  An abstract independent biased Riesz
table has a `2k`-sum coefficient exactly `rho^(2k)` and asymptotically
attains Theorem 1.2.  A flat common-phase table, constructed in Section 3,
has all nonzero cross coefficients equal to `rho`.  Positive definiteness
allows both attenuation and common-phase behavior.

---

## 2. Exact finite-window Laurent rank for several filters

The statement that the Laurent ring is principal can be made with all
boundary constants visible.

### Proposition 2.1 (gcd/Bezout rank sandwich)

Fix nonzero `p_1,...,p_M in R`, let `g=gcd(p_1,...,p_M)`, and write

```text
p_j=g a_j,                 sum_j b_jp_j=g.             (2.1)
```

After monomial normalization suppose

```text
supp(a_j) subset [-A,A],
supp(b_j) subset [-B,B]                                  (2.2)
```

for every `j`.  Let

```text
V_N=span_F2{u^t p_j:0<=t<N, 1<=j<=M}.                 (2.3)
```

Then

```text
max(0,N-2B)<=dim V_N<=N+2A.                           (2.4)
```

#### Proof

The first identity in (2.1) gives

```text
V_N subset span{u^sg:-A<=s<N+A}.                     (2.5)
```

Distinct shifts of a nonzero Laurent polynomial are linearly independent,
so the right side has dimension `N+2A`.  Conversely, for
`B<=t<N-B`, the Bezout identity gives

```text
u^tg=sum_j (u^tb_j)p_j in V_N.                        (2.6)
```

These `N-2B` shifts are independent.  QED.

Thus finitely many complete translation orbits have one bit of rank per
site, not `M` bits.  When the shapes move, `A` and `B` may diverge; (2.4)
does not hide that boundary.

### Proposition 2.2 (exact flat-plateau entropy cost)

Let `H` be a rank-`R` subgroup of the dual of `F_2^n`, let
`K=H^perp`, and let `U` and `U_K` be Haar measure on `F_2^n` and `K`.
For `0<a<1` put

```text
nu_a=(1-a)U+aU_K.                                     (2.7)
```

Then

```text
nuhat_a(h)=a       for every 0!=h in H,               (2.8)
```

and, with natural logarithms,

```text
D(nu_a||U)
 =[a+(1-a)2^(-R)] log(1-a+a2^R)
  +(1-a)(1-2^(-R))log(1-a).                           (2.9)
```

In particular,

```text
D(nu_a||U)=aR log2-h_2(a)+o(1)        as R->infinity. (2.10)
```

#### Proof

Every nonzero `h in H` is trivial on `K`, while its Haar mean on the full
group is zero, proving (2.8).  On `K`, the likelihood ratio relative to `U`
is `1-a+a2^R`; off `K` it is `1-a`.  The `nu_a`-mass of `K` is
`a+(1-a)2^(-R)`.  Substitution gives (2.9) and (2.10).  QED.

The formula is the finite-dimensional pressure obstruction in its sharp
form.  Arbitrarily many biased characters inside the same rank space cost
order `R`, not order `MR`.  At zero source entropy, even this whole budget
has already been spent.

---

## 3. One stationary infinite plateau, and why it is not mixing

Let `g` be a normalized nonmonomial Laurent polynomial.  Its cellular
kernel

```text
K_g={x:chi_(u^tg)(x)=1 for every t}                   (3.1)
```

is a finite shift-invariant group.  Let `lambda` be fair Bernoulli Haar and
`kappa_g` Haar on `K_g`.  Define

```text
mu_(g,a)=(1-a)lambda+a kappa_g.                       (3.2)
```

Then

```text
muhat_(g,a)(f)=
 a,   0!=f in (g),
 0,   f notin (g).                                   (3.3)
```

Because a monomial is not in the proper ideal `(g)`, every coordinate is
centered.  The entropy rate is exactly

```text
h(mu_(g,a))=(1-a)log2.                                (3.4)
```

The event `X in K_g` is shift invariant and has probability `a`, so the law
is neither ergodic nor mixing for `0<a<1`.

For the concrete Frobenius family

```text
g=1+u+u^2,
p_m=g^(2^m)=1+u^(2^m)+u^(2^(m+1)),                   (3.5)
```

every top coefficient equals `a`.  Every proper subrow coefficient is zero:
the proper rows are monomials or binomials `u^s(1+u^L)` with
`L in {2^m,2^(m+1)}`, and `g` divides `1+u^L` exactly when `3|L`.
On the other hand, `g|(1+u^3)`, so

```text
muhat_(g,a)(1+u^3)=a.                                 (3.6)
```

This is the explicit nonmixing two-point phase.  The example simultaneously
satisfies every translation, every cross-scale Laurent identity, every PSD
minor, and every finite-window entropy inequality.  It is a stress for
Fourier/pressure logic, not an example of the fixed-mixing conjunction
(0.6).

---

## 4. Primitive noisy recurrences: exact attenuation

The regular Riesz class has a much stronger conclusion than the general
problem.

### Lemma 4.1 (bounded quotient weight creates a bounded cluster)

Let `g in R` be nonmonomial with `D=span(g)>0`.  For every nonzero `a in R`,

```text
sep(ga)<=D wt(a).                                     (4.1)
```

Consequently, if `p_m=ga_m` and `sep(p_m)->infinity`, then

```text
wt(a_m)>=sep(p_m)/D ->infinity.                       (4.2)
```

#### Proof

Order `supp(a)` and split it into components by cutting every consecutive
gap larger than `D`.  Contributions `g a_C` from different components have
disjoint exponent intervals.  If a component contains `k` monomials, its
span is at most `(k-1)D`; hence

```text
span(g a_C)<=kD.                                      (4.3)
```

The lowest and highest terms of a product of two nonzero Laurent
polynomials cannot cancel.  Since `g` is nonmonomial, `g a_C` has two
surviving endpoint terms, at distance at most `kD<=D wt(a)`.  They also
survive in the full product because the component intervals are disjoint.
This proves (4.1).  QED.

### Theorem 4.2 (complete canonical Riesz law)

For `b in (-1,1)`, let `mu_(g,b)` be the stationary recurrence obtained by
taking iid signs `W_t` of mean `b` and solving

```text
chi_(u^tg)(X)=W_t.                                    (4.4)
```

The initial `D`-block is uniform.  Then `mu_(g,b)` is a centered primitive
finite-state Markov process, hence mixing of all orders, and

```text
muhat_(g,b)(f)=
 b^(wt(a)),   f=ga,
 0,           f notin (g).                           (4.5)
```

In particular,

```text
|muhat_(g,b)(p_m)|
 <=|b|^(sep(p_m)/D) ->0                              (4.6)
```

for every separated sequence of multiples of `g`.

#### Proof

The two endpoint coefficients of `g` determine the next sign in either
time direction.  Both choices have positive transition probability when
`|b|<1`; the de Bruijn state graph is primitive and its transition matrix is
doubly stochastic, so the stationary `D`-block is uniform.  A character is
constant on a cellular fiber exactly when it belongs to `(g)`.  If `f=ga`,
then `chi_f(X)=chi_a(W)`, whose mean is `b^(wt(a))`; otherwise averaging over
the uniform fiber gives zero.  Combine (4.5) with Lemma 4.1.  QED.

For a finite prefix `p_j=ga_j`, `j<=M`, put

```text
K_M=max_(j<=M)wt(a_j),       b_M=rho^(1/K_M).          (4.7)
```

Then one genuine all-orders-mixing process satisfies

```text
muhat_(g,b_M)(p_j)=b_M^(wt(a_j))>=rho   (j<=M).        (4.8)
```

As `K_M->infinity`, `b_M->1` and the least transition probability
`(1-b_M)/2` tends to zero.  Thus every finite package is realizable, while
its compact hard limit loses mixing.  Formula (4.6), not an unquantified
appeal to a missing uniform mixing modulus, identifies the failure.

### Theorem 4.3 (mixtures force a hard atom)

Extend `mu_(g,b)` to `b=+-1` by taking the uniform initial `D`-block and
the corresponding deterministic constant-syndrome recurrence.  These
endpoint laws obey the same Fourier formula (4.5), but are finite and not
nontrivially mixing.

Let `nu` be a probability on `[-1,1]` and mix the preceding laws:

```text
mu_nu=int mu_(g,b) nu(db).                            (4.9)
```

If `p_m=ga_m`, `K_m=wt(a_m)->infinity`, and

```text
limsup_m |muhat_nu(p_m)|>=rho,                        (4.10)
```

then

```text
nu({-1,1})>=rho.                                      (4.11)
```

Moreover, the parameter `b` is a shift-invariant measurable statistic of
the sample.  Hence a nontrivial parameter mixture is not ergodic.  An
ergodic member with a fixed separated defect, if present, must be a hard
endpoint finite periodic law; in particular no mixing member of the entire
class has such a defect.

#### Proof

By (4.5),

```text
muhat_nu(p_m)=int b^(K_m)nu(db).                      (4.12)
```

Pass to a subsequence on which the parity of `K_m` is constant.  Dominated
convergence makes (4.12) tend to

```text
nu({1})+(-1)^(K_m)nu({-1}),                           (4.13)
```

whose absolute value is at most `nu({-1,1})`.  This proves (4.11).

Under `mu_(g,b)`, the syndrome in (4.4) is iid of mean `b`, so almost surely

```text
B(X)=lim_(N->infinity)N^(-1)sum_(t<N)chi_(u^tg)(X)=b. (4.14)
```

The same identity after disintegration shows that `B` has law `nu` under
`mu_nu`.  It is shift invariant.  Ergodicity forces it to be constant,
so `nu` must be a point mass.  Interior point masses obey (4.6); endpoint
point masses are hard finite recurrences and are not nontrivial mixing
systems.  QED.

The flat plateau (3.2) is the special mixture
`nu=(1-a)delta_0+a delta_1`.  Theorem 4.3 explains exactly why its fixed
Fourier plateau is paid for by a hard invariant phase.

---

## 5. Arbitrary independent translations and superlacunary no-cycles

A common objection to quotient attenuation is that several row types can
be translated independently before they are added.  The translations may
align sites and could, in principle, create a short boundary absent from
every individual quotient.  The following theorem is uniform over all such
choices.  Trinomials suffice, since they are already the first unresolved
mixing-to-three case.

Choose positive integers `h_n` satisfying

```text
h_(n+1)>n sum_(i<=n)h_i,                              (5.1)
```

and put

```text
p_m=1+u^(h_(2m))+u^(h_(2m+1)).                        (5.2)
```

### Lemma 5.1 (quantified tail dissociation)

If `N>2K+1`, no nonzero integer relation

```text
sum_(n>=N) z_nh_n=0,
sum_n|z_n|<=2K                                      (5.3)
```

exists.

#### Proof

Let `L` be the largest used index.  Its term has modulus at least `h_L`,
whereas all smaller terms have total modulus at most

```text
2K sum_(n<L)h_n < h_L                                (5.4)
```

by (5.1) and `L-1>2K`.  QED.

### Theorem 5.2 (bounded translated-network dichotomy)

For every `K`, take any

```text
M(K) with 2M(K)>2K+1.                                (5.5)
```

If `L<=K`, `m_l>=M(K)`, and the translations `t_l in Z` are completely
arbitrary, including negative values, then

```text
B=sum_(l=1)^L u^(t_l)p_(m_l)                          (5.6)
```

satisfies

```text
B=0       or       wt(B)>=3.                          (5.7)
```

Equivalently, the least number `kappa_M` of independently translated tail
rows with a nonzero monomial or binomial boundary obeys

```text
kappa_M->infinity.                                    (5.8)
```

#### Proof

Use independent formal directions `e_(m,1),e_(m,2)` and formal rows

```text
P_m=1+z^(e_(m,1))+z^(e_(m,2))                        (5.9)
```

in the Laurent group algebra of the free abelian group on all the `e`'s.
The ideal generated by the `P_m` contains no monomial or binomial.  Indeed,
quotienting by `P_m` substitutes

```text
z^(e_(m,2))=1+z^(e_(m,1))                            (5.10)
```

and yields the localization

```text
F_2[x_m^(+-1),(1+x_m)^(-1):m>=M],                    (5.11)
```

which is a domain.  Unique factorization in the independent irreducibles
`x_m` and `1+x_m` also shows that two distinct Laurent monomials cannot
have the same image.  Thus a nonzero formal ideal boundary has at least
three monomials.

For the physical network (5.6), make the incidence bipartite graph between
row occurrences and their three sites.  An incidence cycle with at most
`K` row vertices gives, after translations cancel, a relation among the
`h_n` with coefficient load at most `2K`.  Lemma 5.1 says that every
physically vanishing cycle is already the zero formal relation.

Therefore each incidence component lifts consistently to the formal free
lattice: choose one occurrence translation and propagate it across shared
sites.  Path independence is exactly the preceding cycle statement.
Two physical incidences have the same site iff their formal labels agree;
otherwise their two paths would make a forbidden relation.  Consequently
the physical odd boundary and the formal odd boundary have the same
Hamming weight component by component.  A nonzero component cannot have
weight one or two by (5.11).  This proves (5.7), and (5.8) is its quantified
tail reformulation.  QED.

Zero in (5.7) is essential: formal Koszul cycles are genuine zero
boundaries.  They expose no proper observable.  Any nonzero binomial
certificate still exists eventually (each one-variable polynomial over a
finite field divides a binomial), but Theorem 5.2 proves that its expanded
row-occurrence weight diverges.  Thus choosing separate shifts
`q_l=u^(t_l)p_(m_l)` does not create a hidden bounded boundary.

Combining Theorems 1.1 and 5.2 gives the exact dichotomy.  Bochner may force
many nonzero cross sums, but on this tail every bounded nonzero translated
network stays above proper order.  If a proposed choice of translations
does make a bounded proper boundary, it must be a zero cycle or violate the
tail dissociation hypothesis explicitly.

---

## 6. Bezout hardness thresholds, including signs

Suppose a Laurent certificate expands as `C` translated row occurrences
`Y_1,...,Y_C` and has a controlled endpoint `V`:

```text
product_(j<=C)Y_j=V,
E(sigma Y_j)>=rho,
|EV|<=epsilon.                                        (6.1)
```

Here one common `sigma in {+-1}` handles a same-sign subsequence; the
endpoint acquires the harmless factor `sigma^C`.  Since a negative product
requires at least one negative factor,

```text
P(product_j sigma Y_j=-1)
 <=sum_jP(sigma Y_j=-1)<=C(1-rho)/2.                 (6.2)
```

The left side is at least `(1-epsilon)/2`.  Hence

```text
rho<=1-(1-epsilon)/C.                                 (6.3)
```

This is the sharp bounded-certificate threshold.  A unit gcd is attained by
a finite Bezout subfamily, but its expanded occurrence count `C` is not
bounded by arity.  Tail gcds and tail certificate costs are the relevant
objects after discarding finitely many rows; Theorem 5.2 makes their optimal
cost diverge even after minimizing over all row types, all resultants, and
all signed translations.

Negative Laurent exponents cause no change: multiply a filter by one
monomial before measuring span or separation, and retain the arbitrary
translations in Theorem 5.2.  Negative biases cause no change to the even
Bochner consequences and only the displayed parity factor in a Bezout
endpoint.

---

## 7. Why pressure does not rescue the iterated Bochner output

For a binary bias `x`, the one-character KL deficit is

```text
I(x)=log2-h_2((1-x)/2)
    =[(1+x)log(1+x)+(1-x)log(1-x)]/2.                 (7.1)
```

The order-raising tree has biases at best `x_d=rho^(2^d)`.  These deficits
rapidly attenuate.  For `0<=x<=rho<1`,

```text
I(x)=int_0^x atanh(t)dt
 <=x^2/[2(1-rho^2)],                                  (7.2)
```

so

```text
sum_(d>=0) I(rho^(2^d))<infinity.                     (7.3)
```

More importantly, Proposition 2.1 says that the derived checks still live
in the same one-bit-per-site Laurent source, so even these summable numbers
cannot simply be added as independent costs.  Proposition 2.2 and the
stationary plateau (3.2) realize the shared entropy budget exactly.

Thus the nonlinear Bochner consequences are real but do not generate
pressure divergence.  To improve them one would need a theorem that turns a
positive density of the higher cross-sums into a bounded proper boundary,
or proves that the common-phase alternative is incompatible with mixing
without first assuming a uniform estimate at the moving scales.  The
superlacunary theorem rules out the first route for bounded Laurent load;
Theorem 4.3 rules out the second only in the canonical Riesz-mixture class.

---

## 8. Stress-test ledger and exact frontier

1. **Primitive noisy recurrence.**  It is centered, finite-state, and mixing
   of all orders.  Formula (4.6) excludes a fixed recurrence, while (4.7)--
   (4.8) realizes every finite common-gcd prefix at the prescribed soft
   level.  The conclusion is an exact quotient-weight attenuation, not a
   qualitative uniformity complaint.
2. **Riesz products and mixtures.**  Independent biased generators attain
   the `rho^(2k)` Bochner scale.  Complete translation orbits have Laurent
   syzygies, so they are not one dissociated family.  The canonical
   stationary Riesz law is (4.5); all of its mixtures are classified by
   Theorem 4.3.  Persistent separated bias forces a hard endpoint atom.
3. **Flat ideal.**  Equations (3.2)--(3.6) give one stationary infinite
   positive-definite table with a fixed top defect and exact proper-row
   zeros.  Its invariant hard phase and nonzero binomial coefficient are
   explicit.  It is not passed off as mixing.
4. **Finite Gibbs patterns.**  For any finite list of distinct Laurent
   translation orbits, the one-dimensional finite-range pressure Hessian at
   fair Haar is the identity by Walsh orthogonality.  Hence sufficiently
   small consistent top biases and exact zeros on any listed proper/cross
   characters are realized by a centered primitive finite-state Gibbs
   process.  The permitted neighborhood can shrink with the list.  This
   confirms that no fixed finite PSD minor closes the infinite problem.
5. **Signed and superlacunary rows.**  Monomial normalization covers all
   negative times.  Theorem 5.2 permits arbitrary independent signed
   translations and minimizes over every bounded cancellation network.
   Common bias signs are obtained by subsequence; even Bochner products are
   insensitive to that orientation.

The strongest positive multi-shape statement is Theorem 1.1: an unbounded
low-order cross-sum clique is impossible at fixed defect.  The strongest
negative statement is the combination of Theorems 4.3 and 5.2: regular
Riesz mixtures retain the defect only through a literal hard phase, while
arbitrary translated superlacunary rows admit no bounded Laurent descent.

What remains is a singular, ergodic, mixing Fourier state whose infinitely
many escaping top characters are biased but whose every fixed proper
character is mixing.  Constructing it would give the counterexample side of
the Rokhlin problem; excluding it is the theorem side.  Entropy pressure,
Bochner positivity, stationarity, the one-dimensional PID, and arbitrary
bounded translated relations supply the quantified results above but do not
decide that conjunction.
