# R-311 — Induced/Kakutani compression of a separated row:
# uniform local dissipation of return sums over every proper mixing section

## 0. Scope and main result

Let `T` be a nontrivial invertible mixing probability automorphism, let
`A` be a positive-measure sweep-out set, and let

```text
S=T_A,
tau(x)=min{n>=1:T^n x in A}                                  (0.1)
```

be the induced map and its first-return roof on `(A,mu_A)`.  The proposed
compression route is to replace a superlacunary physical row

```text
0<p_1(m)<...<p_s(m)                                           (0.2)
```

by induced indices `k_i(m)` for which the return cocycle

```text
b(k,x)=sum_(j=0)^(k-1)tau(S^j x)                              (0.3)
```

(with its signed extension) is close to `p_i(m)` on a fixed positive part
of the induced system.  If `S` inherited order-`s` mixing, the aim would be
to apply lower-order mixing in the induced clock, or R-296/R-299 to force an
affine row shape.

The route has a sharper fixed-section endpoint.

> **Uniform return-sum dissipation theorem.**  If `A` is proper and `S=T_A`
> is mixing, then for every finite `K subset Z`,
>
> ```text
> lim_(|t|->infinity) sup_(k in Z)
>   mu_A{b(k)-t in K}=0.                                      (0.4)
> ```
>
> The same conclusion holds after arbitrary fixed stationary endpoint
> decorations
>
> ```text
> b(k,x)+u(S^k x)-v(x).                                      (0.5)
> ```

Thus no deterministic escaping physical gap can be a value of any return
count, even an adaptively selected count `k=k(t)`, on uniformly positive
Palm mass.  For finitely many roles, every finite residual-table event has
probability tending to zero as soon as one physical pairwise gap escapes.

The proof uses the R-296 atom-rigidity theorem and one new tower endpoint.
If (0.4) failed at unbounded return counts, R-296 would give

```text
tau=c+h o S-h.                                               (0.6)
```

Positivity of the roof forces the integer `c>=1`.  If `c>=2`, the Kakutani
tower has the nontrivial eigenvalue `exp(2 pi i/c)`, contradicting mixing of
the original `T`.  If `c=1`, positivity gives `h o S>=h`; probability
preservation makes `h` invariant and hence constant, so `tau=1`.  Kac's
formula then gives `mu(A)=1`.  Therefore a proper mixing section can never
fall into the atomic alternative of R-296.

This yields the exact fixed-base trichotomy:

```text
T_A not mixing / A=X mod 0 and no compression /
proper mixing section with completely diffuse return sums.                (0.7)
```

There are two additional quantitative conclusions.

1. If the inducing set is allowed to depend on `m`, Kac's formula still
   gives the moving-base compression bound

   ```text
   mu(E_m)<=|k_m|/(d_m-L)                                    (0.8)
   ```

   whenever, on `E_m subset A_m`, a sum of `|k_m|` returns lies within `L`
   of a physical gap `d_m>L`.  Hence genuine compression
   `|k_m|=o(d_m)` has vanishing mass in the original probability space,
   independently of `mu(A_m)`.
2. If the complete squared graph defect is represented by one fixed
   nonnegative `c_0` detector of the residual return table, as required in
   R-299, a positive integral forces a finite residual cell.  Formula (0.4)
   then makes that integral vanish.  Thus a proper fixed induced system
   whose base is mixing cannot realize the R-299 positive root-hull
   detector.

These statements do not prove the desired multiple-mixing induction.  The
exact Kakutani formula of R-251 partitions a physical correlation into a
growing diffuse family of bridge cells.  The union of those cells has mass
one even though every individual finite-width cell has mass tending to
zero.  Mixing of `S` cannot be applied after conditioning on the moving
roof-sum selectors.  The new theorem rules out positive-mass compression to
one or finitely many cells; it does not factor the whole diffuse bridge
sum.

All return counts and physical times below are signed.  No moment beyond
Kac integrability, no entropy hypothesis, and no quantitative mixing rate
is used.

---

## 1. Signed return cocycles and the Kakutani tower

Normalize `mu_A=mu(A)^(-1)mu|A`, write `a=mu(A)`, and define

```text
b(k,x)=sum_(j=0)^(k-1)tau(S^j x),                 k>0,
b(0,x)=0,
b(k,x)=-sum_(j=k)^(-1)tau(S^j x),                k<0.         (1.1)
```

Then

```text
S^k x=T^(b(k,x))x,
b(k+l,x)=b(k,x)+b(l,S^k x)                             (1.2)
```

for all signed `k,l` outside one invariant null set.  Kac's formula is

```text
int_A tau dmu_A=1/a.                                      (1.3)
```

The discrete Kakutani tower is

```text
Omega_tau={(x,j):x in A, 0<=j<tau(x)},                       (1.4)
```

with probability

```text
nu(E)=a int_A sum_(j=0)^(tau(x)-1)1_E(x,j)dmu_A(x).          (1.5)
```

Its tower map is

```text
T_hat(x,j)=(x,j+1),                    j+1<tau(x),
T_hat(x,tau(x)-1)=(Sx,0).                                  (1.6)
```

The map `(x,j)|->T^j x` is a mod-zero isomorphism from
`(Omega_tau,nu,T_hat)` to `(X,mu,T)` because `A` sweeps out under the
ergodic transformation `T`.

### Lemma 1.1 (bounded return counts are tight)

For every fixed `K_0`, the family

```text
{b(k):|k|<=K_0}                                             (1.7)
```

is uniformly tight as a finite family of integer-valued random variables.
Consequently, for every finite `L subset Z`,

```text
sup_(|k|<=K_0) mu_A{b(k)-t in L}->0
                         as |t|->infinity.                   (1.8)
```

#### Proof

Each member of (1.7) is finite almost surely by recurrence, and there are
only finitely many members.  A probability measure on `Z` assigns mass
tending to zero to translates of a fixed finite set.  Take the maximum over
the finite family.  QED.

---

## 2. A constant return roof is incompatible with a proper mixing section

The key endpoint is independent of the proposed bad row.

### Theorem 2.1 (constant-cohomology tower endpoint)

Assume both `T` and `S=T_A` are mixing.  If there are a measurable
`h:A->Z` and an integer `c` such that

```text
tau(x)=c+h(Sx)-h(x)                                         (2.1)
```

almost surely, then

```text
c=1,
tau=1 almost surely,
mu(A)=1.                                                    (2.2)
```

#### Proof

First show `c>=1` without integrating `h`.  Since `h` is integer valued,
choose `u in Z` with

```text
mu_A{h=u}>0.                                                (2.3)
```

Mixing of `S` implies that, for every sufficiently large `n`, the event

```text
{h(x)=u,h(S^n x)=u}                                         (2.4)

has positive probability.  Telescoping (2.1) on (2.4) gives

```text
b(n,x)=n c.                                                 (2.5)
```

But every return time is at least one, so `b(n,x)>=n`; hence `c>=1`.

Suppose `c>=2` and put

```text
zeta=exp(2 pi i/c),
F(x,j)=zeta^(j+h(x))            on Omega_tau.                 (2.6)
```

For an interior level, (1.6) gives `F o T_hat=zeta F`.  At the tower top,
(2.1) gives

```text
F(Sx,0)=zeta^(h(Sx))
       =zeta^(tau(x)+h(x))
       =zeta F(x,tau(x)-1).                                  (2.7)
```

Thus `F` is a nonzero eigenfunction of `T_hat`, and hence of `T`, with the
nontrivial eigenvalue `zeta`.  This contradicts mixing.  Therefore `c=1`.

Now (2.1) and `tau>=1` give

```text
h o S>=h.                                                    (2.8)
```

For every integer `q`, the upper-level set `E_q={h>=q}` satisfies

```text
E_q subset S^(-1)E_q.                                       (2.9)
```

The two sets have the same measure, so equality holds modulo null sets.
Ergodicity of `S` makes every `E_q` null or conull.  Since `h` is finite
integer valued almost surely, this forces `h` to be constant.  Equation
(2.1) now gives `tau=1`.  Finally (1.3) gives `a=1`.  QED.

### Remark 2.2

The proof does not assume `h in L1`.  In particular it does not silently
integrate an arbitrary measurable coboundary.  Positivity of the roof and
the tower eigenfunction replace that invalid step.

The mixing hypothesis on the original tower is essential.  A constant roof
`c>=2` over a mixing base has precisely the cyclic eigenvalue in (2.6), and
is not mixing.

---

## 3. Uniform local dissipation over all return counts

Apply R-296 to the mixing base `(A,mu_A,S)` and the integer increment
`D=tau`.  Its cocycle is exactly `b(k,x)`.

### Theorem 3.1 (uniform return-sum dissipation)

Let `T` be nontrivial and mixing, let `0<mu(A)<1`, and assume `S=T_A` is
mixing.  For every finite `K subset Z`,

```text
lim_(|t|->infinity) sup_(k in Z)
  mu_A{b(k,x)-t in K}=0.                                    (3.1)
```

Equivalently, no sequences `t_m` with `|t_m|->infinity` and arbitrary
signed return counts `k_m` can satisfy

```text
mu_A{b(k_m)-t_m in K}>=delta>0.                              (3.2)
```

#### Proof

The concentration/dissipation dichotomy of R-296 says exactly that one of
the following holds:

```text
tau=c+h o S-h;

or

sup_t mu_A{b(k)-t in K}->0 as |k|->infinity                 (3.3)
```

for every finite `K`.  The first alternative contradicts Theorem 2.1
because `A` is proper.  Hence the second alternative holds.

Fix `epsilon>0`.  Choose `K_0` so large that the supremum in (3.3) is below
`epsilon` whenever `|k|>K_0`.  Lemma 1.1 gives `M` such that the same bound
holds for all `|k|<=K_0` whenever `|t|>M`.  This proves (3.1).  QED.

This theorem is stronger than diffusion at a prescribed return index.  The
return count may be selected adversarially as a function of the target
integer `t`; the local mass still vanishes.

### Theorem 3.2 (stationary endpoint decorations)

Under the hypotheses of Theorem 3.1, let `u,v:A->Z` be arbitrary measurable
functions.  Then for every finite `K subset Z`,

```text
lim_(|t|->infinity) sup_(k in Z)
 mu_A{b(k,x)+u(S^k x)-v(x)-t in K}=0.                        (3.4)
```

The conclusion holds simultaneously for every fixed finite family of
endpoint decorations.

#### Proof

For `|k|->infinity`, Corollary 6.5 of R-296 says that failure of (3.4)
along any sequence would again force `tau` to be cohomologous to a constant,
contrary to Theorem 2.1.  For bounded `k`, the finitely many decorated
variables are ordinary finite `Z`-valued random variables, so the translate
of a fixed finite set has probability tending to zero.  Splitting into
large and bounded `|k|` as in Theorem 3.1 proves the uniform statement.  A
finite family is handled by taking the maximum of finitely many thresholds.
QED.

### Corollary 3.3 (finite return tables cannot track a separated row)

Let `t_i(m)`, `0<=i<r`, be deterministic physical times with

```text
min_(i!=j)|t_i(m)-t_j(m)|->infinity.                          (3.5)
```

Let `k_i(m)` be arbitrary signed induced indices.  Give role `i` the
physical read

```text
E_i(m,x)=b(k_i(m),x)+C_i(S^(k_i(m))x)+C_*(x),                  (3.5a)
```

where the `C_i` are fixed stationary endpoint decorations and `C_*` is a
common initial decoration (which cancels from all root differences).  If
`L` is any fixed finite
subset of the root quotient `Z^r/Z(1,...,1)`, then the probability that the
decorated return table differs from `t(m)` by an element of `L` tends to
zero.

#### Proof

Choose two roles `i,j`.  Taking their coordinate difference removes both
the common root translation and `C_*`, and rewrites the physical return
difference as

```text
b(k_i-k_j,S^(k_j)x)
 +u_(ij)(S^(k_i-k_j)S^(k_j)x)-v_(ij)(S^(k_j)x),               (3.6)
```

with `u_(ij)=C_i` and `v_(ij)=C_j`.  After the invariant change of variable
`y=S^(k_j)x`, (3.6) has the form in Theorem 3.2.  Its target is
`t_i(m)-t_j(m)`, which escapes by (3.5), and the image of `L` under the
coordinate-difference map is finite.  Theorem 3.2 proves the assertion.
QED.

Thus a fixed proper induced system whose induced map is mixing cannot put a
uniformly positive Palm mass on even an approximate return realization of
one fully separated physical row.  Separate role-dependent decorations at
the *initial* endpoint are not covered by this corollary: after rerooting
they become moving third-endpoint tests.  The ordinary Kakutani and R-299
clock formulae use the form (3.5a), so no such extra hypothesis is needed
for the application claimed here.

---

## 4. Positive `c_0` detectors and the R-299 endpoint

The previous result treats finite residual cells.  A fixed positive
root-hull detector reduces to such a cell without cancellation.

### Proposition 4.1 (positive detector exclusion)

Retain the hypotheses of Theorem 3.1.  Let `H` be a countable discrete root
group, let `Psi:H->[0,infinity)` belong to `c_0(H)`, and suppose

```text
Psi(0)>0.                                                    (4.1)
```

Let `R_m:A->H` be a residual table whose every nontrivial coordinate
difference is a decorated return sum minus the corresponding target
difference from a row satisfying (3.5).  If `0<=W_m<=M`, then

```text
int_A W_m(x)Psi(R_m(x))dmu_A(x)->0.                           (4.2)
```

#### Proof

Suppose a subsequence of (4.2) is at least `epsilon>0`.  Choose a finite
`L subset H` such that

```text
sup_(g notin L)Psi(g)<epsilon/(2M).                           (4.3)
```

Then

```text
epsilon
 <=M||Psi||_infinity mu_A{R_m in L}+epsilon/2,               (4.4)
```

so the finite residual event has a fixed positive lower bound.  This
contradicts Corollary 3.3.  QED.

R-299 constructs exactly such a `Psi` from the canonical conditional
replica square of a bad pure-top joining.  Proposition 4.1 therefore says:

```text
a fixed proper inducing set + a mixing induced clock
+ a genuine R-299 full positive residual identity
cannot preserve the squared defect.                           (4.5)
```

The qualification “full positive residual identity” is necessary.  A
signed decomposition into many moving bridge cells cannot be replaced by
(4.2) without proving that identity; selecting one favorable signed summand
does not remove cancellation.

---

## 5. Moving inducing sets and the exact Palm-mass ledger

Theorem 3.1 requires one fixed induced system.  If the base `A=A_m` changes
with the bad row, R-296 cannot be applied across `m`.  Kac's formula still
gives a rate-free mass bound for genuine compression.

Let

```text
a_m=mu(A_m),
S_m=T_(A_m),
tau_m:A_m->N,
b_m(k,x)=the signed return sum.                               (5.1)
```

### Theorem 5.1 (moving-base Kac compression bound)

Let `d_m>L>=0`, let `k_m` be signed integers, and let `E_m subset A_m`
satisfy

```text
|b_m(k_m,x)-d_m|<=L                   on E_m                  (5.2)
```

for positive `d_m` (with the analogous absolute-value statement for
negative targets).  Then

```text
mu(E_m)<=|k_m|/(d_m-L).                                      (5.3)
```

Consequently, if `|k_m|=o(d_m)`, then `mu(E_m)->0`, uniformly over all
choices of the moving inducing sets.

#### Proof

Under the Palm probability `mu_(A_m)`, invariance of `S_m` and Kac's
formula give

```text
int |b_m(k_m,x)|dmu_(A_m)(x)=|k_m|/a_m.                      (5.4)
```

On `E_m`, the integrand is at least `d_m-L`.  Markov's inequality gives

```text
mu_(A_m)(E_m)<=|k_m|/[a_m(d_m-L)].                            (5.5)
```

Multiplying by `a_m` proves (5.3).  The signed case uses the definition
(1.1), for which `|b_m(k)|` is a sum of `|k|` positive return times.  QED.

### Corollary 5.2 (bounded observables cannot amplify a compressed carrier)

If a proposed transfer of a physical correlation is supported on `E_m`
and its integrand is bounded by one fixed constant `C`, then its contribution
in the original probability space is at most

```text
C |k_m|/(d_m-L).                                            (5.6)
```

Thus a bounded number of induced steps cannot encode an escaping physical
gap on positive original mass.  More generally, every sublinear induced
compression loses its carrier.  Renormalizing by the reciprocal carrier
mass makes the observables depend on `m` and destroys their fixed bounded or
fixed `L2` status.

This covers the two extreme tower choices.

* If `A_m` is a Rokhlin base whose first return is of order `d_m`, then
  `mu(A_m)=O(1/d_m)` and the original carrier vanishes.
* If `A_m` is nearly full, Kac's mean roof is near one; a return of size
  `d_m` has Palm probability `O(1/d_m)` for a bounded number of steps.

Choosing `|k_m|` comparable to `d_m` avoids (5.6), but then it has not
compressed the physical scale.  Moreover the induced system and its fixed
observables still change with `m`, so no ordinary mixing limit for one
transformation is available.

---

## 6. Mixing is not inherited by arbitrary inducing

The preceding dissipation theorem assumes that `S=T_A` is mixing.  This
cannot be inferred from mixing of `T`, even when `A` is arbitrarily close
to the whole space.

### Theorem 6.1 (near-full cyclic induced factor)

Let `T` be any aperiodic probability automorphism.  For every integer
`q>=2` and every `epsilon>0`, there is a measurable `A` with

```text
mu(A)>1-epsilon                                             (6.1)
```

such that `T_A` has the eigenvalue `exp(2 pi i/q)` and is not mixing.

#### Proof

By the Rokhlin lemma choose `B` for which

```text
B,TB,...,T^(q-1)B                                            (6.2)
```

are disjoint and their union `A` has measure greater than `1-epsilon`.
The first return to `A` advances the phase sets cyclically:

```text
T^iB ->T^(i+1)B,                 0<=i<q-1,
T^(q-1)B ->B.                                                 (6.3)
```

For the last assertion, if the first later hit from `T^(q-1)B` were in
`T^iB`, shifting forward by `q-1-i` would give an earlier return of the
base point to `B`; hence the first `A`-hit is indeed in `B`.  The phase
function equal to `zeta^i` on `T^iB`,
`zeta=exp(2 pi i/q)`, is an eigenfunction of `T_A`.  QED.

This gives the promised fixed-base alternative:

* if `T_A` is not mixing, it cannot serve as an order-`s` auxiliary system;
* if `T_A` is mixing and `A` is proper, Theorem 3.1 destroys every finite
  return-value cell and Proposition 4.1 destroys every fixed positive
  `c_0` residual detector;
* if `A=X` modulo null sets, `tau=1`, `b(k)=k`, and inducing has made no
  change at all.

Mixing of order `s` is stronger than the twofold mixing assumed in
Theorem 3.1, so demanding the exact inheritance needed for a least-order
induction only strengthens this trichotomy.

### Proposition 6.2 (the reverse Kakutani direction also loses mixing)

Let `S` be any mixing automorphism and let `q>=2`.  Form the constant-height
tower

```text
T_q(y,j)=(y,j+1),                 0<=j<q-1,
T_q(y,q-1)=(Sy,0).                                          (6.4)
```

Inducing `T_q` on `Y times {0}` gives exactly `S`, but `T_q` is not mixing:
the phase function `exp(2 pi i j/q)` is a nontrivial eigenfunction.

#### Proof

The first return time to the zeroth level is constantly `q`, and the return
map is `S`.  The displayed phase is multiplied by `exp(2 pi i/q)` under
every application of `T_q`, including the top transition.  QED.

Theorems 6.1 and Proposition 6.2 show failure in both directions.  A mixing
ambient transformation can have a nonmixing induced map on a nearly full
section, and a mixing induced map can sit under a nonmixing tower.

Arbitrary Kakutani equivalence is therefore too flexible for this purpose:
it preserves ergodic orbit structure but not the mixing property required
by the induction.  The choice of section cannot be hidden as a harmless
coordinate change.

---

## 7. Why diffuse bridge sums remain outside the theorem

For a fixed inducing set, the exact tower formula writes a normalized
physical correlation as a sum over return indices and bounded tower levels.
With `n_0=0`, a typical bridge selector is

```text
1_{b(q_i,x)=n_i+l_0-l_i},               i=1,...,r-1.           (7.1)
```

The level labels `l_i` can be truncated uniformly because `tau` is
integrable.  The return indices of a pairwise-separated physical row are
pairwise separated in probability by the ergodic theorem.  These are the
positive R-251 transfer facts.

Theorem 3.1 adds that, for a proper mixing section, every fixed-width cell
in (7.1) has mass tending to zero uniformly over `q_i`.  This does **not**
make their union negligible.  For every `x` and every physical time `n_i`,
there is exactly one active return index and one active tower level.  Thus a
growing diffuse collection of vanishing cells has total mass one.

Nor may one apply mixing of `S` inside each active cell.  The event in
(7.1) is determined by the whole roof block between the endpoints and
changes with `(m,q)`.  The endpoint tests after conditioning on it are
moving observables.  Ordinary mixing is pointwise in fixed observables and
has no estimate uniform over such stopping-time selectors.

Squaring the total signed sum creates two return-index tables.  It does not
automatically become the fixed residual detector of Proposition 4.1; that
requires the shared-clock/full-root-hull identity isolated in R-299.
Relative squares over a clock factor also need not inherit mixing of the
ordinary product system.

Therefore the remaining induced-map bridge is not a persistent atom.  It
is precisely a diffuse stopping-time compatibility problem.  The present
theorem removes all proposed solutions which localize it to one or finitely
many return cells with positive mass.

---

## 8. Strength classification and audits

### 8.1 Strongest proved statements

1. The constant-cohomology endpoint, Theorem 2.1: a mixing Kakutani tower
   over a mixing induced base cannot have a positive integer roof
   cohomologous to a constant unless the section is the whole space.
2. Uniform local dissipation (3.1), including arbitrary selection of the
   return count and arbitrary fixed endpoint decorations.
3. The finite-table and positive-`c_0` detector exclusions,
   Corollary 3.3 and Proposition 4.1.
4. The moving-base Kac estimate (5.3), uniform in the measure and geometry
   of the chosen section.
5. The near-full nonmixing induced-set theorem, Theorem 6.1.

### 8.2 Exact unresolved step

The full Kakutani expansion is a partition into a growing diffuse family of
moving roof-sum bridge events.  A proof would have to factor or remove the
aggregate bridge selector while keeping fixed induced observables and using
only ordinary order-`s` mixing.  No individual cell has positive mass, so
R-296 cannot force an affine clock; the sum nevertheless has mass one.

This remaining statement is an origin-sensitive stopping-time theorem.  It
is not implied by mixing of the induced map and is not supplied by a
Rokhlin tower, Kac's lemma, Palm randomization, or arbitrary Kakutani
equivalence.

### 8.3 Quantifier and circularity audit

* **Signed times.**  Formula (1.1) and every theorem include negative return
  counts.  A signed physical row may first be put in one fixed ordering and
  normalized, without changing pairwise gaps.
* **One fixed system.**  Theorems 2.1--4.1 use one fixed set `A`, one fixed
  induced map `S`, one fixed roof, and fixed endpoint decorations.  Section
  5 explicitly separates the illegal moving-base diagonal.
* **Correct mixing direction.**  Mixing of `T` is used to exclude a tower
  eigenvalue.  Mixing of `S` is a separate stated hypothesis needed for
  R-296.  Neither is inferred from the other.  Theorem 6.1 proves why that
  inference would be false.
* **No integration of an unbounded transfer.**  Theorem 2.1 never integrates
  `h o S-h`.  The sign of the roof, recurrence of an atom of `h`, and the
  explicit eigenfunction handle all possible nonintegrable transfers.
* **No rate.**  R-296 supplies ordinary uniform local dissipation and Kac
  supplies (5.3).  No quantitative rate of mixing is assumed.
* **No cell-to-sum inference.**  Section 7 states explicitly that vanishing
  of every bridge cell does not imply vanishing of their growing union.
* **No special class assumption.**  Rank, entropy, symbolic coding,
  smoothness, and spectral type are absent.  The only conditional input is
  mixing of the proposed induced clock, which is exactly what an
  order-`s` auxiliary proof would need.
* **Fixed observables.**  Endpoint decorations are fixed measurable
  functions.  A bridge event or an inducing base depending on `m` is never
  inserted as a fixed test in a mixing limit.

### 8.4 Registry status

The fixed induced/Kakutani compression route is **closed**: a proper section
with a mixing induced map has completely diffuse return values, while a
nonmixing induced map cannot support the lower-order induction and the full
section is trivial.  The broader induced-return strategy remains blocked at
the diffuse bridge-sum problem in Section 7.  A continuation is material
only if it controls that whole stopping-time sum without localizing to a
finite return cell.
