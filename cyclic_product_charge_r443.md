# R-443: cyclic product extensions and Fourier-charge rematching

## 0. Scope and verdict

Let `N>=2`, let

```text
T_N=T^(times N) on X^N,
(Px)_ell=x_(ell+1 mod N),
S_N=P o T_N.                                         (0.1)
```

The coordinate cycle commutes with `T_N`, so `S_N` is one genuine
invertible `Z`-action.  This branch tests whether its pure powers turn the
Cartesian-copy labels of R-434 into a nonattenuating rematching device.
The answer is no, for an exact reason.

1. For every finite arity `k>=2`,

   ```text
   S_N is k-fold mixing  iff  T is k-fold mixing.     (0.2)
   ```

   In particular `S_N` inherits every lower mixing order of a least-order
   witness and fails at exactly the same first order.
2. If a bad `T`-row has residues `a_i` modulo `N`, its `S_N`-cluster is
   exactly `lambda^(tensor N)` with role `i` cyclically twisted by
   `P^(a_i)`.  Residue-adapted coordinate reads reproduce the original bad
   correlation term by term.  The twists describe a cluster produced by
   pure powers; undoing or averaging them uses separate centralizer maps,
   not powers of `S_N`.
3. For normalized copy-Fourier modes of charges `q_i in Z/NZ`, centered
   base reads `f_i`, and

   ```text
   c=int product_i f_i d lambda,
   beta_N=N^(1-r/2),                                  (0.3)
   ```

   the exact residue-twisted cluster correlation is

   ```text
   beta_N c 1_(sum_i q_i=0) omega^(sum_i q_i a_i).    (0.4)
   ```

   Thus cyclic time residues only add the character phase; they do not
   change the Hellinger-size coefficient.
4. Fixing one target charge leaves `N^(s-1)` remote charge splittings,
   where `s=r-1`.  Every splitting has coefficient
   `beta_N=N^((1-s)/2)`, and

   ```text
   N^(s-1) beta_N^2=1.                                (0.5)
   ```

   The product cochannel is exactly the base cochannel tensored with this
   charge-splitting isometry.  Its adjoint gives

   ```text
   C_N^*C_N Phi_q f=Phi_q(C^*C f).                    (0.6)
   ```

   Strict softness is preserved, not amplified or hardened.
5. The normalized charge splitter is coassociative and remains an isometry
   through arbitrary depth.  Residue twists add unit phases.  At depth `d`
   there are `N^((s-1)d)` leaves of modulus
   `N^((1-s)d/2)`; their squared mass is again one.  This is an exact
   isometric stress against a norm contradiction from charge multiplicity.
6. Nonzero charge projections are not positive maps.  Positive averaging
   over independent cyclic centralizer twists selects an independently
   rematched mode only with coefficient at most `beta_N`; uniform averaging
   attains that coefficient in the zero-charge sector.  Pure `S_N` powers
   preserve charge and cannot perform this averaging.

R-372 already proves replicated reducing spectra, R-430 the static
coefficientwise Banach stress, and R-434/R-436 the Cartesian Gaussian-chaos
and arbitrary-positive-alignment attenuation theorems.  They are not
repeated here.  The new content is the exact genuine-power, residue, charge,
adjoint, and centralizer ledger for (0.1).

No new lower-order correlation is forced and no unrestricted order descent
is claimed.

---

## 1. Powers, a cyclic-root conjugacy, and all signed times

Indices in this note lie in `G=Z/NZ`.  From (0.1), for every integer `n`,
positive or negative,

```text
(S_N^n x)_ell=T^n x_(ell+n),
S_N^n=P^n T_N^n,
S_N^N=(T^N)^(times N).                               (1.1)
```

The signed formula follows because `P` and `T_N` commute and are both
invertible.

There is also a useful exact conjugacy.  Put

```text
(Hx)_ell=T^ell x_ell.                                (1.2)
```

Then

```text
H S_N H^(-1)(y_0,...,y_(N-1))
 =(y_1,...,y_(N-1),T^N y_0).                         (1.3)
```

Thus `S_N` is conjugate to the cyclic root which applies `T^N` at the one
wrap.  In particular the visible coordinate cycle is not a finite factor
of `S_N` when `T` is mixing.

### Lemma 1.1 (powers preserve and reflect every fixed mixing order)

Let `R` be invertible, let `h>=1`, and let `M_k(R)` denote mixing of an
arbitrary separated `k`-tuple.  Then

```text
M_k(R) iff M_k(R^h).                                  (1.4)
```

#### Proof

The forward implication follows by restricting all times to multiples of
`h`.  Conversely, given a separated signed array `n_i(m)`, pass inside a
hypothetical bad subsequence until

```text
n_i(m)=h q_i(m)+b_i,       0<=b_i<h,                 (1.5)
```

with all `b_i` fixed.  The `q_i(m)` remain pairwise separated, and

```text
F_i o R^(n_i(m))=(F_i o R^b_i) o (R^h)^(q_i(m)).     (1.6)
```

The fixed-residue observables in (1.6) are controlled by `M_k(R^h)`.
There are finitely many residue vectors, so the subsequence argument proves
the full limit.  QED.

### Lemma 1.2 (finite products preserve and reflect order `k`)

For every finite `N`,

```text
M_k(T^(times N)) iff M_k(T).                          (1.7)
```

#### Proof

For rectangle tensor functions, the `k`-point correlation of the product
system is the product of `N` ordinary `k`-point correlations.  Approximation
by finite sums of rectangles proves the forward direction.  A coordinate
projection is a factor map and proves the reverse direction.  QED.

### Theorem 1.3 (exact mixing-order criterion)

For every `k>=2`, (0.2) holds.

#### Proof

Apply Lemma 1.1 to `S_N`, use (1.1), apply Lemma 1.2, and apply Lemma 1.1
to `T`:

```text
M_k(S_N)
 iff M_k(S_N^N)
 iff M_k((T^N)^(times N))
 iff M_k(T^N)
 iff M_k(T).                                          (1.8)
```

All residue passages in this chain allow arbitrary signed times.  QED.

---

## 2. Exact transport of a bad cluster

Let `r=s+1>=3`, and suppose that after normalization and passage to a
subsequence

```text
lambda_m=Law_mu(T^(p_0(m))x,...,T^(p_s(m))x)->lambda, (2.1)
```

where the times are pairwise separated and every proper role marginal of
`lambda` is product.  Pass once more so that

```text
p_i(m)=a_i mod N                                     (2.2)
```

for fixed `a_i in G`.  Normalizing `p_0=0` gives `a_0=0`.

Group the roles of the product row by role first and copy second.  The
`T_N` row law is exactly `lambda_m^(tensor N)`.  Equation (1.1) therefore
gives the `S_N` row law

```text
Lambda_m^S
 =(P^(a_0) times ... times P^(a_s))_*
     lambda_m^(tensor N),                            (2.3)
```

and hence

```text
Lambda_m^S -> Lambda_a
 :=(P^(a_0) times ... times P^(a_s))_*
     lambda^(tensor N).                              (2.4)
```

The twists are invertible and preserve every role marginal, so `Lambda_a`
is nonproduct with product proper marginals whenever `lambda` is.

There is no attenuation if role-adapted coordinate reads are permitted.
Let

```text
j_ell f(x)=f(x_ell).                                 (2.5)
```

For every `m` satisfying (2.2), (1.1) gives the termwise identity

```text
int_(X^N) product_i
   [j_(-a_i)f_i] o S_N^(p_i(m)) dmu^N
 =int_X product_i f_i o T^(p_i(m)) dmu.              (2.6)
```

Thus `S_N` carries the original failure by pure powers and fixed
observables, in agreement with Theorem 1.3.  The observables in (2.6) are
role-specific.  If all roles read the same copy slot, distinct residues
send them to independent source tracks and a centered proper block kills
the limit.  The cyclic product extension therefore does not by itself
solve a homogeneous-untyping problem.

Equation (2.3) must be interpreted carefully.  The role twists arise from
the actual powers `S_N^(p_i(m))`.  Once the cluster is formed, applying
`P^(-a_i)` separately to its roles is a centralizer relabeling.  It is not a
common power of `S_N` and supplies no new orbit correlation.

---

## 3. Exact Fourier-charge correlations

Let

```text
omega=exp(2 pi i/N),
Phi_q f=N^(-1/2)sum_(ell in G)omega^(-q ell)j_ell f. (3.1)
```

For centered `f`, the maps `Phi_q:L2_0(mu)->L2(mu^N)` are isometries with
orthogonal ranges, and

```text
U_P Phi_q=omega^q Phi_q,
U_(S_N)^n Phi_q f=omega^(qn)Phi_q(U_T^n f)            (3.2)
```

for every signed `n`.

### Theorem 3.1 (charge conservation with residue phase)

Let centered `f_0,...,f_s` be bounded and put

```text
c=int product_(i=0)^s f_i(x_i) d lambda.             (3.3)
```

For arbitrary charges `q_i in G`, exactly

```text
int product_i Phi_(q_i)f_i d Lambda_a
 =N^(1-r/2)c 1_(sum_iq_i=0)
      omega^(sum_iq_i a_i).                          (3.4)
```

Equivalently, the left side is the limit of the genuine `S_N`-power
correlation along (2.1)--(2.2).

#### Proof

First take `a_i=0`.  Expanding (3.1) under
`lambda^(tensor N)` gives

```text
N^(-r/2) sum_(ell_0,...,ell_s)
 omega^(-sum_iq_iell_i)
 product_(b in G)
   [int product_(i:ell_i=b)f_i d lambda].            (3.5)
```

If the copy indices are not all equal, every occupied copy contains a
proper role set.  Its `lambda` marginal is product, and the centered product
in that factor is zero.  Thus only
`ell_0=...=ell_s=ell` survives.  The remaining character sum is `N` when
`sum_iq_i=0` and zero otherwise, proving (3.4) without twists.

Since `Phi_q(P^a x)=omega^(qa)Phi_q(x)`, applying the role twists in (2.4)
adds the displayed phase.  QED.

Charge conservation makes (3.4) invariant under a common normalization of
all times: adding the same residue to every `a_i` multiplies the answer by
`omega^(b sum_iq_i)=1`.  Thus no hidden choice of the zero time occurs.

There are `N^(r-1)` neutral charge tuples.  Summing the squared coefficients
in (3.4) gives

```text
sum_(sum_iq_i=0)|N^(1-r/2)c|^2=N|c|^2.              (3.6)
```

This is exactly the linear energy of `N` independent copies.  It is the
finite cyclic form of the replicated chi-square lower bound in R-372, not a
dimension-free contradiction.

---

## 4. The cochannel is a charge-splitting isometry

Distinguish role zero as target and let

```text
C:L2(mu)->L2(mu^s)                                   (4.1)
```

be the cochannel of `lambda`.  If `f` is centered, `y=Cf` lies in the full
remote top sector:

```text
E_jy=0,                  1<=j<=s.                    (4.2)
```

The cochannel of `lambda^(tensor N)` is

```text
C_N=C^(tensor N).                                    (4.3)
```

For a top-sector `y`, use the matched and independently indexed embeddings
of R-434,

```text
L_ell y=y(x_(1,ell),...,x_(s,ell)),
M_v y=y(x_(1,v_1),...,x_(s,v_s)),                    (4.4)
```

and define their Fourier versions

```text
B_qy=N^(-1/2)sum_ell omega^(-qell)L_ell y,

D_(q_1,...,q_s)y
 =N^(-s/2)sum_(v in G^s)omega^(-sum_jq_jv_j)M_vy.   (4.5)
```

Top-sector centering makes the `B_q` mutually orthogonal isometries and the
`D_qvec` mutually orthogonal isometries.

### Theorem 4.1 (exact charge splitter and adjoint)

Put

```text
beta=N^((1-s)/2)=N^(1-r/2).                          (4.6)
```

Then

```text
C_N Phi_q f=B_q(Cf),                                 (4.7)

B_qy=beta sum_(q_1+...+q_s=q)D_(q_1,...,q_s)y,       (4.8)

C_N^*D_(q_1,...,q_s)y
 =beta Phi_(q_1+...+q_s)(C^*y).                      (4.9)
```

Consequently

```text
C_N^*C_N Phi_q f=Phi_q(C^*C f).                      (4.10)
```

#### Proof

The coordinatewise product kernel gives

```text
C_Nj_ell f=L_ell(Cf),                                (4.11)
```

and summing with the Fourier weights proves (4.7).

Fourier inversion in all remote copy labels gives

```text
M_(ell,...,ell)y
 =N^(-s/2)sum_(qvec in G^s)
    omega^(ell sum_jq_j)D_qvec y.                    (4.12)
```

Insert (4.12) in `B_q`; the sum over `ell` imposes
`sum_jq_j=q` and leaves the coefficient (4.6).  This proves (4.8).

For (4.9), first consider `M_vy`.  Conditional on the target copy vector,
different copies of `lambda` are independent.  If the entries of `v` are
not all equal, the remote roles split into at least two proper groups.  The
target is independent of every such proper remote group, so their
conditional law is `mu^s`, and the conditional mean of the top-sector `y`
is zero.  If `v=(ell,...,ell)`, the conditional mean is
`j_ell(C^*y)`.  Hence

```text
C_N^*M_vy=1_(v diagonal)j_ell(C^*y).                 (4.13)
```

Insert (4.13) in the definition of `D_qvec` to obtain (4.9).  Finally use
(4.7)--(4.9): there are `N^(s-1)` solutions of
`sum_jq_j=q`, and

```text
N^(s-1)beta^2=1.                                     (4.14)
```

This proves (4.10).  QED.

For the residue-twisted cluster (2.4), with `a_0=0`, the corresponding
cochannel satisfies

```text
C_(N,a)Phi_q f
 =beta sum_(sum_jq_j=q)
    omega^(-sum_ja_jq_j)D_qvec(Cf).                 (4.15)
```

An unnormalized target twist adds `omega^(a_0q)`.  All coefficients in
(4.15) still have modulus `beta`, and its adjoint cancels the phases.
Thus (4.10) is unchanged.

### Charge-label formulation

On `ell_2(G)`, define

```text
W_N e_q=beta sum_(q_1+...+q_s=q)
                e_(q_1,...,q_s).                    (4.16)
```

Equation (4.14) and disjointness of the charge fibers give

```text
W_N^*W_N=I.                                          (4.17)
```

Under the natural one-copy word-sector identifications, Theorem 4.1 says

```text
C_N=W_N tensor C.                                    (4.18)
```

For the binary splitter

```text
Delta e_q=N^(-1/2)sum_(a+b=q)e_a tensor e_b,         (4.19)
```

one has exactly

```text
(Delta tensor I)Delta=(I tensor Delta)Delta.         (4.20)
```

Both sides are `N^(-1)sum_(a+b+c=q)e_a tensor e_b tensor e_c`.
The `s`-ary map (4.16) is the corresponding iterated coproduct.  After
depth `d`, each source charge has `N^((s-1)d)` descendants, each of modulus
`beta^d`, so the total squared coefficient remains one.  Residue phases are
diagonal unitaries on the descendants and do not change this ledger.

Thus charge multiplicity supplies an exact coassociative isometry, not a
norm amplification.  If `C^*C f=tau f`, then every `Phi_qf` has the same
round-trip eigenvalue `tau`.  For the hard finite-group secret-sharing
cochannel of R-430, `C` is an isometry on every `L^p`; its Cartesian product
and cyclic twists give the endpoint stress.  That static hard joining is
not asserted to have off-diagonal origin, but it rules out a contradiction
using only positivity, charge recursion, and norm growth.

---

## 5. Positivity cannot select the charge multiplicity for free

The orthogonal projection onto charge `q` is

```text
E_q=N^(-1)sum_(a in G)omega^(-qa)U_P^a.              (5.1)
```

Only `E_0` is a positive conditional expectation.  For `q!=0`, one has
`E_q1=0` but `E_q!=0`; a positive map sending `1` to zero must vanish on
the whole order interval and hence be zero.  Therefore the nonzero Fourier
sector projections used in the Hilbert calculation are not Markov maps.

There is a legitimate positive cyclic-centralizer average.  For a
probability `nu` on `G^s`, let

```text
A_nu=sum_(a in G^s)nu(a)
  U_(P^(a_1) times ... times P^(a_s)).                (5.2)
```

This is positive, unital, state preserving, and commutes with the remote
product action.  If

```text
nuhat(qvec)=sum_a nu(a)omega^(sum_ja_jq_j),           (5.3)
```

then (4.8) gives exactly

```text
A_nu B_qy
 =beta sum_(sum_jq_j=q)nuhat(qvec)D_qvec y.          (5.4)
```

Since `|nuhat|<=1`, every individual independently rematched charge mode
has coefficient at most `beta`.  In particular, if (5.4) is exactly
`cD_qvec y`, then

```text
|c|<=beta.                                           (5.5)
```

For uniform `nu`, (5.4) becomes

```text
A_nu B_0y=beta D_(0,...,0)y,
A_nu B_qy=0                 for q!=0.                (5.6)
```

This is the cyclic-subgroup version of the Hellinger attenuation in R-434.
R-436 proves, by a different all-moment argument, that even arbitrary exact
positive Markov alignments must have coefficient tending to zero.  Formula
(5.5) shows directly that the genuine cyclic centralizer pays the explicit
`beta` cost; no Gaussian or chaos calculation is repeated here.

---

## 6. Pure powers versus role-specific centralizer twists

The following operations must not be conflated.

### 6.1 A pure power of the one action

On charge `q`, (3.2) says

```text
U_(S_N)^n=omega^(qn)U_(T_N)^n.                       (6.1)
```

It preserves the charge sector.  A common pure power on all remote roles
preserves every matching of copy labels; it cannot turn the `N` diagonal
labels into `N^s` independent labels.

### 6.2 An index-only centralizer twist

The map `P^a` commutes with `S_N`, but in a nontrivial mixing system it is
not normally a power of `S_N`.  Indeed,

```text
P^a=S_N^n  =>  T_N^n=P^(a-n)
             => T_N^(nN)=I.                          (6.2)
```

Mixing excludes the last equality for `n!=0`; then `a=0` as well.  The
identity

```text
P^a=S_N^a T_N^(-a)                                   (6.3)
```

uses a second commuting action.  Treating its two factors as independent
time directions would abandon the promised one-`Z` provenance.

Role-specific `P^(a_j)` maps move a perfect diagonal matching to one shifted
perfect matching.  Averaging them gives (5.4), but that averaging is an
additional centralizer Markov operation, not one row of powers.

### 6.3 Role-specific powers of `S_N`

Applying `S_N^(a_j)` separately to remote role `j` rotates its copy index
and also applies `T^(a_j)` to its payload.  It therefore changes `y` by
role-specific time shifts.  Dropping those shifts and retaining only the
copy rotation silently replaces a pure power by the centralizer map in
Section 6.2.

The twists in the actual cluster (2.4) are legitimate because the complete
time `p_i(m)`, including its `T` component, generated them before the limit.
They yield the fixed phases in (3.4) and (4.15); they do not supply a family
of freely selectable rematchings after the limit.

### 6.4 Signed rows and common normalization

Every formula above holds for negative powers.  In an arbitrary signed bad
row, pass to one ordering only when needed for the definition of separation,
then pass to the finite residue vector (2.2).  Division by `N` preserves
divergence of every absolute pairwise difference.  A common time shift
changes all residues equally; charge conservation cancels its phase.  No
one-sided or positive-time hypothesis is present.

---

## 7. Final frontier

The finite cyclic product extension succeeds at one limited task: it places
the Cartesian copy rotation inside a genuine mixing `Z`-action without
changing the least failed mixing order.  It does not turn cyclic phases into
independent-copy rematching.

The complete quantitative ledger is

```text
one target charge
 ->N^(s-1) conserved remote charge tuples,

coefficient per tuple=N^((1-s)/2),

sum of squared coefficients=1,

round-trip spectrum=the base spectrum.               (7.1)
```

Counting charge sectors without their normalization gives a spurious norm
growth.  Selecting sectors uses nonpositive Fourier projections.  Positive
cyclic averaging restores an independently rematched mode only at the same
vanishing Hellinger scale already isolated in R-434, while pure powers merely
add residue phases and physical time shifts.

For each fixed `N`, the construction is one genuine action and the twisted
joining is its genuine off-diagonal cluster.  If desired, all finite `N` can
be placed in the countable product `product_N S_N`, which is mixing whenever
`T` is; the observables, charge algebras, and rematching maps still move with
`N`, so this supplies no uniform use of ordinary mixing.

Accordingly the charge-sector route ends in an exact isometric stress.  A
successful order descent would need an additional one-row identity producing
a nonattenuating **positive** passage from matched to independently rematched
copy labels.  Neither the powers of `S_N` nor its finite cyclic centralizer
provides such an identity.
