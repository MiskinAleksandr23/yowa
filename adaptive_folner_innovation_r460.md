# R-460 — Adaptive gaps, Foelner completion, and the zero-entropy innovation boundary

## 0. Scope and exact outcome

Let `T` be an invertible mixing probability-preserving transformation and
let `alpha` be a nontrivial finite partition.  R-454 shows that a finite
top-order secret of size `delta>0` can be repeated at recursively selected
common translates `t_1,...,t_M` with temporal redundancy `R_M=o(M)`, and
hence with total top information at least `M delta-o(M)`.  This note asks
whether adaptive gaps, many spacings, Foelner tilings, Rokhlin towers, or
the R-425 arity lift can turn that sparse linear information into a
positive integer-time entropy density.

The answer furnished by entropy alone is exact and negative.

1. If `h_mu(T,alpha)=0` and a set `E_M` of `M` times satisfies

   ```text
   H(alpha^(E_M)) >= eta M,             eta>0,        (0.1)
   ```

   then `E_M` has zero density in every Foelner set containing it.  In
   particular, its cardinality divided by the length of its interval hull
   tends to zero.
2. Zero entropy gives a finite one-sided decoder at every fixed accuracy.
   If

   ```text
   partial_K^+ F={t in F:{t+1,...,t+K} not subset F},
   ```

   then for every `epsilon>0` some fixed `K=K(alpha,epsilon)` satisfies

   ```text
   H(alpha^F)
      <=epsilon |F|+H(alpha)|partial_K^+F|             (0.2)
   ```

   for every finite `F subset Z`.  Thus completing a sparse innovation
   set to an interval, a union of long intervals, a Rokhlin tower shape,
   or any Foelner set makes its information a boundary term plus
   `epsilon|F|`.
3. There is also an exact conditional-secret inequality.  For two
   stationary finite-valued processes `A,B`, arbitrary finite blocks
   `(U_j,V_j)=(A^(E_j),B^(E_j))`, and their common union `F`,

   ```text
   sum_j I(U_j;V_j | U_<j,V_<j)
      <= I(A^F;B^F) <= H(A^F).                        (0.3)
   ```

   Applied to a complementary cut of a proper-product joining over a
   zero-entropy system, the right side is `o(|F|)` along Foelner sets.
   Therefore a positive-density family of shifted copies has vanishing
   average *conditional* secret, although every copy can have the same
   positive unconditional secret.
4. This loss is not an artefact of weak mixing.  A mixing-of-all-orders
   zero-entropy Gaussian system admits, for every `M`, a spacing `q_M`
   such that each of the `q_M` residue-class blocks of length `M` is as
   close to iid as desired, while their union is one interval and has
   `o(Mq_M)` entropy.  Almost the entire sum of the residue-class
   entropies is cross-class redundancy.
5. A finite linear Singer-cycle model is an exact hard/noisy-parity
   stress.  Every translate of one `d`-site block consists of independent
   fair bits and determines the whole state; all distinct time symbols
   are pairwise independent.  Nevertheless all translated blocks repeat
   the same `d` bits.  The associated proper-product `r`-role joining has
   the same positive top defect on every translate, but after the first
   block every conditional top defect is zero.  Conditional squaring sends
   the noise parameter `theta` to `theta^2`; it copies one syndrome and
   never creates independent syndrome entropy.

The result does not prove multiple mixing.  Its exact remaining
quantifier gap is uniformity over the moving row partitions.  Formula
(0.2) says

```text
for every fixed partition beta and epsilon
there exists K(beta,epsilon).                         (0.4)
```

An order-descent argument would need one `K` for the moving family

```text
beta_m=join_i T^(-p_i(m))alpha_i,                     (0.5)
```

or a uniform positive conditional-secret increment over a
positive-density translated family.  Zero entropy supplies neither
statement.  The physical off-diagonal limit also requires every finite
block and finite translate family to be frozen before `m->infinity`.
No limit in this note is exchanged across that boundary.

All entropies are finite Shannon entropies with natural logarithms.

---

## 1. Notation and the entropy profile

For a finite `F subset Z`, write

```text
alpha^F=join_(t in F)T^(-t)alpha,
E_alpha(F)=H_mu(alpha^F),
h_0=H_mu(alpha).                                      (1.1)
```

For `L>=1`, put

```text
e_alpha(L)=E_alpha({0,...,L-1}).                      (1.2)
```

Stationarity and entropy subadditivity give

```text
e_alpha(L+M)<=e_alpha(L)+e_alpha(M),                  (1.3)
```

and therefore

```text
h_mu(T,alpha)=lim_(L->infinity)e_alpha(L)/L.          (1.4)
```

Throughout Sections 2--8 we assume

```text
h_mu(T,alpha)=0.                                      (1.5)
```

The same notation applies when `alpha` is itself a fixed orbit-block
partition `P^G`.  Its entropy rate is still zero.

---

## 2. Adaptive mixing selection forces zero hull density

### Theorem 2.1 (adaptive almost-independent names)

Assume only that `T` is twofold mixing.  Let `(epsilon_j)_(j>=2)` be
positive and let `(g_j)_(j>=2)` be arbitrary prescribed positive gap
bounds.  There are increasing integers `t_1,t_2,...` with

```text
t_j-t_(j-1)>=g_j                                      (2.1)
```

and

```text
H(T^(-t_j)alpha |
  join_(k<j)T^(-t_k)alpha)>=h_0-epsilon_j.            (2.2)
```

Consequently, for `E_M={t_1,...,t_M}`,

```text
E_alpha(E_M)>=Mh_0-sum_(j=2)^M epsilon_j.             (2.3)
```

#### Proof

After `t_1,...,t_(j-1)` have been selected, their join is one fixed finite
partition `beta_j`.  Twofold mixing, applied atom by atom to `beta_j` and
`T^(-n)alpha`, gives convergence of the finite joint law to the product
law as `n->infinity`.  Entropy is continuous on a fixed finite simplex,
so

```text
H(T^(-n)alpha|beta_j)->H(alpha)=h_0.                  (2.4)
```

Choose `t_j` beyond both the prescribed gap and the threshold in (2.4).
The entropy chain rule gives (2.3).  QED.

### Theorem 2.2 (quantitative hull-density bound)

Normalize `t_1=0` and put

```text
L_M=t_M-t_1+1,
bar_epsilon_M=M^(-1)sum_(j=2)^M epsilon_j.            (2.5)
```

Whenever `bar_epsilon_M<h_0`,

```text
M/L_M
 <= [e_alpha(L_M)/L_M]/[h_0-bar_epsilon_M].          (2.6)
```

In particular, if `bar_epsilon_M->0`, then

```text
M/L_M->0.                                             (2.7)
```

#### Proof

The selected partition is coarser than the complete hull partition, so

```text
M(h_0-bar_epsilon_M)
 <=E_alpha(E_M)
 <=e_alpha(L_M).                                      (2.8)
```

Divide by `L_M(h_0-bar_epsilon_M)` and use (1.5).  QED.

Thus mixing can create maximal sequence entropy at adaptively selected
times even in a zero-entropy system, but the selection threshold must
force those times to have zero ordinary density.  No rate of this escape
is available: the gaps in Theorem 2.1 may grow faster than any prescribed
sequence.

---

## 3. The universal finite-decoder boundary law

### Lemma 3.1 (fixed-accuracy one-sided decoder)

For every `epsilon>0` there is `K>=1` such that

```text
H(alpha | join_(j=1)^K T^(-j)alpha)<epsilon.          (3.1)
```

#### Proof

The entropy-rate formula for an invertible stationary finite process is

```text
h_mu(T,alpha)
 =H(alpha | join_(j=1)^infinity T^(-j)alpha).         (3.2)
```

The finite conditional entropies decrease to the right side of (3.2).
Use (1.5).  QED.

For finite `F subset Z`, define its one-sided `K`-boundary by

```text
partial_K^+F
 ={t in F:{t+1,...,t+K} not subset F}.               (3.3)
```

### Theorem 3.2 (innovation is a boundary term)

If `K` satisfies (3.1), then for every finite `F subset Z`,

```text
E_alpha(F)
 <=epsilon|F|+h_0|partial_K^+F|.                     (3.4)
```

#### Proof

List the elements of `F` in decreasing order and apply the entropy chain
rule.  If `t notin partial_K^+F`, all of
`t+1,...,t+K` have already appeared in the conditioning sigma-algebra.
The corresponding conditional entropy is at most (3.1), by stationarity
and monotonicity under additional conditioning.  At a boundary point use
the crude bound `h_0`.  Summing proves (3.4).  QED.

### Corollary 3.3 (uniform Foelner form)

If `(F_n)` is any Foelner sequence of finite subsets of `Z`, then

```text
E_alpha(F_n)/|F_n|->0.                                (3.5)
```

#### Proof

For fixed `K`,

```text
|partial_K^+F|
 <=sum_(j=1)^K |F triangle (F-j)|.                   (3.6)
```

Divide (3.4) by `|F_n|`, use the Foelner property, and then let
`epsilon->0`.  QED.

For a union of `J` integer intervals, each of length at least `K`, one has

```text
|partial_K^+F|<=JK,
E_alpha(F)<=epsilon|F|+JKh_0.                        (3.7)
```

The usual height-`H` Rokhlin tower has the interval level shape
`{0,...,H-1}`; hence its finite name has the same upper bound

```text
e_alpha(H)<=epsilon H+Kh_0.                          (3.8)
```

A Rokhlin base does not make the level labels independent.  It may depend
on the entire finite name, and conditioning on the base destroys the
stationary law used by mixing.  Any tower argument which sums one
unconditional defect per level must therefore supply a new conditional
innovation statement; tower geometry alone supplies none.

### Corollary 3.4 (positive-entropy subsets cannot occupy positive density)

Let `E_n subset F_n`, where `(F_n)` is Foelner, and suppose for one
`eta>0` that

```text
E_alpha(E_n)>=eta|E_n|.                              (3.9)
```

Then

```text
|E_n|/|F_n|->0.                                      (3.10)
```

#### Proof

Monotonicity, (3.4), and (3.9) give

```text
eta|E_n|
 <=epsilon|F_n|+h_0|partial_K^+F_n|.                 (3.11)
```

Take a limsup, use the Foelner property, and then let `epsilon->0`.
QED.

This proves that thickening an adaptively selected set until it becomes a
positive-density subset of a Foelner carrier necessarily destroys its
linear innovation.

---

## 4. Multiple spacings and the conditional-secret packing inequality

The loss under completion can be stated directly for the secret rather
than only for one-role entropy.

Let `(A_t,B_t)_(t in Z)` be an arbitrary stationary finite-valued pair of
processes.  For finite sets `E_1,...,E_J`, put

```text
U_j=A^(E_j),       V_j=B^(E_j),
F=union_(j=1)^J E_j.                                 (4.1)
```

Repeated coordinates in these block variables cause no problem.

### Theorem 4.1 (sequential conditional secrets are globally budgeted)

For every ordering of the blocks,

```text
sum_(j=1)^J I(U_j;V_j | U_<j,V_<j)
 <=I(A^F;B^F)
 <=H(A^F).                                            (4.2)
```

#### Proof

Let

```text
D_j=I(U_1,...,U_j;V_1,...,V_j).                      (4.3)
```

For `U=U_j`, `V=V_j`, `U_o=U_<j`, and `V_o=V_<j`, the
chain rule gives the exact expansion

```text
D_j-D_(j-1)
 =I(U_o;V|V_o)+I(U;V_o|U_o)+I(U;V|U_o,V_o).          (4.4)
```

All three terms are nonnegative.  Hence the last term is at most the
increment.  Sum over `j`.  The full block vectors generate exactly
`A^F` and `B^F`, so `D_J=I(A^F;B^F)`.  The second inequality in (4.2) is
the elementary bound on mutual information.  QED.

Now let `lambda` be an invariant proper-product `r`-fold joining of copies
of a zero-entropy transformation.  Choose any nonempty proper role set
`C subset [r]`; let `A_t` be the finite observations of the roles in `C`
and `B_t` those in `C^c`.  The processes within each side are independent,
but that fact is not needed for (4.2).  Their entropy rates are zero,
since each is a factor of a finite product of zero-entropy systems.
Therefore, along every Foelner sequence `F_n`,

```text
I(A^(F_n);B^(F_n))=o(|F_n|).                         (4.5)
```

If `E_(n,j)=E_n+a_(n,j)` are translated copies and their union is `F_n`,
(4.2) gives

```text
sum_(j=1)^(J_n)
 I(A^(E_(n,j));B^(E_(n,j)) |
   A^(E_(n,<j)),B^(E_(n,<j)))
 =o(|F_n|).                                           (4.6)
```

In particular, if

```text
J_n|E_n|>=c|F_n|,              c>0,                  (4.7)
```

then the average conditional secret per incidence is `o(1)`:

```text
[J_n|E_n|]^(-1)sum_j I( ... ) ->0.                   (4.8)
```

Every translated copy can nevertheless have the same unconditional
secret

```text
I(A^(E_n+a);B^(E_n+a))=I(A^(E_n);B^(E_n)).           (4.9)
```

Thus stationarity plus a bounded-overlap or positive-incidence Foelner
packing does not turn the unconditional quantities in (4.9) into
additive messages.  What is missing is precisely a lower bound on the
conditional terms in (4.6).

The analogous one-role identity is also useful.  With
`Z_j=alpha^(E_j)`,

```text
sum_j H(Z_j)-H(alpha^F)                              (4.10)
```

is the total redundancy among the block variables.  If every
`H(Z_j)>=eta|E_j|`, the incidences have positive density, and `F` is
Foelner, then (4.10) is linear in the number of incidences.  Adding more
spacings moves information into cross-spacing redundancy; it does not
increase the entropy of the union.

---

## 5. A mixing-of-all-orders zero-entropy residue-class stress

The preceding collapse occurs even in systems which already mix of every
order.

We use the standard Gaussian existence theorem in the following exact
form.

### Gaussian existence fact

Let `sigma` be a symmetric continuous singular Rajchman probability on
the circle.  The stationary Gaussian shift with spectral measure `sigma`
is mixing of every finite order, because covariances between separated
Gaussian blocks tend to zero.  Its Kolmogorov--Sinai entropy is zero by
the Gaussian entropy theorem for singular spectral type.  Symmetric
continuous singular Rajchman probabilities exist.

Fix such a system and a nontrivial finite partition `alpha`; put
`h_0=H(alpha)>0`.  Let `eta_M>0` tend to zero.  For each **fixed** `M`,
mixing of order `M` gives, as `q->infinity`,

```text
Law(alpha,T^(-q)alpha,...,T^(-(M-1)q)alpha)
 ->Law(alpha)^tensor M.                              (5.1)
```

Choose `q_M` so large that

```text
H(alpha^({0,q_M,...,(M-1)q_M}))
 >=M(h_0-eta_M).                                     (5.2)
```

For `0<=a<q_M`, set

```text
E_(M,a)={a+jq_M:0<=j<M}.                             (5.3)
```

The `q_M` sets in (5.3) partition

```text
F_M={0,...,Mq_M-1}.                                  (5.4)
```

By stationarity, every residue block obeys (5.2).  On the other hand,
zero entropy gives

```text
H(alpha^(F_M))=o(Mq_M).                              (5.5)
```

Consequently the total correlation among the `q_M` residue-block
variables is

```text
sum_(a=0)^(q_M-1)H(alpha^(E_(M,a)))
   -H(alpha^(F_M))
 >=Mq_M(h_0-eta_M)-o(Mq_M).                          (5.6)
```

After division by `Mq_M`, the right side tends to `h_0`.  Thus all
residue classes separately look asymptotically iid at their selected
`M` sites, while their union has zero entropy density.  This example
already satisfies unrestricted multiple mixing.  It therefore rules out
any inference from many high-entropy spacings to additive union entropy
which uses only stationarity, zero entropy, and finite-order mixing.

The limit order is essential:

```text
M fixed -> q_M chosen large                          (5.7)
```

produces (5.2), whereas for every fixed `q`,

```text
M^(-1)H(alpha^({0,q,...,(M-1)q}))->0.                (5.8)
```

Interchanging (5.7) and (5.8) is exactly the forbidden uniformity step.

---

## 6. An exact Singer-cycle hard/noisy-parity stress

This finite stationary model shows that pairwise independence of all
distinct displayed time symbols does not repair the conditional-secret
loss.

Fix `d>=2`, let `V=F_(2^d)` viewed as a `d`-dimensional vector space over
`F_2`, and choose a primitive element `gamma`.  Let `z` be uniform on
`V`, let

```text
S z=gamma z,                                         (6.1)
```

and fix a nonzero `F_2`-linear functional `ell:V->F_2`.  Define

```text
X_t(z)=ell(gamma^t z),
t in Z/(2^d-1)Z.                                     (6.2)
```

The functionals `ell(gamma^t .)` run through all nonzero elements of the
dual space.  Hence:

1. `X_s` and `X_t` are independent fair bits whenever
   `s!=t mod 2^d-1`;
2. there is a set `E` of exactly `d` times for which the corresponding
   functionals form a basis of `V^*`;
3. for every translate `a`, the block `X_(E+a)` is a uniform `d`-bit
   vector and determines `z`.

Thus

```text
H(X_(E+a))=d log 2                    for every a,    (6.3)
H((X_t)_(t mod 2^d-1))=d log 2.                       (6.4)
```

Every translate repeats all the information in a different linear basis.
The system is stationary and zero entropy but periodic, not mixing.  It
is an adversary to an entropy inequality, not a counterexample to
Rokhlin's conjecture.

There is an invariant proper-product `r`-role version.  Let
`z_1,...,z_(r-1)` be iid uniform on `V`.  Independently sample noise `N`
with

```text
eta_theta=theta delta_0+(1-theta)u_V,
0<=theta<=1,                                         (6.5)
```

and put

```text
z_r=z_1+...+z_(r-1)+N.                               (6.6)
```

Every proper family of the `r` roles is independent and uniform.  The
law is invariant under simultaneous multiplication by `gamma`, because
`eta_theta` is.  Its top defect is

```text
d_(2^d)(theta)=D(eta_theta||u_V)                      (6.7)
```

where, with `q=2^d`,

```text
d_q(theta)
 =[1+(q-1)theta]/q log(1+(q-1)theta)
   +(q-1)(1-theta)/q log(1-theta).                   (6.8)
```

Since every `E+a` block determines every latent state, its unconditional
top defect is `d_q(theta)` for every `a`, while the complete cycle also
has only `d_q(theta)` top information.  After any first translated block
has been conditioned on, every later translated block is deterministic;
all its conditional top-secret increments are zero.

The conditional-square calculation is diagonal in the characters of
`V`.  Every nontrivial Fourier coefficient of `eta_theta` equals `theta`,
and the deleted conditional square multiplies it by its conjugate.  Hence

```text
theta ->theta^2,
d_q(theta)->d_q(theta^2).                            (6.9)
```

After `n` R-425 lifts,

```text
r_n=2^n(r_0-2)+2,
theta_n=theta^(2^n),
delta_n=d_q(theta_n).                                (6.10)
```

For hard parity, `theta=1`, one `V`-valued syndrome of size `d log 2`
survives at every arity.  It is not multiplied.  For `theta<1`, the
defect decays.  This exactly saturates the information no-amplification
ledger of R-448 while also showing why translated copies of a hard secret
need not be fresh.

---

## 7. Conditional-square arity and the decoder scale

Let `lambda_n` be any fixed R-425 iterate of a proper-product joining over
a zero-entropy transformation, on

```text
r_n=2^n(r_0-2)+2                                      (7.1)
```

roles.  For a fixed finite observation partition `Q_n` of all its roles,

```text
h_(lambda_n)(T^(times r_n),Q_n)=0,                   (7.2)
```

because the entropy of a finite joining is at most the sum of the
entropies of its coordinate marginals.  Therefore, for every fixed `n`
and `epsilon>0`, Theorem 3.2 supplies a decoder length

```text
K_n=K(Q_n,epsilon)                                   (7.3)
```

and a boundary estimate of the form (3.4).

There is no bound on `K_n` uniform in `n`.  More importantly, the genuine
R-425 lift conditions on the complete anchor sigma-algebra; a finite
observation of the lifted law need not be the conditional square of the
same-window observed law.  Consequently one cannot choose

```text
n=n(L),       M=M(L),       K_n=o(L)                 (7.4)

without a new uniform finite-observation theorem.  In the Singer model,
hard parity makes the obstruction explicit: all arities carry the same
one syndrome.  In noisy parity, increasing arity weakens the syndrome.
Neither case creates positive time density.

---

## 8. Physical off-diagonal rows and the complete limit audit

Suppose

```text
lambda_m=(x |->(T^(p_0(m))x,...,T^(p_(r-1)(m))x))_*mu
 ->lambda                                                   (8.1)
```

on a separated row, and let a fixed finite orbit window `G_L` detect a
top defect `delta_L>0` in `lambda`.  A legitimate sparse-amplification and
packing argument has the order

```text
L fixed;
M fixed;
finite translate set E_M fixed;
finite packing shift set A fixed;
m->infinity;
only then M,L,|A| may be sent to infinity by a diagonal choice.         (8.2)
```

For the fixed data in (8.2), finite-alphabet laws and all their entropies
converge.  Thus every inequality above transfers to a sufficiently remote
physical row with an arbitrarily small prescribed error.

What is not available is convergence uniform in `M`, `L`, or `|A|`.
At row `m`, the physical source-time set is

```text
union_(i<r)(p_i(m)+G_L+E_M+A).                        (8.3)
```

If `E_M` has the near-independent entropy furnished by Theorem 2.1, its
hull density tends to zero by Theorem 2.2.  If `A` thickens it so that
`G_L+E_M+A` is Foelner, Theorem 4.1 says that the conditional secret of
the translated copies has zero density.  Taking `M=M(m)` before the row
limit would require a uniform off-diagonal convergence estimate and is
not licensed by qualitative mixing.

The boundary theorem has the same fixed-object quantifier:

```text
forall fixed beta, forall epsilon>0,
exists K(beta,epsilon), forall finite F: boundary estimate.            (8.4)
```

For arbitrary pairwise-separated tuples, the relevant partitions move:

```text
beta_m=join_(i<r)T^(-p_i(m))alpha_i.                  (8.5)
```

Zero entropy gives numbers `K(beta_m,epsilon)` one row at a time, but no
estimate on

```text
sup_m K(beta_m,epsilon).                              (8.6)
```

The same issue appears for a moving finite past in adaptive mixing and
for a moving pair address in the quadratic cell sector.  A proof that
replaces (8.4) by (8.6) has inserted a uniformity statement at least as
strong as the unresolved compatibility step.  Therefore R-460 yields no
uniform conclusion for arbitrary pairwise-separated tuples.

---

## 9. Pair-sector audit through `T times T`

For one fixed two-cell address with source times `a,b`, a bounded pair
observable has the form

```text
q_(a,b)(x)=f(T^a x)g(T^b x).                          (9.1)
```

Equivalently it is the pullback of `f tensor g` under the graph map
`x |->(T^a x,T^b x)`.  The diagonal action on that graph is isomorphic to
`T`; on the ambient product it is `T times T`.  In either case its entropy
is zero when `h_mu(T)=0`.  Hence every fixed finite quantization of
(9.1) satisfies a boundary estimate (3.4).

This does not control the matched two-cell factor in R-457/R-459.  At
depth `d` there are order `N_d^2` pair addresses, their differences
`b-a` move with the row and the word pair, and their quantized partitions

```text
beta_(a,b)=sigma(q_(a,b))                             (9.2)
```

form a moving family.  Zero entropy supplies
`K(beta_(a,b),epsilon)` separately, with no uniform bound over the
addresses.  Moreover (3.4) is an information/conditional-prediction
estimate; the pair-sector problem asks for an `L2` support or cancellation
estimate after summing `N_d^2` orthogonal address sectors.  Entropy does
not convert the former into the latter without a uniform finite
quantization and tail estimate.

Thus `h(T times T)=0` controls every fixed pair sector but gives no decay
uniform in the moving pair address.  The finite full-support model in
R-459 remains compatible with all such fixed-sector bounds.  No new
two-cell support theorem follows.

---

## 10. Final classification

### Rigorously proved

* Adaptive almost-iid translates in a mixing zero-entropy system must have
  zero hull/Foelner density, with the quantitative bound (2.6).
* The uniform-in-`F`, fixed-partition decoder boundary estimate (3.4).
* The exact conditional-secret packing inequality (4.2), and vanishing
  conditional-secret density for Foelner translated families.
* A mixing-of-all-orders zero-entropy stress in which arbitrarily many
  residue spacings are individually almost iid but jointly maximally
  redundant.
* A stationary Singer-cycle hard/noisy-parity stress with pairwise
  independent time symbols, an identical defect on every translated
  basis block, no conditional gain after the first block, and the exact
  conditional-square recursion `theta->theta^2`.
* Fixed pair sectors are zero entropy; no decoder bound is uniform over
  their moving addresses.

### Exact unresolved step

To obtain an order descent one still needs an origin-sensitive theorem
which forces either

```text
I(U_j;V_j|U_<j,V_<j)>=c>0                            (10.1)
```

on a positive-density family of physical translated copies, or a decoder,
support, or cancellation estimate uniform over the moving off-diagonal
row partitions.  Neither follows from twofold mixing, zero entropy,
subadditivity, Shearer inequalities, Foelner geometry, Rokhlin towers,
conditional-square arity, or the entropy of `T times T`.

### Strength classification

The fixed-partition boundary law is strictly weaker than multiple mixing;
it holds in every zero-entropy system.  The missing uniform moving-family
statement is not proved here and cannot be substituted for (8.4).  Hence
R-460 is a certified entropy no-go and quantifier localization, not a
proof of the conjecture.
