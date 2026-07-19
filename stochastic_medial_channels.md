# R-109: stochastic medial channels versus the recursive off-diagonal origin

## 0. Scope and verdict

Put `r=s+1>=3` and normalize a separated bad row as

```text
p(m)=(p_0(m),...,p_s(m)),       p_0(m)=0.
```

Let its off-diagonal joinings converge to `lambda`, with every proper
marginal product.  R-099 showed that the two-scale sum grid has `lambda`
on every row and column.  The purpose of this continuation is to retain
the part of that construction which is lost when one records only a
finite-state Markov kernel.

There are four conclusions.

1. The sum-grid construction has an exact recursive form at every depth.
   If `eta_d` is the depth-`d` law, then `eta_(d+1)` is an off-diagonal
   cluster, along the **same** sequence `p(m)`, for the diagonal system
   `(X^([r]^d),eta_d,T^(times [r]^d))`.  Every proper family of slabs in
   the innermost direction is a product of copies of `eta_(d-1)`.  This is
   stronger than merely having the right laws on all axis lines.
2. Even that recursive proper-slab assertion, in every direction and at
   every finite depth, imposes no rigidity on a finite stochastic kernel.
   The tensor parity-code arrays satisfy it for every soft binary
   noisy-parity parameter.  A finite hidden-addition example gives a
   full-support visible channel of maximal correlation `sqrt(29)/16<1`
   which has compatible cubes of every depth but does not even satisfy the
   fresh-noise stochastic medial equation.
3. What these abstract arrays fail is precisely the dynamic cluster
   equation in item 1.  Their iid-time lifts are Bernoulli; consequently
   their separated off-diagonal cluster is product, whereas the prescribed
   next cube is nonproduct.  Thus the dynamic tag is not another finite
   compatibility identity for the one-line kernel.
4. The projective hierarchy has an inverse-limit system, but a tail or
   compact syndrome there does not automatically descend to `T`.
   Conditional expectation to one original coordinate is an intertwining
   operator, and it vanishes identically on the top-only sectors at issue.
   Selecting a nonzero projection at a moving depth produces a moving
   observable/weight and supplies no fixed two-point witness.  A theorem
   preventing this delocalization would be an origin-sensitive
   order-reduction theorem, not a consequence of stochastic mediality or
   finite-state maximal-correlation contraction.

The note therefore records a genuinely stronger origin invariant, but it
does not turn that invariant into a proof of multiple mixing.

Throughout `[r]={0,...,s}` and `[s]={0,...,s-1}`.  All sums of times are
integer sums; no exponent is assumed positive.

---

## 1. The exact recursive sum-grid hierarchy

Let

```text
lambda_m=Law_mu((T^(p_i(m))x)_(i in [r])) -> lambda. (1.1)
```

At a least failed order,

```text
(pi_J)_*lambda=mu^J                  (J proper in [r]). (1.2)
```

It is convenient to use one nonprincipal ultrafilter `omega` only to
choose the later cluster points.  Since (1.1) is ordinary convergence, its
first `omega`-limit is the same `lambda`.  Every finite collection of the
ultralimits below can instead be realized by nested ordinary subsequences
on a countable determining algebra.

Define recursively

```text
Omega_d=X^([r]^d),
S_d=T^(times [r]^d),
eta_0=mu,
Gamma_m^(d)(z)=(S_d^(p_i(m))z)_(i in [r]),
eta_(d+1)=lim_(m->omega) (Gamma_m^(d))_*eta_d.        (1.3)
```

The new index in (1.3) is placed outermost.  Expanding the recursion gives
the honest ordered sum grid

```text
Z_(i_1,...,i_d)
 =T^(p_(i_1)(m_1)+...+p_(i_d)(m_d))x,                (1.4)
```

with the innermost limit `m_d->omega` taken first, then `m_(d-1)`, and so
on.  No two limits are exchanged.

### Theorem 1.1 (recursive origin theorem)

For every finite `d>=1`:

1. `eta_d` is invariant under `S_d`;
2. every coordinate marginal is `mu`, every axis-parallel line has law
   `lambda`, and every coordinate face has the appropriate ordered
   depth-`d-1` law;
3. if the coordinates are ordered outermost to innermost and
   `J proper in [r]`, then the family of innermost slabs with indices in
   `J` has law

   ```text
   eta_(d-1)^(tensor J);                              (1.5)
   ```

4. in particular, the open core `[s]^d` has law `mu^(s^d)`;
5. most importantly, the next law retains the dynamic origin identity

   ```text
   int product_(i=0)^s F_i(z_i) d eta_(d+1)
    =lim_(m->omega) int product_(i=0)^s
          F_i(S_d^(p_i(m))z) d eta_d(z)               (1.6)
   ```

   for all bounded measurable `F_i` on `Omega_d`.

#### Proof

Invariance follows inductively because every graph joining in (1.3) is
invariant under the common diagonal power of `S_d`.

For a line in the newly adjoined direction, project `z` to the fixed cell
of `Omega_d`.  Its law is `mu`, and (1.1) gives `lambda`.  A line in an old
direction already has law `lambda` under `eta_d`; applying one common
power of `T` to the whole line preserves that law.  This proves the line
claim after taking the limit.  The same argument, with a whole face in
place of a line, proves the face claim.

For (1.5), the case `d=1` is exactly (1.2).  Suppose it holds at depth
`d`.  At a finite outer scale `m`, restriction of `Gamma_m^(d)` to one
innermost slab is the off-diagonal graph map `Gamma_m^(d-1)` for that slab.
The source slabs indexed by a proper `J` are independent by the induction
hypothesis.  Hence their finite-`m` image law is the product, over `J`, of
one and the same joining

```text
kappa_m=(Gamma_m^(d-1))_*eta_(d-1).
```

Finite products commute with weak limits, and
`kappa_m ->_omega eta_d`; therefore the limiting `J`-slabs have law
`eta_d^(tensor J)`.  This is (1.5) at depth `d+1`.  Iterating (1.5) gives
the iid core.  Formula (1.6) is simply the definition (1.3), with no
additional limit passage.  QED.

### 1.1 The three-dimensional ledger

At depth three the array is

```text
Z_ijk=T^(p_i(m)+p_j(l)+p_k(n))x.                      (1.7)
```

First `n` tends to `omega`, then `l`, and finally `m`.  After the first
limit the `k`-roles are one copy of `lambda`.  Every proper set of them is
a set of independent `mu`-states.  The second limit turns each such state
into one depth-two grid, and the last limit gives

```text
eta_3=lim_(m->omega) Law_eta2((S_2^(p_i(m))Z)_i).     (1.8)
```

Thus every proper set of `k`-slabs is iid with law `eta_2`.  Horizontal,
vertical, and depth lines all have law `lambda`.  The `[s]^3` corner is
iid.  Nothing here says that the reverse order of `m,l,n` has the same
law.  Permuting the order produces another legitimate hierarchy, with a
different distinguished product-slab direction in general.

This order dependence is essential: a common-scale cube or an exchange of
two weak limits has not been proved.

---

## 2. Exact parity-boundary identities

For a common sign observable `g`, write a depth-three sign cube as
`X_ijk`.  Define its three line-defect fields by

```text
D^1_(j,k)=product_(i in [r]) X_ijk,
D^2_(i,k)=product_(j in [r]) X_ijk,
D^3_(i,j)=product_(k in [r]) X_ijk.                  (2.1)
```

Every actual cube, independently of probability, obeys the plane
identities

```text
product_j D^1_(j,k)=product_i D^2_(i,k),
product_k D^1_(j,k)=product_i D^3_(i,j),
product_k D^2_(i,k)=product_j D^3_(i,j).              (2.2)
```

Both sides in each equation are the product of all cells in the same
two-dimensional plane.  At arbitrary depth these are the commutation
relations for parity contraction in two tensor coordinates:

```text
epsilon_a epsilon_b X=epsilon_b epsilon_a X.         (2.3)
```

All higher foliation identities are iterations of (2.3).  They are the
soft stochastic replacement for the pointwise medial identity in the
graph case.

The true hierarchy supplies (2.2), the line laws, (1.5), and (1.6).
Equation (2.2) alone does not make different line noises independent.
Even (1.5) does not do so for boundary lines belonging to the output slab.

---

## 3. What a finite Markov kernel remembers

Let `pi:X->A` be a finite observable with law `a`, and orient the last role
as output.  The visible line law disintegrates as

```text
bar(lambda)(x_1,...,x_s,y)
 =a^(tensor s)(x_1,...,x_s) K(y|x_1,...,x_s).         (3.1)
```

All proper visible marginals are product.  The kernel `K`, however, does
not record the action of `S_1=T^(times r)` on `(X^r,lambda)`, nor the
conditional dependence of noises on information outside one visible
line.

For a binary operation (`s=2`), the fresh-noise stochastic medial equation
would be

```text
sum_(u,v) K(u|a,b)K(v|c,d)K(z|u,v)
 =sum_(u,v) K(u|a,c)K(v|b,d)K(z|u,v)                 (3.2)
```

for every deterministic `a,b,c,d,z`.  The sum-grid theorem does **not**
give (3.2).  It gives a coupling of the five boundary variables in which
each line conditional is `K` only after all variables outside that line
have been marginalized.  Replacing this coupling by three independent
uses of `K` is an additional conditional-independence assumption.

### 3.1 Binary classification and contraction

If `A={-1,1}` is fair and every proper subfamily of
`(X_1,...,X_s,Y)` is iid, Fourier inversion gives the unique kernel

```text
K_rho(y|x_1,...,x_s)
 =1/2(1+rho y product_i x_i),       -1<=rho<=1.       (3.3)
```

Its Hirschfeld--Gebelein--Renyi maximal correlation, from the complete
input vector to the output, is

```text
gamma(K_rho)=|rho|.                                  (3.4)
```

Indeed every centered output function is a multiple of `Y`, and
`E(Y|X_1,...,X_s)=rho product_i X_i`.

Fresh independent composition at depth `d` has one noise at every
internal vertex.  Hence its leaf-to-root coefficient is

```text
rho^N_d,       N_d=1+s+...+s^(d-1).                  (3.5)
```

This is independent of the order of evaluation, so every `K_rho` is a
strong stochastic medial kernel.  For `0<|rho|<1`, it has no nonconstant
deterministic common-data factor and its independent compositions
contract.  Neither fact prevents compatible grids with the original
one-line coefficient `rho`, because the grids are allowed to share their
boundary noise.

### 3.2 Affine-noise family

Let `G` be a finite abelian group, let commuting endomorphisms
`alpha_1,...,alpha_s` be fixed, and let `nu` be an arbitrary probability
on `G`.  Then

```text
K(y|x_1,...,x_s)
 =nu(y-c-sum_i alpha_i x_i)                           (3.6)
```

is strong stochastic medial.  Row-first and column-first evaluation have
the same leaf term because `alpha_i alpha_j=alpha_j alpha_i`, and both have
noise law

```text
nu * (alpha_1)_*nu * ... * (alpha_s)_*nu.             (3.7)
```

If the input sum is Haar and `nu` has full support, its maximal correlation
is

```text
max_(chi nontrivial)|hat(nu)(chi)|<1.                 (3.8)
```

Thus neither finite-state maximal-correlation contraction nor strong
stochastic mediality implies deterministic noise, an idempotent noise
law, or a lower-arity coefficient.

---

## 4. Recursive soft arrays pass every finite slab test

The following verifies explicitly the stronger recursive condition (1.5),
not merely the line marginals.

Let

```text
V=F_2^r,
epsilon(v)=sum_(i in [r])v_i,
W=ker epsilon.                                        (4.1)
```

The even-line code on `[r]^d` is

```text
C_d=W^(tensor d).                                    (4.2)
```

Fix first `0<rho<1`, put `theta=rho^(1/r)`, take a Haar-uniform sign array
`H_d` in `C_d`, take iid signs `Z_v` of mean `theta`, independently, and
put

```text
X_v=Z_v H_d(v).                                      (4.3)
```

Denote its law by `zeta_d`.

Every axis line has all proper Fourier coefficients zero and full
coefficient `theta^r=rho`; hence its law is precisely `K_rho`.

### Lemma 4.1 (proper slabs are product)

For every axis, every proper set `J proper in [r]` of its slabs has law

```text
zeta_(d-1)^(tensor J),                                (4.4)
```

where `zeta_(d-1)` is the law of the depth-`d-1` construction (4.3).

#### Proof

Restriction to `J` coordinates is a surjection

```text
res_J:W -> F_2^J                                     (4.5)
```

because the one omitted coordinate can be chosen to repair total parity.
Tensoring with the remaining `d-1` copies of `W` gives a surjection

```text
W^(tensor d) -> F_2^J tensor W^(tensor(d-1))
              =(W^(tensor(d-1)))^J.                  (4.6)
```

Haar measure pushes forward under a surjective homomorphism to Haar
measure, which on the right side is the product of `|J|` Haar code laws.
The corresponding `Z`-slabs use disjoint iid coordinates and are also
independent.  Multiplying them proves (4.4).  QED.

The same argument works in every direction.  It also proves consistency
under faces and the iid `[s]^d` core.  Since (4.3) is one actual cell
array, all the plane and higher contraction identities (2.2)--(2.3) hold
pointwise.  Thus the complete finite recursive slab package does not force
`rho` to be `0` or `1`.  The multiplicative noise of (3.3) has mean `rho`
but its convolution square has mean `rho^2`, so the noise is explicitly
nonidempotent.

All signs of `rho` are available.  For `rho<0`, put
`theta=|rho|^(1/r)` and replace the common mean of `Z_v` by
`theta sigma_v`, where every axis-line product of the deterministic array
`sigma` is `-1`.  If `r` is odd, take `sigma_v=-1`.  If `r` is even, choose
signs `a_0,...,a_s` with `product_i a_i=-1` and set

```text
sigma_(i_1,...,i_d)=product_(b=1)^d a_(i_b).          (4.7)
```

The fixed-coordinate contribution to a line occurs to the even power
`r`, so every line product is `-1`.  A face restriction of (4.7) differs
from the lower-dimensional pattern by at most one global sign.  For even
`r`, the global minus array itself belongs to the even-line code, so Haar
invariance absorbs that sign.  Consequently the proper-slab and projective
claims remain unchanged.  The case `rho=0` is the iid fair law, and the
endpoints are the corresponding exact parity cosets.

### 4.1 Why this is not the origin theorem

Take independent copies of (4.3) at every ordinary time `n in Z`.  Each
cell is then a fair Bernoulli process and the diagonal shift on every
finite-level state space `(Omega_d,zeta_d)` is Bernoulli.  Consequently, for
every pairwise-separated `p(m)`,

```text
Law_zeta_d((S_d^(p_i(m))z)_(i in [r]))
   -> zeta_d^(tensor r).                              (4.8)
```

The prescribed `zeta_(d+1)` is nonproduct when `rho!=0`, as witnessed by
any one axis-line parity.  Therefore (4.8) is not (1.6).  The model passes
every finite and projective stochastic compatibility test above but fails
the precise common-origin dynamic tag.

---

## 5. An all-depth full-support kernel which is not strongly medial

The preceding binary kernel happens to satisfy the fresh-noise equation.
The next example shows that even that equation is not a consequence of
arbitrarily deep compatible cubes.

Let `G=Z/12Z` with Haar measure and partition it into three equal fibers

```text
A_0={1,4,6,7},
A_1={0,9,10,11},
A_2={2,3,5,8}.                                       (5.1)
```

For independent Haar `U,V`, observe the hidden addition graph

```text
(pi(U),pi(V),pi(U+V)).                                (5.2)
```

Every pair in (5.2) is independent and uniform.  Its output kernel, with
rows indexed by the two input labels, is

```text
K_00=(1/4,5/16,7/16)    K_01=(1/2,3/16,5/16)
K_02=(1/4,1/2,1/4)      K_10=K_01
K_11=(3/16,5/8,3/16)    K_12=(5/16,3/16,1/2)
K_20=K_02               K_21=K_12
K_22=(7/16,5/16,1/4).                                (5.3)
```

All entries are positive.  The normalized conditional-expectation matrix
is `K/sqrt(3)`.  In the output-label basis,

```text
K^*K/3=
 [71/192  227/768 257/768]
 [227/768 157/384 227/768]
 [257/768 227/768 71/192].                            (5.4)
```

The vectors `(1,1,1)`, `(1,0,-1)`, and `(1,-2,1)` are eigenvectors, with
eigenvalues respectively

```text
1, 9/256, 29/256.                                     (5.5)
```

Hence its maximal correlation is

```text
gamma=sqrt(29)/16<1,                                 (5.6)
```

so there is no nonconstant deterministic common variable between the
complete input pair and the output.

Nevertheless (3.2) fails.  For
`(a,b,c,d,z)=(0,0,1,1,0)`, row-first and column-first fresh composition
give respectively

```text
671/2048   and   41/128,                              (5.7)
```

whose difference is `15/2048`.

### 5.1 Compatible cubes of every depth

For every `d`, take iid Haar leaves
`U_j`, `j in {0,1}^d`.  For `i in {0,1,2}^d` set

```text
V_i=sum_{j:
          j_a=i_a when i_a<2,
          j_a arbitrary when i_a=2} U_j.             (5.8)
```

Along every axis, the entry with index `2` is the sum of the entries with
indices `0` and `1`.  Thus after applying `pi`, every line has kernel
(5.3).  Two input slabs are independent copies of the depth-`d-1` array;
the output slab is their group sum.  Since the hidden depth-`d-1` law is
Haar on a finite subgroup, any two of the three slabs are independent
copies.  This proves the full proper-slab recursion in every direction and
projective consistency under every face.

Consequently even all-depth recursive couplings, full support, and a
strict maximal-correlation gap do not imply the fresh-noise Markov identity
(3.2).  The hidden addition is a coupling resource which the visible
kernel has forgotten.

As before, an iid-time process lift is Bernoulli and fails (1.6).  If one
instead uses the Bernoulli group shift on `G^Z` and pointwise addition, the
hidden graph joining is invariant and medial, but the shift is mixing of
all orders; its separated off-diagonal clusters are product.  Thus (5.8)
is not being presented as an off-diagonal cluster of a mixing generator.

---

## 6. A binary hidden-addition test for every arity

There is also a same-observable binary version for every `s>=2`.  Let
`G=F_2^3` and let

```text
g(x)=+1  for x in {0,e_1,e_2,e_3},
g(x)=-1  otherwise.                                  (6.1)
```

This sign is balanced.  Its nonzero Fourier coefficients are three copies
of `1/2` and one copy of `-1/2`.  If `U_1,...,U_s` are iid Haar and
`U_(s+1)=sum_i U_i`, every proper family of the `s+1` hidden states is
independent Haar.  The visible line law is (3.3), with

```text
rho_s=sum_chi hat(g)(chi)^(s+1)
 = 2^(-s)       when s is even,
 = 2^(1-s)      when s is odd.                        (6.2)
```

Thus `0<rho_s<1`.  Replacing the binary sum in (5.8) by the sum of `s`
input faces gives compatible cubes at every depth, with proper product
slabs in every direction.  This is an explicit all-arity test with one
fixed observable in every role, a strict local maximal-correlation gap,
and nonidempotent local noise.

Again, it tests every static and recursive coupling identity but not the
dynamic cluster equation (1.6).

---

## 7. The inverse-limit tail and the descent obstruction

Because `p_0(m)=0`, projection of `eta_(d+1)` to the new outer face
`i_1=0` is exactly `eta_d`.  These face maps intertwine `S_(d+1)` and
`S_d`.  Hence the hierarchy has a standard inverse-limit system

```text
(Omega_infty,eta_infty,S_infty).                     (7.1)
```

The innermost line syndromes form a compatible stationary field on this
system.  It is natural to hope that repeated plane compatibility produces
a nontrivial tail, compact, or rigid factor.  There are three separate
problems.

### 7.1 Only the zero face acts projectively

Let

```text
pi_i^(d+1):Omega_(d+1)->Omega_d                      (7.2)
```

select the newest outer face with role `i`.  Every `pi_i` preserves the
appropriate marginal law and intertwines the diagonal transformations.
The inverse limit (7.1), however, uses only `pi_0`, because `p_0(m)=0`
makes that face literally the preceding array.

One might try to define a remote self-map `R_i` on the inverse limit by

```text
(R_i z)_d=pi_i^(d+1)(z_(d+1)).                       (7.3)
```

For this to be coherent one would need, as point maps,

```text
pi_0^(d+1) pi_i^(d+2)
 =pi_i^(d+1) pi_0^(d+2).                             (7.4)
```

The two sides select respectively the cells with the two newest indices
`(i,0)` and `(0,i)`.  They have the same lower-dimensional marginal law,
but the ordered sum-grid construction never identifies them.  Such an
identification would exchange the two outer weak limits.  Thus the honest
inverse limit has one coherent base-face chain, not an `r`-ary semigroup of
remote face maps.  A compact/tail argument which silently uses the maps
`R_i` has already assumed an unproved interchange theorem.

### 7.2 Existence of a syndrome tail is not automatic

Projective consistency gives finite-dimensional laws, but a nonzero
one-line expectation does not imply a nontrivial reverse-martingale tail.
The syndrome field can disperse among exponentially many new boundary
coordinates.  Local maximal correlation `gamma(K)<1` controls the channel
on one line only.  It gives no uniform bound for the conditional channels
between the complete depth-`d` slabs, whose alphabets and hidden boundary
codes grow with `d`.

A sufficient tail-triviality estimate would be a uniform contraction

```text
sup_d ||Q_d||_(centered syndrome sector)<1,           (7.5)
```

where `Q_d` is conditional expectation from a new complete slab to the
previous-level algebra.  Neither (3.4) nor (3.8) proves (7.5).  The
all-depth code models show exactly why a linewise gap cannot be substituted
for (7.5).

### 7.3 A tail need not descend to one coordinate

Suppose nevertheless that a nontrivial invariant, eigen, compact, or rigid
vector `F_d in L^2(eta_d)` has been isolated at a finite approximation
level.  For a cell `u in [r]^d`, define

```text
J_(d,u)F(x)=E_eta_d(F | z_u=x).                       (7.6)
```

This is a contraction from `L^2(eta_d)` to `L^2(mu)` and it intertwines
the actions exactly:

```text
J_(d,u) S_d^n = U_T^n J_(d,u).                        (7.7)
```

Therefore a compact or rigid vector would descend to a forbidden vector
for mixing `T` **if** `J_(d,u)F` were nonzero for one fixed `(d,u)`.

But a least-order defect lies in a top Hoeffding sector.  Such a vector can
be independent of every proper role block, giving

```text
J_(d,u)F=0                 for every individual cell u. (7.8)
```

The same can hold for every bounded-size proper coalition.  Averaging the
zero projections does not help:

```text
r^(-d) sum_u J_(d,u)F=0.                              (7.9)
```

If one chooses a depth `d_k`, a coordinate or coalition `u_k`, and a vector
`F_(d_k)` depending on `k`, then (7.7) produces moving observables
`f_k=J_(d_k,u_k)F_(d_k)`.  Boundedness supplies only a weakly convergent
subsequence, whose limit may be zero.  A nonzero norm lower bound does not
give precompactness, and inserting weights which select `u_k` turns the
unweighted off-diagonal graph into a moving weighted joining.

Relative squaring can make a hidden top sector visible, but an exact orbit
realization repeats the complete leaf row.  Separating those repetitions
loses the conditioning; finite matching restores moving full-row weights.
Thus this is the same unweighted-descent boundary in an inverse-limit
language.

### 7.4 Exact strength of the remaining lemma

An origin-sensitive completion would have to prove from (1.6), not from
the finite kernel, at least one of the following:

* a nontrivial coherent tail vector with nonzero conditional expectation
  on one fixed proper coordinate coalition;
* a uniform contraction such as (7.5) which is stable under the growing
  complete-slab alphabets;
* an unweighted off-diagonal realization of a synchronized relative square
  which lowers the number of roles.

Each assertion rules out precisely the top-only delocalization which a
least-order counterexample would require.  None is proved by the recursive
sum-grid identities.  Assuming any of them without a new argument would
replace the original conjecture by an order-reduction lemma of comparable
strength.

---

## 8. Quantifier, sign, and realization audit

1. Formulae (1.3)--(1.8) use the same arbitrary separated row `p(m)` at
   every depth.  The `p_i(m)` may be negative and need not be ordered.
2. Only the innermost limit is the given ordinary joining limit.  Every
   later limit is a declared cluster/ultralimit.  No common-scale choice,
   exchange of limits, Cesaro average, or density-one restriction appears.
3. The recursive proper-slab theorem holds for every proper set of roles,
   not only the first `s`, and for full system states, not merely for one
   sign.
4. Different orders of the scale limits need not yield the same cube.
   Static symmetric arrays which have product slabs in every direction are
   adversaries stronger than the marginal identities, but they still do
   not manufacture (1.6).
5. The countermodels use fixed observables in every role.  They are not
   candidate counterexamples: their iid-time or Bernoulli-shift lifts are
   mixing of all orders and hence have product separated clusters.
6. Full support and `gamma<1` remove deterministic common data only from
   the visible finite channel.  They do not remove a hidden coupling of
   complete slabs.

---

## 9. Strongest lemma and status

The strongest new unconditional lemma is Theorem 1.1: a single bad
off-diagonal row generates a projective tower in which every next level is
an off-diagonal cluster of the previous diagonal joining system along the
same marked sequence, while every proper family of innermost slabs remains
product.

The strongest falsification result is the combination of Lemma 4.1 and
the hidden-addition example (5.1)--(5.8).  Arbitrary-depth proper-slab
extendibility, all line/plane interchange identities, full support, and a
strict finite-state maximal-correlation gap neither force idempotent noise
nor even the fresh-noise stochastic medial equation.  The only surviving
distinction is the dynamic cluster equality (1.6).

The tail-factor route is blocked at the explicit descent map (7.6): a
top-only factor can have zero projection to every fixed proper coordinate
coalition, while moving-depth selections do not yield one fixed observable
of `T`.  Reopen this route only with a new theorem that uses the internal
cyclic graph origin to prevent that delocalization.
