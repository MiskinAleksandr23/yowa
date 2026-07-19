# R-138: grid tail selectors, sparse diagonals, and Frobenius-scale recovery

## 0. Question and outcome

Let a normalized least-order graph row have directing kernel

```text
lambda(dx,dy)=mu(dx) eta_x(dy),          D(x)=eta_x,
eta_(Tx)=(S^s)_*eta_x.                                      (0.1)
```

R-108 and R-125 show that conditionally iid complete-row replicas recover
`D(x)`.  R-109 and R-129 put the same row into ordered and common-scale sum
grids.  This raises a precise question: if the directing law is recovered at
every cell or face, do the exact grid symmetries force a remote recovered
selector to descend to the zero face, or to become invariant under an
escaping power?

The answer supplied by the presently proved identities is **no**.  There is
an exact selector identity at every finite-stage graph cell,

```text
D(T^q x)=R^qD(x),          R(p)=(S^s)_*p.                    (0.2)
```

Consequently axis permutations and zero-face maps preserve selectors when
they preserve the integer sum `q`.  They do not identify selectors at two
cells whose time difference escapes.  In fact twofold mixing proves the
opposite limiting statement:

```text
Law(D(T^(q_m)x),D(T^(q'_m)x)) -> kappa tensor kappa
          if |q_m-q'_m|->infinity,       kappa=D_*mu.         (0.3)
```

Thus no nonconstant **fixed** graph map from the zero selector to an
escaping selector can survive.  The maps `R^(q_m)` in (0.2) are moving maps;
confusing them with one fixed factor map is exactly the quantifier error.

Empirical recovery does not bridge the gap.  Same-scale identities occupy
the synchronized diagonal of a replica grid.  That diagonal has density
`1/N` in a two-replica average, and density `N^(1-d)` in a `d`-fold common
label average.  The limiting directing law is unchanged if all these terms
are deleted.  Keeping the diagonal by setting a replica cutoff equal to the
outer scale instead exchanges a fixed-replica limit with a moving test; no
result in R-108 licenses that exchange.

There is also a concrete all-depth countertest.  A softened binary simplex
field has exact Frobenius-scale relations.  Infinitely many remote
Frobenius faces recover an exact latent center bit, but that bit is not
measurable from the noisy zero cell and remote center bits are pairwise
independent.  A projectively consistent process-valued version supports
selectors in every ordered and common-scale face, all static zero-face and
axis identities, and conditional-iid replica recovery.  It deliberately
fails only the dynamic requirement that every level be an off-diagonal
cluster of one fixed preceding system along the same powers.  Hence the
remaining possible input is a genuinely dynamic constant-generator
identity, not a formal consequence of grid symmetry, empirical recovery,
or Frobenius amplification.

No compact-factor claim is used below.  In particular, zero entropy does not
make an arbitrary nonergodic compact automorphism spectrally finite:
unipotent compact automorphisms may have infinite character orbits.  Any
argument excluding an ergodic compact factor must separately verify the
exact compact/coset and ergodicity hypotheses of the relevant entropy
theorem.

---

## 1. The selector factor and the fixed-graph obstruction

Let `K=Prob(Y^s)` with its standard Borel sigma-field and put

```text
R(p)=(S^s)_*p,             kappa=D_*mu.                       (1.1)
```

Equation (0.1) says that `D:(X,mu,T)->(K,kappa,R)` is a factor map, after
discarding invariant null sets in the usual way.  In particular the factor
`R` is mixing whenever `T` is mixing.

### Proposition 1.1 (cellwise covariance and remote independence)

For every integer `q`,

```text
D(T^q x)=R^qD(x)                         a.e.              (1.2)
```

simultaneously after choosing an equivariant conull realization.  If
`|q_m-q'_m|->infinity`, then

```text
Law(D(T^(q_m)x),D(T^(q'_m)x))->kappa^2.                    (1.3)
```

The assertion holds for arbitrary signed `q_m,q'_m`.

#### Proof

Iterating (0.1), also backwards because both transformations are
invertible modulo null sets, gives (1.2).  Invariance of `mu` changes the
pair in (1.3) to

```text
(D(x),D(T^(q'_m-q_m)x)).                                  (1.4)
```

Mixing of the factor `R`, first on measurable rectangles in `K^2` and then
on the product sigma-field, gives (1.3).  Only the absolute difference is
used.  QED.

### Lemma 1.2 (a product pair cannot lie on a nontrivial fixed graph)

Let `Z,Z'` be independent with common law `kappa` on a standard Borel
space.  If `Z'=F(Z)` almost surely for a fixed measurable `F`, then `kappa`
is a point mass.

#### Proof

The conditional law of `Z'` given `Z` is both the constant kernel `kappa`
and `delta_(F(Z))`.  Uniqueness of regular conditional probabilities gives
`kappa=delta_(F(Z))` almost surely.  Hence `kappa` is a point mass.  QED.

### Corollary 1.3 (fixed versus moving descent)

Assume `D` is nonconstant.  No subsequential limit in (1.3) can at the same
time be supported on the graph of one fixed map from the first selector to
the second.  In particular, neither

```text
D(T^(q'_m)x)=D(T^(q_m)x)                                  (1.5)
```

nor `D(T^(q'_m)x)=F(D(T^(q_m)x))` for a fixed `F` can be deduced when the
difference escapes.

This does not contradict (1.2).  At stage `m` the second selector is the
image of the first under the **moving** map `R^(q'_m-q_m)`.  Graph measures
of moving maps can converge to a product measure; this is precisely what
mixing says.

---

## 2. Exact selector identities in the two grid towers

Normalize the row by

```text
p_0(m)=0,       min_(i!=j)|p_i(m)-p_j(m)|->infinity.       (2.1)
```

### 2.1 Common-scale grids

At depth `d`, for `i=(i_1,...,i_d) in {0,...,s}^d`, put

```text
q_i(m)=sum_(a=1)^d p_(i_a)(m),
Z_i^(m)(x)=T^(q_i(m))x,
Delta_i^(m)(x)=D(Z_i^(m)(x))=R^(q_i(m))D(x).             (2.2)
```

The following are literal finite-stage identities.

1. If `sigma` permutes the axes, then

   ```text
   q_(sigma i)(m)=q_i(m),
   Z_(sigma i)^(m)=Z_i^(m),
   Delta_(sigma i)^(m)=Delta_i^(m).                      (2.3)
   ```

2. On the face `i_a=0`, deleting the `a`-th coordinate leaves the preceding
   depth cell and its selector, because `p_0(m)=0`.

3. If two multi-indices have distinct sums whose difference escapes, their
   selector pair converges to `kappa^2` by Proposition 1.1.  The symmetry in
   (2.3) is therefore an equality of cells with the same sum, not an
   invariance of `D` under one of the marked powers.

This is the complete fixed-selector content of common-scale symmetry.  In
particular, the zero-face coordinate projection survives, but there is no
fixed projection from that coordinate to an escaping face.

### 2.2 Ordered grids

Choose separate outer scales `m_1,...,m_d` and put

```text
q_i(m_1,...,m_d)=sum_(a=1)^d p_(i_a)(m_a),
Delta_i=R^(q_i)D(x).                                     (2.4)
```

Every zero-face identity remains literal.  Axis permutation now also
permutes the scale parameters.  It is therefore an identity of the finite
array before ordered limits, not an identification inside one fixed
iterated limit unless the limit exchange has been proved.

The R-109 dynamic recursion gives more information of a different kind:
level `d+1` is an off-diagonal cluster of the fixed level-`d` diagonal
system along the same marked sequence.  The new conditional/directing
kernel is a kernel on the entire level-`d` state.  Conditional expectation
does not commute automatically with the coordinate projection to its zero
face.  Thus the coordinate identity

```text
pi_0(Z^(d+1))=Z^(d)                                      (2.5)
```

does not prove the corresponding pushed-forward kernel identity

```text
(pi_0)_*D_(d+1)=D_d.                                    (2.6)
```

Equation (2.6) requires a separately proved functorial disintegration
statement.  If one merely applies the original fixed map `D` cellwise, its
zero-face restriction is of course `D`; Proposition 1.1 still makes every
escaping pair asymptotically independent.

### 2.3 Face audit

There are consequently three different maps which must not be conflated.

```text
coordinate projection:   pi_F : a cube -> its face;          fixed,
cell selector:            D o pi_v;                           fixed,
escaping transport:       R^(q_v(m)-q_w(m));                  moving. (2.7)
```

Only the first two survive projective limits as fixed maps.  The third has
product graph-joining limit and cannot become a nonconstant fixed graph by
Lemma 1.2.

---

## 3. Empirical selectors erase synchronized diagonals

Let `z_1,...,z_N` be row values in a standard Borel space and write

```text
E_N=N^(-1)sum_(a=1)^N delta_(z_a).                       (3.1)
```

The same estimates hold for random rows and after conditioning on an
anchor.

### Lemma 3.1 (sparse deletion)

If at most `J` atoms in (3.1) are changed or deleted and the result is
renormalized, the total-variation discrepancy is at most `2J/N` for
`J<N/2`.  More importantly,

```text
E_N^d{(a_1,...,a_d): some a_i=a_j}
 <= d(d-1)/(2N).                                         (3.2)
```

The fully synchronized diagonal `{a_1=...=a_d}` has mass `N^(1-d)`.

#### Proof

Couple unchanged atoms with themselves; only the deleted mass and the
renormalization can disagree, giving the first bound.  Under `E_N^d` the
labels are iid uniform on `[N]`.  A union bound over the `d(d-1)/2` pairs
gives (3.2), while there are `N` fully synchronized tuples among `N^d`.
QED.

### Corollary 3.2 (the diagonal-density fork)

Suppose an empirical/directing-law construction takes the replica labels
to infinity first.  Any same-scale symmetry known only when two or more
outer axes use the same replica label is supported on the collision set in
(3.2), and is invisible to the limiting product directing law.  In the
two-axis case, it controls only `N` of the `N^2` terms.

Conversely, keeping the synchronized term at positive weight requires a
diagonal choice in which the replica cutoff or selected label depends on
the outer graph scale.  R-108 proves ordinary convergence for each **fixed**
number of replicas and each fixed cylinder test, after a tail-uniform
Ramsey extraction.  It supplies no estimate uniform in a growing replica
number, a moving anchor-dependent decoder, and a common outer scale.  The
choice `N=N(m)` therefore cannot be inserted into that theorem.

This also audits the strong-decoder route of R-130.  If bounded physical
decoders `P_N` converge strongly to a fixed centered `F(D)`, mixing gives

```text
<P_N,U^(h_N)P_N> ->0             for every |h_N|->infinity. (3.3)
```

A contradiction would require a geometric identity making the whole
decoder close to its translate.  For empirical averages and fixed-degree
U-statistic approximants, same-scale symmetry aligns only synchronized row
labels: there are `N` such terms among `N^2` paired terms, so their weight
tends to zero.  An arbitrary nonlinear decoder cannot be dismissed by this
density estimate alone, but no proved grid identity acts on that whole
decoder.  A single common translation aligns all of its complete-row
supports only if all their typed supports are translates by that same
integer, which is exactly the unproved congruence excluded in R-130.  Hence
strong recovery licenses a moving shift analytically, while neither the
sparse-diagonal estimate nor present grid symmetry supplies the required
whole-decoder collision.

---

## 4. Frobenius-scale recovery without descent

Fix `s>=2` and write signs multiplicatively.  On `Z^s`, let `A=(A_g)` have
Haar law on the compact subgroup defined by

```text
A_g product_(i=1)^s A_(g+e_i)=1             for every g. (4.1)
```

Equivalently, in the dual Laurent ring over `F_2`, the defining polynomial
is

```text
P=1+u_1+...+u_s.                                         (4.2)
```

### Proposition 4.1 (all-depth simplex identity)

For every `k>=0`,

```text
A_g product_(i=1)^s A_(g+2^k e_i)=1.                    (4.3)
```

If `g!=h`, the pair `(A_g,A_h)` is uniform on `{+-1}^2`.

#### Proof

In characteristic two,

```text
P^(2^k)=1+u_1^(2^k)+...+u_s^(2^k),                      (4.4)
```

which gives (4.3).  For pair independence it is enough that no binomial
`u^g+u^h`, `g!=h`, belongs to `(P)`.  Eliminate
`u_s=1+u_1+...+u_(s-1)`.  The quotient embeds as

```text
F_2[u_1^(+-1),...,u_(s-1)^(+-1),
    (1+u_1+...+u_(s-1))^(-1)],                           (4.5)
```

in its fraction field.  Distinct Laurent monomials remain distinct there
(unique factorization, with the displayed linear polynomial as an
additional prime), so no such binomial vanishes.  Haar-character duality
then gives a uniform independent pair.  QED.

Now let `(E_g)` be iid signs, independent of `A`, with

```text
E E_g=theta,                 0<|theta|<1,              (4.6)
K_g=A_gE_g.                                                (4.7)
```

For fixed `g`, define the remote Frobenius parity

```text
C_k(g)=product_(i=1)^s K_(g+2^k e_i).                   (4.8)
```

### Theorem 4.2 (exact tail recovery and failure of zero-cell descent)

Conditional on `A_g`, the variables `(C_k(g))_(k>=0)` are iid signs with

```text
E(C_k(g)|A_g)=theta^s A_g.                              (4.9)
```

Consequently

```text
sign(theta^s) N^(-1)sum_(k<N)C_k(g) -> |theta|^s A_g,
```

and the Frobenius tail determines `A_g` almost surely.  Nevertheless

```text
E(A_g|K_g)=theta K_g,                                   (4.10)
```

so `A_g` is not measurable from `K_g` when `|theta|<1`.  For distinct
centers `g,h`, the recovered selectors `A_g,A_h` are independent.

#### Proof

By (4.3), the product of the latent `A`-bits in (4.8) equals `A_g`.
The noise sets `{g+2^k e_i:1<=i<=s}` are disjoint for distinct `k` and
within each `k`.  Thus (4.8) is `A_g` times an iid product of `s` noise
bits, proving (4.9); the strong law gives recovery.  Bayes' formula for a
fair `A_g` passed through the binary channel `K_g=A_gE_g` gives (4.10).
The last assertion is Proposition 4.1.  QED.

This theorem is the exact recovery-versus-descent countertest.  Every
finite Frobenius level has only a soft coefficient `theta^s`; infinitely
many levels recover a hard latent center.  The recovered object is a new
tail coordinate.  It neither descends to the visible zero cell nor becomes
constant across escaping spatial cells.

---

## 5. A projectively consistent process-valued grid countermodel

The preceding example can be installed simultaneously in every axis and
face.  This section records the construction so that no finite-diagram
compatibility is being assumed informally.

Let

```text
Gamma=direct_sum_(a>=0) Z^s,
e_(a,0)=0,
e_(a,i)=the i-th generator in block a.                  (5.1)
```

Let `C subset {+-1}^Gamma` be the compact subgroup satisfying, for all
`g,a`,

```text
A_g product_(i=1)^s A_(g+e_(a,i))=1.                   (5.2)
```

It is nonempty and has Haar measure.  Dually its module is the quotient of
the Laurent ring by

```text
P_a=1+sum_(i=1)^s u_(a,i),               a>=0.          (5.3)
```

Eliminating `u_(a,s)` block by block identifies this quotient with a
localization of a polynomial ring.  In particular it is nonzero, the
relations are projectively compatible, every elementary axis line has the
single full simplex relation (5.2), and every proper subline is Haar
product.  The same prime-valuation argument as in Proposition 4.1 shows
that two distinct group monomials remain distinct in the quotient, so
`A_g,A_h` are independent fair signs whenever `g!=h`.  Permuting the
blocks preserves Haar law.

The stronger proper-slab statement also holds.  Let `H` be generated by a
set of blocks not containing `a`, and consider the `s+1` whole slabs

```text
(A_(h+e_(a,i)))_(h in H),             0<=i<=s.          (5.3a)
```

Every proper collection of these slab processes has the product of its
individual slab laws.  Indeed, first quotient the Laurent ring on `H` by
the relations `P_b`, `b!=a`, and call the resulting domain `B`.  A dual
relation coupling the selected slabs would have the form

```text
sum_(i in J) u_(a,i) f_i=0,            f_i in B,        (5.3b)
```

where `u_(a,0)=1` and `J` is proper.  After eliminating
`u_(a,s)=1+sum_(i<s)u_(a,i)`, every proper subset of
`{1,u_(a,1),...,u_(a,s)}` is linearly independent over `B`; comparison of
the omitted indeterminate proves all `f_i=0`.  Haar duality now gives the
claimed independence.  The one full collection has exactly the pointwise
simplex relation (5.2).

At each ordinary time `t in Z`, independently sample a Haar field
`A(t) in C` and iid site noise `E_g(t)` of mean `theta`; put

```text
K_g(t)=A_g(t)E_g(t).                                     (5.4)
```

The time shift on the full field is Bernoulli, hence mixing of all orders.
Each cell process `K_g=(K_g(t))_t` is the same fair Bernoulli process.

For a fixed `0<|delta|<1`, attach at every cell `g`, conditionally on the
whole `K` field, iid complete-row replicas `Y_g^b=(Y_(g,1)^b,...,Y_(g,s)^b)`
whose one-time conditional law is

```text
P((Y_(g,i)^b(t))_i=y | K_g(t)=k)
  =2^(-s)(1+delta k product_i y_i).                     (5.5)
```

Use independent private randomness over `(g,b,t)` subject to (5.5).  The
cell directing law

```text
D_g=eta_(K_g)                                           (5.6)
```

is an injective fixed factor of `K_g`, because

```text
integral product_i y_i(t) dD_g=delta K_g(t).            (5.7)
```

Every proper role marginal is product, the barycenter over the fair cell
is the full product law, and infinitely many replicas recover `D_g`
exactly.  Distinct proper cells have independent `D_g` whenever their
latent/noisy cells are independent; in particular this holds pairwise.

There are two compatible grid readings.

* **Common scale.**  At depth `d`, assign the cell

  ```text
  (i_1,...,i_d) |-> g+sum_(j=1)^d e_(0,i_j).            (5.8)
  ```

  Axis permutations are pointwise identities and `i_j=0` is a literal
  zero-face deletion.  Taking `2^k` copies of one role reaches the
  Frobenius sites in Theorem 4.2.

* **Ordered fresh axes.**  At depth `d`, assign

  ```text
  (i_1,...,i_d) |-> g+sum_(a=1)^d e_(a,i_a).            (5.9)
  ```

  Zero faces are literal and the construction is projectively consistent
  in `d`.  Every axis line has (5.2), every proper family of whole slabs is
  the product of its lower-grid laws by (5.3a)--(5.3b), and axis
  permutations preserve the joint law by block symmetry.

Thus all cellwise empirical selectors, zero-face maps, common-scale
symmetries, ordered projective faces, and latent all-depth simplex
identities coexist with nonconstant, pairwise independent visible
selectors.  The intrinsic Frobenius decoder additionally recovers `A_g`,
which is strictly finer than the visible cell `K_g` by (4.10).

The construction is **not** asserted to be an off-diagonal limit of its
Bernoulli time shift.  That shift is mixing of all orders, so every
pairwise-separated time tuple has product limit.  In particular the model
does not satisfy the R-109 dynamic tag saying that level `d+1` is obtained,
along the same marked powers, as an unweighted graph cluster of the fixed
level-`d` system.  This is the exact hypothesis left outside the
countermodel.  Its ordinary-time action also has positive entropy, so it is
not a counterexample to any correctly stated exclusion of an ergodic
compact factor inside a zero-entropy system; it tests only the proposed
formal descent from the listed grid and empirical identities.

---

## 6. What survives and what remains to be proved

The descent audit can be summarized without introducing a new equivalent
reformulation.

1. **Survives exactly:** the fixed factor map `D`, its equivariance
   `D T^q=R^qD`, cell selectors `D o pi_v`, common-scale identities at equal
   integer sums, and coordinate zero-face projections.
2. **Is forced to decorrelate:** selectors at cells whose actual integer
   difference escapes; their pair law tends to `kappa^2`.
3. **Does not survive as a fixed map:** transport from the zero selector to
   an escaping selector.  Only the stage-dependent map `R^(q_m)` exists.
4. **Is erased empirically:** identities confined to synchronized replica
   labels, because their density tends to zero.
5. **Can be recovered without descending:** an all-depth Frobenius tail
   selector, as Theorem 4.2 shows.

Therefore a successful use of the actual one-`Z` origin must derive a new
closed identity from the simultaneous facts that all finite levels use the
same fixed transformation, the same fixed observables, and the same marked
integer sequences.  It must not exchange an ordered limit with a
common-scale diagonal, replace the moving maps `R^(q_m)` by one fixed map,
or assign positive mass to the sparse synchronized replica diagonal.

## 7. Quantifier audit

* All graph times may be negative; only absolute differences occur.
* Proposition 1.1 uses ordinary twofold mixing with fixed measurable tests.
* Every fixed-graph conclusion distinguishes one fixed map from the moving
  family `R^(q_m)`.
* R-108 is invoked only for each fixed replica number.  No growing-replica
  ordinary limit is asserted.
* The Frobenius recovery is an ordinary almost-sure limit in the explicitly
  constructed countermodel; it is not claimed for the original system.
* The process model is labeled as a static/projective countertest, not as an
  off-diagonal cluster of one mixing generator.
* No entropy, compactness, or spectral theorem is used to infer selector
  descent.
