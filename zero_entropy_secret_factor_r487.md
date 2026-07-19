# R-487 — Zero-entropy equivariant perfect secrets: exact consequences and the PID boundary

## 0. Outcome

Fix an integer `s>=2`.  Let `(X,B,mu,T)` and `(Z,D,nu,S)` be
standard invertible probability-preserving systems and let

```text
F:X^s->Z,
F(Tx_1,...,Tx_s)=S F(x_1,...,x_s)                    (0.1)
```

almost everywhere.  Assume `F_*mu^s=nu` and that the whole factor
`sigma(F)` is independent of every proper coordinate algebra.  Thus, for
every proper `I subsetneq [s]`,

```text
sigma(F) independent sigma(x_i:i in I).                (0.2)
```

Call this a **perfect-secret factor**.  Nontrivial means that `nu` is not
concentrated at one point.

The main problem in this note assumes explicitly that `T` is mixing and

```text
h(T)=0.                                                 (0.2a)
```

Several lemmas are stated under only ergodicity or weak mixing in order to
show exactly where those weaker hypotheses suffice.  Whenever zero entropy
is used, it is repeated in the theorem statement or invoked through (0.2a).

The exact verdict is as follows.

1. Privacy is precisely a balanced-slice assertion.  For every coordinate
   `i` and almost every choice of all other inputs, the section

   ```text
   x_i |-> F(x_1,...,x_s)
   ```

   pushes `mu` to `nu`.  It is not, in general, injective.  Every centered
   output observable pulls back to the pure top Hoeffding space
   `L2_0(mu)^(tensor s)`.
2. If `T` is weakly mixing, every nontrivial output is diffuse.  In
   particular finite and countable atomic secret factors are impossible.
   This is a mixing-factor argument, not an entropy argument.
3. The output entropy obeys the sharper secret-sharing bound

   ```text
   h(S)<=h(T),                                          (0.3)
   ```

   rather than only `h(S)<=s h(T)`.  Consequently `h(S)=0` here.  A fully
   quantified finite-partition/Fano version is proved below.  Zero rate is
   not a contradiction: a mixing zero-entropy factor has maximal entropy
   along a suitably sparse time sequence.
4. If `sigma` is the centered maximal spectral type of `T`, then the
   centered maximal type `tau` of `S` satisfies

   ```text
   tau << sigma^(*s).                                   (0.4)
   ```

   More strongly, Host's pairwise-independent-joining theorem implies that
   some convolution `sigma^(*k)`, `1<=k<=2s-2`, has a nonzero absolutely
   continuous part.  This is a genuine necessary condition, but zero
   entropy does not contradict it.
5. A cross-splicing argument turns every arity `s` secret into a binary
   secret for the finite power `R=T^s`.  It then gives directly a
   nonproduct pairwise-independent threefold self-joining of
   `Q=R times S`.  Thus existence at any arity is equivalent, after a
   finite-power change of base, to the binary invariant-factor problem
   which is literally Ryzhikov's open Question 10 in arXiv:2405.03641.
   It would also answer positively the classical open question asking
   whether a weakly mixing zero-entropy system can have a nontrivial
   pairwise-independent self-joining.  The converse at the joining level
   is not proved: a general pairwise-independent joining need not contain a
   deterministic secret.
6. There are exact no-go theorems after additional hypotheses:

   * countable atomic output;
   * singularity of every `sigma^(*k)`, `1<=k<=2s-2`;
   * a finite-alphabet, same-process, finite-width PIJ decoder;
   * Ryzhikov's balanced one-bit equality-orbit generator;
   * a same-law compact-abelian additive self-secret;
   * or a full-Latin iid-medial operation.  In the last case R-128
     rectifies the operation to compact abelian affine form, and a Pexider
     argument plus Rokhlin's compact-group entropy theorem excludes mixing
     zero entropy.

7. None of these extra hypotheses follows from privacy.  Countable-output
   Latin dilation is static and need not be equivariant; a diffuse
   simultaneous Latin dilation is itself open; and neither associativity,
   divisions, mediality, compactness, nor a nontrivial homoclinic group is
   automatic.

There are explicit zero-entropy **ergodic but non-weakly-mixing** examples:
circle rotations with addition give diffuse full-Latin secrets, multiplication
by an integer after addition gives many-to-one secrets, and a cyclic extension
of any mixing zero-entropy system gives finite secrets.  In contrast, the
literature and registry search found no genuine mixing zero-entropy example
of the full hypothesis.  The horocycle time-one map is the sharp genuine
mixing zero-entropy stress for the spectral and homoclinic overclaims: it has
pure countable Lebesgue spectrum and trivial strong homoclinic group, yet is
mixing of all orders and is not asserted to carry a secret.

Thus the unrestricted mixing problem is not closed by entropy, spectrum, or
static Latinization.  The exact remaining step is a theorem excluding a
nonzero invariant **multiplicative top subalgebra** inside
`C 1 plus L2_0(mu)^(tensor s)`, or an origin-sensitive argument upgrading
that subalgebra to one of the special sectors above.

---

## 1. Balanced slices and the top graph joining

The basic measure-theoretic content should be fixed before any algebraic
language is introduced.  It is useful to allow different input spaces in
this section.

Let `(X_i,B_i,mu_i)`, `1<=i<=s`, be standard probability spaces, let
`F:product_i X_i->Z` be measurable, and put `Y=F(X_1,...,X_s)` under the
product law.  Write `nu=Law(Y)`, `X_A=(X_i)_(i in A)`, and
`X_(-i)=X_([s] setminus {i})`.

### Theorem 1.1 (privacy equals balanced sections)

The following conditions are equivalent.

1. `Y` is independent of `X_A` for every proper `A subsetneq [s]`.
2. `Y` is independent of `X_(-i)` for every `i`.
3. For every `i`,

   ```text
   (F_(x_(-i)))_*mu_i=nu
        for mu_(-i)-almost every x_(-i),                (1.1)
   ```

   where `F_(x_(-i))(x_i)=F(x_1,...,x_s)`.

Equivalently, for each proper `A` and every Borel `C subset Z`,

```text
integral 1_C(F(x_A,x_(A^c))) dmu_(A^c)=nu(C)           (1.2)
```

for `mu_A`-almost every `x_A`.  One conull set can be chosen on which
(1.1) holds simultaneously for all Borel `C`.

#### Proof

Condition 1 implies condition 2.  Conversely, if `A` is proper, choose
`i notin A`.  Then `sigma(X_A) subset sigma(X_(-i))`, so independence from
the latter implies independence from the former.

For a Borel set `C`, Fubini and the defining property of conditional
expectation give

```text
E(1_(Y in C)|X_(-i))(x_(-i))
 =integral 1_C(F(x_i,x_(-i)))dmu_i(x_i).               (1.3)
```

The left side equals `nu(C)` almost surely for every `C` exactly when `Y`
is independent of `X_(-i)`.  A standard Borel space has a countable
measure-determining class.  Intersecting the corresponding conull sets and
then using the monotone-class theorem turns the scalar identities into the
probability-measure identity (1.1).  The same calculation with `A` proves
(1.2).  QED.

The theorem says **measure preserving**, not invertible.  On an atomless
space a section can be arbitrarily many-to-one.  Null changes of `F` also
show that pointwise Latin identities cannot be inferred from product-a.e.
privacy.

### Corollary 1.2 (the graph is a pure top joining)

Return to the homogeneous dynamical setup (0.1)--(0.2) and put

```text
lambda=(id_X^s,F)_*mu^s                              (1.4)
```

on `X^s times Z`.  Then:

1. `lambda` is invariant under `T^s times S`;
2. every proper marginal of the `s+1` roles
   `(X_1,...,X_s,Z)` is the corresponding product marginal;
3. `lambda` is not the full product if `F` is nontrivial.

#### Proof

Invariance is (0.1).  A proper marginal omitting `Z` is a marginal of the
input product.  A proper marginal containing `Z` contains only a proper
input coalition, so (0.2) makes it product.  Finally, if `lambda` were the
full product, `sigma(F)` would be independent of the full input algebra
which contains it.  Every event in `sigma(F)` would then be independent of
itself and have probability zero or one, making `F` trivial.  QED.

Thus the graph law is an `(s+1)`-way interaction with no lower-order
marginal trace.  It has a deterministic top coordinate, which is stronger
than merely postulating a proper-product joining.

### Corollary 1.3 (the factor is a multiplicative top subalgebra)

Put `H=L2_0(X,mu)`.  The Hoeffding decomposition is

```text
L2(X^s)=direct_sum_(A subset [s]) H_A,
H_A=(tensor_(i in A)H) tensor constants elsewhere.    (1.5)
```

If `g in L2_0(Z,nu)`, then

```text
Jg:=g o F belongs to H_[s]=H^(tensor s).                (1.6)
```

Consequently

```text
K=J L2_0(Z,nu) subset H^(tensor s)                     (1.7)
```

is closed and invariant under `U_T^(tensor s)`.  Moreover
`C1 plus K` is a unital multiplicatively closed subspace: for bounded
`f,g in C1 plus K`, their product again belongs to `C1 plus K`.

#### Proof

For every `i`, privacy gives

```text
E(Jg|X_(-i))=integral g dnu=0.                          (1.8)
```

In (1.5), the intersection of the kernels of all the coatom conditional
expectations is exactly `H_[s]`, proving (1.6).  Equivariance intertwines
the Koopman operators.  The map `J` is the pullback of a factor map, hence
is unital and multiplicative on bounded functions.  QED.

The nonlinear last sentence is the structure forgotten by a purely
spectral argument.  The unrestricted problem is precisely whether a
mixing zero-entropy `T` can support such a nonzero invariant top algebra.

---

## 2. Finite and countable laws: exact balance and the Latin threshold

Suppose first that the output is finite or countable and write

```text
p_z=nu({z}).                                             (2.1)
```

Theorem 1.1 becomes the simultaneous fiber-mass identity

```text
mu_i{x_i:F(x_i,x_(-i))=z}=p_z                           (2.2)
```

for every `i,z` and almost every `x_(-i)`.

### Proposition 2.1 (finite frequency hypercubes)

Assume the `X_i` are finite and every `mu_i` has full support.  Then (2.2)
holds on every coordinate line.  In particular every line meets every
symbol in `supp(nu)`, and

```text
|supp(nu)|<=|X_i|.                                      (2.3)
```

If `mu_i` is uniform on `n_i` points, then every line contains `z`
exactly `n_i p_z` times.  Therefore `n_i p_z` is an integer.  If `nu` is
uniform on `q` symbols, `q` divides every `n_i` and each line contains each
symbol `n_i/q` times.

#### Proof

Every conditioning tuple has positive mass, so an exceptional line in
(2.2) would itself have positive product mass.  The remaining statements
are immediate from (2.2).  QED.

This is the exact general conclusion.  A frequency hypercube need not be
Latin.  For example, with uniform `X_i=Z/nZ` and any map `q:Z/nZ->C`,

```text
F(x_1,...,x_s)=q(x_1+...+x_s)                           (2.4)
```

is private from every proper coalition.  If `q` is many-to-one, so are all
sections.

### Theorem 2.2 (equal finite cardinality forces a quasigroup)

Assume `s>=2`, every `X_i` has `q<infinity` points, every `mu_i` has full
support, and `|supp(nu)|=q`.  Then the perfect-secret property holds if and
only if

1. every coordinate line of `F` is a bijection onto `supp(nu)`; and
2. all the `mu_i` and `nu` are uniform.

Thus the graph is an orthogonal array

```text
OA(q^s,s+1,q,s)                                        (2.5)
```

of index one, equivalently `F` is an `s`-ary quasigroup or Latin
hypercube.

#### Proof

By Proposition 2.1, a coordinate line maps its `q` points onto all `q`
positive-mass output symbols, and hence is bijective.

Fix distinct coordinates `i,j`, fix `a in X_i`, and fix all coordinates
other than `i,j`.  Put

```text
z=F(a,x_j,x_(-(i,j))).                                  (2.6)
```

The unique `i`-preimage of `z` on that line is `a`, so (2.2) gives
`p_z=mu_i(a)`.  As `x_j` varies, bijectivity in coordinate `j` makes `z`
run through every output symbol.  Hence all `p_z` equal `mu_i(a)`, so they
equal `1/q`.  Applying the same line identity gives `mu_i(a)=1/q` for
every `i,a`.  Conversely, uniformity and bijective sections make every
conditional output law uniform, and Theorem 1.1 applies.  QED.

No associativity or medial law occurs in this proof.  A finite quasigroup
may be nonassociative and nonmedial.

### Proposition 2.3 (countably infinite atomic Latin no-go)

Let every `X_i` and `Z` be countably infinite, give every point positive
mass, and suppose every coordinate line is a bijection `X_i->Z`.  Then no
perfect-secret map exists.

#### Proof

Again (2.2) holds on every line.  Fix `i!=j`, a value `a in X_i`, and the
other coordinates.  As `x_j` varies, the Latin property makes
`F(a,x_j,...)` range over all `z in Z`.  On the `i`-line the unique
preimage of each such `z` is `a`, so

```text
p_z=mu_i(a)>0 for every z in Z,                          (2.7)
```

which cannot sum to one.  QED.

This is an atomic obstruction.  It does not apply to atomless measured
quasigroups such as circle addition.

### Proposition 2.4 (discrete entropy circuit)

If all variables are countable-valued, then, in the extended sense,

```text
H(Y)<=H(X_i) for every i,                               (2.8)
H(Y)<=sum_(i in A^c)H(X_i) for every proper A.          (2.9)
```

When the entropies are finite,

```text
H(Y|X_A)=H(Y)                         (A proper),
H(Y|X_[s])=0,                                           (2.10)
I(Y;X_i|X_A)=0                     if A union {i} proper,
I(Y;X_i|X_(-i))=H(Y).                                  (2.11)
```

The total correlation of `(X_1,...,X_s,Y)` is exactly `H(Y)`.

#### Proof

For almost every fixed `x_A`, the deterministic map from `X_(A^c)` to
`Y` has output law `nu`.  Discrete entropy cannot increase under a
deterministic map, proving (2.9) and hence (2.8).  Independence gives the
first half of (2.10) and the zero conditional entropy is determinism.
The chain rule gives (2.11).  Finally,

```text
H(X_1,...,X_s,Y)=sum_i H(X_i),                          (2.12)
```

while the sum of the marginal entropies has the additional term `H(Y)`.
QED.

Differential entropy must not be substituted in this proposition.  On
nonatomic spaces the safe statements are (1.1), mutual information, and
finite-partition entropy.

---

## 3. Atomic dynamical factors and explicit ergodic countermodels

### Proposition 3.1 (weak mixing makes a nontrivial secret diffuse)

If `T` is weakly mixing, then `S` is weakly mixing.  Consequently a
countable atomic `Z` is trivial modulo null sets.  The same conclusion
holds, a fortiori, when `T` is mixing.

More generally, an ergodic invertible probability transformation on a
countable atomic space is a uniform finite cycle.  A weakly mixing one is
the one-point cycle.

#### Proof

Finite Cartesian powers and factors of a weakly mixing system are weakly
mixing, so `S` is weakly mixing.  An invertible probability transformation
maps atoms to atoms of the same mass.  Ergodicity puts all positive-mass
atoms in one orbit.  An infinite orbit of equal positive masses is
impossible, so the orbit is a finite cycle with uniform weights.  A
nontrivial finite cycle has nonconstant eigenfunctions and is not weakly
mixing.  QED.

Here “finite factor” means a finite **invariant factor space**.  A diffuse
zero-entropy mixing process may of course have finite generating
partitions or finite-valued time-zero observations.

Ergodicity alone does not suffice.  The following models are exact.

### Example 3.2 (zero-entropy ergodic full-Latin secret)

Let `K=T=R/Z` with Haar measure, let `a` be irrational, and put

```text
T_a x=x+a,
F(x_1,...,x_s)=x_1+...+x_s mod 1,
S z=z+s a.                                              (3.1)
```

Every section is a Haar-preserving bijection, so `F` is independent of
every proper input coalition.  Both `T_a` and `S` are ergodic and have
zero entropy.  They are not weakly mixing because their characters are
eigenfunctions.

### Example 3.3 (equivariance and privacy do not give divisions)

For any integer `d>=2`, keep the same rotation and set

```text
F_d(x_1,...,x_s)=d(x_1+...+x_s) mod 1,
S_d z=z+d s a.                                          (3.2)
```

Every section preserves Haar but is `d`-to-one.  The secret is nontrivial,
ergodic, equivariant, and zero entropy, yet it is not Latin.

### Example 3.4 (finite secret for an ergodic zero-entropy system)

Let `R` be any mixing zero-entropy automorphism, let `q` be a prime not
dividing `s`, and define

```text
X=Y times Z/qZ,
T(y,j)=(Ry,j+1),
F((y_1,j_1),...,(y_s,j_s))=sum_i j_i mod q,
S z=z+s mod q.                                          (3.3)
```

The map `T` is ergodic because `T^q` restricts to `R^q` on each fiber; it
has zero entropy and a nontrivial finite eigenfactor.  The output is a
uniform `q`-cycle, and the final missing `j_i` is a uniform one-time pad.
Thus (3.3) is a finite perfect secret.  Neither `T` nor `S` is weakly
mixing.

These examples give genuine countermodels to every proposed no-go which
uses only ergodicity and zero entropy.

---

## 4. A quantified entropy-rate theorem and the sequence-entropy escape

Although ordinary factor monotonicity already gives `h(S)<=s h(T)`,
privacy lets the output be charged to any one share.

### Theorem 4.1 (one-share entropy bound with a finite-name ledger)

Let the input systems be `(X_i,mu_i,T_i)`, let `F` be equivariant from
their product to `(Z,nu,S)`, and assume perfect privacy.  Let `alpha` be a
finite partition of `Z` with `q` atoms.  For every `delta>0` there are
finite partitions `beta_i` of `X_i` such that, for every `i` and every
`N>=1`,

```text
H_nu(join_(n=0)^(N-1) S^(-n)alpha)
 <=H_(mu_i)(join_(n=0)^(N-1) T_i^(-n)beta_i)
   +N d_q(delta),                                       (4.1)
```

where

```text
d_q(delta)=min(log q,
                h_2(delta)+delta log(q-1)).             (4.2)
```

Consequently

```text
h(S,alpha)<=h(T_i) for every i,
h(S)<=min_i h(T_i).                                     (4.3)
```

In the homogeneous case, `h(S)<=h(T)`.

#### Proof

Let `P=F^(-1)alpha`.  A finite partition on a standard product space can
be approximated in Rokhlin distance by a finite partition measurable with
respect to a rectangle algebra

```text
join_i beta_i.                                          (4.4)
```

Equivalently, after refining the `beta_i` if necessary, there is a
decoder `D` from their joint atom labels to the atom labels of `P` whose
error is at most `delta`.

Apply the shifted decoder at times `0,...,N-1`.  Let `A_N` be the true
`alpha`-name, let `D_(i,N)` be the `beta_i`-name of share `i`, and let
`D_(-i,N)` contain the other share names.  Coordinatewise Fano followed
by subadditivity gives

```text
H(A_N|D_(i,N),D_(-i,N))<=N d_q(delta).                  (4.5)
```

The whole output factor is independent of the entire `(-i)` coordinate
factor, so `A_N` is independent of `D_(-i,N)`.  Therefore

```text
H(A_N)
 =I(A_N;D_(i,N)|D_(-i,N))
   +H(A_N|D_(i,N),D_(-i,N))
 <=H(D_(i,N))+N d_q(delta),                             (4.6)
```

which is (4.1).  Divide by `N`, take the limit, and then let `delta` tend
to zero.  Supremizing over `alpha` proves (4.3).  QED.

The same proof works for an arbitrary finite time set `J subset Z`:

```text
H_nu(join_(n in J)S^(-n)alpha)
 <=H_(mu_i)(join_(n in J)T_i^(-n)beta_i)
   +|J|d_q(delta).                                      (4.7)
```

Thus the secret has no hidden entropy-rate multiplier.  When `h(T)=0`,
Theorem 4.1 says exactly `h(S)=0`, not that `S` is trivial.

### Theorem 4.2 (mixing has maximal sparse partition entropy)

Let `R` be mixing and let `alpha` be any finite partition.  Given positive
numbers `epsilon_j` with `sum_j epsilon_j<infinity`, there are integers

```text
0=n_1<n_2<...                                            (4.8)
```

such that, for every `N`,

```text
H(join_(j=1)^N R^(-n_j)alpha)
 >=N H(alpha)-sum_(j=2)^N epsilon_j.                    (4.9)
```

Hence the entropy of `alpha` along this sequence equals `H(alpha)`, even
if `h(R)=0`.

#### Proof

After choosing `n_1,...,n_(j-1)`, put
`Q=join_(l<j)R^(-n_l)alpha`.  This is one fixed finite partition.  Mixing
gives cellwise convergence of `(Q,R^(-n)alpha)` to the product table, and
continuity of finite Shannon entropy gives

```text
H(R^(-n)alpha|Q)->H(alpha).                             (4.10)
```

Choose `n_j` so that the conditional entropy is at least
`H(alpha)-epsilon_j`.  Sum by the entropy chain rule.  QED.

If `T` is mixing, so is its factor `S`.  Any nontrivial finite output
partition therefore has positive, indeed maximal, entropy along a sparse
sequence.  Formula (4.7) merely forces some input finite names to carry the
same sparse information.  This is fully compatible with zero KS entropy.
Charging replica number or a recursively sparse time sequence as if it had
positive time density is therefore invalid.

### Static-time warning

If one checks privacy only at time zero rather than for the invariant
factor `sigma(F)`, no entropy-rate statement follows.  For example, take
independent stationary symmetric binary Markov chains `X,X'` with stay
probability `a!=1/2` and put `Y_n=X_n xor X'_n`.  Each scalar `Y_n` is fair
and independent of the entire opposite input path, but the output path is
not independent of either input path:

```text
P(Y_1=Y_0|X_0,X_1)=a       if X_1=X_0,
                         =1-a otherwise.                (4.11)
```

Indeed `Y` is Markov with flip probability `2a(1-a)` and entropy rate
`h_2(2a(1-a))`, which can exceed the entropy rate `h_2(1-a)` of either
input.  Hypothesis (0.2) is process-level and avoids this failure.

---

## 5. Cross-splicing and cyclicization: reduction to the open binary problem

This is the strongest unrestricted structural consequence.

### Theorem 5.1 (cross-splicing reduces every arity to two)

Put

```text
U=X^s,      rho=mu^s,      R=T^s.                       (5.0a)
```

Write points of two independent copies of `U` as

```text
u=(a_1,...,a_(s-1),c),
v=(d_1,...,d_(s-1),b),                                  (5.0b)
```

and define

```text
G(u,v)=F(a_1,...,a_(s-1),b).                            (5.0c)
```

Then `G_* (rho times rho)=nu`, `G` is independent of the full first
`U` coordinate and of the full second `U` coordinate, and

```text
G(Ru,Rv)=S G(u,v).                                      (5.0d)
```

Consequently `G` is a binary perfect-secret factor of `R tensor R`.  If
`T` is weakly mixing, respectively mixing with zero entropy, then so is
`R`.

#### Proof

Condition on `u`.  Only `a=(a_1,...,a_(s-1))` is used in (5.0c), while
`b` remains a fresh `mu` variable.  The balanced last-coordinate slice
from Proposition 1.1 therefore gives conditional law `nu`.  Hence `G` is
independent of `u`.  Condition instead on `v`.  Only `b` is used, while
`a` remains fresh with law `mu^(s-1)`.  Independence of `F` from its last
coordinate says that this conditional law is again `nu`; hence `G` is
independent of `v`.  Equation (5.0d) follows immediately from (0.1).  The
claims about powers, mixing, and entropy are standard finite-product
facts.  QED.

This is stronger than merely embedding the original graph joining in a
larger array.  It proves that the existence problem at any finite arity is
the binary existence problem, with the harmless replacement `T` by its
finite power `T^s`.  In particular, when `T` is weakly mixing, `R tensor R`
is ergodic and the factor `sigma(G)` satisfies exactly the hypotheses in
Ryzhikov's Question 10.

### Theorem 5.2 (direct pairwise-independent self-joining)

Let `G` be as in Theorem 5.1 and set

```text
W=U times Z,      omega=rho times nu,      Q=R times S.  (5.0e)
```

There is a nonproduct pairwise-independent threefold self-joining of `Q`.
If `T` is mixing and `h(T)=0`, then `Q` is mixing and `h(Q)=0`.

#### Proof

Take `u,v,w` iid with law `rho` and `z_1,z_2` iid with law `nu`, all five
variables independent, and put

```text
W_1=(u,z_1),      W_2=(v,z_2),
W_3=(w,G(u,v)).                                          (5.0f)
```

Every `W_i` has law `omega`.  The first two are independent.  Independence
of `G(u,v)` from `u` makes `W_1` and `W_3` independent, and independence
from `v` does the same for `W_2,W_3`.  The full law is not product: its
last `Z` coordinate is the deterministic nonconstant function `G(u,v)` of
the first two `U` coordinates, whereas under `omega^3` its conditional law
would be `nu`.  Equivariance (5.0d) makes the law invariant under `Q^3`.
Finally `S` is a factor of `T^s`, so it is mixing when `T` is, and Theorem
4.1 gives `h(S)=0`; hence `Q` is mixing and has zero entropy.  QED.

### Theorem 5.3 (cyclic-array self-joining)

Let `m=s+1`.  Let `lambda` be the graph joining (1.4), and label its role
systems

```text
(Y_j,nu_j,R_j)=(X,mu,T) for 0<=j<s,
(Y_s,nu_s,R_s)=(Z,nu,S).                                (5.1)
```

There is a nonproduct `m`-fold self-joining `Lambda` of

```text
R=product_(j=0)^(m-1) R_j=T^s times S                   (5.2)
```

such that every proper collection of its `m` coordinates is independent.

#### Proof

Take `m` independent rows

```text
Y^(r)=(Y_0^(r),...,Y_(m-1)^(r)), r in Z/mZ,             (5.3)
```

each with law `lambda`.  For `c in Z/mZ`, define the column

```text
W_c=(Y_j^(j+c))_(j in Z/mZ).                            (5.4)
```

The entries of one column come from distinct independent rows, so `W_c`
has the product law `rho=product_j nu_j`, the state law of (5.2).

Let `C subset Z/mZ` have `k<m` columns.  Inside a fixed row `r`, equation
`r=j+c` selects exactly `k` distinct roles of `lambda`.  Because `k<m`,
their law is product by Corollary 1.2.  Different rows are independent.
It follows that

```text
Law((W_c)_(c in C))=rho^(tensor k).                     (5.5)
```

All `m` columns together are just a permutation of the coordinates of
`lambda^(tensor m)`.  If their law were `rho^(tensor m)`, undoing that
permutation would make `lambda^(tensor m)` product and hence make `lambda`
product, contrary to nontriviality.  The construction commutes with the
product transformations, so its law is an invariant self-joining of `R`.
QED.

### Theorem 5.4 (cyclic reduction to a threefold PI joining)

Under the same hypotheses there is a mixing zero-entropy system `Q` with a
nonproduct pairwise-independent threefold self-joining whenever `T` is
mixing and `h(T)=0`.

One may take a finite power of `R` in (5.2), explicitly

```text
Q=R^m=(T^s times S)^(s+1).                              (5.6)
```

#### Proof

Partition the `m>=3` columns of Theorem 5.3 into three nonempty blocks
`C_A,C_B,C_C`, and call the resulting block variables `A,B,C`.  Any two
blocks omit the nonempty third block, so (5.5) makes them independent.
Their full law `eta` is nonproduct because it is just `Lambda` with
coordinates grouped.

Take three independent copies `(A_r,B_r,C_r)`, `r in Z/3Z`, of `eta` and
put

```text
V_0=(A_0,B_1,C_2),
V_1=(A_1,B_2,C_0),
V_2=(A_2,B_0,C_1).                                     (5.7)
```

Each `V_i` has the same product marginal, namely the state law of
`A times B times C=R^m`.  Every pair of `V_i`'s selects at most two roles
from each copy of `eta`, hence is independent.  The full array is a
coordinate permutation of `eta^(tensor 3)` and is nonproduct.

If `T` is mixing, then `T^s`, its factor `S`, `R`, and `Q` are mixing.
Theorem 4.1 gives `h(S)=0`, so finite-product additivity gives `h(Q)=0`.
QED.

For `s=2`, the first cyclic array already has three columns.  The second
symmetrization is included to cover every arity uniformly.

The joining (5.7) is not asserted to have one coordinate determined by the
other two.  The cyclic permutation puts some input roles, not only the
output role of the graph, in each missing column; recovering them would
require Latin divisions.  Therefore Theorem 5.4 proves a one-way reduction
to the classical PID question, not an equivalence.

The published question is explicitly recorded by Janvresse--de la Rue and
by Ryzhikov: does a weakly mixing zero-entropy system admit any nontrivial
pairwise-independent self-joining?  A mixing example of (0.1)--(0.2) would
answer that question affirmatively.  Conversely, a negative PID theorem
would exclude the secret, while a no-go theorem just for deterministic
secrets would be logically weaker and could in principle be proved first.

There is an even closer published formulation.  Question 10 of Ryzhikov,
*Unsolved problems on joinings, multiple mixing, spectrum, and rank*,
arXiv:2405.03641, asks: if an invariant factor of the ergodic product
`T tensor T` is independent of both coordinate algebras, must `T` have
positive entropy?  On a standard probability space an invariant factor is
represented by a factor map, so this is exactly the unrestricted `s=2`,
weakly mixing version of (0.1)--(0.2).  Thus even the binary case is not a
missing elementary entropy lemma; it is recorded verbatim as open.

---

## 6. Spectral convolution and Host's quantified obstruction

Let `U` be the Koopman operator of `T` on `H=L2_0(X,mu)`, and let `sigma`
be a probability representative of its maximal spectral type.  Convolution
is on the circle under multiplication.

### Theorem 6.1 (top spectral domination)

If `g in L2_0(Z,nu)`, then

```text
sigma_(g o F) << sigma^(*s).                            (6.1)
```

Consequently the centered maximal spectral type `tau` of `S` satisfies

```text
tau << sigma^(*s).                                     (6.2)
```

For a simple tensor `h=h_1 tensor ... tensor h_s`, one has the exact
identity

```text
sigma_h=sigma_(h_1)*...*sigma_(h_s).                    (6.3)
```

For a general finite tensor expansion
`h=sum_r h_(1r) tensor ... tensor h_(sr)`, the exact formula uses complex
cross-spectral measures:

```text
sigma_h=sum_(r,t)
 sigma^(1)_(h_(1r),h_(1t))*...*
 sigma^(s)_(h_(sr),h_(st)).                            (6.4)
```

Thus (6.1) is domination, not a claim that every secret observable has one
positive product factorization.

#### Proof

Corollary 1.3 puts `g o F` in `H^(tensor s)`.  The maximal spectral type of
`U^(tensor s)` on this tensor space is the pushforward of
`sigma^(tensor s)` under circle multiplication, namely `sigma^(*s)`.  This
proves (6.1), and equivariance makes the factor pullback an isometric
intertwiner, proving (6.2).

For a simple tensor,

```text
hat(sigma_h)(n)=<U^(tensor s n)h,h>
 =product_i <U^n h_i,h_i>,                             (6.5)
```

which is (6.3).  Bilinear expansion gives (6.4).  QED.

### Theorem 6.2 (a finite convolution must have an AC part)

Assume `T` is weakly mixing and `F` is nontrivial.  Then

```text
there exists k in {1,...,2s-2}
such that sigma^(*k) is not singular to Haar measure.  (6.6)
```

Equivalently, at least one of those convolution powers has a nonzero
absolutely continuous component.

#### Proof

Group the graph joining `lambda` into the three systems

```text
A=X_1,
B=X_2,
C=(X_3,...,X_s,Z),                                    (6.7)
```

with `C=Z` when `s=2`.  Corollary 1.2 says their joining is
pairwise independent and nonproduct.  All three systems are weakly mixing:
`S` is a factor of `T^s`, and finite products preserve weak mixing.

Suppose for contradiction that every `sigma^(*k)`, `1<=k<=2s-2`, is
singular.  The maximal types of `A` and `B` are singular.  By (6.2), the
maximal type `tau` of `S` is dominated by the singular measure
`sigma^(*s)`.  The centered space of `C=T^(s-2) times S` decomposes into
the tensor sectors whose maximal types are dominated by

```text
sigma^(*j),                    1<=j<=s-2,
sigma^(*j)*tau,                0<=j<=s-2.               (6.8)
```

The second family is dominated by `sigma^(*(s+j))`; every exponent in
(6.8) lies between `1` and `2s-2`.  Hence `C` also has singular maximal
spectral type.

Host's theorem says that every pairwise-independent joining of weakly
mixing systems with singular maximal spectral types is the independent
joining.  Applied to `(A,B,C)`, it contradicts nonproductness.  QED.

For `s=2`, the conclusion is particularly transparent: either `sigma`
or `sigma*sigma` has an AC component.

Theorem 6.2 is an exact special-case no-go: if all the displayed
convolution powers are singular, the secret is impossible.  It gives no
general entropy contradiction.  Singular measures may acquire AC
convolution powers, and a zero-entropy system may itself have Lebesgue
spectrum.

### Genuine mixing zero-entropy spectral stress

The time-one horocycle map on a compact hyperbolic surface is mixing, has
zero entropy, and has pure countable Lebesgue spectrum on `L2_0`.  Thus it
satisfies (6.6) in the strongest possible way.  It has no nontrivial
Bernoulli factor by entropy monotonicity and no nontrivial Gaussian factor
by the Gaussian entropy dichotomy.  It is mixing of all orders, so it is
not a counterexample to multiple mixing and is not claimed to possess a
secret.  It proves that the spectral conclusion of Theorem 6.2, even
strengthened to pure Lebesgue maximal type, cannot be spatialized into the
algebraic factor needed here.

---

## 7. What measurable Latin dilation does and does not provide

Privacy is sometimes called a multistochastic or orthogonal-array
condition.  That terminology must not silently add divisions.

### 7.1 Static countable-output dilation

For `s=2`, the graph law of `(X_1,X_2,F)` is a pairwise-independent
joining.  R-349 proves the following precise theorem: if one marginal
(in particular the output) is countable, then after atomless extensions of
the three marginal spaces there is a jointly measurable full-Latin
operation whose graph projects to the original joining.  The proof uses a
measurable disjoint-graph decomposition of bounded doubly stochastic
densities.

For `s>2`, one may aggregate `X_2 times ... times X_s` into one input and
obtain a binary static dilation.  This does **not** give an `s`-ary
rolewise dilation.

The exact limitations are:

1. the extension adds new atomless coordinates;
2. it is a theorem about one static joining, not about the actions `T,S`;
3. the constructed sections need not commute with the diagonal dynamics;
4. it does not retain a physical realization by powers of one marked `T`;
5. for diffuse output, R-349 gives a balanced deterministic sampler but a
   simultaneous measurable factorization of all null fibers into Latin
   graphs remains open;
6. independently dilating a sequence of finite output partitions gives no
   compatible inverse system of divisions.

Thus the fact that weak mixing forces `Z` to be diffuse puts the mixing
case exactly outside R-349's completed countable-output theorem.

### 7.2 Same-time Latin laws are not process privacy

Suppose `H` is a stationary fair, non-iid binary Markov chain and `A` is an
independent iid fair process.  Pointwise XOR gives

```text
R=A,
S=A xor H,
U=H.                                                    (7.1)
```

At each time this is a full Latin triple and every pair is independent.
It is shift-equivariant.  But as paths `R xor S=H`, so the `R` and `S`
processes are not independent whenever `H` is not iid.  Per-time Latin
dilations therefore cannot be pasted into the process-level statement
(0.2).

### 7.3 Finite-width PIJ is a genuine extra hypothesis

Janvresse--de la Rue consider a finite-alphabet stationary process and a
pairwise-independent **self**-joining in which the third time-zero symbol
is a continuous, equivalently fixed finite-window, function of the first
two complete paths.  Their theorem says that a zero-entropy process with
this PIJ property is periodic; hence an aperiodic example has positive
entropy.

Our hypothesis lacks two clauses needed there:

* the output system `S` need not be a copy of `T`;
* `F` is only measurable on the whole state space and need not have a
  fixed symbolic window.

The cyclicization in Section 5 also need not leave one supercoordinate
deterministic from the other two, because doing so would require divisions.
The finite-width theorem is therefore a valid special-sector exclusion,
not an unrestricted proof.

### 7.4 Ryzhikov's balanced equality-generator sector

There is also a sharp published binary special case adjacent to the open
problem itself.  In the independent-factor setting of Question 10, let
`A subset X` have `mu(A)=1/2` and put

```text
D=(A times A) union (A^c times A^c).                    (7.2)
```

Ryzhikov's Theorem 2.3 says that if the invariant factor is generated by
the orbit of `D` under `T tensor T`, then this factor is Bernoulli.  If it
is nontrivial, entropy monotonicity gives

```text
0<h(factor)<=h(T tensor T)=2h(T).                       (7.3)
```

Thus the simplest balanced equality/XOR generator cannot occur at zero
entropy.  The theorem depends crucially on this one-bit orbit generator;
it does not classify an arbitrary diffuse measurable independent factor.

---

## 8. Compact groups and the medial affine no-go

Compact group addition is the first candidate one should test, and it is
also where the entropy hypothesis has real force.

### 8.1 The direct compact-group construction

If `K` is a compact group with Haar measure and `A:K->K` is a continuous
group automorphism, then ordered multiplication

```text
F(x_1,...,x_s)=x_1 x_2 ... x_s                         (8.1)
```

is a full-Latin perfect secret and satisfies

```text
F(Ax_1,...,Ax_s)=A F(x_1,...,x_s).                     (8.2)
```

No commutativity is needed for privacy: after fixing all other inputs, the
missing input is followed and preceded by fixed group translations, which
preserve Haar.

This does not produce the desired mixing zero-entropy model.  In the
compact **abelian** case, the exact theorem used here is Rokhlin's 1961
theorem:

> A continuous Haar-preserving ergodic automorphism of a nontrivial compact
> metrizable abelian group has positive Kolmogorov--Sinai entropy.

Thus a mixing compact abelian group automorphism cannot have zero entropy.
There is a classical Yuzvinskii extension of the completely-positive-
entropy statement to compact groups, but no nonabelian version is needed
for any conclusion below.  In particular, this note does not use a compact
group entropy theorem for arbitrary affine maps, skew products, or merely
measurable quasigroups.

If the **output** `S` in (0.1) is a nontrivial compact abelian group
automorphism, the contradiction is even more direct: mixing of `T` makes
`S` mixing and hence ergodic, Rokhlin gives `h(S)>0`, while Theorem 4.1
gives `h(S)=0`.

### 8.2 Same-law additive rigidity

**Proposition 8.1.**  Let `K` be a compact metrizable abelian group and let
`xi_1,xi_2` be iid with law `theta`.  If

```text
xi_3=xi_1+xi_2,                                         (8.2a)
```

the three variables are pairwise independent, and all three have law
`theta`, then `theta` is Haar measure on a closed subgroup `H<=K`.

Indeed, independence of `xi_1` and `xi_3` says

```text
delta_x * theta=theta for theta-a.e. x.                 (8.2b)
```

The translation stabilizer

```text
H={h in K:delta_h*theta=theta}                          (8.2c)
```

is a closed subgroup and (8.2b) gives `theta(H)=1`.
By definition `theta` is invariant under every translation in `H`, hence
it is Haar measure on `H`.

If a continuous group automorphism `A` preserves `theta` ergodically, then
`A(H)=H` and `A|H` is an ergodic compact abelian group automorphism.
Unless `theta` is a point mass, Rokhlin's theorem gives `h(A|H)>0`.
Applied to the path group `K_0^Z` and its shift, this excludes a nontrivial
zero-entropy stationary process whose two iid copies and coordinatewise sum
are pairwise independent copies of the same process.  The same-law and
additive clauses are essential; neither follows from (0.1)--(0.2).

### 8.3 A measurable Pexider lemma

The following lemma makes the medial sector precise.

**Lemma 8.2 (compact Pexider).**  Let `K` be a compact metrizable abelian
group with Haar measure, `s>=2`, and let measurable maps
`G,f_1,...,f_s:K->K` satisfy

```text
G(u_1+...+u_s)=f_1(u_1)+...+f_s(u_s)                   (8.3)
```

for Haar-product almost every tuple.  Then there are a continuous group
homomorphism `B:K->K` and constants `d,d_i` such that

```text
G(u)=Bu+d,
f_i(u)=Bu+d_i,
d=sum_i d_i                                             (8.4)
```

almost everywhere.  If one `f_i` is an invertible Haar-preserving map,
then `B` is a group automorphism.

#### Proof

By Fubini choose representatives and fixed values of all but two variables
on which (8.3) holds.  Taking a difference after replacing one variable by
`u+h` shows that

```text
G(w+h)-G(w)=f_i(u+h)-f_i(u)                             (8.5)
```

depends only on `h`, not on `w,u`, almost everywhere.  Call it `B(h)`.
Applying two successive differences gives `B(h+k)=B(h)+B(k)`.  Measurable
homomorphisms between locally compact second-countable groups are
continuous.  Subtracting `Bu` from every term of (8.3) leaves functions
whose differences vanish, hence constants, proving (8.4).

If `f_i` is Haar preserving, `B_*m=m`, so `B` is onto.  If its kernel
contained `k!=0`, any conull set on which `f_i` were injective would meet
its translate by `k` in a conull set, producing two points with the same
image.  Thus almost-everywhere invertibility forces trivial kernel.  QED.

### Theorem 8.3 (compact affine secret no-go)

Let `K` be a nontrivial compact metrizable abelian group with Haar measure.
Let `alpha_i` be continuous automorphisms and

```text
Q(x_1,...,x_s)=c+sum_i alpha_i x_i.                    (8.6)
```

Suppose invertible Haar-preserving maps `T_0,S_0` satisfy

```text
S_0 Q(x_1,...,x_s)=Q(T_0x_1,...,T_0x_s)                (8.7)
```

almost everywhere.  Then `T_0` and `S_0` are affine compact-group maps.
If `T_0` is mixing, it has positive entropy.  In particular it cannot be a
mixing zero-entropy automorphism.

#### Proof

Set `u_i=alpha_i x_i` and rewrite (8.7) as

```text
[S_0(c+sum_i u_i)-c]
 =sum_i [alpha_i T_0 alpha_i^(-1)](u_i).               (8.8)
```

Lemma 8.2 gives a common continuous automorphism `A` and affine formulas.
Conjugating back shows

```text
T_0x=Bx+b                                                  (8.9)
```

for a continuous group automorphism `B`.

The difference map `D:K times K->K`, `D(x,y)=x-y`, satisfies

```text
D(T_0x,T_0y)=B D(x,y).                                  (8.10)
```

Hence `B` is a factor of `T_0 times T_0`.  If `T_0` is mixing, `B` is
mixing and therefore ergodic.  If `h(T_0)=0`, entropy monotonicity and
product additivity would give

```text
h(B)<=h(T_0 times T_0)=0,                               (8.11)
```

contradicting Rokhlin's theorem.  QED.

The difference-factor proof deliberately avoids assuming, without proof,
that every affine map has the same entropy as its linear part.

### Corollary 8.4 (the R-128 sector is excluded)

Suppose, in addition to privacy, that after identifying input and output
spaces one has a product-a.e. full-Latin operation satisfying the iid
medial matrix identity required in R-128.  R-128 rectifies it to (8.6) on a
compact metrizable abelian Haar group, with commuting `alpha_i`.  Equation
(0.1) then becomes (8.7), so Theorem 8.3 excludes mixing zero entropy.

Privacy alone supplies none of the italicized hypotheses.  In particular:

* balanced sections need not be invertible (Example 3.3);
* a full Latin quasigroup need not be medial or associative;
* R-349's extension is not an equivariant operation on the original
  factor;
* and R-133 gives finite perfect-secret tensors with no rolewise Latin
  quotient.

The compact-affine conclusion is therefore a sharp special-sector theorem.

---

## 9. The exact one-generator consequence

The diagonal action in (0.1) does retain one piece of the common-`T`
origin.  It should be stated separately from the abstract joining
consequences.

### Theorem 9.1 (scalar power rigidity)

Assume `T` is weakly mixing and `F` is nontrivial.  Suppose integers
`d_1,...,d_s,b` satisfy

```text
F(T^(d_1)x_1,...,T^(d_s)x_s)=S^b F(x_1,...,x_s)       (9.1)
```

almost everywhere.  Then

```text
d_1=...=d_s=b.                                         (9.2)
```

#### Proof

Iterating (0.1) gives

```text
S^bF(x)=F(T^b x_1,...,T^b x_s).                        (9.3)
```

Subtract the common diagonal power and put `e_i=d_i-b`.  Then `F` is
invariant under

```text
A=product_i T^(e_i).                                   (9.4)
```

Let `J={i:e_i!=0}`.  A finite product of nonzero powers of a weakly mixing
automorphism is ergodic, so the action of `A` on the `J` coordinates is
ergodic.  Invariance makes `F` measurable with respect to the complementary
coordinates `J^c` (and makes it constant if `J=[s]`).  If `J` is nonempty,
that complement is a proper coalition.  Privacy says `F` is independent of
it; a random variable which is both measurable with respect to and
independent of the same algebra is constant.  This contradicts
nontriviality.  Hence `J` is empty.  QED.

This is the exact autonomous gauge lemma of R-087 in the present notation.
It forbids an **additional proved** unequal-power autotopy.  The hypotheses
(0.1)--(0.2) themselves give only the common diagonal identities (9.3);
they do not generate (9.1) for unequal powers.  In particular, the cyclic
arrays of Section 5 are abstract independent-copy constructions and are
not off-diagonal rows of one marked `T`.

---

## 10. Homoclinic groups: no automatic spatial symmetry

There is no functor from (0.1) to a nontrivial homoclinic group.  If
`R in Aut(X,mu)`, a map on the output can be defined from applying `R` in
one input only when that input transformation preserves the fibers of `F`:

```text
F(x)=F(x') implies
F(x_1,...,Rx_i,...,x_s)=F(x'_1,...,Rx'_i,...,x'_s).    (10.1)
```

Neither privacy nor homoclinicity of `R` gives (10.1).  Conjugating
measure-space isomorphisms supplied by Latin sections also produces a
map depending on all the frozen section parameters, not one fixed spatial
automorphism of `Z`.

There is also an exact obstruction to the most tempting randomizer
construction.

### Lemma 10.1 (no stationary selector in a contracting homoclinic group)

Let `G=Aut(X,mu)` carry the strong operator topology through its Koopman
representation, and define

```text
H^+(T)={R:T^n R T^(-n)->Id strongly as n->infinity}.   (10.2)
```

If a measurable map `x|->R_x in H^+(T)` satisfies

```text
R_(Tx)=T R_x T^(-1)                                    (10.3)
```

almost everywhere, then `R_x=Id` almost everywhere.

#### Proof

Iterating (10.3) gives

```text
R_(T^n x)=T^n R_x T^(-n)->Id                           (10.4)
```

for almost every `x`.  On the other hand, invariance of `mu` says that
`R_(T^n x)` has the same probability law as `R_x` for every `n`.  For each
bounded continuous function `phi` on the Polish group `G`, dominated
convergence in (10.4) gives

```text
integral phi(R_x)dmu=phi(Id).                           (10.5)
```

Hence the law of `R_x` is `delta_Id`.  QED.

For example, a proposed secret of the form `F(x,y)=R_x y` with output
dynamics `T` would require (10.3).  If the randomizers are chosen from the
contracting homoclinic group, the lemma makes the construction trivial.
Thus even an ergodic homoclinic group does not automatically provide an
equivariant stationary one-time pad; it provides an action, not an
invariant probability selector on the contracting group.

The horocycle stress makes the gap exact.  For the time-one horocycle map
`H` on a compact hyperbolic surface:

```text
H is mixing,
h(H)=0,
the centered spectrum is pure countable Lebesgue,
the strong homoclinic group is {Id}.                    (10.6)
```

The first three statements give every entropy/spectral consequence proved
above which does not mention the secret itself, while the last statement
rules out the proposed spatialization.  The map is mixing of all orders,
so (10.6) is a stress for an inference, not a secret countermodel.

Similarly, mixing zero-entropy rank-one maps may have trivial weakly
homoclinic group.  Gordin--Ryzhikov theorems assume ergodicity of a
homoclinic group in order to deduce higher mixing; ordinary mixing does not
produce that ergodicity.  R-212 and R-216 contain the exact orientation and
named-theorem audits.

---

## 11. Countermodel search and the exact open status

The search separated four different assertions which are easily conflated.

### 11.1 Actual examples found

1. **Ergodic, zero entropy, diffuse, Latin:** circle rotation and addition,
   Example 3.2.
2. **Ergodic, zero entropy, diffuse, non-Latin:** the `d`-to-one circle map,
   Example 3.3.
3. **Ergodic, zero entropy, finite output:** the cyclic extension,
   Example 3.4.
4. **Mixing, positive entropy, full Latin:** a Haar Bernoulli group shift
   with coordinatewise addition.  This shows that mixing, equivariance,
   positivity, multiplicativity, and pure-top norm retention are mutually
   compatible; only zero entropy rules out this algebraic candidate.
5. **Mixing, zero entropy, strongest spectral/homoclinic stress:** the
   horocycle time-one map, (10.6).  It is not a secret example.
6. **Higher-rank near-miss:** the Ledrappier three-dot compact
   `Z^2`-action is mixing with zero action entropy, and group addition gives
   an exact equivariant perfect secret.  This is not a zero-KS-entropy
   automorphism: every nonzero directional `Z`-subaction is mixing on a
   compact abelian group and therefore has positive ordinary entropy by
   Rokhlin's theorem.

### 11.2 What the literature search did not find

No published example was found of a weakly mixing or mixing zero-entropy
system carrying the full perfect-secret factor (0.1)--(0.2), whether Latin
or non-Latin.  This absence is consistent with the explicit open questions
in:

* E. Janvresse and T. de la Rue, *A Class of Pairwise-Independent
  Joinings*, arXiv:0704.3358;
* V. V. Ryzhikov, *Unsolved problems on joinings, multiple mixing,
  spectrum, and rank*, arXiv:2405.03641, Questions 9--10;
* V. V. Ryzhikov, *Markov intertwining operators, joinings, and asymptotic
  properties of dynamical systems*, arXiv:2103.07435.

The first and third sources record the more general problem of a nontrivial
pairwise-independent self-joining for a weakly mixing zero-entropy system.
Ryzhikov's 2024 Question 9 records the same `S_n`/PID frontier, while his
Question 10 is precisely the binary independent-factor question.  Theorem
5.2 proves, independently, that an example at any arity would settle the
pairwise-independent self-joining problem positively for the constructed
finite power `Q`.

The same paper has since appeared in English as *Multiple Mixing, Local
Rank, and Joinings of Automorphisms of a Probability Space*, Theory of
Probability and Its Applications 70(4), 614--622, online February 19,
2026, DOI `10.1137/S0040585X97T992653`; it remains an unsolved-problems
article, not a resolution of Question 10.

One must therefore distinguish:

```text
ergodic zero entropy:             counterexamples exist;
mixing zero entropy + atomic Z:   impossible;
mixing zero entropy + special
  spectral/finite-width/medial
  hypotheses:                     impossible;
unrestricted mixing zero entropy
  with diffuse measurable Z:      unresolved here and no model found.   (11.1)
```

It would be incorrect to write “impossible without extra hypotheses.”  It
would also be incorrect to claim an example.  The honest conclusion is
that the general mixing case remains on a recognized open joining
frontier.

---

## 12. Relation to a hard top-only response and the remaining theorem

At a hard response, equality in a Markov/Kadison contraction can produce a
deterministic joint decoder whose centered pullback lies in the pure top
Hoeffding sector.  If the preceding construction has separately proved a
standard factor `(Z,nu,S)` and the full independence (0.2), then every
theorem in this note applies.

The following promotions are **not** contained in the abstract secret:

1. that the decoder is a function on one finite/countable invariant factor;
2. that its balanced sections are invertible;
3. that all divisions can be chosen jointly measurably and equivariantly;
4. that the operation satisfies the iid medial matrix identity;
5. that it has a same-process finite symbolic width;
6. that a static or cyclicized joining is an ordinary limit of scalar powers
   of the original marked `T`;
7. or that a homoclinic transformation preserves its fibers.

R-133 and R-349 show that even static Latin extraction stops before items
2--4; R-375 shows that graph rerooting cycles lose their same-index inverse
when passed to product kernels; R-087 says what follows only after an
additional unequal-power identity is actually present.

The strongest unrestricted package is Theorems 5.1--5.2.  The exact
remaining step
is one of the following genuinely new assertions:

```text
(A) no mixing zero-entropy T admits a nonzero invariant unital
    multiplicative algebra C1 plus K with K subset L2_0(T)^(tensor s);

or

(B) the hard one-T origin forces that algebra into a full-Latin iid-medial,
    finite-width same-process, or convolution-singular sector already
    excluded above.                                    (12.1)
```

Statement (A) is a deterministic top-factor/PID theorem.  Statement (B) is
an origin-sensitive algebraization theorem.  Entropy zero, sequence
entropy, spectral convolution, static dilation, and homoclinic theory do
not supply either assertion.

---

## 13. Dependency and citation ledger

The proof uses earlier registry entries only with the following scopes.

1. **R-087:** scalar power rigidity, restated and proved as Theorem 9.1.
2. **R-105:** the compact Haar/Pinsker exclusion is consistent with the
   compact-affine audit; no rolewise character or common coding is inferred
   here.
3. **R-128:** invoked only after separately assuming full Latin divisions
   and the iid medial matrix identity.
4. **R-133:** finite private secrets need not have a Latin quotient; a tail
   decoder on a singular carrier does not descend to product measure.
5. **R-216:** the horocycle AC-spectrum/homoclinic stress.
6. **R-349:** exact static countable-output Latin dilation, with no claimed
   diffuse, projective, equivariant, or one-`T` upgrade.
7. **R-375:** same-index graph cycles do not survive independent kernel
   resampling as inverse spatial maps.

External named results are used with these exact hypotheses.

* B. Host, *Mixing of all orders and pairwise independent joinings of
  systems with singular spectrum*, Israel J. Math. 76 (1991), 289--298:
  weakly mixing systems, singular centered maximal types, and a
  pairwise-independent joining.
* V. A. Rokhlin, *On the Entropy of an Automorphism of a Compact
  Commutative Group*, Theory Probab. Appl. 6 (1961), 322--323: a continuous
  ergodic automorphism of a nontrivial compact abelian group with Haar
  measure has positive entropy.
* Janvresse--de la Rue, cited above: finite alphabet, a same-process
  pairwise-independent self-joining, and a fixed finite-window decoder.
* V. V. Ryzhikov, *Unsolved problems on joinings, multiple mixing,
  spectrum, and rank*, arXiv:2405.03641, Question 10 and Theorem 2.3:
  respectively the open binary independent-factor problem and the special
  Bernoulli conclusion for the balanced equality-orbit generator.
* Ledrappier's three-dot action is used only as a higher-rank boundary
  example; it is not presented as a zero-entropy `Z`-automorphism.
* Howe--Moore, Ruelle, Ratner, Marcus, and the classical horocycle spectral
  theorem enter only through the already audited joint stress R-216.

No associativity, Latin invertibility, compact-group structure, spectral
singularity, PID property, or off-diagonal scalar-power origin is assumed
unless it is displayed explicitly in the relevant theorem.
