# R-292 — Threshold-minimal response circuits and the typed-Latin bridge

## 0. Verdict

Let `r=s+1>=3` be a least failed order, let `A` be the fixed-witness,
fixed-threshold minimal factor of R-202, and let `lambda` be the corresponding
proper-product off-diagonal cluster.  For role `i`, let `B_i` be the minimal
response factor of R-207/R-243.

There is one additional exact consequence of the genuine shared-anchor
hierarchy.  It is stronger than

```text
join_i B_i=A.
```

Namely,

```text
B_i subset join_(j!=i) B_j                    for every i.       (0.1)
```

Indeed, after compressing every remote role to its response factor, an
infinite conditionally iid bouquet determines the anchor response factor.
Every finite bouquet has an honest realization by separated powers of the
one source point.  Its role-`j` entries are measurable in `B_j`; taking the
`L2` limit proves (0.1).  Consequently

```text
join_(j!=i) B_j=A                              for every i.       (0.2)
```

Thus the role factors form a deterministic circuit in the factor lattice of
the one base system.

This does **not** identify the factors.  Put

```text
kappa=(pi_0,...,pi_s)_*mu,       eta=(pi_0,...,pi_s)_*lambda,
```

where `pi_i` realizes `B_i`.  Equation (0.1) gives internal same-point
divisions

```text
pi_i(x)=F_i((pi_j(x))_(j!=i))              mu-a.s.             (0.3)
```

for the internal law `kappa`.  It gives no one-sample division under the
external cluster law `eta`.  The R-272 multiplicative-domain conclusion is
for the source-to-BSC-output channel, not for the role-response channel of
`eta`; there is no proved commuting square identifying those two channels.

An exact four-atom diagram makes the distinction sharp.  On
`X=F_2^2`, set

```text
pi_0(u,v)=u,       pi_1(u,v)=v,       pi_2(u,v)=u+v.
```

The internal law is the hard XOR circuit.  For `0<|rho|<1`, let the external
three-role law have density

```text
1+rho (-1)^(pi_0(x_0)+pi_1(x_1)+pi_2(x_2))
```

relative to `mu^3`.  Its response factors are exactly the three typed
factors above, every two of them join to the full four-atom algebra, and the
full algebra is threshold-minimal for the displayed witnesses.  Nevertheless
every role-response multiplicative domain is scalar.  If the source is made
time-constant, its entire state is recovered from every nondegenerate BSC
path by the strong law.  Hence exact all-noise source recovery plus the
factor circuit does not make `eta` full-division.

At `|rho|=1` the external typed law is hard Latin.  There is an explicit
`3 by 3` static sum-grid whose rows and columns all have that law, whose
upper-left `2 by 2` cells are iid, and whose every cell obeys the internal
XOR circuit.  Thus even the terminal R-099 grid consequences do not align
typed factors.  What this finite diagram lacks is the prelimit fixed-source
identity

```text
Z_ij=T^(p_i(m)+p_j(l))x,                                  (0.4)
```

and, at higher depth, the ordered realization of all conditional replicas
by powers of that same `x`.  The abstract Markov gluing of `kappa` and
`eta` satisfies every mixed limiting law proved below, but it does not
supply the power maps in (0.4).

Contracting an external soft XOR row with the internal XOR division gives a
nonproduct pair `(pi_0(x_0),F_0(pi_1(x_1),pi_2(x_2)))`.  Physically the
second entry is a function of two different escaping powers, not one fixed
observable at one power.  This is the original threefold correlation in
new notation, not a twofold-mixing contradiction.  General contractions
have the same moving-coalition defect.

Finally, finite cyclic labels, cyclic coordinate roots, products of powers,
and finite permutation products do not repair the typing while preserving
hard determinism and one fixed observable.  A visible finite label is a
nonmixing finite factor.  A coordinate root has no visible phase selector;
phase monomials acquire uncancelled factors.  On the superlacunary rows of
R-277 every fixed root/product construction has an affine exponent table
and cannot align two distinct late shapes.  A stage-dependent construction
moves the observable.

The strongest new lemma is therefore the factor-circuit theorem (0.1).
The remaining bridge is an origin-sensitive theorem turning the full
ordered fixed-source hierarchy, not merely its internal factor circuit or
its abstract Markov gluing, into a one-sample external division or a fixed
lower-order power row.

---

## 1. Least-order and threshold-minimal setup

Normalize one bad row by a common translation:

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                       (1.1)
```

After Pinsker localization and passage to a subsequence, let

```text
lambda_m=(T^(p_0(m)),...,T^(p_s(m)))_*mu ->lambda.           (1.2)
```

The system `(X,A,mu,T)` is mixing and zero entropy, every proper marginal
of `lambda` is product, and fixed bounded centered witnesses satisfy

```text
rho=int product_(i=0)^s h_i(x_i)d lambda,
|rho|>=delta>0.                                             (1.3)
```

The factor `A` is inclusion-minimal among invariant factors retaining the
same fixed threshold for the original witnesses of R-202.

For each role `i`, define

```text
Q_iF(x_i)=E_lambda(F(x_(-i))|x_i),
B_i=sigma(Q_iF:F in L^infinity(mu^s)).                      (1.4)
```

Let `pi_i:X->Z_i` realize `B_i`, with marginal `beta_i`.  R-243 gives a
kernel

```text
K_i(z_i,dz_(-i))
```

for the compressed external law

```text
eta=(pi_0,...,pi_s)_*lambda,                               (1.5)
```

and the map `z_i |->K_i(z_i,.)` generates the complete algebra of `Z_i`.
Equivalently, `Z_i` is the minimal sufficient statistic for its conditional
law of the other typed roles.

All factors and intersections below are completed modulo null sets.

## 2. Exact projection identities: joins and meets

The basic conditional-expectation identity is the following.

### Lemma 2.1 (one-role sufficient projection)

For bounded `f_i=f_i(x_i)` and bounded `F=F(x_(-i))`,

```text
int f_i F d lambda
 =int E_mu(f_i|B_i) F d lambda.                            (2.1)
```

More generally, if `C_i` is a factor with `B_i subset C_i`, then

```text
int E(f_i|C_i) F d lambda
 =int E(f_i|B_i) F d lambda.                              (2.2)
```

#### Proof

By definition, `Q_iF` is `B_i`-measurable.  Hence

```text
int f_iF d lambda
 =int f_i Q_iF dmu
 =int E(f_i|B_i)Q_iF dmu.
```

This is (2.1).  Apply (2.1) to `E(f_i|C_i)` and use the tower identity

```text
E(E(f_i|C_i)|B_i)=E(f_i|B_i)
```

to obtain (2.2).  QED.

### Proposition 2.2 (simultaneous typed projection)

If `B_i subset C_i subset A` for every role, then

```text
int product_i h_i d lambda
 =int product_i E(h_i|B_i)d lambda
 =int product_i E(h_i|C_i)d lambda.                        (2.3)
```

#### Proof

Replace the role functions one at a time using (2.1) for the first equality.
For the second equality, start from the right side and replace
`E(h_i|C_i)` by `E(h_i|B_i)` using (2.2).  At every step the product of the
other bounded role functions is an admissible remote test.  QED.

In particular, for

```text
B=join_i B_i,                                             (2.4)
```

the common homogeneous projection to `B` retains exactly the same fixed
defect.  Returning to the original witnesses `f_i` of R-202 and using
`E(f_i|B)=E(h_i|B)` gives

```text
Phi(B)=Phi(A).                                           (2.5)
```

Threshold minimality therefore proves the R-207 identity

```text
join_i B_i=A.                                           (2.6)
```

The same calculation describes exactly which joins are harmless.  If
`C` contains every `B_i`, or if `C=join_i C_i` with `C_i` containing
`B_i`, then `Phi(C)=Phi(A)`.

For a decreasing chain `C_n` of homogeneous factors, with
`C_infinity=intersection_n C_n`, R-202 gives the exact meet estimate

```text
|Phi(C_n)-Phi(C_infinity)|
 <=sum_i product_(j!=i)||f_j||_infinity
       ||E(f_i|C_n)-E(f_i|C_infinity)||_1 ->0.             (2.7)
```

Thus a chain whose members retain one fixed positive threshold retains it
at its meet.  If every `C_n` contains all `B_i`, their meet does too and
(2.3) gives equality, not only convergence.

No analogous statement holds for an arbitrary meet of the typed factors.
Section 6 has

```text
B_i join B_j=A       (i!=j),
intersection_i B_i=constants,                            (2.8)
```

while the fixed defect drops from `rho` to zero at the meet.  Hence a
distributive-lattice step cannot be inserted into (2.6).

## 3. A new fixed-source factor-circuit theorem

The join identity (2.6) uses only one cluster law.  Ordered shared-anchor
replicas give a stronger conclusion.

For fixed `i`, rebase the physical row at role `i`:

```text
d_(ij)(m)=p_j(m)-p_i(m),       j!=i.                       (3.1)
```

Then

```text
Law_mu(x,(T^(d_(ij)(m))x)_(j!=i))
```

converges to the role-`i` orientation of `lambda`.  After applying the
remote factor maps, its conditional kernel is `K_i(pi_i(x),.)`.

### Lemma 3.1 (ordered typed replica identity)

For every `N`, bounded `a=a(x)`, and bounded product tests

```text
F_t(z_(-i))=product_(j!=i) f_(t,j)(z_j),
```

every declared ordered limit of distinct stages has value

```text
lim_(m_1)...lim_(m_N)
 int a(x) product_(t=1)^N product_(j!=i)
       f_(t,j)(pi_j(T^(d_(ij)(m_t))x))dmu(x)

 =int a(x) product_(t=1)^N K_iF_t(pi_i(x))dmu(x).          (3.2)
```

The rightmost limit is taken first; every ordering gives the same answer.

#### Proof

With all earlier stages fixed, their product with `a` is one fixed bounded
anchor test.  Apply the rebased graph-joining convergence to the last stage.
Its remote product is replaced by the conditional response `K_iF_N(pi_i(x))`.
This is again a fixed bounded anchor multiplier.  Iterate.  The scalar
responses commute, so changing the declared order changes no final value.
QED.

Finite sums of product tests and bounded monotone-class approximation give
the same assertion for every fixed finite-algebra replica decoder.  A finite
diagonal choice of the stages realizes any prescribed finite list of these
moments, and the stages may simultaneously be chosen so that all remote
physical times are separated by an arbitrarily prescribed gap.

### Theorem 3.2 (response-factor circuit)

For every role `i`,

```text
B_i subset C_i:=join_(j!=i)B_j.                           (3.3)
```

Consequently

```text
C_i=A                                                   (3.4)
```

for every `i`.

#### Proof

Under

```text
beta_i(dz_i) product_(t>=1)K_i(z_i,dz_(-i)^t),             (3.5)
```

the empirical law of the replicas determines `K_i(z_i,.)`.  Since the
law-valued map generates `Z_i`, the infinite replica sequence determines
`z_i`.  Therefore, for every bounded `g in L^infinity(beta_i)` and every
`epsilon>0`, there are `N` and a bounded finite-algebra function
`D(z_(-i)^1,...,z_(-i)^N)` such that

```text
||g(z_i)-D||_(L2(3.5))<epsilon.                          (3.6)
```

Approximate `D` by a finite sum of product tests and apply Lemma 3.1 to the
finite expansion of the squared error.  Choose a physical diagonal of
stages.  This gives a function

```text
D^phys(x)=D((pi_j(T^(d_(ij)(m_t))x))_(j!=i))_(t<=N)       (3.7)
```

with

```text
||g(pi_i(x))-D^phys(x)||_2<2epsilon.                     (3.8)
```

Every entry of (3.7) is `B_j`-measurable because `B_j` is invariant under
`T`; hence `D^phys` is `C_i`-measurable.  Taking `epsilon` through a null
sequence and using closedness of `L2(C_i)` gives

```text
g o pi_i in L2(C_i).
```

Bounded functions generate `B_i`, proving (3.3).  Combining (3.3) with
(2.6) gives

```text
A=join_jB_j=join_(j!=i)B_j=C_i,
```

which is (3.4).  QED.

This theorem uses the complete response factor, not just one witness
response.  Equivalently, one may first use the R-243 reconstruction identity
to replace every remote test by its `B_j` conditional expectation and then
apply the outside-bouquet average of R-272.  The unquantified empirical
argument above is sufficient and makes the factor inclusion explicit.

## 4. The internal and external laws

Define the internal same-point law and external compressed cluster law by

```text
kappa=(pi_0,...,pi_s)_*mu,
eta=(pi_0,...,pi_s)_*lambda.                            (4.1)
```

Theorem 3.2 supplies measurable maps `F_i` such that

```text
z_i=F_i(z_(-i))                         kappa-a.s.     (4.2)
```

This is a full deterministic circuit on the **support of `kappa`**.  It
does not assert that `kappa_(-i)` is the independent product of the
`beta_j`, that `F_i` is defined product-a.e., or that its coordinate
sections preserve the marginal measures.  Therefore (4.2) alone is not a
measured Latin operation to which R-128 applies.

By contrast, every proper role marginal of `eta` is

```text
eta_I=product_(i in I)beta_i.                           (4.3)
```

The response-minimality statement for `eta` is

```text
sigma(z_i |->K_i(z_i,.))=sigma(z_i).                   (4.4)
```

It is statistical identifiability of a conditional law, not the assertion

```text
z_i is measurable from one z_(-i) sampled from K_i(z_i,.). (4.5)
```

### Proposition 4.1 (the exact mixed hierarchy)

Let `N_i` be arbitrary fixed nonnegative integers.  Retain the internal
tuple `(pi_0(x),...,pi_s(x))` as a fixed anchor test and use mutually
distinct ordered graph stages for the stars based at the different roles.
Every ordered limit is

```text
kappa(dz_0...dz_s)
 product_(i=0)^s product_(a=1)^(N_i)
       K_i(z_i,dy^(i,a)).                               (4.6)
```

#### Proof

Apply Lemma 3.1 successively, allowing the anchor multiplier to be any
bounded function of the complete internal tuple.  For a star based at role
`i`, the response depends on the source only through `pi_i(x)`.  Distinct
late stages can be chosen so that their finitely many rebased times avoid
all previously selected times.  The final product-test integral is exactly
the integral under (4.6).  QED.

Formula (4.6) is the strongest direct mixed identity obtained here.  It is
an abstract Markov gluing once `kappa`, the common marginals, and the kernels
`K_i` have been specified.  In particular it does not say that the internal
division `F_i` equals a one-replica decoder for `K_i`.

The infinite-replica decoder is a limit

```text
D_(i,N)(y^1,...,y^N) -> z_i
```

in `L2` under (4.6).  Equation (4.2) is a different equality,

```text
F_i(z_(-i))=z_i
```

under `kappa`.  Their input laws, their numbers of samples, and generally
their formulas differ.

## 5. Why R-272 recovery does not give external division

R-272 observes a finite generator of the **source process** through an
independent full-rank memoryless channel.  If `N_alpha` denotes that
source-to-output channel, its conclusion for a response `q` is

```text
q(X)=h_alpha(Y)                            a.s.        (5.1)
```

for every nondegenerate BSC parameter `alpha`.  Thus `q` lies in the
deterministic common factor of the source and the BSC output.

The cluster response operator is instead

```text
Q_i:L2(product_(j!=i)beta_j)->L2(beta_i),              (5.2)
```

with kernel `K_i`.  No identity proved in R-202, R-243, or R-272 says

```text
MD(N_alpha)=MD(Q_i),
```

or even maps a one-sample `K_i` observation to a BSC output.  The physical
bouquet is precisely what turns many remote graph stages into the BSC
decoder.  Collapsing it to one remote coalition would be a new theorem.

Section 6 gives exact formulas: the source/BSC channel recovers the entire
state, while `Q_i` has scalar multiplicative domain.

## 6. A sharp typed circuit diagram

Let

```text
X=F_2^2,      mu=uniform,
x=(u,v),
a(x)=(-1)^u,       b(x)=(-1)^v,       c(x)=a(x)b(x).  (6.1)
```

Put

```text
B_0=sigma(a),       B_1=sigma(b),       B_2=sigma(c). (6.2)
```

Then

```text
B_i intersection B_j=constants,
B_i join B_j=A                         (i!=j),         (6.3)
```

and the internal law is uniform on

```text
a b c=1.                                             (6.4)
```

Thus it is a perfect pairwise-independent XOR circuit and has all the
internal divisions (4.2).

For `-1<=rho<=1`, define a law on three full role states by

```text
d eta_rho/d(mu^3)(x_0,x_1,x_2)
 =1+rho a(x_0)b(x_1)c(x_2).                           (6.5)
```

Every proper role marginal is product.  For `rho!=0`, the three minimal
response factors are exactly (6.2).  For example,

```text
E_eta_rho[b(X_1)c(X_2)|X_0]=rho a(X_0),               (6.6)
```

and the conditional density of `(X_1,X_2)` given `X_0` depends on `X_0`
only through `a(X_0)`, with the two values distinguished.  The other roles
are identical after relabeling.

If `0<|rho|<1`, (6.5) has full support.  Hence a function of `X_i` which is
also a function of `X_(-i)` under `eta_rho` must be constant.  Equivalently,

```text
MD(Q_i)=C1.                                           (6.7)
```

On the selected centered sign, the exact singular-value formula is

```text
Q_0(b tensor c)=rho a,
Q_0^*a=rho(b tensor c),
Q_0Q_0^*a=rho^2 a.                                   (6.8)
```

Thus response minimality and infinite-replica recovery coexist with a
strict one-sample contraction.

Indeed, conditional on `a(X_0)`, the replica parities

```text
Z_t=b(X_1^t)c(X_2^t)
```

are iid signs of mean `rho a(X_0)`.  Therefore

```text
sign(rho sum_(t=1)^N Z_t) ->a(X_0)                    (6.9)
```

in probability and in `L2`, with ties defined arbitrarily.  The internal
one-sample division is `F_0(b,c)=bc`; under `eta_rho` it has error
`(1-|rho|)/2`, whereas the empirical decoder (6.9) becomes exact only as
`N->infinity`.

### 6.1 Exact threshold minimality

Use the fixed witnesses

```text
h_0=a,       h_1=b,       h_2=c.                       (6.10)
```

For a factor `C` of the four-atom algebra put `g_i=E(h_i|C)`.  Since every
`g_i` is centered, (6.5) gives

```text
Phi(C)=int product_i g_i d eta_rho
 =rho product_i <g_i,h_i>
 =rho product_i ||E(h_i|C)||_2^2.                    (6.11)
```

The fifteen set partitions of four atoms give the following complete table:

```text
partition type          product_i ||E(h_i|C)||_2^2
1+1+1+1                 1
2+1+1                   1/4
3+1                     1/27
2+2                     0
4                       0.                           (6.12)
```

For completeness, in a `2+1+1` partition the merged pair agrees on one of
the three nontrivial characters and disagrees on the other two; their
squared projection norms are `1,1/2,1/2`.  In a `3+1` partition all three
norms are `1/3`.  A `2+2` partition is the coset partition of one nonzero
character, so the other two projections vanish.  This proves (6.12).

Consequently, for

```text
delta=|rho|/2,                                        (6.13)
```

the full algebra `A` is the unique factor with `|Phi(C)|>=delta`.  It is
therefore threshold-minimal, while its response factors remain the three
proper typed factors (6.2).

### 6.2 Exact all-noise recovery does not change (6.7)

Let the source dynamics on this four-point space be the identity and code
the two source signs as constant two-sided processes.  Observe them at every
time through independent BSC noises of mean `alpha!=0`:

```text
Y_n^a=a(X)E_n^a,       Y_n^b=b(X)E_n^b.               (6.14)
```

The strong law gives

```text
N^(-1)sum_(n=1)^N Y_n^a ->alpha a(X),
N^(-1)sum_(n=1)^N Y_n^b ->alpha b(X).                 (6.15)
```

Thus the complete source algebra, and hence every `B_i`, is recovered from
every nondegenerate BSC path.  Positive-retention erasure recovery is even
more immediate.  The source has entropy zero.

This time-constant model is not mixing and is not claimed to be an
off-diagonal counterexample.  It proves the precise logical point: the
all-noise recovery conclusion of R-272, the threshold-minimal join, the
factor circuit, and scalar external multiplicative domains are mutually
consistent.  A proof must still use the fixed-source power origin.

There is also a genuinely mixing zero-entropy stress for the **internal
factor-circuit inference**.  Let `R` be a nontrivial mixing zero-entropy
Gaussian automorphism and take the product of `s` independent copies.  In
the Gaussian first chaos, choose vectors

```text
v_0=e_1,...,v_(s-1)=e_s,       v_s=e_1+...+e_s.       (6.15a)
```

Let `B_i` be the invariant Gaussian factor generated by the subspace
`H_R tensor span(v_i)`.  Any `s` of the `s+1` vectors span `R^s`; hence

```text
join_(j!=i)B_j=A                         for every i,  (6.15b)
```

while no individual `B_i` is `A`.  The internal divisions are the obvious
linear Gaussian relations.  The product automorphism remains mixing and
has entropy zero.  By the zero-entropy noisy-observation theorem, any fixed
finite generator of `A` is recovered from every nondegenerate BSC output.
Thus (0.2), mixing, zero entropy, and all-noise recovery do not align the
factors even dynamically.  This Gaussian model supplies no external
proper-product nonproduct law `eta`; that missing law, with its one-orbit
origin, is exactly the information not encoded by the factor lattice.

### 6.3 A static typed sum grid at the hard endpoint

Set `rho=1`.  Write a cell as `(u_ij,v_ij) in F_2^2` and put
`w_ij=u_ij+v_ij`.  On the nine cells take the uniform law on the linear
subspace defined by

```text
u_(i0)+v_(i1)+u_(i2)+v_(i2)=0       (i=0,1,2),
u_(0j)+v_(1j)+u_(2j)+v_(2j)=0       (j=0,1,2).        (6.16)
```

The first three equations say that every row has the external typed XOR
law; the last three say the same for every column.  The six equations are
linearly independent, so the global code has dimension `18-6=12`.

An elementary elimination gives:

```text
* the projection to the eight bits in cells (i,j), i,j<2, has rank 8;
* the projection to any complete row or column has dimension 5 and is
  exactly the single-parity hyperplane in (6.16).             (6.17)
```

For the first assertion, no nonzero linear combination of the six checks is
supported in the upper-left `2 by 2` cells: eliminate successively the
outside variables `v_02,u_12,v_20,u_21`.  For a row, the only check
combination supported in that row is its displayed row check; columns are
the transpose.  Uniform projection of a linear code is uniform on its image,
which proves (6.17).

Hence the upper-left four **full states** are iid with law `mu`, every row
and column has law `eta_1`, and every cell internally obeys `w=u+v`.
This satisfies the terminal row/column/iid-corner consequences of the R-099
sum grid while retaining three different factor maps.  R-128 is not
applicable: a complete output state is not a function of the two complete
input states; only the role-specific bit is.  Moreover (6.16) is not of the
prelimit form (0.4).

## 7. Mixed contractions do not lower the power order

In the soft diagram, contract the external law with the internal role-0
division.  Put

```text
W=b(X_1)c(X_2).                                       (7.1)
```

Then `a(X_0)` and `W` are fair signs and

```text
E[a(X_0)W]=rho.                                      (7.2)
```

Thus the abstract two-variable pushforward is nonproduct.  At a physical
off-diagonal stage, however, it is

```text
W_m=b(T^(p_1(m))x)c(T^(p_2(m))x).                     (7.3)
```

The second coordinate in (7.3) is a moving two-time coalition observable.
There is no fixed `w in L2(mu)` and no integer `n(m)` for which (7.3) equals
`w o T^(n(m))` in the required argument.  Applying twofold mixing to the
pair `(a,W_m)` would therefore be circular: (7.2) is exactly the original
threefold correlation.

The same calculation is useful in density form.  Glue the soft external
parity `1+rho x_0x_1x_2` to an independent hard internal parity
`1+x_2uv` over the common sign `x_2` and integrate out that sign.  The
remaining density is

```text
1+rho x_0x_1uv.                                      (7.4)
```

The dependence has moved to four variables; every proper marginal is still
product.  Generic circuit contraction therefore raises arity rather than
producing a fixed lower-order defect.

If a proper marginal of the internal law `kappa` is nonproduct, choose a
bounded product test detecting it and replace each internal factor test by
its physical bouquet decoder from Theorem 3.2.  This realizes the internal
correlation using a growing finite union of separated stars.  The number of
physical sites depends on the approximation accuracy and is not bounded by
the failed order.  Lower-order mixing cannot be applied to that growing
family.  If every proper marginal of `kappa` is product, (4.2) is a perfect
typed Latin circuit, but (7.3) remains a coalition observable.  The static
grid (6.16) shows that row/column terminal identities alone do not remove
this defect.

## 8. Cyclic roots, products, and the superlacunary audit

A finite visible role label cannot be used in a mixing extension.  If

```text
S(y,k)=(S_k y,k+1 mod q),                              (8.1)
```

then `exp(2 pi i k/q)` is a nonconstant eigenfunction with eigenvalue
`exp(2 pi i/q)`.  Hence (8.1) is not mixing, regardless of the skew maps
`S_k`.

The mixing cyclic coordinate root on `X^q` avoids that finite factor, but
then no observable phase label selects `B_i` at the role-`i` time.  For the
natural phase monomial

```text
G(y)=product_j g_j(y_(a_j))^(e_j),                    (8.2)
```

the translate at time `q p_i(m)-a_i` puts the desired factor
`g_i(T^(p_i(m))y_0)^(e_i)` in source coordinate zero.  Every `j!=i` also
contributes a factor in source coordinate `a_j-a_i` at a time near
`p_i(m)`.  Across the different roles these unwanted factors use different
typed functions and different escaping times; they do not cancel.  An
additive polarization can isolate a scalar coefficient, but it destroys
unit modulus and hard determinism.

More generally, every finite product of powers or finite weighted-coordinate
permutation has, after fixing its finitely many residues, an exponent table

```text
P_(a,i)=b_a+d_(a,i)+c_a n_i                         (8.3)
```

with fixed nonzero `c_a` and fixed role shifts `d_(a,i)`.  This is the
homomorphism law for powers of one fixed auxiliary transformation.

Choose the R-277 superlacunary row

```text
p_0(m)=0,
p_i(m)=A_(sm+i),
A_(n+1)>A_n^2+n sum_(j<=n)A_j.                        (8.4)
```

For reference role `1`, put `w_i(m)=p_i(m)-p_1(m)`.  For any fixed nonzero
`c_1,c_2` and fixed shifts `delta_(a,i)`, two distinct late replica rows
would have to satisfy

```text
c_2[w_i(m_1)-delta_(1,i)]
 =c_1[w_i(m_2)-delta_(2,i)]                           (8.5)
```

for every `i`.  The equation for `i=2` is impossible because
`w_2(m+1)/w_2(m)->infinity`.  Thus no fixed finite product/root recoding
aligns even two distinct late shapes.  A product over role permutations
would require (8.5) between the original and permuted exponent tables and
fails for the same reason.

Allowing the product coordinate, root, slopes, or pre-shifts to depend on
`m` moves the auxiliary system or the role observable.  Packaging the
stages in escaping orthogonal product coordinates loses every fixed `L2`
observable by Bessel's inequality, exactly as in R-277.  Therefore the
cyclic-root/product construction does not turn (0.1) into one fixed common
Latin factor on arbitrary separated rows.

## 9. Quantifier and circularity audit

1. The factor-circuit theorem uses the original arbitrary signed separated
   rows.  Rebasing at role `i` subtracts one row entry and preserves all
   pairwise differences.
2. Every use of a replica decoder is finite before physical stages are
   selected.  The number of replicas depends on the factor test and the
   accuracy; no uniform finite decoder is asserted.
3. The internal divisions (4.2) hold under `kappa`, while proper role
   products hold under `eta`.  These two measures are never silently
   identified.
4. R-272 recovery is assigned to the source/BSC channel only.  No
   one-sample multiplicative domain is inferred for `Q_i`.
5. The four-atom diagram is an adversarial probability/channel/grid model,
   not a mixing off-diagonal counterexample.  Its exact failure is the
   one-source power representation and ordered physical replica hierarchy.
6. The abstract contraction (7.2) is not submitted to twofold mixing because
   its second variable moves with two powers.
7. The superlacunary sequence refutes a universal arithmetic recoding
   lemma; it is not asserted to be a bad sequence for a fixed system.
8. At the hard finite typed endpoint, R-105 and the finite typed endpoint
   theorem exclude an actual least-order off-diagonal cluster.  The present
   route has not proved that the general soft `eta` reaches that endpoint.

## 10. Registry conclusion

The strongest rigorously proved new statement is

```text
minimal response factors of a genuine least-order cluster
   => B_i subset join_(j!=i)B_j for every i.              (10.1)
```

Together with threshold minimality this makes every all-but-one response
join equal to the whole minimal factor.  It also yields the full mixed
Markov hierarchy (4.6).

The unresolved implication is

```text
factor circuit + ordered fixed-source hierarchy + all-noise recovery
   => one-sample external division or one fixed lower-order power row.   (10.2)
```

The four-atom soft diagram satisfies all static factor, threshold,
conditional-replica, recovery, and terminal-grid conclusions while violating
(10.2).  It lacks exactly the finite-stage common-source power maps.  Fixed
cyclic roots and products cannot supply those maps on arbitrary
superlacunary rows.  Thus the route is not closed by R-128: it reaches a
new internal factor circuit, not a common external full-Latin operation.
