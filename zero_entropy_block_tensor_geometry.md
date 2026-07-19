# R-127: zero-entropy block tests, tensor norms, and the subexponential gap

## 0. Outcome

Let `nu` be a finite-alphabet stationary process of zero entropy and let
`lambda` be an invariant `r`-fold joining whose every proper **process**
marginal is product.  Assume

```text
lambda perpendicular nu^r.                                  (0.1)
```

Finite-block joint-versus-product tests then become asymptotically perfect.
Zero entropy lets every role block be compressed, outside an error tending
to zero, to `exp(o(n))` labels.  These two facts do have one unconditional
rolewise consequence: there are centered block functions `f_(i,n)`, bounded
by one, with

```text
|integral product_i f_(i,n) d lambda| >=exp(-o(n)).           (0.2)
```

This is the strongest conclusion available from support size by a direct
tensor estimate.  It neither approaches one nor supplies fixed
observables.

The gap is real.  On `k_n=o(n)` latent fair bits, the coordinatewise noisy
`r`-parity law has

```text
all proper marginals product,
role and joint entropies o(n),
d_TV(joint,product)->1,
```

while its exact rolewise injective tensor norm is `|rho|<1`, independently
of `k_n`.  If `rho=rho_n->0` and `k_n rho_n^2->infinity`, the central tests
are still asymptotically perfect while the injective norm tends to zero.
Thus subexponential typical supports plus singularity do not even force a
positive limiting rolewise coefficient.

The norm ledger is sharp and explains the phenomenon.  For the density
defect `K_(k,rho)`,

```text
||K||_epsilon=|rho|,
||K||_2=sqrt((1+rho^2)^k-1),
||K||_pi=(1+|rho|)^k-1.                                  (0.3)
```

The centralized likelihood test uses the exponentially large projective
mass of many diagonal Fourier terms.  A separated rolewise product sees
only the injective norm.

There is also a fully stationary zero-entropy stress model.  An odometer
self-joining with a singular nonuniform 3-adic noise measure has all proper
process marginals product, is singular to product, and has exact injective
norm `c<1` for arbitrary measurable local functions.  This model is
deliberately nonmixing (and its soft noise is an invariant component
parameter).  It proves that stationarity, exact overlap consistency, zero
entropy, singularity, and proper-product marginals still do not give the
desired extraction; a theorem using mixing would need genuinely more.

For an actual off-diagonal cluster, (0.2) uses block functions whose width
and identity change with `n`.  Local tensor repetition cannot amplify the
noisy-parity adversary, while centralized amplification consumes complete
bad rows.  Qualitative mixing gives no uniform threshold for the moving
block functions.  The remaining step is therefore an origin-sensitive
stationary overlap theorem, not a consequence of entropy or finite-block
tensor geometry.

## 1. Finite-block singularity

Let `P` be a finite generating partition for the stationary process.  Put

```text
W_n=[-n,n],                 ell_n=|W_n|=2n+1,
P_n=join_(t in W_n) T^(-t)P.                              (1.1)
```

Write `nu_n` for the law of one `P_n`-name, `lambda_n` for the joint law of
the `r` names, and

```text
pi_n=nu_n^r.                                                (1.2)
```

Every proper marginal of `lambda_n` is the corresponding product marginal.
Because the increasing two-sided cylinders generate the process sigma-
algebra, (0.1) gives

```text
delta_n:=d_TV(lambda_n,pi_n)->1.                            (1.3)
```

One way to see (1.3) is to choose a full-space set `E` with
`lambda(E)=1`, `nu^r(E)=0`, approximate `E` in both measures by an
increasing-cylinder event, and use the variational definition of total
variation.  Equivalently, total variation of restrictions to an increasing
generating sequence of sigma-algebras increases to the full total
variation.

Zero entropy says

```text
H_n:=H(nu_n)=o(ell_n).                                     (1.4)
```

The joining entropy is automatically zero as well, since

```text
H(lambda_n)<=r H_n=o(ell_n).                              (1.5)
```

The estimate (1.5) alone does not compare `lambda_n` to `pi_n`; (1.3) is
the singularity input.

## 2. Subexponential compression with the defect retained

Choose numbers `epsilon_n downarrow 0` such that

```text
H_n/(epsilon_n ell_n)->0.                                 (2.1)
```

For example one may take

```text
epsilon_n=sqrt(H_n/ell_n)+ell_n^(-1/2),                   (2.2)
```

with harmless truncation below one.  For a block atom `a` put
`I_n(a)=-log nu_n(a)`.  Markov's inequality applied to the information
random variable gives a set

```text
C_n={a:I_n(a)<=H_n/epsilon_n}                             (2.3)
```

such that

```text
nu_n(C_n)>=1-epsilon_n,
|C_n|<=exp(H_n/epsilon_n)=exp(o(ell_n)).                  (2.4)
```

Map every atom of `C_n` to its own label and the complement to one overflow
label.  Denote this coordinatewise compression by `q_n`, its one-role law
by `p_n`, and the compressed joint and product laws by

```text
barlambda_n=(q_n^r)_*lambda_n,
barpi_n=p_n^r.                                             (2.5)
```

The compressed alphabet size satisfies

```text
M_n<=exp(o(ell_n)).                                       (2.6)
```

Every proper marginal of `barlambda_n` is still product.  Moreover,

```text
d_TV(barlambda_n,barpi_n)>=delta_n-r epsilon_n->1.         (2.7)
```

Indeed, choose a block event `E_n` attaining `delta_n` and intersect it with
`C_n^r`.  Both laws give the complement of `C_n^r` mass at most
`r epsilon_n`.  On `C_n^r` the map `q_n^r` is injective, and no point outside
`C_n^r` maps to a label vector without an overflow symbol.  The image of
`E_n intersect C_n^r` therefore gives (2.7).

## 3. A bounded pure-top coefficient of size `exp(-o(n))`

The following finite lemma records exactly what compressed support size
buys.

### Lemma 3.1 (slice discrepancy)

Let `L` and `P=product_(i=1)^r p_i` be probability laws on
`product_i A_i`, with every proper marginal of `L` equal to that of `P`.
Put

```text
delta=d_TV(L,P),             M_i=|A_i|.                 (3.1)
```

After permuting the roles if desired, there are centered functions
`f_i:A_i->[-1,1]` such that

```text
|E_L product_i f_i|>=delta/product_(i=1)^(r-1) M_i.     (3.2)
```

#### Proof

Let

```text
D(a_1,...,a_r)=L(a_1,...,a_r)-product_i p_i(a_i).       (3.3)
```

Then `sum_a |D(a)|=2delta`.  Some slice
`a_1,...,a_(r-1)` therefore satisfies

```text
sum_(a_r)|D(a_1,...,a_r)|
     >=2delta/product_(i<r)M_i.                         (3.4)
```

For `i<r` set

```text
f_i=1_{a_i}-p_i(a_i),                                   (3.5)
```

and put

```text
h(a_r)=sgn D(a_1,...,a_r),
f_r=(h-E_(p_r)h)/2.                                     (3.6)
```

All functions are centered and bounded by one.  The signed measure `L-P`
annihilates every function depending on a proper set of roles.  On
expanding the centered factors, all terms except the full one vanish, so

```text
E_L product_i f_i
 =integral product_i f_i d(L-P)
 =(1/2)sum_(a_r)|D(a_1,...,a_r)|.                       (3.7)
```

Equations (3.4)--(3.7) prove (3.2).  QED.

Apply the lemma to (2.5), composing the functions with `q_n`.  From
(2.6)--(2.7) one obtains:

### Corollary 3.2 (unconditional zero-entropy block extraction)

There are centered `P_n`-block functions with `|f_(i,n)|<=1` and

```text
|integral product_i f_(i,n) d lambda|
 >=[delta_n-r epsilon_n]M_n^(-(r-1))
 =exp(-o(ell_n)).                                        (3.8)
```

This is an ordinary static statement for each fixed block width.  The
functions and the lower bound both depend on `n`.

### Hilbert-space variant

If the compressed density defect lies in `L^2(P)`, it belongs to

```text
tensor_(i=1)^r L^2_0(p_i)                                (3.9)
```

because all proper marginals agree.  For dimensions `d_i=M_i-1`, its
injective Hilbert tensor norm is at least

```text
||D||_2/sqrt(product_(i<r)d_i)
 >=2delta/sqrt(product_(i<r)d_i),                        (3.10)
```

after optimizing in the last coordinate.  Formula (3.10) follows by
choosing the largest `L^2` slice in orthonormal bases and normalizing the
last-coordinate coefficient vector.  It is sometimes stronger than (3.2),
but its optimizing functions need not have a uniform `L^infinity` bound.

## 4. Abstract noisy-parity blocks refute norm-one extraction

Fix `0<|rho|<1`.  Let `k=k_n` tend to infinity with `k_n=o(n)`.  Give every
role the uniform law on

```text
Omega_n={-1,1}^k.                                        (4.1)
```

Define the joint law by its density relative to the product law:

```text
L_(k,rho)(x_1,...,x_r)
 =product_(j=1)^k [1+rho product_(i=1)^r x_(i,j)].       (4.2)
```

Every factor in (4.2) is nonnegative and has product expectation one.
Summing out any one role kills every nonconstant term, so every proper
marginal is exactly product.

### 4.1 Zero-entropy-scale complexity and perfect central tests

The marginal and joint entropies are

```text
H(one role)=k log 2,
H(joint)=k[(r-1)log 2+h_2((1+rho)/2)],                  (4.3)
```

with the binary entropy written in the matching logarithmic units.  Both
are `o(n)`.  The supports have size `exp(o(n))`; if literal length-`n`
words are desired, inject each `k`-bit vector into a binary word of length
`n` and fill the unused positions deterministically.

Let

```text
Z_j=product_i x_(i,j).                                  (4.4)
```

Under product law the `Z_j` are iid fair signs, while under `L_(k,rho)`
they are iid signs of mean `rho`.  A threshold on `k^(-1)sum_j Z_j`
therefore has both errors `exp(-Omega(k))`.  In particular,

```text
d_TV(L_(k,rho),product)->1.                             (4.5)
```

This test is centralized: reading one `Z_j` already uses all `r` roles.

### 4.2 Exact injective norm

For centered local functions `F_i:Omega_n->C`, Walsh expansion gives

```text
E_L product_i F_i
 =sum_(emptyset!=S subset [k])
      rho^|S| product_i hat F_i(S).                     (4.6)
```

For `r>=2`, generalized Holder and Parseval yield

```text
|E_L product_i F_i|
 <=|rho| product_i
       (sum_S |hat F_i(S)|^r)^(1/r)
 <=|rho| product_i||F_i||_2.                            (4.7)
```

Taking every `F_i` to be the same one-coordinate character attains
equality.  Hence

```text
sup_(E F_i=0, ||F_i||_2<=1)|E_L product_i F_i|=|rho|    (4.8)
```

for every `k`.  In particular, arbitrary bounded rolewise thresholding or
local tensor repetition cannot turn (4.5) into a norm-one separated
coefficient.

### 4.3 The injective norm may even tend to zero

Let, for example,

```text
k_n=floor(n^(1/2)),              rho_n=n^(-1/8).        (4.9)
```

Then

```text
k_n=o(n),              k_n rho_n^2->infinity.          (4.10)
```

The same threshold test, now at level `rho_n/2`, has both errors at most
`exp(-Omega(k_n rho_n^2))`, so total variation still tends to one.  But
(4.8) is exactly `rho_n->0`.  Thus no positive limiting injective
coefficient follows from perfect finite-block tests and subexponential
support geometry.

These triangular block laws are an abstract finite-block audit.  They are
not asserted to be the overlapping block marginals of one stationary
mixing zero-entropy process.  Any proof using that extra compatibility must
identify and use it explicitly.

## 5. Injective, Hilbert, and projective norms

Let `chi_S(x)=product_(j in S)x_j`.  The density defect in (4.2) is the
diagonal tensor

```text
K_(k,rho)
 =sum_(emptyset!=S subset [k]) rho^|S|
       chi_S tensor ... tensor chi_S.                   (5.1)
```

The Walsh characters are orthonormal.  Formula (4.8) says

```text
||K_(k,rho)||_epsilon=|rho|.                            (5.2)
```

Orthogonality gives

```text
||K_(k,rho)||_2^2
 =sum_(S!=empty)|rho|^(2|S|)
 =(1+rho^2)^k-1.                                       (5.3)
```

The displayed expansion gives the projective upper bound

```text
||K_(k,rho)||_pi<=sum_(S!=empty)|rho|^|S|
                 =(1+|rho|)^k-1.                       (5.4)
```

For the reverse inequality, use the dual tensor

```text
B=sum_(S!=empty)sgn(rho^|S|)
                  chi_S tensor ... tensor chi_S.        (5.5)
```

Generalized Holder gives `||B||_epsilon<=1`, while pairing (5.1) with
(5.5) gives the right side of (5.4).  Therefore

```text
||K_(k,rho)||_pi=(1+|rho|)^k-1.                        (5.6)
```

The centralized likelihood ratio and total-variation test can aggregate
this projective mass.  A product of one local role function per coordinate
is bounded by the injective norm.  Replacing one norm by the other is
exactly the illicit amplification step.

## 6. A stationary zero-entropy odometer stress model

The abstract block model has no overlap consistency.  The following model
adds exact stationarity and one common zero-entropy marginal system, while
deliberately dropping mixing.

Let

```text
G=Z_3                                                   (6.1)
```

be the compact additive group of 3-adic integers, let `m` be Haar measure,
and let

```text
R x=x+1.                                                (6.2)
```

This is the ergodic 3-adic odometer and has entropy zero.  Put `s=r-1>=2`.
Choose 3-adic units `a_1,...,a_s` with

```text
sum_i a_i=1.                                            (6.3)
```

Such a choice exists for every `s`: use `(2,-1)` for `s=2`, add pairs
`(1,-1)` as needed, and for odd `s` start with `1`.

Choose a nonuniform full-support probability vector

```text
p=(p_0,p_1,p_2)                                         (6.4)
```

and let `kappa` be the law on `Z_3` whose 3-adic digits are iid with law
`p`.  Take independent

```text
X_1,...,X_s ~m,             N~kappa,
X_0=sum_i a_iX_i+N.                                     (6.5)
```

### Proposition 6.1 (stationary singular soft joining)

The law `Lambda` of `(X_0,...,X_s)` is an invariant `r`-fold self-joining
of `(G,m,R)`.  Every proper marginal is product, `Lambda perpendicular
m^r`, and its exact centered rolewise `L^2` correlation norm is

```text
beta=sup_(gamma!=1)|hat kappa(gamma)|
     =|p_0+p_1 omega+p_2 omega^2| in (0,1),             (6.6)
```

where `omega=exp(2pi i/3)`.

#### Proof

Haar convolution through any unit coefficient makes `X_0` Haar.  If
`X_0` is omitted, the other roles are independent Haar variables.  If
`X_0` is retained and some `X_i` is omitted, the missing unit multiple
`a_iX_i` makes `X_0` independent Haar conditionally on every retained
variable.  Hence all proper marginals are product.

Under the common odometer step, the right side of (6.5) becomes

```text
sum_i a_i(X_i+1)+N=sum_i a_iX_i+1+N=X_0+1             (6.7)
```

by (6.3), proving invariance.

Haar measure has iid uniform 3-adic digits.  The strong law separates it
from the nonuniform iid digit law `kappa`, so `kappa perpendicular m`.
The invertible coordinate map

```text
(x_0,...,x_s) |->(x_1,...,x_s,
                       x_0-sum_i a_ix_i)                (6.8)
```

sends `m^r` to `m^s tensor m` and `Lambda` to
`m^s tensor kappa`, proving singularity.

For centered `F_i in L^2(m)`, Fourier expansion gives

```text
E_Lambda product_(i=0)^s F_i(X_i)
 =sum_(gamma!=1) hat kappa(gamma)
       hat F_0(gamma) product_(i=1)^s
       hat F_i(-a_i gamma),                              (6.9)
```

up to the harmless conjugations dictated by the Fourier convention.
Multiplication by every `a_i` permutes the character group.  Generalized
Holder and Parseval bound (6.9) by

```text
beta product_i||F_i||_2.                                (6.10)
```

Characters attain every coefficient, so the norm is exactly `beta`.

It remains to compute the supremum.  A nontrivial character has conductor
`3^k` and can be written with numerator not divisible by three.  The
Fourier coefficient of the iid digit measure factors over its first `k`
digits.  The highest digit contributes either

```text
p_0+p_1 omega+p_2 omega^2
```

or its conjugate; all other factors have modulus at most one.  Thus every
nontrivial coefficient has modulus at most the number in (6.6), and a
conductor-three character attains it.  Full support makes this number less
than one, while nonuniformity makes it nonzero.  QED.

The odometer and the joining both have entropy zero.  Since `kappa` is
singular, finite generating cylinders give asymptotically perfect central
tests, while (6.6) prevents rolewise norm-one extraction even using
arbitrary full-process functions.

This is not a mixing countermodel.  The noise `N` in (6.5) is invariant
under the diagonal action, so the joining is nonergodic, and the odometer
itself has discrete spectrum.  On fixing `N` one obtains a deterministic
norm-one component.  Thus the example also shows exactly where a
nonergodic-component argument can expose hard relations when proper product
marginals are not protected by weak mixing.  It is used only to refute a
pure stationarity/entropy/tensor inference.

## 7. Why the quantitative coefficient does not give an ordinary proof

Suppose now that `lambda` is not merely invariant but is an actual
off-diagonal cluster of a mixing zero-entropy transformation.  For each
fixed `n`, Corollary 3.2 gives fixed bounded block observables, and joining
convergence legitimately transfers their coefficient along the original
separated tuple.  What is not legitimate is to send `n` to infinity inside
one use of mixing:

1. the block functions `f_(i,n)` change with `n`;
2. their widths grow;
3. the lower bound in (3.8) may tend to zero;
4. a mixing threshold for one such block gives no bound for the next;
5. a centralized likelihood test uses all `r` roles in every latent check.

The noisy-parity family proves a stronger static obstruction.  Taking any
fixed number of independent copies and allowing arbitrary local processing
within each role still leaves the maximal coefficient `|rho|`.  Majority
or likelihood amplification succeeds only after the complete-row syndromes
`Z_j` have been pooled centrally.  In graph language this raises the number
of already-bad complete rows rather than lowering the order.

One can recursively choose far translates so that finitely many **fixed**
block observables are nearly independent using ordinary twofold mixing.
The number of copies, their block width, and their separation threshold then
depend on `n`.  This triangular construction gives neither a fixed endpoint
observable nor an ordinary limit for a fixed finite order.  Zero entropy
controls name counts, not these qualitative mixing thresholds.

Accordingly, a continuation of this route needs a theorem peculiar to the
overlapping stationary blocks of a cyclic off-diagonal graph limit, strong
enough to rule out the noisy-parity tensor geometry or to make its errors
synchronize in a bounded certificate.  Such a theorem is not contained in
subexponential typical support, singularity, perfect finite-block testing,
injective/projective norm comparison, or entropy decrement.

