# R-246 — Involutive WAP compactification and the positive-nilpotent mismatch

## 0. Verdict

The involution does not repair the transient-cluster gap of R-236.

Let `G=Z^(r-1)` be the configuration group at a least failed order, let
`p` be a root-proper cluster of a bad sequence in the WAP compactification,
and write `p*` for the image of `p` under `v -> -v`.  For every centered
top correlation `c`, the exact conclusions are

```text
c^(p) != 0 may hold,
c^(p+p)=0,
c^(p*+p)=0.                                             (0.1)
```

At the joining level, if `lambda=R_p Delta`, then every proper marginal of
`lambda` is product and

```text
R_p lambda=mu^r,             R_(p*) lambda=mu^r.         (0.2)
```

Thus every word of length at least two in the two root-proper directions
`p,p*` sends the diagonal joining to product.

There is an algebraically valid proof hiding nearby.  If the bad cluster
were represented by an operator `A` in one type-correct abelian Hilbert
`*`-representation, with

```text
pi(p*)=A*,       pi(p+p)=A^2=0,
```

then

```text
pi(p*+p)=A*A >=0,
(A*A)^2=A*^2 A^2=0,                                    (0.3)
```

and positivity would force `A*A=0`, hence `A=0`.  Equivalently, abelianity
makes `A` normal, and a normal square-zero operator is zero.

The hypotheses needed for (0.3) are not forced by WAP or by cyclic graph
origin.  There are three different operations:

```text
same-index inverse:       -v_i+v_i=0;
WAP/Arens product:         lim_i lim_j (-v_i+v_j);
positive relative square: lambda^dagger o lambda.       (0.4)
```

They agree neither before nor after taking the graph limit.  The Kronecker
delta gives the shortest exact separation:

```text
delta_0(-v_i+v_i)=1,
lim_i lim_j delta_0(-v_i+v_j)=0                         (0.5)
```

for every injective escaping net.  Notice that `delta_0` is both WAP and
positive definite.

The legitimate positive object attached to the limiting joining is the
conditional corner

```text
K_lambda:L^2(mu^(r-1))->L^2(mu),
K_lambda psi=E_lambda[psi(remote)|anchor].               (0.6)
```

Its Gram square `K_lambda* K_lambda` is the relative independent square of
two remote replicas over the anchor.  It is positive, but it is not
`R_(p*+p)`, and it is not nilpotent unless `K_lambda=0`.  For `r>=3`, group
inversion preserves an `r`-leg joining, whereas categorical transpose
reverses a correspondence between the two different objects `X` and
`X^(r-1)`.  This type discrepancy is decisive.

All mandatory stress tests agree:

* the Kronecker kernel separates common-index inverse from WAP product;
* the dissociated Riesz product makes `p*+p` a nonzero attenuated positive
  square, not a nilpotent one;
* the R-228 soft square realizes the genuine relative square with eigenvalue
  `rho^2` and nonvanishing powers;
* the primitive Markov recurrence gives, in one actual graph law,
  `rho^3`, `0`, and `rho^2` for the three operations in (0.4);
* finite graph correspondences have moving remote Hilbert spaces, while the
  fixed product-Hilbert representation loses the singular diagonal state;
* the same argument works for every least `r` and every signed root cone.

Therefore positivity would close the problem only after a new theorem
identifying the WAP involution with the categorical adjoint in a Hilbert
representation which retains the top defect and semigroup composition.
That identification is precisely the missing same-index/iterated-limit
theorem, not a consequence of commutativity, WAP, or graph provenance.

---

## 1. Least-order setup and roots

Let `T` be a probability-preserving mixing automorphism.  Suppose `r>=3`
is the least order at which mixing may fail.  Put

```text
G=Z^(r-1),
v=(v_1,...,v_(r-1)),       v_0=0,
ell_(ij)(v)=v_j-v_i.                                  (1.1)
```

For bounded observables `f_0,...,f_(r-1)`, define

```text
c_f(v)=int product_(i=0)^(r-1) T^(v_i)f_i dmu.          (1.2)
```

A net is root-proper when

```text
min_(i<j)|ell_(ij)(v)| -> infinity.                     (1.3)
```

After passing to one of the finitely many order cones for
`0,v_1,...,v_(r-1)`, every root has a fixed sign.  Sums of sufficiently
late configurations then remain root-proper because root magnitudes add.
Negation reverses all root signs and also preserves root properness.

On the compact space of diagonally invariant `r`-fold self-joinings, put

```text
R_v eta=(Id,T^(v_1),...,T^(v_(r-1)))_* eta.             (1.4)
```

The finite-stage law is exact:

```text
R_v R_w=R_(v+w),       R_v(mu^r)=mu^r.                  (1.5)
```

Let `Delta` be the diagonal joining and let a root-proper net converge to

```text
R_(v_i)Delta -> lambda.                                 (1.6)
```

Least-order mixing makes every proper marginal of `lambda` equal to the
corresponding product marginal.  A failure is witnessed by centered
`f_i` and

```text
int product_i f_i(x_i) dlambda !=0.                     (1.7)
```

The root-partition double-limit argument of R-046/R-236 applies verbatim at
the least order: every function (1.2) lies in `WAP(G)`.  In a double array
`c_f(g_i+h_j)`, pass until each root of each net is fixed or proper.  Every
nontrivial partition has fewer than `r` blocks and is handled by the lower
mixing orders; the fully discrete case is the two-step contraction proved
below.  Both iterated limits consequently agree.  This is the only WAP
input used here.

---

## 2. What the involution in the WAP compactification means

Let `S=G^W` be the WAP compactification.  It is the spectrum of the unital
C-star algebra `WAP(G)`, and its multiplication is separately continuous.
For `f in WAP(G)`, write `f^` for its continuous extension to `S`.

If `g_i->p` and `h_j->q` in `S`, separate continuity gives

```text
f^(p+q)=lim_i lim_j f(g_i+h_j).                         (2.1)
```

The order in (2.1) is part of the definition.  It is a Fubini or iterated
product, not a common-index coupling.

Because `G` is abelian, `S` is commutative.  One quick proof is to
approximate one factor by points of the dense group and use separate
continuity twice.  Translation by a genuine group point commutes with every
point of `S`; density then gives

```text
p+q=q+p.                                                 (2.2)
```

The inverse map on `G` extends to a continuous involution

```text
p -> p*,       (p+q)*=p*+q*                             (2.3)
```

in the abelian WAP compactification.  If `v_i->p`, then `-v_i->p*`, and

```text
f^(p*+p)=lim_i lim_j f(-v_i+v_j).                       (2.4)
```

The two copies of the index in (2.4) are independent.  There is no joint
continuity assertion allowing `j=i`.

### Proposition 2.1 (the Kronecker separation)

Let `G` be any infinite discrete group, let `(v_i)` be injective and escape
every finite set, and let `p` be a nonprincipal cluster point.  Then

```text
delta_0 in c_0(G) subset WAP(G),
delta_0^(p*+p)=0,
delta_0^(-v_i+v_i)=1.                                  (2.5)
```

#### Proof

For fixed `i`, the set of `j` for which `-v_i+v_j=0` has at most one
element.  A nonprincipal inner limit is therefore zero, and so is the outer
limit.  The common-index identity is immediate.  The inclusion
`c_0(G) subset WAP(G)` is standard; alternatively the translates of a
finitely supported approximation have weakly compact orbit closure.
QED.

The test is already positive definite.  In the regular representation on
`ell^2(G)`,

```text
delta_0(g)=<delta_e,L_g delta_e>.
```

For an escaping net, `L_(v_i)->0` weakly.  Hence the WAP image of `p` is
`A=0` and the image of `p*+p` is `A*A=0`, while every same-index product is

```text
L_(-v_i)L_(v_i)=I.                                      (2.6)
```

Thus even a genuine unitary representation does not make the adjoint of a
weak limit equal to the weak limit of same-index adjoint products.

---

## 3. Exact joining annihilation for `p*+p`

The next statement is the strongest result supplied by least-order mixing.

### Theorem 3.1 (involutive two-step annihilation)

Let `p` be represented by a root-proper net, let `p*` be represented by its
negative net, and let

```text
lambda=R_p Delta.                                       (3.1)
```

Then `lambda` has all proper marginals product and

```text
R_p lambda=mu^r,
R_(p*)lambda=mu^r.                                     (3.2)
```

Consequently

```text
R_(p+p)Delta=mu^r,
R_(p*+p)Delta=mu^r.                                    (3.3)
```

The same is true for every composition word of length at least two in
`p,p*` applied to `Delta`.

#### Proof

Only the second step needs explanation.  Write the anchor as `x=x_0` and
the remote tuple as `y=(x_1,...,x_(r-1))`.  Since the remote marginal of
`lambda` is `mu^(r-1)`, conditional expectation gives a contraction

```text
V_lambda:L^2(mu^(r-1))->L^2(mu).                       (3.4)
```

For elementary bounded tensors,

```text
int f_0(x_0) product_(j=1)^(r-1) f_j(T^(w_j)x_j) dlambda
 =<conjugate(f_0),
    V_lambda(tensor_(j=1)^(r-1) U^(w_j)f_j)>.           (3.5)
```

If `w` is root-proper, in particular every `|w_j|->infinity`.  Testing the
remote tensor against elementary tensors and using ordinary mixing in each
coordinate gives

```text
tensor_j U^(w_j)f_j -> tensor_j (int f_j)1             (3.6)
```

weakly in `L^2(mu^(r-1))`.  The proper-product marginals involving the
anchor ensure that `V_lambda` gives the corresponding product value.
Equation (3.5) therefore converges to `product_i int f_i`.  Product tensors
determine the joining, proving `R_q lambda=mu^r` for every root-proper
direction `q`.  Both `p` and `p*` are root-proper.  Equation (1.5), in the
iterated sense, proves (3.3).  The first application of any word gives a
proper-product joining, and its second application gives product, which is
fixed by every later application.  QED.

### Corollary 3.2 (scalar form)

For centered `f_i`,

```text
c_f^(p+p)=c_f^(p*+p)=0.                                (3.7)
```

This can coexist with `c_f^(p)!=0`.

The zero in (3.3)--(3.7) is a pointed-action zero: `mu^r` is the absorbing
point in the orbit of `Delta`, or the zero joining deviation.  It does not
say that `p+p` is a zero element of `S`, nor that it acts as zero in every
representation.  The Kronecker function alone distinguishes `p+p` from a
universal zero in many examples.

Commutativity adds no missing diagonal information.  In the pointed action,
if `z` denotes the product point, then the image of both `p+p` and
`p*+p` on `Delta` is `z`, and `z+q=z`.  This only records that the transient
has died.  It does not turn the first nonproduct joining into an operator
whose Hilbert adjoint is the negative-direction cluster.

---

## 4. The legitimate conditional correspondence and its positive squares

The limiting joining does force a canonical positive construction.  It is
important to state its types before comparing it with `p*+p`.

Disintegrate

```text
lambda(dx,dy)=mu(dx) lambda_x(dy),
y in X^(r-1),
lambda_Y=mu^(r-1).                                      (4.1)
```

Define the Markov contraction

```text
K=K_lambda:L^2(mu^(r-1))->L^2(mu),
(K psi)(x)=int psi(y) dlambda_x(y).                     (4.2)
```

It is positive, unital, integral-preserving, and contractive.  Its adjoint
has the reverse posterior formula.  If

```text
lambda(dx,dy)=mu^(r-1)(dy) kappa_y(dx),                 (4.3)
```

then

```text
(K* a)(y)=int a(x) dkappa_y(x).                         (4.4)
```

The Hoeffding decomposition of `L^2(mu^(r-1))` makes the least-order defect
precise.  If `psi` belongs to a sector depending on a proper subset of the
remote roles and is centered in each active coordinate, then

```text
K psi=0.                                                (4.5)
```

Indeed the anchor together with that proper remote subset is still a proper
role coalition, whose marginal is product.  Only the complete remote sector
can survive.  For centered `f_i`, put

```text
psi=f_1 tensor ... tensor f_(r-1).
```

Then the top defect is exactly

```text
c_f^(p)=<conjugate(f_0),K psi>.                         (4.6)
```

### 4.1 Remote relative square: `K* K`

Conditionally sample two remote replicas independently over the same
anchor:

```text
eta_(YY')(dy,dy')
 =int lambda_x(dy)lambda_x(dy') dmu(x).                 (4.7)
```

For `psi,phi in L^2(mu^(r-1))`,

```text
int conjugate(psi(y))phi(y') deta_(YY')
 =int conjugate(Kpsi(x))Kphi(x)dmu(x)
 =<psi,K*K phi>.                                        (4.8)
```

Thus `K*K` is exactly the Markov correspondence of the relative independent
square over the anchor.  The version retaining the anchor is the
`(2r-1)`-coordinate law

```text
deta_tilde(x,y,y')
 =dmu(x)dlambda_x(y)dlambda_x(y').                      (4.9)
```

### 4.2 Anchor relative square: `K K*`

Conditionally sample two anchors independently over the same remote tuple:

```text
zeta_(XX')(dx,dx')
 =int kappa_y(dx)kappa_y(dx') dmu^(r-1)(y).             (4.10)
```

Then its Markov operator is `K K*`:

```text
int conjugate(a(x))b(x') dzeta_(XX')=<a,KK*b>.          (4.11)
```

These are the two type-correct positive squares.  By the spectral theorem,

```text
(K*K)^n=0 for some n>=1  =>  K*K=0  =>  K=0.            (4.12)
```

So if the top corner is nonzero, its legitimate positive square is nonzero
and cannot be nilpotent.

### 4.3 Why `p*` is not the transpose correspondence

The correspondence in (4.1) has source object `(X,mu)` and target object
`(X^(r-1),mu^(r-1))`.  Its categorical transpose has the reversed type

```text
lambda^dagger:X^(r-1) ---> X.                           (4.13)
```

Composition with (4.13) creates either (4.7) or (4.10), and necessarily
introduces an extra replica block.

By contrast, `R_(p*)` is another configuration action on the same
`r`-coordinate joining space:

```text
R_(p*):J_r(T)->J_r(T).                                  (4.14)
```

It negates every time root.  It neither exchanges the object `X` with the
object `X^(r-1)` nor adds a posterior replica.  Hence

```text
R_(p*)R_p Delta != lambda^dagger o lambda               (4.15)
```

as a matter of type before any calculation is made.  Equation (3.3) cannot
be transferred to a power of `K*K`.

For `r=2` the two objects happen to have the same type.  A finite graph is
the unitary correspondence `U^n`, its transpose is `U^(-n)`, and the
involution is an adjoint.  But ordinary mixing already gives
`U^n->Theta` weakly, so every centered two-point coefficient vanishes.
The first interesting case is exactly `r>=3`, where the types split.

---

## 5. What actual finite graph maps do and do not provide

For a finite configuration `v`, let

```text
Y_v(x)=(T^(v_1)x,...,T^(v_(r-1))x),
rho_v=(Y_v)_*mu.                                        (5.1)
```

The graph joining is a deterministic correspondence from `(X,mu)` to
`(X^(r-1),rho_v)`.  It gives an isometry

```text
J_v:L^2(rho_v)->L^2(mu),
J_v psi=psi o Y_v.                                      (5.2)
```

The domain in (5.2) depends on `v`.  In a nonatomic system `rho_v` is
normally singular to `mu^(r-1)` for `r>=3`; more basically, an
`L^2(mu^(r-1))` equivalence class cannot be evaluated on the product-null
graph supporting `rho_v`.  Therefore the maps `J_v` are not a bounded
operator net on the fixed space `L^2(mu^(r-1))`, and there is no WOT
statement

```text
J_(v_i) -> K_lambda                                    (5.3)
```

with adjoints on fixed Hilbert spaces.

On a chosen algebra of bounded product functions, (5.2) reads

```text
J_v(f_1 tensor ... tensor f_(r-1))
 =product_(j=1)^(r-1) U^(v_j)f_j.                      (5.4)
```

But multiplication in (5.4) is not bounded from the fixed Hilbert tensor
product to `L^2(mu)`.  Extending it would be precisely the Hilbertization
which fails in R-073/R-077/R-230.

There are two additional exact mismatches.

1. Relative-squaring a finite deterministic graph over the anchor makes
   its two remote replicas equal:

   ```text
   y=y'=Y_v(x).                                         (5.5)
   ```

   Relative-squaring the weak limit `lambda` instead samples `y,y'`
   independently from `lambda_x`.  Relative square is nonlinear and is not
   weakly continuous on these singular graph laws.

2. The product `p*+p` uses two independently tending graph indices and
   produces roots `-v_i+v_j`.  The common-index inverse graph uses `i=j`
   and cancels exactly.  Neither operation is the posterior replication in
   (5.5).

### 5.1 The fixed product-Hilbert representation loses the defect

One can put the configuration group on a fixed Hilbert space by

```text
W_v=I tensor U^(v_1) tensor ... tensor U^(v_(r-1))
     on L^2(mu)^tensor r.                                (5.6)
```

This is an abelian unitary representation and `W_(-v)=W_v*`.  Along a
root-proper net, mixing gives

```text
W_v -> P=I tensor Theta tensor ... tensor Theta          (5.7)
```

weakly, where `Theta` projects onto constants.  Hence the iterated inverse
product is `P*P=P`, while the same-index inverse product is `I`:

```text
lim_i lim_j W_(-v_i)W_(v_j)=P,
W_(-v_i)W_(v_i)=I.                                      (5.8)
```

On a complete centered remote tensor, `P=0`, so this representation sees no
bad coefficient.  The functional which would recover the graph
correlation is diagonal restriction,

```text
F -> int F(x,...,x)dmu(x),                               (5.9)
```

which is not a bounded functional on `L^2(mu^r)` in an atomless system.
Thus actual graph maps do provide a fixed `*`-representation, but the
singular diagonal joining is outside its normal Hilbert dual.  They also
provide a defect-retaining conditional corner after taking the limit, but
that corner no longer carries configuration multiplication.  No natural
construction supplies both properties at once.

---

## 6. The conditional algebraic route, stated exactly

The attractive nilpotent argument is correct under an additional
hypothesis.

First isolate its purely semigroup part.  In a commutative involutive
semigroup with an absorbing self-adjoint zero, suppose literally that

```text
p+p=0.
```

For `q=p*+p`, commutativity then gives

```text
q+q=(p*+p*)+(p+p)=(p+p)*+(p+p)=0.                      (6.0)
```

So `q` really is square-zero.  If a `*`-representation makes
`Phi(q)=A*A`, this square-zero element is positive and must vanish.  The
calculation is impeccable.  In Theorem 3.1, however, `p+p=0` holds only
after evaluating the distinguished pointed joining deviation; there is no
absorbing zero identity for `p+p` in the WAP semigroup itself.  That is
exactly where (6.0) ceases to be available as an operator identity.

### Lemma 6.1 (positive involutive nilpotence would close)

Suppose there are a Hilbert space `H`, a semigroup homomorphism

```text
Phi:<p,p*> -> B(H),
Phi(p*)=Phi(p)*,                                         (6.1)
```

and a vector coefficient retaining the nonzero defect.  Suppose further
that the pointed product annihilation is represented as

```text
Phi(p+p)=0.                                              (6.2)
```

Then `Phi(p)=0`.

#### Proof

Put `A=Phi(p)`.  Equations (6.1)--(6.2) give `A^2=0`.  Since the semigroup
is commutative,

```text
A*A=AA*,                                                 (6.3)
```

so `A` is normal and hence zero.  Alternatively set

```text
Q=Phi(p*+p)=A*A >=0.
```

Then

```text
Q^2=A*^2 A^2=0,
```

and positivity gives `Q=0`, hence `A=0`.  QED.

The failure is not in this lemma.  It is in promoting (3.3), which holds
only on the distinguished joining orbit, to (6.2) in a `*`-representation
which still retains (1.7).

WAP alone gives representations on reflexive Banach spaces, not necessarily
Hilbert spaces or `*`-representations.  The WAP compactification itself may
contain nonzero nilpotent behavior.  Pointwise C-star positivity of
`|f^(p)|^2` is unrelated to evaluation of `f` at the semigroup point
`p*+p`.

R-230 makes the Hilbert gap concrete: an actual Bernoulli triple
correlation can belong to

```text
c_0(Z^2) \ B(Z^2).                                      (6.4)
```

Every fixed Hilbert/unitary coefficient belongs to `B(Z^2)`.  Hence cyclic
graph origin does not universally Hilbertize even genuine mixing
correlations.  A failure-specific Hilbertization would be a new theorem,
not a formal compactification construction.

### 6.1 Positive affine maps do not supply a Hilbert adjoint

There is an exact finite audit.  On a finite probability space choose real,
centered, nonzero `h,g` with `<g,h>=0`, and, for sufficiently small
`epsilon`, define the Markov kernel

```text
k(x,y)=1+epsilon h(x)g(y),
Pf=Theta f+epsilon h<g,f>.                               (6.5)
```

The centered remainder is

```text
N=epsilon h tensor g,
N^2=0,
N!=0.                                                    (6.6)
```

But its legitimate Gram square is

```text
N*N=epsilon^2 ||h||_2^2 (g tensor g) !=0,
(N*N)^q !=0 for every q>=1.                              (6.7)
```

This is the finite Markov version of the present situation.  Oriented
composition preserves `NN` and can be square-zero.  Positivization inserts
the adjoint and produces `N*N`, which is nonnilpotent.  Calling the original
affine map positive does not identify the two products.

---

## 7. Mandatory stress tests

### 7.1 Kronecker delta WAP kernel

Proposition 2.1 is the minimal test and should be applied before every use
of `p*+p`.  For an escaping injective sequence,

```text
same index:       delta_0(-v_i+v_i)=1;
iterated WAP:     delta_0^(p*+p)=0;
WOT operator:     L_(v_i)->0, so A*A=0.                 (7.1)
```

The kernel is positive definite, so neither WAP nor positive definiteness
permits diagonalization of the two indices.

### 7.2 Dissociated Riesz product

Fix `0<alpha<1/2` and

```text
v_j=(4^j,2*4^j) in Z^2.                                 (7.2)
```

The Riesz product of R-236 has a positive-definite Fourier coefficient
`phi` satisfying, for distinct indices,

```text
phi(v_j)=alpha,
phi(v_i+v_j)=alpha^2,
phi(-v_i+v_j)=alpha^2.                                  (7.3)
```

If `p` is a cluster of the generators, then

```text
phi^(p)=alpha,
phi^(p+p)=alpha^2,
phi^(p*+p)=alpha^2.                                     (7.4)
```

In the GNS representation, if `A` is the WOT cluster of the corresponding
unitaries, then

```text
phi^(p*+p)=<xi,A*A xi>=alpha^2>0.                       (7.5)
```

Repeated independent sums give attenuation `alpha^k`, and repeated
positive squares give coefficients `alpha^(2k)`, never nilpotence.  Choosing
`alpha^2<tau<alpha` makes every generator `tau`-bad and every two-sum good.
This shows exactly why threshold annihilation cannot be treated as an
algebraic zero.  The Riesz function is not asserted to be a bad mixing
triple correlation; it is a sharp test of the proposed WAP/positivity
inference.

### 7.3 The R-228/R-232 soft relative square

For the pairwise-product noisy-parity law on fair signs,

```text
P_rho(x_0,x_1,x_2)=1/8(1+rho x_0x_1x_2),               (7.6)
```

take `e(x)=x` on the anchor and `psi(y,z)=yz` on the remote pair.  The
conditional corner satisfies

```text
K psi=rho e,
K* e=rho psi,
K*K psi=rho^2 psi.                                     (7.7)
```

Therefore

```text
<psi,(K*K)^n psi>=rho^(2n)                              (7.8)
```

for every `n`.  It is positive and nonzero whenever `0<|rho|<1`.

The explicit `3 by 3` law `eta_2` of R-228 exists with full support for
`|rho|<1/3`.  Every crossing complete row and column is conditionally
independent over their shared bit, and the crossed moment is literally

```text
E(AD)=E[E(A|B)E(D|B)]=||Kpsi||_2^2=rho^2.              (7.9)
```

The law also satisfies all row/column marginals, pair-face identities, and
the forward and adjoint channel identities.  Hence the strongest natural
positive relative square is compatible with a strictly soft, nonnilpotent
response.  If one derives `(K*K)^2=0` from (3.3), one has already replaced
oriented semigroup composition by a Gram square.

### 7.4 Primitive Markov recurrence: three squares, three answers

Fix `0<a<b` and `0<|rho|<1`.  The genuine primitive finite-state sign chain
of R-227/R-236 is defined by

```text
X_(n+b)=X_n X_(n+a) epsilon_n,
E epsilon_n=rho,                                        (7.10)
```

with iid checks.  The invariant law on each `b`-state window is uniform,
and the state chain is irreducible and aperiodic, hence mixing of all
orders.  With `f_0=f_1=f_2=X_0` and `v=(a,b)`,

```text
c(v)=rho.                                               (7.11)
```

The exact Frobenius check identity gives

```text
c(2v)=c(2a,2b)=rho^3.                                  (7.12)
```

The same-index inverse gives the zero configuration, and fair signs give

```text
c(-v+v)=c(0,0)=E X_0^3=E X_0=0.                        (7.13)
```

Finally, the one-row triple law is exactly (7.6).  Its legitimate
conditional corner therefore gives

```text
<psi,K*K psi>=rho^2.                                   (7.14)
```

Thus one actual cyclic graph law separates all three constructions:

```text
configuration doubling v+v:        rho^3;
common-index inverse -v+v:          0;
relative/Gram square K*K:           rho^2.              (7.15)
```

No formal identity can identify any two of (7.15).  The model is a fixed
filter audit, not an escaping failure, but it uses the exact one-generator
graph origin which the proposed inference claims to exploit.

### 7.5 Actual graph correspondences

For `r=2`, graph correspondences satisfy

```text
G_n tensor_X G_m ~= G_(n+m),
G_n tensor_X G_(-n) ~= G_0.                              (7.16)
```

Yet if `n_i->infinity`, mixing gives a product correspondence in the weak
limit, and composing two weak limits gives product rather than the
same-index diagonal.  This is the operator form of (7.1).

For `r>=3`, the deterministic graph has target marginal `rho_v`, not
`mu^(r-1)`, so even (7.16) has changing object types.  The fixed-limit
correspondence (4.2) exists only after the remote graph marginals have
converged to product.  Its relative square lives on an enlarged replica
space.  Iterating a relative square adds replicas; iterating `R_p` adds
configuration vectors.  These are different operads.

R-235/R-237 do give actual higher-arity graph provenance for finite
conditional-iid replica clouds.  That fact legitimizes (4.7)--(4.9) as
probability objects.  It does not turn them into the original `r`-leg
configuration sum or make their powers nilpotent.

---

## 8. General least `r` and signed roots

Nothing above is special to positive triples.

1. Normalize one time to zero and use the roots
   `ell_(ij)=v_j-v_i` on `G=Z^(r-1)`.
2. Thin to one of the finitely many order cones.  Every root then has a
   fixed sign, and root magnitudes add on finite sums.
3. Negation passes to the opposite cone and preserves all root magnitudes.
4. Least-order mixing makes every proper marginal of a root-proper graph
   cluster product.
5. The contraction (3.4)--(3.6), now on `L^2(mu^(r-1))`, sends a second
   root-proper application to `mu^r`.
6. The corner (4.2) kills every proper remote Hoeffding sector and retains
   only the full `(r-1)`-fold sector.
7. Its relative square has `2r-1` coordinates when the anchor is retained,
   while `R_(p*+p)Delta` still has `r` coordinates.

Fixed internal root blocks cause no change.  Partition the role set by
bounded root differences, absorb the fixed offsets inside each block, and
apply the same contraction between the resulting proper blocks.  Every
nontrivial partition has fewer than `r` blocks and is controlled by the
lower mixing orders.

No mixing rate is used.  All limits are ordered: first form the graph
cluster, then apply a second independently tending root-proper direction.
The argument never replaces that order by a common-index diagonal.

---

## 9. WAP versus `beta G`

The two compactifications play different roles and should not share one
symbol without a lift convention.

### 9.1 Stone--Cech

For discrete `G`, `beta G` contains all ultrafilters.  Its addition is the
ordered ultrafilter/Fubini product.  Even when `G` is abelian, `beta G` is
generally not commutative.  The inverse map gives an anti-involution

```text
(p+q)*=q*+p*.                                           (9.1)
```

Thus `p*+p` and `p+p*` need not agree in `beta G`.  The IP/idempotent
selection in R-236 lives here because arbitrary bad sets and finite-sums
tails are subsets of the discrete group.

### 9.2 WAP quotient

Two ultrafilters have the same image in `G^W` when all WAP functions have
the same limit along them.  The quotient multiplication is separately
continuous and, for abelian `G`, commutative.  The scalar correlations at a
least failed order factor through this quotient.

A root-proper lift in `beta G` determines the joining action used in
Theorem 3.1.  Its WAP image determines every scalar value `c_f^(p)`.  The
two-step scalar values are independent of the chosen root-proper lift
because they are product values.

Neither compactification contains a common-index coupling operation.  In
both of them, multiplication means an ordered pair of independent
ultrafilter indices.  For a nonprincipal lift, the same Kronecker
calculation gives

```text
delta_0^(p*+p)=0 !=1=delta_0(0).                        (9.2)
```

The pushforward of one ultrafilter under the diagonal map

```text
v -> (-v,v)                                             (9.3)
```

is a coupling on `G x G`; it is not the product ultrafilter `p* x p` used
by semigroup multiplication.  Likewise the pushforward under `v->2v` is
not `p+p`.  Recovering (9.3) requires a synchronized coupling or an operadic
compactification of marked graph rows, exactly the structure separated in
R-150.  WAP commutativity does not supply it.

---

## 10. Exact frontier and reopen condition

The route yields the following theorem and no stronger one.

> **Involutive transient theorem.**  At every least failed order `r>=3`, a
> root-proper WAP cluster `p` may retain a nonzero top correlation, but both
> `p+p` and `p*+p` annihilate every centered top correlation.  The limiting
> joining has a canonical nonzero conditional corner `K` when the defect is
> nonzero; its type-correct positive square is `K*K`, the remote relative
> square, and no positive power of `K*K` vanishes.  Group inversion is not
> categorical transpose, so the semigroup annihilation gives no nilpotence
> identity for `K*K`.

The branch therefore does not prove multiple mixing.  It closes the
specific proposal that commutativity and the involution alone turn the
R-236 transient into a nonzero positive nilpotent.

A genuine reopening must construct one of the following from the singular
cyclic graph origin:

* a Hilbert `*`-representation of the configuration WAP semigroup whose
  coefficient is the bad top correlation and whose multiplication is the
  actual ordered joining composition;
* a fixed-domain graph correspondence limit for which negative
  configuration is the Hilbert adjoint and relative composition remains
  the `r`-leg sum action; or
* a synchronized-diagonal theorem identifying the coupled inverse or
  doubled graph index with the Fubini product without violating the
  Kronecker test.

The first would invoke Lemma 6.1 and close the obstruction immediately.
The second must overcome the changing remote marginal and arity.  The third
must use information absent from both `beta G` and `G^W`.  Merely naming
`K*K`, a joining composition, a relative square, or a positive affine map
does not meet any of these conditions.

Status: completed negative audit of the involutive-WAP/positive-nilpotent
route.  The exact algebraic implication is valid conditionally; the
required adjoint identification is not forced, and every mandatory model
detects the same-index versus iterated mismatch.
