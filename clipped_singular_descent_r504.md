# R-504: clipped bounded-core singular descent, the essential soft band, and the missing collective compactness

## 0. Scope and outcome

Fix the physical quadratic hierarchy of R-457, R-468, and R-493 at

```text
r>=5,                     s=r-1,
H_d=L2_0(eta_d),          C_d:H_d->H_d^(tensor s),
q_d=(A_dh)^2-sigma^2,     sigma^2=||h||_2^2,
K_d=<C_dq_d,q_d^(tensor s)>.
```

The purpose of this note is to determine exactly what a persistent
bounded-core coefficient says about the positive posterior

```text
A=C_infinity^*C_infinity
```

on the ordinary separable zero-face direct limit.  The conclusions are
as follows.

1. R-493's clipping may be made uniform in `L2`.  If

   ```text
   q_(d,B)^circ=c_B(q_d)-E c_B(q_d),
   c_B(x)=max(-B,min(x,B)),
   p=r-1,
   Q=sup_d||q_d||_p,
   ```

   then

   ```text
   sup_d||q_d-q_(d,B)^circ||_2
      <=2Q^(p/2)B^(-(p-2)/2).                         (0.1)
   ```

   Hence a nonzero `limsup |K_d|` is retained by one fixed bounded
   clipping level.  This is a norm estimate, not merely scalar uniform
   integrability.

2. A persistent physical coefficient does descend from the ultrapower to
   a genuine standard spectral statement.  Put

   ```text
   V=2sigma^4,
   D_r(kappa)
    =(1-r^(-r))kappa
      /[V^(r/2)sqrt((1-r^(-2))(1-r^(-2s)))].          (0.2)
   ```

   If `kappa=limsup_d|K_d|>0`, then for every

   ```text
   0<delta<D_r(kappa),       0<tau<delta^2,            (0.3)
   ```

   the ordinary spectral projection

   ```text
   1_((tau,1])(A)
   ```

   has infinite rank.  In particular

   ```text
   ||A||_essential>=D_r(kappa)^2.                     (0.4)
   ```

   The proof produces an orthonormal sequence of literal fresh-shell
   vectors in `H_infinity`; it does not use an ultrapower.

3. This conclusion is sharp at the functional-analytic level.  It gives
   an essential **soft** band bounded away from zero, not a vector in
   `Fix(A)`.  A norm-one vector would follow from a materially stronger
   compact-orbit hypothesis: if unit vectors `u_j` are relatively compact,
   `n_j->infinity`, and `||A^(n_j)u_j||>=epsilon`, then `Fix(A)` is
   nonzero.  Mere separability is insufficient.  A diagonal contraction
   with eigenvalues increasing to one, equivalently a countable product
   of noisy-parity channels, has arbitrarily long moving-mode survival and
   no norm-one vector.

4. More decisively, a stationary proper-product parity filtration is
   constructed in one Bernoulli time shift.  It has, simultaneously,

   ```text
   uniformly bounded q_d,
   exact E(q_d|F_(d-1))=r^(-1)q_(d-1),
   exact forward and adjoint R-151 intertwiners,
   stationary mixing role marginals,
   every proper role family product,
   ||A||_(centered)=rho^2<1,
   K_d->rho^2b^r/(1-r^(-r))>0.                       (0.5)
   ```

   Thus persistence does not force even `||A||=1`, much less a standard
   norm-one vector, from clipping, separability, filtration regression,
   positivity, stationarity, or the two cochannel identities.

The stress is not an off-diagonal graph limit of its Bernoulli marginal,
and its `q_d` is not the flat square of `r^d` physical cell addresses.
That is the first missing hypothesis.  Scalar-law compactness, finite
partition compactness, and martingale convergence do not reconstruct this
one-`T` graph/address provenance.

---

## 1. Fixed clipping is uniform in `L2`

We first record the exact consequence of the R-493 moment input which is
needed for a singular-value discussion.

### Lemma 1.1 (uniform centered clipping)

Let `(X_d)` be centered random variables, possibly on different
probability spaces, and suppose for some `p>2` that

```text
Q=sup_d||X_d||_p<infinity.
```

Set

```text
X_(d,B)^circ=c_B(X_d)-E c_B(X_d).
```

Then

```text
sup_d||X_d-X_(d,B)^circ||_2
 <=2Q^(p/2)B^(-(p-2)/2).                              (1.1)
```

#### Proof

Pointwise,

```text
|X_d-c_B(X_d)|<=|X_d|1_(|X_d|>B).
```

Therefore

```text
||X_d-c_B(X_d)||_2^2
 <=E|X_d|^p B^(-(p-2))
 <=Q^pB^(-(p-2)).                                    (1.2)
```

Since `EX_d=0`,

```text
|E c_B(X_d)|=|E(c_B(X_d)-X_d)|
 <=||c_B(X_d)-X_d||_2.                               (1.3)
```

The triangle inequality proves (1.1).  QED.

### Corollary 1.2 (one fixed bounded core retains a defect)

Let `lambda_d` be an `r`-fold law whose every proper role marginal is
product, and let

```text
Lambda_d(f_0,...,f_(r-1))=E_(lambda_d)product_if_i.
```

If

```text
M=sup_d||X_d||_2<infinity,
epsilon_B=sup_d||X_d-X_(d,B)^circ||_2,
```

then

```text
|Lambda_d(X_d,...,X_d)
 -Lambda_d(X_(d,B)^circ,...,X_(d,B)^circ)|
 <=r M^(r-1)epsilon_B.                               (1.4)
```

Consequently, if

```text
kappa=limsup_d|Lambda_d(X_d,...,X_d)|>0,
```

then one finite `B` satisfies

```text
limsup_d|Lambda_d(X_(d,B)^circ,...,X_(d,B)^circ)|
 >=kappa/2.                                          (1.5)
```

#### Proof

The proper marginal omitting role zero is product.  Conditional
expectation and Cauchy--Schwarz therefore give the multilinear contraction

```text
|Lambda_d(f_0,...,f_(r-1))|<=product_i||f_i||_2.     (1.6)
```

Also

```text
||X_(d,B)^circ||_2<=||c_B(X_d)||_2<=||X_d||_2.       (1.7)
```

Telescoping the `r` arguments and applying (1.6) proves (1.4).  Lemma 1.1
makes its right side tend to zero as `B->infinity`, proving (1.5).  QED.

For the physical `q_d`, R-493 gives `p=r-1>2` and a uniform `L^p` bound.
Thus Corollary 1.2 applies.  Its estimate is weaker in the clipping exponent
than R-493's complement-face Holder estimate, but it has the useful
operator-norm form (1.1).

The conclusion should be stated carefully.  The **correlation** has a
fixed bounded representative.  It does not follow that the moving family
of bounded representatives is relatively compact in a common `L2` space.
Section 4 gives an example in which clipping is literally the identity and
the family still escapes every compact set.

---

## 2. What physical persistence does force on the standard posterior

Embed the physical spaces by their newest-outer zero faces and write

```text
H_infinity=closure union_d H_d,
C=C_infinity:H_infinity->H_infinity^(tensor s),
A=C^*C.                                               (2.1)
```

R-151 makes `C` a well-defined contraction.  R-468 gives the exact
regression and fresh-shell decomposition.  With all old vectors understood
as embedded, put

```text
e_d=q_d-r^(-1)q_(d-1),
z_d=q_d^(tensor s)-r^(-s)q_(d-1)^(tensor s),
L_d=<Ce_d,z_d>.                                      (2.2)
```

Then

```text
K_d=r^(-r)K_(d-1)+L_d.                               (2.3)
```

The nonzero `e_d` are mutually orthogonal, as are the nonzero `z_d`, and
R-468 gives

```text
||q_d||_2^2->V=2sigma^4,
||e_d||_2^2->E^2:=V(1-r^(-2)),
||z_d||_2^2->Z^2:=V^s(1-r^(-2s)).                    (2.4)
```

### Theorem 2.1 (standard essential-band descent)

Suppose

```text
kappa=limsup_d|K_d|>0.                               (2.5)
```

Define `D_r(kappa)` by (0.2).  For every `delta` and `tau` satisfying
(0.3), there is an orthonormal sequence `(u_j)` in the ordinary Hilbert
space `H_infinity` such that

```text
<Au_j,u_j>=||Cu_j||_2^2>delta^2,                     (2.6)
```

and

```text
rank 1_((tau,1])(A)=infinity.                        (2.7)
```

In particular (0.4) holds.

#### Proof

Put `a=r^(-r)`.  Choose a subsequence along which

```text
|K_d|->kappa.
```

For every `epsilon>0`, all sufficiently large indices satisfy

```text
|K_(d-1)|<=kappa+epsilon.
```

Equation (2.3) and the reverse triangle inequality give along the chosen
subsequence

```text
limsup_d|L_d|>=(1-a)kappa.                           (2.8)
```

By (2.4), for every `delta<D_r(kappa)` one may thin once more so that

```text
|L_d|/(||e_d||_2||z_d||_2)>delta.                    (2.9)
```

Set

```text
u_d=e_d/||e_d||_2,
v_d=z_d/||z_d||_2.
```

The `u_d` form an orthonormal sequence.  Equations (2.2) and (2.9) give

```text
delta<|<Cu_d,v_d>|<=||Cu_d||_2,                      (2.10)
```

which proves (2.6).

Let

```text
P_tau=1_((tau,1])(A).
```

If `P_tau` had finite rank, weak nullity of the orthonormal sequence would
give

```text
||P_tau u_d||_2->0.                                  (2.11)
```

The two spectral subspaces reduce `A`, and `0<=A<=I`; hence

```text
<Au_d,u_d>
 <=tau||(I-P_tau)u_d||_2^2+||P_tau u_d||_2^2
 <=tau+(1-tau)||P_tau u_d||_2^2
 ->tau.                                              (2.12)
```

This contradicts (2.6) because `tau<delta^2`.  Thus (2.7) holds.  Taking
the supremum over `tau<D_r(kappa)^2` gives (0.4) by the spectral
characterization of the essential norm of a positive self-adjoint
operator.  QED.

### 2.1 Exact strength of the conclusion

Theorem 2.1 is stronger than the ultrapower statement in R-476 in one
respect: it locates an infinite-dimensional positive spectral band in one
ordinary standard Hilbert space.  It is also strictly weaker than a hard
secret.  The lower endpoint `D_r(kappa)^2` may be arbitrarily small, and
an infinite-dimensional band in `[D_r(kappa)^2,1)` need not meet `{1}`.

No normalization changes this.  The number `kappa` is a top correlation,
not a posterior singular value.  Cauchy--Schwarz converts it into the
positive threshold (0.2); it does not turn a nonzero threshold into one.

---

## 3. The precise compactness statement which would harden a soft tail

The following elementary lemma isolates the missing functional-analytic
input without claiming that the physical hierarchy supplies it.

### Lemma 3.1 (compact-orbit hardening)

Let `A` be a positive self-adjoint contraction on a Hilbert space `H`.
Suppose there are unit vectors `u_j`, integers `n_j->infinity`, and
`epsilon>0` such that

```text
||A^(n_j)u_j||_2>=epsilon.                            (3.1)
```

Then `||A||=1`.  If, in addition, the set `{u_j:j>=1}` is relatively
compact, then

```text
Fix(A)={u:Au=u}
```

is nonzero.  More precisely, some unit vector `u` satisfies

```text
||1_({1})(A)u||_2>=epsilon.                           (3.2)
```

The same conclusion follows if `A` is compact.

#### Proof

The norm inequality

```text
epsilon<=||A^(n_j)u_j||<=||A||^(n_j)
```

implies `||A||=1` after taking `n_j`-th roots.

Under relative compactness, pass to a subsequence with `u_j->u` strongly.
The limit has norm one.  For each fixed `m` and all large `j`, `n_j>=m`.
Since the norms of powers of a positive contraction decrease,

```text
||A^m u_j||>=||A^(n_j)u_j||>=epsilon.
```

Strong continuity of the fixed operator `A^m` gives `||A^m u||>=epsilon`.
By the spectral theorem,

```text
A^m u->1_({1})(A)u
```

strongly as `m->infinity`, proving (3.2).

If `A` is compact and `||A||=1`, the top of its positive spectrum is an
attained eigenvalue.  Its eigenvalue is one, so `Fix(A)` is nonzero.  QED.

There are two independent hypotheses in Lemma 3.1 which the physical
argument does not provide.

1. Theorem 2.1 supplies one application of `A` to each fresh vector, not
   survival under powers `A^(n_j)` with `n_j->infinity`.  R-448's
   conditional-square iteration changes both the arity and the channel;
   it is not iteration of this one `A`.
2. The physical normalized `e_d` are orthonormal.  Hence they are not
   relatively compact.  Separability gives weak subsequences, not strong
   subsequences.

### Proposition 3.2 (separable norm-one nonattainment stress)

Let `H=ell2(N)` with basis `(b_k)`, choose `0<a_k<1` with `a_k->1`, and
put

```text
Ab_k=a_kb_k.                                         (3.3)
```

For every sequence `n_j->infinity` there are indices `k_j->infinity` such
that

```text
||A^(n_j)b_(k_j)||>=1/2,                              (3.4)
```

but `Fix(A)={0}`.  Thus separability cannot replace relative compactness
in Lemma 3.1.

This diagonal model has a standard Markov realization.  At primitive
coordinate `k`, use the `r`-sign noisy-parity law with coefficient
`rho_k=sqrt(a_k)`, independently over `k`.  The target posterior has
eigenvalue `a_k` on the primitive Walsh character.  All variables are
bounded, every proper role marginal is product, the HGR norm is one, and
no nonconstant norm-one vector exists.  This is the R-448 soft boundary
in the exact form needed here.

#### Proof

Choose `k_j` so large that `a_(k_j)^(n_j)>=1/2`.  Equation (3.4) follows.
Every vector fixed by `A` has zero coefficient at each `b_k`, because
`a_k<1`; hence it is zero.  The Markov realization follows from the Walsh
calculation repeated in Section 4.  QED.

---

## 4. A uniformly clipped stationary parity-filtration stress

We now show that even the power-survival premise of Lemma 3.1 cannot be
deduced from a persistent top coefficient.  The example has a strict
posterior gap.

Fix

```text
0<rho<1,            a=r^(-1),            b>0.        (4.1)
```

For each role `i in {0,...,s}`, let

```text
Omega_i={-1,1}^(N times {1,2} times Z)
```

with its fair product measure, and let `T` be the Bernoulli shift in the
last coordinate.  For every primitive address

```text
alpha=(k,l,n) in N times {1,2} times Z,
```

give the `r` role signs independently over `alpha` the joint law

```text
P(x_(0,alpha)=epsilon_0,...,x_(s,alpha)=epsilon_s)
 =2^(-r)(1+rho product_(i=0)^s epsilon_i).            (4.2)
```

Call the resulting stationary `r`-fold joining `lambda_rho`.

### Proposition 4.1 (exact privacy, stationarity, and posterior spectrum)

The following statements hold.

1. Every proper family of roles under `lambda_rho` has the product of its
   Bernoulli marginals.
2. The diagonal role shift is Bernoulli, hence mixing; each role marginal
   is the same mixing Bernoulli automorphism `T`.
3. If

   ```text
   C:L2_0(Omega_0)->L2(Omega_1 times ... times Omega_s)
   ```

   is target-to-remote conditional expectation and `P=C^*C`, then for
   every nonempty finite primitive set `F`,

   ```text
   C chi_F=rho^(|F|)chi_F^(tensor s),
   P chi_F=rho^(2|F|)chi_F,                           (4.3)
   ```

   where `chi_F=product_(alpha in F)x_(0,alpha)`.
   Consequently

   ```text
   ||P||_(L2_0)=rho^2<1.                              (4.4)
   ```

#### Proof

Integrating (4.2) over any one role kills its sole nonproduct character.
Independence over primitive addresses proves proper-role productness.
The complete role-joined time process is iid in `n`, proving the second
claim.

At one primitive coordinate, direct conditioning gives

```text
E(x_0|x_1,...,x_s)=rho product_(i=1)^s x_i.          (4.5)
```

Primitive coordinates are independent.  Multiplying (4.5) over `F`
proves the first identity in (4.3).  Applying the adjoint gives the second.
The Walsh characters form an orthonormal basis, and the largest centered
eigenvalue occurs at `|F|=1`, proving (4.4).  QED.

### 4.1 The bounded discounted martingale differences

At time zero put

```text
e_k=x_(0,k,1,0)x_(0,k,2,0),
q_d=b sum_(k=1)^d a^(d-k)e_k.                         (4.6)
```

Let `F_d` be the target sigma-field generated by all tracks with `k<=d`.
Then

```text
q_d=aq_(d-1)+be_d,
E(q_d|F_(d-1))=aq_(d-1),                             (4.7)
```

and

```text
||q_d||_infinity<=b/(1-a),
||q_d||_2^2=b^2(1-a^(2d))/(1-a^2).                   (4.8)
```

For `d<=e`,

```text
<q_d,q_e>=a^(e-d)||q_d||_2^2.                        (4.9)
```

Thus `(q_d)` has the same discounted regression and AR-type direct-limit
geometry as the physical quadratic sequence.  It is weakly null in the
increasing target space and has a nonzero limiting norm.  Its scalar laws
converge, with all moments, to the compactly supported Bernoulli
convolution

```text
b sum_(j=0)^infinity a^j epsilon_j.                  (4.10)
```

The law compactness in (4.10) coexists with Hilbert-space escape.

Choose any

```text
B>=b/(1-a).
```

Then centered clipping does nothing:

```text
q_(d,B)^circ=q_d                                     (4.11)
```

for every `d`.  Hence every uniform-integrability and bounded-core
requirement is satisfied in its strongest possible form.

### Proposition 4.2 (exact intertwiners and persistent soft endpoint)

Let `H_d` be the centered target `L2` space on tracks `k<=d`, and let

```text
J_d:H_(d-1)->H_d
```

be inclusion.  Let `C_d` be the restriction of `C` to those tracks.  Then

```text
C_dJ_d=J_d^(tensor s)C_(d-1),
C_d^*J_d^(tensor s)=J_dC_(d-1)^*.                    (4.12)
```

Moreover

```text
Ce_k=rho^2e_k^(tensor s),
Pe_k=rho^4e_k,                                       (4.13)
```

and the top coefficient is

```text
K_d=<Cq_d,q_d^(tensor s)>
   =rho^2b^r sum_(k=1)^d a^(r(d-k))
   =rho^2b^r(1-a^(rd))/(1-a^r).                      (4.14)
```

Consequently

```text
K_d->rho^2b^r/(1-r^(-r))>0                           (4.15)
```

while the centered posterior has the strict gap (4.4).

For the concrete smallest physical arity `r=5`, with `rho=1/2` and
`b=1`, one has

```text
sup_d||q_d||_infinity<=5/4,
||P||_(L2_0)=1/4,
Pe_k=(1/16)e_k,
lim_dK_d=3125/12496=0.250080025608... .               (4.15a)
```

#### Proof

The old and new primitive tracks are independent, and the conditional
kernel is their product.  Conditional expectation therefore preserves the
old-track subspaces in both directions, which proves (4.12).  Alternatively
both identities follow immediately on the complete Walsh bases.

The character `e_k` uses two primitive coordinates, so (4.3) gives
(4.13).  Hence

```text
Cq_d=rho^2b sum_(k=1)^d a^(d-k)e_k^(tensor s).       (4.16)
```

Expand `q_d^(tensor s)`.  Its scalar product with
`e_k^(tensor s)` vanishes unless all `s` tensor indices equal `k`.
The surviving coefficient is `b^sa^(s(d-k))`.  Multiplication by the
coefficient in (4.16) gives (4.14).  Since `a=r^(-1)`, its limit is
(4.15).  QED.

This example is a direct stress for a proposed singular-value descent.
The endpoint persists not because singular values approach one, but
because a new orthogonal `rho^2` mode is injected at every depth.  Its old
contribution is discounted and its fresh contribution is rebuilt.  This
is exactly the geometry of the physical shell recursion (2.3).

---

## 5. Why the usual compactness arguments stop

The example permits a precise audit of four different meanings of
"compactness."

### 5.1 Scalar-law tightness is not Hilbert compactness

Equation (4.10) gives convergence of compactly supported scalar laws and
uniform convergence of every moment.  Nevertheless `(q_d)` is weakly null
with norm bounded away from zero, so it has no strongly convergent
subsequence in the common direct-limit `L2` space.  Prokhorov compactness
changes the coupling between depths; the posterior acts on the original
coupling.

### 5.2 Finite partitions are compact only pointwise

Compress to functions of

```text
k<=D,       |n|<=N.
```

Every such compression is finite dimensional, and the compressed
posterior is compact.  These projections converge strongly to the
identity on every fixed vector.  They do not converge in operator norm on
the moving shell:

```text
dist(e_d, functions of k<=D)=1       for d>D,         (5.1)
```

and

```text
||P-E_(D,N)PE_(D,N)||>=rho^4         on the pair shell. (5.2)
```

Here `E_(D,N)` denotes the indicated finite-coordinate orthogonal
projection.

On the whole centered space the corresponding lower bound is `rho^2`.
Thus finite-stage or finite-partition compactness supplies no collectively
compact approximation of the moving images.

### 5.3 Martingale convergence has the wrong normalization

The regression (4.7) is discounted.  Rescaling gives a formal martingale

```text
M_d=a^(-d)q_d,
E(M_d|F_(d-1))=M_(d-1),                              (5.3)
```

but

```text
||M_d||_2=a^(-d)||q_d||_2->infinity.                 (5.4)
```

It is neither `L2` bounded nor uniformly integrable.  Doob convergence
therefore does not apply.  The unscaled bounded variables are not a
martingale.  This is also the exact normalization in the physical
identity `J_d^*q_d=r^(-1)q_(d-1)`.

### 5.4 Stationary one-generator covariance is not graph origin

The role systems in Section 4 all carry the same Bernoulli automorphism,
and

```text
CU=U^(tensor s)C.                                    (5.5)
```

Thus ordinary stationarity, mixing marginals, and one-generator
equivariance are present.  What is absent is the finite-stage off-diagonal
graph recursion

```text
eta_(d+1)=lim_m(Gamma_m^(d))_*eta_d,
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i<r),                 (5.6)
```

with every cell arising from one source orbit and with `q_d` the flat
quadratic sum over the `r^d` resulting addresses.  The joining
`lambda_rho` is a stationary joining of Bernoulli shifts, but it is not a
separated off-diagonal self-joining of its marginal: the Bernoulli shift
is mixing of all orders, so those off-diagonal limits are product.

The track filtration simply inserts a fresh parity channel at each depth.
Equations (4.12) show that the forward and adjoint face identities alone
cannot distinguish this insertion from a physical fresh shell.  The
distinguishing information is the same-sequence graph/address tag in
(5.6), precisely the information used by R-499's Hilbert--Schmidt address
budget on the all-two sector.

---

## 6. Registered verdict

The strongest unconditional singular descent from a persistent physical
quadratic endpoint is Theorem 2.1: the standard posterior `A=C^*C` has an
infinite-dimensional essential soft spectral band with the explicit
threshold (0.2).  This is genuine progress beyond saying only that an
ultrapower carries a moving mode.

It is not a hard factor.  Lemma 3.1 identifies two sufficient additions:
long survival under powers of one fixed posterior and collective
precompactness of the input modes.  Neither follows from the physical
hierarchy.  R-448 iteration changes the channel, while the R-468 fresh
shells are orthogonal.

The stationary parity filtration proves the exact negative boundary.  It
satisfies fixed clipping, all scalar-law compactness, exact discounted
face regression, positivity, a strict posterior gap, both face
intertwiners, proper-role privacy, a common mixing Bernoulli time shift,
and a nonzero limiting endpoint.  Therefore no argument using only those
properties can force a norm-one standard vector.

The first missing hypothesis is not another abstract compactness claim.
It is a quantitative consequence of the literal one-`T` off-diagonal
graph/address recursion which prevents a fresh soft singular direction
from being injected coherently at positive density.  Establishing such a
consequence for the remaining positive-density transverse histories would
go beyond the singular-value descent proved here.
