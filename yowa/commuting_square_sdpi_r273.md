# R-273 — Commuting squares, graph-overlap contraction, and the zero/unitary spectral dichotomy

## 0. Outcome

Fix a least possibly failed order

```text
r=s+1>=3
```

and the genuine ordered same-row hierarchy `(eta_d,S_d)` from R-109.  This
note rewrites its response maps as corners of conditional expectations and
separates three levels of structure.

1.  The forward and adjoint face identities make every literal old face a
    **reducing** face for the positive response channel.  Consequently the
    local chi-square/KL strong-data-processing spectrum has the exact block
    recursion

    ```text
    P_d=J_d P_(d-1) J_d^* direct_sum B_d,
    ||C_d||=max(||C_(d-1)||,||B_d||^(1/2)).             (0.1)
    ```

    A soft singular value is copied unchanged.  It is not multiplied by
    going once around a Hamming square.

2.  For several outer faces, the Jones/basic-construction loop has the
    exact positive Schur-complement form

    ```text
    [(R_ac-R_ab R_bc)P]_(a,c)>=0.                      (0.2)
    ```

    It is the Gram matrix of the response vectors after deleting the
    matched face `b`.  Since `P` commutes with every `R_ab`, (0.2) is just
    the ordinary face Gram matrix multiplied, fiber by fiber, by a number
    in `[0,1]`.  The polar part of `C` transports all normalized face angles
    isometrically.  Thus Jones angles do not quantize a soft response.

3.  There is, however, a genuine consequence peculiar to the same-row
    graph overlap.  Put

    ```text
    R_ab^[d]=J_(d+1,a)^*J_(d+1,b)
            =WOT-lim_m U_d^(p_b(m)-p_a(m))            (0.3)
    ```

    on `H_d=L2_0(eta_d)`.  For every target role `i`, the dynamic identities
    give

    ```text
    C_(d,i)R_ab^[d]=(R_ab^[d])^(tensor s)C_(d,i).      (0.4)
    ```

    If `S_(d,i)=supp(C_(d,i)^*C_(d,i))`, polar
    decomposition yields the sharp contraction

    ```text
    ||R_ab^[d]|S_(d,i)|| <= ||R_ab^[d]||^s.            (0.5)
    ```

    Using (0.4) in **all** target orientations is stronger.  If
    `A=|R_ab^[d]|`, the pure top correlation is supported only where all
    `r` spectral values of `A` are zero, or where all are one.  Equivalently,

    ```text
    L_d(f_0,...,f_s)
      =L_d(E_0f_0,...,E_0f_s)+L_d(E_1f_0,...,E_1f_s),  (0.6)
    E_0=1_{0}(A),   E_1=1_{1}(A).                     (0.7)
    ```

    No spectral value strictly between zero and one carries the defect.

The last conclusion is a real origin-sensitive restriction, but its zero
branch is not small.  Twofold mixing gives `R_ab^[0]=0` on the base
centered space.  Interlevel coherence then makes every persistent base
response vector remain in `ker R_ab^[d]` at every depth.  Hence the fixed
nonzero defect initializes (0.5) with value zero, not with a positive
number.  The unitary branch may live entirely in a new top-synergy layer
of `(Omega_d,eta_d,S_d)` and have zero projection to every base coordinate.
Norm one can also be unattained outside the exact `E_1` sector.

Thus the strongest surviving lemma is (0.6).  To close the order step one
would have to prove, from the full unweighted graph recursion rather than
from its fixed overlap operators, that the all-kernel branch cannot persist,
or that a unitary top-synergy branch descends to a fixed base observable.
Neither assertion follows from commuting squares, response minimality,
entropy, or maximal-correlation tensorization.

---

## 1. The commutative von Neumann algebra ledger

Let

```text
M_d=L-infinity(Omega_d,eta_d),
H_d=L2_0(Omega_d,eta_d).
```

Regard `eta_(d+1)` as a joining of its `r` innermost slabs.  For a target
role `i`, let `N_i` be its coordinate algebra and `N_hat(i)` the algebra
of the other `s` slabs.  The proper-marginal theorem identifies

```text
L2_0(N_i)=H_d,
the pure top part of L2(N_hat(i))=H_d^(tensor s).      (1.1)
```

The centered conditional-expectation corner is

```text
C_(d,i):H_d->H_d^(tensor s),
C_(d,i)f=E(f(Z_i)|Z_j, j!=i),                         (1.2)
A_(d,i)=C_(d,i)^*,
P_(d,i)=A_(d,i)C_(d,i).                               (1.3)
```

The range in (1.2) is pure top Hoeffding: pairing it with a tensor having
a constant leg tests a proper role marginal and gives zero.

Inside the ambient `L2(eta_(d+1))`, if `e_i,e_hat(i)` are the orthogonal
conditional-expectation projections onto `N_i,N_hat(i)`, then, after the
identifications (1.1),

```text
C_(d,i)=e_hat(i)e_i,
P_(d,i)=e_i e_hat(i)e_i.                              (1.4)
```

Thus `P_(d,i)` is the usual alternating-projection/Jones corner.  Its
fixed space is exactly the deterministic common factor of one target slab
and its complementary coalition.  A nonzero value strictly below one is
only a nonzero principal angle, not common data.

Let

```text
J_(d,a):H_(d-1)->H_d                                  (1.5)
```

be pullback from newest outer face `a`.  Write
`J_(d,a)^(tensor s)` for the matched face in every remote slab.  The genuine
same-row forward and adjoint identities, valid for every `a` and every
target orientation `i`, are

```text
C_(d,i)J_(d,a)=J_(d,a)^(tensor s)C_(d-1,i),           (1.6)
A_(d,i)J_(d,a)^(tensor s)=J_(d,a)A_(d-1,i).           (1.7)
```

Both equations are needed.  Static face consistency alone gives only a
compression of (1.7).

### Lemma 1.1 (bi-commuting face square)

Put

```text
Q_a=J_(d,a)J_(d,a)^*,
Qhat_a=J_(d,a)^(tensor s)(J_(d,a)^*)^(tensor s).
```

Then

```text
Qhat_a C_(d,i)=C_(d,i)Q_a,
C_(d,i)^*Qhat_a=Q_aC_(d,i)^*,                         (1.8)
P_(d,i)Q_a=Q_aP_(d,i),                                (1.9)
P_(d,i)J_(d,a)=J_(d,a)P_(d-1,i).                     (1.10)
```

#### Proof

Equation (1.6) says that `C Q_a` and `Qhat_a C Q_a` agree.  Taking the
adjoint of (1.7) says that the block from `Q_a^perp` to `Qhat_a` is zero.
Thus `Qhat_a C=CQ_a`; adjointing gives the second formula in (1.8).
Multiplying the two identities gives (1.9), and (1.6)--(1.7) give (1.10)
directly.  QED.

### Corollary 1.2 (exact singular-value recursion)

Use the literal zero face to identify

```text
H_(d-1) subset H_d,
M_d=H_d minus H_(d-1).
```

Then `M_d` reduces `P_(d,i)` and

```text
P_(d,i)=P_(d-1,i) direct_sum B_(d,i),
B_(d,i)=P_(d,i)|M_d.                                  (1.11)
```

Consequently

```text
||C_(d,i)||^2
 =||P_(d,i)||
 =max(||P_(d-1,i)||,||B_(d,i)||).                     (1.12)
```

The spectrum is the union of the two block spectra (with closure in the
infinite direct-limit version).  In particular, if
`P_(0,i)f=p f`, `0<p<1`, then every persistent copy satisfies

```text
P_(d,i)J_[d:1]f=p J_[d:1]f.                           (1.13)
```

There is no `p->p^s` gain along a literal face.

---

## 2. The information-geometric meaning

The Hessian of relative entropy gives exactly the same operator and no
stronger constant.  Let `f in H_d cap L-infinity` be real and take
`|epsilon| ||f||_infinity<1`.  Tilt the target law by

```text
dmu_epsilon=(1+epsilon f)deta_d.                      (2.1)
```

After passing through the target-to-coalition experiment, the remote
density relative to `eta_d^s` is

```text
1+epsilon C_(d,i)f.                                   (2.2)
```

Taylor expansion of `(1+t)log(1+t)` gives

```text
D(mu_epsilon||eta_d)
   =epsilon^2 ||f||_2^2/2+O(epsilon^3||f||_infinity^3),
D((mu_epsilon C)||eta_d^s)
   =epsilon^2 ||C_(d,i)f||_2^2/2
      +O(epsilon^3||C_(d,i)f||_infinity^3).            (2.3)
```

Thus the local KL contraction ratio is the Rayleigh quotient

```text
<P_(d,i)f,f>/||f||_2^2.                               (2.4)
```

Equations (1.11)--(1.13) are therefore also the exact local SDPI
recursion.  An entropy-rate argument gives less: in a zero-entropy process
both finite joining and conditional rates can be zero while the one-time
posterior variance is positive, as in R-253.

Tensorization of an SDPI coefficient applies to independent product
experiments.  The `N` arms in the genuine conditional-replica star are iid
only **conditional on the center**.  Their unconditional full-coalition
law is not a product; indeed it may be singular to the rolewise product
law.  Its Markov operator cannot be replaced by `R^(tensor sN)` with norm
`||R||^(sN)`.  This is the exact point at which the tempting replica
contraction ceases to be type-correct.

---

## 3. Exact Jones loop and why it does not harden

Fix one level and abbreviate

```text
H0=H_(d-1),   H=H_d,
J_a=J_(d,a),
R_ab=J_a^*J_b:H0->H0.                                 (3.1)
```

The block matrix `(R_ab)_(a,b)` is positive.  For a fixed intermediate
face `b`, define

```text
K_ac^[b]=R_ac-R_abR_bc
          =J_a^*(I-Q_b)J_c.                           (3.2)
```

Hence `(K_ac^[b])_(a,c)` is positive: it is the Gram matrix of the vectors
`(I-Q_b)J_a f_a`.

### Theorem 3.1 (response-weighted loop)

For every target orientation `i`,

```text
J_a^*P_(d,i)(I-Q_b)J_c
   =(R_ac-R_abR_bc)P_(d-1,i).                         (3.3)
```

Moreover the block matrix on the right is positive and is exactly the
Gram matrix of

```text
(I-Qhat_b)C_(d,i)J_a f_a.                             (3.4)
```

#### Proof

By Lemma 1.1, `C(I-Q_b)=(I-Qhat_b)C` and `P` commutes
with `Q_b`.  Therefore the Gram matrix of (3.4) has `(a,c)` entry

```text
<f_a,J_a^*C^*(I-Qhat_b)CJ_cf_c>
 =<f_a,J_a^*P(I-Q_b)J_cf_c>.                          (3.5)
```

Use `J_a^*P=P_(d-1,i)J_a^*` and (3.2).  The lower positive channel
commutes with every `R_ac`; this also follows directly by applying
(1.6)--(1.7) to both faces.  This proves (3.3) and positivity.  QED.

Let `C_(d-1,i)=W P_(d-1,i)^(1/2)` be its polar decomposition.  Since
`P_(d-1,i)` commutes with the face-overlap algebra, the response loop in
(3.3) is, in the joint spectral representation, just

```text
p(omega) K^[b](omega),       0<=p(omega)<=1.          (3.6)
```

On the initial space of `P`, `W` is an isometry and carries the face Gram
geometry to the response Gram geometry.  Thus normalized principal angles
are unchanged.  Equation (3.6) can have every soft value; positivity of a
Schur complement supplies no endpoint theorem.

For `r=3`, the fair noisy-parity line gives the finite-dimensional model

```text
C1=1 tensor 1,       Ce=rho e tensor e,
A(1 tensor 1)=1,     A(e tensor e)=rho e,
A(e tensor 1)=A(1 tensor e)=0,                        (3.7)
P1=1,              Pe=rho^2 e.                       (3.8)
```

The multiplication `A` is associative and commutative, `C=A^*` is
coassociative, and the Frobenius identities hold on the basis `{1,e}`.
Only the specialness identity fails: `AC=P` has the arbitrary soft
eigenvalue `rho^2`.  R-232 realizes the corresponding crossing
row/column square by a strictly positive probability law for
`0<|rho|<1/3`, including conditional independence of crossing complete
faces over their common cell.  Hence even the full first commuting square
does not make the Frobenius algebra special.

---

## 4. Which face overlaps are graph-specific

The outer and innermost directions must not be confused.  At level `d+1`,
the cochannel `C_(d,i)` uses the proper-product **innermost** slabs.  The
outer face maps

```text
J_(d+1,a):H_d->H_(d+1)                                (4.1)
```

come from the newest graph direction.  Complete outer faces need not be
independent as systems, because the diagonal system
`(Omega_d,eta_d,S_d)` need not be mixing.  Their overlap is

```text
R_ab^[d]
 =J_(d+1,a)^*J_(d+1,b)
 =WOT-lim_m U_d^(p_b(m)-p_a(m)).                      (4.2)
```

It can be nonzero on top-synergy functions of `Omega_d`.  On every
centered one-cell coordinate factor it is zero, since conditioning to that
factor reduces (4.2) to an escaping power of the original mixing `T`.

The same-row recursion and both channel orientations give, on the precise
domains

```text
C_(d,i):H_d->H_d^(tensor s),
R_ab^[d]:H_d->H_d,                                    (4.3)
```

the identities

```text
C_(d,i)R_ab^[d]=(R_ab^[d])^(tensor s)C_(d,i),         (4.4)
A_(d,i)(R_ab^[d])^(tensor s)=R_ab^[d]A_(d,i).         (4.5)
```

The formula with adjoints is obtained by replacing `(a,b)` by `(b,a)`.
Consequently

```text
P_(d,i)R_ab^[d]=R_ab^[d]P_(d,i).                     (4.6)
```

Interlevel graph coherence is

```text
R_ab^[d]J_(d,c)=J_(d,c)R_ab^[d-1].                   (4.7)
```

At finite graph stage the powers satisfy the same-index cocycle

```text
U^(p_b-p_a)U^(p_c-p_b)=U^(p_c-p_a),                  (4.8)
```

but (4.8) does not pass to products of weak limits.  The exact residual is
`J_a^*(I-J_bJ_b^*)J_c`, as in (3.2).

---

## 5. The graph-overlap contraction

The following is the first conclusion here which is not a consequence of
an arbitrary static commuting square.

### Theorem 5.1 (visible-overlap contraction)

Let `R` be any `R_ab^[d]`, or any finite product of the commuting cross
operators at level `d`.  Put

```text
P=P_(d,i),        S=supp P=1_(0,infinity)(P).         (5.1)
```

Then `S` reduces `R` and

```text
||R S||<=||R||^s.                                    (5.2)
```

If `ker C_(d,i)={0}`, then

```text
||R||<=||R||^s,                                      (5.3)
```

so `R=0` or `||R||=1`.

#### Proof

The identities (4.4)--(4.6) also hold for products.  Write the polar
decomposition

```text
C_(d,i)=W P^(1/2).                                    (5.4)
```

Here `W` is an isometry on `SH_d`.  Since `P^(1/2)` commutes with `R`,
(4.4) gives on the dense range of `P^(1/2)` in `SH_d`

```text
W R S=R^(tensor s)W.                                 (5.5)
```

Therefore

```text
||RS||=||WRS||<=||R^(tensor s)||=||R||^s.            (5.6)
```

If `C` is injective, `S=I`; since `0<=||R||<=1`, (5.3) has only the
stated alternatives.  QED.

This theorem uses the fixed boundary operator `R` in (4.2).  It does not
assert norm convergence of the moving graph powers, and it does not glue
the singular graph layer to the boundary Hilbert space.

### 5.1 Exact all-depth iteration

Fix `a!=b` and one target role, and put

```text
q_d=||R_ab^[d]||,
v_d=||R_ab^[d]|S_(d,i)||.                             (5.7)
```

Equations (1.10) and (4.7) imply

```text
J_(d,c)S_(d-1,i) subset S_(d,i),
q_(d-1)<=q_d,
v_(d-1)<=v_d.                                        (5.8)
```

Theorem 5.1 gives

```text
v_d<=q_d^s.                                          (5.9)
```

These are the complete scalar consequences:

```text
v_(d-1)<=v_d<=q_d^s,       q_(d-1)<=q_d.             (5.10)
```

There is no licensed inequality `q_d<=v_d` or `q_d<=v_(d+1)`.
Consequently one cannot iterate roots to obtain
`q_d>=c^(1/s^d)` from the original defect.

Indeed, at the base level twofold mixing gives

```text
R_ab^[0]=0 on H_0.                                   (5.11)
```

For every composite face word `w`, (4.7) gives

```text
R_ab^[d]K_w f=K_wR_ab^[0]f=0.                        (5.12)
```

Thus every fixed base response vector, although it has nonzero and exactly
conserved channel energy, lies in the zero-overlap sector at every depth.
The iteration starts with `v_0=0` on the actual persistent witness.

Response minimality does not repair (5.10).  It says that the algebra
generated by `Ran A_(d,i)` is the whole target algebra; it does not say
that the **linear** closure of `Ran A_(d,i)` is all of `H_d`, equivalently
that `C_(d,i)` is injective.

Here is a finite exact stress for that inference.  On three equiprobable
points take orthonormal centered functions

```text
g=sqrt(3/2)(-1,0,1),
h=(1,-2,1)/sqrt(2).                                   (5.13)
```

For `0<q<=1/4`, put

```text
Rf=E f+q^s<f,g>g+q<f,h>h.                            (5.14)
```

Its kernel density relative to the uniform law is

```text
1+q^s g(x)g(y)+q h(x)h(y)>0,                         (5.15)
```

so `R` is a self-adjoint Markov contraction with centered norm `q`.
For sufficiently small nonzero `theta`, the proper-product joining with
density

```text
1+theta g(x_0) product_(j=1)^s h(x_j)                (5.16)
```

has cochannel

```text
Cf=theta<f,g> h^(tensor s),                           (5.17)
```

and satisfies

```text
CR=R^(tensor s)C.                                    (5.18)
```

The response map generates the whole three-point algebra because `g` is
injective, while `supp(C^*C)=span{g}` is one-dimensional and

```text
||R|supp(C^*C)||=q^s.                                (5.19)
```

Thus (5.2) is sharp and algebraic response minimality cannot replace
linear completeness.  This example audits one target orientation; it is
not claimed to satisfy the homogeneous all-role graph package.

---

## 6. All target orientations: the zero/unitary theorem

The common joining supplies more than the single norm inequality.  Let
`R=R_ab^[d]` and

```text
A=|R|=(R^*R)^(1/2),
E(B)=1_B(A),       B subset [0,1] Borel.              (6.1)
```

Since (4.4) holds for `R` and `R^*`, functional calculus gives, for every
target role `i`,

```text
C_(d,i)A=A^(tensor s)C_(d,i).                         (6.2)
```

Let

```text
L_d(f_0,...,f_s)=int product_(i=0)^s f_i(z_i)deta_(d+1)
```

with the harmless conjugations inserted according to the Hilbert inner
product convention.  Proper-product marginals give the bound

```text
|L_d(f_0,...,f_s)|<=product_i||f_i||_2.               (6.3)
```

### Theorem 6.1 (spectral endpoint support)

Put

```text
E_0=E({0}),       E_1=E({1}).                         (6.4)
```

Then, for all `f_i in H_d`,

```text
L_d(f_0,...,f_s)
 =L_d(E_0f_0,...,E_0f_s)
  +L_d(E_1f_0,...,E_1f_s).                           (6.5)
```

In particular, if `ker R={0}` and `R` has no unitary spectral subspace,
then `L_d=0` and the `r`-joining is product.

#### Proof

Equation (6.2) implies the spectral intertwining

```text
C_(d,i)E(B)=E_(A^(tensor s))(B)C_(d,i).               (6.6)
```

Suppose `f_j in E(B_j)H_d`.  The elementary tensor of the remote functions
lies in the spectral subspace of `A^(tensor s)` whose spectrum is contained
in

```text
product_(j!=i) B_j={product_(j!=i)x_j:x_j in B_j}.    (6.7)
```

Consequently the correlation vanishes whenever, for some `i`,

```text
B_i intersection product_(j!=i)B_j=emptyset.          (6.8)
```

The simultaneous scalar equations behind (6.8) are

```text
x_i=product_(j!=i)x_j,       i=0,...,s,               (6.9)
0<=x_i<=1.
```

If one `x_i` is zero, (6.9) makes all of them zero.  If none is zero, put
`P=product_i x_i`.  Then `x_i^2=P` for every `i`, so all `x_i=t>0` and

```text
t=t^s.
```

Since `s>=2`, this gives `t=1`.  Thus the solution set of (6.9) consists
of exactly

```text
(0,...,0),       (1,...,1).                           (6.10)
```

Partition `[0,1]` into sufficiently short intervals.  Every product cell
whose closure stays away from the two points in (6.10) has, after refining
the partition if necessary, one index satisfying (6.8): this follows from
compactness and continuity of
`max_i|x_i-product_(j!=i)x_j|`.  Expanding every `f_i` into its spectral
pieces therefore leaves only the cell in which all spectral values are
near zero and the cell in which all are near one.  Let the mesh and the two
endpoint neighborhoods shrink.  Strong continuity of spectral projections
and (6.3) give exactly (6.5).  QED.

The unitary sector in (6.5) is an attained sector: on `E_1H_d`, the normal
contraction `R` is unitary.  Since `R` is the weak limit of the powers in
(4.2), weak convergence plus equality of norms makes those powers converge
strongly on each fixed vector in `E_1H_d`.  This produces rigidity in the
diagonal joining system `S_d`, but not automatically in the original base
system `T`; the entire sector can be a new full-face synergy component with
zero conditional expectation to every cell factor.

If `||R||=1` but `E_1=0`, norm one is unattained and Theorem 6.1 puts the
defect in `ker R`.  The shifted-level Bernoulli kernel of R-096/R-151 has
precisely this general geometry: strict layer coefficients tend to one,
there is no fixed vector, and approximate maximizers escape through
orthogonal layers.  Hence `q_d=1` alone cannot be promoted to a
multiplicative-domain vector.

### Corollary 6.2 (joint endpoint signatures)

Let `R_1,...,R_M` be the distinct cross-face operators at level `d`, with
adjoint pairs counted once, and put `A_t=|R_t|`.  These positive operators
commute because all the `R_t` belong to the abelian algebra `W^*(U_d)`.
For `sigma in {0,1}^M`, define the joint projection

```text
E_sigma=product_(t:sigma_t=0)1_{0}(A_t)
        product_(t:sigma_t=1)1_{1}(A_t).              (6.11)
```

Then

```text
L_d(f_0,...,f_s)
 =sum_(sigma in {0,1}^M)
       L_d(E_sigma f_0,...,E_sigma f_s).              (6.12)
```

#### Proof

Apply Theorem 6.1 successively to `R_1,...,R_M`.  Every spectral projection
used at one step commutes with all the others.  The intertwining (6.2) also
holds after localization by the projections already chosen.  At step `t`,
all mixed choices of the `0` and `1` sectors among the `r` roles vanish.
After the finite iteration, the same signature `sigma` therefore occurs in
every role, which is exactly (6.12).  QED.

Thus the fixed-overlap package reduces the defect to finitely many common
binary signatures: each overlap is either zero on all roles or unitary on
all roles.  The all-zero signature contains every persistent base
coordinate by (5.12), so the joint refinement still does not exclude the
kernel branch.

---

## 7. Mandatory adversarial models

### 7.1 Noisy parity and the positive soft plane

For the fair noisy-parity law

```text
2^(-r)(1+rho product_i x_i),       0<|rho|<1,         (7.1)
```

the source is response-minimal and

```text
Ce=rho e^(tensor s),       Pe=rho^2e.                 (7.2)
```

All ordinary broadcast-tree compositions remain soft and have coefficient
`rho` raised to the number of internal vertices.  For `r=3`, R-232's
strictly positive `3 by 3` plane satisfies the complete crossing
conditional-independence square and both adjoint identities while retaining
(7.2).  It disproves every endpoint argument using only one finite
commuting square or a finite Jones loop.

### 7.2 The hard tensor hierarchy

R-249's Haar law on `W^(tensor d)` with exposed iid biased signs satisfies
all static slabs, stars, face reductions, axis symmetries, and every depth.
Its hard parity coordinate lies in the unitary sector of Theorem 6.1.  A
soft scalar observable can have an arbitrary nonzero correlation with that
sector without itself being measurable from one coalition sample.  Thus a
soft scalar Rayleigh quotient does not exclude an underlying `E_1` carrier.

Take independent copies of the R-249 spatial field at every time and let
the time shift act.  Each depth system is Bernoulli mixing, every
`R_ab^[d]` between independent complete outer faces is zero, and all fixed
channel/overlap equations (1.6)--(1.10), (4.4)--(4.7) hold.  Nevertheless
the next prescribed spatial law is not the off-diagonal cluster of the
preceding temporal system: mixing makes that cluster product.  This is an
explicit all-depth stress showing that the fixed commuting-square plus
WOT-overlap package is weaker than

```text
eta_(d+1)=lim_m (Id,S_d^p_1(m),...,S_d^p_s(m))_*eta_d.
                                                               (7.3)
```

It is not a graph-compatible counterexample; satisfying (7.3) as well
would be the original problem.

### 7.3 No strict angle and no attained maximizer

In R-151's stationary track tower, choose independent noisy-parity tracks
with `0<rho_j<1` and `rho_j->1`.  The old-track factor reduces every
channel exactly, no finite layer has a deterministic common factor, but

```text
P u_j=rho_j^2u_j,
||P||_(centered)=1,
ker(I-P)={0}.                                         (7.4)
```

This is an actual projective tower of stationary mixing private joinings.
It is not the same-row graph tower.  It shows that a positive lower angle,
compactness, a trace bound, or norm attainment cannot be inserted into
(5.10).

### 7.4 Zero entropy and response minimality

R-253 shows that every finite posterior square and finite conditional-
replica grid over a zero-entropy source has entropy zero automatically.
The complete-slab posterior variance of a persistent cell is exactly
conserved by (1.13).  Countably many fresh arms recover the response
parameter, but their full role law is singular to product.  Hence entropy
rate supplies `0=0`, and the tail decoder does not change the one-row
operator `P`.

The three-state model (5.13)--(5.19) separately shows that even finite
response minimality is algebraic rather than linear.  The two adversaries
cover the two unjustified upgrades most often used in an SDPI proof.

---

## 8. The R-256 no-gluing audit

The polar isometry `W` in Theorem 5.1 lives entirely in the fixed limiting
joining Hilbert spaces.  It is legitimate to combine it with the fixed
boundary overlap `R_ab^[d]`.  Since `C_(d,i)` also intertwines the diagonal
actions,

```text
W U_d^n=(U_d^n)^(tensor s)W                           (8.1)
```

on the initial space for every fixed `n`.  Compressing the weak limit of
(8.1) gives (5.5).

What one may not do is regard `W` as an adjointable limit of the finite
graph-to-boundary maps, transpose it across the singular graph joining, or
deduce strong convergence of the moving powers.  R-256 proves that any
equivariant Hilbert gluing which sees the transient nonproduct boundary
would force that boundary vector to be zero.  Equations (5.5) and (8.1)
avoid this contradiction precisely because they start after the first
directional limit and act only on `supp P`.

Accordingly, (6.5) cannot be transported back to the diagonal graph layer
without an additional uniform or adjointable spatialization theorem.  Such
a theorem would already be an order-reduction result, not a standard fact
about conditional expectations.

---

## 9. Exact frontier and theorem-strength classification

The strongest rigorous lemma in this branch is Theorem 6.1:

```text
for every fixed graph overlap R_ab^[d],
the top defect is carried only by ker R_ab^[d]
or by its attained unitary sector.                    (9.1)
```

It is stronger than pairwise-independent joining language and stronger
than a generic commuting-square identity.  It uses the same-row
factorization (4.4) in every target orientation.

The two remaining alternatives are exact.

1. **All-kernel branch.**  This branch already contains every persistent
   base witness by (5.11)--(5.12).  Excluding it would require an identity
   involving the moving graph maps before the weak limit, or a common-scale
   compatibility not encoded by the fixed `R_ab`.
2. **Unitary synergy branch.**  It gives strong rigidity only in the
   diagonal joining system `S_d`.  Descending a nonzero vector from this
   new full-face layer to a fixed observable of `(X,T)` is an unproved
   finite-layer descent theorem.  Face projection can be exactly zero.

Either exclusion, if proved for every hypothetical least failed order,
would materially advance the full conjecture.  At present each is of
order-reduction theorem strength.  No assumption of finite state, entropy,
rank, compactness, spectral simplicity, or a uniform mixing rate has been
made in the valid statements above.

## 10. Quantifier and circularity audit

1. `R_ab^[d]` is a fixed WOT limit after depth `d` has been constructed.
   No product of moving weak limits is replaced by the weak limit of the
   product.
2. All domain/codomain indices are explicit in (4.3).  The proper-product
   slabs defining `C_(d,i)` are innermost; the possibly dependent complete
   faces defining `R_ab^[d]` are newest outer faces.
3. The adjoint identity is used to prove reduction and to pass from `R` to
   `|R|`.  Forward consistency alone is insufficient.
4. The spectral proof uses bounded spectral projections and the continuous
   estimate (6.3), not a Hilbert-Schmidt kernel or an eigenbasis.
5. `||R||=1` is never called an eigenvalue.  The exact unitary carrier is
   `E_1H_d`; it may be zero.
6. Response minimality is not replaced by injectivity of `C`; (5.13)--
   (5.19) separates the two notions explicitly.
7. The R-249 temporal lift and the stationary track tower are stresses for
   the operator package, not claimed graph recursions or counterexamples.
8. No conclusion is drawn from entropy rate in a zero-entropy system.
9. The branch proves no restricted-configuration mixing statement and
   makes no claim of completing the order-`r` step.
