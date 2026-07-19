# Independent audit of R-628: orientations, Hankel positivity, and envelope stress

## 0. Verdict and scope

The operator theorem in Section 4 of
`reversible_reflection_transfer_r628.md` is correct.  With conventions made
explicit, every displayed orientation can be derived without changing a
power.  In fact weak mixing in Theorem 4.1 may be weakened to ergodicity of
`T^2`.

The literal two-chirality fold does not become Hilbert-positive after a
tensor square, a conditional square, a cyclic completion, a completely
positive amplification, a countable Cartesian identification, or passage
to the reflection-even sector.  The strongest new stress below is dynamic,
not merely a static XOR table: on a Bernoulli shift there is a self-adjoint
Markov reverse intertwiner whose time-zero product character has a strictly
positive square, while its two-time Hankel minor has determinant `-theta^4`.
Thus the square is Toeplitz-positive but not reverse/Hankel-positive.

The audit also records an envelope-independent factor lemma.  In *any*
weakly mixing reversible envelope retaining `T` as a factor, the coupling of
that factor with its reflected copy is either Hilbert-indefinite or (if it is
reflection-positive) product.  Independent ballast and a different choice
of reversible envelope cannot supply a nontrivial positive diagonal.

No order descent is asserted here.  The probability stresses are not claimed
to be off-diagonal clusters of one transformation; each is used only against
the exact intermediate implication stated beside it.

## 1. Exact orientation ledger

Use the inner product linear in its first variable and put

```text
U f = f o T.
```

On `Z=X x X`, let `S=T x T^{-1}` and let `W` be its Koopman unitary.  Then

```text
W = U tensor U^{-1}.
```

For the coordinate flip `J(x,y)=(y,x)` and `R_c=S^c J`, direct composition
gives

```text
J S J = S^{-1},
R_c(x,y)=(T^c y,T^{-c}x),
R_c^2=I,
R_c S R_c=S^{-1}.                                      (1.1)
```

Consequently, if `F_n(x,y)=prod_i f_i(T^{-n_i}x)`, then

```text
Theta_(2c) F_n(x,y)
  = prod_i overline(f_i(T^(2c-n_i)y)),
int F_n Theta_(2c)F_n dmu^2 = |C(n)|^2.                (1.2)
```

The second identity follows by the single common change of variable
`z=T^(2c)y`.  In the `S`-correlation the second block therefore really has
times `2c-n_i`, not `n_i-2c`.

Now let `rho` be invariant under `T x T^{-1}` and define

```text
<Kf,g> = int f(x) overline(g(y)) drho.
```

Invariance, applied using `(T x T^{-1})^{-1}`, gives

```text
<KUf,g> = <Kf,Ug> = <U^{-1}Kf,g>,
KU=U^{-1}K.                                             (1.3)
```

This fixes the convention left implicit in Corollary 4.2.  Swap symmetry is
exactly `K=K*`.

### Lemma 1.1 (audited positive reverse rigidity)

Let `U` be unitary, let `Fix(U^2)=C1`, and suppose that the bounded operator
`K` satisfies

```text
K=K*,  K>=0,  KU=U^{-1}K.
```

Then `ran(K) subset C1`.  If also `K1=1`, then `K=Pi`.

#### Proof

From the reverse equation,

```text
UK=KU^{-1},
K^2 U=K U^{-1}K=U K^2.                                 (1.4)
```

Thus `K^2` belongs to the commutant of `U`.  Since `K>=0`, the *unique*
positive square root of `K^2` is `K`; continuous functional calculus in the
commutant gives `KU=UK`.  Comparing with the reverse equation gives
`U^2K=K`, so the range is in `Fix(U^2)`.  Finally self-adjointness and
`K1=1` give `<Kf,1>=<f,1>`.  This proves `K=Pi`.  QED

Weak mixing implies `Fix(U^2)=C1`, so the theorem in R-628 follows.  Notice
that neither order-positivity nor complete positivity can replace `K>=0` in
this proof.

### Finite exact orientation model

Let `U` be the cyclic permutation of three points and `R` the reflection
fixing one point.  Then

```text
RU=U^{-1}R,  R=R*,  R1=1,
```

but `R` has a negative eigenvalue.  Every real self-adjoint reverse Markov
matrix has the Hankel-circulant form

```text
[a b c]
[b c a],       a+b+c=1.                                  (1.5)
[c a b]
```

The constant eigenvalue is one and the other two eigenvalues sum to zero.
Hence positivity forces both to vanish, and (1.5) is `Pi`.  This finite
calculation checks both the orientation and every algebraic step of Lemma
1.1 in a model with `Fix(U^2)=C1`.

## 2. What the fold actually needs

Let `lambda` be an `r`-fold PI joining and split the roles into two nonempty
proper sets `I,J`.  To obtain the two off-diagonal chirality entries one must
use two independent copies of `lambda`, one in the `x` coordinates and one
in the `y` coordinates, and then flip all `J` roles.  The law

```text
(lambda_x tensor lambda_y) after the J-block flip          (2.1)
```

is invariant under `S^I x (S^J)^{-1}`.  In contrast,
`lambda_x tensor mu_y^r` supplies only one directed entry.  To speak of a
self-adjoint compression one must additionally:

1. identify the two block systems (for unequal blocks, countably many dummy
   product copies give a coordinatewise identification), and
2. symmetrize the coupling with its transpose.

For real readers whose transpose does not cancel the coefficient, the top
compression, after normalization, is

```text
[0       rho]
[rho       0].                                             (2.2)
```

Thus Section 5 has the right mechanism, but (2.2) is conditional on these
identifications; it is not literally the compression of (5.1) alone.
Role homogenization is not needed for the obstruction: the following lemma
works for any two top readers that have been placed in the two sectors.

### Lemma 2.1 (zero diagonal kills every positive completion)

If `A>=0` and `<Ae_i,e_i>=0`, then `A e_i=0`.  Consequently, for any family
`(e_i)`, a positive operator whose compression has zero diagonal on all
`e_i` has every entry `<Ae_i,e_j>` equal to zero.

Indeed `||A^(1/2)e_i||^2=0`.  This proves at once that unequal splits,
finitely or countably many chirality sectors, dummy roles, and cyclic
symmetrization cannot turn a surviving cross coefficient with proper-face
zero diagonals into a positive compression.

For three sectors the elementary order-positive stress is already

```text
       [0 1 1]
A_3 = 1/2 [1 0 1],                                        (2.3)
       [1 1 0]
```

whose eigenvalues are `1,-1/2,-1/2`.  More generally, a nonzero finite
Hermitian zero-diagonal matrix has trace zero and therefore cannot be
positive.  Lemma 2.1 is the countable version and does not require a trace.

## 3. A dynamic Bernoulli stress for the tensor-square proposal

This section tests the most plausible escape from (2.2): use both chiral
copies at once.  The product top character then has positive eigenvalue
`rho^2` at time zero.  The missing issue is positivity on its full dynamical
cyclic subspace.

Let `(Omega,beta,V)` be the fair two-symbol Bernoulli shift.  Write `xi_j`
for its coordinate signs.  For `0<theta<1`, let `N_theta` be independent
binary noise on every coordinate.  On Walsh characters,

```text
N_theta chi_F = theta^|F| chi_F.                            (3.1)
```

Thus `N_theta` is self-adjoint, Hilbert-positive, Markov, and commutes with
`V`.  On `Omega^2` put

```text
W=V tensor V^{-1},
F(g tensor h)=h tensor g,
K=F (N_theta tensor N_theta).                               (3.2)
```

All three operators in (3.2) are realized by genuine probability kernels.
The two copies of the coordinatewise noise are independent and `F` swaps
the outputs.  Since `F W=W^{-1}F`, while `N_theta tensor N_theta` commutes
with `W` and `F`,

```text
K=K*,  K1=1,  K is Markov and CP,
KW=W^{-1}K.                                                 (3.3)
```

The system `W` is Bernoulli up to taking the product with its inverse, hence
mixing of all orders.  Nevertheless `K` is Hilbert-indefinite.  On the two
singleton characters its matrix is

```text
theta [0 1]
      [1 0],                                                (3.4)
```

while their product character has the positive eigenvalue `theta^2`.

The latter fact does not give positivity on the cyclic span.  Put

```text
f=xi_0+xi_1,  u=f tensor f,
c(k)=<f,V^k f>.
```

Independence gives

```text
c(0)=2,  c(1)=1,  c(k)=0 for |k|>=2.                        (3.5)
```

Because `N_theta f=theta f`, equations (3.2) give, for all integers `m,n`,

```text
<K W^n u,W^m u> = theta^2 c(n+m)^2.                         (3.6)
```

The indices enter through their **sum**, as they must for every reverse
intertwiner.  On the orbit indices `0,1`, (3.6) is

```text
theta^2 [4 1]
        [1 0],                                              (3.7)
```

with determinant `-theta^4`; the vector `(1,-3)` has quadratic value
`-2 theta^2`.  Thus even the cyclic span generated by the positive product
character contains a negative direction.

This example is also the temporal lift of the finite pure-top sign stress.
For an `r=2k` one-time law

```text
2^(-r)(1+theta product_i z_i),                              (3.8)
```

let `A` and `B` be the products over the two `k`-blocks.  They are fair
signs with `E(AB)=theta`; all proper role marginals are product.  Two
independent chiral copies followed by the block flip induce exactly (3.4)
on the two top characters.  Taking (3.8) independently at every time gives
an all-orders-mixing finite-alphabet process realizing (3.3)--(3.7) on its
top block factors.

The example does not claim graph-origin from one `T`.  It refutes the exact
proposed inference

```text
stationarity + all-order temporal mixing + proper role faces
+ a positive time-zero tensor square
    => Hilbert positivity of the reverse cyclic channel.    (3.9)
```

## 4. Toeplitz positivity is not Hankel positivity

Formula (3.6) isolates the general orientation obstruction.  For a unitary
orbit, correlation squares automatically give Toeplitz kernels

```text
[ |c(n-m)|^2 ]_(m,n) >=0                                   (4.1)
```

by the Schur product theorem.  A reverse channel instead requires the
Hankel kernel

```text
[ b(n+m) ]_(m,n) >=0.                                      (4.2)
```

Entrywise nonnegativity of `b`, positive definiteness of `b(n-m)`, and a
positive value `b(0)` do not imply (4.2); (3.5)--(3.7) are a genuine
Bernoulli counterexample.  Therefore homogeneous Fourier squaring and a
Schur/Gram completion change the orientation unless they prove a new
Hankel theorem special to one-`T` off-diagonal limits.

For any self-adjoint reverse operator `K`, the same distinction is visible
algebraically:

```text
K^2 U=U K^2.                                                (4.3)
```

Thus `K^2`, `K*K`, a conditional replica square, and `|K|` are positive
**forward** channels.  They cannot be inserted into Lemma 1.1.  In the
Bernoulli model, `K^2=N_theta^2 tensor N_theta^2` is nontrivial and positive,
which is perfectly compatible with mixing.

## 5. Audit of the other positivity mechanisms

### 5.1 Conditional squares and Gram completions

More generally, if a channel `B:H_1 -> H_2` satisfies

```text
B U_1=U_2^{-1}B,
```

then `B*B` commutes with `U_1`.  Gluing two conditional replicas along the
opposite block constructs precisely such a forward Gram channel.  The
finite pure-top model records the change as

```text
theta [0 1]^2 = theta^2 I.                                 (5.1)
      [1 0]
```

The signal survives, but the reverse equation does not.

### 5.2 Cyclic three-or-more block completions

Proper-product faces put zero energy on every same-sector top vector.  By
Lemma 2.1, no nonzero edge between such vectors is compatible with PSD,
irrespective of the number of blocks.  The stochastic matrix (2.3) is an
explicit finite probability stress against the idea that averaging more
orientations eventually becomes Hilbert-positive.

### 5.3 Complete positivity and standard-form cones

Every classical Markov kernel is completely positive as a map between
commutative von Neumann algebras.  The kernel in (3.2) is even symmetric and
CP, yet (3.4) and (3.7) give negative Hilbert directions.  Tensoring it with
an identity or any other CP channel preserves the negative vector by
tensoring that vector with `1`.

The standard block completion

```text
D=[ |K|  K ] >=0                                           (5.2)
  [  K  |K|]
```

does not repair the dynamics.  Here `|K|` is a forward intertwiner, whereas
the off-diagonal entries are reverse intertwiners.  A finite orientation tag
that swaps these two types has a nontrivial finite periodic factor and hence
is not mixing.  An independent mixing tag leaves the negative vector
unchanged.  Any genuinely mixing replacement that did make (5.2) a positive
reverse channel would already contradict Lemma 1.1, so it must lose either
the reverse equation or the defect.

### 5.4 Reflection-even restriction

The flip-positive sector does make (3.4) positive, but it is not invariant
under `W`.  Indeed

```text
F W=W^{-1}F.                                                (5.3)
```

For the flip-even vector `u=f tensor f` above,

```text
||Wu-W^{-1}u||^2=8,                                        (5.4)
```

because `||u||^2=4` and `<Wu,W^{-1}u>=c(2)^2=0`.  Compressing
`W` to the even sector therefore gives a contraction, not the unitary to
which reverse rigidity applies.  Adding the odd sector restores unitarity
and restores the negative direction (3.7).

### 5.5 Countable Cartesian identification

Let `L` be any Markov channel and identify a finite folded channel inside a
countable product.  If `v` is a negative vector for `K`, then

```text
< (K tensor L)(v tensor 1),v tensor 1>
   =<Kv,v> ||1||^2<0.                                      (5.5)
```

Coordinate reindexing is unitary and cannot alter this sign.  Countable
products correctly identify unequal Cartesian powers, but do not complete
the missing diagonal.

### 5.6 Finite or infinite tag Gram completions

A natural PSD dilation starts from an ordinary channel `A` and forms

```text
G_A = [ A* A  A* ] = [A,I]* [A,I] >=0.                     (5.6)
      [   A    I ]
```

Let a deterministic two-tag evolution have the general block form

```text
W_(a,b)=[  0   U^a].                                       (5.7)
          [U^b   0 ]
```

Then `W_(a,b)^2=diag(U^(a+b),U^(a+b))`, and direct multiplication shows that
`G_A W_(a,b)=W_(a,b)^(-1)G_A` would require

```text
A* U^b       = U^(-b) A,
A* A U^a     = U^(-b),
U^b           = U^(-a) A* A,
A U^a         = U^(-a) A*.                                 (5.8)
```

Thus the PSD block completion does not automatically have the reverse
orientation.  For the factor-preserving tag swap `a=b=1`, an ordinary
self-adjoint channel `A` commuting with `U` would in particular have to
satisfy `A^2=U^{-2}`, which fails for every nonunitary mixing channel.

There is a representation-free reason.  The algebra in Lemma 1.1, before
using ergodicity, proves

```text
G>=0 and GW=W^{-1}G  =>  W^2 G=G.                           (5.9)
```

If `a+b` is nonzero and `U` is weakly mixing, (5.9) puts the range of `G` in
the two-dimensional space of functions constant in the base coordinate.
It therefore kills every centered base defect.  If `a+b=0`, then
`W_(a,b)^2=I`: the tag has absorbed the chirality by cancelling all base
evolution over two steps, but the resulting system is period two and is not
even weakly mixing.  For example,

```text
W_c=[0 U;U^{-1} 0],
G_c=(I+epsilon W_c)/(1+epsilon),  0<epsilon<1,              (5.10)
```

is a nontrivial Hilbert-positive Markov reverse channel.  It causes no
contradiction precisely because `Fix(W_c^2)` is the whole space.

The same no-go does not depend on a finite tag.  Suppose an arbitrary
extension unitary `W` retains a factor subspace `H_X`, with
`W|H_X=U` and `Fix(U^2)=C1`.  If `G>=0` is reverse for `W`, then for centered
`f,g in H_X`,

```text
<Gf,g>=0.                                                   (5.11)
```

Indeed (5.9) puts `Gf` in `Fix(W^2)`.  The orthogonal projection onto the
factor subspace commutes with `W^2`, so the projection of `Gf` belongs to
`Fix(U^2)=C1` and is orthogonal to `g`.  Hence even an infinite or nonmixing
tag cannot hide the negative sector while retaining a nonzero compression
on the original mixing factor.  It may create a large `Fix(W^2)` outside the
factor, but that space is invisible to centered factor readers.

Finally, an exact two-sector grading in a probability-preserving mixing tag
is itself impossible.  If multiplication by a sign `Gamma` satisfies
`Gamma W=-W Gamma`, then applying this identity to `1` gives the nonconstant
eigenfunction `W(Gamma 1)=-Gamma 1`.  Thus a literal tag swap imports an
eigenvalue `-1`; replacing it by a mixing infinite tag destroys the closed
two-by-two block equations (5.8).

## 6. Every reversible envelope retaining T faces the same dichotomy

The rank-one calculation in R-628 is not special to the product envelope.

### Proposition 6.1 (reflected-factor dichotomy)

Let `(Z,nu,S)` be weakly mixing, let `R` be a measure-preserving involution
with `RSR=S^{-1}`, and let `pi:(Z,S)->(X,T)` be a factor map.  Define

```text
rho=(pi,pi o R)_*nu.                                       (6.1)
```

Then `rho` is a swap-symmetric joining invariant under `T x T^{-1}`.  If

```text
int f(pi z) overline(f(pi Rz)) dnu(z)>=0                    (6.2)
```

for every `f`, then `rho=mu tensor mu`.  Equivalently, the OS form on the
retained factor algebra is rank one.

#### Proof

The factor identity and `RS=S^{-1}R` show that under `S`, the two coordinates
in (6.1) evolve by `T` and `T^{-1}`.  Applying `R` to `z` swaps them, proving
swap symmetry.  Condition (6.2) is precisely Hilbert positivity of the
Markov operator of `rho`.  A factor of a weakly mixing system is weakly
mixing, so Lemma 1.1 gives the product joining.  QED

Thus a different reversible mixing envelope can couple the retained factor
to its reverse only in one of two ways:

* the coupling is reflection-positive and then is product, or
* it is nonproduct and already has a negative Hilbert direction.

Adding `R x R^{-1}` Bernoulli ballast to `T x T^{-1}`, changing the number of
independent reverse copies, or using an isomorphic countable product does not
alter this dichotomy.

## 7. Quantifier and provenance audit

1. Proposition 1.1 of R-628 handles arbitrary signed tuples correctly.
   Rectangle approximation is uniform because symmetric-difference error is
   invariant under every power.
2. The choice `c_m>3(1+max_i|n_i(m)|)+m` makes every cross difference in the
   `2r`-row diverge.  It proves a `2r`-point square, not an `r`-point limit.
3. Lemma 1.1 is an endpoint for a *positive reverse* channel, not a theorem
   that every reverse Markov channel is positive.
4. The two-copy fold, tensor square, and all stresses above take only one
   ordinary weak limit; no iterated-limit interchange is hidden.
5. The Bernoulli and finite parity laws are realizable probability models,
   but they are deliberately not promoted to off-diagonal limits of one
   mixing automorphism.  They reject only static, CP, stationary, or
   all-orders-mixing intermediate lemmas that omit graph origin.
6. A successful continuation of this route would have to derive a genuinely
   Hankel-positive form from additional compatibility among one-`T`
   off-diagonal limits.  Toeplitz/Schur positivity, conditional replication,
   and reversibility alone do not supply it.

## 8. Verification

`verify_r628_reversible_reflection.py` checks with exact rational arithmetic:

* all finite `C_3` reverse-orientation identities and the unique positive
  reverse Markov endpoint;
* the rank-one product reflection form and a negative antisymmetric vector;
* every proper marginal of the four-role pure-top law;
* the positive ordinary parity channel and the stochastic symmetric folded
  channel;
* the folded channel's `+theta,-theta,theta^2` top eigenvalues;
* the negative three-cycle sector completion;
* the exact Bernoulli correlations and determinant `-1` of the unscaled
  Hankel minor;
* square/absolute-value forward orientation and persistence of a negative
  vector under dummy tensor factors.
* failure of the PSD Gram block (5.6) to satisfy the factor-preserving
  reverse equations, and the exact period-two positive Markov stress (5.10).
