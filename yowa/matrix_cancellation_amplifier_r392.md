# R-392: matrix cancellation amplifiers and the flat-transfer boundary

## 0. Verdict

Finite matrices do not remove the cancellation--factorization conflict.
They do sharpen it into two exact algebraic alternatives.

First, pointwise path cancellation has a complete classification.  If an
oriented edge transfer has the separated-half form

```text
K(a,b)=R_a L_b
```

and concatenated edges cancel at every shared symbol, then

```text
K(a,b)K(b,c)=K(a,c)
   iff L_b R_b=I for every b
   iff K(a,b)=S_a^(-1)S_b.                              (0.1)
```

Thus exact path and cycle cancellation gives a flat representation of the
pair groupoid.  It does **not** by itself make the site matrices a group
representation, unitary, or commutative.  Adjoint rather than inverse
reversal does force unitarity.  Translation homogeneity on a group alphabet
forces a genuine representation, and cancellation through arbitrary
intervening network words forces its image to be central; after
unitarization this is a direct sum of scalar characters.

Even before unitarization, the correct transfer for a stochastic path with
shared endpoints is exactly a block-diagonal gauge similarity of its Markov
kernel.  Its powers are uniformly bounded and its spectral radius is one;
raising the isolated-edge average to a power is independent endpoint
resampling, not path composition.

Second, the normalized representation sector cannot amplify a soft top
coefficient.  For the canonical proper-product sign law

```text
P_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       |rho|<=1,           (0.2)
```

every bounded matrix output obeys

```text
E_rho W-E_0 W=rho E_0[(product_i x_i)W],
||E_rho W-E_0 W||<=|rho| sup_x||W(x)||.                 (0.3)
```

If cancellation leaves a word depending on fewer than all `r` roles, the
difference in (0.3) is exactly zero.  If the transfer is a representation
of the parity syndrome, with `J^2=I`, then

```text
E_rho pi(product_i x_i)=P_+ +rho P_-,
(P_+ +rho P_-)^N=P_+ +rho^N P_-.                       (0.4)
```

The trivial sector is independent of the defect and the responding sector
is attenuated by `rho`, not amplified.  Uniformly bounded representations
are similar through one uniformly conditioned gauge to unitary ones.  A
condition-number bound alone leaves a positive scalar character, but that
character is either canceled on a balanced inverse network or produces
unbounded words/exponentially vanishing normalization.

The positive and completely positive tests reach the same boundary.

* A primitive entrywise-positive transfer cannot have an entrywise-positive
  inverse; a stochastic transfer with a stochastic inverse is a
  permutation.
* The standard positive `2 by 2` likelihood block has a spectral gap, but
  its inverse loses positivity and its iterated condition number grows
  exponentially.
* A unital completely positive map with a unital completely positive
  two-sided inverse is a star-automorphism.  On a full matrix algebra it is
  unitary conjugation.  Convex averages are contractions on every
  nontrivial sector.
* Schur-complement and matrix-coefficient linearizations turn likelihood
  gain into growing boundary-vector norm, inverse norm, tensor dimension,
  or postselection cost.  After honest normalization the absolute
  responding coefficient does not grow.

There is also a mechanism-independent obstruction.  Two local constraint
words can graph-cancel a nonconstant site factor only when they contain the
**same physical orbit variable** (unless an additional deterministic
constraint, already of hard-response type, is supplied).  They are then not
separated blocks, so ordinary mixing does not factor their expectations.  If
they are separated far enough for mixing to factor fixed matrix entries,
they share no site and cannot graph-cancel.
For two noisy-parity cells sharing one sign, the two syndrome noises can be
coupled arbitrarily while every local triple law stays fixed; the boundary
expectation is therefore not determined by the two local transfer matrices.

Consequently a representation-theoretic no-go is proved under the exact
hypotheses of pointwise two-sided cancellation, functorial concatenation,
and bounded normalized transfer.  It is false under pointwise inverse
cancellation alone: nonunitary pair-groupoid gauges exist.  Averaged Kraus
cancellation, trace-only cancellation, one-sided CP recovery, and locally
conditioned but globally nonnormal words remain algebraic escape hatches.
None presently supplies a legal one-`T` descent: their apparent gain uses
shared-row independence, an unbounded word, a vanishing selector, or a
moving network observable.  At hard parity `|rho|=1`, a genuine subcritical
incidence certificate would still descend, but matrices create no new
physical site coincidences.

---

## 1. The exact finite-alphabet matrix ledger

Let `r>=3` be a least failed order, and begin with fixed bounded
finite-alphabet witnesses.  The canonical sign stress (0.2) has uniform
product marginal on every proper role set and

```text
E_rho product_i X_i=rho.                                (1.1)
```

It is a stationary joining model, not an asserted off-diagonal realization
by one transformation.

For fixed matrices `A_i(+1),A_i(-1) in M_d(C)`, define their two Fourier
coefficients

```text
A_i^0=(A_i(+1)+A_i(-1))/2,
A_i^1=(A_i(+1)-A_i(-1))/2.                              (1.2)
```

Keeping the displayed matrix order, direct expansion gives

```text
M_rho:=E_rho[A_0(X_0)...A_(r-1)(X_(r-1))]
       =A_0^0...A_(r-1)^0
        +rho A_0^1...A_(r-1)^1.                         (1.3)
```

Noncommutativity creates no extra Fourier coefficient: there are only the
empty and complete role sets because every proper character has zero mean
under (0.2).  In particular, if

```text
max_(i,x)||A_i(x)||<=K,
```

then

```text
||M_rho-M_0||<=|rho|K^r.                               (1.4)
```

The same identity holds for an arbitrary matrix function `W` and gives
(0.3).  If `W` is measurable in a proper role set, summing over one missing
uniform sign gives

```text
E_rho W=E_0 W.                                         (1.5)
```

Thus a pointwise cancellation which truly deletes one role also deletes the
pure-top signal from every bounded **linear** matrix statistic.

### 1.1 Biased finite alphabets

The conclusion is not special to fair signs.  Let `mu_i` be probability
laws on finite alphabets, let `phi_i` be centered real functions, and assume

```text
d lambda_rho/d(mu_0 tensor...tensor mu_(r-1))
 =1+rho product_i phi_i                                (1.6)
```

is nonnegative.  Then for arbitrary fixed matrix factors,

```text
E_(lambda_rho) product_i A_i(X_i)
 =product_i E_(mu_i)A_i
  +rho product_i E_(mu_i)[phi_i A_i],                  (1.7)
```

again in role order.  A boundary word omitting role `j` has zero top term
because `E phi_j=0`.  Biases change the one-role Fourier coefficients and
the allowed range of `rho`; they do not change the deletion conclusion.

Equation (1.7) is also the exact fixedness audit.  Once `d`, the network,
and all entries are chosen, its finitely many scalar entries are fixed
bounded observables.  Mixing may be applied to those entries only while
that network remains fixed.

---

## 2. What pointwise cancellation actually forces

### Theorem 2.1 (flat path classification)

Let `A` be a finite alphabet and let `L_a,R_a in GL_d(C)`.  Put

```text
K(a,b)=R_a L_b.                                         (2.1)
```

The following are equivalent:

```text
K(a,b)K(b,c)=K(a,c) for every a,b,c,
L_b R_b=I for every b,
R_b=L_b^(-1) for every b.                               (2.2)
```

In that case, with `S_a=L_a`,

```text
K(a,b)=S_a^(-1)S_b,                                    (2.3)
K(a_0,a_1)...K(a_(N-1),a_N)=S_(a_0)^(-1)S_(a_N),       (2.4)
K(a_0,a_1)...K(a_(N-1),a_0)=I.                         (2.5)
```

#### Proof

Expanding the first identity in (2.2) gives

```text
R_a L_b R_b L_c=R_a L_c.
```

Multiply on the left by `R_a^(-1)` and on the right by `L_c^(-1)`.
This gives `L_bR_b=I`.  Since the matrices are square and invertible,
`R_b=L_b^(-1)`.  Substitution gives (2.3), and (2.4)--(2.5) telescope.
The converse is immediate.  QED.

This is a representation of the **pair groupoid** of the alphabet.  The
matrices `S_a` may be arbitrary noncommuting, nonnormal matrices.  For
example,

```text
S_0=I,
S_1=diag(2,1),
S_2=[[1,1],[0,1]]                                      (2.6)
```

give exact path and cycle cancellation without any group representation.
Thus the assertion “inverse cancellation forces characters” is false
without additional hypotheses.

### Theorem 2.2 (the correct shared-site path transfer is gauged Markov)

Let `p(a,b)` be a stochastic matrix on the alphabet, and form the block
transfer on `direct_sum_(a in A) C^d`

```text
mathbb T_(a,b)=p(a,b)K(a,b).                            (2.7)
```

For a flat path gauge (2.3), let `D=diag(S_a)`.  Then

```text
D mathbb T D^(-1)=P tensor I_d,
mathbb T^N=D^(-1)(P^N tensor I_d)D.                    (2.8)
```

Thus `r(mathbb T)<=1`, and in the block maximum norm

```text
sup_N ||mathbb T^N||
 <=(max_a||S_a^(-1)||)(max_b||S_b||).                  (2.9)
```

#### Proof

The `(a,b)` block of `D mathbb T D^(-1)` is

```text
S_a [p(a,b)S_a^(-1)S_b]S_b^(-1)=p(a,b)I.
```

This proves (2.8).  A stochastic matrix is a contraction on vector-valued
`ell_infinity`, which gives (2.9).  QED.

Equation (2.8) is the actual transfer-matrix calculation for a Markov path
whose consecutive cells share their endpoint symbol.  An isolated-edge
average such as (3.9), raised to the `N`th power, instead resamples both
endpoints at every edge.  If the path law is not Markov, there is no fixed
one-step transfer determined by the one-edge marginal; augmenting the state
by its history makes the state space grow.  Hence even arbitrary nonunitary
pair-groupoid gauges have no path spectral amplification once the shared
symbol law is composed correctly.

### Corollary 2.3 (adjoint cancellation)

If reversal is prescribed by `R_a=L_a^*`, then (2.2) says

```text
L_a L_a^*=I.                                           (2.10)
```

For square matrices this makes every `L_a` unitary.  Hence oriented
adjoints give unitary pair-groupoid transport, whereas oriented inverses
alone do not.

### Theorem 2.4 (translation homogeneity produces a representation)

Let the alphabet be a group `G`.  Suppose `K` satisfies the flat path law
and is invariant under simultaneous left translation:

```text
K(ga,gb)=K(a,b).                                       (2.11)
```

Then

```text
K(a,b)=pi(a^(-1)b)                                     (2.12)
```

for a representation `pi:G->GL_d(C)`.

#### Proof

Put `pi(g)=K(e,g)`.  Translation invariance and the path law give

```text
pi(g)pi(h)=K(e,g)K(g,gh)=K(e,gh)=pi(gh).              (2.13)
```

Translating `(a,b)` by `a^(-1)` gives (2.12).  QED.

There is one further abelianization threshold.  Suppose a shared factor and
its inverse are required to cancel with every admissible network word `W`
between them.  Then

```text
pi(g)Wpi(g)^(-1)=W.                                    (2.14)
```

If the admissible words generate the algebra containing `pi(G)`, (2.14)
makes `pi(G)` central there.  Its image is abelian.  After unitarization it
is a direct sum of characters, and an irreducible sector is one-dimensional.
Noncommutative representations survive only when the planar/path ordering
keeps every inverse pair adjacent.

### 2.1 Trace cancellation is not flatness

Let `N=[[0,1],[0,0]]`, so `N^2=0`, and put

```text
E(a,b)=I+c_(a,b)N.                                     (2.15)
```

Every cycle product has trace two, regardless of the coefficients
`c_(a,b)`, because it is `I+(sum c)N`.  The coefficients need not be a
coboundary and the product need not be `I`.  A normalized-trace loop
identity therefore gives neither (2.2) nor a representation theorem.

---

## 3. Uniform boundedness, condition numbers, and unitarization

### Theorem 3.1 (globally bounded representations are unitary gauges)

Let `pi:G->GL_d(C)` be a representation and suppose

```text
sup_(g in G) max(||pi(g)||,||pi(g)^(-1)||)<=K.          (3.1)
```

Then there is one positive invertible `S`, with condition number at most
`K^2`, such that

```text
S pi(g) S^(-1) is unitary for every g.                 (3.2)
```

#### Proof

The closure of `pi(G)` is a compact subgroup of `GL_d`: (3.1) makes it
bounded and keeps its closure away from singular matrices.  Average the
standard quadratic form over its Haar probability and write the result as
`Q`.  Then

```text
K^(-2)I<=Q<=K^2I,
pi(g)^*Qpi(g)=Q.                                       (3.3)
```

Taking `S=Q^(1/2)` gives (3.2) and
`kappa(S)<=K^2`.  QED.

Thus a globally bounded inverse-cancellation functor has at most one fixed
similarity constant.  Nonnormal transient growth cannot accumulate with
the network length.

### Theorem 3.2 (what a condition-number bound leaves)

Suppose only

```text
sup_g kappa_2(pi(g))<=K.                               (3.4)
```

Define

```text
alpha(g)=|det pi(g)|^(1/d),
sigma(g)=alpha(g)^(-1)pi(g).                           (3.5)
```

Then `alpha:G->R_(>0)` is a character, `sigma` is a representation, and
`sigma` is uniformly similar to a unitary representation.  Indeed, if
`s_1>=...>=s_d` are the singular values of `sigma(g)`, then

```text
product_j s_j=1,
s_1/s_d<=K,
K^(-(d-1)/d)<=s_d<=s_1<=K^((d-1)/d).                  (3.6)
```

Theorem 3.1 applies to `sigma`.

For a finite group, or under determinant-modulus-one normalization,
`alpha=1`.  On an infinite path group the scalar character is a real escape:

```text
pi(n)=2^n I                                            (3.7)
```

has condition number one and unbounded gain.  Balanced inverse networks
cancel `alpha`; unbalanced words are unbounded, and normalizing them inserts
an exponentially small scalar.  Therefore a condition-number bound alone
is not the boundedness hypothesis needed by this mechanism.

### 3.1 Local conditioning does not control a word

Fix `c>1` and let

```text
D=diag(c,c^(-1)),
A(+1)=D,       A(-1)=D^(-1).                           (3.8)
```

Every local matrix and inverse has the fixed condition number `c^2`, while

```text
E_0 A(X)=[(c+c^(-1))/2]I>I.                            (3.9)
```

For the **same** shared symbol,

```text
E_0[A(X)A(X)^(-1)]=I,                                 (3.10)
```

but independently multiplying the two averages gives
`[(c+c^(-1))/2]^2I`.  Equation (3.9) is an apparent transfer gain and
(3.10) is exact cancellation.  Their discrepancy is precisely independent
resampling of a variable which was supposed to be shared.  Repetition of
(3.9) creates an unbounded word or requires exponential normalization.

This example proves that neither finite dimension nor uniformly
well-conditioned **local** factors is a representation-theoretic no-go.
Global bounded normalization, functoriality, or positivity of the inverse is
essential.

---

## 4. Parity and finite-quasigroup transfer spectra

### Theorem 4.1 (binary representation transfer)

Let `pi` be a representation of `Z/2Z`, put `J=pi(-1)`, and define

```text
P_+=(I+J)/2,       P_-=(I-J)/2.                        (4.1)
```

Then `J^2=I`, `P_+P_-=0`, and for a sign `H` with `E H=rho`,

```text
E pi(H)=P_+ +rho P_-,                                  (4.2)
(E pi(H))^N=P_+ +rho^N P_-.                            (4.3)
```

The `P_+` sector is the trivial representation and is present even at
`rho=0`.  Every linear detector which removes that baseline sees exactly
`rho P_-`.  Under adjoint cancellation the projections are orthogonal.
Under a uniformly bounded nonunitary gauge they are boundedly oblique, so
one gains only the fixed similarity constant from Theorem 3.1.  There is no
spectral amplification of `rho`.

For example,

```text
J_c=[[0,c^(-1)],[c,0]],        J_c^2=I                  (4.4)
```

is a nonunitary but fixed-conditioned involution when `c!=1`.  Its
projections are oblique, yet its noisy transfer is still exactly
`P_+ +rho P_-`; changing `c` only changes the fixed similarity constant.

Applying an inverse on the responding sector multiplies by `rho^(-1)` and
records the loss in its norm.  Repeating it has inverse norm
`|rho|^(-N)`.  This is the forbidden conditioning cost, not a free boundary
gain.

### 4.1 Finite groups and noisy quasigroups

Let `G` be finite, `pi:G->GL_d` a representation, and `nu` a noise law.
After the finite-group unitarization,

```text
M_nu=sum_g nu(g)pi(g)                                  (4.5)
```

is a contraction.  If `nu` has full support and its support generates `G`,
equality `||M_nu v||=||v||` forces all unitary vectors `pi(g)v` in the
convex average to coincide.  Hence every norm-one sector is invariant and
noise-independent; on the orthogonal nontrivial sector the norm is strictly
below one.  For abelian `G`, (4.5) is the direct sum of scalar Fourier
coefficients `hat nu(chi)`.

A group-based noisy quasigroup constraint therefore gives exactly the same
ledger: hard deterministic sectors are unitary, while full-support noise is
a strict contraction on every responding nontrivial representation.

For a general finite Latin quasigroup, flat oriented divisions generate a
finite translation **groupoid** rather than necessarily the quasigroup
itself as a group.  A pointwise path functor is fiberwise unitarizable;
order-independent cancellation again abelianizes the generated transport.
This does not classify every nonassociative planar tensor network, but it
does rule out a primitive positive inverse or a hidden likelihood gain in
the flat bounded sector.

---

## 5. Positive `2 by 2` blocks, likelihoods, and Schur complements

### 5.1 A stochastic spectral gap cannot cancel positively

Let

```text
J=[[0,1],[1,0]],
P_+=(I+J)/2,       P_-=(I-J)/2,
B_t=P_+ +tP_-
   =(1/2)[[1+t,1-t],[1-t,1+t]],       0<t<1.           (5.1)
```

The matrix `B_t` is strictly entrywise positive and stochastic, with
eigenvalues `1,t`.  Its inverse is

```text
B_t^(-1)=P_+ +t^(-1)P_-
 =(1/2)[[1+t^(-1),1-t^(-1)],
        [1-t^(-1),1+t^(-1)]],                          (5.2)
```

which has negative off-diagonal entries and condition number `t^(-1)`.
Also `B_t^*=B_t`, but `B_t^2!=I` unless `t=1`.  Thus neither a positive
reverse nor adjoint cancellation is available at the soft endpoint.

More generally, if entrywise nonnegative invertible matrices `A,B` satisfy
`AB=I`, then both are monomial.  Every off-diagonal zero in `AB` is a sum
of nonnegative terms; invertibility forces exactly one positive entry in
each row and column.  If both are stochastic, they are permutations.
Consequently no strictly positive `d>1` transfer has a positive inverse.
A primitive Perron--Frobenius amplifier and exact positive inverse
cancellation meet only at a deterministic permutation endpoint.

### 5.2 The Loewner-positive likelihood block

For a sign `h`, put

```text
L_t(h)=I+t h J,             0<t<1.                     (5.3)
```

It is positive definite, and

```text
E L_t(H)=I+t rho J,
kappa(L_t(h))=(1+t)/(1-t).                             (5.4)
```

This displays a Perron/likelihood separation.  But

```text
L_t(h_1)L_t(h_2)
 =(1+t^2h_1h_2)I+t(h_1+h_2)J,                          (5.5)
```

so the product is not a fixed function only of the canceled parity
`h_1h_2`.  All subset terms remain.  Exact use of `L_t(h)^(-1)` cancels one
same-index block but has the inverse conditioning in (5.4).  A worst-case
length-`N` likelihood word has condition number

```text
[(1+t)/(1-t)]^N.                                      (5.6)
```

Thus the spectral gain is either a noncancelling subset expansion or an
exponentially conditioned word.

### 5.3 Exact linearization exposes the normalization cost

The scalar likelihood `1+t h` is a matrix coefficient of the unitary sign
representation:

```text
U(h)=diag(1,h),
v=(1,t),       w=(1,1),
<v,U(h)w>=1+t h.                                      (5.7)
```

Tensoring `N` times exactly linearizes a product of likelihoods, but its
dimension is `2^N` and

```text
||v^(tensor N)|| ||w^(tensor N)||
 =[2(1+t^2)]^(N/2).                                   (5.8)
```

After normalizing the boundary vectors, independent noisy signs give the
absolute coefficient

```text
[(1+t rho)/sqrt(2(1+t^2))]^N.                         (5.9)
```

For `|rho|<1`, Cauchy--Schwarz gives

```text
|1+t rho|<sqrt(2(1+t^2)),                             (5.10)
```

so (5.9) decays.  The unnormalized likelihood ratio can distinguish two
hypotheses, but its apparent amplification is precisely the boundary-vector
norm in (5.8).  Projecting one tensor branch instead puts the same loss into
selector mass.

The familiar positive block

```text
[[1,t h],[t h,1]]                                     (5.11)
```

is just (5.7) in the two eigenchannels `1+t h` and `1-t h`; it has the same
ledger.

### 5.4 Schur complements

For any contraction `F`,

```text
Q(F)=[[I,F],[F^*,I]]>=0,
Schur_(I) Q(F)=I-F^*F>=0.                              (5.12)
```

If a responding transfer is `F=rho U`, the residual is
`(1-|rho|^2)I`.  The Schur complement is a positive defect, not an inverse
cancellation identity.  Making it vanish forces the hard isometric
endpoint.  Inverting it costs `(1-|rho|^2)^(-1)`, and repeated recovery
accumulates the corresponding inverse norm.  Hence positive block
linearization records exactly where the conditioning is spent; it does not
turn the shared-site graph product into a product of local averages.

---

## 6. Completely positive transfer variants

### Theorem 6.1 (reversible UCP transfer is an automorphism)

Let `Phi:M_d->M_d` be unital completely positive and suppose its inverse
`Psi` is also unital completely positive.  Then `Phi` is a
star-automorphism, so

```text
Phi(X)=UXU^*                                            (6.1)
```

for a unitary `U`.

#### Proof

Kadison--Schwarz gives

```text
Phi(X)^*Phi(X)<=Phi(X^*X).                              (6.2)
```

Applying `Psi` and then Schwarz to `Psi` gives the reverse inequality after
identifying `Psi Phi=I`.  Since `Phi` is bijective, equality holds in (6.2)
for every `X`, and likewise with `XX^*`.  Every element is in the
multiplicative domain of `Phi`; hence `Phi` is a star-homomorphism.  A
bijective star-endomorphism of `M_d` is inner.  QED.

The same proof says that a classical stochastic matrix with a stochastic
inverse is a permutation.  For CPTP maps, pass to adjoints.  If unitality
is dropped, complete order isomorphisms may have the form

```text
X -> S X S^*,                                           (6.3)
```

which is the nonunitary similarity/scalar escape already isolated in
Section 3.

### 6.1 Averaged channels do not enlarge the top coefficient

Let `W(x)` be a channel for every sign tuple.  Since every channel has
diamond norm one, (0.3) strengthens to

```text
||E_rho W-E_0 W||_diamond<=|rho|.                      (6.4)
```

Pre- and post-composition by channels cannot increase this distance.  If a
selector retains the responding law with probability `p`, then

```text
(1-p)P_0+pP_rho=P_(p rho),
||E_(p rho)W-E_0W||_diamond<=p|rho|.                   (6.5)
```

Removing `p` requires an inverse of size `1/p`, nonlinear conditioning, or
a genuine aggregation of all selector branches.  It is not a spectral
consequence of CP cancellation.

### 6.2 Exact escape hatches which are weaker than pointwise cancellation

An averaged frame identity

```text
sum_a p(a)L_a^*L_a=I                                   (6.6)
```

does not imply that any `L_a` is unitary or has a pointwise inverse in the
network.  For example,

```text
L_+=diag(sqrt(1+epsilon),sqrt(1-epsilon)),
L_-=diag(sqrt(1-epsilon),sqrt(1+epsilon))               (6.7)
```

satisfy their uniform half-sum version of (6.6).  Repeated Bayesian
normalization amplifies likelihood, but the word condition numbers grow
exponentially.  This is a valid measurement/Kraus mechanism and an invalid
substitute for exact same-symbol cancellation.

Likewise, one-sided or rectangular CP recovery may be an isometric
embedding or a noiseless-subsystem map rather than an automorphism.  The
unitary conclusion in Theorem 6.1 requires pointwise two-sided cancellation
on the same fixed algebra.

---

## 7. Shared orbit variables: the cancellation--factorization theorem

### Proposition 7.1 (matrix words do not change the graph-support fork)

Fix a finite matrix network.  Each local constraint instance is a word in
matrices attached to finitely many physical orbit variables.  Suppose a
nonconstant internal site factor cancels with its prescribed inverse or
adjoint because the two incidences are identified by the one-source graph.
Then the two local instances containing those occurrences share that exact
physical orbit variable.

Consequently:

```text
cross-instance cancellation
   => distance zero between the two instance supports
   => ordinary separated-block mixing does not factor their expectations;

ordinary mixing factorization of fixed instance words
   => their physical supports are eventually disjoint
   => no cross-instance site factor can cancel.         (7.1)
```

#### Proof

The graph identifies two name symbols automatically only when their integer
time sites are equal.  Their supports therefore intersect.  Conversely,
pairwise-separated supports contain no equal time site.  A factor which is
constant on the alphabet may cancel anywhere, but carries no top
information and can be deleted from the network.  A cancellation between
different sites based on a further deterministic relation is not licensed
by graph coincidence; it is an additional hard constraint to be proved.
Matrix order and dimension do not affect these facts.  QED.

One may regroup every connected component of the support-intersection graph
before applying mixing.  That is legal, but the component word already
contains every cancellation.  If its internal relative times vary with the
bad row, it is a moving observable, not one fixed block to which mixing can
be applied.  If it is fixed, its reduced boundary word can be analyzed
directly and (1.5) deletes any pure-top term which lost a role.

### 7.1 The exact two-cell noisy-parity stress

Let `X,Y_1,Y_2` be independent fair signs.  Let `(H_1,H_2)` be any coupled
pair of signs, independent of those bases, with

```text
E H_1=E H_2=rho,                                       (7.2)
```

and define

```text
Z_j=X Y_j H_j.                                         (7.3)
```

For each `j`, the local triple `(X,Y_j,Z_j)` has exactly the canonical
noisy-parity law (0.2): every pair is independent and
`E[XY_jZ_j]=rho`.  The two local laws and therefore every one-cell averaged
transfer matrix are independent of the coupling between `H_1,H_2`.
Nevertheless the shared `X` cancels and

```text
(XY_1Z_1)(XY_2Z_2)=Y_1Z_1Y_2Z_2=H_1H_2.               (7.4)
```

Its expectation is not determined by `rho`.  Taking `H_1,H_2` independent
gives `rho^2`; taking `H_2=H_1` gives one.  Hence multiplying the two local
transfer averages silently chooses an independent-noise gluing which is not
forced by the shared-site data.

The same construction works for finite noisy quasigroups: keep the uniform
input shares fixed, give each cell a noise with the prescribed one-cell
law, couple the noises arbitrarily, and solve for its output by the Latin
operation.  Local proper marginals and local transfer matrices stay fixed;
cycle holonomy depends on the joint noise coupling.

### 7.2 Paths, cycles, and sunflowers

* **Path.**  A flat product telescopes to its endpoint word.  If independent
  noisy syndromes are imposed as an additional model, the boundary
  nontrivial character has mean `rho^N`, which decays.  Without that
  independence its value is not determined by local means.
* **Cycle.**  Exact flat cancellation makes the complete word `I`.  Any
  claim that its expectation is the `N`th power of a nontrivial local
  average contradicts this pointwise identity and exposes the illegal
  independent resampling.  Scalar parity says the same thing: a closed
  even-incidence network has a relation among its check syndromes, so they
  cannot all be independent soft checks.
* **Sunflower.**  Repeated observations can harden a common core, but
  multiplying scalar checks cancels the core only according to the parity
  of the number of petals and leaves every petal variable.  A matrix
  likelihood expands over subsets of petals.  Selecting the term which
  retains the common secret also retains one complete arm or pays its
  tensor/selector coefficient; inverse-pairing the petals creates the same
  cycle dependence as above.
* **Planar surface.**  Oriented internal factors can cancel in a legal
  planar order, leaving a boundary whose size normally grows with the
  surface.  Closing or compressing that boundary adds cycle relations; it
  does not make the face transfers independent.

These statements do not assume that local constraint words are independent
when they share sites.  They explain exactly why a transfer-matrix power is
not supplied by qualitative mixing.

### 7.3 Exact hard parity

When `|rho|=1`, the syndrome is deterministic and the nontrivial sector in
(4.2) has modulus one.  If an actual finite network of translated bad rows
had a pointwise cancellation to a fixed boundary involving fewer than `r`
separated clusters, that boundary would give a genuine lower-order
contradiction; no likelihood amplification would be needed.

The matrix calculus neither refutes nor constructs such a certificate.  It
uses the same physical incidence equalities as the scalar character.  Its
only new freedom is the order of noncommuting half-factors, and Theorem 2.1
shows that exact flat use of that freedom is a gauge telescope.

### 7.4 Exactly what the finite graph identity licenses

At graph stage `m`, an orbit site is the literal random symbol

```text
xi_n(x)=P(T^n x).                                       (7.5)
```

If two network incidences have the same integer exponent `n`, the graph
identity licenses

```text
A(xi_n)A(xi_n)^(-1)=I                                  (7.6)
```

pointwise.  If the planar order makes the factors adjacent, every
telescoping identity in Theorem 2.1 is therefore an honest finite-stage
identity.  This is the sole automatic matrix cancellation supplied by
one-source graph provenance.  Symbol-independent scalar/matrix factors may
of course cancel at unrelated sites, but they contain no response and may
be removed before the audit.

It licenses none of the following stronger statements:

```text
(E A(xi_n))(E A(xi_n)^(-1))=I,                         (7.7)

inverse(E A(xi_n))=E A(xi_n)^(-1),                    (7.8)

E product_e W_e=product_e E W_e                       (7.9)
```

when the words `W_e` share a site.  Equations (7.7)--(7.9) evaluate the two
occurrences against independent or already-averaged copies and are refuted
by (3.8)--(3.10).  Nor does the graph identity turn inverse reversal into
adjoint reversal; that requires the chosen site matrices themselves to be
unitary.

The CP distinction is identical.  A pointwise graph equality may give

```text
Phi_(xi_n)^(-1) Phi_(xi_n)=Id                          (7.10)
```

on the same fiber.  It does not say that the averaged channel
`E Phi_(xi_n)` has CP inverse `E Phi_(xi_n)^(-1)`.  Theorem 6.1 applies only
if a two-sided inverse exists on that same fixed averaged algebra; the graph
does not manufacture it.  When it does exist, the theorem says the sector
was already deterministic/unitary.

Finally, weak graph limits do not preserve (7.6) after the two occurrences
are resampled separately.  Same-index graph measures retain the singular
diagonal symbol and the inverse.  Product proper marginals retain only the
two separate weak limits, and multiplication/inversion is not weakly
continuous.  Thus exact pointwise cancellation is legal **before** the
cluster limit, while local transfer factorization is available only after
the relevant blocks have separated.  No exact graph identity licenses both
on one soft network.

At hard parity, if a fixed finite family of local sign checks has mean
tending to `+1` (or fixed compatible signs), boundedness makes each check
converge in `L^2` to that constant; their finite product then does too,
without an independence assumption.  Hence a legal hard subcritical
incidence certificate would work.  Soft `|rho|<1` has no such norm
saturation, which is precisely why (7.2)--(7.4) leave the product free.

---

## 8. Arbitrary row shapes, growth, and fixed observables

Let a signed bad row be

```text
n_0(m),...,n_(r-1)(m),
min_(i!=j)|n_i(m)-n_j(m)|->infinity.                    (8.1)
```

A common translation and a finite-permutation subsequence normalize its
earliest time to zero without changing any site equality.  All cancellation
and boundedness results above therefore apply to negative as well as
positive configurations.

For a fixed finite translation template `F`, a superlacunary thinning makes

```text
n_i(m)+s=n_j(m)+t,       s,t in F,                     (8.2)
```

impossible unless `i=j` and `s=t`.  Thus distinct translated row instances
have no cross-role collision.  Duplicate instances can be paired with
inverses, but they are the same physical block and cannot be factorized by
mixing.  Noncommutative matrices do not create an equality missing from
(8.2).

One can choose translations depending on the row, for example signed sums
of its gaps, to manufacture grid collisions.  Then the connected collision
component and its boundary observable move with `m`.  Applying mixing to it
would require uniformity over moving matrix entries/blocks.  Freezing a
matrix dimension and a finite network before the graph-scale limit is
legal; growing the network afterward is legal only if the resulting
boundary lower bound is uniform.

The proved normalized bounds have the opposite behavior:

```text
unitary parity response:              O(|rho|^N),
matrix-coefficient likelihood:       O(c_(rho,t)^N), c_(rho,t)<1,
nonunitary inverse amplification:     inverse/word norm grows exponentially,
selector or postselection:           retained mass tends to zero.       (8.3)
```

A fixed similarity contributes only one constant.  Letting its condition,
the boundary-vector norm, the observable norm, or the CP recovery norm grow
with the network violates the required final bounded fixed-observable
coefficient.  A slow diagonal cannot repair a lower bound already tending
to zero as the frozen network grows.

All parity formulas (0.2)--(1.5), (4.1)--(4.3), and the support fork (7.1)
hold for every finite `r`.  The finite-group/quasigroup discussion applies
whenever the advertised cancellation is a genuine path/groupoid functor.
No order reduction for an arbitrary nonassociative network is inferred from
the case `r=3`.

---

## 9. Exact no-go hypotheses and the open nonnormal sector

The distinctions can be summarized as follows.

| Cancellation/normalization hypothesis | Exact consequence |
|---|---|
| Pointwise adjacent inverse halves | Flat pair-groupoid gauge `S_a^(-1)S_b`; may be nonunitary and noncommutative |
| Pointwise adjacent adjoint halves | Unitary pair-groupoid gauge |
| Flatness plus group translation homogeneity | Genuine group representation |
| Cancellation through arbitrary intervening words | Central/abelian image; after unitarization, characters |
| Uniform two-sided bound on every representation word | One fixed similarity to unitaries; no accumulated norm gain |
| Condition number only | Unitary part times a positive scalar character; scalar gain remains unless separately normalized |
| Entrywise-positive transfer and positive inverse | Monomial; stochastic case is a permutation |
| UCP transfer and UCP inverse | Star-automorphism; on `M_d`, unitary conjugation |
| Averaged Kraus/frame or trace-only identity | No representation theorem |
| Local conditioning only | Long nonnormal words may grow; no bounded-network conclusion |

Accordingly, the representation-theoretic no-go is real but conditional.
It covers the version strong enough to support an honest bounded transfer
power and exact boundary cancellation.  It must not be stated from local
inverse pairs alone.

The remaining nonnormal possibilities are:

1. pointwise inverse gauges whose long words are not uniformly bounded;
2. nonunital CP order isomorphisms with a moving positive gauge;
3. averaged rather than pointwise cancellation;
4. one-sided/rectangular recovery; and
5. nonlinear normalization aggregating many selector branches.

For each, the present audit identifies the missing dynamical assertion.
One must prove, on one fixed matrix algebra and with fixed bounded entries,
that the shared-site network has the claimed transfer power without
independent resampling, and that its final boundary coefficient stays
bounded below while all word, inverse, boundary-vector, and selector costs
stay uniformly bounded.  No tested construction meets those conditions.

---

## 10. Registry verdict

R-392 is completed as a conditional representation no-go and a negative
network audit.  The strongest new algebraic statements are the flat
pair-groupoid classification (2.1)--(2.5), the gauged-Markov path transfer
(2.7)--(2.9), the exact thresholds which turn flat transport into a
unitary/character representation, the condition-number decomposition
(3.5)--(3.7), and the UCP inverse theorem.  The exact analytic statements
are the matrix-valued top-Fourier formula (1.3), the parity transfer
spectrum (4.2)--(4.3), and the normalized likelihood estimate
(5.7)--(5.10).

The first dynamical failure is earlier than spectral amplification:
shared-site cancellation and ordinary mixing factorization require opposite
support geometries.  The coupled-noise construction (7.2)--(7.4) proves
that one-cell transfer matrices do not determine an overlapping network.
Positive, CP, and Schur variants either become deterministic automorphisms
or expose an inverse/normalization cost.  Superlacunary signed shapes show
that a fixed matrix template supplies no new physical collision.

No fixed lower-order boundary coefficient is obtained.  A valid reopening
would need a globally bounded nonnormal or one-sided CP network theorem
which derives, rather than assumes, the shared-cell composition law and
retains a uniform boundary response after network growth.
