# R-559: full-Fock top tensors and the CP-direction barrier

## 0. Scope and exact outcome

Let `T` be mixing and let `r=s+1` be a least failed mixing order.  The bad
joining supplies the nonzero real contraction

```text
C_0:H_0 -> K=H_0^(tensor s),
C_0U^n=(U^n)^(tensor s)C_0.                           (0.1)
```

This note asks whether full/free Fock space turns the top tensor `K` into a
positive one-dimensional channel which contradicts mixing.  There are four
exact conclusions.

1. Free second quantization is legitimate and lossless in the **block**
   model.  It gives a vacuum-trace-preserving UCP map

   ```text
   Gamma(C_0):Gamma(H_0)->Gamma(K),
   Gamma(C_0)S(f)=S(C_0f).                            (0.2)
   ```

   This is only a first-chaos restatement of `C_0`; it neither makes `C_0`
   compact nor changes one first-chaos letter into a length-`s` role word.

2. On the role Fock space, a pure tensor is represented by

   ```text
   P=X_1...X_s=W(h_1 tensor ... tensor h_s).           (0.3)
   ```

   The product `P` is not selfadjoint.  There are exact simultaneous
   vacuum-preserving UCP compressions

   ```text
   P(v)        |-> l_block(v),
   Z(v)        |-> S_block(v),
   Z(v)=(P(v)+P(v)^*)/sqrt(2).                        (0.4)
   ```

   Both have scalar one, and scalar one is optimal by Kadison--Schwarz.
   The direction is role word **to** block letter.

3. The reverse direction has an unavoidable polynomial norm loss.  For a
   unit decomposable word,

   ```text
   ||P||=kappa_s
      =sqrt((s+1)^(s+1)/s^s)=sqrt(e s)(1+o(1)).       (0.5)
   ```

   The exact disk-operator-system coefficient is `1/kappa_s`.  For the
   selfadjoint normalized word `Z`, the exact linear-operator-system
   coefficient is `2/||Z||`, and

   ```text
   kappa_s/sqrt(2)<=||Z||<=sqrt(2)kappa_s.            (0.6)
   ```

   Thus this coefficient is `Theta(s^(-1/2))`.  These operator-system maps
   preserve the vacuum only on their displayed linear systems; that fact
   does not make a state-preserving extension on all powers.

4. The exact full scalar Markov problem is convex order.  If `S` is a unit
   semicircular and `Z` is (0.4), the largest `c` for a vacuum-trace-
   preserving UCP map with `S|->cZ` is

   ```text
   c_M(s)=sup{c>=0: law(cZ)<=_convex_order law(S)}.    (0.7)
   ```

   It satisfies `c_M(s)=Theta(s^(-1/2))`.  Thus there is no exponential
   scalar loss, but a coefficient-one state-preserving CP section of (0.4)
   is impossible.  Free
   hypercontractivity supplies useful norm bounds but not the missing CP
   section.

The CP arrow needed after (0.2) is precisely the reverse of the exact Fock
compression.  Moreover, every Fock construction here introduces external
role copies, free independence, and block/reversal projections.  None is
an unweighted graph operation of the original single `T`.  Finally, the
free Wick pairing remembers Hilbert tensors, not commutative pointwise
multiplication or indicator order.  The route therefore gives exact Fock
identities and a sharp CP-direction obstruction, but no order descent.

---

## 1. The top Markov channel

Normalize a bad row as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)|->infinity,                  (1.1)
```

and let its graph laws converge to a nonproduct joining `lambda` whose
proper marginals are product.  With `Y=(X_1,...,X_s)`, define

```text
(C f)(y)=E_lambda[f(X_0)|Y=y].                        (1.2)
```

Proper productness puts `C(H_0)` in the full Hoeffding sector
`K=H_0^(tensor s)`.  Diagonal invariance gives (0.1), and nonproductness
gives `C_0!=0`.  Conditional expectation is a contraction and commutes with
complex conjugation, so `C_0` is a contraction of real Hilbert spaces.

The R-555 compactness lemma remains decisive:

```text
||C_0||_essential=||C_0||>0.                         (1.3)
```

Thus no functor which contains `C_0` unchanged on a reducing first chaos
can turn it into a nonzero compact intertwiner.

---

## 2. Full Fock space and the two realizations of `K`

For a real Hilbert space `E`, put

```text
F(E)=C Omega direct_sum direct_sum_(n>=1) E_C^(tensor n). (2.1)
```

The left creation operator is

```text
l_E(e)(e_1 tensor ... tensor e_n)
 =e tensor e_1 tensor ... tensor e_n,                 (2.2)
```

and the free Gaussian field is

```text
S_E(e)=l_E(e)+l_E(e)^*.                              (2.3)
```

For real `e`, this is selfadjoint,

```text
phi(S_E(e))=0,
phi(S_E(e)^2)=||e||^2,
||S_E(e)||=2||e||,                                   (2.4)
```

where `phi(A)=<A Omega,Omega>`.

### 2.1 Block first chaos

Take `E=K=H^(tensor s)`.  A tensor `v` is one Fock letter and
`S_K(v)` is an ordinary semicircular variable.  This is the target of the
free second quantization in (0.2).

### 2.2 Ordered role word

Take mutually orthogonal copies

```text
H_role=H_1 direct_sum ... direct_sum H_s.             (2.5)
```

Let `J:K->H_role^(tensor s)` put tensor factor `j` in role copy `H_j`.
For a decomposable unit tensor `v=h_1 tensor ... tensor h_s`, let

```text
X_j=S_(H_role)(h_j),
P(v)=X_1...X_s.                                      (2.6)
```

The `X_j` are freely independent semicircular variables, not classically
independent variables.  Orthogonality of consecutive roles makes the free
Wick recursion contraction-free, so

```text
P(v)=W(Jv).                                          (2.7)
```

Equation (2.7) extends linearly to arbitrary `v in K` and defines the
degree-`s` Wick word `P(v)`.

The product in (2.6) is not selfadjoint when `s>=2`:

```text
P(v)^*=W(RJv),                                       (2.8)
```

where `R` reverses the role order.  Since a UCP map is star preserving, no
nonzero real scalar map can send a block semicircular directly to `P(v)`.
There are two correctly typed comparisons:

```text
block creation l_K(v)       versus P(v),
block semicircular S_K(v)   versus
Z(v)=[P(v)+P(v)^*]/sqrt(2).                          (2.9)
```

The forward and reverse role-pattern subspaces are orthogonal.  Hence

```text
||Z(v)||_2=||v||,                                    (2.10)
```

where the `L2` norm is for the vacuum trace on the free Gaussian algebra.

---

## 3. Exact UCP compression: role word to block letter

The Wick operator has the cut expansion

```text
W(h_1 tensor ... tensor h_s)
 =sum_(k=0)^s
   l(h_1)...l(h_k)l(h_(k+1))^*...l(h_s)^*.           (3.1)
```

The term `k=s` creates the forward block.  The term `k=0` annihilates a
reverse block.  Every intermediate cut leaves a partial role pattern, not
a concatenation of complete ordered blocks.

### Theorem 3.1 (forward-pattern compression)

Embed `F(K)` isometrically into `F(H_role)` by concatenating ordered
`J(K)` blocks.  If `V_f` is this isometry, then

```text
E_f(A)=V_f^* A V_f                                  (3.2)
```

is unital, completely positive, and vacuum preserving, and

```text
E_f(P(v))=l_K(v),
E_f(P(v)^*)=l_K(v)^*.                                (3.3)
```

#### Proof

Compression kills every intermediate cut in (3.1), because its output has
an incomplete role block.  It also kills the full-annihilation term,
because a forward block is orthogonal to a reverse block.  Only full
creation remains.  Compression by an isometry is UCP and `V_f Omega=Omega`.
QED.

### Theorem 3.2 (symmetric-pattern compression)

Define the isometry

```text
q:K->H_role^(tensor s),
q(v)=[Jv+RJv]/sqrt(2),                               (3.4)
```

and embed `F(K)` by concatenating `q(K)` blocks.  Its compression `E_q`
satisfies

```text
E_q(Z(v))=S_K(v)                                     (3.5)
```

simultaneously for every real `v in K`.

#### Proof

On the `q`-block Fock space, the full-creation parts of `P(v)` and
`P(v)^*` project to the two halves of `sqrt(2)l_K(v)`.  Their
full-annihilation parts project to the two halves of
`sqrt(2)l_K(v)^*`.  Intermediate cuts again have incomplete role pattern.
More explicitly, a cut with `k` creations changes length by `2k-s`, so it
is automatically orthogonal to the complete-block Fock space unless
`s` is even and `k=s/2`.  In that remaining case a surviving reverse-block
input produces the role pattern
`1,...,k,k,...,1` (or its reversal), which repeats the middle role and
omits the outer roles; it is orthogonal to both complete ordered patterns.
Thus

```text
E_q(P(v)+P(v)^*)=sqrt(2)[l_K(v)+l_K(v)^*],           (3.6)
```

which is (3.5).  QED.

### Proposition 3.3 (the coefficients are optimal)

Suppose `Psi` is any vacuum-preserving UCP map with

```text
Psi(P(v))=c l_K(v)                                   (3.7)
```

for a unit `v`.  Kadison--Schwarz and the vacuum state give

```text
|c|^2
 =phi(Psi(P)^*Psi(P))
 <=phi(Psi(P^*P))
 =phi(P^*P)=1.                                       (3.8)
```

Likewise, if `Psi(Z(v))=cS_K(v)`, then (2.4), (2.10), and
Kadison--Schwarz give `|c|<=1`.  Theorems 3.1--3.2 attain equality.

This is the first central direction audit: the exact coefficient-one CP
map collapses a role word to a block letter.  It is not a CP lift of a
block letter to a role word.

---

## 4. Exact role-word norms and moments

Assume in this section that `v=h_1 tensor ... tensor h_s` is decomposable
and all `h_j` are unit vectors in their role copies.

### Theorem 4.1 (Fuss--Catalan singular moments)

For `n>=1`,

```text
phi[(P^*P)^n]
 =F_(s,n)
 =1/(sn+1) binom((s+1)n,n).                          (4.1)
```

Consequently

```text
||P||_(2n)=F_(s,n)^(1/(2n)),
||P||=kappa_s=sqrt((s+1)^(s+1)/s^s).                 (4.2)
```

#### Proof

For free semicircular role variables, a moment is the number of
noncrossing pairings which match equal role labels.  The pairings in
`(P^*P)^n` are the `s`-Fuss--Catalan pairings; their generating function
`F(z)` satisfies

```text
F(z)=1+zF(z)^(s+1).                                  (4.3)
```

Lagrange inversion gives (4.1).  Equivalently, recursively
`P_s^*P_s=X_s(P_(s-1)^*P_(s-1))X_s`, so its law is the free
multiplicative convolution of `s` Marchenko--Pastur laws.  The right edge
of the `s`-fold law is `(s+1)^(s+1)/s^s`, giving (4.2).  QED.

Stirling's formula gives

```text
kappa_s=sqrt(e(s+1))(1+O(1/s)).                      (4.4)
```

### Proposition 4.2 (selfadjoint role word)

For `s>=2`,

```text
phi(Z^2)=1,
phi(Z^4)=(s+3)/2.                                    (4.5)
```

More generally,

```text
[2^(1-n)F_(s,n)]^(1/(2n))
 <=||Z||_(2n)
 <=sqrt(2)F_(s,n)^(1/(2n)).                          (4.6)
```

In particular,

```text
kappa_s/sqrt(2)<=||Z||<=sqrt(2)kappa_s.              (4.7)
```

#### Proof

Expand `(P+P^*)^(2n)`.  Every summand is a moment of a word in free
semicircular role variables and is therefore a nonnegative integer count
of color-respecting noncrossing pairings.  The two alternating block-sign
words contribute `F_(s,n)` each, proving the lower bound after division by
`2^n`.  The triangle inequality and (4.2) give the upper bound.

At length four, the two alternating sign words contribute `s+1` each and
the four other balanced noncrossing sign words contribute one each.  Thus

```text
phi[(P+P^*)^4]=2(s+1)+4,                             (4.8)
```

which gives (4.5).  Letting `n->infinity` in (4.6) gives (4.7).  QED.

### Free hypercontractive ledger

Since `Z` belongs to homogeneous free chaos `s`, free
Ornstein--Uhlenbeck hypercontractivity gives, for `p>=2`,

```text
||Z||_p<=(p-1)^(s/2)||Z||_2=(p-1)^(s/2).             (4.9)
```

For the decomposable role word, the exact Fuss--Catalan estimate (4.6) is
far sharper.  For a general `v`, the homogeneous free Haagerup inequality
still gives

```text
||W(Jv)||<=(s+1)||v||_2,
||Z(v)||<=sqrt(2)(s+1)||v||_2.                       (4.10)
```

Neither (4.9) nor (4.10) constructs a positive map in the reverse
direction.  In particular, dividing by a hypercontractive norm makes a
bounded linear chaos map; it does not prove complete positivity or state
preservation.

---

## 5. Reverse scalar maps: three distinct notions

The word "UCP scalar" hides three different extension requirements.  They
must be separated.

### 5.1 The nonselfadjoint disk operator system

The Toeplitz disk operator system is

```text
D_block=span{1,l_K(v),l_K(v)^*}.                     (5.1)
```

A unital completely positive map from `D_block` into `B(F(H_role))` with

```text
l_K(v) |-> cP(v)                                     (5.2)
```

exists exactly when `cP(v)` is a contraction.  This is the universal
one-contraction property of the Toeplitz operator system.  Therefore the
optimal coefficient is

```text
c_disk(s)=1/||P||=1/kappa_s=Theta(s^(-1/2)).          (5.3)
```

The vacuum means of the displayed generators are zero, so this map
preserves the state on (5.1).  An arbitrary UCP extension to the whole
Toeplitz algebra need not preserve the vacuum on nonlinear monomials or
land in the role free Gaussian von Neumann algebra.  The exact statement
in (5.3) is an operator-system statement with this codomain qualification.

### 5.2 The selfadjoint linear operator system

Put

```text
E_block=span{1,S_K(v)}.                              (5.4)
```

Since the spectrum of a unit semicircular is `[-2,2]`, a UCP map on this
operator system satisfying

```text
S_K(v) |-> cZ(v)                                     (5.5)
```

exists exactly when `||cZ||<=2`.  Sufficiency follows by restricting the
functional-calculus homomorphism on `C([-2,2])`; necessity is UCP
contractivity.  Hence

```text
c_op(s)=2/||Z||,                                     (5.6)

sqrt(2)/kappa_s<=c_op(s)<=2sqrt(2)/kappa_s.           (5.7)
```

Again the vacuum is preserved on the two-dimensional system because both
generators are centered.  This does not settle its nonlinear moments.

### 5.3 Full vacuum-trace preservation: exact convex-order answer

Let `mu_sc` be the unit semicircle law and let `nu_s` be the law of `Z`.
Consider normal UCP maps

```text
Phi:W^*(S)->W^*(Z),
tau_Z o Phi=tau_S,
Phi(S)=cZ.                                            (5.8)
```

Both algebras in (5.8) are abelian.  Such a map is a Markov kernel which
couples `X with law mu_sc` and `Z with law nu_s` so that

```text
E[X|Z]=cZ.                                           (5.9)
```

By the martingale-coupling theorem, (5.9) exists if and only if

```text
law(cZ)<=_cx mu_sc.                                  (5.10)
```

Thus the exact optimum is (0.7), equivalently

```text
c_M(s)=sup{c>=0:
 int(cz-t)_+dnu_s(z)<=int(x-t)_+dmu_sc(x)
 for every real t}.                                  (5.11)
```

This also characterizes maps from `W^*(S)` into the full role free Gaussian
factor: composing any such map with the trace-preserving conditional
expectation onto `W^*(Z)` fixes `Z` and reduces it to (5.8).

Convex order and UCP contractivity give the exact necessary ledger

```text
c_M(s)<=min{
  1,
  2/||Z||,
  C_n^(1/(2n))/||Z||_(2n): n>=2},                    (5.12)
```

where `C_n=1/(n+1)binom(2n,n)` is Catalan.  Equations (4.5)--(4.7) yield

```text
c_M(s)<=(4/(s+3))^(1/4),                             (5.13)

c_M(s)<=2sqrt(2)/kappa_s=O(s^(-1/2)).                (5.14)
```

More explicitly, (4.6) gives for every `n`

```text
c_M(s)
 <=[C_n/(2^(1-n)F_(s,n))]^(1/(2n)).                  (5.15)
```

There is also a matching polynomial lower bound.  The law of `Z` is
symmetric: changing the sign of one free role sends `Z` to `-Z` without
changing the joint law.  Every centered symmetric random variable `Y`
with `||Y||<=a` is convex-order dominated by the symmetric two-point law
`a epsilon`, because one may choose

```text
P(epsilon=1|Y=y)=(1+y/a)/2.                          (5.16)
```

For a unit semicircular `S`,

```text
E[S_+]=4/(3pi).                                      (5.17)
```

The stop-loss functions show that

```text
a_0 epsilon<=_cx S,             a_0=8/(3pi).         (5.18)
```

Indeed, for `0<=t<=a_0`, the two-point stop loss is `(a_0-t)/2`.
The difference between the semicircular stop loss and this affine function
has derivative `1/2-P(S>t)>=0`, so its minimum is at `t=0`, where (5.17)
gives equality.  Symmetry handles negative `t`.

Taking `Y=Z/||Z||` in (5.16)--(5.18) gives

```text
c_M(s)>=8/(3pi||Z||)
       >=8/(3pi sqrt(2)kappa_s).                     (5.19)
```

Together, (5.14) and (5.19) prove

```text
c_M(s)=Theta(s^(-1/2))                               (5.20)
```

for decomposable unit role words.  For an arbitrary unit tensor `v`, the
same argument and (4.10) give the still-polynomial bound

```text
c_M(v)>=8/[3pi sqrt(2)(s+1)].                        (5.21)
```

Thus scalar loss is not exponential.  The scalar kernel nevertheless
depends on the selected word law and supplies no simultaneous map on the
whole block space.  No claim is made that the norm-only optimum (5.6) has
a full state-preserving extension at that same coefficient; (5.11) is the
exact test.

---

## 6. What free second quantization of `C_0` actually gives

### Proposition 6.1 (explicit CP construction)

For every real contraction `A:E->F`, there is a vacuum-trace-preserving
UCP map

```text
Gamma(A):Gamma(E)->Gamma(F)                          (6.1)
```

such that

```text
Gamma(A)W(e_1 tensor ... tensor e_n)
 =W(Ae_1 tensor ... tensor Ae_n).                    (6.2)
```

#### Proof

Put `R=F direct_sum E` and define isometries

```text
j_F(y)=(y,0),
j_E(x)=(Ax,(I-A^*A)^(1/2)x).                         (6.3)
```

The free Gaussian embedding induced by `j_E`, followed by the
vacuum-trace-preserving conditional expectation from `Gamma(R)` onto
`Gamma(j_FF)`, is UCP.  Wick orthogonality gives (6.2).  QED.

Apply this proposition to `A=C_0`.  It proves (0.2) with coefficient one,
and the intertwining (0.1) second-quantizes to the corresponding free
Bogoliubov actions.

There are nevertheless three exact obstructions.

1. **No grade change.**  Formula (6.2) sends chaos `n` to chaos `n`.  The
   identification

   ```text
   J:K -> H_role^(tensor s)                           (6.4)
   ```

   sends block grade one to role grade `s`; it is not an instance of
   (6.1).

2. **Wrong CP direction.**  The exact grade-changing compression is
   `E_q(Z(v))=S_K(v)`.  After `Gamma(C_0)` one would need a CP section
   `S_K(v)|->Z(v)`.  The full scalar section is governed by (5.11) and has
   the polynomial scale (5.20), but no simultaneous state-preserving
   section on all of `K` is supplied.

3. **No compactness gain.**  The restriction of `Gamma(C_0)` to first
   chaos is exactly `C_0`.  By (1.3) it is maximally noncompact.  Enlarging
   the Fock algebra cannot turn that restriction into a compact operator.

4. **Commutative Markov positivity is not extra Fock data.**  The proof of
   Proposition 6.1 uses only that `C_0` is a real Hilbert contraction.  If
   `f>=0` in the original function lattice, the centered field `S(f)` is
   not a positive operator in general.  Thus positivity of the conditional
   expectation `C` supplies no additional order relation on first chaos
   from which a grade-raising CP section could be deduced.

Thus free second quantization is valid, but it proves precisely the block
statement already present in the joining.

---

## 7. XOR and infinite-rank stresses

For the hard coordinatewise XOR joining, the Walsh basis satisfies

```text
C_0 chi_A=chi_A^(tensor s),             A nonempty.  (7.1)
```

Hence `C_0` is an isometry.  Proposition 6.1 then makes
`Gamma(C_0)` a trace-preserving free Gaussian embedding.  It has coefficient
one on every first-chaos Walsh direction and is still noncompact.  This is
an exact stress against any claim that UCP functoriality itself creates
smoothing.

For noisy XOR,

```text
C_0chi_A=theta^|A|chi_A^(tensor s).                   (7.2)
```

Every singleton Walsh mode has singular value `|theta|`, with infinite
translation multiplicity.  Its free second quantization is again UCP and
again has a noncompact first-chaos restriction whenever `theta!=0`.

The role-word construction adds the same arity-dependent scalar problem to
each direction.  Even granting separate scalar kernels on every
orthogonal direction would not restore graph origin, and a nonzero
fixed-arity coefficient would still leave infinitely many orthogonal XOR
modes.  Thus neither hard nor noisy XOR is excluded by the valid Fock
identities.

These XOR joinings are not claimed to be off-diagonal clusters of their
Bernoulli shift; the shift is mixing of all orders.  They test only the
origin-blind CP and intertwining assertions.

---

## 8. One-`T` provenance audit

Every operation used above has an exact provenance label.

- `C_0` itself comes from the weak limit of the original separated graph
  laws.
- `Gamma(C_0)` is constructed **after** taking that limit, using an
  orthogonal dilation, a free Gaussian algebra, and a conditional
  expectation.  On chaos `n` it contains `C_0^(tensor n)`.  Identifying
  this with same-index products of finite-row graph correlations would
  exchange a diagonal limit with the ordered weak limits, the same
  forbidden nonlinear step seen in Gram products.  No bounded
  `L2(mu^s)->L2(mu)` operator is assigned to a finite graph row.
- The role space uses `s` externally free copies of `H_0`.  The forward and
  reverse role patterns, their equal superposition `q`, and the compression
  to complete block words are not powers of the original Koopman operator.
- The convex-order kernel in (5.11) is selected from the two scalar laws.
  It is a positive Markov kernel, but it is not an unweighted orbit graph
  map and has no chronology inherited from `p(m)`.

The free Bogoliubov action associated with `U` is mixing when `U` is mixing:
on every positive Wick chaos its coefficients are products of coefficients
of `U`.  This does not help.  The bad row involves the independently moving
times `p_1(m),...,p_s(m)`, whereas one Bogoliubov iterate moves every role by
one common time.  Encoding the already-formed tensor `C_0f` as a static
Fock letter does not turn the original row into one escaping twofold lag.

No WOT product, free-product replacement of `T`, or same-index tensor limit
is therefore licensed as a one-`T` operation.

---

## 9. Why the result does not return to commutative indicators

There is an exact Hilbert-space encoding.  For `v,w in K`,

```text
phi[S_K(v)S_K(w)]=<v,w>,                             (9.1)
```

so the original top coefficient

```text
<C_0f_0,f_1 tensor ... tensor f_s>                   (9.2)
```

can be written as a two-variable vacuum pairing of artificial Fock fields.
But (9.1) is a static pairing, not a mixing coefficient at an escaping lag.

More importantly, free Wick multiplication is governed by noncrossing
contractions.  It does not implement the commutative diagonal map

```text
f_1 tensor ... tensor f_s |-> f_1...f_s.             (9.3)
```

The map (9.3) is unbounded from the Hilbert tensor product to `L2` on a
nonatomic space.  Nor does the order relation `0<=1_A<=1` become an order
relation for the centered field `S(1_A-mu(A))`.  A UCP inequality for the
free variables therefore supplies no uniform symmetric-difference or
indicator estimate in the original commutative algebra.

There is also no state-preserving homomorphism which sends freely
independent role semicirculars to commuting copies while retaining their
joint law.  Abelianization changes the noncrossing moment ledger.  A
conditional expectation onto an abelian subalgebra is positive, but it
does not fix the role word or recover (9.3).

Thus a lawful return would require a new positive map which simultaneously

```text
(i) preserves the top coefficient (9.2),
(ii) implements commutative multiplication or indicator order,
(iii) retains one-T graph chronology.                               (9.4)
```

None of the Fock compressions or scalar Markov kernels has these three
properties.

---

## 10. Exact gap and mechanism registry

- **Family.** Full/free Fock realization of the top Hilbert tensor, free
  Wick role words, vacuum-preserving UCP maps, free hypercontractivity, and
  second quantization of the least-order Markov channel.
- **Proposed mechanism.** Second-quantize `C_0` without coefficient loss,
  identify the block first chaos with a product of free role
  semicirculars, use CP/norm control to obtain a fixed twofold coefficient,
  and return it to commutative indicators.
- **Strongest exact lemmas.** `Gamma(C_0)` is UCP and lossless on block
  first chaos.  Ordered and symmetrized role Wick words compress to block
  creation and block semicircular variables with optimal coefficient one.
  For a pure role word the singular moments are exactly Fuss--Catalan and
  `||P||=sqrt((s+1)^(s+1)/s^s)`.  The reverse disk and linear-operator-
  system coefficients are exactly `1/||P||` and `2/||Z||`; the full scalar
  state-preserving coefficient has the exact convex-order formula (5.11).
- **Exact unresolved gap.** Construct a simultaneous, vacuum-state-
  preserving CP section from block first chaos to role degree `s`, with a
  quantitatively useful coefficient, which also has ordinary one-`T` graph
  provenance and a positive return to commutative multiplication.  The
  exact coefficient-one map goes in the opposite direction, while every
  scalar reverse map is external.  Its exact convex-order optimum is only
  polynomially small, so exponential coefficient loss is not the remaining
  obstruction.
- **Strength classification.** The Fock identities and UCP optima are exact
  operator results.  They are strictly weaker than order descent.  Free
  hypercontractivity is only a norm estimate and does not imply CP;
  second quantization is grade preserving and does not supply graph
  provenance.
- **Tests.** Nonselfadjoint product versus selfadjoint symmetrization,
  forward/reverse block languages, Fuss--Catalan `L_(2n)` moments, exact
  fourth moment `(s+3)/2`, convex-order stop-loss inequalities, hard/noisy
  XOR, and the same-index tensor/WOT chronology test.  The exact finite
  pairing, compression-language, and moment checks are implemented in
  `verify_r559_free_fock.py`; they pass.
- **Adversarial objections retained.** The free role copies and reversal
  projection are external.  The B(Fock) vacuum compression is not a
  trace-preserving conditional expectation between the displayed free
  Gaussian factors.  Operator-system state preservation does not extend
  automatically to nonlinear powers.  The scalar convex-order map depends
  on one chosen word.  No commutative indicator or unrestricted multiple-
  mixing conclusion is claimed.

**Status.** Completed exact full-Fock/UCP audit.  The route gives optimal
coefficient-one compression in the wrong CP direction, polynomial reverse
ceilings, and a lossless but grade-preserving second quantization of `C_0`.
It does not produce a compact intertwiner, order descent, or mixing of all
orders.
