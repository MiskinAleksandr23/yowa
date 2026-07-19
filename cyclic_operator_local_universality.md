# R-142: cyclic operator local universality and the constant-diagonal boundary

## 0. Scope and outcome

Let `U` be the Koopman unitary of one fixed mixing automorphism, restricted
to `H=L^2_0(mu)`.  Let

```text
alpha_m:Z^k -> Z
```

be homomorphisms such that

```text
|alpha_m(g)| -> infinity for every fixed 0!=g in Z^k. (0.1)
```

These are exactly the moving integer embeddings in the relation-free
affine-field normal form of R-134.

The first result below is a complete negative answer for bare operator
functional calculus.  Although each finite-stage `Z^k` representation
factors through one cyclic representation,

```text
g -> U^(alpha_m(g)),                                   (0.2)
```

its local limit has the full universal `C(T^k)` norm.  In a norm sequence
algebra, the moving powers of this one fixed `U` generate a faithful copy
of `C(T^k)`.  In the Hilbert ultrapower they contain the regular
representation of `Z^k` with full multiplicity.  Thus simultaneous
polynomial functional calculus, spectral multiplicity, positive
Toeplitz/Hankel moment matrices, and all same-index inverse words impose no
constraint not already shared by an arbitrary regular `Z^k` sector.

The second result includes multiplication and a nonzero top cell.  Using
the mixing cyclic approximants of R-134, one can form **one fixed standard
mixing `Z`-automorphism** `T` and a bounded sequence of moving signs `f_m`
such that the tracial ultrapower element `F=[f_m]`, under internal moving
powers of this same `T`, has exactly the bilateral soft simplex field of
R-140.  It therefore has all proper product marginals and a fixed nonzero
top moment, while retaining positivity, exact multiplication, and exact
same-index group laws.

The escape is precise and cannot be repaired within that construction:
`F` is orthogonal to the constant diagonal.  In fact the chosen standard
`T` is mixing of all orders, so every genuinely fixed family of
observables has product correlations along every separated tuple.  Thus
polynomial/operator positivity cannot distinguish cyclic origin; the
remaining datum is that the top witnesses themselves have fixed standard
representatives, not merely one element of a tracial ultrapower.

---

## 1. Full universal norm from one cyclic unitary

Write

```text
a_(m,j)=alpha_m(e_j),
V_(m,j)=U^(a_(m,j)),             1<=j<=k.              (1.1)
```

For a Laurent polynomial

```text
P(z)=sum_(g in E) c_g z^g,       E subset Z^k finite,
```

put

```text
P(V_m)=sum_g c_g U^(alpha_m(g)).                       (1.2)
```

### Theorem 1.1 (asymptotic universal `C(T^k)` norm)

If `H!=0`, then for every Laurent polynomial `P`,

```text
||P(V_m)|| -> ||P||_(C(T^k)).                          (1.3)
```

Consequently, in the norm sequence algebra

```text
Q=product_m B(H) / direct-sum_m B(H),                 (1.4)
```

the commuting unitaries

```text
V_j=[(V_(m,j))_m]
```

define an injective unital star homomorphism

```text
Phi:C(T^k) -> Q,       Phi(z_j)=V_j.                   (1.5)
```

It is therefore completely isometric.

#### Proof

Joint functional calculus for the commuting powers in (1.1) gives the
upper bound

```text
||P(V_m)||<=||P||_infinity.                            (1.6)
```

Fix a unit vector `xi in H` and an integer `N>=1`.  Write

```text
P(z)^N=sum_g d_g z^g.
```

Mixing and (0.1) give

```text
||P(V_m)^N xi||^2
 =sum_(g,h) d_g conjugate(d_h)
      <U^(alpha_m(g-h))xi,xi>
 ->sum_g |d_g|^2
 =||P^N||_(L^2(T^k))^2.                               (1.7)
```

Since `||P(V_m)||^N>=||P(V_m)^N xi||`,

```text
liminf_m ||P(V_m)||
 >= ||P^N||_2^(1/N)
 = (integral_(T^k)|P|^(2N))^(1/(2N)).                 (1.8)
```

Letting `N->infinity` gives the reverse inequality to (1.6), proving
(1.3).  Equation (1.3) makes the polynomial map in (1.5) isometric, so it
extends to an injective star homomorphism on `C(T^k)`.  Every injective
star homomorphism of C-star algebras is completely isometric.  QED.

This result is stronger than weak convergence of the joint spectral
measures.  Each finite-stage joint spectrum lies on the one-dimensional
subtorus

```text
{(z^a_(m,1),...,z^a_(m,k)):z in T},                   (1.9)
```

but these subtori become norm-determining for every fixed continuous
function.  No proper quotient of `C(T^k)` survives the moving cyclic
embedding.

---

## 2. The regular Hilbert sector and moment matrices

Fix a nonprincipal ultrafilter `omega` and let `H_omega` be the Hilbert
ultrapower.  Define on elementary tensors

```text
W(delta_g tensor xi)=[(U^(alpha_m(g))xi)_m],
W:l^2(Z^k) tensor H -> H_omega.                        (2.1)
```

### Proposition 2.1 (regular representation with full multiplicity)

The map `W` is an isometry.  If

```text
mathcal V_j[(xi_m)]=[(U^(a_(m,j))xi_m)],               (2.2)
```

then

```text
mathcal V_j W = W(lambda(e_j) tensor I_H).             (2.3)
```

#### Proof

For `g,h in Z^k` and `xi,eta in H`,

```text
<U^(alpha_m(g))xi,U^(alpha_m(h))eta>
 =<xi,U^(alpha_m(h-g))eta>
 ->1_(g=h)<xi,eta>.                                   (2.4)
```

This proves isometry on finite sums and hence (2.1).  Equation (2.3) is
the exact finite-stage identity
`alpha_m(g+e_j)=alpha_m(g)+a_(m,j)`.  QED.

In particular, for fixed vectors `xi_p` and sites `g_p`, every finite block
Toeplitz matrix has the limit

```text
[<U^(alpha_m(g_q-g_p))xi_q,xi_p>]_(p,q)
 ->[1_(g_p=g_q)<xi_q,xi_p>]_(p,q).                    (2.5)
```

It is the moment matrix of Haar measure on `T^k`, with coefficient
multiplicity `H`.  More generally, Theorem 1.1 says that every matrix
polynomial positivity or norm inequality in the limiting coordinate
unitaries is exactly the universal one for commuting unitaries.  A
Hankel presentation changes the placement of inverses but not this
conclusion.

Spectral simplicity of `U` is not retained as simplicity of the local
`Z^k` representation: (2.1) already has multiplicity `dim H`.  Conversely,
the R-140 algebraic stress system may be tensored with a Bernoulli action
without changing its top cell, so it can carry the same regular
multiplicity.  Spectral multiplicity therefore does not distinguish the
two origins.

---

## 3. The affine field inside a tracial ultrapower

Let `A=L^infinity(X,mu)` and let `theta` be the automorphism induced by
`T`.  In the tracial ultrapower `A^omega`, define

```text
beta_g([(x_m)])=[(theta^(alpha_m(g))(x_m))].           (3.1)
```

Then `beta` is an honest trace-preserving `Z^k`-action:

```text
beta_(g+h)=beta_g beta_h,       beta_(-g)=beta_g^(-1). (3.2)
```

For a constant representative `f in A`, write

```text
iota_g(f)=beta_g([(f)]).
```

For every fixed finite family,

```text
tau_omega(product_j iota_(g_j)(f_j))
 =lim_(m->omega) integral product_j
       T^(alpha_m(g_j))f_j dmu.                        (3.3)
```

Thus the full affine-field law, including its top cell, is precisely the
joint distribution of the subalgebras `iota_g(A)` in `A^omega`.  Pairwise
mixing says that distinct subalgebras are pairwise independent; it says
nothing about their full joint distribution.

Equations (3.1)--(3.3) explain why pure Koopman functional calculus cannot
see the defect.  The top coefficient uses multiplication of several
bounded elements from different copies.  The regular Hilbert sector in
Section 2 controls each pair, but multiplication on a moving singular
diagonal is not a continuous operation on the corresponding `L^2` weak
limits.  This is the same regular-versus-singular split recorded in R-114.

The remaining question is whether the word "constant" in (3.3) can itself
be recovered from abstract positivity or from the internal action.  The
next construction shows that it cannot.

---

## 4. One fixed mixing `T`, one nonstandard sign, and a nonzero top cell

Take the positive-parameter bilateral soft simplex field from R-140:

```text
nu_t=Law((X_g)_(g in Z^s)),       s=r-1,
0<t<1,                            rho=t^r!=0.           (4.1)
```

It is the Haar field with relation `1+u_1+...+u_s`, multiplied by iid
site signs of mean `t`.  Every set of fewer than `r` cells is iid fair and

```text
E_(nu_t) X_0 X_(e_1)...X_(e_s)=rho.                   (4.2)
```

Choose increasing finite sets `F_m` exhausting `Z^s` and numbers
`epsilon_m->0`.  The general-order cyclic approximation theorem of R-134,
followed by an independent finite-state Bernoulli noise factor, gives:

* an invertible mixing finite-state Markov shift `(Y_m,mu_m,S_m)`;
* a centered sign `f_m^(0) in L^infinity(Y_m)`;
* a homomorphism `alpha_m:Z^s->Z`, injective on `F_m`, with
  all nonzero differences on `F_m` of magnitude at least `m`;
* the total-variation estimate

  ```text
  d_TV(Law((f_m^(0) o S_m^(alpha_m(g)))_(g in F_m)),
       (nu_t)_(F_m)) < epsilon_m.                     (4.3)
  ```

The iid factor gives exactly the desired site-noise convolution because
the sampled integers are distinct on `F_m`.  Passing to a subsequence if
necessary, (0.1) holds for every fixed nonzero `g`.

Now form the countable product

```text
(Y,mu,T)=product_(m>=1)(Y_m,mu_m,S_m).                (4.4)
```

Let `f_m in L^infinity(Y)` be `f_m^(0)` on factor `m` and independent of
all other factors.  This is one fixed standard `Z`-automorphism `T`; only
the signs `f_m` move.

In `A^omega`, `A=L^infinity(Y)`, put

```text
F=[(f_m)],
beta_g([(x_m)])=[(T^(alpha_m(g))x_m)].                (4.5)
```

### Theorem 4.1 (exact cyclic-local top model)

The element `F` is a centered selfadjoint unitary, `beta` is an internal
`Z^s`-action by moving powers of the one fixed `T`, and

```text
Law_tauomega((beta_g F)_(g in Z^s))=nu_t.             (4.6)
```

In particular,

```text
tau_omega(F beta_(e_1)F ... beta_(e_s)F)=rho!=0,       (4.7)
```

while every proper cell family is product.

#### Proof

All algebraic assertions in (4.5) hold coordinatewise.  Given a finite
`F subset Z^s`, one has `F subset F_m` for all large `m`, and (4.3) says
that every bounded cylinder moment of the corresponding coordinate family
converges to its `nu_t` value.  Taking the ultralimit proves (4.6), hence
(4.7) and all proper-product statements.  QED.

This model retains more than an operator-valued double array.  It is an
abelian tracial probability algebra, all products and conditional
expectations are positive, every `beta_g` is a probability-algebra
automorphism, all inverse and polynomial word identities are exact, and
the top cell is a fixed nonzero scalar.  Thus no finite positivity or
higher-multiplication identity formulated solely in `(A^omega,F,beta)` can
distinguish it from a putative affine-field obstruction.

---

## 5. Why the moving sign cannot be made fixed in this model

The finite-state mixing Markov shifts used above are mixing of all orders.
For completeness, a cylinder correlation is evaluated by inserting powers
of the transition matrix between its ordered blocks; irreducibility and
aperiodicity give

```text
P^n -> 1 tensor pi,
```

and iterating this factorization handles every finite number of blocks.

### Proposition 5.1 (the product `T` is mixing of all orders)

The countable product transformation (4.4) is mixing of every finite order.

#### Proof

First take bounded observables depending on only finitely many product
factors.  Their correlation is a correlation in a finite product of
finite-state mixing Markov shifts.  A finite product is again mixing of
all orders, either by multiplying cylinder correlations or by applying the
preceding transition-matrix argument to the product chain.

For arbitrary bounded observables `G_1,...,G_q`, approximate each in `L1`
by a bounded finite-factor cylinder `G_j^(J)`.  For functions bounded by
one, under every joining and for every time tuple,

```text
|integral product_j G_j - integral product_j G_j^(J)|
 <=sum_j ||G_j-G_j^(J)||_1.                           (5.1)
```

The same estimate controls the product of the means.  Take the separated
time limit for the cylinders and then let the approximation error tend to
zero.  QED.

It follows immediately that no fixed bounded observables in the standard
algebra `A` can reproduce (4.7) along a separated sequence.  This is not an
appeal to the multiple-mixing conjecture; it is the elementary Markov and
finite-cylinder proof above.

There is also an exact Hilbert-space diagnosis.  The signs `f_m` are
centered unit vectors on mutually independent product factors, hence form
an orthonormal sequence.  For every fixed `h in L^2(Y)`, Bessel's
inequality gives

```text
<f_m,h> ->0,
||f_m-h||_2^2 ->1+||h||_2^2.                          (5.2)
```

Consequently

```text
dist_(L2(A^omega))(F, constant diagonal L2(A))=1.      (5.3)
```

In particular `F` has no constant representative and no strongly
convergent standard representative.  Encoding the factors linearly into
one `L2` observable necessarily gives coefficients tending to zero;
arbitrary nonlinear encodings are covered by Proposition 5.1 through
finite-factor approximation.

One could try to replace the product (4.4) by a coupling which transports
the `m`-th approximating sign into one fixed observation window without
attenuation.  Such a coupling must preserve a fixed nonproduct `r`-cell
coefficient across separated powers while keeping twofold mixing.  That is
no longer a conversion of the cyclic-local model: it is precisely a
candidate order-`r` counterexample (or, contrapositively, the required
order-reduction theorem).

---

## 6. Tests against R-140, R-114, and R-078

### R-140

Theorem 4.1 realizes the entire soft bilateral `Z^(r-1)` field, not just
its elementary top moment, as an internal local limit of powers of one
fixed mixing `T`.  Therefore the fixed-source, axis-symmetric,
proper-product, Frobenius, and tail-code identities of R-140 all coexist
with cyclic polynomial functional calculus.  What fails is exactly the
constant-standard-observable clause.

### R-114

At every coordinate stage and in the ultrapower,

```text
beta_(-g)beta_g=Id.
```

On the regular sector of Proposition 2.1, balanced Laurent words are the
identity and nonzero group words have Haar/weak-zero coefficients.  Yet
(4.7) survives in multiplication of bounded elements.  Thus the complete
same-index inverse and Gram ledger of R-114 is shared by the model and does
not promote regular Hilbert convergence to the singular top product.

### R-078

The moving signs in Section 4 are a literal gliding-hump sequence.  The
cyclic `C(T^k)` copy controls polynomials in the Koopman powers, whereas
R-078's Fredholm cross corner contains multiplication by a moving bounded
sign and its noncompact leakage.  Theorem 1.1 supplies no reducing
projection for that multiplier, and Theorem 4.1 shows that a scalar top
corner can coexist with the full universal cyclic functional calculus.
Promoting the cross corner to a Calkin-multiplicative map would still erase
(4.7) and is not forced by cyclicity.

---

## 7. Exact frontier

The strongest conclusions of this branch are:

1. every relation-free moving embedding of one fixed mixing Koopman
   unitary has the full universal commuting-unitary C-star norm;
2. its Hilbert ultrapower contains the regular `Z^k` representation with
   full multiplicity;
3. all positive moment, inverse-word, and multiplication constraints,
   together with a fixed nonzero top cell, occur in an exact internal model
   built from powers of one fixed standard mixing transformation;
4. that model is excluded from the original problem solely because its
   top sign is nonconstant in the sequence coordinate, while the original
   measurable sets/functions give constant diagonal elements.

Therefore a successful operator proof must establish a **constant-diagonal
descent theorem**: from the one-generator internal action and a top defect
whose role witnesses are constant standard elements, derive a fixed
standard lower-order witness or a strong compactness statement.  Theorem
4.1 refutes the same assertion for arbitrary ultrapower elements, and
Proposition 5.1 proves that the product local model cannot be repaired by a
fixed observable.

Merely invoking simultaneous functional calculus, complete positivity,
spectral multiplicity, Toeplitz/Hankel positivity, same-index inverses, or
finite higher-multiplication correspondences cannot supply that descent.

---

## 8. Quantifier and circularity audit

1. Condition (0.1) is for every fixed nonzero lattice vector; no moving
   kernel vector is inserted into mixing.
2. The norm proof fixes `P` and then `N` before sending `m->infinity`; only
   afterward is `N->infinity` used.
3. The cyclic-local top model uses one fixed standard product `T`; the
   exponent homomorphism and the observable representative move with the
   sequence index.
4. The total-variation errors in (4.3) tend to zero on an exhaustion, so
   (4.6) holds for every fixed finite cylinder, not merely on a subsequence
   depending on the cylinder.
5. Proposition 5.1 is an independent special-class proof of all-order
   mixing and does not invoke the target conjecture.
6. No claim is made that an arbitrary mixing `T` admits constant-diagonal
   descent.  Proving that claim with a retained top coefficient would be
   the missing theorem.

