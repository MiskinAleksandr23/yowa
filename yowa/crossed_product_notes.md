# Crossed-product and operator-algebraic round

This note tests whether positivity, conditional expectations, compact
coefficient maps, noncommutative martingales, or asymptotic-abelian arguments
upgrade ordinary mixing to all separated words.  It keeps the distinguished
single implementing unitary visible; an abstract inclusion that forgets that
unitary loses part of the problem.

Let

```
A = L^infinity(X,mu),       alpha(a)=a o T,
M = A crossed_product_alpha Z,
u a u^* = alpha(a),         B = L(Z)=W^*(u),
```

and let `tau` be the canonical trace.  We use

```
E_B(a u^k)=tau(a)u^k.                                      (1)
```

All formulas first hold on bounded functions and algebraic crossed products;
the indicated `L^2` extensions then follow by density.

## 1. Exact encoding of every separated correlation

Normalize one of the times to zero and write the remaining absolute times as

```
s_0=0, s_1,...,s_r,       d_j=s_j-s_(j-1).
```

Then

```
tau(a_0 u^{d_1} a_1 u^{d_2} ... u^{d_r} a_r u^{-s_r})
 = int a_0 alpha^{s_1}(a_1)...alpha^{s_r}(a_r) dmu.       (2)
```

The hypothesis on the time tuple is exactly

```
min_{i<j}|s_i-s_j| -> infinity.                            (3)
```

Negative times cause no change in (2).  By expanding
`a_i=tau(a_i)1+a_i^0`, an induction at a least failed order reduces the
failure to a closed alternating word in which all `a_i` are centered and
every proper coordinate subword has the product limit.  Thus the original
problem is exactly a higher alternating-coefficient problem for the one
Haar unitary `u`; (2) is a reformulation, not by itself an advance.

For two letters,

```
E_B(a u^n b)=tau(a alpha^n(b))u^n.                        (4)
```

Consequently mixing of `T` is equivalent to (4) tending to zero in `L^2(B)`
for every centered `a,b` as `|n|->infinity`.

## 2. The associated inclusion is mixing, but inclusion mixing is only a
##    two-letter statement

Recall that an inclusion `B subset M` is mixing if, whenever unitaries
`v_j in B` converge weakly to zero,

```
||E_B(x v_j y)||_2 -> 0       for all x,y in M minus B.    (5)
```

### Proposition 1

The action `T` is mixing if and only if `B=L(Z) subset A crossed_product Z`
is a mixing inclusion.

**Proof.** The reverse implication follows from (5) with `v_j=u^{n_j}` and
`x,y` centered in `A`.  For the forward implication it is enough first to
take `x=a u^p`, `y=b u^q` with `tau(a)=tau(b)=0`.  If

```
v_j=sum_k c_(j,k)u^k,
```

then

```
||E_B(x v_j y)||_2^2
 = sum_k |c_(j,k)|^2 |tau(a alpha^{p+k}(b))|^2.           (6)
```

The correlation factor is small off a fixed finite set by mixing, while
weak convergence of `v_j` makes each coefficient on that finite set tend to
zero.  Approximation by finite Fourier sums proves (5).  QED.

For centered `a,b in A`, define

```
K_(a,b):L^2(B)->L^2(B),       K_(a,b)(z)=E_B(a z b).
```

On the Fourier basis,

```
K_(a,b)(u^n)=tau(a alpha^n(b))u^n.                        (7)
```

Thus mixing makes every such two-letter coefficient operator compact: it is
a diagonal operator whose diagonal tends to zero.  This is a genuine exact
operator consequence of twofold mixing.

It does not give joint compactness of the multilinear maps

```
(v_1,...,v_(r-1)) |->
 E_B(a_0 v_1 a_1 ... v_(r-1) a_(r-1)).                  (8)
```

Fixing all variables but one gives a two-letter mixing problem, but the
compact operator changes with the other variables.  The scalar model

```
beta(e_i,e_j)=1_(i=j)       on l^2(N) x l^2(N)            (9)
```

is separately compact/weakly continuous and satisfies Cauchy--Schwarz and
positivity, while `beta(e_i,e_i)=1`.  In time notation the diagonal choice
corresponds to gaps `(n,n)` and absolute positions `(0,n,2n)`, which are
fully pairwise separated.  Hence separate compactness is exactly the wrong
quantifier.

Even unital positivity and an `L^infinity` bound do not remove this diagonal
model.  On `B_0=L^infinity(T)` define the Markov map

```
Psi(f tensor g)(z)=int_T f(w)g(z^2 w^{-1})dw.             (9a)
```

It is unital, positive, normal, trace preserving, and
`||Psi(f tensor g)||_infinity<=||f||_infinity||g||_infinity`; each
one-coordinate restriction is scalar.  For the Haar character `q(z)=z`,

```
Psi(q^n tensor q^d)=1_(n=d) q^{2n}.                       (9b)
```

Thus the fully positive coefficient array vanishes with either exponent
tending to infinity while the other is fixed, but is identically nonzero on
the separated arithmetic-progression diagonal.  This is an operator-valued
version of (9), not merely an arbitrary scalar bilinear form.

## 3. Uniform mixing for moving observables is false even for Bernoulli

Any induction that replaces (5) by a supremum over its moving outer factors
inserts a false assertion.  On a nonatomic mixing system choose a centered
unitary `w in A`.  For every `n`, put

```
x_n=alpha^n(w^*),       y=w.
```

Both have zero `B`-expectation, but

```
E_B(x_n u^n y)=u^n,       ||E_B(x_n u^n y)||_2=1.         (10)
```

Thus

```
sup_{||x||,||y||<=1, E_Bx=E_By=0} ||E_B(xu^ny)||_2
```

never tends to zero.  This counterexample works in a Bernoulli crossed
product, so neither positivity nor especially good mixing of the underlying
example repairs the invalid uniformization.

In the desired word, the moving factor is more structured than an arbitrary
`x_n`; that structure must be used explicitly.  Ordinary inclusion mixing
does not control it.

## 4. The weak limit is a Markov intertwiner, not a homomorphism

For a separated pair `(a_m,b_m)`, define on `A bar_tensor A`

```
Phi_m(F)(x)=F(T^{a_m}x,T^{b_m}x).                        (11)
```

Each `Phi_m` is a unital normal star homomorphism.  For algebraic tensors
`z,w`, twofold mixing of the difference `b_m-a_m` gives

```
tau(Phi_m(z)^* Phi_m(w))
 -> (tau tensor tau)(z^*w).                              (12)
```

After diagonal extraction, `Phi_m` has a point-ultraweak limit `Phi` on a
countable dense algebra and an `L^2` contraction extension.  It satisfies

```
Phi(1)=1,   Phi is positive,
tau Phi=tau tensor tau,
Phi(alpha tensor alpha)=alpha Phi,                      (13)
Phi(a tensor 1)=tau(a)1,
Phi(1 tensor b)=tau(b)1.                                (14)
```

Moreover

```
lim_m int c Phi_m(a tensor b)dmu
 = int c Phi(a tensor b)dmu                             (15)
```

is the limiting three-point correlation.  The order-three conclusion is
equivalent to every such cluster map being

```
Phi(F)=(tau tensor tau)(F)1.                             (16)
```

Weak limits of homomorphisms need not be homomorphisms; (12) gives only an
asymptotic norm before taking a weak limit, and norm may be lost.

An exact nonproduct Markov test map is available on
`K=F_2^Z` with Haar measure and shift.  Put

```
Phi_XOR(a tensor b)(x)=int_K a(y)b(x+y)dmu(y).            (17)
```

It obeys (13)--(14).  If `chi` is a nontrivial character, then

```
Phi_XOR(chi tensor chi)=chi,                             (18)
```

so it is not (16).  It is the conditional-expectation operator of the
pairwise-independent joining `Law(X,Y,X+Y)`.  Adding independent biased
Bernoulli noise gives strict contractions

```
Phi_p(chi tensor chi)=(1-2p)chi,                         (19)
```

showing that a nonzero obstruction need not contain an equality case of
Kadison's inequality or a nontrivial multiplicative domain.

On standard atomless spaces, finite-partition splitting shows that
trace-preserving homomorphisms are point-weak dense in bistochastic Markov
operators: approximate a coupling matrix on finite partitions by cutting
source atoms into pieces and mapping them measure-preservingly to the target
atoms.  Therefore being a weak limit of abstract homomorphisms, together
with (13)--(14), does not isolate off-diagonal provenance.  What remains
special is that (11) uses two powers of the one fixed `alpha` at every stage.

## 5. An explicit mixing-inclusion model with a bad separated word

The following model tests every proposed assertion that uses only abstract
mixing of the inclusion, conditional-expectation positivity, amenability, or
pairwise separation of arbitrary group unitaries.

Let `H` be the compact subgroup of `F_2^{Z^2}` satisfying

```
x_(i,j)+x_(i+1,j)+x_(i,j+1)=0,                           (20)
```

with Haar measure, and let `G=Z^2` act by shifts.  This action is mixing.  A
short character proof is as follows.  Its dual module is

```
R=F_2[s^{+-1},t^{+-1}]/(1+s+t),                         (21)
```

which embeds in `F_2(s)` by `t=1+s`.  If two fixed nonzero characters had a
nonzero correlation along infinitely many distinct `g`, two resulting
monomial equalities in the domain `R` would give
`s^p(1+s)^q=1` for a nonzero `(p,q)`, impossible by the valuations at
`s=0` and `s=1`.  Density of characters proves mixing.

Form

```
M_2=L^infinity(H) crossed_product G,       B_2=L(G).
```

By Proposition 1 (with the same proof for a countable group action),
`B_2 subset M_2` is a mixing inclusion.  It is an amenable diffuse masa in a
finite tracial crossed product.  Let

```
f(x)=(-1)^{x_(0,0)},
g_m=(2^m,0),       h_m=(0,2^m).
```

The Frobenius identity in characteristic two gives

```
(1+s+t)^{2^m}=1+s^{2^m}+t^{2^m};                        (22)
```

hence

```
f alpha_(g_m)(f) alpha_(h_m)(f)=1 almost surely.         (23)
```

All of `g_m,h_m,g_m-h_m` leave every finite subset of `G`, but

```
E_(B_2)(f u_(g_m) f u_(h_m-g_m) f u_(-h_m))=1.          (24)
```

Thus abstract inclusion mixing, the full positivity of a finite von Neumann
algebra, conditional expectations, amenability, the masa property, and
pairwise separation do not imply the higher alternating-word estimate.
This is a `Z^2` action and is **not** a counterexample to the target.  It
pinpoints what an operator proof must retain: in the target all intervening
unitaries are powers of one distinguished `u`, not arbitrary escaping
unitaries in an abstract diffuse `B`.

The same construction in `Z^{r-1}`, with dual relation

```
1+s_1+...+s_(r-1),
```

has an `r`-letter relation at the positions `0,2^m e_1,...,2^m e_(r-1)`
and no two-site character relation.  Hence positivity cannot supply a formal
induction from proper word coefficients to the full coefficient.

## 6. Why the natural martingale and asymptotic-abelian steps do not apply

1. The Fourier cutoff onto exponents `[-N,N]` is not a conditional
   expectation onto a von Neumann subalgebra: its range is not closed under
   multiplication (`u^N u^N=u^{2N}`).  Fejer multipliers are completely
   positive approximations, but are neither idempotent nor a tower of
   sigma-algebras.  Hence the Fourier grading supplies no noncommutative
   martingale whose difference terms are the time blocks in (2).

2. A past filtration generated by a finite measurable partition is a real
   filtration, but triviality/relative independence of its tail is the
   `K`-type input that is not assumed.  Mixing alone gives no conditional
   expectation estimate uniform over the moving past/future algebras.

3. The algebra `A` is already exactly abelian, so commutators between all
   translated observables vanish.  This does not help with products of weakly
   null moving observables.  Claims that asymptotic abelianness plus mixing
   gives pointwise multiple clustering therefore require an additional
   uniform clustering hypothesis; the model (20)--(24) satisfies exact
   commutativity on its coefficient algebra and refutes the purely formal
   version.

4. The dual coaction records only total Fourier degree.  Every word in (2)
   is closed and has degree zero.  Its separated partial sums are data of the
   chosen alternating factorization, and disappear after multiplication.
   Positivity applied only to the final element cannot reconstruct those
   partial sums.

5. Multiplication is not a bounded map from the Hilbert tensor product to
   `L^2`.  On an equal `N`-atom partition of a nonatomic space,

```
F_N=sum_j 1_(I_j) tensor 1_(I_j),
||F_N||_(L^2 tensor_2 L^2)=N^(-1/2),
m(F_N)=1.                                                (25)
```

This is the operator version of the failure of joint compactness in (9).

## 7. Surviving lemma and exact unresolved step

The strongest consequences specific to this round are:

- the exact alternating-word formula (2) with the full pairwise-separation
  quantifier;
- equivalence of twofold mixing with the mixing inclusion `B subset M` and
  compactness of all fixed two-letter coefficient maps (7);
- the asymptotically trace-preserving homomorphisms (11)--(12) and their
  positive equivariant Markov cluster maps (13)--(15).

The first unresolved operator assertion is a **joint** compactness or
continuity statement for (8), restricted to powers of the one distinguished
unitary and to the special fixed outer coefficients in (2).  If it is stated
merely as vanishing of every separated closed word, it is exactly multiple
mixing and is circular.  Separate compactness, abstract mixing-inclusion
theorems, uniform moving-observable bounds, Fourier martingales, and
positivity alone are ruled out by (9), (10), and (20)--(24).

The route can be reopened only by a new identity that uses coherence of
integer powers of the single implementing unitary before the alternating
word is multiplied, and that is proved from ordinary mixing without a
uniform moving-set assumption.
