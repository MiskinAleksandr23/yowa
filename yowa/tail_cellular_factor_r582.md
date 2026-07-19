# R-582: tail cellular factors, finite plateaux, and moving generators

## 0. Verdict

Let

```text
R=F_2[u,u^(-1)],
g_N=gcd(P_m:m>=N),
B_N=sigma(Phi_(g_N)X),                                      (0.1)
```

where `X` is one stationary mixing fair-sign process and the normalized
nonunit tail gcds satisfy `g_N|g_(N+1)`.  The rows `P_m` have fixed weight,
escape pairwise, and have nonnegative coefficients

```text
nu_hat(P_m)>=rho>0.                                         (0.2)
```

This report asks whether the persistent characters can disappear through
the decreasing factor tower `(B_N)`, or whether their common tail factor
contradicts mixing.

R-167 already identified the actual finite fiber groups and proved their
eventual stabilization.  The new ledger here determines the exact
intersection and its fixed cellular subfactor, quantifies the number of
strict drops from one coefficient, classifies every relative link, and
tests the resulting plateau against target-preserving full-factor and
moving-inverse stresses.

There is an exact positive answer to the first question:

> **No genuine factor escape is possible once one fixed Fourier
> coefficient is nonzero.**

Write

```text
K_N=ker Phi_(g_N),
H_N={h in K_N:(tau_h)_*nu=nu}.                              (0.3)
```

Mixing gives the finite-fiber identities

```text
B_N=sigma(X mod H_N),
E(f|B_N)(x)=|H_N|^(-1)sum_(h in H_N)f(x+h),
H_N subset H_(N+1).                                        (0.4)
```

If `q` is any fixed Laurent polynomial with `nu_hat(q)!=0`, then every
`H_N` annihilates `q`.  Hence

```text
H_N subset ker Phi_q,
sigma(Phi_qX) subset intersection_N B_N,                    (0.5)
```

and the chain `(H_N)` has at most `span(q)` strict inclusions.  Thus the
decreasing syndrome factors stabilize modulo `nu` after finitely many
actual drops.  The index of the last drop is not uniformly bounded, but
the number of drops is.  For a fair mixing source every nonzero character
with nonzero mean is nonconstant, so (0.5) is a quantitatively nontrivial
fixed cellular tail factor.

This does **not** contradict mixing.  A shift factor can itself be mixing,
and the stabilized factor may be the whole source.  In fact the
Fourier-square normal form can be combined with the asymmetric tag of
R-170 so that, without loss in any hypothetical least-order obstruction,

```text
nu_hat(q)>=0 for every q,
H_N={0},
B_N=sigma(X)                       for every N.               (0.6)
```

The bad rows and all proper-row limits survive that reduction.  Therefore
no universal proof can force the intersection to be a **proper** factor.
In the strongest legal normal form every growing algebraic tail map is an
almost-surely invertible moving chart of the same mixing system.

The exact factor direction is

```text
g_(N+1)=g_N e_N,
Phi_(g_(N+1))=Phi_(e_N)Phi_(g_N),
B_(N+1) subset B_N.                                         (0.7)
```

Every strict link `B_N -> B_(N+1)` is a finite compact extension with
relative fiber `H_(N+1)/H_N`; it is not relatively weakly mixing unless
the link is trivial.  Relative mixing therefore supplies no decay theorem
inside the tower.

The stable and growing algebraic branches end differently.

1. If `g_N=g` eventually, the factor is literally fixed and
   `P_m=g a_m`.  A fixed nonunit divisor and separated bounded-weight
   products force `wt(a_m)->infinity`.  The bad coefficient becomes a
   moving high-complexity Fourier character of the fixed mixing syndrome
   process `Phi_gX`.
2. If `deg g_N->infinity`, the actual factors still reach a finite
   plateau.  The symbolic generators

   ```text
   Y_N=Phi_(g_N)X,
   Y_(N+1)=Phi_(e_N)Y_N                                    (0.8)
   ```

   keep moving; after the plateau each cellular map in (0.8) is a
   measure-theoretic isomorphism between their possibly different symbolic
   laws.
   Mixing has no uniformity over their moving characters or inverse
   decoders.

Escape through a truly decreasing tower is realizable only when the fixed
nonzero coefficient hypothesis is removed.  Fair Bernoulli measure with

```text
g_N=(1+u+u^2)^(2^N)                                        (0.9)
```

has fixed-weight-three separated filters, strictly decreasing `B_N`, and
trivial intersection, but every nontrivial Fourier coefficient is zero.
Conversely, a squared asymmetric Markov law is one fixed fair,
all-orders-mixing, Fourier-nonnegative source with trivial actual
stabilizers, so every growing tail tower is already the full factor; it
has no bad remote coefficients.  Biased Bernoulli Frobenius and the toral
top-only process separately realize persistence plus moving inverses while
missing, respectively, fairness/proper rows and mixing.

Thus R-582 proves a nontrivial fixed tail factor and finite factor plateau,
but not an order descent.  The remaining issue is not loss through the
intersection.  It is the moving-generator problem: standardize one of the
characters or inverse decoders in (0.8) into a fixed lower-order observable
without assuming a uniform mixing or locality modulus.

---

## 1. Tail ideals and the exact direction of the factor tower

Work additively on `F_2^Z`; sign characters are

```text
chi_p(x)=(-1)^((Phi_p x)_0).                                (1.1)
```

Normalize Laurent gcds by removing their lowest monomial.  Removing the
first generator from a tail makes the ideal smaller, so

```text
(g_(N+1)) subset (g_N),
g_N divides g_(N+1).                                        (1.2)
```

Write `g_(N+1)=g_Ne_N`.  Laurent cellular maps compose by polynomial
multiplication, giving (0.7).  This fixes the factor direction:

```text
B_(N+1)=sigma(Phi_(e_N)Phi_(g_N)X) subset B_N.               (1.3)
```

Reversing this inclusion is a common but fatal error.  The algebraic
kernels go in the opposite direction:

```text
K_N subset K_(N+1).                                         (1.4)
```

The normalization also makes `deg(g_N)` nondecreasing.  If it is bounded,
equal degrees plus divisibility force `g_N` to be eventually constant; if
it is unbounded, it tends to infinity.  These are exactly the stable and
growing branches treated in Sections 5 and 6.

The whole tail output family is exactly one gcd output.  Indeed, for
`m>=N`, write `P_m=g_Na_(m,N)`; then every `Phi_(P_m)X` is measurable from
`Phi_(g_N)X`.  Conversely Noetherianity gives a finite tail subfamily and
Laurent coefficients `b_j` with

```text
g_N=sum_j b_jP_(m_j).                                       (1.5)
```

The full translated processes `Phi_(P_(m_j))X` determine
`Phi_(b_jP_(m_j))X`, hence determine `Phi_(g_N)X`.  Therefore

```text
B_N=sigma(Phi_(P_m)X:m>=N, all coordinates).                 (1.6)
```

For every `m>=N`, the bad character has the exact representation

```text
chi_(P_m)(X)=chi_(a_(m,N))(Y_N),
Y_N=Phi_(g_N)X.                                             (1.7)
```

The quotient character in (1.7) depends on both indices.  Neither its
weight nor its support diameter is controlled by the fixed weight of
`P_m`.

## 2. Finite algebraic kernels versus actual conditional fibers

After normalization, let `D_N=deg g_N`.  The bilateral recurrence
`Phi_(g_N)h=0` is determined in both directions by `D_N` consecutive bits,
so

```text
|K_N|=2^(D_N).                                               (2.1)
```

Every element of `K_N` is periodic because the shift permutes this finite
kernel.  Define the actual stabilizer `H_N` by (0.3).

### Theorem 2.1 (exact conditional fiber)

For every `N`, conditional on `Y_N=Phi_(g_N)X`, the source is uniform on
one coset of `H_N`.  Consequently (0.4) holds.

#### Proof

Choose a common period `L` for `K_N`.  Translation by any `h in K_N`
commutes with `S^L`.  Since `nu` is mixing, both `nu` and `tau_hnu` are
ergodic for `S^L`; they are equal or mutually singular.  The equal
translates form the subgroup `H_N`.

Disintegrate `nu` over `Phi_(g_N)` and use a measurable section to identify
each algebraic fiber with `K_N`; write its conditional mass function as
`p_y`.  If `h notin H_N`, global singularity of `nu` and `tau_hnu`, followed
by uniqueness of disintegration over their common output law, says that
`p_y` and its `h`-translate are mutually singular for almost every `y`.
Because `K_N` is finite, if `p_y(k)` and `p_y(l)` were both positive on a
positive-measure set with `l-k=h notin H_N`, those two conditional laws
would overlap there, a contradiction.  Thus the support of `p_y` lies in
one `H_N`-coset.  Global invariance under `H_N` makes `p_y` invariant under
translation by `H_N`, hence uniform on that coset.  Averaging over it gives
(0.4).  QED.

Since `K_N subset K_(N+1)`, also

```text
H_N subset H_(N+1).                                         (2.2)
```

The actual factor drop is controlled by `H_N`, not by the possibly much
larger algebraic-kernel growth.

### Character projections

For every Laurent character, Theorem 2.1 gives the exact zero--one
projection

```text
E(chi_q|B_N)=
  chi_q,       if chi_q(h)=1 for every h in H_N,
  0,           otherwise.                                  (2.3)
```

There is no fractional attenuation at a finite fiber.  In particular,
`P_m in (g_N)` implies `K_N subset ker Phi_(P_m)`, so

```text
chi_(P_m) in L2(B_N)                 for every m>=N.          (2.4)
```

Statement (2.4) concerns a different character as `N` moves.  It alone
does not give one element of the intersection.

## 3. Intersection theorem and quantified finite stabilization

Let

```text
G=closure(union_N H_N) subset F_2^Z.                         (3.1)
```

The law `nu` is invariant under `G`: invariance under the union extends by
continuity on cylinder functions.  The intersection of the decreasing
factors has the exact description

```text
B_infinity:=intersection_N B_N=sigma(X mod G)       mod nu,  (3.2)
```

and

```text
E(f|B_infinity)(x)=integral_G f(x+h)dm_G(h).                   (3.3)
```

Indeed `L2(B_N)` is the fixed space of `H_N`; the intersection of these
fixed spaces is the fixed space of the closed group generated by their
union.

### Theorem 3.1 (one nonzero coefficient stops factor escape)

Let `q!=0` be fixed and suppose

```text
c=nu_hat(q)!=0.                                               (3.4)
```

Then

```text
G subset ker Phi_q,
sigma(Phi_qX) subset B_infinity,                              (3.5)
```

`G` is finite, and `(H_N)` has at most `span(q)` strict
inclusions.  Consequently `(B_N)` stabilizes modulo `nu` after at most
`span(q)` actual strict drops.

#### Proof

For `h in H_N`, invariance under `tau_h` gives

```text
c=integral chi_q(x+h)dnu(x)=chi_q(h)c.                       (3.6)
```

Thus `chi_q(h)=1`.  The group `H_N` is shift invariant (conjugate the
translation by the stationary shift), so applying the same identity to
every shift of `h` gives `Phi_qh=0`.  Hence
`H_N subset ker Phi_q`.  The latter group has `2^span(q)` elements, so the
closure `G` is a subgroup of this same finite group.  Every strict inclusion
of binary subgroups raises dimension by at least one; there can be at most
`span(q)` such inclusions.  Equation (2.3) shows that `chi_(u^tq)` belongs
to every `B_N` for every `t`, proving the fixed cellular-factor inclusion
in (3.5).  QED.

The theorem bounds the **number** of strict factor drops, not the first or
last index at which they occur.  Arbitrarily long algebraic plateaux can
separate the finitely many actual drops.

For a mixing fair-sign law,

```text
0<|nu_hat(q)|<1                  for every nonzero q with
                                 nonzero coefficient.        (3.7)
```

The upper inequality is exact.  Equality would make `chi_q` constant
almost surely; all its shifts would confine `X` to a finite affine
recurrence set.  A mixing probability on that finite set is a point mass,
which cannot have a fair coordinate.  Therefore

```text
||chi_q-E chi_q||_2=sqrt(1-|c|^2)>0                           (3.8)
```

is the explicit nonconstant norm retained inside `B_infinity`.

In the target, choose one fixed large `j` and take `q=P_j`.  The lower
bound in (0.2) supplies (3.4), so the theorem applies.  Persistent moving
characters do force a nontrivial fixed tail factor, although not a proper
one.

## 4. Relative mixing is unavailable at every strict link

The factor map from `B_N` to `B_(N+1)` has actual fiber

```text
F_N=H_(N+1)/H_N.                                             (4.1)
```

Conditional on `B_(N+1)`, the `B_N` point is uniform on one `F_N`-coset.
This follows by applying Theorem 2.1 to the two quotient descriptions
`X/H_N` and `X/H_(N+1)`.

### Proposition 4.1 (compact-link dichotomy)

If `F_N` is nontrivial, the extension `B_N over B_(N+1)` is not relatively
weakly mixing and hence not relatively mixing.  If `F_N` is trivial, the
two factors are equal modulo `nu`.

#### Proof

In the relatively independent square of `B_N` over `B_(N+1)`, the
difference of the two fiber points is uniform on `F_N`.  Under the
diagonal shift this difference is acted on by the finite shift
automorphism.  The event

```text
difference=0                                                (4.2)
```

is invariant and has probability `1/|F_N|`.  If `|F_N|>1`, the relative
square is not ergodic.  If `|F_N|=1`, (0.4) gives equality of the two
factor sigma-algebras.  QED.

Thus the tower has no nontrivial relatively mixing segment on which one
could apply a relative correlation-decay theorem.  Its strict steps are
finite compact extensions; after Theorem 3.1 there are only finitely many
of them.

The intersection factor inherits every already known mixing order because
it is a factor of `X`.  Conversely, the extension

```text
X -> B_infinity=sigma(X/G)                                  (4.3)
```

is finite isometric.  If `X` is weakly mixing and `B_infinity` mixed at a
failed order `r`, Rudolph's lifting theorem would make `X` mix at order
`r`.  Hence at a least failed order, `B_infinity` fails the same order.
This is a genuine factor descent when `G!=0`, but it does not lower the
order.  When `G=0`, (4.3) is the identity factor.

## 5. Stable tail gcd: fixed factor, escaping quotient complexity

Suppose

```text
g_N=g                 for every N>=N_0.                       (5.1)
```

Then `B_N=B=sigma(Phi_gX)` literally, before any measure-theoretic
stabilization theorem.  Write

```text
P_m=g a_m.                                                   (5.2)
```

If `g` is nonunit, the fixed row weights are bounded, and the sites of
`P_m` separate, then

```text
wt(a_m)->infinity.                                           (5.3)
```

To prove this, normalize `g` into `[0,D]` and suppose `wt(a_m)<=K`.
Partition `supp(a_m)` into components by gaps larger than `D`.  Each
component product has diameter at most `KD`, and different components
cannot cancel each other's endpoints.  For sufficiently separated `P_m`,
each nonzero component product would have to be one monomial.  A divisor
of a Laurent monomial is a unit, contradicting the choice of `g`.

Let `lambda=(Phi_g)_*nu`.  It is mixing and has nonnegative Fourier
transform, with

```text
lambda_hat(a)=nu_hat(ga).                                   (5.4)
```

Thus the target defect becomes

```text
lambda_hat(a_m)>=rho,
wt(a_m)->infinity.                                           (5.5)
```

The original fixed row weight has been traded for a growing character of
one fixed factor.  Ordinary mixing controls each fixed finite collection
of fixed observables; it has no estimate uniform over (5.5).

The primitive noisy recurrence is the sharp regular stress.  For
`g=1+u+u^2` and iid syndrome signs of mean `b in (0,1)`, the source is fair,
mixing of all orders, and Fourier nonnegative, while

```text
nu_hat(ga)=b^wt(a).                                         (5.6)
```

For the stable separated trinomials

```text
P_m=1+u^(3m+1)+u^(6m+2)=g(u^(3m+1)),                         (5.7)
```

the tail gcd is `g` and `wt(P_m/g)=4m+1`; hence the coefficients in (5.6)
decay.  The syndrome factor is simply the iid biased process and is a
nontrivial proper mixing factor.  This shows both that a nontrivial fixed
tail factor is compatible with mixing and that persistence in the stable
branch must be singular beyond the canonical recurrence class.

## 6. Growing gcd: a factor plateau with moving symbolic laws

Assume now

```text
deg(g_N)->infinity.                                         (6.1)
```

The algebraic kernels `K_N` grow without bound.  The actual groups `H_N`
nevertheless stabilize by Theorem 3.1; write their final value as `H` and
let `A` denote the quotient system `X/H`, whose sigma-algebra is

```text
sigma(A)=sigma(X/H)=B_infinity.                             (6.2)
```

For every sufficiently large `N`, the map

```text
i_N:A -> (F_2^Z,law(Y_N)),       Y_N=Phi_(g_N)X,             (6.3)
```

is a measure-space isomorphism onto its symbolic image.  Indeed its only
actual source ambiguity is `H`.  The successive cellular identity is

```text
Y_(N+1)=Phi_(e_N)Y_N,
e_N=g_(N+1)/g_N.                                            (6.4)
```

Because `Y_N` and `Y_(N+1)` generate the same factor, `Phi_(e_N)` has a
measurable inverse between their two laws.  It need not preserve either
law, have a bounded-radius inverse, or yield an automorphism of one fixed
symbolic process.

For `m>=N`, define

```text
a_(m,N)=P_m/g_N.                                            (6.5)
```

Then the exact moving-character identity is

```text
chi_(P_m)(X)=chi_(a_(m,N))(Y_N).                             (6.6)
```

At the diagonal `m=N`, `a_(N,N)` can have weight one, as in a Frobenius
chain with `g_N=P_N`.  This does not give a fixed one-site observable: the
generator `Y_N` changes with `N`, and its law is not identified with one
fixed generator law.

If `H=0`, every `Phi_(g_N)` is almost surely invertible on the source.  For
each fixed `N` and `epsilon>0`, martingale approximation gives a finite
radius decoder of `X_0` from `Y_N`, but neither (6.3) nor (6.4) bounds that
radius uniformly in `N`.  The biased Bernoulli Frobenius example makes the
failure quantitative.  With

```text
P_N=(1+u+u^2)^(2^N),       M=2^N,                            (6.7)
Y_j=X_j+X_(j+M)+X_(j+2M),                                  (6.8)
```

every map has an exact measurable inverse.  For a fixed output radius
`R<M/2`, only `Y_0` among `Y_[-R,R]` contains `X_0`, and the other triples
are disjoint.  If `P(X_0=1)=theta!=1/2` and

```text
q_0=2theta(1-theta),                                        (6.9)
```

the optimal local decoder error is the fixed positive number

```text
delta_theta=
 min((1-theta)(1-q_0),theta q_0)
 +min((1-theta)q_0,theta(1-q_0)).                            (6.10)
```

Thus exact compatible inverses can escape every fixed output window.  This
one Bernoulli law also has persistent coefficients on (6.7), but it misses
fairness and the proper-subrow zeros.

## 7. A target-preserving full-factor normal form

The possibility `H=0` is not merely an adversarial biased example.  It can
be imposed on any hypothetical homogeneous least-order obstruction while
retaining Fourier nonnegativity.

### Theorem 7.1 (nonnegative trivial-stabilizer reduction)

If a centered mixing least-order witness exists, then there is another
centered mixing witness at the same failed order and on the same separated
rows such that

```text
nu_hat(q)>=0                 for every q,
H_d(nu):={h in ker Phi_d:(tau_h)_*nu=nu}={0}
                              for every nonzero d.             (7.1)
```

Consequently every tail syndrome factor of the new witness is the whole
source.

#### Proof

Apply the asymmetric threshold tag of R-170.  It preserves all proper-row
zero limits and changes the bad coefficient only by one fixed nonzero
scalar.  The resulting centered sign process `Y` is mixing through every
previously known order and has fixed adjacent coefficients

```text
c_2=E Y_0Y_1!=0,
c_3=E Y_0Y_1Y_2!=0.                                        (7.2)
```

Take two independent copies and multiply their signs coordinatewise;
call the output `Z`.  This is a factor of the Cartesian square, so it
retains the same mixing orders and centeredness.  Fourier coefficients
square exactly:

```text
nu_Z_hat(q)=nu_Y_hat(q)^2>=0.                                (7.3)
```

Every proper-row limit remains zero and the bad coefficient becomes its
positive square.

If a periodic flip `h` preserved `nu_Z`, the nonzero squared coefficient
at `1+u` would give

```text
h_n+h_(n+1)=0             for every n,                        (7.4)
```

so `h` is constant.  The nonzero coefficient at `1+u+u^2` then gives
`3h_n=h_n=0`.  Thus `h=0`.  Every algebraic kernel consists of periodic
points, proving (7.1).  Theorem 2.1 now gives
`sigma(Phi_dZ)=sigma(Z)` for every nonzero `d`.  QED.

Theorem 7.1 rules out a proposed conclusion of the form

```text
persistent top-only characters force B_infinity to be a proper factor.   (7.5)
```

Such a conclusion fails as a universal reduction even inside the exact
nonnegative homogeneous normal form.  What is forced is a nontrivial
intersection; in the trivial-stabilizer reduction that intersection is
the entire counterexample.

## 8. Exact stationary and algebraic stresses

### 8.1 Haar Frobenius escape: a genuinely decreasing tower

Let `X` be fair Bernoulli and put

```text
h=1+u+u^2,
g_N=h^(2^N)=1+u^(2^N)+u^(2^(N+1)).                           (8.1)
```

These are fixed-weight-three pairwise-separated filters and
`g_N|g_(N+1)`.  Haar measure is invariant under every kernel translation,
so

```text
H_N=K_N,
B_N=sigma(Phi_(g_N)X).                                      (8.2)
```

The inclusions are strict.  In the Haar Walsh basis, `L2(B_N)` is spanned
by characters in the ideal `(g_N)`.  Since `deg g_N->infinity`, every
fixed nonzero Laurent polynomial eventually has degree smaller than
`g_N` and cannot belong to `(g_N)`.  Therefore

```text
intersection_N B_N is trivial.                              (8.3)
```

This is one fixed mixing source realizing complete escape through the
decreasing tail tower.  It violates exactly the fixed nonzero coefficient
hypothesis: every `nu_hat(g_N)=0`, and indeed every nontrivial Haar
coefficient is zero.  Theorem 3.1 explains why the example cannot be
modified to retain even one fixed nonzero Fourier character while keeping
the same factor escape.

### 8.2 Squared asymmetric Markov: every growing tower is full

Take the centered primitive order-two Markov sign process with stationary
pair probabilities

```text
P(00)=P(11)=3/10,
P(01)=P(10)=1/5,                                           (8.4)
```

and transitions

```text
P(1|00)=2/5,  P(1|01)=3/10,
P(1|10)=2/5,  P(1|11)=4/5.                                  (8.5)
```

It is primitive, centered, and mixing of all orders.  Its adjacent
coefficients are

```text
E L_0L_1=1/5,
E L_0L_1L_2=-6/25.                                         (8.6)
```

Convolve the law with an independent copy.  The resulting sign process is
still centered and mixing of all orders, and all its Fourier coefficients
are squares.  In particular the coefficients in (8.6) become

```text
1/25,                  36/625.                              (8.7)
```

The two supports `1+u` and `1+u+u^2` have unit gcd.  Any translation
symmetry must annihilate both and is therefore zero.  Hence for this one
fair Fourier-nonnegative source

```text
sigma(Phi_gX)=sigma(X)          for every nonzero g.           (8.8)
```

In particular every stable or growing tail syndrome tower is a constant
full factor even though its cellular generators can have arbitrarily large
algebraic kernels.  The process is all-order mixing and therefore misses
the persistent separated bad characters; it isolates the exact missing
input in any factor-only contradiction.

### 8.3 Biased Bernoulli and toral top-only boundaries

Biased Bernoulli with the Frobenius trinomials (6.7) is one fixed mixing
law with

```text
nu_hat(P_N)=(E X_0)^3!=0,
H_N=0,
B_N=sigma(X)                 for every N.                     (8.9)
```

It realizes persistence, strict algebraic gcd growth, compatible exact
inverses, and moving-decoder nonlocality (6.10).  It misses centeredness and
proper-row product laws.

The toral top-only process of R-148/R-219 instead has fair coordinates,
zero proper moments, and a fixed positive coefficient on the same
Frobenius trinomials.  Its periodic stabilizer is trivial, so again every
`B_N` is the full source.  Its invariant toral slope makes it nonmixing.
Together the two models show that factor direction, finite kernels, exact
inverse compatibility, fairness, and the full top-only Fourier table do not
replace the one remaining fixed-source mixing input.

### 8.4 Stable primitive recurrence

The model in Section 5 is the complementary proper-factor stress.  It is
one fixed fair, Fourier-nonnegative, all-order-mixing source with a stable
nonunit tail factor and nontrivial actual kernel `H=K_g`.  The tail factor
is iid biased and the extension is finite compact, not relatively weakly
mixing.  Its separated coefficients attenuate by the exact quotient
weight.  Thus both extremes are realized by ordinary mixing systems:

```text
proper fixed compact quotient + attenuation,
full moving inverse plateau   + no tail loss.                 (8.10)
```

Persistent top-only coefficients in one fair mixing source would have to
evade both regular classes.

## 9. What the persistent characters do and do not prove

It is worth separating three superficially similar statements.

1. For every `N`, all characters `chi_(P_m)`, `m>=N`, are `B_N`-measurable.
   This is the algebraic factorization (2.4), but the character changes
   with the tail.
2. One fixed `q` with `nu_hat(q)!=0` is measurable from **every** `B_N`.
   This is the actual-symmetry theorem (3.5) and gives a genuine element of
   the intersection.
3. No fixed proper subrow, low-weight character, or bounded-radius decoder
   is thereby found in the intersection.  The fixed `q` can be one large
   early bad row, and its whole shift factor can be mixing.

The martingale convergence theorem alone proves only convergence of
`E(f|B_N)` for fixed `f`.  Here Theorem 2.1 makes each character projection
zero or exact, and Theorem 3.1 makes the whole martingale plateau after
finitely many factor drops.  It still does not permit inserting the moving
test `f_N=chi_(P_N)` into a fixed-`f` limit.

Similarly, equality of the factor sigma-algebras after the plateau does
not identify their coordinate laws:

```text
law(Phi_(g_N)X) need not equal law(Phi_(g_(N+1))X).           (9.1)
```

The map `Phi_(e_N)` is an isomorphism between the two laws, not a cellular
fixed point of either law.  Applying the low-weight CA fixed-point theorem
would require equality in (9.1) or a genuine cycle after identifying one
fixed generator.  Neither follows from factor equality.

## 10. Exact frontier

The tail-cellular factor route yields the following final ledger.

* **Proved:** the tower direction, gcd-output equivalence, exact finite
  conditional fibers, zero--one character projections, the intersection
  quotient, at most `span(q)` strict factor drops from one nonzero
  coefficient, and the compact/non-relative-mixing nature of every strict
  link.
* **Stable gcd:** the fixed syndrome factor retains the obstruction only
  in quotient characters of diverging complexity.
* **Growing gcd:** all actual factor loss stops after finitely many stages;
  algebraic growth survives as moving almost-sure inverse charts of one
  mixing factor.
* **No universal proper-factor conclusion:** the target-preserving
  nonnegative trivial-stabilizer reduction makes every `B_N` the full
  source.
* **Exact escape stress:** Haar Frobenius towers have trivial intersection,
  but exactly because they have no nonzero Fourier coefficient.

The first unproved implication is now precisely

```text
one fixed mixing source + persistent top-only moving characters
  => one fixed bounded-complexity character/decoder or a repeated
     cellular generator law inside the plateau factor.                     (10.1)
```

This is not compatible-frame selection: the intersection and a fixed
tail observable have already been obtained.  What is missing is a
uniformity/locality theorem converting the moving symbolic representations
of that factor into one fixed lower-order detector.  Biased Bernoulli gives
exact inverse decoders with the positive radius lower bound (6.10), and the
target-preserving reduction permits the full-factor branch, so (10.1)
would have to use the fair proper-subrow origin essentially.

No higher-order mixing conclusion or Rokhlin counterexample is claimed.

## 11. Verification artifacts

`verify_r582_tail_factor_algebra.py` checks:

* `Phi_(g_(N+1))=Phi_(e_N)Phi_(g_N)` on exhaustive finite cyclic words and
  the corresponding divisibility direction;
* exact `2^deg(g)` bilateral recurrence kernels;
* the zero--one average of a character over a finite cellular kernel;
* stable-gcd quotient weights and diagonal Frobenius quotients;
* strict Haar Frobenius ideals and disappearance of every fixed finite
  character.

`verify_r582_stationary_factor_stresses.py` checks:

* the stationary asymmetric order-two Markov table and its exact adjacent
  pair/triple coefficients;
* elimination of every periodic flip by those two coefficients;
* exact convolution-square preservation of every pure-top row law and all
  proper zeros;
* the invariant zero-difference event in every nontrivial finite relative
  fiber;
* the biased Bernoulli fixed-radius Bayes error formula (6.10).

Both checkers pass.  Infinite mixing and factor-disintegration statements
are proved in the report and are not inferred from finite experiments.
