# R-574: convolution tangents, peripheral escape, and the Laurent wall

## 0. Verdict

Work in the R-566 Fourier-square normal form.  Thus a stationary centered
sign law `nu` on the Boolean compact group `{-1,1}^Z` has

```text
phi(a)=int chi_a dnu >=0                                      (0.1)
```

for every finite Laurent support `a`, is mixing through all already known
lower orders, and has escaping separated weight-`r` supports with a fixed
positive coefficient.  There is a canonical sharp tail level

```text
rho_* =lim_(R->infinity)
        sup{phi(a):wt(a)=r, sep(a)>=R}>0.                     (0.2)
```

It is exactly the limiting norm of the convolution operator on the
decreasing weight-`r` tail subspaces.  Maximizing characters give weakly
null approximate eigenvectors at `rho_*`, and hence a genuine eigenvector
in a Hilbert ultrapower.  This is the strongest unconditional harmonic
extraction.

The three proposed closures do not follow.

1. For `0<rho_*<1`, the natural normalized tangent

   ```text
   tau_k=(nu^(*k)-Haar)/rho_*^k                              (0.3)
   ```

   has mass zero and cannot be a nonzero positive measure.  Restoring its
   zero Fourier coefficient to one destroys positive definiteness already
   on a `3 by 3` minor.  Keeping the whole scaled convolution measure
   positive gives mass `rho_*^(-k)` and no state normalization.
2. On windows large enough for R-404's Bochner bound, the guaranteed
   cross-shape scale after the `k`th convolution is `rho_*^(2k)`.
   Normalization at the one-row level `rho_*^k` kills it.  Exact
   primitive/Riesz models have finite
   Perron vectors which become uniform on growing windows and escape every
   fixed coordinate; no positive recurrent class on translated shapes is
   selected.
3. A normalized positive-definite peripheral limit would have a
   shift-invariant `1`-level set, hence a Laurent ideal.  But the normalized
   coefficients are not positive definite, and the sharp level need not be
   attained by any standard support.  In the ultrapower, the binomial
   multiplier also moves: if

   ```text
   q_mP_m=1+u^(L_m),
   ```

   then it sends the `rho_*` approximate eigenvector to a zero-level
   vector, because mixing gives `phi(1+u^(L_m))->0`.  The associated
   convolution/multiplier commutator has norm tending to `rho_*`, not zero.

The primitive recurrence with `P=1+u+u^2` is an exact mixing
Fourier-square stress.  Its normalized convolution powers do have a
positive **Hilbert-space** peripheral projection, but the range is the
first syndrome chaos, is not closed under products, and is not the Fourier
transform of a positive tangent state.  Its remote binomial coefficient is

```text
phi(1+u^(3q))=rho^(2q)->0.                                (0.4)
```

This stress is fixed-shape, and its Frobenius variants are stagewise; none
is claimed to realize the unresolved one-fixed-mixing-law conjunction with
infinitely many escaping `P_m`.

The route therefore produces an exact corona/ultrapower eigenvector and an
exact failure of Laurent intertwining, not a fixed remote pair coefficient.
It is independent of the random-current/network route and proves no order
descent or Rokhlin counterexample.

---

## 1. The sharp escaping level

Let

```text
R=F_2[u,u^(-1)]
```

index the Walsh characters.  Translation invariance says

```text
phi(u^t a)=phi(a).                                      (1.1)
```

For a support of weight at least two let `sep(a)` be its minimum internal
gap.  Define

```text
S_R={a in R:wt(a)=r, sep(a)>=R},
M_R=sup_(a in S_R)phi(a).                              (1.2)
```

The numbers `M_R` decrease and belong to `[0,1]`, so (0.2) exists.  The
R-566 bad sequence gives `rho_*>0`.  This definition is sharp in both
directions:

```text
limsup_m phi(A_m)<=rho_*                               (1.3)
```

for every escaping separated weight-`r` sequence, while an approximate
maximizer chosen successively from `S_m` gives a sequence `P_m` with

```text
sep(P_m)->infinity,       phi(P_m)->rho_*.             (1.4)
```

No compactness or attainment is hidden here.  A supremum over a countable
set need not be attained, and no finite Laurent polynomial belongs to
every `S_R`.

### 1.1 Convolution spectrum

Let `h` be Haar measure on the Boolean group and define on `L2(h)`

```text
(C_nu f)(x)=int f(xy)dnu(y).                           (1.5)
```

Since every Boolean group element is its own inverse, `C_nu` is
self-adjoint.  Its exact character diagonalization is

```text
C_nu chi_a=phi(a)chi_a.                               (1.6)
```

Thus (0.1) says that `C_nu` is a positive Hilbert-space contraction.  Put

```text
H_R=closed span{chi_a:a in S_R}.                      (1.7)
```

Then

```text
||C_nu|H_R||=M_R,
intersection_R H_R={0}.                               (1.8)
```

The second identity follows because the characters are an orthonormal
basis and the index sets have empty intersection.

Root-normalize (1.4).  The characters `e_m=chi_(P_m)` are distinct and
orthonormal, hence weakly null, while

```text
||(C_nu-rho_*)e_m||=|phi(P_m)-rho_*|->0.              (1.9)
```

For any free ultrafilter, therefore,

```text
e=[e_m] !=0,
C_nu^U e=rho_* e                                      (1.10)
```

in the Hilbert ultrapower.  This is a genuine positive-operator
eigenvector, but it is not a vector in the original `L2(h)`.

One can make the high-power statement equally exact.  Choose a further
diagonal with

```text
phi(P_(m(k)))/rho_*=1+o(1/k).                         (1.11)
```

Then

```text
rho_*^(-k) C_nu^k chi_(P_(m(k)))
 =(phi(P_(m(k)))/rho_*)^k chi_(P_(m(k)))
 =chi_(P_(m(k)))+o(1).                               (1.12)
```

Every vector in (1.12) still escapes weakly.  High powers retain a moving
eigencharacter; they do not turn it into a fixed character.

### 1.2 What ordinary normalized powers can do

Even the usual spectral theorem gives only a projection statement.  If,
in addition to the tail definition, one happened to know

```text
phi(a)<=rho_*       for every a!=0,                   (1.13)
```

then on the constants-orthogonal subspace

```text
rho_*^(-k)C_nu^k -> projection onto
closed span{chi_a:phi(a)=rho_*}                       (1.14)
```

strongly.  If the supremum is not attained, the strong limit is zero even
though every operator norm is one.  This is the diagonal model of spectral
mass escaping to infinity.

Condition (1.13) is not part of the problem.  If some fixed character has
`phi(b)>rho_*`, every normalization at `rho_*^k` already has a Fourier
coefficient growing like `(phi(b)/rho_*)^k`.  A spectral cutoff can remove
such local levels, but the cutoff is neither a probability law nor stable
under character multiplication.

## 2. Why the normalized tangent is not positive

Fourier coefficients of convolution powers are

```text
widehat(nu^(*k))(a)=phi(a)^k.                         (2.1)
```

For `0<rho_*<1`, the signed tangent (0.3) has

```text
widehat(tau_k)(0)=0,
widehat(tau_k)(a)=(phi(a)/rho_*)^k       (a!=0).      (2.2)
```

It has total mass zero.  A positive finite measure of mass zero is zero,
whereas (2.2) is nonzero on a maximizing diagonal.  Thus Fourier
nonnegativity of (2.2) is not positivity of the tangent measure.

There are only two obvious repairs, and both fail.

1. `rho_*^(-k)nu^(*k)` is a positive measure, but its mass and norm are
   `rho_*^(-k)`.  Renormalizing the mass returns `nu^(*k)` and removes the
   tangent scale.
2. Set the zero coefficient artificially to one:

   ```text
   t_k(0)=1,
   t_k(a)=(phi(a)/rho_*)^k       (a!=0).              (2.3)
   ```

   This need not be positive definite.

The second failure has a minimal exact witness.  Let two character signs
`X,Y` be independent with common mean `rho_*` in `(0,1)`.  Equivalently,
in the primitive recurrence below take

```text
a=P,             b=u^hP,
phi(a)=phi(b)=rho_*,       phi(a+b)=rho_*^2.          (2.4)
```

On the indices `{0,a,b}`, the purported normalized state has Gram matrix

```text
[ 1  1          1        ]
[ 1  1          rho_*^k  ]                              (2.5)
[ 1  rho_*^k    1        ].
```

Its determinant is

```text
-(1-rho_*^k)^2<0.                                    (2.6)
```

The positivity failure occurs for every `k`, not merely in a limiting
object.  It is the first obstruction in the route.

## 3. Total variation and the infinite-volume derivative

The normalization problem is not cured by weak-* compactness of signed
measures.  The primitive recurrence supplies an exact total-variation
audit.

Fix a normalized nonmonomial `P` and `0<b<1`.  Let `nu_(P,b)` be the law
obtained from iid syndrome signs `W_t` of mean `b` through

```text
chi_(u^tP)(X)=W_t,                                    (3.1)
```

with a uniform initial register.  Then

```text
widehat(nu_(P,b))(Pq)=b^wt(q),
widehat(nu_(P,b))(a)=0       if a notin (P).          (3.2)
```

Coordinatewise products multiply syndrome biases and preserve the uniform
register.  Hence

```text
nu_(P,b)^(*k)=nu_(P,b^k),
h=nu_(P,0).                                           (3.3)
```

The empirical syndrome average is almost surely `b^k` under the first law
and zero under Haar.  The two measures are mutually singular for every
finite `k`, even though both are mixing.  With total variation norm
`|sigma|(Omega)`,

```text
||nu_(P,b)^(*k)-h||_TV=2,
||(nu_(P,b)^(*k)-h)/b^k||_TV=2b^(-k).                (3.4)
```

Thus the normalized tangents have no bounded measure subnet.

The local limit explains the blowup.  On `M` syndrome coordinates, write
`w_i in {+-1}`.  The density relative to fair Haar is

```text
[product_(i<=M)(1+b w_i)-1]/b.                       (3.5)
```

As `b->0`, it converges to

```text
sum_(i<=M)w_i.                                       (3.6)
```

The Haar `L1` norm of (3.6) is

```text
E|sum_(i<=M)W_i| asymptotic sqrt(2M/pi).              (3.7)
```

Consequently the consistent cylinder derivatives cannot be the marginals
of one finite signed infinite-volume measure.  Pointwise convergence of
every fixed Fourier coefficient is not a total-variation tangent.

## 4. The Perron--Frobenius shape proposal

R-404's Bochner pressure can be applied after each convolution.  If
`M` checks have means at least `b_k` under `nu^(*k)`, the exact
all-one-vector bound is

```text
Avg_(i!=j) phi(P_i+P_j)^k
 >=[M b_k^2-1]/(M-1).                                 (4.1)
```

Along a maximizing diagonal one may take
`b_k=rho_*^k(1-o(1))`.  Thus a positive lower bound at the squared scale
requires windows with `M rho_*^(2k)->infinity`.  The cross coefficient is
forced only at scale

```text
rho_*^(2k).                                           (4.2)
```

After normalization at the one-check scale, this is

```text
rho_*^(2k)/rho_*^k=rho_*^k->0                        (4.3)
```

when `rho_*<1`.  More generally R-404's distinct `2s`-sum scale becomes
`rho_*^((2s-1)k)` after the same normalization.  High convolution powers
therefore suppress, rather than connect, the guaranteed cross-shape
network.

### 4.1 Exact Riesz/PF ledger

In (3.1), take the translated rows

```text
Y_j=chi_(u^jP)(X)=W_j.                                (4.4)
```

They are iid signs of mean `b`.  Under the `k`th convolution their Gram
matrix on `M` translations is exactly

```text
G_(M,k)(i,j)=
  1,       i=j,
  b^(2k),  i!=j.                                      (4.5)
```

Its Perron eigenvalue and transverse eigenvalue are

```text
lambda_PF=1+(M-1)b^(2k),
lambda_perp=1-b^(2k),                                 (4.6)
```

and the Perron vector is uniform.  For fixed `M`, (4.5) tends to the
identity and loses a distinguished recurrent direction.  If `M=M_k`
grows fast enough to retain a nontrivial row sum, the normalized uniform
vectors put vanishing mass on every fixed translation window.  Their only
translation-invariant limit is an infinite counting direction, not an
`ell1` probability or an `ell2` vector.

This is an exact one-dimensional stationary realization of the independent
Riesz table which makes R-404's squared scale sharp.  A finite PF theorem
does not supply tightness when the support-shape state space grows.

## 5. Hilbert peripheral projection versus a positive state

The same recurrence shows precisely what high powers can extract.  Take

```text
P=1+u+u^2,          0<rho<1.                          (5.1)
```

Every nonzero eigenvalue has the form `rho^wt(q)` on `Pq`.  Hence the
largest nonconstant eigenvalue is `rho`, attained exactly on

```text
E={u^tP:t in Z}.                                     (5.2)
```

On constants-orthogonal `L2(h)`,

```text
rho^(-k)C_(nu_(P,rho))^k
 -> projection onto closed span{chi_(u^tP):t in Z}   (5.3)
```

strongly.  This is a legitimate positive **operator** limit.

It is not a Markov or measure tangent.  If `s!=t`, then

```text
chi_(u^sP)chi_(u^tP)=chi_((u^s+u^t)P),
phi((u^s+u^t)P)=rho^2.                               (5.4)
```

Thus the range of (5.3) is not closed under multiplication.  Extending
its diagonal multiplier by value one at the constant character gives
exactly the non-positive-definite minor (2.5).  Operator positivity on
`L2(h)` is strictly weaker than positivity preservation or being the
Fourier transform of a probability state.

There is also no normalizable translation-invariant Perron vector in
(5.2): invariance would make its coefficients constant along `Z`, which is
neither a nonzero `ell2` vector nor an `ell1` probability.

## 6. The conditional peripheral-ideal lemma

There is a sharp positive result, but its hypothesis is exactly what the
normalization fails to provide.

### Lemma 6.1 (the `1`-level of a positive state)

Let `psi:R->[-1,1]` be positive definite with `psi(0)=1`.  Then

```text
H_psi={a:psi(a)=1}                                    (6.1)
```

is an additive subgroup.  If `psi(ua)=psi(a)`, it is a Laurent ideal.

#### Proof

In the GNS representation,

```text
||pi(a)xi-xi||^2=2(1-psi(a)).                         (6.2)
```

Thus `psi(a)=1` exactly when `pi(a)xi=xi`.  Stabilizers are subgroups.
Shift invariance closes the subgroup under multiplication by every
monomial, and finite binary addition then closes it under all Laurent
polynomials.  QED.

Every nonzero Laurent polynomial over `F_2` divides `1+u^L` after monomial
normalization for some `L`.  Therefore, if `H_psi` contains one nonzero
standard polynomial, it contains

```text
1+u^(qL)       for every q>=1.                        (6.3)
```

If the patched high-power coefficients (2.3) were positive definite and
had a standard peripheral polynomial, Lemma 6.1 would indeed force a
remote binomial at the same peripheral level, contradicting mixing.  The
argument is valid conditionally.  Equations (2.5)--(2.6) show why its
premise is false.

### 6.2 Nonattainment loses the support before the lemma starts

It may happen that every fixed `a!=0` satisfies `phi(a)<rho_*`, while a
moving sequence approaches `rho_*`.  Then any bounded pointwise normalized
limit on standard Fourier coordinates is just

```text
psi(0)=1,       psi(a)=0 (a!=0),                      (6.4)
```

the Haar state.  The sharp eigenvector survives only in (1.10).  A simple
abstract model is the diagonal convolution spectrum on a product of
independent biased bits with biases

```text
rho_j increasing to rho_*                            (6.5)
```

and no bias equal to `rho_*`: normalized powers converge strongly to zero
on every fixed vector, retain norm one, and have only the ultrapower
eigenvector `[e_j]`.  This model isolates the functional-analytic
nonattainment; it is not presented as the unresolved one-dimensional
dynamical law.

## 7. Laurent divisibility does not intertwine the spectrum

The ultrapower retains the moving support, so one can also retain its
moving binomial quotient.  This still gives no peripheral ideal.

For a nonzero Laurent polynomial `q`, define the Haar isometry

```text
V_q chi_a=chi_(qa).                                    (7.1)
```

It is an isometry because `R` is an integral domain.  It does not commute
with convolution:

```text
(C_nu V_q-V_q C_nu)chi_a
 =[phi(qa)-phi(a)]chi_(qa).                           (7.2)
```

Normalize the maximizing `P_m` as ordinary polynomials.  Finite-field
divisibility supplies `q_m` and `L_m` with

```text
q_mP_m=1+u^(L_m).                                     (7.3)
```

Since `sep(P_m)->infinity`, necessarily `L_m->infinity`.  Twofold mixing
and centering give

```text
phi(q_mP_m)=phi(1+u^(L_m))->0.                        (7.4)
```

Combining (1.4), (7.2), and (7.4),

```text
||(C_nu V_(q_m)-V_(q_m)C_nu)chi_(P_m)||->rho_*.      (7.5)
```

In the operator ultrapower, `V=[V_(q_m)]` maps the nonzero `rho_*`
eigenvector `[chi_(P_m)]` to a nonzero vector in the zero spectral sector.
The binomial identity is retained exactly, but peripheral spectral level
is not.  Any successful harmonic descent would therefore need a new
estimate making the moving cellular multipliers approximately intertwine
`C_nu`; positivity, stationarity, and divisibility give the opposite
ledger (7.5).

## 8. Primitive recurrence and Riesz stresses

For (5.1), polynomial division gives

```text
(1+u)(1+u+u^2)=1+u^3,
(1+u)(1+u^3+...+u^(3(q-1)))P=1+u^(3q).               (8.1)
```

The quotient in the second identity has exactly `2q` monomials.  Formula
(3.2) therefore yields (0.4).  This one law is centered, primitive,
mixing of all orders, and has nonnegative Fourier coefficients.  It is a
literal Fourier square: take syndrome bias `sqrt(rho)` in two independent
copies before coordinatewise multiplication.

It simultaneously verifies all of the negative ledgers:

1. top-normalized translated `P` characters have value one, but every
   two-character cross term has value `rho^k->0` after the `k`th power;
2. the patched normalized Fourier table fails the determinant (2.6);
3. the genuine Hilbert peripheral projection (5.3) is not an algebra;
4. finite PF vectors delocalize on growing translation windows;
5. the binomial coefficient pays its exact quotient weight `2q`.

For an escaping stagewise stress, put

```text
P_m=1+u^(2^m)+u^(2^(m+1)).                            (8.2)
```

The primitive law built separately from `P_m` has `phi_m(P_m)=rho`, and

```text
(1+u^(2^m))P_m=1+u^(3*2^m),
phi_m(1+u^(3*2^m))=rho^2.                             (8.3)
```

Every stage is mixing, but the law and its mixing range change with `m`.
This is the exact stagewise nonuniformity stress.  Patching the stages into
one fixed mixing law is precisely the open compatibility problem, so
(8.2) is not a counterexample to the R-566 conjunction.

## 9. The endpoint `rho_*=1`

At the endpoint, normalization by `rho_*^k` does nothing.  For a centered
mixing one-dimensional law, every fixed nonzero character has
`phi(a)<1`; equality would impose every translate of one finite recurrence
almost surely and leave a nontrivial finite deterministic factor.  Hence

```text
nu^(*k) ->h                                           (9.1)
```

weakly on all fixed cylinder functions.  Nevertheless one can choose a
moving diagonal with

```text
phi(P_(m(k)))^k->1.                                   (9.2)
```

Thus even the positive probability states retain the sharp level only on
moving observables and converge to Haar on every standard observable.

At level one, a fixed bounded Laurent multiple of an almost-sure sign is
again almost sure, but the binomial quotient `q_m` has no bounded weight.
This is the already identified near-one/bounded-certificate boundary; high
convolution powers add no quotient-load estimate.  No R-123 or R-404
near-one/spreading theorem is being reproved here.

## 10. Relation to R-123 and R-404

The present escape is analogous to, but distinct from, R-123.

- R-123 studies Koopman spectral measures of moving physical row vectors.
  An atom at dynamical eigenvalue one appears only in the weak limit of
  those changing measures, and it detects a nonergodic off-diagonal
  cluster.
- Here `C_nu` is a convolution operator on `L2(h)`.  Every Walsh character
  is already an exact eigenvector, and `rho_*` is escape in its **dual
  character index**, not concentration of a Koopman measure near time
  frequency one.  It exists without selecting the nonergodic-cluster
  branch and carries no extra one-`T` graph provenance.
- Both mechanisms yield weakly null approximate eigenvectors and a genuine
  ultrapower eigenvector but no fixed vector.  R-123's missing bounded
  diagonal multiplication is mirrored here by the maximally noncommuting
  moving multiplier in (7.5).

The relation to R-404 is also exact.  R-404 supplies positive density at
the squared cross-sum level and shows that bounded translated Laurent load
does not descend the arity in general.  R-574 does not repeat those
spreading results.  It asks whether high powers turn that density into a
peripheral recurrent class.  Equations (4.1)--(4.6) show that top-level
normalization instead erases the guaranteed cross edges, with the primitive
Riesz recurrence attaining the loss exactly.  The proposed peripheral
ideal would bypass R-404 only if the normalized tangent were a positive
state; Section 2 excludes precisely that new premise.

## 11. Strongest surviving statement

The harmonic route gives the following exact package.

**Theorem 11.1 (escaping convolution spectrum and peripheral wall).**

Under the R-566 one-sign Fourier-square hypotheses:

1. the sharp tail level (0.2) exists, is positive, equals the tail
   convolution-operator norm, and has an escaping approximate eigenbasis
   vector and an ultrapower eigenvector;
2. for `rho_*<1`, neither the normalized convolution difference nor the
   patched normalized Fourier coefficients form a positive tangent state;
3. finite Perron vectors supplied by the Bochner/Riesz cross-shape kernel
   either degenerate at fixed size or escape at growing size;
4. a genuine positive normalized tangent with a standard peripheral
   character would have a Laurent peripheral ideal and force remote
   binomials, but that hypothesis is absent;
5. the actual moving Laurent certificates have the nonintertwining
   commutator (7.5), so the ultrapower eigenvector does not descend to a
   fixed pair coefficient.

The unresolved input remains compatibility of all escaping supports inside
one fixed mixing law, now expressible as an approximate intertwining or
tightness theorem not implied by positive Fourier coefficients.  No
random-current assumption is used, and no multiple-mixing conclusion is
claimed.

## 12. Verification

`verify_r574_convolution_tangent.py` checks:

1. the exact primitive recurrence Fourier table on translated generators;
2. the negative `3 by 3` determinant for every normalized power;
3. Laurent binomial quotients of weight `2q` and their normalized decay;
4. the signed finite-cylinder tangent, its negative density, and the
   square-root divergence of derivative variation norms;
5. exact bias multiplication under convolution;
6. a nonattained diagonal level, strong disappearance on fixed vectors,
   and moving approximate eigenvectors retained by high powers;
7. the finite PF eigenvalues, uniform-vector escape, and the normalized
   R-404/Riesz `2s`-sum decay;
8. the stagewise Frobenius certificate ledger.

The checker passes.
