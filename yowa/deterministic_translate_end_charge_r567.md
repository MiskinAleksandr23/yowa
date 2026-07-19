# R-567: deterministic translates, random masks, and the end-charge saturation defect

## 0. Verdict

R-144 leaves a stationary ergodic locally finite ternary hypergraph on
`Z` with a unique positive-density one-ended component, an
infinite-dimensional wired monomial-charge bundle, no asymptotically
probable remote finite binomial, and unbounded but sublinear cut rank.  The
extra proposed input is that every row has the form

```text
u^t P_m,             P_m in F_2[u,u^(-1)] fixed.               (0.1)
```

There are two inequivalent readings of this input.

1. **Fixed-catalog reading.**  Every open row belongs to a fixed countable
   catalog of Laurent shapes, but the type available at a site may be a
   random cocycle of the site.
2. **Homogeneous-ground-set reading.**  For every type `m` and every site
   `t`, the potential row `u^tP_m` exists, and the random law has a
   quantitative insertion bound for prescribed finite collections of such
   rows.  The still stronger saturated reading opens every translate of a
   finite generating family.

The first reading does **not** give rigidity.  This report gives an explicit
one-transformation countermodel: a Haar-random 4-adic origin pulls the
triangular Laurent complex through the Morton interleaving of two 2-adic
coordinates.  Its fixed catalog is

```text
P_(k,l)=1+u^(a_k)+u^(2a_l),
a_k=(2*4^k+1)/3,             k,l>=0.                            (0.2)
```

It is stationary and ergodic, has degree three at the hyperedge level, its
single component is all of `Z` and is one-ended, every monomial is wired
with probability one, and its finite row space contains no nonzero
binomial.  For aligned intervals of length `4^K`, the charge rank is exactly

```text
2^(K+1)-1=2 sqrt(4^K)-1.                                      (0.3)
```

The expected number of crossing rows, and hence expected charge rank, is
`O(sqrt(n))`.  Thus it realizes the precise unbounded/sublinear frontier.
It is deliberately an ergodic odometer model, not a mixing Gibbs or
Rokhlin counterexample.

The algebraic reason is exact.  For a fixed random fiber,

```text
partial_eta = sum_m P_m(S) D_(m,eta),                          (0.4)
```

where `D_(m,eta)` is the diagonal type mask.  Although `P_m(S)` is Toeplitz,
`D_(m,eta)` does not commute with the shift.  Consequently the finite open
row space is not an `F_2[u,u^(-1)]`-module in one fiber.  The PID computes
the translation saturation of the catalog, not the sparse masked image.
In the countermodel the catalog ideal is already the whole Laurent ring,
while the masked finite row space still has infinitely many end charges.

Under the homogeneous-ground-set reading one does obtain a sharp positive
lemma.  A finite Bezout family and the binomial-divisibility lemma produce a
finite certificate for `1+u^L`; insertion bounds make that certificate open
with positive probability.  They similarly give positive probability for
every multiple `qL`, but the certificate cost normally grows with `q`, so
the lower bound decays exponentially.  A mixing contradiction needs a
uniform positive lower bound along `q->infinity`, which requires a uniform
certificate-energy hypothesis not present in R-144.  If a finite generating
family is actually translation-saturated in every fiber, then the quotient
is the finite-dimensional PID quotient `R/(g)`.

So the literal fixed-catalog rigidity is **refuted**; the homogeneous
insertion and saturated variants are **proved with exact hypotheses**; and
the first failed lemma in the proposed route is replacing a covariant
random family of row spaces by one fiberwise Laurent module.

---

## 1. Current spaces and the covariance/module distinction

Put

```text
R=F_2[u,u^(-1)].                                               (1.1)
```

Let the deterministic ground rows be indexed by `(m,t)` and let
`eta_(m,t) in {0,1}` be their open indicators.  A finite current is a
finitely supported binary family `c=(c_(m,t))` supported on open rows, and
its boundary is

```text
partial_eta c
 =sum_(m,t)c_(m,t) eta_(m,t) u^tP_m.                           (1.2)
```

Thus

```text
W_fin(eta)=im partial_eta.                                    (1.3)
```

On coefficient sequences, with `S` the bilateral shift and

```text
(D_(m,eta)c)_t=eta_(m,t)c_t,
```

equation (1.2) becomes (0.4).  For the rerooting convention used below,
`eta_(m,t)(T alpha)=eta_(m,t+1)(alpha)`.  Shift covariance therefore says

```text
S D_(m,alpha) S^(-1)=D_(m,T^(-1)alpha),
u W_fin(alpha)=W_fin(T^(-1)alpha),
W_fin(T alpha)=u^(-1)W_fin(alpha).                            (1.4)
```

It does **not** say

```text
u W_fin(alpha)=W_fin(alpha).                                  (1.5)
```

The last display is precisely the condition needed to regard one fiber as an
`R`-module.  The random diagonal mask is the non-Toeplitz part of the
operator.  Algebraically, measurable sections form a covariant or crossed-
product object; the scalar PID `R` does not classify its fiber images.

Let

```text
J=(P_m:m>=1) subset R.                                        (1.6)
```

Since `R` is a PID and Noetherian, `J=(g)` and a finite subfamily already
generates it.  Every fiber satisfies

```text
W_fin(eta) subset J,                                          (1.7)
```

but equality can fail by an infinite-dimensional amount.  Call
`J/W_fin(eta)` the **translation-saturation defect** when only finitely
supported vectors are under discussion.  It is just a vector-space
quotient; absent (1.5), it is not an `R`-module quotient.

This is the first failed lemma:

> Fixed deterministic row shapes plus stationarity do not make
> `W_fin(alpha)` a Laurent module.  Stationarity moves from the fiber
> `alpha` to a different rerooted fiber; it does not supply the missing
> translates inside `alpha`.

The distinction is not terminological.  A countable fixed catalog by
itself is nearly vacuous: every finite subset of `Z` belongs to a countable
universal catalog.  What is special in the Gibbs candidate is the
homogeneous ground set and its insertion law, not countability of the list.

## 2. The 4-adic Morton triangular hypergraph

### 2.1 One stationary ergodic transformation

Let

```text
Omega=Z_4,       mu=Haar measure,       T alpha=alpha+1.        (2.1)
```

The cyclic subgroup generated by `1` is dense in `Z_4`, so `T` is
ergodic (indeed uniquely ergodic).  It is not mixing.

Write every base-4 digit as

```text
d_b=x_b+2y_b,       x_b,y_b in {0,1}.                          (2.2)
```

This is a measure-space identification of `Z_4` with `Z_2 x Z_2`.  Define
the commuting measure-preserving maps

```text
A(x,y)=(x+1,y),             B(x,y)=(x,y+1).                    (2.3)
```

For a 2-adic integer `z`, let `k(z)` be the number of initial one-bits.  It
is finite almost surely.  If `k=k(x)` and `l=k(y)`, binary carry gives

```text
A alpha=T^(a_k)alpha,       B alpha=T^(2a_l)alpha,
a_k=4^k-sum_(b<k)4^b=(2*4^k+1)/3.                             (2.4)
```

Conversely, adding one base-4 unit changes only finitely many digits almost
surely, so `T alpha=A^pB^q alpha` for some ordinary integers `p,q` depending
on `alpha`.  Remove the countable union of translates of the exceptional
null sets on which one of these carries is infinite.  (For example
`{x=-1}` is an uncountable null fiber, not one exceptional point.)  On the
resulting conull invariant set, the `A,B` orbit and the `T` orbit agree,
both actions are free, and the orbit-coordinate map `Z^2 -> Z` is a
bijection.

### 2.2 Fixed Laurent catalog and local finiteness

At every orbit site `t`, place the ternary row

```text
r_t(alpha)
 =u^t P_(k(T^talpha),l(T^talpha)),
P_(k,l)=1+u^(a_k)+u^(2a_l).                                  (2.5)
```

Equivalently its hyperedge is

```text
{t, t+a_k, t+2a_l}.                                          (2.6)
```

The three sites are distinct because `a_k` is odd and `2a_l` is even.
The law is stationary by construction: explicitly,
`r_t(T alpha)=u^(-1)r_(t+1)(alpha)`, so rerooting `alpha` to `T alpha`
shifts every labeled hyperedge by `-1`.  Ergodicity follows because the
hypergraph law is a factor of the ergodic system (2.1).

Under the `A,B` coordinates of the orbit, (2.5) is simply

```text
x^iy^j(1+x+y),                                                (2.7)
```

one at every `(i,j) in Z^2`.  Each vertex lies in the triangle based at
itself and in the triangles based at `A^(-1)` and `B^(-1)`, hence in exactly
three hyperedges.  The component is all of `Z`; its 1-skeleton is the
triangular Cayley graph on `Z^2`.  Removing a finite set leaves one infinite
component (outside a containing square, monotone horizontal and vertical
paths connect to the square boundary), so the component has exactly one
end and density one.

The type frequencies are explicit.  The two bit streams are independent,
and

```text
theta_(k,l)=P(k(x)=k,l(y)=l)=2^(-k-l-2).                      (2.8)
```

At each base site exactly one type is open.  In particular the conditional
insertion probability of any other prescribed type at that site is zero.

### 2.3 No finite binomial, but every monomial is wired

Let

```text
R_2=F_2[x,x^(-1),y,y^(-1)],       p=1+x+y.                    (2.9)
```

The finite row space in the `A,B` chart is exactly `(p)`.  There is no
nonzero binomial in `(p)`.  Indeed, modulo `p` one may put `y=1+x`, obtaining
the localization

```text
R_2/(p)=F_2[x,x^(-1),(1+x)^(-1)].                             (2.10)
```

If two Laurent monomials had equal images, then

```text
x^a(1+x)^b=1.                                                 (2.11)
```

The valuations at the relatively prime irreducibles `x` and `1+x` force
`a=b=0`.  Thus no two distinct vertex monomials have the same finite-row
class.

On the other hand, set

```text
Q_N=sum_(j=0)^N (x+y)^j.                                     (2.12)
```

In characteristic two,

```text
pQ_N=1+(x+y)^(N+1).                                          (2.13)
```

The remainder is supported on the line of total degree `N+1`, so it leaves
every fixed finite subset of `Z^2`.  A fixed physical interval in the
`T`-coordinate corresponds to a finite subset of the same orbit, hence to
a finite subset of `Z^2`.  Therefore `1`, and by translation every vertex
monomial, belongs to the wired local closure.  The finitely supported part
of the end-charge quotient contains the injective copy

```text
R_2/(1+x+y),                                                  (2.14)
```

which is infinite-dimensional.  All monomial charges exist with
probability one and all distinct finite pairs remain unequal with
probability one.

This is exactly the current equation requested in R-144: the finite
currents `Q_N` close the root while their residual boundary escapes every
fixed physical interval.

### 2.4 The catalog PID is maximally misleading

Already the two one-variable catalog rows

```text
P_(0,0)=1+u+u^2,
P_(1,0)=1+u^2+u^3                                             (2.15)
```

generate the unit ideal, since

```text
1=(1+u^2)P_(0,0)+uP_(1,0).                                   (2.16)
```

Thus the translation saturation `J` of the fixed catalog is all of `R`.
Nevertheless, the masked finite row space is `(1+x+y)` after the orbit
chart and contains no monomial or binomial.  Formula (2.16) cannot be used
at a single base site: its required types are available at different,
carry-determined sites.  This is a concrete failure, not merely a warning
about an abstract random module.

## 3. Cut currents, mass transport, and the square-root frontier

For a finite interval `I subset Z`, let `Cross_eta(I)` be the open rows
meeting both `I` and its complement.  Choose a locally finite wired current
`C_t` with boundary `u^t` for each wired site `t in I`, and record

```text
gamma_I(C_t)=C_t intersect Cross_eta(I).                       (3.1)
```

If a binary sum of these crossing vectors is zero, the corresponding sum
of currents has no uncancelled row crossing `I`.  Local finiteness then
leaves a finite internal current whose boundary on `I` is the same sum of
monomials.  Hence

```text
dim span{[u^t]:t in I}
 <=dim span{gamma_I(C_t):t in I}
 <=|Cross_eta(I)|.                                            (3.2)
```

This is the exact current/cut map; no choice of currents can turn (3.2)
into a linear lower bound.

For a row of type `(k,l)`, put

```text
B_(k,l)=max(a_k,2a_l).                                        (3.3)
```

The usual stationary root-counting mass transport gives, for `|I|=n`,

```text
E |Cross_eta(I)|
 <=C sum_(k,l) theta_(k,l) min(B_(k,l),n).                    (3.4)
```

If `M=max(k,l)`, then `B_(k,l)<=2*4^M` and

```text
sum_(max(k,l)=M)theta_(k,l)<=C_0 2^(-M).                      (3.5)
```

Splitting at `4^K<=n<4^(K+1)` yields

```text
sum_(M<=K)2^(-M)4^M + n sum_(M>K)2^(-M)
 =O(2^K)+O(n2^(-K))
 =O(sqrt(n)).                                                  (3.6)
```

Therefore both the expected crossing count and expected charge rank are
`O(sqrt(n))=o(n)`.

The upper bound is attained on aligned fiberwise intervals.  This shows
that the sublinear channel width can genuinely be unbounded, but it is not
a matching lower bound for the expectation at one fixed deterministic
interval origin.  For every `K`, choose a consecutive `T`-interval whose
first point has its lowest `K` base-4 digits zero.  Its
`4^K` points run through all low digit patterns.  Under (2.2) they are an

```text
N by N square in Z^2,             N=2^K.                       (3.7)
```

The images of its `N^2` vertex charges in (2.10) are

```text
x^i(1+x)^j,             0<=i,j<N.                             (3.8)
```

They span exactly the polynomials of degrees `0,...,2N-2`: the degree gives
the upper bound, while `j=0` supplies degrees below `N` and
`x^(N-1)(1+x)^j` supplies the remaining leading degrees triangularly.
Consequently

```text
dim span{[u^t]:t in I}=2N-1=2 sqrt(|I|)-1.                    (3.9)
```

Equivalently, the `(N-1)^2` internal triangular rows have independent
incidence vectors, leaving quotient dimension
`N^2-(N-1)^2=2N-1`.

There is also a basic counting obstruction to the hoped-for collision
argument.  A `kappa`-dimensional binary channel can carry
`2^kappa-1` distinct nonzero charges.  Distinctness of `n` monomial charges
is contradicted only when

```text
n>2^kappa-1,       equivalently kappa<log_2(n+1).              (3.10)
```

The R-144 estimate `kappa=o(n)` is vastly weaker.  The model above has
`kappa asymp sqrt(n)`, for which channel capacity is exponentially larger
than `n`.

## 4. What the PID does prove under homogeneous hypotheses

### Proposition 4.1 (saturated Toeplitz/PID lemma)

Let `P_m in R` be nonzero and let `J=(P_m:m>=1)=(g)`.  Suppose a fixed
fiber contains every translate of each member of one finite subfamily
`P_(m_1),...,P_(m_s)` generating `J`.  Then

```text
W_fin(eta)=J=(g)                                               (4.1)
```

on finitely supported boundaries, and `R/W_fin(eta)` is finite-dimensional.
If the normalized ordinary representative of `g` has degree `d`, its
dimension is `d`; if `g` is a unit, it is zero.

#### Proof

All open catalog rows lie in `J`, giving `W_fin subset J`.  Every Laurent
multiple of each selected generator is present by translation saturation,
so the reverse inclusion holds.  Since the constant coefficient of a
normalized Laurent polynomial is nonzero, `u` remains invertible modulo
`g`, and ordinary polynomial division gives the `d`-dimensional quotient.
QED.

### Proposition 4.2 (finite insertion certificate)

Keep a finite generating subfamily and choose Bezout coefficients

```text
sum_(i=1)^s Q_iP_(m_i)=g.                                    (4.2)
```

There is an `L>=1` and an `H in R` such that

```text
Hg=1+u^L.                                                     (4.3)
```

Suppose the open-row law has the finite-energy insertion bounds

```text
P(eta_(m_i,t)=1 | all other edge states)>=kappa_i>0            (4.4)
```

almost surely, for every `t` and every selected type.  Then

```text
P(1+u^L in W_fin(eta))
 >=product_i kappa_i^(wt(HQ_i))>0.                            (4.5)
```

The same holds at every translated base point.

#### Proof

Over a finite field, every root of `g` is a nonzero element of a finite
extension and hence has finite multiplicative order.  Multiplying the
common order by a sufficiently large power of two absorbs all root
multiplicities, proving (4.3).  Equations (4.2)--(4.3) express the binomial
as a finite sum of the translated selected rows.  Sequentially expose the
finitely many required edges and apply (4.4) at each step.  Duplicate rows
may be cancelled first, so their number is at most the displayed total
weight.  QED.

For every `q>=1`, `g` also divides `1+u^(qL)`, so Proposition 4.2 gives a
positive-probability binomial at arbitrarily remote lags.  This qualitative
statement is compatible with mixing.  Using the geometric multiplier

```text
1+u^L+...+u^((q-1)L)                                         (4.6)
```

typically makes the certificate cost proportional to `q`, and (4.5)
becomes exponentially small.  The R-144 mixing estimate only says

```text
P(1+u^n in W_fin)->0                                         (4.7)
```

along remote `n`; it does not say each probability is zero.

Thus the useful strengthening would have to assume or prove a sequence of
remote certificates `C_q` with

```text
inf_q product_i kappa_i^(C_(q,i))>0,                          (4.8)
```

or an equivalent uniformly bounded insertion energy.  Neither scalar PID
divisibility nor sublinear cut rank supplies (4.8).

An FKG hypothesis can replace (4.4) if the relevant single-edge marginals
have the same lower bounds: the intersection of the increasing edge events
then has the product lower bound.  Again, it does not remove certificate
growth.

## 5. Scope relative to R-144 and final frontier

The 4-adic construction is a stress model for the deterministic-translate
lemma, not for the original Rokhlin problem:

* `T` is ergodic but not mixing;
* the type at a site is a deterministic carry cocycle;
* exactly one of the potential catalog types is open at a site, so uniform
  insertion of a prescribed type fails;
* it is not asserted to be the bond law of a mixing spin/current system;
* no spin Gibbs law, Edwards--Sokal coupling, multiple-mixing
  counterexample, or counterexample to the conjecture is asserted.

It nevertheless uses one fixed `T` and one stationary hypergraph, not a
stagewise or finite-volume surrogate.  It also distinguishes two notions
that the abstract orbit-equivalence adversary in R-144 left easy to blur:
the realized rows do have the explicit deterministic Laurent forms (0.2),
but their **availability masks** are random cocycles.  Fixed formulas for
the shapes do not make the boundary operator Toeplitz.

The remaining candidate-specific question is therefore narrower:

> Can the homogeneous Edwards--Sokal insertion law, the simultaneous wired
> monomial currents, and the special common-divisor hierarchy produce
> remote binomial certificates of uniformly bounded insertion energy?

R-144's cut estimate gives only `o(n)` channel rank, and the PID gives only
finite certificates whose cost may grow with separation.  The 4-adic model
shows both losses can be simultaneously sharp.  No deterministic-
translate rigidity, finite phase, entropy contradiction, or Rokhlin
counterexample follows without the missing uniform-energy input.

The executable ledger `verify_r567_deterministic_end_charge.py` checks the
carry identities, the explicit unit-ideal Bezout certificate, the wired
Pascal current equation, finite-square incidence and charge ranks, absence
of finite-square binomial relations, and the square-root crossing sum.
