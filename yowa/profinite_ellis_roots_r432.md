# R-432 — coherent profinite Ellis roots and the all-power synchronized-dilation tower

**Status:** completed/registered obstruction audit (2026-07-15 UTC).

## 0. Outcome

Combining the all-power residue lemma of R-364 with the ordered-gap Ellis
calculus of R-427 gives a genuine new object: one compact **all-power
Ellis tower** carrying coherent directional roots of a bad row.

Let `r>=3`, put `d=r-1`, and suppose `T` is mixing at every order below
`r`.  Normalize a candidate bad row by one fixed temporal order and write
its positive adjacent gaps as

```text
g_m=(g_(m,1),...,g_(m,d)),       min_j g_(m,j)->infinity. (0.1)
```

After one residue thinning, for every `q>=1` there is a compatible residue
vector `e_q` and a positive quotient row

```text
g_m=q h_m^[q]+e_q.                                     (0.2)
```

Let `E` be R-427's complete graphical Ellis semigroup, let `c_Pi` be its
absorbing product map, and let `D` send adjacent gaps to relative absolute
times.  Instead of trying to define synchronized dilation on `E`, form

```text
E_infinity=closure{ Abar_h=(A_(nDh))_(n>=1):h in Z^d }
             subset E^N.                               (0.3)
```

Coordinate shift is a continuous coherent endomorphism

```text
delta_a((x_n)_(n>=1))=(x_(an))_(n>=1),
delta_a delta_b=delta_(ab).                             (0.4)
```

Using one common ultrafilter/subnet, define

```text
pbar_q=lim_m Abar_(h_m^[q]).                            (0.5)
```

Every coordinate of every `pbar_q` is a directional Ellis remainder.
R-427 therefore gives the literal all-root annihilation law

```text
pbar_q pbar_q'=cbar_Pi=(c_Pi,c_Pi,...),       q,q'>=1. (0.6)
```

Nevertheless the synchronized `q`-dilation retains the original defect:
if `z=lim_m A_(Dg_m)`, then

```text
ev_1(delta_q pbar_q)=A_(-De_q)z,
z=A_(De_q)ev_1(delta_q pbar_q).                         (0.7)
```

For `q'=a q`, write

```text
e_q'=e_q+q c(q',q).                                    (0.8)
```

Then the exact divisor-tower equation is

```text
pbar_q=Abar_(c(q',q)) delta_a(pbar_q'),                (0.9)

c(q'',q)=c(q',q)+a c(q'',q')       if q'=a q.          (0.10)
```

These equations are coherent, compact, and affine after convexification.
They do **not** say that the bad element is infinitely divisible under
Ellis multiplication.  In fact

```text
pbar_q^q=cbar_Pi                    for q>=2,            (0.11)
```

whereas `delta_q(pbar_q)` is nonproduct in its first coordinate.  The
symbol `delta_q` remembers the common index in all `q` copies; the power
in (0.11) uses independent/Fubini copies.  This is the same diagonal versus
Arens-product distinction as R-427, now coherently at every integer scale.

No listed soft strengthening removes it.

1. Divisor coherence and even zero carries are compatible with a nonzero
   square-zero root fixed by every synchronized dilation.
2. Positivity and affinity permit nonzero nilpotent Markov maps.  A compact
   metrizable WAP marker model below has the entire all-`q` tower, and its
   probability-simplex convexification keeps every equation.
3. Standardness/metrizability replace some nets by sequences but do not
   make diagonal evaluation jointly continuous.
4. Profinite continuity would force zero, but a nonzero mixing Koopman
   coefficient is Rajchman and cannot extend continuously to `Zhat`.
5. A global unitary/`*`-representation together with (0.6) would force
   zero; superlacunary Riesz products show that global positive-definite
   all-power coherence instead retains nonzero independent products and
   therefore fails (0.6).
6. Finite cyclic parity rows have honest one-`T` origin and coherent roots
   at every `q`, but fail mixing and hence fail (0.6).

The compact metric countermodel uses superlacunary integers `M_k` divisible
by `k!` and puts markers at **all denominator scales** `M_k/q`, `q<=k`.
Every root sequence `M_k/q` has the same nonconstant Ellis limit `P`, any
two escaping limits compose to zero, and synchronized multiplication by
`q` returns the marker sequence `M_k`.  Thus infinite coherent dilation,
WAP, commutativity, metrizability, and positive affinity do not force
`P=0`.

What this model lacks is precise: it is not the complete singular graph
orbit

```text
((Id,T^(s_1),...,T^(s_d))_*mu)_(s in Z^d)             (0.12)
```

of one fixed **mixing** probability automorphism, with all coordinates
coming from the same diagonal source.  The finite parity model has (0.12)
but not mixing; the WAP model has the annihilation and all roots but not
(0.12).  Combining those two tags while retaining a defect is the target
counterexample itself.

There is one exact conditional contradiction.  If synchronized dilation
factored through the ordinary Ellis element and agreed with its algebraic
power even for one `q>=2`, then (0.6)--(0.7) would make the bad row product.
The case `q=2` already suffices.  All-power coherence does not prove that
factorization and supplies no strictly stronger route around it.

No unrestricted order descent is claimed.

---

## 1. Ordered residues and one simultaneous quotient family

Let

```text
s_(m,0)=0,
s_(m,j)=g_(m,1)+...+g_(m,j),            1<=j<=d,       (1.1)
```

and let

```text
Dg_m=[s_(m,0),...,s_(m,d)]
       in Lambda_r=Z^r/Z(1,...,1).                     (1.2)
```

The map `D:Z^d->Lambda_r` is an injective homomorphism.  Positive adjacent
gaps tending to infinity imply that every root difference in `Dg_m`
escapes.

Let `X_gr` be the complete inverse/permutation-labelled graph hull of
R-427 and write

```text
A_a:X_gr->X_gr,
A_aA_b=A_(a+b),
A_a Delta=B_a Delta.                                   (1.3)
```

Pass first so that

```text
A_(Dg_m)->z             in E(X_gr),
z Delta=lambda!=Pi.                                    (1.4)
```

If only a scalar defect was originally selected, include its rectangle in
the determining labelled hull before taking (1.4).  Then (1.4) retains that
fixed defect.

For each fixed `q`, the vector `g_m mod q` takes finitely many values.
Stabilize it successively for `q=1,2,...` and take one diagonal subsequence.
Earlier convergence and residue equalities survive.  Denote the stable
class by

```text
epsilon(q) in (Z/qZ)^d.                                (1.5)
```

If `q|q'`, reduction modulo `q` gives

```text
epsilon(q') mod q=epsilon(q).                          (1.6)
```

Thus these residues define one point `alpha in Zhat^d`.

Choose the least nonnegative representative

```text
e_q in {0,...,q-1}^d                                  (1.7)
```

and define, after deleting a finite prefix,

```text
h_m^[q]=(g_m-e_q)/q in N^d.                            (1.8)
```

For each fixed `q`,

```text
min_j h_(m,j)^[q]->infinity.                           (1.9)
```

This is an ordinary simultaneous extraction, not a separate choice of bad
subsequence for every power.  In terms of `T^q`, (1.8) is exactly R-364's
powered off-diagonal row, now written in ordered adjacent gaps.

The signs have already been audited.  An arbitrary signed separated row
has a fixed temporal-order subsequence; permuting each function with its
time and subtracting the least time gives (1.1).  All quotient gaps remain
positive eventually.  Returning to the original signed tuple only undoes
one fixed permutation and common translation.

---

## 2. The all-power Ellis tower

R-427's WAP theorem makes

```text
E=E(X_gr)                                               (2.1)
```

a compact commutative semitopological semigroup of continuous maps.  Let
`c_Pi` be the constant map with value the all-product point.  It is
absorbing.

Define the all-power principal orbit

```text
Abar_h=(A_(nDh))_(n>=1) in E^N,
E_infinity=closure{Abar_h:h in Z^d}.                    (2.2)
```

The closure is a compact commutative semitopological subsemigroup of
`E^N` under coordinatewise composition.  Indeed,

```text
Abar_h Abar_k=Abar_(h+k),                              (2.3)
```

and the closure of a subsemigroup remains a subsemigroup under separate
continuity.  Put

```text
cbar_Pi=(c_Pi,c_Pi,...) in E_infinity.                 (2.4)
```

For `a>=1`, coordinate reindexing defines

```text
delta_a:E_infinity->E_infinity,
(delta_a x)_n=x_(an).                                  (2.5)
```

It is continuous and multiplicative, and on the dense principal orbit

```text
delta_a(Abar_h)=Abar_(ah),
delta_a delta_b=delta_(ab),
ev_n delta_a=ev_(an).                                  (2.6)
```

This construction is the minimal type-correct way to make synchronized
dilation intrinsic.  On `E` alone, a limit `A_(Dh_m)->p` need not determine
the limit of `A_(qaDh_m)`.  In `E_infinity`, all those limits are retained
as separate coordinates.

Fix one free ultrafilter on the selected index sequence, or equivalently
one convergent subnet in the compact countable product, and put

```text
pbar_q=lim_m Abar_(h_m^[q]),
p_(q,n)=ev_n(pbar_q)=lim_m A_(nD h_m^[q]).              (2.7)
```

Every sequence `n h_m^[q]`, with fixed `n,q`, is ordered root-proper.
R-427 Theorem 4.3 therefore gives, for all `q,q',n`,

```text
p_(q,n)p_(q',n)=c_Pi.                                  (2.8)
```

Coordinatewise composition proves

```text
pbar_q pbar_q'=cbar_Pi.                                (2.9)
```

This is stronger than separate equations `p_q^2=c_Pi`: all roots at all
denominators mutually annihilate.

### Proposition 2.1 (every synchronized root retains the bad boundary)

For every `q>=1`,

```text
ev_1(delta_q pbar_q)=p_(q,q)=A_(-De_q)z,               (2.10)

A_(De_q)ev_1(delta_q pbar_q)Delta=lambda!=Pi.          (2.11)
```

#### Proof

At every finite stage,

```text
qD h_m^[q]=D(g_m-e_q)=Dg_m-De_q.                       (2.12)
```

Multiplication by the fixed principal element `A_(-De_q)` is continuous.
Take the common limit in (2.12) and use (1.4).  QED.

Thus `delta_q pbar_q` is a nonzero square-zero element:

```text
(delta_q pbar_q)^2
 =delta_q(pbar_q^2)=delta_q(cbar_Pi)=cbar_Pi,           (2.13)
```

but its first coordinate is nonproduct after the fixed residue correction.
There is no conflict between (2.13) and positivity or associativity.

---

## 3. Divisor coherence, carries, and gauge

Let `q'=a q`.  Compatibility of the least residues gives a unique vector

```text
c(q',q) in {0,...,a-1}^d
```

such that

```text
e_q'=e_q+q c(q',q).                                    (3.1)
```

Substituting in (1.8) gives the finite-stage root equation

```text
h_m^[q]=a h_m^[q']+c(q',q).                            (3.2)
```

If `q|q'|q''`, with `q'=a q`, comparison of residue representatives gives

```text
c(q'',q)=c(q',q)+a c(q'',q').                          (3.3)
```

For `c in Z^d`, retain its entire principal tower

```text
Abar_c=(A_(nDc))_(n>=1).                               (3.4)
```

Taking (3.2) in every coordinate proves the exact tower equation

```text
pbar_q=Abar_(c(q',q)) delta_a(pbar_q').                (3.5)
```

At coordinate `n`, this is simply

```text
p_(q,n)=A_(nD c(q',q)) p_(q',an).                      (3.6)
```

Equations (3.3) and `delta_a(Abar_c)=Abar_(ac)` make the two routes from
`q''` to `q` identical.

The carries are a gauge cocycle, not an invariant obstruction.  Replacing
the residue representative by

```text
e_q'=e_q+q b_q,                b_q in Z^d,             (3.7)
```

changes

```text
h^[q] to h^[q]-b_q,
pbar_q to Abar_(-b_q)pbar_q,                            (3.8)

c(q',q) to c(q',q)+a b_q'-b_q.                         (3.9)
```

Every stated equation is covariant under (3.7)--(3.9).  There is no
representative-free equality `pbar_q=delta_a pbar_q'` unless the carries
have first been trivialized.

The strongest branch is the integer-residue branch of R-364.  After one
fixed coordinate recentering, the row may be taken eventually divisible by
every fixed `q`.  Then

```text
e_q=0,             c(q',q)=0,
pbar_q=delta_a pbar_q'                    (q'=a q).     (3.10)
```

Section 6 constructs a nonzero compact metric WAP model satisfying exactly
(3.10), so even carry-free infinite coherence does not force product.

---

## 4. Why this is not infinite divisibility under Ellis multiplication

In an ordinary commutative semigroup, an element `z` is `q`-divisible if
there is `x_q` with

```text
x_q^q=z.                                                (4.1)
```

That is not the relation proved above.  By (2.9),

```text
pbar_q^q=cbar_Pi                       for q>=2,         (4.2)
```

while Proposition 2.1 says that `delta_q(pbar_q)` retains the defect.  The
actual diagram is

```text
same index q times:       pbar_q --delta_q--> bad square-zero boundary,
independent indices:      pbar_q --qth power--> cbar_Pi. (4.3)
```

Coherence of the first arrow says nothing about equality of the two arrows.

### Theorem 4.1 (the exact conditional contradiction)

If, for some fixed `q>=2` and every directional all-power limit arising
from the graph orbit,

```text
delta_q(pbar)=pbar^q,                                  (4.4)
```

then `T` is mixing of order `r`.

#### Proof

Apply (4.4) to the root in (2.7).  Equations (2.9) and (2.11) give

```text
lambda
 =A_(De_q)ev_1(delta_q pbar_q)Delta
 =A_(De_q)ev_1(cbar_Pi)Delta
 =Pi,                                                   (4.5)
```

a contradiction.  QED.

The case `q=2` is R-427's synchronized-square criterion.  Thus having all
`q` supplies many copies of the same missing assertion, not a new route to
prove one copy.

There are equivalent sufficient strengthenings.

1. If `delta_q(pbar)` factored continuously through the first coordinate
   `ev_1(pbar)` and that factor agreed with algebraic `q`th power on the
   directional boundary, Theorem 4.1 would apply.
2. If the directional tower ideal had a `delta`-equivariant faithful
   representation in a reduced commutative `C*`-algebra, (2.9) would send
   every root to zero and equivariance would kill its synchronized
   dilation.
3. If one root carrying the bad level were an Ellis idempotent, it would
   equal its square `cbar_Pi`.

None follows from compactness, coherence, or amenability.  A commutative
semitopological semigroup can contain a whole coherent family of nonzero
square-zero elements, and a continuous semigroup endomorphism can fix such
an element.

---

## 5. Positivity, metrizability, profinite topology, and Koopman origin

### 5.1 Positivity and affinity

The complete graph hull already lives in a compact convex joining space.
Every finite root action is positive affine, and a pointwise Ellis limit of
affine maps is affine.  Hence the roots in (2.7) do not lack ordinary
order positivity.

Order positivity does not imply reducedness.  On a finite-dimensional
ordered space, a positive matrix can be nonzero and nilpotent.  More
geometrically, Section 6 gives a continuous nonconstant map `P` of a compact
space with `P^2=c_z`; on `Prob(Y)`, pushforward by `P` is a continuous
positive affine Markov map with the same square-zero relation.

The stronger property which would work is `*`-positivity in a faithful
Hilbert representation:

```text
A* A=0  implies  A=0.                                  (5.1)
```

The involution on inverse-labelled graph maps is not known to become the
Hilbert adjoint of such a representation.  Coherent dilations do not supply
that missing type conversion.

### 5.2 Metrizability and standardness

For fixed countable determining observables, the underlying joining hull
may be taken compact metrizable.  This gives subsequences for joining
points.  The Ellis semigroup can still require nets, and even in a compact
metric WAP flow the map

```text
p |-> p^2                                                (5.2)
```

need not be continuous along a moving diagonal.  The model in Section 6
has a finite-alphabet compact metric phase space and literal sequences, so
no nonstandard point or nonmetrizable compactum causes the failure.

Passing to a standard Borel probability simplex likewise changes none of
the identities.  Standardness supplies measurable selection tools, not
joint continuity of Ellis multiplication.

### 5.3 Profinite continuity is incompatible with nontrivial mixing

The residues `(e_q mod q)_q` define a point of `Zhat^d`, but the action on
the centered Koopman space is anti-continuous for that topology.  If
`a_k->0` profinitely while `a_k` leaves every finite set, then mixing gives

```text
U^(a_k)->0                    weakly on L2_0,            (5.3)
```

whereas continuity of a profinite extension would give convergence to the
identity.

Equivalently, every nonzero matrix coefficient of the remote product
representation is Rajchman.  R-364's lemma says that a `c_0(Z^d)` function
with a continuous extension to `Zhat^d` is zero.  Therefore profinite
continuity would indeed kill the defect, but it would also kill every
nonzero centered mixing coefficient.  It is not a consequence of residue
coherence.

The tower endomorphisms `delta_q` are indexed by the discrete divisibility
monoid.  No continuity as `q` tends to a profinite identity is asserted or
available.

### 5.4 What the single Koopman generator does and does not linearize

For every fixed `n,q`, ordinary mixing gives

```text
U^(n h_(m,j)^[q])->0 weakly on L2_0                   (5.4)
```

in each escaping coordinate.  Thus the all-power tower of the **single
Koopman operators themselves** is trivial on centered vectors.  The top
defect survives only after multiplication by the other moving role
observables in the complete graph word.

Multiplication of those moving factors is not weak-operator continuous.
Consequently the cyclic origin `U^n` does not give a global unitary
representation of the root-correlation Ellis semigroup.  Proving such a
reduced representation, or a graph-origin continuity theorem sufficient
for (4.4), would solve the order-`r` step; it is not furnished by the
coherent roots.

---

## 6. An all-denominator compact metrizable WAP countermodel

This section realizes the strongest abstract package, including zero
carries and all coherent synchronized dilations, in one explicit system.

Let `G=Z^d`.  Optionally let `W` be the finite Weyl group of root
permutations.  Choose a root-proper integer vector `v` with no nontrivial
signed projective `W`-stabilizer.  Choose positive integers `M_k` such that

```text
k! divides M_k,
M_(k+1)/(k+1)^2 > M_k^2.                               (6.1)
```

Put

```text
S={epsilon (M_k/t) wv:
       k>=1, 1<=t<=k, epsilon in {+1,-1}, w in W}.      (6.2)
```

Let `a in {0,1,2}^G` have value `2` at zero, value `1` on `S`, and zero
elsewhere.  Let `e_0` have one `1` at zero, let `z` be the zero
configuration, and set

```text
Y=closure{R_g a:g in G}.                               (6.3)
```

### Lemma 6.1 (translation finiteness at all denominator scales)

For every nonzero `b in G`,

```text
S intersection (S-b) is finite.                        (6.4)
```

Consequently

```text
Y={R_g a:g in G} union {R_g e_0:g in G} union {z},     (6.5)
```

and `Y` is a compact metrizable WAP flow.

#### Proof

Suppose a fixed `b` had infinitely many representations as the difference
of points indexed by `(k,t,w,epsilon)` and `(l,s,w',epsilon')`.  If the
larger of `k,l` were strictly larger than the other along an infinite
subsequence, (6.1) would make its norm, even after division by its
denominator, dominate the entire smaller point.  The difference norm would
tend to infinity.  Hence eventually `k=l`.

At one level, a nonzero coefficient difference has norm at least a fixed
positive constant times `M_k/k^2`: after multiplication by `ts`, its
numerator is a nonzero integer vector, and `s,t<=k`.  This again tends to
infinity.  Equality of the two rational coefficient vectors forces the
same sign, Weyl image, and denominator by the projective-stabilizer choice.
It gives `b=0`, contrary to hypothesis.  This proves (6.4).

An unbounded translate cluster with two nonzero coordinates would yield
infinitely many representations of their fixed difference, so every
nonzero boundary point is a translated singleton.  If no marker stays in a
fixed window, the limit is `z`.  This proves (6.5).  Translation finiteness
gives Grothendieck's double-limit criterion for every coordinate function;
coordinate functions separate (6.5), so the flow is WAP.  QED.

### Lemma 6.2 (one common square-zero remainder)

Along any sequence of marker points escaping in `S`,

```text
R_s->P                                                   (6.6)
```

pointwise on `Y`, where

```text
P(R_g a)=R_g e_0,
P(R_g e_0)=z,
P(z)=z.                                                 (6.7)
```

The map is continuous, nonconstant, and

```text
P^2=c_z.                                                (6.8)
```

Every escaping translation sequence not staying a fixed offset from `S`
converges to `c_z`; the product of any two escaping remainder maps is
`c_z` on all of `Y`.

#### Proof

Centering at a marker leaves its `1` at the origin while every other marker
escapes by Lemma 6.1.  This gives the first line of (6.7).  Any escaping
translation sends a fixed singleton to zero, giving the other two lines
and (6.8).  The three-layer description makes `P` continuous.  The same
argument with two independently escaping translations proves the final
claim.  QED.

For each fixed `q`, take

```text
h_k^[q]=(M_k/q)v,                   k>=q.               (6.9)
```

This is integral by (6.1), directional, and belongs to `S`.  Hence its
base Ellis limit is `P`.  Retain all powers as in Section 2.  The exact
root tower `Pbar_q` has coordinates

```text
(Pbar_q)_n = P       if n divides q,
                 = c_z     if n does not divide q.     (6.10)
```

Indeed, if `n|q`, then

```text
n(M_k/q)v=(M_k/(q/n))v in S                            (6.11)
```

for large `k`, and Lemma 6.2 applies.  If `n` does not divide `q`, the
rational coefficient `n/q` is not the reciprocal of an integer.  The proof
of Lemma 6.1 shows that this escaping sequence stays at no fixed offset
from `S`, so its limit is `c_z`.

Equations (6.8) and (6.10) give, for all `q,q'`,

```text
Pbar_q Pbar_q'=cbar_z.                                  (6.12)
```

If `q'=a q`, then cancellation of `a` in the divisibility test gives

```text
Pbar_q=delta_a(Pbar_q').                                (6.13)
```

Finally,

```text
ev_1(delta_q Pbar_q)=(Pbar_q)_q=P!=c_z.                (6.14)
```

Thus (6.12)--(6.14) are the carry-free versions of (0.6)--(0.10), with a
nonzero synchronized defect at every denominator.

The Ellis semigroup here is explicit: besides the translations it consists
of fixed translates of `P` and `c_z`.  It is compact metrizable.  Therefore
the all-power tower is also compact metrizable; no net-only pathology is
being used.

Passing to `Prob(Y)` turns `R_g`, `P`, and `c_z` into continuous positive
affine maps and preserves every tower equation.  The universal affine
coding of R-250 may further embed this simplex into a compact family of
genuine fixed-marginal `r`-fold couplings whose boundary points have all
proper marginals product.  What neither version supplies is a fixed mixing
`T` whose dense marked points are its singular diagonal graph joinings.

---

## 7. The Riesz-product audit: Hilbert positivity chooses the other side

The WAP marker has order positivity but is deliberately not a reduced
unitary compactification.  A superlacunary Riesz product shows the exact
opposite behavior.

Let

```text
u_k=M_kv in Z^d
```

be dissociated and choose `0<a<=1/2`.  On `T^d`, form the Riesz product

```text
d sigma=product_k(1+2a cos(<u_k,t>)) dm(t).             (7.1)
```

Its Fourier coefficients satisfy

```text
hat(sigma)(sum_k epsilon_k u_k)=a^|{k:epsilon_k!=0}|
        for epsilon_k in {-1,0,1},
```

and vanish off the corresponding dissociated spectrum.  In particular,

```text
hat(sigma)(u_k)=a,
hat(sigma)(u_i+u_j)=a^2                   (i!=j).       (7.2)
```

Let `pi(n)` be multiplication by `z^n` on `L2(sigma)`.  Testing against
trigonometric polynomials gives

```text
pi(u_k)->a I                         in WOT.             (7.3)
```

For the coherent roots `h_k^[q]=u_k/q`, the `q`th synchronized coordinate
therefore retains `aI`.  But two independent copies retain

```text
(aI)(aI)=a^2 I,                                          (7.4)
```

exactly as (7.2) records.  They do not give the absorbing product zero.

This is forced, not a poor choice of Riesz product.  The WOT closure of an
abelian unitary representation lies in an abelian von Neumann algebra; its
elements are normal.  A square-zero element in it is zero.  Therefore a
global Fourier--Stieltjes/`*`-representation satisfying the translated
annihilation law (2.9) would prove the desired conclusion already at one
scale.  Riesz products show that positivity and coherent synchronized
coefficients alone do not supply the annihilation law; the WAP marker shows
that the annihilation law plus order positivity does not supply a
`*`-representation.

All-power coherence does not bridge these two types of positivity.

---

## 8. A one-`T` finite parity stress with coherent roots

The all-denominator WAP model lacks the one-orbit graph tag.  Conversely,
the finite parity construction supplies that tag without mixing.

For every `r>=3`, choose a finite probability-preserving permutation `T`
of order `L`, one fair sign `f`, and one positive ordered gap vector
`a in N^d` such that

```text
(f,U^(s_1(a))f,...,U^(s_d(a))f)                        (8.1)
```

has a pure noisy-parity law with top coefficient `theta!=0` and every
proper marginal product.  R-421's polynomial-quotient construction gives
such a finite one-`T` model at every arity.

Using the integers from (6.1), put

```text
g_k=a+L M_k v.                                         (8.2)
```

Every adjacent gap tends to infinity.  Since each added gap is a multiple
of `L`, all partial times in (8.1) are unchanged modulo the period of `T`.
Thus every row `g_k` has the same nonzero top coefficient and the same
proper product marginals.

For each fixed `q`, eventually `q|M_k`, so

```text
g_k mod q=a mod q.                                     (8.3)
```

The quotient rows and carries therefore satisfy all equations of Sections
1 and 3 after choosing the compatible residues of `a in Zhat^d`.  This is
honest coherent one-generator orbit provenance, not an abstract parity
joining.

There is no contradiction because the finite cyclic system is not weakly
mixing.  Its Ellis semigroup is group-like, and the directional product
law (2.9) fails.  Taking a product with a Bernoulli shift makes the space
atomless and aperiodic but preserves the finite factor, so it remains
nonmixing.

The two explicit models therefore divide the hypotheses exactly:

| Model | all coherent roots | pair products zero | positive affine | one fixed `T` graph | mixing |
|---|---:|---:|---:|---:|---:|
| all-scale WAP marker | yes | yes | yes | no | not applicable |
| finite parity orbit | yes | no | yes | yes | no |

A model having both last missing entries while retaining `theta!=0` would
be a counterexample to the multiple-mixing assertion itself.

---

## 9. Quantifier and topology audit

1. **One subsequence.**  Joining convergence is fixed first.  Countably
   many residues are then stabilized by nested subsequences and one
   diagonal extraction.  No separate bad row is chosen for each `q`.
2. **One common lift.**  All coordinates and all denominators use one
   ultrafilter/subnet in the compact product.  Products in (2.9) are Ellis
   products and hence use independent/Fubini copies; `delta_q` retains the
   common index by coordinate reindexing.
3. **Fixed `q` before infinity.**  Every quotient row is formed for fixed
   `q` before `m->infinity`.  Choosing `q=q(m)` would be a new diagonal
   limit and is never done.
4. **Carries and gauges.**  Literal cross-denominator comparisons include
   the fixed principal tower in (3.5).  Gauge changes obey (3.7)--(3.9); no
   equality of ungauged roots is asserted.
5. **Pairwise separation.**  Positive adjacent quotient gaps tend to
   infinity.  Multiplication by every fixed coordinate `n` preserves this,
   so every use of R-427's two-step theorem is licensed.
6. **Metrizability.**  The abstract proof uses compact products and permits
   nets.  The countermodel itself is compact metric and uses ordinary
   sequences, proving that metrizability is not the missing property.
7. **Affineness.**  Convexification is performed only after the exact maps
   are constructed.  Pushforward preserves composition and dilation
   equations; it does not turn order positivity into Hilbert `*`-positivity.
8. **Profinite versus ordinary topology.**  Residue convergence is never
   inserted into a Koopman coefficient.  Rajchman anti-continuity forbids
   that step for every nonzero centered mixing coefficient.
9. **All orders.**  The construction and equations use `d=r-1` only through
   the ordered path map and root properness.  They apply uniformly for every
   `r>=3`; `r=2` is the assumed base mixing case.
10. **No counterexample claim.**  The WAP/Riesz models lack the fixed mixing
    graph orbit, while finite parity lacks mixing.  None is a counterexample
    to a mixing `Z`-automorphism.

---

## 10. Exact frontier

The all-power combination proves more coherence than either predecessor
alone:

```text
one bad ordered row
 -> compatible h^[q] for every q
 -> mutually annihilating pbar_q in one compact tower
 -> coherent synchronized dilations retaining the same defect.          (10.1)
```

It does not produce algebraic roots, a profinite action on the centered
Koopman space, or a reduced representation.  The all-denominator marker
shows that the complete formal package

```text
WAP + commutative semitopological multiplication
+ compact metrizability + all divisor coherence
+ pairwise square-zero roots + positive affine convexification            (10.2)
```

still permits a nonzero synchronized defect.

The first genuinely sufficient new assertion remains one of:

```text
delta_q(pbar)=pbar^q for one q>=2 on graph-origin limits;
a delta-equivariant reduced *-representation separating the bad boundary;
or a graph-origin theorem localizing the bad level at a directional
idempotent.                                                               (10.3)
```

The first is exactly synchronized-power continuity, already sufficient at
`q=2`; the second and third are R-427's reducedness/idempotent alternatives.
Coherence over all `q` neither proves nor weakens them.  Any proof must use
an identity peculiar to the singular complete graph orbit of the same fixed
mixing `T`, absent from the all-scale WAP model and not supplied by finite
cyclic one-generator provenance.
