# R-358 — Sparse cocycle programming cannot align escaping role permutations

## 0. Scope and outcome

Let `(Omega,nu,S)` be an invertible mixing probability system and let
`a:Omega->Z` be the generator of an integer cocycle

```text
A_n(omega)= sum_(j=0)^(n-1) a(S^j omega),                  n>0,
A_0=0,
A_n(omega)=-sum_(j=n)^(-1) a(S^j omega),                  n<0.       (0.1)
```

The proposed typed-to-untyped construction asks for finitely many such
generators `a_k`, new pairwise-separated rows `q_i(m)`, and deterministic
targets `b_(k,i)(m)=n_(sigma_k(i))(m)` such that

```text
P{A_(k,q_i(m))=b_(k,i)(m)} -> 1                            (0.2)
```

uniformly over the finite sets of `k` and `i`.  The hope was to use rare
Rokhlin-tower layers to program (0.2), and then to use the skew product

```text
R(omega,x_1,...,x_K)
 =(S omega,T^(a_1(omega))x_1,...,T^(a_K(omega))x_K)         (0.3)
```

to place several role permutations of one typed graph joining in a single
ordinary off-diagonal row.

There is an exact obstruction before any tower construction begins.

**Deterministic-sum rigidity.**  If `|q_m|->infinity` and the Birkhoff
sums of one integer generator concentrate at any deterministic integers,
then the generator is constant almost everywhere.  Thus

```text
A_n=c n                                                        (0.4)
```

for one `c in Z`.  The proof is the one-line cocycle boundary identity

```text
A_q o S-A_q=a o S^q-a                                      (0.5)
```

followed by mixing; Section 2 supplies the countable-state and negative-time
audit.

Consequently, for a separated row and finitely many tracks, (0.2) forces

```text
b_(k,i)(m)=c_k q_i(m)                                      (0.6)
```

eventually, simultaneously for every `k,i`.  Arbitrary role permutations
do not have this rank-one form.  Already

```text
(n_0,n_1,n_2)=(m,m^2,m^3),
sigma_0=id,       sigma_1=(0 1)                            (0.7)
```

is impossible.

This obstruction uses only mixing of the base.  It is unaffected by zero
entropy, unbounded increments, sparse tower layers, Borel--Cantelli
convergence, or negative target times.

There are two further independent failures in the intended application.

1. Interpolation on selected rows would not prove that (0.3) is mixing;
   mixing follows from an all-time escape condition on every cocycle sum.
   Zero entropy of the base also does not make (0.3) zero entropy.
2. Even a hypothetical fiber-row alignment would not produce the
   homogeneous full-Latin graph required in R-336.  Hiding the base does
   not define an `R`-factor when the cocycles vary.  Keeping the base leaves
   an independent base output, so the full-state law is not a graph.
   Moreover, the semisymmetrized Latin operation is equivariant only under
   the matched typed action supplied by the original construction; unequal
   cocycle exponents require new autotopism identities.  A coordinatewise
   quasigroup Bernoulli stress forces all three exponents to be equal.

Thus sparse cocycle programming is rigorously closed as a universal
typed-to-untyped mechanism.  No multiple-mixing conclusion is used in the
obstruction.

---

## 1. Cocycle conventions and the boundary identity

Definition (0.1) gives, for all `p,q in Z`,

```text
A_(p+q)(omega)=A_p(omega)+A_q(S^p omega).               (1.1)
```

The convention is deliberately two-sided.  Direct cancellation gives,
for every `q in Z`,

```text
A_q(S omega)-A_q(omega)=a(S^q omega)-a(omega).           (1.2)
```

For example, when `q=-1`, both sides equal
`a(S^(-1)omega)-a(omega)`.  Hence no normalization to positive times is
being made.

The only mixing fact needed below is the following elementary version for
a countable-valued observable.

### Lemma 1.1 (equality probability under mixing)

Let `f:Omega->Z` be measurable and let

```text
p_z=nu{f=z}.
```

For every integer sequence `|q_m|->infinity`,

```text
nu{f o S^(q_m)=f} -> sum_(z in Z) p_z^2.                 (1.3)
```

#### Proof

For a finite set `E subset Z`, mixing gives

```text
sum_(z in E) nu{f=z, f o S^(q_m)=z}
   -> sum_(z in E)p_z^2.                                 (1.4)
```

The equality event outside this finite sum is bounded above by

```text
nu{f notin E}+nu{f o S^(q_m) notin E}=2 nu{f notin E}.   (1.5)
```

First let `m->infinity`, then increase finite `E` to `Z`.  The matching
lower bound is (1.4).  This proves (1.3).  QED.

Notice that `sum p_z^2=1` holds exactly when the law of `f` is a point
mass.

---

## 2. Deterministic cocycle sums force a constant generator

### Theorem 2.1 (deterministic-sum rigidity)

Let `S` be invertible and mixing and let `a:Omega->Z` be arbitrary; no
integrability or boundedness is assumed.  Suppose `|q_m|->infinity` and
there are deterministic `b_m in Z` such that

```text
nu{A_(q_m)=b_m}->1.                                      (2.1)
```

Then there is a single `c in Z` such that

```text
a=c almost everywhere,        A_n=c n for every n in Z, (2.2)
b_m=c q_m eventually.                                      (2.3)
```

The same conclusion follows if `A_(q_m)-b_m->0` in probability, with
integer `b_m`.

#### Proof

By invariance of `nu`, (2.1) also holds with `A_(q_m) o S` in place of
`A_(q_m)`.  Therefore

```text
A_(q_m) o S-A_(q_m) ->0 in probability.                 (2.4)
```

By (1.2), this says

```text
a o S^(q_m)-a ->0 in probability.                        (2.5)
```

The difference is integer-valued, so

```text
nu{a o S^(q_m)=a}->1.                                    (2.6)
```

Lemma 1.1 identifies the limit as `sum_z nu{a=z}^2`.  Hence the law of
`a` is a point mass, say at `c`.  Formula (0.1) now gives `A_n=cn` for
positive and negative `n`.  The probability in (2.1) is consequently the
zero-one number `1_{b_m=cq_m}`; convergence to one makes the equality
eventual.  Finally, for integer-valued variables, convergence to zero in
probability implies equality with probability tending to one, proving the
last assertion.  QED.

### Why rare tower layers cannot evade Theorem 2.1

Suppose a tower construction produces approximants `a^(ell)` and sparse
corrections, with Borel--Cantelli used to obtain a pointwise finite limit
`a`.  Once the limit is a fixed measurable generator, (1.2) holds
pointwise.  A programmed length-`q` window on a set of measure `1-epsilon`
forces

```text
nu{a o S^q=a} >= 1-2 epsilon.                            (2.7)
```

Thus successful programming at escaping lengths would make one fixed
observable asymptotically invariant along those lengths.  Mixing makes
that possible only for a constant observable.  If the corrections do not
converge to a fixed generator, they do not define one transformation `R`;
if equality holds only for starting points in a thin tower base rather
than in `nu`-probability, it is not (0.2).  These alternatives exhaust the
usual sparse-layer escape routes.

---

## 3. The separated-array obstruction

Let `I` and `K` be finite nonempty sets, with `|I|>=2`.  For every `m`, let
`q_i(m) in Z`, `i in I`, satisfy

```text
D_m=min_(i!=j)|q_i(m)-q_j(m)| -> infinity.                (3.1)
```

For each `k in K`, let `a_k:Omega->Z` have cocycle sums `A_(k,n)`, and let
`b_(k,i)(m) in Z` be deterministic.

### Corollary 3.1 (finite programmed arrays have rank one)

If

```text
min_(k in K,i in I) nu{A_(k,q_i(m))=b_(k,i)(m)} ->1,      (3.2)
```

then constants `c_k in Z` exist such that, for all sufficiently large
`m`, simultaneously for every `k,i`,

```text
a_k=c_k almost everywhere,
b_(k,i)(m)=c_k q_i(m).                                   (3.3)
```

#### Proof

For each `m`, (3.1) implies

```text
max_(i in I)|q_i(m)| >= D_m/2.                           (3.4)
```

After passing to a subsequence, one fixed `i_*` realizes the maximum up
to this bound, so `|q_(i_*)(m)|->infinity` on that subsequence.  Apply
Theorem 2.1 to `a_k` and the `i_*` part of (3.2), separately for the
finitely many `k`.  This makes every `a_k` a global constant.  Now every
probability in (3.2) is zero or one.  Its convergence to one and finiteness
of `K times I` give all equalities in (3.3) eventually.  QED.

Uniformity in (3.2) is convenient but not essential: finitely many
coordinatewise limits give the same conclusion.

### Corollary 3.2 (role permutations fail)

Take three original times

```text
n_0(m)=m,       n_1(m)=m^2,       n_2(m)=m^3,             (3.5)
```

which are pairwise separated.  Let `sigma_0=id` and let `sigma_1` exchange
roles `0` and `1`.  There do not exist a mixing base, two integer
cocycles, and a separated row `(q_0,q_1,q_2)` satisfying

```text
A_(k,q_i(m))=n_(sigma_k(i))(m) in probability             (3.6)
```

for `k=0,1` and `i=0,1,2`.

#### Proof

Corollary 3.1 gives constants `c_0,c_1`.  Since all targets in (3.5) are
nonzero, both constants are nonzero.  For roles `0` and `1`, eventual
equality would give simultaneously

```text
c_1/c_0=n_1/n_0=m,
c_1/c_0=n_0/n_1=1/m,                                    (3.7)
```

an impossibility for large `m`.  QED.

The same argument excludes cyclic role permutations.  More generally,
all target rows would have to be integer multiples of the one row
`(q_i(m))_i`; arbitrary separated tuples have no such proportionality.

---

## 4. What is actually needed for the skew product to mix

The obstruction above is enough to close the proposed interpolation.
For completeness, this section audits two extra claims that would have
been needed even if interpolation were possible.

Let `T` be an invertible mixing transformation of `(X,mu)` and define `R`
by (0.3).  It is invertible, with the evident inverse using
`a_k(S^(-1)omega)`.

### Proposition 4.1 (an all-time escape criterion)

Assume that, for every `k`,

```text
|A_(k,n)| -> infinity in nu-probability as |n|->infinity. (4.1)
```

Then `R` is mixing.

#### Proof

It suffices to use bounded tensor rectangles

```text
F(omega,x)=f(omega) product_k f_k(x_k),
G(omega,x)=g(omega) product_k g_k(x_k).                  (4.2)
```

Conditioning on `omega`, their correlation at time `n` is

```text
int f(omega)g(S^n omega)
    product_k <f_k,g_k o T^(A_(k,n)(omega))> dnu(omega). (4.3)
```

By mixing of `T` and (4.1), the finite product of fiber coefficients
converges in probability, hence in `L1`, to the product of the fiber
means.  The error in (4.3) tends to zero.  The remaining base coefficient
converges to the product of its means by mixing of `S`.  Tensor rectangles
are dense in `L2`, proving the assertion.  QED.

Programming (0.2) only at finitely many selected times in each row gives
no information about (4.1) at the other integers.  Thus selected-row
interpolation alone never justified the claim that `R` was mixing.

### Entropy audit

Zero entropy of `S` does not imply zero entropy of `R`.  In the only case
allowed by deterministic-sum programming, `a_k=c_k`, one has the direct
product

```text
R=S times T^(c_1) times ... times T^(c_K),                (4.4)
```

and therefore

```text
h(R)=h(S)+sum_k |c_k|h(T)                                (4.5)
```

with the usual extended-value convention.  Hence a zero-entropy base can
carry a positive- or infinite-entropy skew product.  If some `c_k=0` and
`X` is nontrivial, (4.4) is not mixing.  For nonconstant unbounded
cocycles there is likewise no zero-entropy conclusion from the base
hypothesis alone; arbitrary-time sampling of a fiber needs a separate
relative-entropy estimate.

---

## 5. Hiding the base: factor and fixed-transfer obstructions

For one fiber coordinate, the projection `(omega,x)|->x` is not normally
a factor of

```text
(omega,x)|->(S omega,T^(a(omega))x).                      (5.1)
```

If `T` is a nontrivial mixing transformation, its powers are distinct
modulo null sets.  Thus a fixed transformation `Q` on `X` can satisfy

```text
T^(a(omega))x=Qx almost everywhere                       (5.2)
```

only when `a` is constant almost everywhere.  In particular, simply
discarding `omega` discards invariance, not merely notation.

A natural attempted repair is a power gauge

```text
y=T^(b(omega))x.                                         (5.3)
```

It turns (5.1) into `(S omega,T^c y)` exactly when

```text
a(omega)=c+b(omega)-b(S omega).                          (5.4)
```

Thus hiding the base by this canonical conjugacy requires the cocycle to
be cohomologous to a constant.

### Lemma 5.1 (fixed transfers cannot permute escaping targets)

Let `d:Omega->Z` be measurable and `|q_m|->infinity`.  If deterministic
integers `e_m` satisfy

```text
d-d o S^(q_m)-e_m ->0 in probability,                    (5.5)
```

then `d` is constant and `e_m=0` eventually.

#### Proof

Mixing makes the law of `(d,d o S^(q_m))` converge to two independent
copies of the fixed law of `d`.  Their difference laws are tight.  Hence
`e_m` cannot escape to infinity.  Along a subsequence on which `e_m=e` is
fixed, (5.5) says that the difference of two independent copies is the
constant `e` almost surely.  Symmetry forces `e=0`, and independence then
forces the law of `d` to be a point mass.  Every infinite subsequence has
the same conclusion, proving eventual `e_m=0`.  QED.

If two tracks have cohomologous forms

```text
a_k=c_k+b_k-b_k o S,
a_l=c_l+b_l-b_l o S,                                    (5.6)
```

then

```text
A_(k,q)-A_(l,q)
 =(c_k-c_l)q+d-d o S^q,       d=b_k-b_l.                 (5.7)
```

Lemma 5.1 says that concentration of this difference at a deterministic
target forces the transfer difference to be constant and the target to
be exactly linear in `q`.  Consequently cohomologous/conjugate tracks do
not restore the missing role permutations; their only concentrated
freedom is the same rank-one freedom already present in (0.6).

---

## 6. Why fiber alignment would still not give an ordinary Latin graph

Assume counterfactually that a variable-cocycle interpolation had aligned
several fiber tracks.  At a selected three-time row, projection to the
fibers could then converge to a tensor of differently permuted copies of
the typed limit law.  This observation is not an ordinary graph cluster
of a factor transformation:

* by Section 5, the fiber sigma-algebra is not `R`-invariant when the
  cocycles vary;
* the full `R`-states also contain
  `(S^(q_0)omega,S^(q_1)omega,S^(q_2)omega)`.

Grant the route its most favorable base behavior and suppose this base row
converges to `nu^3`.  Concentration of the fiber exponents at deterministic
targets makes the full limit the product of that base law with the aligned
fiber law.  Even if the fiber output is a deterministic full-Latin
function of the two fiber inputs, the output base coordinate is independent
of the two input base coordinates.  On a nontrivial mixing base it is not
measurable from them.  Hence the law on full states is not a graph, let
alone a full-Latin graph.

If instead one asks the base row itself to be a pairwise-independent graph
and combines its graph operation with the fiber operation, one has inserted
on `S` precisely the kind of hard off-diagonal endpoint that the argument
was meant to rule out.  Producing a fixed equivariant full-Latin operation
on the base is not a consequence of sparse programming.  Allowing a
different finite-stage map depending on `m` also does not meet R-336,
which requires one fixed operation and its graph law.

---

## 7. Semisymmetrization and the unmatched-exponent defect

Let the typed hard law be the graph of

```text
F:Z_0 times Z_1 -> Z_2,                                  (7.1)
```

with divisions, and let the role actions satisfy exactly

```text
F(S_0^n x,S_1^n y)=S_2^n F(x,y),       n in Z.           (7.2)

```

The standard semisymmetrization on
`W=Z_0 times Z_1 times Z_2` is

```text
G(x,y)=(D_0(x_1,y_2), D_1(y_0,x_2), F(x_0,y_1)).         (7.3)
```

It is a measured full-Latin operation and is equivariant under the matched
action `S_0 times S_1 times S_2` because every equation in (7.3) uses one
common exponent.  A cocycle skew action would instead require identities
of the form

```text
F(S_0^alpha x,S_1^beta y)=S_2^gamma F(x,y)               (7.4)
```

for unequal random values `alpha,beta,gamma`.  Identity (7.2) supplies
nothing of this kind.  Independent base inputs make the three random
values still less compatible.

The defect is real, not a missing formal manipulation.

### Proposition 7.1 (coordinatewise quasigroup stress)

Let `Q` be any nontrivial finite quasigroup, let `Z=Q^Z` with product
measure, let `U` be the shift, and define `F` coordinatewise from the
quasigroup operation.  If integers `p,q,r` satisfy

```text
F(U^p x,U^q y)=U^r F(x,y) almost everywhere,             (7.5)
```

then

```text
p=q=r.                                                    (7.6)
```

#### Proof

At coordinate zero, the left side of (7.5) depends bijectively on the
independent coordinates `x_p` and `y_q`, while the right side depends
bijectively on `x_r` and `y_r`.  If `p!=r`, hold all other coordinates
fixed and vary the independent coordinate that occurs only on one side;
Latin injectivity contradicts equality almost surely.  Thus `p=r`; the
same column argument gives `q=r`.  QED.

This Bernoulli example is only an algebraic stress (it has positive
entropy), but it proves that unmatched-exponent covariance cannot be
deduced from full-Latin structure, mixing, and diagonal equivariance.
For such a stress, time-one equivariance of a cocycle semisymmetrization
forces the relevant cocycle values to agree pointwise.  Equal cocycles
give identical accumulated times on all tracks and therefore cannot
implement different role permutations.

On two independent full states one would additionally need a measured
full-Latin operation on their two base coordinates in order even to define
the output base coordinate equivariantly.  Choosing one input base loses
one of the Latin divisions; ignoring both loses a probability-preserving
output.  This is the same full-state graph defect from Section 6.

---

## 8. Exact status

The strongest result of this route is Theorem 2.1 and its finite-array
Corollary 3.1.  They give an exact, hypothesis-minimal obstruction to the
requested sparse cocycle interpolation over a mixing base.  The proposed
mechanism is blocked strictly before the multiple-mixing conjecture: its
interpolation assertion is false for the explicit separated row (3.5)
and two role permutations.

The separate skew-product and semisymmetrization audits show that even a
weaker selected-row alignment would still need three new ingredients:
all-time cocycle escape, an invariant way to retain the fibers while
hiding the base, and matched-exponent equivariance of one fixed homogeneous
Latin operation.  None follows from the proposed programming, and the last
two are contradicted by exact general stresses above.

