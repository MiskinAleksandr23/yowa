# R-165: orbit-equivalence labelings, dyadic simplices, and the rank-one no-go

## 0. Scope and conclusion

This note tests whether Dye/amenable-orbit-equivalence flexibility can turn
one separated bad `Z`-row into a positive-mass simplex row for the
twofold-mixing algebraic `Z^s` action used in R-140.  The proposed object is
a measurable, equivariant enumeration of each `Z`-orbit by `Z^s`.

There is a sharp obstruction.  Let `R` be mixing and let
`phi_x:Z -> Z^s` be an equivariant measurable bijection on almost every
orbit.  For arbitrary pairwise-separated `(s+1)`-tuples, the probability
that their labels form a dyadic affine copy of

```text
Delta_s={0,e_1,...,e_s}
```

cannot stay bounded below.  This remains true if the vertex permutation
changes with the stage, and also if the event is allowed to choose any
dyadic scale at least a prescribed level.

The proof has two branches.  Bounded target scales are excluded by an
exact mass-transport identity coming from bijectivity.  Unbounded scales
give deep returns in every fixed dyadic quotient, so R-158 makes the orbit
cocycle cohomologous to one integer vector.  Tightness of the transfer then
forces all simplex directions to lie within bounded distance of one line,
which a full-rank simplex cannot do.

Thus ordinary orbit equivalence can supply a `Z^s` labeling, and its
associated skew with any mixing `Z^s` action is indeed mixing, but no such
labeling can retain a uniform positive density of increasingly deep
simplex alignments.  A Loeb/boundary version does not evade the obstruction
if it has an exact standard `Z^s`-valued cocycle and a fixed positive event:
those data lie in a countably generated standard mixing factor.

---

## 1. The exact measurable labeling problem

Let `(Omega,F,P,R)` be an invertible probability-preserving system and let
`s>=2`.  A **stationary orbit labeling by `Z^s`** is a measurable family

```text
phi_x:Z -> Z^s
```

such that, almost surely,

```text
phi_x(0)=0,                                             (1.1)
phi_(R^k x)(n)=phi_x(n+k)-phi_x(k)  for all k,n in Z,   (1.2)
phi_x is a bijection Z -> Z^s.                         (1.3)
```

All quantifiers over `k,n` are harmless because they are countable.  Put

```text
c(x)=phi_x(1).                                         (1.4)
```

Then (1.2) says exactly that `phi` is the signed cocycle-sum process:

```text
phi_x(n)=c^(n)(x),                                     (1.5)
c^(n)(x)=sum_(j=0)^(n-1)c(R^j x)       (n>0),
c^(0)=0,
c^(-n)(x)=-c^(n)(R^(-n)x).                            (1.6)
```

Conversely, a `Z^s`-valued cocycle whose maps `n -> c^(n)(x)` are a.e.
bijections gives (1.1)--(1.3).

### Proposition 1.1 (equivalence with a full-group `Z^s` action)

Every labeling (1.1)--(1.3) defines a free probability-preserving `Z^s`
action `B` with exactly the same orbit relation as `R`, by

```text
B^g x=R^(k_x(g))x,        k_x(g)=phi_x^(-1)(g).        (1.7)
```

Conversely, an orbit equivalence between `R` and a free p.m.p. `Z^s`
action gives such a labeling.

#### Proof

If `y=R^(k_x(g))x`, (1.2) gives

```text
phi_y(l)=phi_x(l+k_x(g))-g.                            (1.8)
```

Therefore the index which gives label `h` from `y` is
`k_x(g+h)-k_x(g)`, and hence `B^hB^g=B^(g+h)`.  The inverse is `B^(-g)`,
so the action is free.  Each `B^g` is a countable measurable pasting of
powers of `R`; its image pieces also partition `Omega`, and invariance of
`P` on each piece proves that it is measure preserving.  Surjectivity of
`phi_x` says that its orbit is the whole `R`-orbit.  The converse is the
usual orbit cocycle, normalized at the root.  QED.

Thus the question is not whether amenable orbit equivalence gives a
labeling.  It does.  The additional question is whether one can impose the
following positive-density shape constraint while keeping `R` mixing.

Let

```text
n_0(m),...,n_s(m) in Z,
min_(i ne j)|n_i(m)-n_j(m)| -> infinity.               (1.9)
```

After rerooting at `n_0(m)`, put `d_i(m)=n_i(m)-n_0(m)` and use (1.2).
An affine dyadic simplex event is

```text
E_m={ there are L>=ell_m and a permutation pi of {0,...,s}
      such that
      phi_(R^(n_0(m))x)(d_i(m))
       =2^L(e_(pi(i))-e_(pi(0))) for every i },         (1.10)
```

where `e_0=0`.  Allowing signed coordinate permutations, or any fixed
finite collection of unimodular images of `Delta_s`, makes no difference
to the proof.

---

## 2. Bijectivity gives the exact mass-transport ledger

### Lemma 2.1

For every `g in Z^s`,

```text
sum_(n in Z) P(phi_x(n)=g)=1.                          (2.1)
```

Consequently, for every finite `F subset Z^s`,

```text
P(phi_x(n) in F) ->0             as |n|->infinity.    (2.2)
```

#### Proof

For almost every `x`, bijectivity gives

```text
sum_n 1_{phi_x(n)=g}=1.
```

Tonelli proves (2.1).  Every summable two-sided sequence tends to zero at
infinity, and summing over finite `F` proves (2.2).  QED.

This already excludes a positive lower bound in (1.10) along any
subsequence on which `L` is confined to a fixed finite set.  Indeed there
are only finitely many possible labels for each vertex, while
`|d_i(m)|->infinity` for every `i ne 0`.

It also proves escape in probability of the full orbit cocycle:

```text
P(c^(n)(x) in F)->0
```

for every finite `F`.  This fact will be useful for the skew-product audit
in Section 5.

---

## 3. Unbounded dyadic alignment forces cohomological rank one

We use the rigidity theorem proved in R-158.

### Imported theorem (R-158, exact form used here)

Let `R` be mixing and let `c:Omega->Z^s` be a measurable cocycle generator.
If `q_m -> +infinity` and there is `epsilon>0` such that, for every fixed
`L`,

```text
liminf_m P(c^(q_m) in 2^L Z^s)>=epsilon,               (3.1)
```

then there are `g in Z^s` and measurable `b:Omega->Z^s` with

```text
c(x)=g+b(Rx)-b(x).                                    (3.2)
```

The theorem requires no entropy, rank, spectrum, or symbolic hypothesis.
For negative `q_m`, apply it to `R^(-1)` and its reversed cocycle.

### Lemma 3.1 (one simplex vertex supplies deep return)

Suppose a fixed vertex assignment in (1.10) has probability at least
`epsilon>0` along a subsequence and its chosen scale satisfies
`L_m->infinity`.  Then (3.2) holds.

The same conclusion holds when the event may choose a random
`L>=ell_m`, where `ell_m->infinity`.

#### Proof

Choose one nonzero vertex role `i`.  After a sign subsequence,
`d_i(m)->+infinity` or `d_i(m)->-infinity`.  On the event,

```text
c^(d_i(m))(R^(n_0(m))x) in 2^(L_m) Z^s,               (3.3)
```

or, in the variable-scale version, it belongs to
`2^(ell_m)Z^s`.  Since `R^(n_0(m))x` has law `P`, (3.1) follows for every
fixed dyadic quotient.  R-158, with time reversal if needed, proves
(3.2).  QED.

The permutation in (1.10) creates no moving-observable leak.  There are
only `(s+1)!` assignments, so if `P(E_m)>=epsilon`, one assignment has
probability at least `epsilon/(s+1)!`; pass to a subsequence on which that
assignment is fixed.

---

## 4. A cohomologically rank-one path cannot trace a full simplex

### Lemma 4.1 (tight-transfer rank obstruction)

Assume (3.2).  Let `w_1,...,w_s` be the edge vectors from one vertex of an
affine unimodular simplex, so they form a basis of `Z^s`.  For arbitrary
integers `d_i(m)` and numbers `q_m->infinity`, one has

```text
P(c^(d_i(m))(x)=q_m w_i for all 1<=i<=s) ->0.          (4.1)
```

The conclusion is uniform if `q_m` is allowed to be any random integer at
least a deterministic `Q_m->infinity` on the event.

#### Proof

The cocycle identity telescopes for every signed integer `n`:

```text
c^(n)(x)=n g+b(R^n x)-b(x).                            (4.2)
```

Fix a proposed positive lower bound `epsilon`.  Since `b` is
`Z^s`-valued, choose `M` so that

```text
P(||b||>M)<epsilon/(2(s+1)).                           (4.3)
```

By invariance and a union bound, with probability greater than
`1-epsilon/2` all of

```text
b(x), b(R^(d_1(m))x),...,b(R^(d_s(m))x)               (4.4)
```

have norm at most `M`.  If the event in (4.1) had probability at least
`epsilon`, its intersection with (4.4) would be nonempty and (4.2) would
give the deterministic inequalities

```text
||q_m w_i-d_i(m)g||<=2M       for all i.               (4.5)
```

Choose a nonzero integer homomorphism

```text
ell:Z^s->Z,             ell(g)=0.                      (4.6)
```

Such an `ell` exists because `s>=2`; if `g=0`, take any nonzero coordinate
homomorphism.  Since the `w_i` form a basis, `ell(w_i)!=0` for at least one
`i`.  Applying `ell` to (4.5) gives

```text
q_m <= q_m|ell(w_i)| <= 2M ||ell||,                    (4.7)
```

which is impossible for large `m`.  If `q_m` is chosen on the event but
is at least `Q_m`, the same inequality with `Q_m` gives the contradiction.
QED.

The proof also handles any fixed finite family of unimodular orientations:
pass to one orientation.  More generally it handles varying integral
full-rank simplices after a common factor `q_m`, provided their edge
vectors cannot all approach the rational line `Qg`; the standard dyadic
simplex has the strongest possible uniform version because every vertex
edge family is unimodular.

### Theorem 4.2 (no uniform dyadic-simplex orbit labeling)

Let `R` be mixing, let `s>=2`, and let `phi` satisfy (1.1)--(1.3).  For
every pairwise-separated tuple sequence (1.9) and every sequence
`ell_m->infinity`, the events (1.10) satisfy

```text
P(E_m)->0.                                             (4.8)
```

The same is true for exact prescribed scales `L_m`, without assuming in
advance that `L_m->infinity`.

#### Proof

If (4.8) fails, pass to a subsequence with probability bounded below and
then to one fixed vertex assignment.  For `L>=ell_m`, Lemma 3.1 gives
(3.2), while Lemma 4.1 contradicts the full simplex event.

For exact `L_m`, a bounded-scale subsequence is excluded by Lemma 2.1.  On
the remaining subsequence `L_m->infinity`, the preceding argument applies.
QED.

No common set of points across different `m` is assumed.  Each alignment
event may occur on a different part of the space; only its uniform measure
is used.  The time tuples are completely arbitrary apart from pairwise
separation, and negative/interlaced times are covered by rerooting and time
reversal.

---

## 5. Why the route would otherwise have produced a mixing skew

The obstruction is not that an orbit-equivalence cocycle makes the
resulting one-generator skew nonmixing.

Let `S` be a mixing probability-preserving `Z^s` action on `(Y,nu)` and
define

```text
T_c(x,y)=(Rx,S^(c(x))y).                               (5.1)
```

### Proposition 5.1

If `R` is mixing and `phi_x(n)=c^(n)(x)` is bijective, then `T_c` is
mixing.

#### Proof

Lemma 2.1 gives `c^(n)->infinity` in probability.  For bounded simple
tensors, the correlation under `T_c^n` is

```text
int f_0(x) f_1(R^n x)
    [int g_0(y)g_1(S^(c^(n)(x))y)dnu] dP(x).           (5.2)
```

For fixed `g_0,g_1`, mixing of the `Z^s` action makes the bracket uniformly
close to `int g_0 int g_1` outside a finite set of group elements.  Escape
in probability removes that finite set, and mixing of `R` treats the
remaining base correlation.  Finite sums of tensors are dense in `L^2` of
the product and bounded approximation finishes the proof.  QED.

Take for `S` the R-140 algebraic `Z^s` action with relation
`1+u_1+...+u_s=0`.  Its defining sign character has conditional
`(s+1)`-point correlation one on every Frobenius simplex

```text
{0,2^L e_1,...,2^L e_s};                              (5.3)
```

all its character correlations are zero or one.  Hence a labeling with
`limsup P(E_m)>0` would make the mixing skew (5.1) fail order `s+1` along
the original arbitrary time tuples.  Theorem 4.2 identifies exactly why
the orbit-equivalence flexibility cannot furnish that labeling: uniform
Frobenius alignment is stronger than orbit equivalence and contradicts
deep-return rigidity.

This calculation also audits cancellation outside `E_m`: for the Haar
algebraic character the outside contribution is nonnegative, so the
simplex event alone would retain a lower bound.

---

## 6. Simultaneous shapes, equivariance, and boundary audit

1. **Infinitely many arbitrary time shapes.**  Theorem 4.2 is already
   simultaneous in the only relevant sense: one fixed equivariant
   labeling is tested against an arbitrary prescribed sequence of
   pairwise-separated tuples.  The events need not be nested or
   independent.  A fixed positive lower bound is impossible.
2. **Positive density is stronger, not different.**  If a positive-density
   set of stages has alignment probability at least `epsilon`, restrict to
   that subsequence; the theorem applies unchanged.
3. **Equivariance cannot be weakened silently.**  A collection of
   independent bijections chosen separately for each `m` can plainly place
   one finite tuple on a simplex.  It does not obey (1.2), does not define
   one cocycle or one full-group action, and yields moving observables.
4. **Rokhlin-tower labels.**  Prescribing the desired pattern on the middle
   of one tower level is a finite-stage construction.  Keeping one positive
   fraction through arbitrarily deep dyadic prescriptions would give
   exactly (3.3) in the limiting cocycle and is ruled out by R-158.  Thus
   boundary losses in successive tower modifications cannot have summable
   total while retaining those events.
5. **Loeb-to-standard boundary.**  Suppose a Loeb probability system has a
   mixing automorphism, an exact standard-valued
   `c:Omega->Z^s`, and fixed positive-mass events expressing bijectivity and
   (1.10).  The invariant sigma-algebra generated by the countable family

   ```text
   {c o R^n:n in Z}
   ```

   and the countably many event indicators is countably generated.  Its
   measure-algebra quotient is a standard probability factor; it is mixing
   because it is a factor of a mixing system.  All cocycle equations,
   bijectivity assertions, and simplex events are countable Boolean
   identities and survive in that factor.  Theorem 4.2 then gives a
   contradiction.  Therefore a nonstandard boundary can evade the no-go
   only by losing exact standard `Z^s` values, fixed positive mass, or the
   single measurable equivariant labeling when standardized—precisely the
   data needed for the proposed transfer.
6. **Relation to R-159.**  R-159 concerned probability bundles whose fibers
   are mixtures of literal off-diagonal graphs and proved relative graph
   cocycles are coboundaries.  Here the fiber is a freely chosen
   orbit-equivalent `Z^s` coordinate system, not a graph bundle.  The
   obstruction instead uses bijective mass transport plus the deep
   profinite return theorem, so it is a distinct full-group route.

---

## 7. Registry verdict

Amenable orbit equivalence supplies arbitrary orbit coordinates but not a
uniform dyadic-simplex incidence theorem.  For a mixing generator, such an
incidence theorem would force its `Z^s` orbit cocycle to be cohomologically
rank one and then demand that a rank-one path trace `s` independent
directions with bounded transfer error.  The latter probability tends to
zero.  Consequently this route cannot transfer the R-140 defect unless it
abandons a single equivariant labeling or permits the retained event mass
to vanish, either of which loses the required ordinary correlation.

