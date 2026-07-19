# R-412: Kadison equality and the distributional boundary for averaged faces

## 0. Scope and exact outcome

Let `s=r-1>=2`, let `N=r^d`, and retain the notation of R-405 and
R-409.  On the pure top sector the depth-`d` common-word and product-word
isometries are

```text
B_[d]=N^(-1/2)sum_(w in [r]^d) J_w^(tensor s),

D_[d]=(N^(-1/2)sum_wJ_w)^(tensor s).
```

This note proves the following exact obstruction.

* If a state-preserving positive unital map sends one bounded real response
  `B_[d]y` to `D_[d]y` without losing its `L2` norm, equality in
  Kadison's inequality puts `B_[d]y` in the multiplicative domain.  The map
  must then preserve its complete probability law, not only its norm.
* The common and product statistics have different laws in three literal
  face models.  For iid signs their fourth moments are

  ```text
  3-2/N                 and                 (3-2/N)^s.
  ```

  For iid standard Gaussians they are

  ```text
  3+(3^s-3)/N           and                 3^s.
  ```

  In the hard tensor model of R-249, the actual nonzero response has laws

  ```text
  beta S_d              and                 beta product_(j=1)^s S_d^(j),
  ```

  where `S_d` is an explicit normalized weight-enumerator statistic.  If
  `m_(4,d)=E S_d^4`, the fourth moments are

  ```text
  beta^4 m_(4,d)        and                 beta^4 m_(4,d)^s,
  ```

  and `m_(4,d)>1` at every positive depth.  An exact count gives
  `m_(4,d)->3`, so the fourth-moment gap tends to
  `beta^4(3^s-3)>0`.
* More quantitatively, if a Markov map sends a common statistic `F` to
  `cG`, then

  ```text
  |c| <= (E|F|^4/E|G|^4)^(1/4).
  ```

  Thus the obstruction is strict even before invoking the full
  multiplicative-domain conclusion.

The hypotheses matter.  R-405 constructs a norm-retaining **Hilbert**
direct limit, not a probability-algebra direct limit, and the one-`T`
hierarchy has not supplied the positive state-preserving comparison assumed
above.  The external Latin map

```text
phi(v_1,...,v_s)=-sum_jv_j
```

is a genuine multiplicative isometry on the label algebra.  It does not
transport the physical cell payload.  Consequently the results below give
a sharp test for a future positive comparison theorem; they do not assert
that such a theorem is already available and do not prove order descent.

---

## 1. Equality in Kadison's inequality

Let `(Omega,mu)` and `(Omega',nu)` be probability spaces.  A
**bistochastic Markov map** here means a positive unital linear map

```text
P:L^infinity(Omega,mu)->L^infinity(Omega',nu)        (1.1)
```

such that

```text
int Ph dnu=int h dmu                                  (1.2)
```

for every bounded `h`.  Normality is not needed for the algebraic statements
below.  Positivity from a commutative `C*`-algebra is complete positivity,
so Kadison--Schwarz applies.

### Proposition 1.1 (norm equality is distributional equality)

Let `P` satisfy (1.1)--(1.2), and let `f` be bounded.

1. If

   ```text
   ||Pf||_2=||f||_2,                                  (1.3)
   ```

   then `f` belongs to the multiplicative domain of `P`:

   ```text
   P(fg)=Pf Pg,       P(f^*g)=(Pf)^*Pg                (1.4)
   ```

   for every bounded `g`.
2. Every polynomial in `f,f^*` is preserved:

   ```text
   P q(f,f^*)=q(Pf,(Pf)^*).                           (1.5)
   ```

   In particular, the law of `Pf` under `nu` equals the law of `f` under
   `mu`.
3. If `f,g` are real, have the same nonzero `L2` norm, and

   ```text
   Pf=cg,             |c|=1,                          (1.6)
   ```

   then the law of `f` is the law of `cg`.  Therefore any mismatch of one
   bounded moment rules out (1.6).

#### Proof

Kadison--Schwarz gives the nonnegative defect

```text
Delta_f=P(f^*f)-(Pf)^*Pf>=0.                          (1.7)
```

State preservation and (1.3) give

```text
int Delta_f dnu=||f||_2^2-||Pf||_2^2=0,
```

hence `Delta_f=0` almost everywhere.  Because the domain is commutative,
the same equality applies to `ff^*`.  Equality in Kadison--Schwarz is the
multiplicative-domain criterion and gives (1.4).  Iteration gives (1.5).
Using (1.2), all mixed star moments of `f` and `Pf` coincide.  Their spectra
lie in one compact disk, and polynomials in `z,bar z` are uniformly dense in
the continuous functions on that disk.  Hence the two laws coincide.  The
last assertion is immediate.  QED.

For a finite root-of-unity-valued `f`, no continuity or normality issue is
present at all: every spectral idempotent `1_(f=zeta)` is a polynomial in
`f`, so (1.5) preserves its atom exactly.

### Proposition 1.2 (a quantitative fourth-moment bound)

Assume that `P` extends as a Markov contraction to the displayed `L4`
variables.  If

```text
PF=cG,                                                (1.8)
```

then

```text
|c|^4 E_nu|G|^4 <= E_mu|F|^4.                        (1.9)
```

#### Proof

Kadison--Schwarz applied twice gives

```text
|PF|^4 <= (P|F|^2)^2 <= P|F|^4.                     (1.10)
```

Integrate and use (1.2).  QED.

For unbounded variables, (1.9) is valid for a normal Markov kernel by
truncation.  All physical responses used in Section 5 are bounded, so the
main multiplicative-domain application needs no unbounded extension.

---

## 2. The common and product statistics

Let `(X_(j,w))`, `1<=j<=s`, `1<=w<=N`, be an array whose `s` role rows are
independent and identically distributed.  Put

```text
F_N=N^(-1/2)sum_(w=1)^N product_(j=1)^s X_(j,w),     (2.1)

G_N=product_(j=1)^s
       (N^(-1/2)sum_(w=1)^N X_(j,w)).                (2.2)
```

Equation (2.1) is the common-label image: every role uses the same `w`.
Equation (2.2) is the independent-label tensor image: expansion of the
product uses arbitrary `(w_1,...,w_s)`.  When the `X_(j,w)` are centered,
unit variance, and orthogonal across `w`, both statistics have mean zero and
variance one.  A state-preserving positive alignment `PF_N=G_N` is therefore
an equality case of Proposition 1.1 whenever the statistics are bounded.

The following two sections calculate their laws without any asymptotic
interchange.

---

## 3. Iid sign faces

Assume that all `X_(j,w)` are iid fair signs.  The products

```text
R_w=product_jX_(j,w)
```

are again iid fair signs.  Hence the exact common law is

```text
P(F_N=(N-2k)/sqrt(N))=2^(-N) binom(N,k),
                                      0<=k<=N.        (3.1)
```

The product law is the pushforward of `s` independent copies of (3.1) under
multiplication.  In particular,

```text
E F_N^2=E G_N^2=1,                                   (3.2)

E F_N^4=3-2/N,                                       (3.3)

E G_N^4=(3-2/N)^s.                                   (3.4)
```

Indeed, among the `N^4` ordered fourth-moment terms of a sign sum, exactly

```text
N+6 binom(N,2)=3N^2-2N                               (3.5)
```

have every index repeated an even number of times.  Independence across
roles gives (3.4).

For `N>1` and `s>=2`, (3.3) and (3.4) differ.  Thus no bistochastic Markov
map can satisfy `PF_N=G_N`.  Proposition 1.2 gives the explicit necessary
bound

```text
PF_N=cG_N
  => |c| <= (3-2/N)^(-(s-1)/4)<1.                   (3.6)
```

R-409's sup-norm argument gives the sharper bound
`|c|<=N^(-(s-1)/2)` for this exact Bernoulli statistic even without state
preservation.  Bound (3.6) is weaker, but it is distributional and applies
to every state-preserving Markov mechanism.

As `N=r^d->infinity`, the ordinary central limit theorem gives

```text
F_N => Z,                 G_N => product_(j=1)^s Z_j, (3.7)
```

where the `Z_j` are independent standard Gaussians.  Their fourth moments
are `3` and `3^s`, respectively.  Thus the common/product distinction
survives at the natural weak-law boundary; it is not a finite-lattice
artifact.

---

## 4. Iid Gaussian faces

Now let all `X_(j,w)` be iid standard real Gaussians.  Write

```text
R=product_(j=1)^s Z_j,
phi_s(t)=E exp(itR).                                  (4.1)
```

The exact characteristic functions are

```text
E exp(itF_N)=phi_s(t/sqrt(N))^N,                     (4.2)

E exp(itG_N)=phi_s(t).                               (4.3)
```

Formula (4.3) holds because each normalized row sum is itself exactly
standard Gaussian.  Since `E R^2=1` and `E R^4=3^s`, direct expansion of a
normalized iid sum gives

```text
E F_N^4=3+(3^s-3)/N,                                 (4.4)

E G_N^4=3^s.                                         (4.5)
```

For `N>1` and `s>=2`, (4.4) is strictly smaller than (4.5).  Hence every
Markov alignment `PF_N=cG_N` satisfies

```text
|c| <= ((3+(3^s-3)/N)/3^s)^(1/4)<1.                (4.6)
```

At infinite depth,

```text
F_N => Z,                 G_N has the law of R for all N, (4.7)
```

so the limiting fourth moments are again `3` and `3^s`.  This example uses
unbounded first-chaos variables, but Section 3 already provides a bounded
stress with the same limiting discrepancy.

---

## 5. The actual response in the hard tensor hierarchy

This section calculates the physical R-249 response rather than adding an
external iid label field.

### 5.1 The base response

Fix `r>=3`, set `s=r-1`, and let

```text
W_r={u in F_2^r:sum_i u_i=0},
V_d=W_r^(tensor d) subset F_2^([r]^d),
N=r^d,                  dim V_d=(r-1)^d.             (5.1)
```

At depth `d`, let `K^(d)` be Haar-uniform on `V_d`.  At one cell adjoin an
independent sign `Z` with mean

```text
beta in (-1,1)\{0}.                                  (5.2)
```

The base line has `sum_iK_i=0` and iid `Z_i`.  Define bounded centered unit
observables

```text
f(k,z)=(-1)^kz,             h(k,z)=(-1)^k.           (5.3)
```

If role zero is the target and the other `s` cells are the remote roles,
the response channel satisfies the exact identity

```text
C_0f
 =E(f(K_0,Z_0)|(K_j,Z_j)_(1<=j<=s))
 =beta product_(j=1)^s(-1)^(K_j)
 =beta h^(tensor s).                                 (5.4)
```

Thus `C_0f` is nonzero, bounded by `|beta|`, and has norm `|beta|`.

### 5.2 Exact finite-depth laws

Put

```text
S_d(K)=N^(-1/2)sum_(w in [r]^d)(-1)^(K_w).           (5.5)
```

Let `K^(1),...,K^(s)` be independent Haar copies of `V_d`.  Since the sum
of independent Haar variables on `V_d` is Haar, the coordinatewise sign
product associated with `K^(1)+...+K^(s)` has the same law as the field in
(5.5).  Consequently

```text
B_[d]C_0f  =_law beta S_d,                           (5.6)

D_[d]C_0f  =_law beta product_(j=1)^s S_d(K^(j)).    (5.7)
```

These are exact identities at every depth.

Let

```text
A_(d,l)=|{k in V_d:wt(k)=l}|                         (5.8)
```

be the weight distribution of the tensor code.  The complete scalar law is

```text
P(S_d=(N-2l)/sqrt(N))
 =2^(-(r-1)^d) A_(d,l),             0<=l<=N.         (5.9)
```

Equivalently, for every integer `q>=0`,

```text
m_(q,d):=E S_d^q
 =2^(-(r-1)^d)N^(-q/2)
    sum_(l=0)^N A_(d,l)(N-2l)^q.                    (5.10)
```

The common statistic has moment `beta^q m_(q,d)`, while the product
statistic has moment `beta^q m_(q,d)^s`.

### 5.3 Exact fourth moment

For a binary subspace `V subset F_2^I`, let `A_4(V^perp)` denote the number
of four-element subsets of `I` whose indicator belongs to `V^perp`.
Pairwise coordinate independence in `V_d` gives

```text
m_(4,d)=3-2/N+24 A_4(V_d^perp)/N^2.                 (5.11)
```

Indeed, the ordered quadruples with zero odd-multiplicity set contribute
`3N^2-2N`; a two-point odd set has zero expectation; and every four-point
dual support has `4!` orderings.

The dual supports of size four can be counted explicitly.

### Lemma 5.1 (weight-four dual words)

For `d>=1`,

```text
A_4(V_d^perp)=
  binom(d,2)3^d,        r=3,
  d4^(d-1),             r=4,
  0,                    r>=5.                        (5.12)
```

#### Proof

The dual `V_d^perp` is spanned by indicators of axis-parallel `r`-point
lines.  One inclusion follows because every line restriction of an element
of `W_r^(tensor d)` has even sum.  For completeness, slice an array
satisfying all line parities along its last coordinate.  Its `r` slices lie
in `V_(d-1)`, and the last-axis equations say that their pointwise sum is
zero.  Conversely those two conditions imply every line equation.  Hence
the line-parity space has dimension

```text
(r-1)dim V_(d-1)=(r-1)^d=dim V_d.
```

It is therefore exactly `V_d`, proving the asserted description of the
dual without an unrecorded coding-theory theorem.

We first record the minimum-word induction.  Slice a dual word `z` along
the last coordinate as `(z_0,...,z_(r-1))`.  Orthogonality to

```text
{(x_0,...,x_(r-1)) in V_(d-1)^r:sum_ax_a=0}
```

is equivalent to

```text
z_a+z_b in V_(d-1)^perp       for every a,b.        (5.13)
```

If one slice is zero, every slice is dual at depth `d-1`.  If no slice is
zero, the total support is at least `r`.  Induction from depth one therefore
shows that every nonzero dual word has weight at least `r`; at weight exactly
`r`, either one slice is a lower-depth line or all slices are the same
singleton.  In both cases the word is one axis-parallel line.

For `r>=5`, no weight-four word exists.  For `r=4`, every weight-four word
is a line, and there are `d4^(d-1)` lines.

It remains to treat `r=3`.  If a weight-four word has a zero outer slice,
then exactly one nonzero slice is a lower-depth weight-four word.  There are
`3A_4(d-1)` such supports.  If no slice is zero, the slice weights are
`(1,1,2)`.  The two singleton slices must have the same support point,
since their symmetric difference is a dual word of weight at most two.  The
symmetric difference of this singleton with the two-point slice is then a
minimum dual word of weight three, hence a line.  Therefore every
weight-four support is uniquely the symmetric difference of two
perpendicular three-point lines through their intersection.  Choose the
two-point outer slice, the common inner point, and the inner-axis direction;
this gives exactly

```text
3 times 3^(d-1) times (d-1)=(d-1)3^d
```

new supports.  Thus the recursion is

```text
A_4(d)=3A_4(d-1)+(d-1)3^d,       A_4(1)=0,          (5.14)
```

whose solution is `A_4(d)=binom(d,2)3^d`.  QED.

Substitution in (5.11) gives the fully explicit formulas

```text
m_(4,d)=
  3+(24binom(d,2)-2)/3^d,       r=3,
  3+(6d-2)/4^d,                 r=4,
  3-2/r^d,                      r>=5.                (5.15)
```

In particular,

```text
m_(4,d)>1             for every d>=1,
m_(4,d)->3.                                           (5.16)
```

Combining (5.6)--(5.7),

```text
E(B_[d]C_0f)^4=beta^4m_(4,d),                        (5.17)

E(D_[d]C_0f)^4=beta^4m_(4,d)^s.                     (5.18)
```

The two laws differ at every positive depth, and their fourth-moment gap
tends to

```text
beta^4(3^s-3)>0.                                     (5.19)
```

Therefore no bistochastic Markov map can send the hard common response in
(5.6) exactly to the hard product response in (5.7) without norm loss.  More
generally,

```text
P(B_[d]C_0f)=c D_[d]C_0f
 => |c|<=m_(4,d)^((1-s)/4),                          (5.20)
```

and the right side tends to `3^((1-s)/4)<1`.

The exact law (5.9) is available at each finite depth.  No claim that the
full sequence `S_d` converges in law is needed for (5.19): the fourth moments
are calculated directly.  This distinction matters because the normalized
face Hilbert direct limit is not itself a projective probability law.

---

## 6. What the one-`T` hierarchy does and does not provide

### 6.1 Boundedness of the genuine response

A failed correlation may be witnessed by bounded real observables: centered
indicators suffice.  If `C_0` is the response Markov channel and `f` is
bounded, then

```text
||C_0f||_infinity<=||f||_infinity.                   (6.1)
```

Thus the actual payload `y=C_0f` has enough boundedness for Proposition 1.1
at every fixed depth.  Moreover,

```text
||B_[d]y||_infinity <= N^(1/2)||y||_infinity,

||D_[d]y||_infinity <= N^(s/2)||y||_infinity.        (6.2)
```

So an exact finite-depth bistochastic comparison

```text
P_dB_[d]y=D_[d]y                                     (6.3)
```

would immediately force equality of the two finite-depth laws.  No
additional moment assumption is needed for that conclusion.

### 6.2 Why Kadison cannot yet be applied to the direct limit

The isometries used in R-405 are Hilbert-normalized sums.  On uncentered
spaces they satisfy

```text
A_d1=sqrt(r)1,          B_d1=sqrt(r)1,               (6.4)
```

not the unital identities required of probability pullbacks.  Therefore
the Hilbert direct limits `H_A` and `K_B` carry no canonical multiplication,
unit, or state for which the limiting response map is Markov.  Kadison's
inequality cannot be applied to an abstract contraction between these
Hilbert limits.

Even though the base payload is bounded, (6.2) grows with `d`.  Hence an
approximate `L2` comparison at increasing depths does not by itself permit
exchange of fourth moments or nonlinear functional calculus.  Such an
argument would need an exact finite-level Markov map, or a separately proved
uniform-integrability estimate.  The one-`T` face identities currently
provide neither.

The hard model is especially sharp: its fourth moments are uniformly
controlled and have the nonzero limiting gap (5.19), yet it lacks the
cross-stage realization by powers of one fixed mixing transformation.  The
iid sign model is realized inside one all-orders-mixing Bernoulli shift, but
has no persistent bad off-diagonal response.  The two tests isolate the two
pieces which have not been joined by a theorem.

### 6.3 Multiplicative domain of a payload is not a selector algebra

Even if norm equality puts one response `y` in a multiplicative domain, it
only puts the algebra generated by `y` there.  It does not put a faithful
face-address character or all face-selector projections in that domain.
The latter conclusion would require an additional identity saying that the
address is a measurable function of `y`, or a separate norm equality for a
multiplicative generator of the label algebra.  Neither follows from a
nonzero higher correlation.

---

## 7. External Latin labels versus physical face data

Let `G=Z/rZ` and define, coordinatewise on words,

```text
phi_d(v_1,...,v_s)=-sum_(j=1)^s v_j.                (7.1)
```

Because `s=r-1`,

```text
phi_d(w,...,w)=w.                                    (7.2)
```

The map is Haar preserving from `G^(ds)` to `G^d`, and its pullback

```text
U_dg(v_1,...,v_s)=g(phi_d(v_1,...,v_s))             (7.3)
```

is positive, unital, state preserving, multiplicative, and isometric on
every `L^p`.  Every label function lies in its multiplicative domain.  For a
faithful character `chi`, `U_dchi` is a pure top tensor character and has
the same complete law as `chi`.

There is no conflict with Sections 3--5.  The common physical statistic is

```text
N^(-1/2)sum_w product_j X_(j,w),                     (7.4)
```

whereas the product statistic is

```text
product_j(N^(-1/2)sum_wX_(j,w)).                     (7.5)
```

The label pullback (7.3) changes an external address.  It does not provide
the off-path physical variables `X_(j,phi_d(v))` from the variables
`X_(j,v_j)`, nor does it identify the face subalgebras indexed by those
addresses.  Any state-preserving positive extension which also mapped
(7.4) exactly to (7.5) would contradict the explicit law calculations
above in the stress models.

R-409 proves that after the external label is forgotten, every comparison
built from the certified face conditional expectations and pullbacks has
an explicit attenuating coefficient.  The present note gives an independent
reason why a hypothetical **nonattenuating** physical extension would need
new information: equality would force all response moments, not merely its
`L2` norm, to match.

---

## 8. Exact frontier

The following conditional statement is now fully proved:

> If the one-`T` origin supplies a state-preserving positive unital,
> finite-depth comparison `P_d` satisfying
> `P_dB_[d]y=D_[d]y` for a bounded nonzero response `y`, then the two
> response variables must have exactly the same probability law.

The iid sign, iid Gaussian, and hard tensor calculations show that this
conclusion is not a formal consequence of face orthogonality, projectivity,
forward/adjoint response recursion, or an external Latin selector.  In each
stress the two laws are explicitly different.

What remains unproved is precisely the origin-sensitive alternative needed
for order descent: either construct such a physical comparison for the
actual bad one-`T` hierarchy and derive a contradiction from structure
specific to that hierarchy, or prove that failure to construct it itself
produces a nonzero response in a proper-role factor.  Kadison equality does
not create the comparison, and no unrestricted multiple-mixing conclusion
is claimed here.

## 9. Quantifier and signed-time audit

1. Every calculation is at a fixed positive depth and uses the complete
   word family; no subsequence, density-one set, or Cesaro average replaces
   ordinary convergence.
2. The face labels are combinatorial addresses.  No ordering or positivity
   of physical times is used.  The original row may be normalized by one
   common time shift, including rows with negative times, before the face
   hierarchy is formed.
3. The Bernoulli and Gaussian examples test proposed universal comparison
   lemmas only.  They are not candidate failures of multiple mixing.
4. The hard tensor hierarchy realizes the static all-depth identities but
   not their origin as separated off-diagonal limits of one fixed mixing
   automorphism.
5. The exact Markov hypothesis (positive, unital, and state preserving) is
   never inferred from a bounded Hilbert operator.  This is the unresolved
   step, not a hidden assumption.
