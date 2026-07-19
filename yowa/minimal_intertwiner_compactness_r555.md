# R-555: minimal-order intertwiners and the compactness gap

## 0. Scope and outcome

Let `T` be an invertible mixing probability-preserving transformation and
let `r>=3` be its least failed mixing order.  This note starts directly from
one bad separated row and asks whether its one-dimensional operator shadows,
adjoint compositions, or repeated-coordinate splicings force a nonzero
compact or Hilbert--Schmidt Koopman intertwiner.

The exact outcome is as follows.

1. A bad row produces a nonzero Markov intertwiner

   ```text
   C_0:H_0 -> H_0^(tensor(r-1)),
   C_0 U^k=(U^k)^(tensor(r-1)) C_0.                    (0.1)
   ```

   It is maximally noncompact:

   ```text
   ||C_0||_essential=||C_0||.                         (0.2)
   ```

   The same holds for the nonzero Gram operators `C_0^*C_0` and
   `C_0C_0^*`.  Thus the exact sibling square supplied by graph provenance
   is noncompact, not a smoothing mechanism.

2. Consequently a proper-product invariant joining of a mixing system is
   product whenever its centered conditional channel is Hilbert--Schmidt;
   an `L2` density is a sufficient special case.  Any least-order defect
   must have a genuinely non-Hilbert--Schmidt conditional channel.

3. The bad multilinear coefficient has an exact one-dimensional graph
   representation.  Centered unimodular witnesses may be chosen so that it
   is a matrix coefficient of a WOT limit

   ```text
   B_m=U^(-p_s(m)) M_(product_(j=1)^(s-1)U^(p_j(m))u_j)
       ->B !=0,                 s=r-1,                 (0.3)
   ```

   where every `B_m` is unitary.  Hence

   ```text
   B_m^*B_m=B_mB_m^*=I,                               (0.4)

   B^*B=WOT-lim_m WOT-lim_n B_m^*B_n,
   BB^*=WOT-lim_m WOT-lim_n B_mB_n^*.                 (0.5)
   ```

   Formula (0.5) is lawful ordered splicing.  Replacing it by the
   same-index limit in (0.4) is exactly the forbidden multiplication of WOT
   limits.

4. Freezing the first graph row and sending a second separated row outward
   can keep at most one coordinate aligned with the frozen row.  It can
   therefore produce the one-coordinate conditional sibling square
   `C_0C_0^*`, but it cannot produce the reverse full-remote square
   `C_0^*C_0`.  A simultaneous two-row limit may retain several alignments,
   but identifying that synchronized limit with the iterated conditional
   square again exchanges limit orders.

5. Hard and noisy coordinatewise XOR joinings satisfy every origin-blind
   Markov, Hoeffding, intertwining, Gram, and diagonal-mixing identity here,
   while their top channels are explicitly infinite-rank and noncompact.
   Superlacunary quotient rows separately show that separated graph tags do
   not supply the multi-coordinate return needed for the reverse square.
   Neither stress is asserted to be a bad off-diagonal cluster of a mixing
   transformation.

The route therefore yields a sharp operator-ideal exclusion and an
exact operator description of a hypothetical defect.  It does not prove
order descent.  The missing statement is an origin-sensitive operation that
turns the one-coordinate graph square into a compact full-remote reverse
Gram, or otherwise supplies uniform finite-rank control.  No such operation
is derived below.

---

## 1. Least-order joining and its top multilinear form

After a common translation, a fixed coordinate permutation, and passage to
a subsequence, write the bad rows as

```text
p(m)=(0,p_1(m),...,p_s(m)),             s=r-1,
0<p_1(m)<...<p_s(m),
min_(i<j)|p_i(m)-p_j(m)| -> infinity,                  (1.1)
```

where the first minimum includes `p_0=0`, and suppose

```text
Delta_(p(m))
 =(x |->(x,T^(p_1(m))x,...,T^(p_s(m))x))_*mu
 ->lambda !=mu^r.                                    (1.2)
```

Since every proper subrow has length below `r`, minimality gives

```text
(pi_I)_*lambda=mu^I              for every proper I subset [r]. (1.3)
```

Define

```text
L(f_0,...,f_s)=int product_(i=0)^s f_i(x_i)dlambda.   (1.4)
```

The joining is diagonally invariant, so

```text
L(U^k f_0,...,U^k f_s)=L(f_0,...,f_s).               (1.5)
```

Every term of the expansion of (1.4) which omits a coordinate is its
product-measure value.  Thus the defect is entirely the centered top form.
For centered inputs, Cauchy--Schwarz using any one-coordinate/product-block
marginal gives

```text
|L(f_0,...,f_s)|<=product_(i=0)^s||f_i||_2.           (1.6)
```

It follows that there are bounded centered inputs with nonzero (1.4).

### Lemma 1.1 (unimodular witnesses)

There are centered unimodular `u_0,...,u_s` such that

```text
L(u_0,...,u_s)!=0.                                   (1.7)
```

#### Proof

A nontrivial mixing standard probability space is nonatomic.  After a
measure-space isomorphism with the circle, the nonconstant Fourier
characters are centered unimodular functions whose linear span is dense in
`H_0=L2_0(mu)`.  Approximate arbitrary nonzero witnesses by finite linear
combinations of these characters.  Joint continuity (1.6) and
multilinearity imply that at least one unimodular tuple has nonzero top
coefficient.  QED.

No dynamical compatibility of the chosen measure-space Fourier characters
is asserted or needed; they are fixed payloads in (1.2).

---

## 2. The Markov top intertwiner

Disintegrate over the marked coordinate and define both orientations of the
conditional channel:

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.       (2.1)

Q:L2(mu^s)->L2(mu),       (Qh)(x)=int h(y)kappa_x(dy),
C=Q^*:L2(mu)->L2(mu^s).
```

Equivalently,

```text
(Cf)(y)=E_lambda[f(X_0)|Y=y],                         (2.2)
```

and both `Q` and `C` are Markov contractions.  For `f in H_0` and
every proper `I subset [s]`,

```text
E[Cf(Y)|Y_I]=E[f(X_0)|Y_I]=0,                        (2.3)
```

because `(X_0,Y_I)` is product.  Hence

```text
C(H_0) subset H_0^(tensor s).                         (2.4)
```

Diagonal invariance gives the exact Koopman intertwining

```text
C U^k=(U^k)^(tensor s)C.                              (2.5)
```

Finally,

```text
L(f_0,...,f_s)
 =<Cf_0, conjugate(f_1) tensor ... tensor conjugate(f_s)> (2.6)
```

up to the fixed inner-product convention.  Thus the centered restriction

```text
C_0=C|_(H_0):H_0->H_0^(tensor s)                     (2.7)
```

is nonzero.

### Theorem 2.1 (maximal noncompactness)

Let `V=U^(tensor s)` on the top tensor sector.  For every compact
`K:H_0->H_0^(tensor s)`,

```text
||C_0-K||>=||C_0f||_2/||f||_2       for every nonzero f in H_0. (2.8)
```

Consequently

```text
||C_0||_essential=||C_0||>0.                         (2.9)
```

In particular `C_0` is neither compact nor Hilbert--Schmidt.

#### Proof

Mixing gives `U^n f->0` weakly for every `f in H_0`.  Compactness therefore
gives

```text
||K U^n f||_2->0.                                    (2.10)
```

On the other hand, (2.5) gives

```text
||C_0U^n f||_2=||V^nC_0f||_2=||C_0f||_2.             (2.11)
```

Apply `C_0-K` to the unit vector `U^nf/||f||_2`, take the lower limit, and
then take the supremum over `f`.  The opposite inequality in (2.9) follows
by taking `K=0`.  QED.

### Corollary 2.2 (the two Grams are also noncompact)

Put

```text
A=C_0^*C_0:H_0->H_0,
R=C_0C_0^*:H_0^(tensor s)->H_0^(tensor s).             (2.12)
```

Both are positive and nonzero.  The first commutes with `U`, and the second
commutes with `V`.  Since tensor powers of a mixing Koopman representation
are mixing on the top tensor sector, the proof of Theorem 2.1 gives

```text
||A||_essential=||A||,
||R||_essential=||R||.                                (2.13)
```

Equivalently, compactness of either Gram would imply compactness of `C_0`
and hence `C_0=0`.

### Corollary 2.3 (Hilbert--Schmidt channel and `L2`-density no-go)

If `C_0` is Hilbert--Schmidt, then `lambda=mu^r`.  Indeed, Theorem 2.1
forces `C_0=0`; hence `X_0` is independent of the full remote block, whose
law is already `mu^s`.

If a diagonally invariant proper-product joining `lambda` of a mixing `T`
has a density

```text
w=d lambda/d(mu^r) in L2(mu^r),                       (2.14)
```

then `lambda=mu^r`.

Indeed, (2.2) is then the integral operator with kernel `w(x,y)`.  Proper
productness says that every proper-coordinate conditional expectation of
`w-1` vanishes, so `w-1` belongs to the full top tensor sector
`H_0^(tensor r)`.  Its flattening from the marked coordinate to the remote
block is exactly `C_0` and is Hilbert--Schmidt.  Theorem 2.1 forces that
operator to vanish.  Injectivity of the `L2` kernel/operator correspondence
gives `w=1` almost everywhere.

Thus any hypothetical least-order cluster is necessarily outside the
Hilbert--Schmidt conditional-kernel class.  For context, the density
special case also follows directly from ergodicity of the product action:
an invariant density relative to `mu^r` is constant.  The useful content
here is the exclusion of an abstract Hilbert--Schmidt conditional channel
without first assuming absolute continuity of the joining.

---

## 3. A one-dimensional weighted-Koopman shadow

Use the unimodular witnesses from Lemma 1.1 and reserve coordinates `0` and
`s` as the two operator ends.  Put

```text
G_m=product_(j=1)^(s-1) U^(p_j(m))u_j,
B_m=U^(-p_s(m)) M_(G_m),                              (3.1)
```

where `M_g` denotes multiplication by `g`.  Since `|G_m|=1`, every `B_m`
is unitary.

For bounded `f,h`,

```text
<B_mf,h>
 =int f product_(j=1)^(s-1)U^(p_j(m))u_j
          conjugate(U^(p_s(m))h)dmu.                  (3.2)
```

The graph convergence (1.2) therefore gives a WOT limit

```text
B_m->B,                                               (3.3)
```

with

```text
<Bu_0,conjugate(u_s)>=L(u_0,...,u_s)!=0.              (3.4)
```

Hence `B!=0`.  Proper marginal productness also gives

```text
B1=B^*1=0.                                            (3.5)
```

This is a genuinely one-dimensional operator extracted from the same bad
row: no Cartesian product transformation and no external Markov coupling is
used.

More generally, for bounded middle payloads `phi_j`, the same definition
with `u_j` replaced by `phi_j` gives operators `B_(phi,m)->B_phi`.  If

```text
alpha_phi=product_(j=1)^(s-1)||phi_j||_2^2,            (3.6)
```

then lower-order mixing on the two re-rooted `(r-1)`-point rows gives

```text
B_(phi,m)^*B_(phi,m)->alpha_phi I        in WOT,
B_(phi,m)B_(phi,m)^*->alpha_phi I        in WOT.       (3.7)
```

For the unimodular witnesses, (3.7) is the exact identity `I` at every
`m`, not merely a limit.

### Proposition 3.1 (lawful ordered cross-Grams)

The adjoint is WOT continuous, and multiplication by one fixed bounded
operator is WOT continuous.  Therefore

```text
B^*B=WOT-lim_m WOT-lim_n B_m^*B_n,
BB^*=WOT-lim_m WOT-lim_n B_mB_n^*.                    (3.8)
```

For example,

```text
B_m^*B_n
 =M_(conjugate(G_m) U^(p_s(m)-p_s(n))G_n)
    U^(p_s(m)-p_s(n)).                                (3.9)
```

Every matrix coefficient in (3.9) is an actual finite correlation of
powers of the original `T`.  An ordinary diagonal choice, first freezing
`m` and then taking `n` sufficiently far out, realizes (3.8) without
multiplying WOT limits.

The comparison

```text
same index:       WOT-lim_m B_m^*B_m=I,
ordered indices: WOT-lim_m WOT-lim_n B_m^*B_n=B^*B   (3.10)
```

is the exact gap.  No continuity principle identifies the two sides.  In
particular, the unitary nature of the finite graph shadows does not make
`B` isometric, compact, or finite rank.

The family is covariant rather than individually equivariant: translating
all middle payloads conjugates the corresponding slice by Koopman powers.
Thus even if one particular `B_phi` happened to be compact, it would not be
a compact operator in the Koopman commutant.  The true equivariant object is
the full `C_0`, and Theorem 2.1 proves that it is maximally noncompact.

---

## 4. Which conditional square has graph provenance?

For any marked coordinate, the following ordered calculation freezes that
coordinate and sends two remote rows outward successively.  For a bounded
remote-block test `h`, use the pullback notation

```text
(Q_mh)(x)=h(T^(p_1(m))x,...,T^(p_s(m))x).             (4.1)
```

No bounded operator `Q_m:L2(mu^s)->L2(mu)` is asserted here: a finite graph
can charge a `mu^s`-null set.  Graph convergence says only the lawful
bounded-test identity

```text
int a Q_mh dmu -> int a Qh dmu.
```

If `a,h_1,h_2` are fixed and bounded, two successive applications give

```text
lim_m lim_n int a (Q_mh_1)(Q_nh_2)dmu
 =lim_m int a (Q_mh_1)(Qh_2)dmu
 =int a (Qh_1)(Qh_2)dmu.                             (4.2)
```

For each frozen `m`, all times in a sufficiently late `n`-row escape both
the frozen row and time zero.  A countable determining family and an
ordered diagonal choice therefore produce a single ordinary sequence

```text
0, p_i(a_M), p_i(b_M),                 1<=i<=s,       (4.3)
```

whose pairwise gaps tend to infinity and whose graph laws converge to

```text
mu(dx)kappa_x(dy^1)kappa_x(dy^2).                    (4.4)
```

Thus this composition is justified by finite correlations of the original
single `T`; no product of WOT limits occurs.  Deleting the time-zero anchor
gives the sibling joining on the two remote arms.  With the present
convention its Markov operator is

```text
R=C_0C_0^*.                                            (4.5)
```

It is an ordinary separated `2s`-coordinate one-`T` graph cluster.  By
Corollary 2.2, a nonzero bad channel makes this lawful sibling Gram
noncompact.

The reverse relative square first disintegrates `lambda` over the whole
remote block and takes two conditionally independent anchors.  Its
two-anchor operator is

```text
A=C_0^*C_0.                                            (4.6)
```

If (4.6) were the WOT limit of separated twofold graph joinings
`Delta_(0,h_m)` with `|h_m|->infinity`, mixing would force `A=0` on `H_0`.
But

```text
<f,Af>=||C_0f||_2^2,                                  (4.7)
```

so this would force `C_0=0` and close the induction.  The issue is therefore
not the consequence of a reverse-square realization; it is the realization
itself.

### Lemma 4.1 (a frozen row permits only one aligned coordinate)

Fix one row `p(m_0)`.  Let `p(n)+h_n` be shifted later rows, with
`n->infinity`.  For any fixed `C<infinity`, at most one coordinate of
`p(n)+h_n` can remain within distance `C` of any coordinate of the frozen
row.

#### Proof

If two distinct later coordinates `i!=j` are within `C` of frozen
coordinates `a,b`, then

```text
|[p_i(n)-p_j(n)]-[p_a(m_0)-p_b(m_0)]|<=2C.            (4.8)
```

The second bracket is fixed, whereas the absolute value of the first tends
to infinity by separation.  This is impossible.  QED.

Thus an ordered graph diagonalization may share one anchor and form (4.5),
but cannot keep the entire remote block common while the second row is sent
outward.  If both rows move together, several coordinate differences may
remain bounded, but the resulting object is a synchronized diagonal limit.
Declaring it to be the conditionally independent iterated limit (4.6)
exchanges a diagonal and an ordered limit, exactly as in (3.10).

### Repeated-coordinate extensions

Duplicating one graph time creates an exact diagonal coordinate.  Its
conditional operation contains pointwise multiplication/restriction to a
diagonal, which is singular rather than Hilbert--Schmidt on a nonatomic
space.  Separating the duplicate by an additional power `h->infinity`
makes that two-coordinate marginal product by mixing and destroys the
common-coordinate identity.  Repetition therefore either preserves a
singular diagonal or loses the response; it supplies no compact
intertwiner.

---

## 5. Gram and finite-rank ledgers

Let `(e_a)` be an orthonormal basis of `H_0` and let `P_N` project onto its
first `N` elements.  The only general Hilbert--Schmidt estimate furnished by
contractivity is

```text
||C_0P_N||_(S2)^2
 =sum_(a=1)^N||C_0e_a||_2^2
 =Tr(P_N A P_N)
 <=N||C_0||^2.                                        (5.1)
```

To prove that `C_0` is Hilbert--Schmidt one would need a bound independent
of `N`; to prove compactness one would need norm-small tails.  Neither
follows from (5.1), from proper Hoeffding support, or from qualitative
mixing.

Finite-partition conditional expectations do give finite-rank operators

```text
E_(P^s) C_0 E_P,                                      (5.2)
```

and these converge strongly as the partitions increase.  They cannot
converge in operator norm to a nonzero `C_0`: Theorem 2.1 gives distance at
least `||C_0||` from every compact operator.  Averaging their Koopman
conjugates restores approximate equivariance only by dispersing the fixed
response; a nonzero compact equivariant limit is excluded by the same
theorem.

For a fixed `f,g`, the Gram coefficient

```text
<C_0U^nf,C_0g>=<U^nf,Ag>                              (5.3)
```

tends to zero because `A` commutes with the mixing Koopman operator.  This
pointwise `C_0` decay is not summability and does not make `A` compact.  The
missing estimate is a uniform tail statement over an infinite orthonormal
family, not another fixed matrix coefficient.

At `r=3`, difference-grid cancellation can give additional finite Bessel
tradeoffs between forward and reflected responses.  It still does not
bound the trace in (5.1).  For `r>=4`, the analogous adjoint cross-product
leaves `2r-4` moving occurrences, already at least `r`, outside the
lower-order mixing hypothesis.  Treating one moving block as a fixed test
would be an illegal tuple-dependent use of mixing.

---

## 6. Hard and noisy XOR stress

Let

```text
Omega={-1,+1}^Z,
T=the Bernoulli shift,
Z_1,...,Z_s iid with law mu.                           (6.1)
```

For hard XOR put

```text
X_j=Z_j,                    1<=j<=s,
X_0(k)=product_(j=1)^s Z_j(k).                         (6.2)
```

The law `lambda_XOR` of `(X_0,...,X_s)` is a diagonally mixing
proper-product joining.  Let `chi_A(x)=product_(k in A)x(k)` for a finite
set `A subset Z`.  The top cochannel is explicit:

```text
C_0 chi_A=chi_A tensor ... tensor chi_A,       A nonempty. (6.3)
```

Consequently

```text
C_0^*C_0=I on H_0,
C_0C_0^*=projection onto
 closure span{chi_A^(tensor s):A nonempty}.            (6.4)
```

Both Grams have infinite rank and are noncompact; (5.1) is equality for
every Walsh-basis projection.

For a soft version, let `(E(k))` be an independent iid sign process with
mean `theta`, `0<|theta|<1`, and set

```text
X_0(k)=E(k)product_(j=1)^sZ_j(k).                      (6.5)
```

All proper coordinate marginals remain product and the diagonal joining is
mixing.  Now

```text
C_0chi_A=theta^|A| chi_A^(tensor s).                   (6.6)
```

For every singleton `A={k}`, the singular value is `|theta|`; translations
give infinitely many orthogonal such vectors.  Hence `C_0` is noncompact
for every `theta!=0`, despite arbitrarily soft response.

These joinings satisfy the Markov property, (2.3)--(2.5), all coordinate
conditional squares, the Gram identities, diagonal mixing, and complete
coordinate-shift escape to product.  They therefore falsify every proposed
compactness inference using only those origin-blind identities.  They are
not off-diagonal clusters of the Bernoulli shift, which is mixing of all
orders.  Their role is to isolate the additional graph-origin theorem that
would still be needed.

---

## 7. Superlacunary transient quotient stress

Put

```text
N_m=2^(2^m),
p(m)=(0,N_m,2N_m,...,sN_m).                           (7.1)
```

These rows are separated and superlacunary.  Suppose a shifted row
`p(n)+h` and a row `p(m)` have two coordinate matches within error `C`,
possibly after a coordinate permutation.  Subtracting the two matching
relations gives

```text
|(i-j)N_n-(a-b)N_m|<=2C                               (7.2)
```

for `i!=j` and `|a-b|<=s`.  For `n>m` sufficiently large,
`N_n>sN_m+2C`, so (7.2) is impossible.  Thus even a moving two-row splice
has at most one bounded coordinate alignment.

The sparse compact quotient model of R-550/R-553 assigns an exposed
nonproduct transient point to the tags `(N_m,2N_m,...,sN_m)` while every
unbounded translate of that point converges to the product point.  On its
affine probability simplex all coordinate maps are positive Markov
homeomorphisms, but the only invariant probability on the transient orbit
closure is supported at the product point.  A GNS or Gram construction from
that invariant probability therefore makes the exposed transient point a
null event rather than a recurrent compact vector.

This model is not a joining compactum of a mixing transformation, and no
correlation function realizing (7.1) is claimed.  It proves the narrower
logical point: separation, positivity, exposedness, compact orbit closure,
and quotient transience do not themselves create the multi-coordinate
self-return required by (4.6).  Actual one-T measure-theoretic structure
beyond the sparse graph tag must be used.

---

## 8. Exact gap and strength classification

The compactness route would close under any one of the following genuinely
new conclusions:

```text
(i)  C_0 is compact or Hilbert--Schmidt;
(ii) the reverse Gram C_0^*C_0 is a separated twofold graph limit;
(iii) finite-rank equivariant compressions converge to C_0 in norm;
(iv) Tr(P_NC_0^*C_0P_N) is bounded independently of N. (8.1)
```

Each conclusion forces `C_0=0` by Theorem 2.1 or mixing.  What the bad row
actually supplies is

```text
nonzero maximally noncompact C_0;
one-coordinate graph provenance for C_0C_0^*;
weighted-unitary WOT shadows B_m->B;
ordered cross-Grams B^*B and BB^*;
strong, but not norm, finite-partition approximation. (8.2)
```

The implication from (8.2) to any item of (8.1) is the exact unresolved
step.  XOR refutes it without an origin hypothesis; the superlacunary model
refutes obtaining it from sparse quotient recurrence alone.

### Mechanism registry

- **Family.** Minimal-failed-order Markov/Koopman intertwiners, scalarized
  weighted-unitary graph limits, ordered cross-Grams, and compactness.
- **Precise proposed mechanism.** Extract the nonzero top cochannel from a
  bad separated row, splice rows or adjoints using only one fixed `T`, and
  force the resulting equivariant operator into the compact or
  Hilbert--Schmidt ideal, where mixing would annihilate it.
- **Strongest proved lemma.** The bad joining gives a nonzero intertwiner
  `C_0` with `||C_0||_essential=||C_0||`; hence every nonproduct defect is
  maximally noncompact.  As a concrete positive consequence, every
  proper-product invariant joining with Hilbert--Schmidt centered channel
  is product (in particular, this applies to an `L2` density).  The same
  defect also yields the exact weighted-unitary representation (3.1)--(3.4)
  and the lawful ordered Gram identities (3.8).
- **Exact unresolved gap.** Produce a graph-origin-preserving reverse
  full-remote square, a norm-compact equivariant approximation, or a
  uniform trace bound.  Ordered row splicing freezes at most one common
  coordinate and yields the noncompact sibling Gram instead.
- **Strength classification.** The `L2`-density theorem and maximal
  noncompactness are rigorous necessary conditions, strictly weaker than
  order descent.  Any compactness theorem using only invariant
  proper-product Markov identities is false; a same-sequence one-T
  anti-sparsity or reverse-splicing theorem would be strictly stronger.
- **Concrete tests.** Hard XOR (`C_0` an isometry), noisy XOR (fixed
  positive singular value with infinite translation multiplicity),
  same-index versus ordered weighted-unitary Grams, finite-rank trace
  growth, repeated-coordinate diagonals, and superlacunary quotient rows.
- **Adversarial objections remaining.** XOR and the compact transient model
  are not bad off-diagonal clusters of their displayed mixing systems.
  Scalar slices `B_phi` are not individual Koopman intertwiners.  The
  reverse square is a Markov composition but lacks ordinary graph
  provenance.  No same-index WOT product, diagonal/iterated interchange,
  tuple-dependent mixing test, density hypothesis, or quantitative mixing
  rate is assumed.

**Status.** Completed exact intertwiner and compactness audit.  The report
proves maximal noncompactness and the Hilbert--Schmidt-channel no-go theorem
but does not prove order descent or mixing of all orders.
