# R-616: nonregenerative hierarchical clocks, positive carriers, and affine bridge rigidity

## 0. Outcome

Fix an invertible mixing probability automorphism `T`.  The proposed
compiler would take an arbitrary signed, pairwise-separated `r`-time row of
`T` and place its `r`-point correlation, with a coefficient bounded away
from zero, inside a two-point correlation of two fixed bounded observables
of one extension.  Mixing of that extension would have to follow from
twofold mixing of `T` alone.

No such compiler is constructed here.  Three exact no-go results close the
standard nonregenerative hierarchical implementations without assigning
disjoint schedule masses `p_m->0`.

1. **Positive nested carriers become rigidity.**  Suppose endpoint code
   functions at scale `m` converge in `L2`, and a mixing clock transports
   the first code to the second with error tending to zero at a lag
   `|L_m|->infinity`.  Both limiting codes are constant.  In particular,
   nested endpoint sets of uniformly positive, nonconull mass cannot be
   carried losslessly between their two ends at infinitely many escaping
   lags.  This covers a stabilized cutting-and-stacking name, a nested
   reversible program register, and every summably modified inherited
   code.  It is a fixed-test mixing argument, not a moving-set argument.

2. **New hierarchical information has an energy budget.**  If the row at
   level `m` is isolated in the `m`th martingale innovation of two fixed
   `L2` readers, then its coefficients are `l1`:

   ```text
   sum_m |lambda_m| <= ||F-EF||_2 ||G-EG||_2.          (0.1)
   ```

   The program events may overlap and may all have positive mass.  What is
   orthogonal is their *new information*, not a bank of disjoint schedule
   atoms.  Arbitrary nonlinear decoding and a reversible circuit inside
   each level are included through an arbitrary contraction between the
   two innovation spaces.

3. **Positive-recurrent Markov-additive bridges are affine.**  Let a
   countable irreducible aperiodic positive-recurrent Markov clock have an
   edge label `ell(i,j) in Z^q`.  If a translate of one fixed finite window
   captures a uniformly positive amount of the displacement law at
   infinitely many escaping times, then

   ```text
   ell(i,j)=c+h(j)-h(i)                                (0.2)
   ```

   on every positive transition.  Hence every persistent target vector is
   of the form

   ```text
   d(m)=L_m c+k                                        (0.3)
   ```

   after a subsequence.  The proof uses no Doeblin bound, moment, finite
   state space, or mixing rate.  It upgrades the path-coboundary theorem of
   R-296 to a state-potential theorem by inducing on returns to one state.

These results give the following architecture boundary.

```text
bounded-thickness tower endpoints       -> mass tends to zero;
positive-mass stabilized endpoints      -> fixed rigidity, not mixing;
fresh nested program refinements         -> l1 innovation budget;
positive-recurrent additive path bridge  -> one affine ray;
global common root under one scalar shift -> internal row gaps stay tight;
independent vector roots                  -> original common anchor is lost.
```

The remaining loophole is genuinely nonlocal.  It would need moving,
non-`L2`-precompact endpoint codes whose useful part is not localized in
orthogonal innovations, together with a nonadditive common-root action that
produces arbitrary vector row shapes.  It must still admit two fixed
bounded readers and an all-lag proof of mixing from mixing of `T`.  No
rank-one, Markov-additive, nested-register, or vector-cocycle construction
audited here supplies that action.  Proving that such an action is mixing
while its compiled coefficient persists would already resolve the original
multiple-mixing obstruction, so it cannot be inserted as a black box.

---

## 1. Target, normalization, and what a compiler must prove

Let `r>=3`, let `f_0,...,f_(r-1)` be bounded measurable functions, and let

```text
n_0(m)=0,
D_m=min_(i<j)|n_i(m)-n_j(m)| -> infinity.              (1.1)
```

Common translation gives `n_0(m)=0` for arbitrary signed rows.  A finite
subsequence fixes the ordering permutation if an argument needs one; none
of the main lemmas below does.  Write

```text
c_m=int_X product_(i=0)^(r-1) f_i(T^(n_i(m))x)dmu(x). (1.2)
```

At a least failed mixing order one may pass to a subsequence on which the
`f_i` are centered and

```text
c_m -> c_* !=0.                                       (1.3)
```

A useful lossless compiler would construct one probability automorphism
`S`, two fixed bounded functions `F,G`, escaping integers `L_m`, and a fixed
`lambda!=0` such that

```text
int F (G o S^(L_m)) = lambda c_m+o(1),                (1.4)
```

after harmless centering of `F,G`.  It would also prove

```text
T mixing  =>  S mixing                                (1.5)
```

without using any unproved higher-order mixing of `T`.  Then (1.3)--(1.5)
would contradict mixing of `S`.

R-610 constructs (1.4) exactly for every finite tuple catalogue with a
finite excursion clock.  Its countable version assigns stationary start
weights `p_m->0`, and fixed `L2` endpoints obey an `l1` budget.  The present
round asks whether a nested or coherent clock can reuse positive carrier
mass at all scales and thereby avoid that schedule ledger.

Two cautions are essential.

* Merely exhibiting moving sets `A_m,B_m` of positive mass with
  `R^(L_m)A_m=B_m` says nothing: for any automorphism and any `A_m`, one may
  define `B_m=R^(L_m)A_m`.  Mixing is not uniform over moving tests.
* Merely proving the auxiliary clock is mixing is not enough if the proof
  that the full extension is mixing already assumes the higher-order limit
  represented by (1.2).

The theorems below therefore use either convergence to fixed endpoint
readers, orthogonal sensitivity of fixed readers, or a fixed additive
cocycle.  Those are exactly the fixedness hypotheses present in the
proposed hierarchical architectures.

## 2. The fixed-limit bridge lemma

Let `(Omega,P,R)` be an invertible mixing probability automorphism and let
`U` be its Koopman unitary, `Ug=g o R`.  Mixing extends from indicators to
all `L2` pairs:

```text
<a,U^n b> -> conjugate(Ea) Eb,       |n|->infinity.    (2.1)
```

The following elementary lemma is the main positive-carrier obstruction.

### Theorem 2.1 (an escaping transported `L2` limit is constant)

Let `|L_m|->infinity` and let `a_m,b_m in L2(P)` satisfy

```text
a_m -> a,                 b_m -> b              in L2,
||a_m-U^(L_m)b_m||_2 ->0.                              (2.2)
```

Then `a=b=kappa` almost surely for one constant `kappa`.

#### Proof

From (2.2),

```text
||a-U^(L_m)b||_2
 <=||a-a_m||_2+||a_m-U^(L_m)b_m||_2+||b_m-b||_2
 ->0.                                                     (2.3)
```

Taking integrals in (2.3) gives `Ea=Eb`.  Taking norms gives
`||a||_2=||b||_2`, and expanding the square gives

```text
Re <a,U^(L_m)b> -> ||a||_2^2.                          (2.4)
```

On the other hand, mixing (2.1) and `Ea=Eb` make the left side tend to
`|Ea|^2`.  Thus

```text
||a||_2^2=|Ea|^2.                                     (2.5)
```

Equality in the variance identity makes `a` constant.  Equation (2.3)
then makes `b` the same constant.  QED.

No nesting, positivity, boundedness, or rate appears in Theorem 2.1.  Those
features enter through useful corollaries.

### Corollary 2.2 (nested lossless endpoint sets)

Let `A_m` and `B_m` converge in measure to `A` and `B`.  Suppose

```text
P(A_m symmetric_difference R^(-L_m)B_m)->0.           (2.6)
```

Then `A` and `B` are both null or both conull.

In particular, if `A_m` and `B_m` are decreasing families, their measures
are equal for every `m`, their common limiting measure lies strictly
between zero and one, and (2.6) holds, then `R` is not mixing.

#### Proof

Use Theorem 2.1 with `a_m=1_(A_m)` and `b_m=1_(B_m)`.  Indicator constants
are zero or one.  Decreasing families converge in `L2` to the indicators of
their intersections.  QED.

There is also a one-sided carrier form which does not assume equal endpoint
mass.

### Corollary 2.3 (almost-sure delivery forces a conull destination)

Assume `A_m->A` and `B_m->B` in measure and

```text
P(A_m minus R^(-L_m)B_m)->0.                           (2.7)
```

If `P(A)>0`, then `P(B)=1`.

#### Proof

The elementary comparison

```text
|P(A intersect R^(-L_m)B)
 -P(A_m intersect R^(-L_m)B_m)|
 <=P(A symmetric_difference A_m)
   +P(B symmetric_difference B_m)                     (2.8)
```

is uniform in `L_m`.  The second intersection in (2.8) has mass tending to
`P(A)`, by (2.7).  Mixing applied to the fixed pair `A,B` makes the first
intersection tend to `P(A)P(B)`.  Hence

```text
P(A)=P(A)P(B),                                        (2.9)
```

and the conclusion follows.  QED.

Thus a nested start carrier of positive limiting mass can be delivered
losslessly only into an asymptotically conull destination.  If reversible
transport preserves the endpoint mass, both carriers are conull.  The
carrier then isolates no schedule; all row-specific data must lie in its
refinements.

### 2.4 Approximate circuits and bounded code words

The function version is useful for reversible circuits.  Let `a_m` be the
start-wire output and `b_m` the end-wire output of the scale-`m` circuit,
viewed in the stationary clock space.  Exact reversible routing gives

```text
a_m=U^(L_m)b_m.                                       (2.10)
```

Vanishing gate or boundary error gives the `L2` version of (2.10).  If
compatibility of the nested programs makes both wire outputs converge in
`L2`, Theorem 2.1 says that their limiting fixed read is constant.  This is
the precise obstruction; it does not say that every pair of moving circuit
states is rare.

For bounded alphabet names, summable modification is a sufficient source
of convergence.  If `a_m in {-1,1}` and

```text
sum_m P{a_(m+1)!=a_m}<infinity,                        (2.11)
```

then

```text
||a_n-a_m||_2^2
 <=4 sum_(j=m)^(n-1)P{a_(j+1)!=a_j}->0.               (2.12)
```

Hence every summably stabilized inherited name falls under Theorem 2.1.
This is exactly the perturbative regime in which one can certify that the
two endpoint observables have become fixed.

## 3. Cutting-and-stacking and rank-one clock ledgers

Consider a Rokhlin tower

```text
B,RB,...,R^(H-1)B.                                    (3.1)
```

The levels are disjoint, so

```text
P(B)<=1/H.                                            (3.2)
```

Any event supported on at most `K` specified levels has mass at most
`K/H`.  Thus a program that is read only at a bounded number of start and
finish levels recreates the vanishing schedule mass of R-610:

```text
K fixed, H_m->infinity  =>  P(endpoint_m)->0.          (3.3)
```

To retain mass `delta>0`, the program must be replicated over at least
`delta H_m` levels.  There are then two standard possibilities.

1. The replicated level names are inherited compatibly.  If their later
   modification errors are summable, their endpoint code functions
   converge in `L2`.  A deterministic or asymptotically deterministic
   bridge across `L_m` invokes Theorem 2.1 and produces a constant limiting
   code.  For set carriers this is Corollary 2.2.
2. The program is substantially rewritten at infinitely many stages.  It
   no longer has a stabilized fixed-reader proof.  If the rewrites are
   organized as successive nested innovations, Section 4 gives the exact
   energy loss.  If they are not, preservation of all previous row defects
   and all-lag mixing must be proved by a new compatibility argument.

This is a tower trilemma, not a universal theorem about every rank-one
name:

```text
thin endpoints  -> vanishing mass;
thick stabilized endpoints -> rigidity;
thick nonstabilized endpoints -> new all-scale compatibility problem. (3.4)
```

The last branch cannot be dismissed by looking only at one-site pair
frequencies.  A genuine mixing proof must control every pair of fixed
cylinders at every sufficiently large lag.  Conversely, moving tower sets
may correlate perfectly in a mixing transformation, so no conclusion is
drawn from moving sets without the `L2` stabilization in Theorem 2.1.

The obstruction in `nested_tower_realization_notes.md` is a concrete
instance of the middle branch: preserving complete LFSR words preserves a
fixed length-two versus one relation at escaping lags.  Theorem 2.1 records
the general Hilbert mechanism behind any convergent endpoint code, without
assuming an LFSR or a finite rank theorem.

## 4. Nested programs: common prefix or orthogonal innovation

Overlapping program carriers can all have positive mass.  Their fresh
information is nevertheless orthogonal when the hierarchy is represented
by a filtration.

Let

```text
calH_0 subset calH_1 subset ...                       (4.1)
```

be sub-sigma-fields of a probability space.  For `F in L2`, write

```text
Delta_m F=E(F|calH_m)-E(F|calH_(m-1)).                (4.2)
```

The martingale differences are mutually orthogonal and

```text
sum_m ||Delta_m F||_2^2<=||F-EF||_2^2.                (4.3)
```

### Theorem 4.1 (hierarchical innovation budget)

Let `F,G in L2`, and for every `m` let `C_m` be an arbitrary contraction
from the `m`th `G`-innovation space to the `m`th `F`-innovation space.  Put

```text
lambda_m=<Delta_m F,C_m Delta_m G>.                   (4.4)
```

Then

```text
sum_m |lambda_m|
 <=||F-EF||_2 ||G-EG||_2.                             (4.5)
```

In particular, `lambda_m->0`.

#### Proof

Contractivity gives

```text
|lambda_m|<=||Delta_m F||_2||Delta_m G||_2.           (4.6)
```

Sum (4.6), apply Cauchy--Schwarz in `m`, and use (4.3) for `F` and `G`.
QED.

The contraction `C_m` may be a conditional-expectation channel, a Markov
operator, a unitary reversible circuit, or the compression of
`U^(L_m)` between the two innovation spaces.  Thus Theorem 4.1 already
allows arbitrary nonlinear work inside the full level-`m` program block;
only the two final fixed readers are linearized in `L2`.

### Definition 4.2 (level-local nested compiler)

A nested compiler is level-local if, after conditioning out the common
prefix `calH_(m-1)`, the scale-`m` signed response of its two fixed readers
is exactly (4.4), or has modulus bounded by its right side in (4.6).

Every level-local nested compiler has the `l1` budget (4.5).  This covers
the usual proposal in which earlier program bits are reused, the next bit
chooses the new row, and a reversible subroutine conditionally routes the
payload.  The schedule events need not be disjoint.  What cannot happen is
that one bounded pair of readers has a fixed nonzero sensitivity to every
orthogonal refinement.

There are two ways to leave Definition 4.2.

* A common-prefix component can contribute at every scale.  If that
  component is transported losslessly and stabilizes, Theorem 2.1 makes it
  constant.  If it is a fixed invariant program address, it is a nonmixing
  factor.
* Cross-level circuitry can combine infinitely many refinements in a way
  that is not localized at level `m`.  Theorem 4.1 does not classify this
  case.  It is exactly the nonlocal common-core loophole, and its fixed
  bounded decoding and mixing still have to be proved.

This distinction prevents a false universal claim.  An arbitrary bounded
sequence of moving sets is neither necessarily precompact nor a martingale
difference sequence.  The conclusion applies to the nested-program
architectures for which compatibility or innovation localization is the
stated mechanism.

## 5. Scalar common-root clocks cannot create internal row shape

Let `(Omega,P,R)` be a mixing clock, let `a:Omega->Z`, and define the scalar
skew product

```text
S(omega,x)=(R omega,T^(a(omega))x),
A_L(omega)=sum_(j=0)^(L-1)a(R^j omega),     L>0.       (5.1)
```

Negative `L` uses the usual signed cocycle.  This extension preserves
`P times mu`.  A fixed destination cluster based on one common root has the
form

```text
G(omega,x)=product_(i=1)^(r-1)
             f_i(T^(u_i(omega))x),                    (5.2)
```

for fixed integer-valued endpoint offsets `u_i`.  Then

```text
G o S^L(omega,x)
 =product_(i=1)^(r-1)
   f_i(T^(A_L(omega)+u_i(R^L omega))x).                (5.3)
```

The path cocycle `A_L` supplies only one common translation.  Every
internal destination gap is

```text
u_i(R^L omega)-u_j(R^L omega),                        (5.4)
```

whose law is stationary and therefore tight on the countable group
`Z`.  If the target differences

```text
n_i(m)-n_j(m)                                         (5.5)
```

escape every finite set, then the probability that (5.4) lies in any fixed
finite window about (5.5) tends to zero.  No integrability is required:
every probability measure on a countable set is tight.

Allowing fixed starting offsets only adds another stationary endpoint
decoration and does not change the conclusion.  Resets can make an
absolute schedule counter positive recurrent, but then its stationary law
is tight.  A counter satisfying `J o R=J+1` without resets has no invariant
probability law on `Z`; compactifying it produces a periodic or odometer
factor and destroys mixing.

Thus one scalar common-root cocycle retains the desired common `x` but
cannot create an arbitrary `(r-1)`-dimensional row shape.

## 6. Vector cocycles: persistent cells lie on one affine ray

One may instead take a fixed vector cocycle

```text
D:Omega->Z^q,
A_L=sum_(j=0)^(L-1)D o R^j.                           (6.1)
```

R-296 proves the following theorem for every mixing clock, with no Markov,
moment, or bounded-increment assumption.

### Theorem 6.1 (persistent vector atom rigidity, R-296)

Suppose `|L_m|->infinity`, `d(m) in Z^q`, `K subset Z^q` is finite, and

```text
P{A_(L_m)-d(m) in K}>=delta>0.                         (6.2)
```

Then there are `c in Z^q` and measurable `b:Omega->Z^q` such that

```text
D=c+b o R-b,
A_L=Lc+b o R^L-b.                                     (6.3)
```

Moreover `d(m)-L_m c` ranges in one fixed finite set and, after a
subsequence,

```text
d(m)=L_m c+k.                                         (6.4)
```

The conclusion remains valid with finitely many simultaneous cells, fixed
stationary endpoint decorations, or a fixed `c_0(Z^q)` displacement
detector.  Hence cancellation inside one fixed detector cannot hide a
persistent nonaffine atom.

For the target row take `q=r-1` and

```text
d(m)=(n_1(m),...,n_(r-1)(m)).                         (6.5)
```

An arbitrary signed separated row is generally not contained in an affine
line (6.4).  If it is, pairwise separation forces the coordinates of `c`
to be nonzero and pairwise distinct.

There is an exact inheritance audit.  On independent scenery roots define

```text
S_D(omega,x_1,...,x_q)
 =(R omega,T^(D_1(omega))x_1,...,T^(D_q(omega))x_q).  (6.6)
```

Under (6.3), the coordinate change

```text
x_i -> T^(-b_i(omega))x_i                             (6.7)
```

conjugates (6.6) to

```text
R times T^(c_1) times ... times T^(c_q).              (6.8)
```

If `R` and `T` are mixing and all `c_i` are nonzero, (6.8) is mixing using
only twofold mixing.  This is the safe branch, but its scenery coordinates
are independent.  Its endpoint integral factors across the `x_i`; it does
not reproduce the common-root correlation (1.2).

Putting all vector coordinates on one `x` is not a probability-preserving
action of `Z^q` generated by the one transformation `T`: one state can be
moved to only one orbit point per iterate.  Storing a graph
`(T^(k_1)x,...,T^(k_q)x)` requires a stationary law on the relative address
vector.  A local positive-recurrent address is tight, while a persistent
additive address returns to (6.3)--(6.4).  Thus scalar and independent
vector models fail in opposite directions:

```text
scalar root:     common anchor survives, row shape is one translation;
vector roots:    row shape survives only on an affine ray, anchor splits. (6.9)
```

## 7. Countable positive-recurrent Markov-additive clocks

The vector theorem becomes especially concrete for the proposed
infinite-state Markov bridge.

Let `(Z_n)_(n in Z)` be the bilateral stationary chain of a countable
irreducible aperiodic positive-recurrent transition matrix `P`, with
stationary law `pi`.  Its path shift `R` is mixing.  Let

```text
ell(i,j) in Z^q,       whenever P(i,j)>0,              (7.1)
A_n=sum_(t=0)^(n-1)ell(Z_t,Z_(t+1)).                  (7.2)
```

For `n<0`, use
`A_n=-sum_(t=n)^(-1)ell(Z_t,Z_(t+1))`, so that `A_n` is the signed
additive cocycle.

No bound or moment is imposed on `ell`.

### Theorem 7.1 (state-potential classification)

Suppose there are `n_m` with `|n_m|->infinity`, targets `d(m)`, one finite
`K subset Z^q`, and `delta>0` such that

```text
P{A_(n_m)-d(m) in K}>=delta.                           (7.3)
```

Then there are `c in Z^q` and a state function

```text
h:state_space->Z^q                                    (7.4)
```

such that every positive transition satisfies

```text
ell(i,j)=c+h(j)-h(i).                                 (7.5)
```

The corrections `d(m)-n_m c` range in a fixed finite set and become one
constant after a subsequence.  Conversely, (7.5) produces a persistent
atom at `n c`.

#### Proof

Pass to a subsequence of one sign.  For a negative subsequence apply the
same argument to the stationary time-reversed chain and then reverse the
resulting edge identity.  It is therefore enough to treat `n_m->infinity`.

The path shift is mixing, so Theorem 6.1 applied to
`D(omega)=ell(Z_0,Z_1)` gives

```text
ell(Z_0,Z_1)=c+b o R-b                                (7.6)
```

for a measurable integer-vector function `b` on the whole path space.
It remains to show that the transfer can be chosen state-local.

Fix a state `o`.  Positive recurrence gives

```text
E_o tau_o=1/pi(o)<infinity,                            (7.7)
```

where `tau_o` is the first positive return time.  Under the conditional
law `Z_0=o`, successive first-return excursion words are iid.  Let

```text
Y=sum_(t=0)^(tau_o-1)(ell(Z_t,Z_(t+1))-c).             (7.8)
```

Summing (7.6) over the excursion gives

```text
Y=b o R_o-b,                                          (7.9)
```

where `R_o` is the induced return shift.  For `k` excursions,

```text
Y_1+...+Y_k=b o R_o^k-b.                              (7.10)
```

The right side is uniformly tight in `k`.  Indeed, choose a finite
`Q subset Z^q` carrying more than `3/4` of the conditional law of `b` on
`{Z_0=o}`.  Invariance of the induced probability gives

```text
P_o{b in Q, b o R_o^k in Q}>1/2,                     (7.11)
```

so the right side of (7.10) belongs to the fixed finite set `Q-Q` with
probability greater than `1/2` for every `k`.

The variables `Y_j` are iid.  A nondegenerate iid lattice sum has
concentration function tending to zero on every translate of a fixed
finite set.  A deterministic nonzero iid sum escapes linearly.  Therefore
uniform tightness in (7.11) is possible only when

```text
Y=0 almost surely.                                    (7.12)
```

Every positive-probability first-return word at `o` consequently has zero
centered label sum.  Every finite positive loop from `o` to `o` decomposes
into first-return loops, so it also has zero centered sum.

For a state `i`, choose any positive path from `o` to `i` and define

```text
h(i)=sum_(edge e on the path)(ell(e)-c).               (7.13)
```

This is independent of the chosen path: close two candidate paths by one
positive path from `i` back to `o` and use the zero loop sums.  Appending a
positive edge `(i,j)` to a path in (7.13) gives

```text
h(j)-h(i)=ell(i,j)-c,                                 (7.14)
```

which is (7.5).  The finite target correction is part of Theorem 6.1.

Conversely, (7.5) telescopes to

```text
A_n=nc+h(Z_n)-h(Z_0).                                 (7.15)
```

On `{Z_0=o,Z_n=o}` this equals `nc`, while

```text
P{Z_0=o,Z_n=o}=pi(o)P^n(o,o)->pi(o)^2>0.              (7.16)
```

This proves persistence.  QED.

### 7.2 Why positive recurrence does not create a hidden hierarchy

Theorem 7.1 permits an infinite state space, arbitrarily slow convergence,
metastable regions, and unbounded vector labels.  A long program may wander
far from `o`; inducing on `o` still packages the whole path segment into one
iid excursion word.  If its additive reward keeps a positive atom at
deterministic times, the only possibility is the state gradient (7.5).

Positive recurrence also makes the distribution of every state emission
tight.  Distinct program values that escape a countable state tail have
stationary mass tending to zero.  Reusing a positive-mass union of coarse
states does not identify the infinitely many rows inside that union; the
new distinctions return to Section 4.

The result is deliberately restricted to additive edge bridges.  A
nonlocal path functional which is not an additive cocycle is not converted
to (7.2) by positive recurrence alone.

## 8. Stress tests and sharpness

### 8.1 Moving carriers are not forbidden

Let `R` be a Bernoulli shift, choose arbitrary half-mass events `A_m`, and
put

```text
B_m=R^(L_m)A_m.                                       (8.1)
```

Then `R^(L_m)A_m=B_m` exactly for every `m`, although `R` is mixing.  The
sets need not converge, and the indicators need not be read by any fixed
observable with nonvanishing sensitivity.  This stress is why Theorem 2.1
uses `L2` convergence and why no uniform moving-set mixing claim is made.

### 8.2 A conull carrier is harmless

Taking `A_m=B_m=Omega` passes Corollaries 2.2--2.3.  It carries no schedule
label.  If the label is placed in a nested refinement, Theorem 4.1 audits
the new information.  Thus the conclusion `destination conull` is not by
itself a contradiction; it is a precise loss of isolation.

### 8.3 Affine Markov bridges attain the theorem

Choose any state function `h` and vector `c`, and label edges by (7.5).
Then (7.15) holds exactly.  Returns to one state give the atom `A_n=nc`
with limiting mass `pi(o)^2`.  The affine branch is therefore sharp; the
conclusion cannot be strengthened to constant edge labels.

### 8.4 Positive recurrence supplies no rate

For a countdown excursion clock with length law

```text
q_l asymptotic C/(l^2 (log l)^2),                     (8.2)
```

the mean length is finite, but the stationary same-excursion bridge tail is

```text
B(k)=E[(tau-k)_+]/E tau,                              (8.3)
```

which decreases only on logarithmic scale.  It still tends to zero.  Thus
none of the no-go results silently assumes exponential mixing or a local
central limit estimate.

### 8.5 Nonmixing coherent phases show mixing is essential

An odometer or a compatible family of periodic phases can retain exact
positive-mass program alignments at prescribed hierarchical times.  It has
a nontrivial compact factor and is not mixing.  R-296 also gives odometer
cocycles with arbitrary persistent target atoms.  These examples show that
stationarity and ergodicity cannot replace mixing in Theorems 2.1 or 6.1.

### 8.6 The innovation estimate is sharp

For finitely many mutually orthogonal martingale levels, choose `F` and
`G` so that their difference norms are proportional and let each `C_m`
align the two differences with the same sign.  Equality holds in the two
Cauchy--Schwarz steps of Theorem 4.1.  The `l1` budget is therefore the
right Hilbert ledger, not an artifact of a crude union bound.

## 9. Consequences for an arbitrary separated row

Suppose (1.3) holds and a proposed compiler claims a fixed coefficient
`lambda!=0` in (1.4).

* If scale `m` is selected by a bounded number of tower endpoints, its
  coefficient is bounded by their mass and tends to zero.
* If positive-mass endpoint codes stabilize and are routed across `L_m`,
  Theorem 2.1 makes their fixed limiting read constant.
* If row `m` is placed in the next nested program refinement, its response
  belongs to the `l1` sequence of Theorem 4.1 and tends to zero.
* If a fixed vector cocycle selects the row with positive finite-window
  mass, Theorem 6.1 forces the affine table (6.4).
* If the vector cocycle is Markov-additive on any countable
  positive-recurrent clock, Theorem 7.1 further makes every edge label the
  state gradient (7.5).
* If one scalar cocycle moves a common base point, (5.4) leaves all internal
  row gaps in a fixed tight endpoint distribution.
* If separate vector coordinates move independent base points, the
  common-root integral (1.2) is no longer present.

Consequently the audited architectures cannot encode an arbitrary signed
separated row with one nonvanishing bounded coefficient.  They can encode
an affine one-parameter row, or a finite catalogue, or an infinite
catalogue with vanishing coefficients.  None is the universal reduction
asked for in (1.4).

## 10. Exact remaining class

A surviving nonregenerative compiler must evade all of the following
simultaneously.

1. Its useful endpoint codes cannot have a nonconstant `L2`-precompact
   subsequence transported across the compiler lags.
2. Its scale-specific useful part cannot be isolated in successive
   martingale innovations of the fixed readers.
3. Its row sampler cannot be a fixed additive `Z^(r-1)` cocycle with a
   persistent finite-window cell or fixed `c_0` detector.
4. Its common base point cannot be moved only by one scalar cocycle with
   stationary endpoint offsets.
5. Its proof of mixing must control all fixed measurable pairs at all large
   lags and must use only twofold mixing of `T`.
6. The readers must remain one fixed bounded pair; a moving program-cell
   indicator or a tuple-dependent destination function is not allowed.

The most concrete description is a nonadditive, nonlocal common-root
action whose path between two endpoints produces a distribution on
arbitrary row shapes with total signed mass bounded away from zero, while
the same two endpoint functions remain fixed.  Neither cutting-and-stacking
terminology nor reversible computation by itself supplies an invariant
probability law or proves mixing for that action.

This frontier is intentionally narrow.  A universal impossibility theorem
for every such common-root action, combined with the standard bad-row
setup, would itself prove the multiple-mixing conclusion.  R-616 instead
closes the named hierarchical clock classes by exact elementary ledgers and
records the first genuinely unresolved architecture.

## 11. Quantifier and circularity audit

1. **Signed rows and lags.**  Common translation normalizes the original
   row; Theorems 2.1 and 6.1 use `|L_m|->infinity`.  The Markov proof may
   pass to one sign and applies the reverse chain for negative times.
2. **Fixed tests.**  Mixing is applied only to the fixed limits `a,b` or to
   fixed cocycle detectors.  It is never applied directly to `A_m,B_m`.
3. **Positive mass is not enough.**  Section 8.1 explicitly refutes a
   moving-set version of the carrier lemma.
4. **No disjoint schedule ledger.**  Theorems 2.1 and 4.1 allow overlapping
   positive-mass program events.  Orthogonality in (4.3) is information
   orthogonality of nested martingale differences.
5. **No hidden moment or rate.**  The vector theorem has no moment
   hypothesis.  The Markov state-potential proof uses only positive
   recurrence, iid return excursions, and qualitative lattice
   concentration.
6. **No false state-local assumption.**  R-296 first gives a transfer on
   the whole path space.  Equations (7.7)--(7.14) prove separately that an
   edge label has a state potential.
7. **Mixing inheritance is limited.**  Equation (6.8) proves twofold mixing
   for the affine independent-root skew product.  It is not claimed to
   reproduce the common-root correlation.
8. **Reversible does not mean mixing.**  Reversibility only makes endpoint
   transport lossless.  That is precisely what triggers Theorem 2.1 when
   the code stabilizes.
9. **Rank one is not universally classified here.**  Section 3 proves the
   tower mass ledger and the stabilized-code obstruction.  Its final
   nonstabilized branch remains a compatibility problem.
10. **No order drop is claimed.**  The report gives class no-go theorems and
    an affine classification, not a proof that every mixing transformation
    is mixing of all orders.

## 12. Machine-checkable finite ledger

`verify_r616_hierarchical_clock.py` checks the exact finite algebra used
above:

* the uniform symmetric-difference comparison behind (2.8);
* finite shadows of the transported-code variance identity;
* the martingale-difference orthogonality and `l1` bound (4.5) for arbitrary
  finite reversible permutations;
* the tower endpoint mass bound (3.2)--(3.3);
* telescoping of affine Markov edge labels and path independence of the
  state potential; and
* decay of the largest atom for a nondegenerate iid lattice bridge, against
  the persistent return atom of an affine bridge.

The checker does not infer mixing, positive recurrence, or an infinite
limit from finite numerics.  Those steps are proved in the report.
