# R-023: diagonal standardness and symmetry in the metric ultrapower

This note asks whether the one property deliberately absent from the R-017
model -- that the base algebra is the constant diagonal copy -- can be
recognized by an ultrapower symmetry and then used to annihilate a bad
conditional operator.  The answer for the natural proposed symmetries is
precise.  Constantness has a useful external lifting characterization, but
it is not definable in the ultrapower.  Hyperinteger translations preserve
the marked-power geometry and move the diagonal; index reindexings fix the
diagonal and move the marked powers.  Once the time tag is injective, the
reindexing subgroup which fixes both has trivial action on the whole
ultrapower.

The resulting incompatibility is stronger than the informal statement that
"the diagonal is external": it identifies exactly which covariance
identities survive and gives countermodels to the proposed averaging and
standard-part arguments.

## 1. Setup

Let `A` be the complete probability algebra of a standard probability
space, with

```text
d(A,B)=mu(A triangle B),
```

and let `U` be induced by an invertible measure-preserving `T`.  Fix a
nonprincipal ultrafilter `omega` on `N`, form the metric ultrapower

```text
M=A^omega,
```

and denote the constant embedding by `Delta:A->M`.  For a hyperinteger
`gamma=[g_m]`, write

```text
V_gamma[A_m]=[U^(g_m)A_m].                             (1)
```

Thus `V_1` is the coordinatewise standard automorphism, while `V_gamma` is
an automorphism of `M` even when `gamma` is infinite.  All `V_gamma`
commute.

For a separated three-time sequence normalized to `(0,a_m,b_m)`, put

```text
alpha=[a_m],       beta=[b_m].                         (2)
```

After passing to a subsequence, the tags `(a_m,b_m)` may be assumed
injective: no one fixed tuple can occur infinitely often because
`min(|a_m|,|b_m|,|a_m-b_m|)->infinity`.

## 2. Exact lifting characterization of the constant copy

**Lemma 2.1 (Cauchy-ultrafilter characterization).**  For `x=[x_m] in M`,
the following are equivalent.

1. `x in Delta A`.
2. There is `a in A` such that `lim_omega d(x_m,a)=0`.
3. For every `epsilon>0` there is a finite standard set
   `F_epsilon subset A` for which

   ```text
   {m:d(x_m,F_epsilon)<epsilon} in omega.              (3)
   ```

**Proof.**  The first two statements are the definition of equality with a
constant class.  They imply (3) with `F_epsilon={a}`.  Conversely, (3) says
that the pushforward of `omega` by `m |-> x_m` is a Cauchy ultrafilter on
`A`: from a finite cover on an `omega`-large set, the ultrafilter selects
one member of that cover.  Completeness of `A` gives a limit `a`, which is
exactly statement 2.  QED.

This is an external characterization.  Both "standard finite set" and the
quantification over the original algebra occur outside the ultrapower
language.  It does not transfer to hyperfinite iterations.

There is an especially sharp manifestation.  If `A in A` has
`p=mu(A) in (0,1)` and `kappa=[k_m]` satisfies `|k_m|->_omega infinity`,
then for every fixed `B in A`, twofold mixing gives

```text
d(V_kappa Delta A,Delta B)
 =p+mu(B)-2p mu(B).                                    (4)
```

Consequently, writing `Delta mathcal A` for the diagonal subalgebra,

```text
dist(V_kappa(Delta A),Delta mathcal A)=min(p,1-p)>0,   (5)
```

where `A` inside the first parentheses is the event.  In particular,

```text
V_kappa(Delta mathcal A) intersect Delta mathcal A={0,1}. (6)
```

for every infinite `kappa`.  By contrast, `V_n(Delta A)=Delta A` for every
standard integer `n`.  Thus "`V_n Delta A` is diagonal" holds at every
standard stage and fails at every infinite stage.  Overspill cannot be
applied because membership in the constant copy is external.

## 3. The diagonal is not a definable subalgebra

There are two independent proofs of the relevant nondefinability.

First, (1) itself gives explicit automorphisms.  Every `V_kappa` commutes
with the distinguished standard `V_1`, hence is an automorphism of the
dynamical probability algebra `(M,V_1)`.  For infinite `kappa`, (5) shows
that it moves the constant copy.  Therefore `Delta A` is not parameter-free
definable in this structure.

Second, no choice of a countable parameter set repairs definability.  A
nontrivial mixing standard probability algebra is atomless.  Indeed, an
atom has a finite orbit; along multiples of a return time its self-
correlation equals its mass, whereas mixing requires the square of that
mass.  Thus only an atom of mass one is possible.  The atomless algebra
`Delta A` is separable and noncompact (for example, it contains an infinite
family of half-measure events at mutual distance `1/2`).

**Lemma 3.1 (saturation obstruction).**  In the countably saturated metric
ultrapower `M`, no predicate definable over a countable parameter set has
zero set exactly `Delta A`.

**Proof.**  If such a zero set `D` existed, choose `epsilon>0` for which
`D` has no finite `epsilon`-net.  Recursively for `xi<omega_1`, use
countable saturation to realize

```text
x in D,       d(x,x_eta)>=epsilon  for every eta<xi.  (7)
```

At stage `xi` the parameter set is countable, and every finite part of (7)
is satisfiable because no finite set is an `epsilon`-net.  This constructs
an uncountable `epsilon`-separated subset of `D`, contradicting separability
of `Delta A`.  QED.

The argument works in the language of probability algebras expanded by
`V_1`, and also in countable expansions which are themselves presented as
metric ultraproducts of coordinatewise structures (for example, by named
internal power maps).  Naming a dense set of diagonal parameters makes
automorphisms fix the diagonal by continuity, but it does not turn the
diagonal into a definable internal set on which transfer or overspill is
available.

## 4. The exact standard-part map and its failure to multiply

Let `H=L^2(A)`.  The orthogonal projection from the Hilbert ultrapower
`H^omega` onto `Delta H` has a concrete formula.  For every bounded
`xi=[xi_m]`, there is a unique weak ultralimit `st_omega(xi) in H` satisfying

```text
<st_omega(xi),h>=lim_omega <xi_m,h>   for every h in H, (8)
```

and

```text
E_(Delta H) xi=Delta(st_omega(xi)).                   (9)
```

Existence follows from weak compactness of bounded balls in the Hilbert
space; (9) is the defining identity of orthogonal projection.

For infinite `alpha` and centered fixed `f`, mixing gives

```text
st_omega(V_alpha f)=0.                                (10)
```

The needed conclusion would require a multiplicative strengthening of
(10), and that strengthening is false even for pairwise independent
factors.  Here is an exact model in one fixed standard probability space.
Let

```text
H_0, A_1,A_2,...
```

be independent fair signs, and let `N_1,N_2,...` be independent signs,
independent of the preceding variables, with `E N_m=rho`, where
`0<|rho|<1`.  Set

```text
x_m=A_m,             y_m=A_m H_0 N_m.                 (11)
```

For each `m`, `x_m` and `y_m` are independent fair signs.  Nevertheless

```text
x_m -> 0 weakly,
y_m -> 0 weakly,
x_m y_m=H_0 N_m -> rho H_0 weakly.                    (12)
```

The weak convergences follow first against cylinder functions and then by
density.  Thus `st_omega(x)=st_omega(y)=0` while

```text
st_omega(xy)=rho H_0!=0.                              (13)
```

Moreover, simultaneous permutations of the pairs `(A_m,N_m)` preserve the
entire model and fix `H_0`; conditionally on `H_0`,

```text
E(x_m y_m | H_0)=rho H_0.                             (14)
```

Hence even full exchangeability of the stage index does not annihilate a
common standard component.  This model does not have the two sequences as
two fixed power-orbits of one transformation; its role is exact: it refutes
the proposed inference from lifting compactness, pair independence, weak
nullity, and index symmetry alone.

For the actual off-diagonal configuration and fixed bounded `f,g`, (9) says
precisely

```text
Q_(alpha,beta)(f tensor g)
 =st_omega([U^(a_m)f U^(b_m)g]).                      (15)
```

Thus diagonal standardness identifies `Q` as a weak standard part, but
(12)--(13) show why this identification is not a vanishing theorem.

## 5. Reindexing automorphisms

Let

```text
Aut(omega)={pi in Sym(N):pi^(-1)E in omega iff E in omega}.
```

For `pi in Aut(omega)`, define

```text
sigma_pi[x_m]=[x_(pi(m))].                             (16)
```

It fixes `Delta A` pointwise, commutes with `V_1`, and satisfies

```text
sigma_pi V_gamma=V_(sigma_pi gamma) sigma_pi.          (17)
```

Because it fixes the diagonal pointwise, its Koopman action commutes with
the external conditional expectation in the strong form

```text
E_Delta sigma_pi=sigma_pi E_Delta=E_Delta.             (18)
```

Consequently the conditional operators obey the exact covariance

```text
Q_(sigma_pi alpha,sigma_pi beta)=Q_(alpha,beta).       (19)
```

Here the arguments `f,g` are kept fixed.  Equation (19) is only invariance
of an ultralimit under an ultrafilter-preserving reordering; it does not say
that the corresponding internal products are independent copies.

Every finite-support permutation belongs to `Aut(omega)`, but it induces
the identity on `M`, since it fixes a cofinite set.  Thus the subgroup of
reindexings available for every nonprincipal ultrafilter is already
vacuous.  Possible additional automorphisms of a particular ultrafilter do
not help with the marked configuration, by the next lemma.

The stabilizer needed for an averaging proof is actually trivial.

**Lemma 5.1 (injective-tag rigidity).**  Suppose `(a_m,b_m)` is injective
on some `W in omega`.  If `pi in Aut(omega)` and

```text
sigma_pi alpha=alpha,       sigma_pi beta=beta,        (20)
```

then `{m:pi(m)=m} in omega`, and hence `sigma_pi` is the identity on all of
`M`.

**Proof.**  The two equalities in (20) say that
`(a_(pi(m)),b_(pi(m)))=(a_m,b_m)` on an `omega`-large set.  Intersect it
with `W` and `pi^(-1)W`, both of which are `omega`-large.  Injectivity on
`W` then gives `pi(m)=m`.  Any reindexing which is the identity on an
`omega`-large set fixes every ultrapower class.  QED.

Even covariance by a nonzero fixed translation of the tag cannot occur.

**Lemma 5.2 (no translated tag).**  There is no `pi in Aut(omega)` and
nonzero `(c,d) in Z^2` such that

```text
sigma_pi alpha=alpha+c,       sigma_pi beta=beta+d.    (21)
```

**Proof.**  Use a coordinate, say `a_m`, whose increment `c` is nonzero.
Choose a modulus `q` with `c!=0 mod q`.  The ultrafilter contains exactly
one residue class `{m:a_m=r mod q}`.  On the large set where (21) holds,
`pi` sends that class into the distinct class `r+c`.  Since `pi` preserves
`omega`, both classes would belong to `omega`, a contradiction.  If `c=0`,
use `b_m` and `d`.  QED.

Thus (19) cannot be combined with a nontrivial standard translation to make
`Q` both invariant and, by mixing, scalar.  Reorderings which move the tag
give other representatives of the same limiting operator, while those
which retain the tag have no nontrivial action.

An arbitrary permutation which does not preserve `omega` instead gives an
isomorphism between ultrapowers formed with two different ultrafilters.
After diagonal extraction of an ordinary joining limit, this again records
the same finite-dimensional limit, but supplies no simultaneous family of
random variables in one probability algebra and hence no averaging or
orthogonality identity.

## 6. Hypertranslations and reindexings cannot preserve both structures

The natural symmetry group generated by internal translations and
reindexings consists of

```text
Theta=V_kappa sigma_pi.                               (22)
```

Since `sigma_pi` fixes the diagonal, (4)--(6) give:

**Lemma 6.1 (natural-symmetry incompatibility).**  For a nontrivial mixing
system:

1. `Theta(Delta A)=Delta A` if and only if `kappa` is a standard integer.
2. `Theta` fixes `Delta A` pointwise only if `kappa=0`.
3. If the time tag is injective and `Theta` also fixes the marked internal
   powers `V_alpha,V_beta` under conjugacy, then `sigma_pi` is the identity.
   Hence a natural symmetry fixing the base pointwise and both marked
   powers is the identity on `M`.

**Proof.**  A bounded hyperinteger is equal to one standard integer on an
`omega`-large set.  An unbounded one is infinite, and (6) prevents it from
preserving the diagonal.  A standard `V_n` acts on the diagonal as `T^n`;
aperiodicity of a nontrivial mixing transformation makes pointwise fixing
possible only for `n=0`.  Finally,

```text
Theta V_gamma Theta^(-1)=V_(sigma_pi gamma),           (23)
```

so Lemma 5.1 applies.  QED.

This proves the exact incompatibility:

```text
hypertranslations: preserve alpha,beta geometry, move Delta A;
reindexings:       preserve Delta A, move alpha,beta;
joint stabilizer:  acts trivially.                    (24)
```

There is therefore no nontrivial orbit over which the natural symmetries
both preserve the conditional expectation `E_Delta` and move the internal
product in (15).

For completeness, allowing arbitrary ambient automorphisms does not create
a formal averaging argument.  If an automorphism `Phi` preserves `Delta A`
and commutes with `V_alpha,V_beta`, then, writing
`phi=Phi|_(Delta A)`,

```text
Q_(alpha,beta)(phi f tensor phi g)
   =phi Q_(alpha,beta)(f tensor g).                    (25)
```

If `Phi` fixes the diagonal pointwise, it fixes every
`V_alpha f V_beta g` and its conditional expectation, so its orbit gives no
new copy.  If it acts nontrivially on the diagonal and also commutes with
`V_1`, then `phi` belongs to the centralizer of `T`; (25) is only centralizer
covariance.  Turning that covariance into vanishing would require an
ergodicity or homoclinic property of the centralizer, an additional
hypothesis not supplied by mixing.

## 7. Audit of the candidate diagonal-rigidity mechanisms

The exact outcome for each proposed mechanism is as follows.

```text
finite-lift / total-bounded characterization:
    exact but external; it yields weak standard part (15), not multiplicativity;

definability of the constant copy:
    false, both by hypertranslation and by countable saturation;

overspill from all standard powers:
    false because (5) holds at every infinite hyperinteger;

index-permutation fixed points:
    permutations fixing the time tag act trivially (Lemma 5.1);

permutation averaging after moving the tag:
    covariance (19) gives equal projections, not independent copies;

hyperinteger translations:
    commute with all marked powers but move the conditioning algebra;

ambient automorphisms fixing all marked data:
    fix the generated product, so averaging is vacuous;

centralizer averaging:
    requires an additional centralizer/homoclinic hypothesis.
```

The strongest new quantified information is the symmetry-incompatibility
Lemma 6.1 together with the standard-part formula (15).  These statements
retain all quantifiers and do not replace the diagonal by an arbitrary
invariant copy.  They also show that the tested route cannot annihilate a
nonzero `Q`: doing so would require a new identity involving fixed constant
lifts which is not obtained from definability, reindexing, hypertranslation,
or weak standard-part calculus.
