# R-231 — Multi-erasure common factors, zero-rate codes, and posterior tails

## 0. Verdict

The sparse-observation/common-factor route does not contradict a hypothetical
least-order bad factor.

There are three different notions which must be separated.

1. **Individual global recovery:** one complete two-sided erasure output
   measurably determines the source.
2. **Common intersection:** the same source factor is measurable in each of
   several outputs.
3. **Replica-tail recovery:** the join of countably many outputs, even after
   deleting any finite number of replicas, determines the source.

For a visible erasure output `Y`, individual recovery has the exact
sigma-algebra consequence

`Y = X join M`,                                                        (0.1)

where `X` is the source algebra and `M` is the visible iid mask algebra.
Thus the output is measurably the product of the source and its mask.  Two
conditionally independent recovered outputs have intersection exactly `X`,
and the tail of countably many such outputs is also exactly `X`.  The common
factor is mixing whenever the source is mixing.  It is an invariant factor
algebra, not a pointwise invariant random variable, and need not be compact.

In fact, individual recovery at every positive retention is **equivalent**
to `h(X)=0`.  The universal proof takes two conditionally independent
posterior copies over the output.  Their pair process has zero entropy; the
iid mask is independent of that pair by entropy equality, while a retained
site forces the copies to agree.  Hence the posterior is Dirac.  The same
argument proves recovery from every nondegenerate BSC.  Singular spectrum is
needed only for the special linear spectral decoder, not for global
measurable recovery.  Countable replica-tail recovery is weaker still and
does not even force zero entropy; every source is recovered coordinatewise
from countably many independent positive-retention masks.

Global measurable recovery is not finite-window or linear recovery.
Finite-window decoder radii necessarily diverge as retention goes to zero.
Linear recovery of a centered generator from the first cyclic output space
is equivalent to singularity of that generator's spectral measure, but a
general measurable decoder can be nonlinear and need not lie in that cyclic
space.

For the threshold-minimal response factor of R-202, independent or nested
erasures merely produce Bernoulli product extensions whose exact common
factor is the original bad source.  Decoded off-diagonal correlations remain
unchanged, while raw erased correlations are multiplied by the product of
the retentions.  The new universal theorem shows that this recoverability is
already automatic from the factor's zero entropy; threshold minimality adds
no extra recovery rigidity.  No lower-order coefficient, compact factor,
positive entropy, or invariant-event contradiction follows.

## 1. Canonical visible-erasure setup

Let `(Omega_X,X,mu,S)` be a standard stationary finite-alphabet process with
alphabet `A` and coordinates

`X_n=X_0 o S^n`,  `X=sigma(X_n:n in Z)`.                               (1.1)

For `0<p<=1`, let `M^p=(M_n^p)` be an iid Bernoulli-`p` field independent of
the source.  Its invariant sigma-algebra is

`B_p=sigma(M_n^p:n in Z)`.                                              (1.2)

The visible-erasure output is

`O_n^p = X_n` if `M_n^p=1`, and `O_n^p=*` if `M_n^p=0`,                  (1.3)

and

`Y_p=sigma(O_n^p:n in Z)`.                                              (1.4)

All algebras are completed in the canonical source-mask product space.
Visibility means

`M_n^p=1_(O_n^p!=*)`, so `B_p subseteq Y_p`.                            (1.5)

The phrase **global recovery at level `p`** means

`X subseteq Y_p`.                                                       (1.6)

It refers to the complete two-sided output.  It does not assert recovery
from a bounded window, a linear filter, or a decoder uniform in `p`.

### Lemma 1.1 (recovery makes the output a product factor)

If (1.6) holds, then

`Y_p=X join B_p`.                                                       (1.7)

#### Proof

The output is a deterministic function of `(X,M^p)`, so
`Y_p subseteq X join B_p`.  Conversely (1.5) and (1.6) put both generating
algebras on the right inside `Y_p`.  QED

Thus a globally recoverable visible-erasure system is measurably isomorphic
to the product of the source with a Bernoulli-`p` mask.  The isomorphism is
global and may be violently nonlocal.

## 2. Entropy: all positive levels force exactly zero rate

Write `H_b(p)=-p log p-(1-p)log(1-p)` and let `h(X)` be the source entropy
rate.

### Lemma 2.1 (single-level rate bound)

If `X subseteq Y_p`, then

`h(X)<=p H(X_0)<=p log|A|`.                                             (2.1)

#### Proof

By Lemma 1.1 and independence,

`h(Y_p)=h(X)+H_b(p)`.                                                    (2.2)

The one-symbol output distribution has entropy

`H(O_0^p)=H_b(p)+pH(X_0)`.                                              (2.3)

Since `O_0^p` generates `Y_p`, `h(Y_p)<=H(O_0^p)`.  Subtract `H_b(p)` from
(2.2)--(2.3).  QED

### Corollary 2.2 (necessity of zero rate)

If global recovery holds for a sequence `p_k>0` with `p_k->0`, then

`h(X)=0`.                                                               (2.4)

The converse is the universal posterior-square theorem proved below: every
finite-alphabet zero-entropy process is globally recoverable from every
positive-retention visible erasure.  Thus all-level recovery is exactly a
zero-rate phenomenon, with no mixing or spectral hypothesis.

For `m` conditionally independent recovered outputs with retentions
`p_1,...,p_m`, Lemma 1.1 gives

`h(join_(j=1)^m Y_j)=h(X)+sum_(j=1)^m H_b(p_j)`,                         (2.5)

`sum_(j=1)^m h(Y_j)-h(join_jY_j)=(m-1)h(X)`.                            (2.6)

If `h(X)=0`, an exact nontrivial common factor costs zero total-correlation
rate, no matter how many finite replicas are used.  All positive entropy in
the joint outputs is paid by the independent masks.

## 2A. Universal zero-entropy recovery theorem

The missing ingredient in the weaker singular-spectrum argument is the
following entropy-disjointness fact.

### Lemma 2A.1 (iid Bernoulli noise is independent of every zero-entropy
finite-alphabet joining coordinate)

Let `(B_n)_(n in Z)` be an iid process on a finite alphabet and let
`Z=(Z_n)_(n in Z)` be any stationary finite-alphabet process with `h(Z)=0`.
For every stationary joining of their two prescribed marginal laws,

`sigma(B_n:n in Z)` and `sigma(Z_n:n in Z)` are independent.             (2A.1)

#### Proof

Let `alpha=sigma(B_0)`, let `B^- = join_(n<0)sigma(B_n)`, and let
`mathcal Z=sigma(Z_n:n in Z)`.  Entropy monotonicity and subadditivity give

`h(B)<=h(B,Z)<=h(B)+h(Z)=h(B)`,                                         (2A.2)

so equality holds throughout.  The relative entropy addition formula for
the factor `mathcal Z` gives

`h(B,Z)=h(Z)+H(alpha | B^- join mathcal Z)`.                             (2A.3)

Since `B` is iid, `h(B)=H(alpha)`.  Equations (2A.2)--(2A.3) therefore give

`H(alpha | B^- join mathcal Z)=H(alpha)`.                               (2A.4)

Equality in conditional entropy means that `B_0` is independent of the
entire algebra `B^- join mathcal Z`.  Shifting (2A.4), `B_n` is independent
of `mathcal Z` together with all earlier mask coordinates.  Induction over
any ordered finite set of times gives

`P(B_(n_1)=b_1,...,B_(n_k)=b_k | mathcal Z)
 =product_(i=1)^k P(B_0=b_i)` almost surely.                            (2A.5)

A monotone-class argument proves independence of the two completed full
process algebras.  QED

This is the needed Bernoulli/zero-entropy disjointness statement.  It is
stronger than the assertion that the two systems have no common factor and
uses the iid generator at the equality step (2A.4).

### Theorem 2A.2 (every zero-entropy process is recoverable from every
positive visible erasure)

Let `X` be any stationary finite-alphabet process with `h(X)=0`.  For every
`p>0`, in the canonical visible-erasure coupling,

`X subseteq Y_p`.                                                       (2A.6)

Equivalently, the posterior source law given the complete two-sided erasure
output is almost surely a Dirac mass.

#### Proof

The case `p=1` is immediate, so assume `0<p<1`.  Disintegrate the source over
the output factor.  If `kappa_y` is the regular conditional source law, form
the relatively independent posterior square

`widehat P(dy,dx,dx')=P_Y(dy) kappa_y(dx)kappa_y(dx')`.                  (2A.7)

This is a stationary joining because it is the canonical relatively
independent square over the invariant output factor.  Both `(X,Y)` and
`(X',Y)` marginals equal the original source-output law.

The pair process `(X,X')` has zero entropy.  Indeed, for every block length
`N`,

`H(X_[0,N),X'_[0,N))
 <=H(X_[0,N))+H(X'_[0,N))`,                                             (2A.8)

and division by `N` followed by `N->infinity` gives

`h(X,X')<=2h(X)=0`.                                                      (2A.9)

The mask `M` is measurable from `Y`, so it is the same iid Bernoulli-`p`
process in both legs of (2A.7).  Lemma 2A.1, applied to the stationary
joining of `M` with the finite-alphabet zero-entropy process `(X,X')`, gives

`M independent of (X,X')`.                                             (2A.10)

On `{M_n=1}`, both posterior copies must equal the source symbol visibly
recorded in `Y_n`; hence

`widehat P(M_0=1, X_0!=X'_0)=0`.                                       (2A.11)

Using (2A.10), the left side is

`p widehat P(X_0!=X'_0)`.                                               (2A.12)

Since `p>0`, `X_0=X'_0` almost surely.  Stationarity and a countable
intersection give `X=X'` as full paths almost surely.

By (2A.7), this says

`(kappa_y tensor kappa_y)({(x,x'):x=x'})=1` for `P_Y`-almost every `y`.
                                                                         (2A.13)

A probability measure on a standard Borel space whose independent square
is concentrated on the diagonal is a point mass.  Thus `kappa_y` is Dirac
almost surely.  The standard-Borel Dirac kernel has a measurable atom map,
which is the global decoder.  Passing to completions gives (2A.6).  QED

### Corollary 2A.3 (exact characterization)

For a stationary finite-alphabet source, the following are equivalent:

1. `h(X)=0`;
2. `X` is globally recoverable from every `p>0` visible-erasure output;
3. `X` is globally recoverable along some sequence `p_k->0`.

The implications `1=>2=>3` use Theorem 2A.2, and `3=>1` is Corollary 2.2.

### Theorem 2A.4 (nondegenerate BSC analogue)

Let `X_n in {-1,1}` be stationary with `h(X)=0`.  Let `E_n` be iid noise
signs, independent of `X`, with mean `a!=0`, and observe

`Y_n=X_nE_n`.                                                           (2A.14)

Then the complete BSC output globally recovers `X`.

#### Proof

Take conditionally independent posterior copies `X,X'` over `Y` as in
(2A.7), and set

`D_n=X_nX'_n`, `E_n=Y_nX_n`, `E'_n=Y_nX'_n=D_nE_n`.                    (2A.15)

The pair process and hence its factor `D` have zero entropy.  The marginal
process `E` is the prescribed iid BSC noise.  Lemma 2A.1 makes `E`
independent of `D`.  The `(X',Y)` marginal is the original coupling, so
`E'` has the same one-site mean `a` as `E`.  Taking expectations in
`E'_0=D_0E_0` gives

`a=E(E'_0)=E(D_0)E(E_0)=aE(D_0)`.                                      (2A.16)

Since `a!=0`, `E(D_0)=1`; a sign with mean one is identically one.  Thus
`X_0=X'_0` almost surely, and the Dirac-posterior argument from
(2A.13) finishes the proof.  QED

At `a=0` the output is independent fair noise and recovery fails for every
nontrivial source.  At `|a|=1` recovery is immediate.  No decoder uniform as
`a->0` is obtained.

## 3. Exact intersections of conditionally independent outputs

The following elementary lemma is the core common-factor calculation.

### Lemma 3.1 (conditional-independent intersection)

Let `A_1,A_2,C` be completed sigma-algebras and suppose `A_1` and `A_2` are
conditionally independent over `C`.  Then

`A_1 intersection A_2 subseteq C`.                                     (3.1)

If also `C subseteq A_1 intersection A_2`, equality holds.

#### Proof

For an event `E in A_1 intersection A_2`, put `r=E(1_E|C)`.  Conditional
independence, using the two copies of the same event, gives

`r=E(1_E^2|C)=E(1_E|C)^2=r^2`.                                         (3.2)

Thus `r` is `{0,1}`-valued and

`||1_E-r||_2^2=E(r-r^2)=0`.                                             (3.3)

So `E` is `C`-measurable.  QED

### Corollary 3.2 (two independent erasure outputs)

Let `Y_i,Y_j` use conditionally independent masks over the same source.
Then

`Y_i intersection Y_j subseteq X`.                                     (3.4)

If both outputs globally recover the source, then

`Y_i intersection Y_j=X`.                                              (3.5)

The same conclusion holds for the intersection of any family containing
these two outputs.

This is not a compactness statement.  `X` is an invariant sigma-algebra, but
the shift permutes its events.  If the source is mixing, the common factor
`X` is itself mixing; only individually shift-invariant events are trivial.

### Theorem 3.3 (tail of recovered independent replicas)

Let `(Y_j)_(j>=1)` be conditionally independent visible-erasure outputs over
`X`, and assume `X subseteq Y_j` for every `j`.  Put

`R_N=join_(j>=N)Y_j`.                                                    (3.6)

Then

`intersection_(N>=1)R_N=X`.                                            (3.7)

#### Proof

By Lemma 1.1,

`R_N=X join join_(j>=N)B_j`.                                            (3.8)

The replica-mask tail is trivial by Kolmogorov's zero-one law.  Equivalently,
conditional on `X`, the `Y_j` are independent and their replica tail is
trivial.  Hence every event in the left side of (3.7) is `X`-measurable.
The reverse inclusion follows because every `Y_j` contains `X`.  QED

The exchangeable directing factor and the common intersection are therefore
the original source, not a new invariant or compact object.

## 4. Countably many masks can recover any source

Individual recovery is not needed for replica-tail recovery.

### Theorem 4.1 (coordinatewise countable-replica recovery)

Let `Y_j` be independent visible-erasure outputs over an arbitrary stationary
source, with retentions `p_j`.  Suppose

`sum_(j>=N)p_j=infinity` for every `N`.                                 (4.1)

Then, with `R_N` as in (3.6),

`intersection_N R_N=X`.                                                 (4.2)

#### Proof

For fixed `n,N`, conditional Borel--Cantelli gives infinitely many
`j>=N` with `M_n^(j)=1`.  In particular

`K_(n,N)=min{j>=N:O_n^(j)!=*}`                                          (4.3)

is finite almost surely and is measurable from `R_N`.  Therefore

`X_n=O_n^(K_(n,N))` is `R_N`-measurable.  Intersecting conull sets over the
countable pairs `(n,N)` gives `X subseteq R_N` for every `N`.

Conditional on the source, the output rows are independent.  Their
replica-tail is trivial, so `intersection_N R_N subseteq X`, as in the proof
of Theorem 3.3.  QED

For fixed `p_j=p>0`, (4.1) is automatic.  The theorem applies to a Bernoulli
source of positive entropy and Lebesgue spectrum.  The full time-shift system
is mixing because it is a factor of the product of the mixing source and iid
mask arrays.  Thus simultaneous recovery from countably many masks forces
neither zero entropy, singular spectrum, nor a compact factor.  It is much
weaker than individual global recovery from one arbitrarily sparse output.

The algebras must not be confused:

* `intersection_j Y_j` is a common factor of individual rows and is contained
  in `X` by Lemma 3.1;
* `intersection_N join_(j>=N)Y_j` is a replica-tail factor and equals `X`
  under (4.1), even when no single row recovers any nontrivial source factor.

## 5. Two nested retention levels have no common mask factor

Use one iid uniform field `U=(U_n)` and put

`M_n^p=1_(U_n<=p)`, `B_p=sigma(M_n^p:n in Z)`.                          (5.1)

The output algebras `Y_p` are not literally nested unless the full `U` field
is adjoined.  Nevertheless two distinct threshold-mask processes have
trivial common sigma-algebra.

### Lemma 5.1 (threshold-mask intersection)

If `0<p<r<1`, then

`B_p intersection B_r` is trivial.                                     (5.2)

More generally, for an independent source algebra `X`,

`(X join B_p) intersection (X join B_r)=X`.                             (5.3)

#### Proof

Normalize the centered one-site masks by

`a_n=(M_n^p-p)/sqrt(p(1-p))`,

`b_n=(M_n^r-r)/sqrt(r(1-r))`.                                           (5.4)

Their one-site correlation is

`theta=E(a_nb_n)=sqrt[p(1-r)/(r(1-p))]`, with `0<theta<1`.               (5.5)

For finite `F subset Z`, put `a_F=product_(n in F)a_n` and similarly `b_F`.
The families `(a_F)` and `(b_F)` are the Walsh product bases of
`L^2(B_p)` and `L^2(B_r)`.  Coordinate independence and the binary
one-site calculation give

`E(a_F|B_r)=theta^|F| b_F`.                                             (5.6)

Every `Z in L^2(X join B_p)` has the orthogonal expansion

`Z=sum_(F finite) z_F a_F`, `z_F in L^2(X)`,                            (5.7)

and therefore

`E(Z|X join B_r)=sum_F theta^|F| z_F b_F`.                              (5.8)

If `Z` is also `X join B_r`-measurable, conditional expectation preserves
its norm.  Parseval and (5.8) give

`sum_F ||z_F||_2^2=sum_F theta^(2|F|)||z_F||_2^2`.                      (5.9)

Since `theta<1`, all `z_F` with `F!=emptyset` vanish.  Thus `Z in L^2(X)`.
This proves (5.3); the constant-source case gives (5.2).  QED

### Corollary 5.2 (common factor of nested-level outputs)

If the source is globally recoverable from both `Y_p` and `Y_r`, then

`Y_p intersection Y_r=X`.                                              (5.10)

Consequently the intersection over any countable family containing two
distinct positive levels is exactly `X`.

If instead one defines `F_p=U join Y_p`, then recovery gives

`F_p=X join U` for every `p`,                                           (5.11)

so `intersection_pF_p=X join U`.  Intersecting this with the source algebra
still gives `X`.  Output-only factors and full-mark-adjoined factors must not
be interchanged.

## 6. Relative joining and measurable singularity statements

Let `K_j(x,dy)` be the regular conditional law of output `Y_j` given the
source path `x`.  Conditional independence gives the exact joint law

`Lambda_m(dy_1...dy_m)
 =int product_(j=1)^m K_j(x,dy_j)dmu(x)`.                               (6.1)

### Lemma 6.1 (decoder fibers)

If `d_j(Y_j)=X` almost surely, then for `mu`-almost every `x`,

`K_j(x,{y:d_j(y)=x})=1`.                                                (6.2)

Thus the conditional path laws are supported on the measurable disjoint
decoder fibers.  In particular they are mutually singular whenever the
source values differ, modulo the usual `mu`-conull choice of fibers.

This is measure-theoretic singularity of channel path laws, not singularity
of the Koopman spectrum.  It is also stronger than pairwise singularity
without a measurable partition.  For an iid source, conditional erasure laws
for two independently sampled source paths are pairwise singular because
the paths differ infinitely often, yet the posterior after one erasure path
is not a point mass.  Uncountably many pairwise-null overlaps do not by
themselves supply one measurable decoder.

The exact posterior criterion is:

`X subseteq Y_p`

if and only if the regular conditional source law `mu(.|Y_p)` is almost
surely a Dirac mass.                                                     (6.3)

Equivalently, for almost every realized mask, restriction of the source path
to its retained set is essentially injective for `mu`, with all statements
understood through standard-Borel disintegration.  This is the precise
stationary code property.  Theorem 2A.2 says that every zero-entropy
finite-alphabet stationary law has it at every positive density; Corollary
2.2 says that having it along densities tending to zero forces zero entropy.

## 7. Global recovery versus finite-window recovery

Global measurability always gives nonuniform finite-window approximations.

### Lemma 7.1 (fixed-level cylinder approximation)

Assume `X_0` is finite-valued and `X_0=d_p((O_n^p)_(n in Z))` almost surely.
For every fixed `p>0` and `epsilon>0`, there is an `L=L(p,epsilon)` and a
decoder using only `O_[-L,L]^p` whose error is at most `epsilon`.

#### Proof

The increasing finite-window algebras generate `Y_p`.  Conditional
probabilities of the events `{X_0=a}` converge in `L^1` to their indicators.
Choosing the maximum-posterior letter on each finite window makes the error
tend to zero.  QED

There is no uniform radius as `p->0`.

### Lemma 7.2 (universal radius lower bound)

Suppose `X_0` is a fair sign.  Every decoder using only the `2L+1` output
coordinates in `[-L,L]` has error

`P(error)>=1/2 (1-p)^(2L+1)`.                                          (7.1)

Consequently error at most `epsilon<1/2` requires

`2L+1 >= log(1/(2epsilon))/[-log(1-p)]`,                                (7.2)

which is asymptotic to `p^(-1)log(1/(2epsilon))` as `p->0`.

#### Proof

With probability `(1-p)^(2L+1)` every observed site is erased.  The resulting
all-star word is independent of the fair source sign, so every deterministic
or randomized guess has conditional error at least `1/2`.  QED

The bound uses only the event of seeing no source symbol; a particular
zero-rate code may require a much larger window.  Countably many a.e.
decoders can be put on one conull set, and a countable piecewise decoder can
be defined, but neither operation gives a common radius, norm, or continuity
at `p=0`.

## 8. Linear spectral recovery and its exact boundary

Let `f in L^2_0(X)` and write `f_n=U^n f`.  With one Bernoulli-`p` mask put

`Z_n=M_n^p f_n=p f_n+W_n`,

`W_n=(M_n^p-p)f_n`.                                                      (8.1)

Then

`<W_n,H>=0` for every source `H in L^2(X)`,                              (8.2)

`<W_n,W_l>=0` for `n!=l`, and

`||W_n||_2^2=p(1-p)||f||_2^2`.                                         (8.3)

Let `sigma_f` be the spectral measure of `f`, let `m` be Haar measure on the
circle, and let `H_f,H_Z` be the cyclic spaces generated by `(f_n)` and
`(Z_n)`.

### Theorem 8.1 (linear recovery equals spectral singularity)

If `sigma_f=sigma_s+sigma_a` is its Lebesgue decomposition, then

`H_f intersection H_Z` is exactly the singular spectral subspace of `H_f`.
In particular,

`f in H_Z` if and only if `sigma_f` is singular to `m`.                  (8.4)

#### Proof

The innovation orbit spans a white cyclic space orthogonal to `H_f`, with
spectral measure `p(1-p)||f||_2^2 m`.  In the direct spectral representation
of `H_f direct_sum H_W`, the vector `Z_0` is `(p,1)` and

`H_Z=closure{(p phi,phi):phi a trigonometric polynomial}`                (8.5)

in `L^2(sigma_f) direct_sum L^2(c m)`, where
`c=p(1-p)||f||_2^2`.  A vector `(psi,0)` belongs to this closure exactly when
there is a measurable `phi` with

`psi=p phi` `sigma_f`-a.e. and `phi=0` `m`-a.e.                         (8.6)

Such `psi` is precisely supported on the singular part of `sigma_f`.
Taking `psi=1` proves (8.4).  QED

If `D` supports `sigma_f` and has `m(D)=0`, the decoder is explicit:

`E_V(D)Z_0=p f`,                                                        (8.7)

so `f=p^(-1)E_V(D)Z_0`.  Its norm necessarily blows up like `p^(-1)`.

Theorem 8.1 concerns the **linear cyclic span of the raw scalar output**.
Global recovery only says

`f in L^2(Y_p)`,                                                        (8.8)

which contains nonlinear functions and higher spectral sectors.  No valid
argument promotes (8.8) to `f in H_Z`.  Therefore global measurable recovery
does not by itself prove that the source has singular maximal spectrum.

## 9. Singular rank-one and zero-rate stationary-code stress

Take a mixing zero-entropy rank-one automorphism with singular maximal
spectral type and a fair finite generating sign `X_0`.  Choose a Borel set
`D` supporting the spectral measure of `X_0` with `m(D)=0`.  For every
`p>0`, (8.7) gives

`X_0=p^(-1)E_V(D)(M_0^pX_0)`.                                          (9.1)

The spectral projection is an `L^2` limit of two-sided finite linear filters
of the erasure output.  Shifting (9.1) recovers every generator coordinate,
so

`X subseteq Y_p` for every `p>0`.                                       (9.2)

The source and every output are mixing.  A mixing system has no nontrivial
compact factor, yet (9.2), all the common intersections in Sections 3--5,
and the global zero-rate code property all hold.  Thus all-retention recovery
does not force compactness or nonmixing.

The conditional source law given a random positive-density restriction is a
Dirac mass in this example.  The code is stationary and has entropy rate
zero, but its decoder is global, its inverse norm is `p^(-1)`, and no finite
window is uniform in `p`.  This is a genuine mixing zero-rate stationary
code, not a periodic or compact code.

Theorem 2A.2 shows that singular rank one is only the **linear** stress, not
the boundary of measurable recovery.  For example, take a mixing
zero-entropy automorphism with countable Lebesgue maximal spectrum (the
standard time-one horocycle example) and code it by a finite generator.
Theorem 2A.2 and Theorem 2A.4 recover that generator from every positive
erasure and every nondegenerate BSC.  For a nonzero centered generator
observable with absolutely continuous spectral measure, Theorem 8.1 forbids
recovery in the first raw-output cyclic space.  Its universal decoder is
therefore genuinely nonlinear.  Thus all-level measurable recovery forces
neither singular maximal spectrum nor a singular spectral factor.

## 10. Bilateral determinism is weaker than sparse recovery

For every finite generator of an invertible zero-entropy process,

`H(X_0|sigma(X_n:n<=-1))=0`,

`H(X_0|sigma(X_n:n>=1))=0`.                                             (10.1)

After shifting and finite induction, every remote past half-line and every
remote future half-line generate the whole source.  Thus all-retention
recoverable sources are tested against a property—bilateral determinism—that
already holds for every zero-entropy finite generator.

A Bernoulli positive-density subset contains neither half-line.  Formula
(10.1) by itself gives no decoder from a sparse restriction and no bound on a
decoder's window.  Universal sparse recovery instead follows from the
posterior-square entropy-disjointness argument of Theorem 2A.2; in the
rank-one example it also has the special linear realization (9.1).
Replacing a contiguous half-line by an arbitrary infinite subset without
the posterior-square or another uniqueness theorem is an invalid uniformity
exchange.

## 11. Pairwise-independent XOR posterior stress

Let `H_n` be fair signs and, for every replica `j`, let `A_(j,n)` be iid fair
signs and `E_(j,n)` iid signs with mean `rho!=0`, all independent of `H` and
of each other.  Put

`B_(j,n)=H_n A_(j,n) E_(j,n)`.                                         (11.1)

At one site the law is

`P(H=h,A_j=a,B_j=b)=2^(-3)(1+rho h a b)`.                              (11.2)

Every pair marginal is product, while

`C_(j,n):=A_(j,n)B_(j,n)=H_nE_(j,n)`                                   (11.3)

is a BSC observation of the hidden sign.  Conditional on `H`, the output
rows `Y_j=(A_j,B_j)` are independent.

If `H_n` is iid in time, all three coordinate processes in (11.2) are
pairwise-independent Bernoulli shifts.  For `m` rows the exact posterior is

`E(H_n|C_(1,n),...,C_(m,n))
 =tanh[atanh(rho) sum_(j=1)^m C_(j,n)]`.                                (11.4)

The conditional strong law gives

`m^(-1)sum_(j=1)^m C_(j,n)->rho H_n` almost surely,                     (11.5)

so

`H subseteq intersection_N sigma(Y_j:j>=N)`.                            (11.6)

Conditional tail triviality makes (11.6) an equality.  This is a mixing
positive-entropy, Lebesgue-spectrum example of replica-tail recovery built
from pairwise-independent noisy-parity rows.  Hence countable posterior
recovery does not force zero entropy, singular spectrum, or compactness.

If instead `H` is any mixing zero-entropy fair-sign process, the one-site law
remains (11.2), and Theorem 2A.4 says that each `C_j` globally recovers the
entire source.  For the singular source of Section 9 this also has the linear
realization `C_j=rho H+H(E_j-rho)`, whose Haar-white innovation is removed by
singular projection.  Every row `Y_j` contains `H`, and Lemma 3.1 gives

`Y_i intersection Y_j=H`.                                              (11.7)

Thus pairwise-independent one-site marginals and conditionally independent
row noise are fully compatible with a nontrivial exact common mixing factor.
The information resides in the complete posterior coalition, not in any
single proper face.

## 12. The threshold-minimal off-diagonal response factor

Assume the R-202 hypothetical setup: `X` is one fixed nontrivial mixing
zero-entropy finite-alphabet threshold-minimal bad factor.  Theorem 2A.2 now
shows that every positive-retention visible-erasure output globally recovers
it without using threshold minimality; Theorem 2A.4 does the same for every
nondegenerate BSC.  For independent outputs `Y_j`, Lemma 1.1 gives

`Y_j=X join B_j`,                                                       (12.1)

and Lemma 3.1 gives their exact common factor `X`.

Let `d_j:Y_j->X` be a decoder and let `f_1,...,f_r` be fixed source
observables.  For every choice of replica labels `j_1,...,j_r` and all
integer times,

`int product_(i=1)^r
 f_i(d_(j_i)(T^(n_i)y^(j_i))) dLambda
 =int product_(i=1)^r U^(n_i)f_i dmu`.                                 (12.2)

The equality is pointwise under the relative product coupling: all decoded
copies are the same source path.  Therefore the original separated defect
persists exactly in every decoded replica pattern.

For the raw erased functions

`tilde f_i(O_n^(j))=1_(O_n^(j)!=*) f_i(O_n^(j))`,                       (12.3)

pairwise-separated times use distinct mask coordinates, and

`int product_i tilde f_i(O_(n_i)^(j_i)) dLambda
 =product_i p_(j_i) int product_i U^(n_i)f_i dmu`.                      (12.4)

Thus raw normalized coefficients vanish as retentions go to zero while the
common-factor coefficient (12.2) is unchanged.

If `lambda` is the source off-diagonal cluster joining along the bad rows,
the corresponding cluster joining of any finite collection of output
replicas is

`lambda relative-product (independent Bernoulli mask coordinates)`.     (12.5)

The source projection is still `lambda`.  Product extensions preserve all
lower mixing orders and preserve the failed order through source
observables.  Countably many replicas are handled by finite-cylinder
approximation.  Consequently relative independence of erasure noises does
not make the decoded source copies independent and supplies no order
reduction.

## 13. Exact answers and remaining gap

The sparse-observation/common-factor questions have the following exact
answers.

1. **What is all-level erasure recovery?**  For finite-alphabet stationary
   processes it is exactly zero entropy: necessity is Lemma 2.1 and
   sufficiency is Theorem 2A.2.  The same zero-entropy hypothesis gives every
   nondegenerate BSC recovery by Theorem 2A.4.

2. **Does it force a compact factor or nonmixing?**  No.  The singular
   rank-one example is mixing and has no nontrivial compact factor.

3. **Does it force spectral singularity?**  No.  Linear recovery from the
   first raw-output cyclic space does, by Theorem 8.1, but universal
   measurable recovery follows from entropy disjointness.  A zero-entropy
   mixing system with countable Lebesgue spectrum and a finite generator is
   recovered nonlinearly.  Countable-replica recovery even occurs for a
   positive-entropy Bernoulli source.

4. **Does it force an invariant?**  It forces a common invariant factor
   algebra, exactly the source.  It does not force a nonconstant
   shift-invariant function or event.

5. **Do countably many independent masks strengthen individual recovery?**
   Their common intersection is exactly the source when each output already
   recovers it.  Their replica tail recovers every source under (4.1), even
   when individual rows do not.  Neither statement supplies uniform
   decoders.

6. **Do nested levels leave a common noise selector?**  No for output-only
   factors: two distinct threshold masks have strict maximal correlation and
   trivial common factor, so the output intersection is exactly the source.
   If the full uniform marks are adjoined, the common mark field remains by
   definition.

7. **Does the special off-diagonal response factor contradict these
   statements?**  No.  It is precisely the zero-rate common factor in
   (12.1).  Its decoded response stays fixed by (12.2), while its raw response
   attenuates by (12.4).

The first missing assertion capable of closing this route would have to add
something absent from all hypotheses above: a decoder norm or finite-window
modulus uniform as `p->0`, a proof that the R-202 decoder lies in the first
linear cyclic space, or an off-diagonal identity controlling nonlinear
decoder complexity.  Each is strictly stronger than global recovery at
every fixed positive level.  No such assertion is proved here.

## 14. Quantifier and completion audit

1. All source, output, and mask algebras are embedded in one canonical
   completed product before intersections are taken.
2. Independent-output intersections use conditional independence over the
   source, not unconditional independence.
3. Countable replica tails use only countably many conull decoder or
   Borel--Cantelli events.
4. Nested output algebras are not called nested unless the full uniform mark
   field is adjoined; output-only common factors are handled by Lemma 5.1.
5. Recovery at uncountably many retentions is never converted into one
   uncountable intersection of null-set-dependent decoder versions.  A
   countable sequence tending to zero suffices for every entropy and common-
   factor conclusion used here.
6. Cylinder decoders are selected only after `p` and the target error are
   fixed.  Lemma 7.2 forbids a retention-uniform fixed window.
7. The singular spectral projection is a global `L^2` limit.  It is not
   replaced by a bounded finite filter before its approximation error is
   fixed.
8. Pairwise-independent XOR laws test posterior/common-factor inferences;
   they are not claimed to be separated off-diagonal limits of the source.
9. In the posterior square, stationarity comes from the canonical relative
   product over the invariant output factor.  The block inequality (2A.8)
   proves zero entropy for the pair under that actual joining; it is not
   inferred from an informal claim about posterior copies.
10. The Dirac conclusion is taken first on the uncompleted standard-Borel
    path spaces.  The resulting measurable decoder then gives the inclusion
    of completed sigma-algebras.
11. The singular rank-one, Lebesgue-spectrum zero-entropy, and Bernoulli
    replica-tail examples test different implications.  None is relabeled as
    a counterexample to multiple mixing.

R-231 is completed as an exact common-factor/relative-joining audit.  It
does not prove the unrestricted Rokhlin multiple-mixing conjecture.
