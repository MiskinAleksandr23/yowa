# R-223: zero-entropy erasure recovery, posterior squares, and spectral type

## 0. Verdict

The common nested visible-erasure factor need not have singular maximal
Koopman spectrum.  In fact, the correct theorem is much stronger and goes in
the opposite direction:

> **Universal visible-erasure recovery.**  Every stationary finite-alphabet
> process of entropy zero is measurably recoverable from its two-sided output
> under every positive-retention iid visible-erasure channel.  No recoding,
> mixing, spectral assumption, or minimality is required.

The proof uses a posterior square, not a linear spectral projection.  Given
the erased output, draw two conditionally independent source paths.  Their
pair process has entropy zero.  The visible iid Bernoulli mask is a K process
and is therefore disjoint from that zero-entropy pair.  But at every retained
site the two posterior paths must agree.  Independence from a mask of
positive density forces them to agree at every site, so the posterior is a
Dirac mass.

Consequently, for one nested uniform mark field and any zero-entropy source,

```text
sigma(X) subset F_delta                         (delta>0),
(intersection_(delta>0)F_delta) intersection sigma(X)=sigma(X). (0.1)
```

Choose as the source a finite generator of a time-one horocycle map on a
finite-volume homogeneous space.  This is a standard mixing zero-entropy
system whose maximal type on `L2_0` is countable Lebesgue.  Equation (0.1)
then gives an explicit construction theorem for a common nested erasure
factor with Lebesgue, not singular, maximal spectrum.  Spectral multiplicity
is preserved because the recovered process is isomorphic to the original
system.

Kieffer's 1981 stationary zero-error coding theorem is valid here but is not
the source of the common code.  Its literal quantifiers give, for each fixed
channel `v_delta`, an encoded copy and decoder which may depend on `delta`:

```text
forall delta>0 exists (encoder_delta,decoder_delta).  (0.2)
```

It does not state

```text
exists encoder forall delta>0 exists decoder_delta.  (0.3)
```

The posterior-square theorem independently proves (0.3), with the identity
encoding of any finite generator, and simultaneously for the countable
cofinal levels of one nested mask.

Thus a Host-type theorem cannot close the minimal-bad-factor route unless
singularity of the **maximal** spectral type is supplied by some separate
argument.  A singular coordinate spectrum, a first-chaos calculation, or a
sampling-density heuristic is not that argument.

## 1. Completed visible-erasure setup

Let `(A^Z,B_A,mu,S)` be a stationary process on a finite alphabet `A` and
assume

```text
h_mu(S)=0.                                             (1.1)
```

No ergodicity or mixing is assumed.  Let

```text
(M^Z,B_M,beta_q,R),       M_n in {0,1},
beta_q(M_n=1)=q,          0<q<=1,                     (1.2)
```

be the iid Bernoulli mask, independent of the source.  Work in the completed
product system and use an erasure symbol `*` not in `A`.  Define the
alphabet-valued output

```text
O_n^q=X_n if M_n=1,       O_n^q=* if M_n=0.           (1.3)
```

The erasure is visible:

```text
M_n=1_(O_n^q!=*).                                     (1.4)
```

Put

```text
Y_q=overline(sigma(O_n^q:n in Z)),
X=overline(sigma(X_n:n in Z)).                        (1.5)
```

For the nested formulation, take one iid uniform field `U_n` independent of
the source and set `M_n^delta=1_(U_n<=delta)`.  In the completed extension,

```text
F_delta=overline(sigma(U,O_n^delta:n in Z)).          (1.6)
```

The algebras increase with `delta` and

```text
intersection_(delta>0)F_delta=intersection_(k>=1)F_(1/k). (1.7)
```

Thus all simultaneous decoder and null-set statements require only a
countable intersection.  The full uniform marks in (1.6) are not used in the
recovery theorem; the output symbol already reveals the binary mask.

## 2. The posterior-square recovery theorem

### Lemma 2.0 (iid masks are independent of zero-entropy processes)

Let `B=(B_n)` be an iid finite-alphabet process and `Z=(Z_n)` any stationary
finite-alphabet process of entropy zero.  Every stationary joining of their
prescribed marginal laws is the product joining.

#### Proof

In the joining, let `alpha=sigma(B_0)`,
`B^-=join_(n<0)sigma(B_n)`, and let `Z` also denote the full process
algebra.  Factor monotonicity and entropy subadditivity give

```text
h(B)<=h(B,Z)<=h(B)+h(Z)=h(B).                         (2.0a)
```

Thus equality holds.  The relative entropy addition formula over the factor
`Z`, followed by the finite relative-generator formula, gives

```text
h(B,Z)=h(Z)+H(alpha | B^- join Z).                    (2.0b)
```

Since `B` is iid, `h(B)=H(alpha)`, while `h(Z)=0`.
Equations (2.0a)--(2.0b) imply

```text
H(alpha | B^- join Z)=H(alpha).                       (2.0c)
```

Equality in conditional entropy says that `B_0` is independent of
`B^- join Z`.  Shift (2.0c).  Ordering any finite set
`n_1<...<n_l` and conditioning successively shows

```text
P(B_(n_1)=b_1,...,B_(n_l)=b_l | Z)
 =product_(j<=l)P(B_0=b_j)                            (2.0d)
```

almost surely.  A monotone-class argument extends (2.0d) to the completed
full process algebras.  QED.

This finite-alphabet calculation is the required K--zero-entropy
disjointness theorem in the only form used below.  It avoids any ergodic-
component or maximal-Pinsker convention.

### Theorem 2.1 (every zero-entropy process survives every visible erasure)

Under (1.1)--(1.5),

```text
X subset Y_q.                                         (2.1)
```

Equivalently, there is a measurable shift-commuting decoder

```text
d_q:(A union {*})^Z -> A^Z
```

such that `d_q(O^q)=X` almost surely.

#### Proof

Let `nu_q` be the output law.  Since all spaces are standard Borel,
disintegrate the source path over the output:

```text
kappa_o=Law(X | O^q=o).                               (2.2)
```

The mask path `m(o)` is a Borel function of `o` by (1.4).  Form the
relatively independent posterior square

```text
Lambda(dx' dx'' dm)
 =int kappa_o(dx') kappa_o(dx'') delta_(m(o))(dm) dnu_q(o).
                                                               (2.3)
```

This is the canonical relative product over the output factor, hence it is
stationary even though no pointwise equivariant version of every
`kappa_o` is selected.  Each of `X'` and `X''` has marginal law `mu`; the
mask marginal is `beta_q`.

Let `Z=(X',X'')`.  It is a joining of two copies of the source, so entropy
subadditivity gives

```text
h_Lambda(Z)
 <=h_Lambda(X')+h_Lambda(X'')
 =2h_mu(S)=0.                                         (2.4)
```

The Bernoulli mask is iid and (2.4) says that the posterior pair is a
zero-entropy finite-alphabet process.  Lemma 2.0 therefore makes their
joining in (2.3) product:

```text
Law_Lambda(M,Z)=beta_q tensor Law_Lambda(Z).           (2.5)
```

No ergodicity of the posterior pair or source is needed in Lemma 2.0.

On the other hand, both posterior paths are compatible with the same visible
output.  Consequently

```text
M_n=1  implies X'_n=X''_n       Lambda-a.s.           (2.6)
```

Put `D_n=1_(X'_n!=X''_n)`.  From (2.6),

```text
0=Lambda(M_0=1,D_0=1).
```

Using (2.5), this equals

```text
q Lambda(D_0=1).                                      (2.7)
```

Since `q>0`, `X'_0=X''_0` almost surely.  Stationarity and a countable
intersection give `X'=X''` as full paths almost surely.  Returning to (2.3),

```text
kappa_o tensor kappa_o({(x',x''):x'=x''})=1           (2.8)
```

for `nu_q`-almost every `o`.  A probability measure on a standard Borel
space whose square is concentrated on the diagonal is a point mass.  Thus
`kappa_o` is Dirac almost everywhere.  This is exactly (2.1), and the
Doob--Dynkin factor theorem supplies `d_q`.  QED.

### 2.2 What is essential

The proof uses all of the following, and no more:

1. the source path has entropy zero;
2. the mask is a K process independent before observation;
3. the mask remains a visible coordinate of the output;
4. positive retention gives the local incompatibility (2.6).

It does not use twofold mixing, singular spectrum, finite memory, a mixing
rate, or a linear decoder.  A hidden replacement channel does not provide a
common visible mask coordinate in the posterior square, so this proof cannot
simply be transferred to BSC or hidden noise.

## 3. One nested field, fibers, and repeated thinnings

Apply Theorem 2.1 at the levels `delta=1/k` of one uniform mark field.  For
every `k`,

```text
X subset Y_(1/k) subset F_(1/k).                      (3.1)
```

Countability and (1.7) give

```text
(intersection_(delta>0)F_delta) intersection X=X.     (3.2)
```

This proves the common/rate-compatible quantifier with one fixed source
coding.  The decoder may and generally does depend on `delta`; no decoder
uniformity as `delta->0` is asserted.

There is also a fiber statement.  A decoder at each `1/k` is a Borel
function of the erased path.  Fubini, followed by one countable intersection
over `k` and all coordinates, gives a conull set of uniform mark paths `u`
such that

```text
sigma_mu(X_n:u_n<=1/k)=X       for every k.            (3.3)
```

Hence almost every fixed nested Bernoulli sampling family generates the
whole zero-entropy source at every positive density.

For finitely or countably many independent thinning fields, apply the same
argument separately and intersect the countably many conull decoder domains:

```text
X subset intersection_(j,k)Y_(j,1/k).                 (3.4)
```

Independent repetitions therefore do not reduce the common factor.  They
all carry the same zero-entropy source, despite having independent positive
entropy masks.

## 4. A mixing Lebesgue-spectrum countermodel

Let `H_t` be the horocycle flow on a finite-volume quotient of
`PSL(2,R)` and take a nonzero time map `T=H_1`.  The standard horocycle
theorems give

```text
T is mixing,
h(T)=0,
the maximal Koopman type on L2_0 is countable Lebesgue. (4.1)
```

The system is aperiodic and has finite entropy, so Krieger's generator
theorem gives a finite generating partition `P`.  Let `X_n=P o T^n` be its
canonical finite-alphabet process.  The process is measure-theoretically
isomorphic to `T`; in particular its full Koopman representation, maximal
type, and spectral multiplicity are those in (4.1).

Theorem 2.1 applies to this very generator.  Thus for every `delta>0`,

```text
X subset Y_delta,
C_infinity=(intersection_delta F_delta) intersection X=X. (4.2)
```

The maximal type of `C_infinity` is therefore countable Lebesgue.  This is
the requested standard mixing, zero-entropy, finite-generator countermodel
with sparse recoverability actually proved, rather than inferred from the
horocycle spectrum alone.

More generally, every standard aperiodic zero-entropy system with a finite
generator can be put in (4.2), whatever its maximal type and multiplicity.
Thus nested visible-erasure recovery imposes no spectral-type restriction
beyond the zero-entropy restriction already proved in R-208.

## 5. Linear sampling versus the nonlinear decoder

The R-208 singular-spectrum decoder was linear.  For a centered sign
coordinate `f` and embedded visible erasure `Z_n=M_nf_n`,

```text
sigma_Z=q^2 sigma_f+q(1-q)||f||_2^2 m.                (5.1)
```

When `sigma_f` is singular, a spectral support projection separates the two
terms.  In the horocycle model every nonzero centered coordinate observable
has absolutely continuous spectral measure.  The two terms in (5.1) overlap,
so the singular-support projection is unavailable.  Nevertheless Theorem
2.1 recovers the full process.

There is no contradiction because the posterior decoder is not confined to
the cyclic linear span of `(Z_n)_n`.  For fixed `q`, output measurability gives

```text
E(1_(X_0=a) | O^q_[-N,N]) ->1_(X_0=a) in L2.          (5.2)
```

The approximants in (5.2) are arbitrary nonlinear functions of growing
output blocks.  Expanding them on a finite alphabet produces products and
higher coordinate chaoses.  Their spectral measures involve tensor sectors
and convolution powers, not just `sigma_f`.  A first-chaos support or
multiplicity count therefore cannot constrain the full decoder.

Landau density theorems concern linear, normally stable sampling of a
band-limited Hilbert space and compare sampling density with Lebesgue measure
of a spectral support.  Here the decoder is measurable, nonlinear, global,
and allowed to have no stability modulus.  In addition, its source is a
zero-entropy probability law rather than an entire linear band-limited
space.  Applying a Landau inequality to (5.2) would change all four
hypotheses.

There is likewise no uniformity as `q->0`.  The block length needed in (5.2)
may diverge arbitrarily fast, and the limiting endpoint `q=0` has constant
output.  Countably many exact decoders at positive levels do not produce a
decoder at the endpoint.

## 6. Kieffer's theorem: exact hypotheses and quantifiers

Kieffer's 1981 theorem uses the following objects.

- `A`, `B`, and `C` are finite source, channel-input, and channel-output
  alphabets.
- `[A,mu]` is stationary, ergodic, and aperiodic.
- `[B,v,C]` is a stationary channel: `v_x` is a measurable kernel on
  `C^Z`, equivariant under the bilateral shifts.
- `E_e(B)` denotes stationary, ergodic, aperiodic input laws on `B^Z` with
  the weak topology.
- For an input law `lambda`, `lambda v` is its input--output hookup law and
  `Phi_v(lambda)=lambda v`.

Fix `zeta in E_e(B)`.  The local theorem assumes a neighborhood `N` of
`zeta` such that

```text
Phi_v is weakly continuous at every lambda in N,
lambda v is ergodic for every positive-entropy lambda in N. (6.1)
```

If

```text
h(mu)<I(zeta v),                                      (6.2)
```

then for every finite marginal order `k` and tolerance `epsilon>0` there is
a stationary input law `lambda` which

1. is isomorphic to `[A,mu]`;
2. is `v`-invulnerable, meaning the channel output recovers the entire input
   path by a stationary code almost surely;
3. has its `k`-marginal within `epsilon` of the `k`-marginal of `zeta`.

The global corollary assumes (6.1) throughout `E_e(B)` and concludes
zero-error transmissibility when `h(mu)<C(v)`.

The encoder and decoder are measurable shift-commuting maps on bilateral
sequence spaces.  They are not asserted to be finite-memory sliding-block
codes.  “Zero error” means probability one under the stationary source--
channel hookup, not correct decoding of every input and noise sequence.

For a fixed BEC with retention `q>0`, the channel is finite-alphabet and
memoryless, so `Phi_v` is weakly continuous.  Its independent Bernoulli noise
makes the hookup ergodic for every ergodic input covered by the theorem.
With a uniform iid input `zeta`,

```text
I(zeta v_q)=q log|B|>0.                               (6.3)
```

Thus every stationary ergodic aperiodic zero-entropy source satisfies
Kieffer's hypotheses at each fixed `q>0`.

The exact conclusion is nevertheless only

```text
forall q>0 exists lambda_q,phi_q,psi_q.               (6.4)
```

Neither Theorem 1 nor its corollary interchanges the first two quantifiers.
A countable list of separately coded isomorphic copies is not one process
which survives all channels.  No Baire or limit argument may be appended
without proving that invulnerability survives the limit and that the limit
copy remains isomorphic to the original source.

The posterior-square theorem supplies the missing result independently:

```text
exists one finite generator X
forall q>0 exists decoder d_q with d_q(O^q)=X a.s.     (6.5)
```

Indeed every finite generator works.  Kieffer's recoding theorem is therefore
consistent with, but unnecessary for, visible erasures of a zero-entropy
source.  It remains relevant for stationary channels lacking the visible
local compatibility (2.6).

## 7. Threshold-minimal bad factors and Host's theorem

Let `A_eta` be the R-202 threshold-minimal factor for one fixed cluster,
witness tuple, and positive defect threshold.  It is mixing and has entropy
zero.  Choose any finite generator and expose it through the one nested
visible-erasure field.  Theorem 2.1 immediately gives

```text
A_eta subset Y_delta subset F_delta       for every delta>0,
(intersection_delta F_delta) intersection A_eta=A_eta. (7.1)
```

Thus visible-erasure recovery here is not a special consequence of
threshold minimality.  R-202's full-rank channel theorem is stronger in a
different direction: it also handles non-visible channels such as BSC and
proves exact preservation of the fixed cluster defect.  The posterior-square
argument uses the visible mask and does not replace that theorem.

Host's singular-spectrum multiple-mixing theorem has the form

> If an invertible mixing probability-preserving transformation has maximal
> spectral type on `L2_0` singular with respect to Haar measure on the circle,
> then it is mixing of all finite orders.

If singularity of the maximal type of `A_eta` were independently known,
Host's theorem would contradict its least-order defect.  R-208 plus (7.1)
does not establish that premise.  The horocycle countermodel proves that even
maximal nested erasure recovery is compatible with countable Lebesgue maximal
type.

The word “maximal” is essential.  A singular spectral measure for one
coordinate, one cyclic subspace, or one first-chaos observable need not
dominate products of that observable, and sigma-algebra generation is not
linear spectral generation.  Host's hypothesis concerns the maximal type of
the entire Koopman representation on `L2_0`, including all nonlinear
chaoses.

## 8. Strongest theorem and frontier

Combining R-208 with Theorem 2.1 gives the exact current picture.

> For an arbitrary finite-alphabet stationary source, the source part common
> to all levels of a nested visible-erasure field has entropy zero and lies in
> the source Pinsker factor.  If the whole source has entropy zero, every
> positive level already recovers the whole source.  Consequently the common
> factor can have any maximal spectral type realized by a finite-generator
> zero-entropy system, including countable Lebesgue type in a mixing
> horocycle example.

What is genuinely new beyond R-202/R-208 is:

1. recovery is universal for **all** finite-alphabet zero-entropy sources,
   not only threshold-minimal or singular-spectrum sources;
2. the proof is nonlinear and spectral-free, through a posterior square and
   K--zero-entropy disjointness;
3. one unchanged generator works simultaneously for every positive level of
   a countable nested family;
4. a mixing Lebesgue-spectrum common factor is now an actual sparse-recovery
   countermodel, not merely a spectral example without a decoder;
5. Kieffer's per-channel coding quantifiers are separated from the stronger
   common-encoder conclusion.

### 8.1 Comparison with R-231

R-231 was completed concurrently and contains the same universal
posterior-square erasure theorem, together with stronger multi-output, BSC,
and conditional-intersection ledgers.  That overlap is one theorem, not a
second independent mechanism.  The separate R-223 contribution is the exact
audit of Kieffer's hypotheses and quantifier order, the direct
maximal-spectral-type/Host consequence, and the explicit Landau,
first-chaos, higher-chaos, and multiplicity boundary requested here.  For
multi-erasure intersection formulas or the BSC posterior square, R-231 is the
stronger reference.

No singularity conclusion, linear sampling bound, spectral-multiplicity
restriction, or Host theorem follows from nested visible-erasure recovery.
Such a conclusion would require extra structure which rules out the
nonlinear posterior decoder, not merely a positive sampling density.

All factors and intersections are completed modulo the indicated measure.
Posterior products are taken inside the canonical independent source--mask
extension, and the independent extension direction is always
`source -> (source,mask) -> visible output`.  Countable cofinality is used
before simultaneous a.e. decoder or fiber statements are asserted.

## References used for the imported theorems

- J. C. Kieffer, *Zero-Error Stationary Coding Over Stationary Channels*,
  Z. Wahrscheinlichkeitstheorie verw. Gebiete 56 (1981), 113--126,
  doi:10.1007/BF00531977.  Section 6 above follows the literal hypotheses
  and conclusion of Theorem 1 and its corollary.
- B. Host, *Mixing of All Orders and Pairwise Independent Joinings of
  Systems with Singular Spectrum*, Israel J. Math. 76 (1991), 289--298,
  doi:10.1007/BF02773866.
