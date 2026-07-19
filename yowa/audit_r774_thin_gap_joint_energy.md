# Independent hostile audit of R-774 thin-gap JOINT energy

## 0. Verdict

**PASS WITH BINDING TYPING, CONJUGATION, AND BESSEL QUALIFICATIONS.**

The main conclusions of
`r774_thin_gap_joint_energy_attack.md` survive the hostile audit.

The following statements are exact.

```text
one depth-uniform joint square-sum
  sum_g |a_g|^2 <= C
+ j_g < delta N on a matching
 -> |Q_d^thin| <= (sqrt(delta)+o(1))sqrt(C);           PROVED

one joint L2(T^2) Fourier-density channel
 -> the joint square-sum by Jensen and Parseval;       PROVED

fixed relative-pair provenance F_g=F_0 U^g F_1
 -> the displayed relative-square triple correlation
    and its separately countably additive bimeasure;  PROVED

base-edge Bessel alone + bounded conditional reader
 -> a dimension-free quadratic trace estimate;        FALSE

R-742 Haar additive energy without a licensed
bounded spectral embedding
 -> the adaptive thin marked trace estimate;           NO ARROW

all soft proper-face/co-orbit properties in Section 6
 -> the joint square-sum;                               FALSE
                                                     exact stress
```

The complement matching, its singleton signed gaps, the exact `6^d`
ordered additive energy, the Bernoulli conditional-source construction,
the fixed conditional expectation, and the positive critical marked trace
all check out.

Four qualifications are binding.

1. With the report's inner-product convention
   `<x,y>=int conjugate(x)y`, the arm formula uses

   ```text
   A_m=Q^*M_mQ
   ```

   exactly when the inherited mark `m` is real.  This is the actual
   R-773/R-774 application.  For a complex mark the exact operator is
   `Q^*M_(conjugate(m))Q`.  Nothing in the noncompactness argument changes.
2. Qualitative four-point mixing plus the assertion that the minimum
   cross-edge separation tends to infinity does **not**, by itself, give a
   dimension-independent Gram-operator bound for a growing edge family.
   The Bessel paragraph is valid only after a rate-controlled recursive
   selection (or an explicit Schur row-sum estimate) and after the relevant
   full-top payloads have been centered.  If `F_0,F_1` are multi-role
   functions, the required original-base mixing order is the number of
   physical tensor factors after expansion, not automatically four.
3. The proper-face paragraph is a firewall, not a new top-sector mixing
   theorem.  Registered proper-face estimates remove terms which omit a
   physical role after the complete replica-role expansion and the needed
   time separations.  They leave the full-top term; they do not declare the
   relative-square action mixing.
4. Section 6 has one fixed `Q` and one fixed algebraic pair-payload **type**,
   but not one fixed one-`T` endpoint payload.  It selects a fresh track
   `kappa(e)`, shifts it backwards by the decoded starting address, and
   represents the two endpoint slots by separate `epsilon` coordinates.
   Those are exactly the missing graph-provenance properties.  The example
   is an implication stress, not a dynamical counterexample.

Finally, membership in `B(Z^2)` is neither necessary nor sufficient for the
restricted estimate actually wanted in (1.8).  A finite spectral measure
may be singular and have a non-`ell2` Fourier table, while a function may
obey (1.8) on the physical sparse sampling set without admitting any global
Fourier--Stieltjes representation.  The primary ultimately says this
correctly.  R-230 is a firewall against an automatic global lift, not proof
that such a lift is a necessary ingredient of every possible solution.

Subject to these qualifications, the frontier
`G_thin-gap-JOINT-Bessel/release` is accurately stated.  R-774 proves
neither universal multiple mixing nor a counterexample.

---

## 1. Frozen bundle and scope of the audit

The audited primary bundle is frozen at

```text
b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8
  r774_thin_gap_joint_energy_attack.md

46954349b8308ff85708662ddf9fdbd452efb9e7ec72884bbdf750c5c754e8ed
  verify_r774_thin_gap_joint_energy_attack.py

667da74109d57c19cda29398b6f8a868da1f810973e7ff0a1c6d74f0a928c13d
  thin_gap_joint_energy_attack_r774.sha256
```

The primary checker and manifest pass.  The independent checker supplied
with this audit rechecks the frozen hashes, thin normalization, exact
relative-square and arm adjunction identities on a finite conditional
model, the joint Parseval lemma, the complement matching and energy, the
proper-face moments, and the distinction between entrywise small Gram
coefficients and a bounded Gram operator.

A finite checker cannot certify a mixing limit, a Borel bimeasure extension,
or physical graph provenance.  Those points are audited below at the level
of exact hypotheses.

---

## 2. Thin normalization and the sufficient square-sum

Let `E_d` be one oriented matching, partition it by exact signed gap, and
write

```text
D_g={u:(u,v) in E_d, s_v-s_u=g},
j_g=|D_g|,
J=sum_g j_g<=N/2,
P=binom(N,2).                                        (2.1)
```

The matching assumption makes the starting addresses in each `D_g`
distinct.  Distinct gaps need not have disjoint starting sets for the
Parseval argument, although a matching in fact gives that stronger fact.

With the exact co-orbit identity

```text
h_(u,v)=V^(s_u)h_g,
q_g=|h_g|^2,
B_g=j_g^(-1)sum_(u in D_g)V^(s_u),                  (2.2)
```

adjunction gives

```text
a_g=<B_g^*m,q_g>,
j_ga_g=sum_(u in D_g)<m,V^(s_u)q_g>.                (2.3)
```

There is no missing factor of `j_g`.  On `j_g<delta N`,

```text
sum_gj_g^2 <= (max_gj_g)sum_gj_g
             <=delta N J.                           (2.4)
```

Therefore

```text
|P^(-1/2)sum_gj_g Re a_g|
 <=sqrt(delta N J/P)(sum_g|a_g|^2)^(1/2)
 <=(sqrt(delta)+o(1))(sum_g|a_g|^2)^(1/2).          (2.5)
```

The factor in the last inequality is exact because

```text
N J/P <= N(N/2)/(N(N-1)/2)=N/(N-1).                (2.6)
```

Thus one bound for the **whole simultaneous gap family** is sufficient.
Separate bounds `|a_g|<=C` are not enough when the number of singleton gaps
grows like `N`.

The primary does not call (2.5) necessary.  A proof may instead exploit
cancellation in the weighted sum, a smaller restricted sampling norm, or a
release endpoint.  This distinction matters when interpreting the final
gate.

---

## 3. Exact relative-square identity and conjugations

Let

```text
Q:L2(Y)->L2(C),
QU=VQ,
F_g=F_0 U^gF_1,
(Z,rho)=Y times_C Y,
W=U times_C U.                                      (3.1)
```

Use the convention

```text
<x,y>=int conjugate(x)y.                             (3.2)
```

On the two conditional replicas define

```text
A(y^0,y^1)=F_0(y^0)conjugate(F_0(y^1)),
B(y^0,y^1)=F_1(y^0)conjugate(F_1(y^1)),
mtilde=m o pi_C.                                    (3.3)
```

Conditional independence gives, without an approximation,

```text
|QF_g|^2
 =E[F_g(y^0)conjugate(F_g(y^1))|C].                 (3.4)
```

Since

```text
U^sF_g=(U^sF_0)(U^(s+g)F_1),                        (3.5)
```

one obtains

```text
<m,V^s|QF_g|^2>
 =int_Z conjugate(mtilde) W^sA W^(s+g)B drho.       (3.6)
```

Applying `W^(-s)` to the entire integrand yields

```text
Phi(s,g)
 =<W^(-s)mtilde,M_AW^gB>.                           (3.7)
```

For convention (3.2), (3.7) is valid for complex functions as written;
the primary's real-function qualification is harmless.  Different
inner-product or Koopman conventions only conjugate the fixed objects and
reverse fixed signs.

The one-arm formula needs the small qualification announced in the
verdict.  If

```text
z_(s,t)=U^sF_0 U^tF_1,
t-s=g,                                               (3.8)
```

then

```text
<m,|Qz|^2>
 =<Qz,M_(conjugate(m))Qz>
 =<z,Q^*M_(conjugate(m))Qz>.                        (3.9)
```

For the real inherited mark used in R-773, this is exactly the primary's

```text
A_m=Q^*M_mQ.                                        (3.10)
```

This is a convention repair, not a substantive gap.

---

## 4. Bimeasure versus measure

Let `E_W` be the spectral resolution of `W`.  The set function

```text
beta(E,F)=<E_W(E)mtilde,M_AE_W(F)B>                 (4.1)
```

is countably additive in either variable while the other is fixed.  It is
the regular bimeasure associated with the bounded bilinear form

```text
(f,g) -> <f(W)mtilde,M_Ag(W)B>                      (4.2)
```

on `C(T) times C(T)`.  Its mixed moments are the table in (3.7), up to the
fixed Fourier sign convention.

A bounded bilinear form on two `C(K)` spaces need not be integral.  Thus a
regular bimeasure need not have bounded total variation on rectangles and
need not extend to one finite-variation Borel measure on `T^2`.  If it did
extend, its mixed moments would give a Fourier--Stieltjes representation.

Conversely, for this fixed bilinear form, any finite measure representing
all the mixed trigonometric moments would represent (4.2) on products of
continuous functions by uniform density.  Regularity then supplies the
corresponding extension of (4.1).  Hence the primary correctly identifies
the bimeasure-to-measure step as the missing step **for that global
Fourier--Stieltjes route**.

It is not the missing step for every possible proof of (2.5).  Two separate
facts must be kept apart.

```text
finite Borel measure / B(Z^2)
  does not imply an ell2 Fourier table;

restricted physical sampling bound (1.8)
  does not imply membership in B(Z^2).               (4.3)
```

R-230 supplies a fixed Bernoulli triple correlation in
`c_0(Z^2)\B(Z^2)`.  It has the same general one-fixed-multiplier/two-orbit
shape after an invertible integer reparametrization.  It does not have the
extra conditional-square form (3.3), and the primary correctly leaves open
the possibility that this extra origin could prove a more restricted
estimate.  R-230 blocks an automatic spectral theorem, not an
origin-specific theorem.

The Hilbert--Schmidt explanation is also correct.  Left and right
multiplication by `W` give commuting unitary actions on the Hilbert--Schmidt
class.  A Hilbert--Schmidt middle operator can be vectorized there.  A
generic nonzero multiplication operator on a nonatomic `L2` space is not
even compact, so this vectorization cannot be applied to `M_A` merely from
boundedness.

---

## 5. The arm pullback and the non-Schatten firewall

The factor embedding

```text
Q^*:L2(C)->L2(Y)                                    (5.1)
```

is an isometry and `QQ^*=I`.  For real `m`,

```text
A_mQ^*f=Q^*M_mf.                                   (5.2)
```

Thus the restriction of `A_m` to `Q^*L2(C)` is unitarily equivalent to
`M_m`.  If `C` is nonatomic and `m` is nonzero, choose `epsilon>0` so that

```text
E={|m|>=epsilon}
```

has positive measure, partition `E` into infinitely many positive-measure
sets, and normalize their indicators.  The resulting orthonormal sequence
has `M_m` images with norms at least `epsilon` and pairwise disjoint
supports.  Hence `M_m`, and therefore `A_m`, is noncompact and is not in any
finite Schatten class which would imply compactness.

If `Z:ell2(E_d)->L2(Y)` synthesizes the edge vectors, Bessel control says

```text
||Z||^2=||Z^*Z||<=C.                                 (5.3)
```

It does not control

```text
Tr(Z^*A_mZ)=sum_e<z_e,A_mz_e>.                      (5.4)
```

The orthonormal/identity example proves the abstract implication false.
For an actual nonzero real centered multiplication mark, one may strengthen
the same stress by taking normalized disjoint indicators inside a region
where `m>=epsilon` or `m<=-epsilon`; the absolute diagonal trace again grows
linearly.  This does not say that the actual graph vectors occupy that
subspace.  It says boundedness and Bessel alone cannot exclude it.

### 5.1 Exact scope of the Bessel premise

For

```text
z_(s,t)=U^sF_0 U^tF_1,                              (5.5)
```

an off-diagonal Gram entry contains the four time slots

```text
s,t,s',t'.                                          (5.6)
```

Four-point factorization applies only when every required cross difference
between these slots escapes, after internal constant-offset clusters have
been merged.  If `F_0,F_1` are centered full-top one-slot observables, the
factorized limit is zero.  If they have nonzero means, a common rank-one
component remains and the Gram operator grows with the family size unless
that component is subtracted.

There is a second, independent uniformity issue.  For a triangular family
of size `J_d`, an entrywise estimate

```text
max_(e!=f)|<z_e,z_f>|=epsilon_d ->0                 (5.7)
```

only gives the Schur bound

```text
||Gram|| <= max_e||z_e||^2+(J_d-1)epsilon_d.        (5.8)
```

The right side need not stay bounded.  Equicorrelation Gram matrices with
`epsilon_d=J_d^(-1/2)` have every off-diagonal entry tending to zero but
operator norm `1+(J_d-1)J_d^(-1/2)->infinity`.

The standard hierarchy construction can overcome this by choosing the
next finite row only after its size and finite payload catalogue are fixed,
then imposing correlations small enough to make every Schur row sum
bounded.  A recursive almost-orthogonal selection with summable bounds is
another valid route.  The primary's Bessel sentence is accepted only with
one of these rate-controlled readings.  Bare qualitative full separation
does not supply it.

Finally, `Y` in Section 2 is a completed physical arm.  If `F_0,F_1` each
expand into several original-base role tensors, the Gram moment in (5.6)
has more than four original observables.  One must invoke the already known
mixing order for that full finite expansion, or kill proper-face pieces and
retain only a licensed catalogue.  Calling this simply “base fourfold
mixing” is exact only in the one-observable-per-slot case.

None of these qualifications weakens the non-Schatten firewall: R-774 may
grant the strongest Bessel premise, and the quadratic trace still does not
follow.

---

## 6. Proper faces do not remove the full top

Expand `A` and `B` in (3.3) in the finite Hoeffding decomposition over all
physical replica-role coordinates.  A summand which omits a physical role
is eligible for the registered proper-face/lower-order estimate only after
the associated time configuration has the required separations.  Centering
removes the constant summand.

The remaining projection onto the top tensor over the entire active
replica-role set is not a proper face.  It is the protected marked entrance
whose response is being measured.  Calling it a proper face would simply
discard the unknown term.

The safe interpretation does not require that each individual time factor
`A` and `B` separately contain every role.  What matters is the complete
replica-role Hoeffding support of each correlation summand.  Nor does the
decomposition prove that the full-top diagonal action `W` is mixing.  It
only localizes the obstruction after all legitimately lower faces are
removed.

This validates the primary's firewall and prevents an overreading of it as
a relative-square mixing theorem.

---

## 7. Joint `L2` channel lemma

Suppose

```text
Phi(n,g)=Rhat(n,g),
R in L2(T^2).                                        (7.1)
```

For fixed `g`, Jensen gives

```text
|j_g^(-1)sum_(u in D_g)Rhat(s_u,g)|^2
 <=j_g^(-1)sum_(u in D_g)|Rhat(s_u,g)|^2.           (7.2)
```

The lattice points `(s_u,g)` on the right are distinct: the word times are
distinct inside one starting set, and different gaps have different second
coordinates.  Since `j_g^(-1)<=1`, summing and enlarging to all of `Z^2`
gives

```text
sum_g|a_g|^2
 <=sum_((n,k) in Z^2)|Rhat(n,k)|^2
 =||R||_2^2                                         (7.3)
```

for normalized Haar measure.  There is no lost factor of `j_g`, and no
matching disjointness beyond distinct sample points is used.

For a fixed finite sum `Phi=sum_i Rhat_i`, simply use

```text
R=sum_iR_i,
||R||_2<=sum_i||R_i||_2.                            (7.4)

```

This verifies the primary's Minkowski statement.

### 7.1 The `L1`-not-`L2` example

Use periodic distance coordinates near zero and normalize

```text
r(x,y)=c |x|^(-3/4)|y|^(-1/4).                     (7.5)

```

Both exponents are less than one, so `r in L1(T^2)`.  Squaring makes the
`x` exponent `3/2`, so `r notin L2`; the `y` square exponent `1/2` is still
integrable and causes no ambiguity.

The multiplication representation

```text
pi(n,k)f(z,w)=z^n w^k f(z,w)
```

on `L2(r dm_2)` has

```text
<1,pi(n,k)1>=rhat(n,k).                             (7.6)

```

Every matrix coefficient on the cyclic span has an `L1(dm_2)` density, so
Riemann--Lebesgue makes the representation mixing.  If `rhat` were in
`ell2`, Plancherel would give an `L2` function with the same Fourier
coefficients; uniqueness in `L1` would force that function to be `r`, a
contradiction.  Thus the example and both integrability exponents are
correct.

It is a mixing unitary representation, not asserted to be the Koopman
representation of a p.m.p. `Z^2` action.  That is all the analytic firewall
requires.

---

## 8. R-742 normalization and why it does not transfer

R-742 uses

```text
A_d=N^(-1)sum_u U^(s_u),
F_d=sqrt(N)A_d^*f,
A_dF_d=N^(-3/2)sum_gM_d(g)U^(-g)f.                 (8.1)
```

For Haar spectral density,

```text
||A_dF_d||_2^2=N^(-3)sum_gM_d(g)^2.                (8.2)

```

For a positive spectral measure `sigma`, the uniform comparison

```text
int|P|^2 dsigma <=L int|P|^2 dm_Haar               (8.3)

```

for every trigonometric polynomial is equivalent to
`sigma<=L m_Haar`.  Atomlessness, Rajchman decay, or an unbounded `L1`
density does not imply (8.3).

The thin trace differs twice over:

```text
R-742: one coherent matched polynomial in one fixed channel;
R-774: one nonlinear square q_g which may move with every gap;

R-742 normalization: N^(-3)sum_gM_d(g)^2;
protected trace:      P^(-1/2)sum_gj_ga_g, P^(1/2) asymp N.
                                                               (8.4)
```

For singleton matching gaps, their contribution to (8.2) is `O(N/N^3)`,
while `N/2` positive marked diagonals divided by `sqrt(P)` converge to a
nonzero constant.  The primary's normalization and its bounded-density
firewall agree exactly with the independently accepted R-742 statement.

---

## 9. Complement matching and additive energy

For

```text
W_d={0,1}^d,
s_w=sum_(ell<d)w_ell3^ell,
E_d={(w,1-w):w_(d-1)=0},                            (9.1)
```

every word occurs in exactly one edge, so `|E_d|=N/2`.  The oriented gap is

```text
g_w=sum_(ell<d)(1-2w_ell)3^ell.                    (9.2)

```

Its leading balanced-ternary digit is `+1`, and

```text
3^(d-1)>sum_(ell<d-1)3^ell,                         (9.3)

```

so `g_w>0`.  Uniqueness of finite balanced-ternary expansions makes the
`N/2` gaps distinct.  It also shows that the positive complement gaps at
different depths are disjoint: the smallest new leading-digit gap exceeds
the largest previous-depth gap.

For the full ordered Cartesian row, a balanced digit difference has two
ordered bit realizations at a zero digit and one at a `+1` or `-1` digit.
If it has `z` zeros,

```text
M_d(g)=2^z,
max_gM_d(g)=2^d=N,
sum_gM_d(g)^2=(4+1+1)^d=6^d.                       (9.4)

```

Since `N^3=8^d`,

```text
N^(-3)sum_gM_d(g)^2=(3/4)^d,                       (9.5)

```

which is the exact `r=2` R-742 constant.  The matching is thin with
`j_g=1`, but

```text
(N/2)/sqrt(binomial(N,2))->1/sqrt(2).               (9.6)

```

All arithmetic claims in Sections 6.1 and 6.3 are therefore correct.

---

## 10. Conditional Bernoulli stress

At time `n` the source has independent fair signs

```text
M_n, B_(1,n),B_(2,n),... .                          (10.1)

```

For each block `(n,k)`, conditionally on the source, put the law

```text
2^(-2t)[1+rho(M_n)B_(k,n)
              product_(i,epsilon)Z_(n,k,i,epsilon)]. (10.2)

```

Because `0<rho_-<rho_+<1`, this is a strictly positive probability density.
Walsh orthogonality gives

```text
E[product_((i,epsilon) in S)Z_(n,k,i,epsilon)|C]=0
   for every proper S,

E[product_(i,epsilon)Z_(n,k,i,epsilon)|C]
   =rho(M_n)B_(k,n).                                (10.3)

```

Distinct `(n,k)` blocks are conditionally independent.  Averaging over the
independent fair `B_(k,n)` signs makes the **physical arm marginal** product.
The joint source/arm time slices still have internal dependence, but the
slices are iid in `n`; hence the total shift is Bernoulli and mixing of all
orders.  Two arms may be taken conditionally iid over this one source.

There is one stationary factor and therefore one fixed conditional
expectation

```text
Q=E[.|C].                                            (10.4)

```

With

```text
H_k=rho(M_0)B_(k,0),
m=M_0,
c=E|H_k|^2,
a=E[m|H_k|^2]>0,                                    (10.5)

```

different `H_k` are orthogonal and all relevant `L4` and `L-infinity`
norms are uniform.

Because the complement gaps are globally distinct, one may inject all
edges at all depths into the countable track labels.  For the edge starting
at `w`, take

```text
k=kappa(e),
F_g=F_(-s_w,k),
h_g=QF_g=V^(-s_w)H_k.                              (10.6)

```

Then

```text
V^(s_w)h_g=H_k,
q_g=V^(-s_w)rho(M_0)^2,
B_g^*m=V^(-s_w)m,
a_g=<m,rho(M_0)^2>=a.                              (10.7)

```

Consequently

```text
sum_g|a_g|^2=(N/2)a^2,
Q_d^thin->a/sqrt(2),                                (10.8)

```

while the coherent normalized sum of the orthogonal `H_k` tends to zero.
This verifies the advertised failure of every soft/co-orbit implication.

### 10.1 Exact missing provenance

The stress has all of the following genuinely fixed objects:

```text
one Bernoulli action;
one source factor C;
one conditional expectation Q;
one mark m;
one formula xi(x,y)=xy for a pair-coordinate parity;
one uniform finite role count t.                    (10.9)
```

It does not have one fixed one-`T` graph payload.  Three adaptive operations
are hidden in (10.6).

1. `kappa(e)` chooses a new independent coordinate projection for every
   edge.  The formula `xy` is fixed, but the observable to which it is
   applied is not drawn from one fixed finite payload catalogue.
2. The relative feature is shifted by `-s_w`, where `s_w` is decoded from
   the singleton gap.  It is not of the fixed relative-pair form

   ```text
   F_g=F_0U^gF_1.                                   (10.10)
   ```
3. The labels `epsilon=0,1` are separate coordinate tracks carried at one
   co-shifted block.  They are not evaluations of one stationary vertex
   observable at the two actual endpoint times `0` and `g`.

These are not cosmetic failures.  They are precisely what permits every
gap to receive an independent aligned square.  Therefore “one fixed
vertex-pair payload type” must never be shortened to “one fixed graph
payload.”  The primary's Section 6.4 and final gate preserve this
distinction.

---

## 11. Final audited ledger

```text
thin count + one JOINT square-sum
 -> O(sqrt(delta)) marked trace;                         ACCEPT

relative-pair conditional square formula;
bimeasure representation;                               ACCEPT

bimeasure -> finite measure automatically;              REJECT

B(Z^2) membership -> joint ell2 table;                  REJECT

B(Z^2) membership necessary for restricted (1.8);       REJECT

one L2(T^2) density -> restricted (1.8);                 ACCEPT

qualitative entrywise Gram decay on a growing row
 -> dimension-free Bessel;                              REJECT

centered, fully cross-separated, rate-controlled
finite physical payload family
 -> Bessel;                                             ACCEPT
                                               with adequate mixing order

Bessel + bounded A_m -> bounded diagonal trace;         REJECT

A_m restricted to source factor is noncompact for
nonatomic C and nonzero m;                              ACCEPT

proper faces -> full relative-square top is mixing;     REJECT

R-742 Haar energy -> adaptive moving-gap trace;          REJECT

complement matching: j_g=1, energy 6^d;                 ACCEPT

Section 6: fixed Q, exact proper faces, co-orbit,
positive critical trace;                                ACCEPT

Section 6: one fixed one-T endpoint payload;            REJECT

actual fixed-payload graph origin
 -> JOINT square-sum or licensed release;                OPEN
```

**Final audit status: PASS WITH BINDING QUALIFICATIONS.**  The report is a
correct localization/no-go package, not a solution of the universal
multiple-mixing problem.
