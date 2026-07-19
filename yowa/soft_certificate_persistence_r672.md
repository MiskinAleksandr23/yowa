# R672 — soft certificates and a fixed saturated innovation reader

Status: completed/audited theorem and narrow no-go report.  The report starts after R141/R143 and
takes R671's physical quotient identity as frozen input.  It does not
multiply expectations of moving checks.

## 0. Outcome

Let `r>=3`, let `R` be one mixing automorphism which mixes through every
order below `r`, and put

    X_n=G o R^n,                  G in {-1,+1},       E G=0.

Suppose, after translating each signed row,

    P_m=sum_(a in S_m)u^a in F_2[u],
    0 in S_m,        |S_m|=r,       sep(S_m)->infinity,
    c_m=E chi_(P_m)(X) ->rho !=0.                     (0.1)

R671 supplies

    Q_mP_m=1+u^(M_m),          L_m=wt(Q_m),            (0.2)

and only the unconditional estimate

    L_m(1-|c_m|)>=1-|E X_0X_(M_m)|=1-o(1).            (0.3)

The new result here is conditional but genuinely cross-shape.  Fix one
earlier nonmonomial filter `P`.  If its syndrome process

    W=Phi_P X                                                (0.4)

is iid with any bias `b in (-1,1)`, then **every** fixed-weight internally
separated character of `X` tends to zero.  It is not necessary that the
later filters be multiples of `P`.  Euclidean remainders produce one fixed
conditional reader, and bounded quotient weight is ruled out by an
explicit separation estimate.

Since every nonzero one-dimensional cellular filter preserves entropy
rate (R592), exact saturation

    h(X)=H_2((1+b)/2),          b=E chi_P(X),           (0.5)

makes `W` iid and activates the theorem.  Thus a persistent soft family
(0.1) has strict entropy slack at every fixed member:

    h(X)<H_2((1+|c_j|)/2)       for every fixed j.      (0.6)

This is an ordinary one-fixed-system descent, but it does not solve the
soft problem.  The strict slacks in (0.6) may tend to zero while the
Euclidean quotient weights and reader radii diverge.  No span- or
weight-uniform near-saturation estimate is proved.

## 1. Audit of inherited quantifiers

R141, with the repairs audited in R143, gives one fixed balanced sign and
ordinary limits for arbitrary signed/interlaced original rows.  A common
Laurent monomial translates a row and changes neither its character mean
(by stationarity) nor its internal separation.  Hence every row may be
normalized to an ordinary polynomial with constant term one.  Reflection
is unnecessary for Euclidean division; negative original times have
already been removed by that common translation.

The scalar character calculus below is legal only after R141.  With typed
readers, equal physical cells can carry different role functions and the
identity `chi_(AP)=chi_A(Phi_P X)` is false.  Thus the theorem inherits all
orders and all signed rows through R141/R143, but does not claim a typed
pre-reduction statement.

The hard endpoints are separate.  In the balanced-sign context, suppose
`|b|=1`.  On one countable conull set every translated `P`-check equals
the same sign `s`.  Choose a binomial certificate
`QP=1+u^M`.  It gives

    X_t X_(t+M)=s^wt(Q)=:epsilon

for every `t`, hence `X_(t+kM)=epsilon^kX_t`.  Since `E X_0=0` and
`|X_0|=1`, the correlations along `kM` have modulus one, contradicting
twofold mixing.  This is the already registered hard certificate case.
The theorem below covers both positive and negative genuinely soft bias,
and also `b=0`.

## 2. A bounded-weight quotient cannot create an escaping sparse output

For a nonzero polynomial `F`, write

    sep(F)=min{|a-a'|:a!=a', a,a' in supp(F)}.         (2.1)

Set `sep(F)=infinity` only when `wt(F)<=1`.

### Lemma 2.1 (fixed-remainder quotient bound)

Let

    P in F_2[u],       P(0)=1,       deg(P)=D>=1,
    R_0 in F_2[u],     deg(R_0)<D,   A in F_2[u].       (2.2)

If `F=PA+R_0` has at least two monomials, then

    sep(F) <= (wt(A)+1)D.                              (2.3)

Consequently, if `R_0` is fixed, `wt(F_m)=r>=2`, and

    F_m=PA_m+R_0,             sep(F_m)->infinity,      (2.4)

then

    wt(A_m) >= sep(F_m)/D-1 ->infinity.                (2.5)

#### Proof

The assertion is immediate for `A=0`, so assume `A!=0`.  Order
`supp(A)` and split it into maximal clusters by cutting every consecutive
gap larger than `D`.  A cluster `C` containing `k` exponents has

    span(C)<=(k-1)D,
    supp(PA_C) contained in an interval of length at most kD.  (2.6)

The intervals belonging to distinct clusters are disjoint.  Their extreme
coefficients cannot cancel, because the lowest and highest coefficients of
a product of two nonzero polynomials survive.

The fixed remainder is supported in `[0,D)`.  If some cluster interval is
disjoint from `[0,D)`, the two surviving extreme terms of that `PA_C`
also survive in `F`; their distance is at most

    kD<=wt(A)D.                                        (2.7)

Otherwise every cluster interval meets `[0,D)`.  Standard polynomial
division gives nonnegative exponents in `A`.  The lowest exponent of every
cluster is then at most `D-1`, and (2.6) puts all of `supp(A)` below
`wt(A)D`.  Hence all of `F` lies in an interval of length at most
`(wt(A)+1)D`, proving (2.3).  This second case includes all possible
cancellations with `R_0`; no disjointness from the remainder is assumed.

For Laurent rows, do not translate a pre-existing division identity.
First normalize the fixed divisor once.  If `ell=min supp(P)`, put
`bar P=u^(-ell)P`; then `bar P` is a polynomial with constant term one.
The process `Phi_(bar P)X` is an integer shift of `Phi_PX`, so iid-ness,
its bias, and the two-sided sigma-field it generates are unchanged.
Independently for each dividend `F`, put
`bar F=u^(-min supp(F))F`.  Stationarity preserves the character mean,
while weight and internal separation are unchanged.  Now perform the
fresh Euclidean division `bar F=A bar P+R`, with
`A,R in F_2[u]` and `deg(R)<deg(bar P)`, and apply the polynomial lemma.
Formula (2.5) follows from (2.3).
QED.

This extends R404's fixed-gcd estimate `sep(PA)<=D wt(A)` to an arbitrary
fixed Euclidean remainder.  The extra `+D` is the exact price of the one
cluster which may collide with that remainder.

## 3. The fixed conditional-reader identity

Fix `P` as in Lemma 2.1 and divide every normalized later row:

    P_m=A_mP+R_m,             deg(R_m)<D.              (3.1)

There are only `2^D` possible remainders.  On any subsequence, pass to a
further subsequence with

    R_m=R_0                                               (3.2)

fixed.  Let `B_W` be the sigma-field generated by the entire fixed
syndrome path `W=Phi_PX`, and define the one fixed bounded reader

    H_(R_0)=E(chi_(R_0)(X) | B_W),       |H_(R_0)|<=1. (3.3)

The character/cellular calculus gives, at every finite stage,

    chi_(P_m)(X)=chi_(A_m)(W) chi_(R_0)(X),            (3.4)

and hence the exact cross-shape identity

    muhat(P_m)=E[chi_(A_m)(W) H_(R_0)(W)].             (3.5)

No expectation has been factored in (3.5).  The quotient `A_m` and the
original shape both move, but `W` and `H_(R_0)` are fixed once the earlier
filter `P` is fixed.

## 4. Iid innovations are weak-null against the fixed reader

### Lemma 4.1 (signed-bias iid weak-null estimate)

Let `W=(W_n)_(n in Z)` be iid signs with `E W_0=b`, `|b|<1`, and let
`H in L^2(sigma(W))`.  For every finite `F subset Z`, put

    H_F=E(H | sigma(W_t:t in F)).                      (4.1)

For every finite `A subset Z`,

    |E[H chi_A(W)]|
      <= ||H-H_F||_2 + ||H_F||_2 |b|^(|A\F|).         (4.2)

In particular, if `|A_m|->infinity`, then

    E[H chi_(A_m)(W)]->0.                              (4.3)

#### Proof

The coordinates in `A\F` are independent of `(H_F,W_F)`, so

    E[H_F chi_A(W)]
      =E[H_F chi_(A intersect F)(W)] b^(|A\F|).       (4.4)

Cauchy--Schwarz bounds the first factor by `||H_F||_2`; the error made by
replacing `H` by `H_F` is at most `||H-H_F||_2`.  This is (4.2).
Finite-coordinate conditional expectations converge to `H` in `L^2`.
Choose `F` first and then use

    |A_m\F|>=|A_m|-|F|->infinity.                     (4.5)

If `b=0`, the main term in (4.4) is exactly zero as soon as
`A_m\F` is nonempty; thus no `0^0` convention is used.  Negative `b`
causes no change after absolute values.  The sets `A_m` may contain
arbitrary signed exponents.  QED.

### Theorem 4.2 (one saturated syndrome kills every separated shape)

Let `X` be any stationary sign process.  Suppose that for one fixed
nonmonomial `P`, the process `W=Phi_PX` is iid with bias `b in (-1,1)`.
For every fixed `r>=2` and every sequence `P_m` with

    wt(P_m)=r,              sep(P_m)->infinity,        (4.6)

one has the ordinary limit

    E chi_(P_m)(X)->0.                                 (4.7)

#### Proof

Normalize all Laurent rows by monomials.  From any subsequence choose a
further one on which the Euclidean remainder in (3.1) is fixed.  Lemma 2.1
gives `wt(A_m)->infinity`.  Apply Lemma 4.1 to the fixed reader (3.3) in
(3.5).  Thus every subsequence has a further subsequence on which the
coefficient tends to zero, which proves the full ordinary limit.  QED.

### Corollary 4.3 (exact-saturation descent)

Every nonzero one-dimensional cellular filter is finite-to-one and
preserves entropy rate (R592).  Therefore, if

    h(X)=H(W_0)=H_2((1+E W_0)/2),                     (4.8)

then `W` is iid and Theorem 4.2 applies.  In the persistent family (0.1),
equality in (4.8) for any fixed `P=P_j` contradicts the tail of the same
family.  This proves (0.6).

The hypothesis is **exact** saturation for one fixed syndrome.  If merely

    H(W_0)-h(X)=epsilon_j>0,
    epsilon_j->0                                      (4.9)

along changing `P_j`, then both the iid coordinate system and the reader
`H_(R_0)` change with `j`.  Lemma 4.1 has no uniform approximate version
from entropy rate alone: the approximating cylinder for the reader may
grow faster than `wt(A_m)`, and ordinary mixing supplies no uniform tail
for these moving readers.  Hence (4.9) is the exact first gap, not a proved
contradiction.

## 5. Information ledger for the physical certificate

The following finite inequality survives the R592 audit but does not close
the gap.  Enumerate `supp(Q_m)={t_1,...,t_L}` and let `mu_m` be the law of

    (Y_(m,t_j))_(j<=L),
    Y_(m,t)=chi_(u^tP_m)(X).                           (5.1)

Let `pi_m` be the product of its marginals and put

    d_m=E X_0X_(M_m).

Under `mu_m` the product map has mean `d_m`; under `pi_m` it has mean
`c_m^L`.  Data processing gives

    TC(mu_m)=D(mu_m||pi_m)
      >=D_Ber((1+d_m)/2 || (1+c_m^L)/2).              (5.2)

This is legal for dependent moving checks.  But for `0<|rho|<1` and
`L_m->infinity`, both Bernoulli laws in (5.2) tend to fair, so its lower
bound tends to zero.  It neither forces tight `L_m` nor improves (0.3).

## 6. Primitive and hierarchical stresses

### 6.1 One fixed primitive compiler

For a fixed `P` and `b in (-1,1)`, the primitive recurrence with
`W=Phi_PX` iid of mean `b` satisfies

    muhat(PA)=b^wt(A),
    muhat(PA+R_0)=0            for 0!=R_0, deg R_0<D. (6.1)

It attains Lemma 4.1 and Theorem 4.2 sharply.  A finite multiple catalogue
can retain a requested coefficient by changing `b` with its largest
quotient weight, but one fixed `b` attenuates every growing quotient.  This
is the precise obstruction to packing the per-shape R671 compilers into
one fixed **saturated** compiler.

### 6.2 Finite and hierarchical catalogues

R144 and R592 show that every finite catalogue can instead be biased in a
new primitive Markov/Gibbs process, with its range and mixing threshold
depending on the catalogue.  R144's positive hierarchical limits can
retain infinitely many shapes, but equal or nonsummable couplings drive a
hard subsequence and are nonmixing; a genuinely soft hierarchy requires
summable couplings, divergent susceptibility, and an escaping mixing
modulus.  Theorem 4.2 does not rule that branch out because no one fixed
syndrome is known to saturate.

The hard endpoint is killed by R671's physical binomial and the registered
norm-one theorem.  Negative soft bias is covered throughout by absolute
values or by passing to one sign subsequence; the primitive recurrence is
primitive for every `-1<b<1`.

## 7. Comparison with prior operations

* **R148:** its response state fixes the moving-row limit and records
  `lim_m muhat(qP_m)` for fixed `q`.  Formula (3.5) instead fixes one
  earlier syndrome `Phi_PX`, divides every later row by it, and obtains a
  fixed conditional remainder reader.  Under iid innovations this gives
  ordinary decay, not merely a response interval.
* **R404:** Lemma 4.1 there proves quotient-weight growth and attenuation
  for multiples `P_m=gA_m` in the canonical primitive recurrence.  Lemma
  2.1 here permits every fixed nonzero Euclidean remainder, and Theorem 4.2
  permits an arbitrary stationary extension of the iid syndrome, using
  the conditional reader rather than uniform Haar fibers.
* **R592:** it proves the one-stream entropy identity and the saturation
  theorem for fixed-gcd multiples.  No entropy identity is claimed new
  here.  R592 supplies only the implication “saturation makes `W` iid”;
  Sections 2--4 then extend attenuation from the ideal `(P)` to all
  separated fixed-weight shapes.
* **R564/R671:** their binomial certificates and union bounds are retained
  only as (0.2)--(0.3).  The proof of Theorem 4.2 never uses `Q_m`, never
  estimates a product of its moving checks, and does not infer bounded
  `L_m`.
* **R584:** bounded certificates include the arithmetic-progression route,
  whose infinite-depth one-mixing-source problem remains open at soft
  bias.  The present saturation theorem does not turn that affine limit
  problem into a scalar contraction.

## 8. Exact strength and remaining gap

The new theorem is strictly weaker than the target.  It closes the branch

    one fixed earlier syndrome attains its one-site entropy ceiling
      => one fixed iid innovation chart
      => every later separated row coefficient tends to zero.           (8.1)

It proves neither bounded/tight physical weights `L_m` nor a uniform
information contraction.  In a hypothetical soft counterexample, every
fixed row must have a positive entropy slack, but those slacks may tend to
zero and their innovation charts may move.  Turning pointwise strictness
into a uniform slack, or extracting one fixed finite reader from the
changing conditional readers, is exactly the missing theorem.  Such a
statement would be a new one-transformation uniformity principle; it is
not obtained by static syndrome entropy, Bezout algebra, response-state
positivity, or finite Markov compilation.

Checker: `verify_r672_soft_certificate_persistence.py`.
