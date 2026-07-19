# R-756P: the marked PSD-identification firewall

## 0. Verdict

There are two different statements hidden in the phrase "polarize the
positive DER scalar".

```text
positive bilinear scalar + a typed finite PSD decomposition
  -> one quantitatively positive PSD term;                    PROVED

positive physical DER scalar
  -> such a decomposition on one protected R-519 arm cut,
     with the same row, chronology, and inherited mark;        OPEN.
```

The first arrow is elementary.  Real two-term polarization, or complex
four-term polarization, writes a cross term as a signed finite combination
of norm squares.  Once those norm squares have already been identified with
physical protected Gram coefficients, finite pigeonholing loses only a
fixed constant.

The second arrow does not follow from polarization.  If `X` is a complete
ket-arm observable and `Y` is a marked complete bra-arm observable, then
`||X+Y||^2` is a square in the **coupled joint law** and mixes the two arms.
It is not the R-519 square of one arm-local observable in the relative
conditional-square law.  Its two self terms are proper/repeated-arm terms;
after projecting to the full-role marked sector, the two polarized pieces
have opposite signs and are no longer positive.

There is an exact finite-stage one-`T` firewall.  On `2t` coloured tracks of
one Bernoulli shift, let the ket and bra complete-arm edge characters be
`A_e` and `B_e`, put `F_w` equal to the product of all `2t` colours at word
`w`, and define

```text
x=M^(-1/2)sum_(u<v)F_uF_v,
L=sgn(x),       mu=E L,       psi=L-mu.
```

Then the physical all-common-edge marked scalar is

```text
Q_all^bil
 =M^(-1/2)sum_e E[psi A_e B_e]
 =E|x| >=1/sqrt(15).                                  (0.1)
```

The centered mark `psi` is bounded by two and is pure top with respect to
the `2t` colour tracks: its conditional expectation on every proper
collection of colour tracks is zero.  Since `N` is nonsquare,
`sigma(psi)=sigma(L)`.

Nevertheless, for every ket or bra arm-edge tuple,

```text
E[A_bold_e | sigma(F_w:w)]
 =E[B_bold_e | sigma(F_w:w)]=0.                       (0.2)
```

Thus every conditional-square Gram based on the natural full-product
common source, or on any intermediate source
`sigma(psi) subset mathcal C subset sigma(F_w:w)`, is identically zero, even
after one of the finitely many atoms of `L` is selected.  All of the positive
scalar in (0.1) is conditional covariance between the two arms, not a
product of their conditional means.

The construction uses literal powers and fixed rolewise pair payloads of one
all-orders-mixing Bernoulli transformation.  It is only a finite-stage
implication stress.  Its moving centered full-role pure-top mark is not one
inherited mark on a completed nonproduct graph hierarchy, and no such
hierarchy is built.
It is not a counterexample to multiple mixing.

The missing statement is therefore a **same-row marked common-anchor
factorization/alignment lemma**: on the actual completed DER row, a positive
amount of the marked bilinear response must survive in the product-of-
conditional-means part for one physical R-519 cut and one arm-local finite
polarization.  This is `G_PSD-identification`.

The support identity

```text
<v_(pi_all),b_pair^disj>=0,       t>=2,               (0.3)
```

is also exact, but it has a different role.  It forbids silently identifying
the extreme common-edge address with the internally disjoint protected pair
address.  Even after `G_PSD-identification` supplies positive Gram mass on
the all-equal diagonal, `G_diagonal-spread` remains a separate gate.  No
claim about that later gate is made here.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. What finite PSD pigeonholing really proves

The useful algebraic statement is harmless once all objects have already
been physically typed.

### Lemma 1.1 (finite positive-term selection)

Let `q_1,...,q_J>=0`, let `c_j` be real, and suppose

```text
s=sum_(j=1)^J c_j q_j>0.                              (1.1)
```

Then

```text
max_j q_j >=s/sum_j|c_j|.                             (1.2)
```

Moreover, some `j` with `c_j>0` satisfies

```text
c_jq_j>=s/J.                                         (1.3)
```

#### Proof

The positive part of the sum is at least `s`:

```text
sum_(c_j>0)c_jq_j>=s.
```

This proves (1.3).  Also

```text
s<=sum_j|c_j|q_j<=(max_jq_j)sum_j|c_j|,
```

which proves (1.2).  QED.

Consequently, catalogue size is not the obstruction.  If one first proves
an origin-preserving identity

```text
Q_all^bil=sum_(j=1)^J c_j Q_(all,j)^Gram+o(1),
Q_(all,j)^Gram>=0,       J and sum|c_j|=O(1),        (1.4)
```

where every `Q_(all,j)^Gram` is a protected R-519 coefficient on the same
physical row and cut, then a positive DER lower bound selects one positive
Gram coefficient immediately.  Formula (1.4), not the pigeonhole step, is
the missing assertion.

The qualifier `same physical row and cut` is essential.  Choosing a large
abstract norm square, a square in a different coupling, or one square after
changing the moving mark does not establish (1.4).

---

## 2. Two-term and four-term polarization do not type the square

For vectors `X,Y` in one Hilbert space,

```text
4 Re<X,Y>=||X+Y||^2-||X-Y||^2.                      (2.1)
```

The imaginary part is obtained similarly from `X+iY` and `X-iY`; together
these are the usual four-term complex polarization.  Hence

```text
Re<X,Y>>=s>0  =>  ||X+Y||^2>=4s.                    (2.2)
```

So polarization and Lemma 1.1 have no sign defect as abstract Hilbert
algebra.

Now let `X_e` and `Y_e` be complete ket- and marked bra-arm observables and
form the direct-sum vectors

```text
X=M^(-1/4)(X_e)_e,       Y=M^(-1/4)(Y_e)_e.         (2.3)
```

Then

```text
Re<X,Y>=M^(-1/2)sum_e Re<X_e,Y_e>,                  (2.4)
```

which has exactly the all-common-edge unit normalization.  Applying (2.1)
to (2.3) produces a large square.  But the summand `X_e+Y_e` is not a
function of one arm: its two terms live on opposite physical arms and the
mark in `Y_e` may depend on both arms.  The norm in (2.1) is measured in the
original coupled law.

By contrast, an R-519 square has the form

```text
||K h_e||^2
```

for one arm-local input `h_e` and the conditional-square channel `K` at one
fixed physical arm cut.  Replacing the coupled law by the relative product
is an additional probability-law operation.  Polarization does not justify
that replacement.

There is a second, equivalent warning.  Expanding the plus square gives

```text
||X_e+Y_e||^2
 =||X_e||^2+||Y_e||^2+2 Re<X_e,Y_e>.                (2.5)
```

The first two terms omit one physical arm or repeat its variables.  They
are large proper/collision sectors, not the marked full-role coefficient.
After applying the full-role/proper-face deletion, the surviving parts of
the plus and minus squares are respectively

```text
+2 Re<X_e,Y_e>,       -2 Re<X_e,Y_e>,               (2.6)
```

and are no longer nonnegative.  Thus selecting the large plus square in
(2.2) selects mostly the baseline self energy; it does not select a positive
protected full-role Gram coefficient.

Exactly the same issue affects the four complex squares.  Four terms solve
the scalar phase problem, but none of them becomes arm-local merely because
the catalogue is finite.

---

## 3. The exact conditional-covariance ledger

Let `mathcal C` be a proposed common-source sigma-field and let the bounded
mark `m` be `mathcal C`-measurable.  For square-integrable arm observables
`X,Y`, the identity

```text
E[m X conjugate(Y)]
 =E[m E(X|mathcal C) conjugate(E(Y|mathcal C))]
  +E[m Cov_mathcalC(X,Y)],                           (3.1)
```

where

```text
Cov_mathcalC(X,Y)
 =E(X conjugate(Y)|mathcal C)
  -E(X|mathcal C)conjugate(E(Y|mathcal C)),          (3.2)
```

is tautological.

The first term in (3.1) is the common-source product term which can be put
into a Gram field after the two arm feature spaces and payloads have been
identified.  The second term is conditional covariance in the original
coupling.  DER controls only their sum.

If the two arms are conditionally independent over `mathcal C` and the mark
is `mathcal C`-measurable, the covariance term vanishes.  That is exactly
what happens in a correctly typed grouped conditional square.  The physical
interleaved DER mark is not currently known to be adapted to such a common
source.  Declaring the covariance term zero is therefore the missing
compiler, not an application of polarization.

The weakest useful form of the new lemma is a normalized one-sided version
of (3.1): from `Re Q_all^bil>=tau`, the actual graph history must produce one
protected cut and one fixed finite arm-local polarization for which

```text
Q_all^Gram
 =M^(-1/2)sum_e ||K h_(e,...,e)||^2
 >=c(tau)>0,                                         (3.3)
```

with the same chronology and inherited mark.  Equation (3.3) ends at the
all-equal diagonal of a Gram field.  It contains no diagonal-spread claim.

---

## 4. A literal one-`T` finite-stage firewall

Fix `t>=2` and a nonsquare integer `N>=3`.  Put

```text
W={0,...,N-1},       E=binom(W,2),       M=binom(N,2).
```

On a fair Bernoulli system with `2t` coordinate tracks, choose distinct word
times `s_w` and write

```text
epsilon_(a,w)=epsilon_a circ T^(s_w),
                    a in [2t], w in W.              (4.1)
```

One may take `s_w=L_0 2^w`.  The scale `L_0` makes the finite row as widely
separated as desired, and the positive pair gaps are distinct.  Thus every
variable in (4.1) is a literal power of one fixed vector-valued Bernoulli
generator.

For `e={u,v}`, define the fixed rolewise pair character

```text
chi_(a,e)=epsilon_(a,u)epsilon_(a,v).                (4.2)
```

For ket and bra edge tuples put

```text
A_(e_1,...,e_t)=product_(i=1)^t chi_(i,e_i),
B_(f_1,...,f_t)=product_(i=1)^t chi_(t+i,f_i).       (4.3)
```

Finally set

```text
F_w=product_(a=1)^(2t)epsilon_(a,w),
x=M^(-1/2)sum_(u<v)F_uF_v
  =[(sum_wF_w)^2-N]/sqrt(2N(N-1)),
L=sgn(x),       mu=E L,       psi=L-mu.             (4.4)
```

Because `N` is not a square, `x` is never zero and `L` is a two-valued
bounded mark.  Also `E x=0`, `E psi=0`, `||psi||_infinity<=2`, and
`sigma(psi)=sigma(L)`.  On the all-equal edge tuple,

```text
A_(e,...,e)B_(e,...,e)=F_uF_v.                      (4.5)
```

Consequently exchangeability and (4.4) give the exact response

```text
Q_all^bil
 :=M^(-1/2)sum_e E[psi A_(e,...,e)B_(e,...,e)]
 =E[psi x]=E[Lx]-mu E x=E|x|.                       (4.6)
```

The Rademacher moment calculation is

```text
E x^2=1,
E x^4
 =[60N^4-312N^3+524N^2-272N]
   /[4N^2(N-1)^2]
 <=15.                                              (4.7)
```

Interpolation `||x||_2<=||x||_1^(1/3)||x||_4^(2/3)`
therefore yields

```text
Q_all^bil=E|x|>=1/sqrt(E x^4)>=1/sqrt(15).          (4.8)
```

This is at the exact unit all-common-edge normalization, not an unnormalized
sum.

The centering is not cosmetic.  If `I` is any proper subset of the `2t`
colour tracks and

```text
mathcal H_I=sigma(epsilon_(a,w):a in I,w in W),
```

then at least one independent colour track remains hidden.  Conditional on
`mathcal H_I`, the variables `(F_w)_(w in W)` are still independent fair
signs.  The conditional law of `L` is therefore its unconditional law, so

```text
E(psi|mathcal H_I)=0.                               (4.8a)
```

Thus `psi` is a centered full-role pure-top mark with respect to the colour
tracks.  The uncentered sign `L` would not have this property in general.

### Proposition 4.1 (common-source arm blindness)

Let

```text
mathcal F=sigma(F_w:w in W).
```

For every ket tuple `bold e` and bra tuple `bold f`,

```text
E(A_bold_e|mathcal F)=0,
E(B_bold_f|mathcal F)=0.                            (4.9)
```

Hence the same holds after conditioning on every
`mathcal C subset mathcal F`, in particular on `sigma(L)`.

#### Proof

Choose one ket role `i` and one endpoint `w` of its edge `e_i`.  Flip the
two coordinates `epsilon_(i,w)` and `epsilon_(t+1,w)`.  This measure-
preserving involution fixes every `F_v`: at word `w` exactly two colour
factors are flipped, and no other word changes.  It therefore fixes
`mathcal F`, but it changes the sign of `A_bold_e` exactly once.  The
conditional mean of `A_bold_e` over every `mathcal F` fibre is zero.
Coincidences between the edges or endpoints in `bold e` do not affect this:
the flipped ket coordinate occurs in its selected role exactly once, while
the auxiliary colour lies in the opposite arm and does not occur in `A`.

For `B_bold_f`, flip one selected bra coordinate and one auxiliary ket
coordinate at an endpoint of the selected bra edge.  Again the auxiliary
colour is outside `B`, so arbitrary coincidences in `bold f` cause no extra
sign change.  The same argument applies.  The tower property gives the
assertion for every subfield of `mathcal F`.  QED.

It follows that every relative-product kernel over such a common source has
zero protected ket Gram, zero protected bra Gram, and zero cross form:

```text
G_mathcalC^A(bold e,bold f)
 =<E(A_bold_e|mathcal C),E(A_bold_f|mathcal C)>=0,

G_mathcalC^B(bold e,bold f)
 =<E(B_bold_e|mathcal C),E(B_bold_f|mathcal C)>=0,  (4.10)
```

For every intermediate source
`sigma(psi) subset mathcal C subset mathcal F`, the positive number in (4.6)
is precisely the covariance term of (3.1).  The containment of
`sigma(psi)` is needed here so that the mark is `mathcal C`-measurable;
the zero-mean assertions (4.9)--(4.10) themselves hold for every
`mathcal C subset mathcal F`.

Here "such a common source" means only `mathcal C subset mathcal F`.  The
claim does not cover an arbitrary physical R-519 cut whose source also
reveals individual colour coordinates outside `mathcal F`; the flip need
not preserve that larger source.  In particular, the construction does not
rule out a different protected R-519 cut on the completed hierarchy.

---

## 5. Finite atom selection still does not create a square

Let `C_l={L=l}` for `l in {-1,+1}` and define the two signed atom
contributions

```text
Q_l=M^(-1/2)sum_e
      (l-mu) E[1_(C_l)A_(e,...,e)B_(e,...,e)].       (5.1)
```

On `C_l` one has `x=l|x|`, so

```text
Q_l=(1-l mu)E[1_(C_l)|x|]>=0,
Q_(-1)+Q_(+1)=E|x|.                                 (5.2)
```

Thus one of the two atoms satisfies

```text
Q_l>=E|x|/2>=1/(2sqrt(15)).                         (5.3)
```

This is the strongest elementary finite-catalogue pigeonhole one could
ask for: the selected atom has a positive normalized physical bilinear
coefficient.  Nevertheless Proposition 4.1 gives

```text
E(A_bold_e|C_l)=E((l-mu)B_bold_f|C_l)=0.           (5.4)
```

for both atoms.  The protected product-of-means Gram remains zero.

The two-by-two core is already visible with independent fair signs `A,B`
and label `Z=AB`.  Conditional on `Z=z`, both arm means are zero while

```text
z E(AB|Z=z)=1.                                      (5.5)
```

In the coupled conditional law, real polarization gives

```text
4=E[(A+zB)^2|Z=z]-E[(A-zB)^2|Z=z].                 (5.6)
```

But (5.6) is a square in the diagonal/antidiagonal **coupling** of `A` and
`B`.  Replacing that coupling by two conditionally independent arms makes
the cross coefficient zero.  This `2 by 2` table is the minimal probability
version of the typing failure.

For the full finite-stage construction, direct-sum polarization gives

```text
M^(-1/2)sum_e E[(A_e+psi B_e)^2]
 =sqrt(M)(1+E psi^2)+2Q_all^bil,

M^(-1/2)sum_e E[(A_e-psi B_e)^2]
 =sqrt(M)(1+E psi^2)-2Q_all^bil.                    (5.7)
```

Their difference is `4Q_all^bil`, but both squares contain the common
baseline `sqrt(M)(1+E psi^2)`.  Pigeonholing the plus square therefore
proves only a large coupled-law self energy.  It does not produce (3.3).

---

## 6. The address-support warning is a later, separate gate

Let `pi_all` be the one-block partition of all `2t` edge-role slots.  Let
`b_pair^disj` be the protected R-519 pair-diagonal vector: ket and bra edge
`i` agree, while the `t` chosen arm edges have mutually disjoint endpoints.
For `t>=2`, no tensor can lie in both supports.  Hence exactly

```text
<v_(pi_all),b_pair^disj>=0.                          (6.1)
```

Polarization does not alter this incidence statement.  A norm square may
repeat ket/bra data, but it does not turn one common edge into `t`
internally disjoint arm edges.

Equation (6.1) must not be used to merge two gates.  The present firewall
shows that a physical marked bilinear coefficient need not even enter a
mark-adapted protected Gram field.  If a future same-row factorization lemma
does produce the positive all-equal Gram mass (3.3), transferring that mass
to the internally disjoint `pi_pair` diagonal still requires the separate
R-755 `G_diagonal-spread` estimate.  Nothing in this memo proves or refutes
that origin-sensitive estimate.

---

## 7. Exact surviving lemma and scope

The shortest correctly typed reopen target is the following.

> **Same-row marked common-anchor PSD alignment.**  For the actual completed
> interleaved one-`T` DER coefficient, there is one physical protected R-519
> arm cut and one member of a fixed finite arm-local polarization catalogue,
> all evaluated on the same legal row and with the inherited mark, such that
> the product-of-conditional-means part of (3.1) has the positive normalized
> lower bound (3.3).  Equivalently, the marked conditional-covariance part
> cannot carry all of the DER response.

The Bernoulli firewall proves that this statement cannot be deduced from
any conjunction of

```text
one-T finite-stage syntax,
pairwise-separated word times,
a bounded finite-valued centered pure-top self-generated mark,
a positive unit-normalized pi_all scalar,
finite polarization and finite atom pigeonholing.              (7.1)
```

A proof must use what the firewall omits: one completed nonproduct
off-diagonal graph hierarchy, the actual inherited mark and chronology,
and the R-519 conditional-square source on that same hierarchy.

The final ledger is

```text
typed finite PSD decomposition -> positive PSD term;            PROVED
soft polarization -> typed protected R-519 decomposition;       CLOSED NO
                                                               as a soft step
actual completed graph origin -> marked common-anchor alignment; G_PSD-identification OPEN
positive all-equal Gram -> internally disjoint pair mass;        G_diagonal-spread OPEN.
```

No theorem or counterexample for multiple mixing is asserted.
