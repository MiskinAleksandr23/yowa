# Independent hostile audit of R-765 first-swap joint tensor attack

## 0. Verdict

**ACCEPT AFTER REVISION.  THE PRIMARY NOW DISTINGUISHES THE FULL-RESPONSE
GATE FROM ATOM-ONLY SEPARATION AND THE MARKED ALL-TWO CYCLE.**

The following parts of the primary survive an independent derivation.

1. The depth-`d` physical word flat factors exactly as

   ```text
   v_d=(2s)^(-d/2) product_(k=1)^d(A_k+B_k)q.        (0.1)
   ```

2. With only `b_j` and `a_(j+1)` active, the four dependency corners are
   exactly `a`-only, frozen, joint, and `b`-only.
3. The joint **linear** corner is a bounded separated Hilbert coefficient
   for every reader which is fixed before the two active parameters move.
4. The pulled-back atom normalization must retain the completed grouped
   weight `p_gamma^g`.  The resulting operator is a positive finite-rank
   frame, not in general a conditional-expectation projection.

The revision also incorporates the material scope issue found during this
audit.  The nonlinear atom is not proved to be the only remaining joint tensor.
After a fixed cylinder reader is expanded and the full response is
polarized, an all-fiber-two crossed map gives a second perfect matching

```text
P=ker A,                 Q=ker theta.                (0.2)
```

The assertion that every `theta`-fiber has size two says only that `Q` is
a perfect matching.  It does **not** say `P=Q`, nor that `theta` is constant
on every `P`-pair.  When `P!=Q`, their union contains alternating even
cycles.  In the fully transverse case those cycles leave a `2r`-occurrence
weak--weak pairing which is not covered by the primary's fixed-linear-reader
calculation.  R-467 identifies exactly this chronological cycle sector.
Its Section 4 does commute the two Fubini limits for the **complete
cycle-type conjugacy-class aggregate with one common payload `h`**, because
that aggregate is symmetric in the two scale variables.  It does not
commute an arbitrary individual labeled/colored graph term, nor a marked
weighted R-749 catalogue which has not first been proved to assemble into
that complete aggregate.

Consequently there are two inequivalent readings of `G_atom-cut`.

```text
G_atom-cut(full):
 every complete retained scalar H(a,b), including every transverse
 all-two cycle term, has the whole-table expansion (6.1);

G_atom-cut(atom-only):
 only chi_(gamma,a,b), M_(gamma,a,b), or S_(a,b) is separated across
 the a|b cut.                                         (0.3)
```

The first reading really does imply the fixed-depth first swap, with no
constant uniform in depth.  It already includes any missing
individual/marked cycle-WAP statement in its premise and is essentially the full-response
`G_first-stage-HS` gate.  The second reading does **not** presently imply
the swap: it still needs either an exact reduction of the actual weighted
R-749 cycle sum to R-467's complete symmetric class aggregates, or a
transverse `G_cycle-WAP(marked)` input for the residual individual terms
(and the known non-all-two reverse-`HA` gate for the other fully split
terms).

Thus the Proposition in Section 6 is conditionally correct under the
full-response reading of `H(a,b)`.  The revised primary now calls it
`G_atom-cut(full)` and its summary arrow explicitly assumes an expansion of
every complete response scalar.  A narrower arrow

```text
bounded projective/HS expansion of (0.6)
 -> G_first-stage-WAP
```

would still not be proved if “expansion of (0.6)” meant an expansion of the
atom reader alone.  The revised primary no longer makes that inference: it
calls (0.6)--(0.7) one concrete nonexhaustive tensor and records the
transverse all-two cycle separately.

No graph counterexample and no multiple-mixing theorem follows from this
audit.

---

## 1. Exact depth-`d` flat factorization

The output role set of one R-425 lift is

```text
{0,1} times [s].                                    (1.1)
```

For a hierarchy word

```text
w=((epsilon_1,i_1),...,(epsilon_d,i_d)),             (1.2)
```

persistence gives

```text
U^[tau_w]q
 =product_(k=1)^d U^[p_(i_k)(c_(epsilon_k,k))]q.    (1.3)
```

Expanding one factor

```text
A_k+B_k
 =sum_(i=1)^s U^[p_i(a_k)]
  +sum_(i=1)^s U^[p_i(b_k)]                         (1.4)
```

chooses exactly one pair `(epsilon_k,i_k)`.  Expanding the product in
(0.1) therefore gives every one of the `(2s)^d` words once, with no missing
or repeated formal choice.  Powers of the same Koopman unitary commute and
add their exponents, proving the identity.

The identity is algebraic.  It does not require a mixing limit, and it
remains true if two resulting exponent sums happen to coincide at a finite
row: such a collision merely combines two equal summands on both sides.
R-730 legality is needed for the intended graph interpretation, not for
the polynomial equality.

The primary suppresses the scalar

```text
c_d=(2s)^(-d/2)                                     (1.5)
```

when it names the mixed block `z_(a,b)`.  This is harmless for separation
and WAP because `c_d` is fixed at the frozen depth.

---

## 2. The adjacent four-corner ledger

Freeze all parameters except

```text
b=b_j,                   a=a_(j+1).                 (2.1)
```

The factors outside levels `j,j+1` form the fixed commuting operator

```text
C=product_(k notin {j,j+1})(A_k+B_k).               (2.2)
```

At the two active levels,

```text
(A_j+B_j(b))(A_(j+1)(a)+B_(j+1))                   (2.3)
```

has the exact table

```text
A_j A_(j+1)(a)          a-only,
A_j B_(j+1)             frozen,
B_j(b) A_(j+1)(a)       jointly moving,
B_j(b) B_(j+1)          b-only.                    (2.4)
```

Every fixed choice of the other word roles contributes the same dependency
chart, and summing those choices is precisely multiplication by `C`.
Nothing uniform in `d` is used.

The same algebra works for any two frozen hierarchy levels, replacing
`j+1` by `k`; the primary needs only the first neighboring exchange
`b_1 <-> a_2` here.  This calculation alone does not construct the full
`d(d-1)/2` compatible intermediate-history path.

---

## 3. What the Hilbert separation proves

For

```text
z_(a,b)=C B(b)A(a)q                                  (3.1)
```

and one fixed `F in L2`, adjunction gives

```text
<F,z_(a,b)>
 =<B(b)^*C^*F,A(a)q>.                               (3.2)
```

The side vectors have bounds

```text
||B(b)^*C^*F||_2<=s||C||||F||_2,
||A(a)q||_2<=s||q||_2,
||C||<=(2s)^(d-2).                                  (3.3)
```

These are finite over the whole active table after `d` is frozen.  Their
product may grow arbitrarily with `d`; the fixed-stage double-limit
criterion does not use a cross-depth bound.  A finite catalogue of fixed
linear readers is handled by a finite Hilbert direct sum.

The word “fixed” is essential.  Formula (3.2) does not cover

```text
F=F_(a,b),
F=pi(clip(Window(v_d(a,b)))),
```

nor a polarized `2r`-occurrence top moment.  Moving either of those readers
through (3.2) makes one side depend jointly on `(a,b)`.  Hence the proved
linear pairing cannot by itself remove the cycle sector in Section 5.

---

## 4. Frozen-weight atom-frame typing

Let

```text
A_(gamma,a,b)={L_(a,b)=gamma},
q_(gamma,a,b)=mu(A_(gamma,a,b)),                    (4.1)
```

and let `p_gamma^g>0` be the numerical atom mass frozen in the completed
grouped law.  The literal active reader is

```text
htilde_(gamma,a,b)
 =1_(A_(gamma,a,b))/sqrt(p_gamma^g).                (4.2)
```

Define the analysis map

```text
C_(a,b)f=(<f,htilde_(gamma,a,b)>)_gamma.            (4.3)
```

Then the atom-feature frame is exactly

```text
S_(a,b)=C_(a,b)^*C_(a,b)
 =sum_gamma |htilde_(gamma,a,b)>
             <htilde_(gamma,a,b)|.                 (4.4)
```

The active atom indicators are orthogonal, so the nonzero eigenvalues of
`S_(a,b)` are

```text
q_(gamma,a,b)/p_gamma^g.                            (4.5)
```

Thus `S_(a,b)` is an orthogonal projection only when every retained active
mass agrees with its frozen grouped mass.  Replacing `p_gamma^g` by the
current `q_(gamma,a,b)` would manufacture a projection but would also
change the R-749 scalar.  The primary correctly forbids that
renormalization.

If `p_gamma^g>=delta`, then

```text
||htilde_(gamma,a,b)||_infinity<=delta^(-1/2),
||S_(a,b)||_(S_2)^2
 =sum_gamma(q_(gamma,a,b)/p_gamma^g)^2
 <=|Gamma|/delta^2.                                 (4.6)
```

This is a bounded **joint** Hilbert--Schmidt family, not a separated map
`S_a` or `S_b`.

There is one terminology point worth freezing.  The multiplication operator

```text
M_[htilde_(gamma,a,b)]                              (4.7)
```

is generally infinite rank on a nonatomic `L2` space.  The finite-rank
operator is the rank-one atom reader in (4.4), and their finite sum `S`.
The primary lists the multiplier and the finite-rank frame separately, so
its displayed typing is correct; no later inference may transfer the
finite-rank adjective to (4.7).

---

## 5. The missing transverse all-two cycle

Let

```text
O=[r] times {0,1},
A(i,epsilon)=i,
P=ker A.                                             (5.1)
```

The `P`-blocks are the `r` occurrence pairs belonging to the same old role.
An all-fiber-two map `theta:O->[r]` defines another perfect matching

```text
Q=ker theta.                                         (5.2)
```

The aligned case is

```text
theta(i,0)=theta(i,1),
P<=Q,
P=Q.                                                 (5.3)
```

But all-fiber-two alone does not imply (5.3).  The explicit cyclic map

```text
theta(i,0)=i,
theta(i,1)=i+1 mod r                               (5.4)
```

has every fiber of size two, while `P!=Q`.  The bipartite incidence graph
of old roles and crossed labels is one alternating cycle of length `2r`.
Moreover all `2r` pairs

```text
(A(x),theta(x))                                     (5.5)
```

are distinct.  A fixed-cylinder top term therefore has the shape

```text
F(a,b)=int product_(i<r)
 U^[p_i(a)+p_i(b)+c_(i,0)] f_(i,0)
 U^[p_i(a)+p_(i+1)(b)+c_(i,1)] f_(i,1) dmu.         (5.6)
```

This is a genuine `2r`-occurrence form.  Taking the `A` row first clusters
the `P`-matching to an `r`-fold pure joining and leaves two differently
moving factors inside every joining coordinate.  It is a weak--weak
pairing, not (3.2) with a fixed reader.

R-467 proves that arbitrary all-two `P,Q` patterns decompose into alternating
even cycles and gives their exact conjugacy-class Gram traces.  Its ordered
limit transfer still contains the full top form of the original `r`-joining;
even disconnected cycle unions do not factor through proper marginals.
There is nevertheless one exact positive transfer which must be credited:
for one common payload `h`, summing **every** labeled graph of a fixed cycle
type gives a conjugacy-class aggregate `mathcal A_lambda(a,b)` satisfying

```text
mathcal A_lambda(a,b)=mathcal A_lambda(b,a).         (5.7)
```

Hence its two Fubini limits agree when taken along the same selected
cofinal copies.  For one individual labeled graph, transpose instead sends
it to the reverse-order limit of the transposed graph.  Arbitrary colors,
functions `f_x`, frozen offsets and R-749 response weights need not be
constant on the whole conjugacy class.  No registered calculation proves
that the actual frozen R-749 weighted sum is exactly a union of the
symmetric aggregates (5.7).  This is the remaining marked-cycle scope;
the complete unmarked common-`h` aggregate itself is already closed.
R-507's singleton-leaf theorem also does not apply termwise, because an
all-two `Q` has no singleton fiber.

Accordingly, after a cylinder/atom boundary is made fixed, the response
ledger still has at least these distinct top sectors:

```text
aligned all-two P=Q
 -> whole-coordinate R-046/WAP;                              PROVED

complete common-h cycle-type conjugacy-class aggregate
 -> symmetric kernel / equal Fubini limits;                  PROVED R467

individual/colored/marked weighted transverse all-two terms
 -> reduce to complete aggregates or commute termwise;       G_cycle-WAP(marked) OPEN

surjective non-all-two, fully split
 -> singleton AH plus reverse-HA graph tail;                 G_PG-HA OPEN.
                                                               (5.8)
```

The first line must not be substituted for the entire all-two sector.

---

## 6. Does `G_atom-cut` imply the fixed-depth first swap?

### 6.1 Strong full-response reading: yes

Fix `d` and the finite retained catalogue.  Suppose every **complete scalar
table** in that catalogue has

```text
H_q(a,b)
 =sum_(nu<=K_(q,d))
   <Phi_(q,nu,a),Psi_(q,nu,b)>+r_q(a,b),             (6.1)
```

where both side families are bounded over the entire cofinal table and the
two relevant iterated limits of every `r_q` exist and equal zero.  Form one
finite Hilbert direct sum over `(q,nu)`.  Its vector families remain bounded
at this fixed depth.  Grothendieck's double-limit criterion commutes the
main terms, and the remainders change neither limit.  R-764 Proposition 1.1
then chooses `b` first and `a` afterwards beyond the complete finite R-730
legality threshold.

If an infinite Hilbert direct sum is used, “bounded” must mean that the
concatenated side vectors have uniformly bounded square-sums.  Coordinatewise
boundedness alone is not enough.

This proof uses no constant uniform in depth.  After depth `d` is frozen,
choose any required error `epsilon_d`, perform the finite direct-sum
argument, and take the row parameters sufficiently late.  At the next depth
all spaces, ranks, constants and thresholds may be replaced.  The argument
does require whole-table boundedness in `(a,b)` at the one frozen depth.

### 6.2 Atom-only reading: no registered implication

Suppose instead that only the map

```text
(a,b)->chi_(gamma,a,b), M_(gamma,a,b), or S_(a,b)  (6.2)
```

has some separated expansion.  The full response also contains translated
payload and top-moment factors.  The primary proves separation only when
the reader of the mixed linear block is fixed.  It gives no theorem saying
that composing an atom-only expansion with every translated top term yields
(6.1).  In particular, the transverse cycle (5.6) survives after the atom
reader is fixed.

Therefore a logically complete narrow handoff must use one of the following
forms.

```text
G_atom-cut(full), explicitly including all cycle and reverse-HA sectors;

or

G_atom-sep + G_cycle-WAP(marked) + G_PG-HA
  + a proved finite tensor-composition lemma.                  (6.3)
```

Without that repair, the phrase “bounded projective/HS expansion of (0.6)”
does not prove `G_first-stage-WAP`.

Finally, even `G_atom-cut(full)` closes only this fixed-depth first swap.
It does not provide the compatible `d(d-1)/2` intermediate history package,
the simultaneous legal-band point, `G_row-release`, or the final theorem.

---

## 7. Checker and manifest audit

The primary manifest matches its report and checker, and the primary checker
passes.  Its finite cyclic calculations correctly test (0.1), the four
corners, and (3.2).  The revised checker also enumerates a second all-two
perfect matching `Q!=P` and guards the distinction between
`G_cycle-WAP` and `G_atom-cut(full)`.  These finite checks validate the
combinatorial warning but, appropriately, do not claim to prove either open
analytic gate.

The independent checker accompanying this audit therefore adds:

1. a collision-free formal-word expansion of the full depth polynomial;
2. every adjacent four-corner dependency count;
3. an exact frozen-weight frame eigenvalue calculation;
4. the cyclic all-two matching (5.4), including `P!=Q`, full transversality,
   one `2r` cycle, and `2r` distinct combined occurrence lines; and
5. scope guards distinguishing `G_atom-cut(full)` from atom-only separation.

The final audited ledger is

```text
depth-d flat polynomial;                                      ACCEPT
adjacent four-corner dependency table;                        ACCEPT
fixed-linear-reader Hilbert separation;                       ACCEPT
frozen-weight positive atom-frame typing;                     ACCEPT

atom multiplier is the unique remaining joint tensor;         REJECTED /
                                                    REMOVED IN REVISION
all-two theta implies aligned P=Q;                             FALSE
atom-only separation -> fixed-depth first swap;                OPEN

complete common-h class aggregate -> equal Fubini limits;      ACCEPT R467
actual marked weighted cycle -> same aggregate or termwise WAP; OPEN

full-response G_atom-cut, including transverse cycle terms
 -> fixed-depth first swap;                                   ACCEPT
                                            conditionally, no depth uniformity

fixed-depth first swap -> full chronology/release/theorem;     NOT PROVED.
```
