# R-909: literal finite blocks can screen the whole Schur redundancy

## 0. Verdict

**THE TOTAL-CORRELATION IDENTITY IS EXACT / EVERY FROZEN TRIPLE IS FORCED
TO HAVE ZERO BLOCK-MI RATE / N-FIRST-ROWS-LATE MIXING GIVES ONLY PAIRWISE
INDEPENDENCE OF THE SIX ROLE BLOCKS / AN EXACT ENTROPIC BLOCK MODEL HAS
ALL THOSE LOWER FACES, THE STRICT SCHUR DEFECT, PERFECT TWO-SIDED
PREDICTION, AND ALL SIGN FOUR-CYCLE IDENTITIES, BUT ONLY `O(1)` BLOCK MI /
A SIGNED SUPERLACUNARY GAP-PACKING LEMMA EXCLUDES THE FRESH-ROW PLUS
`O(1)`-DENSE-INTERVAL COMPRESSION STRATEGY / THE GLOBAL SAME-ONE-`T`
REDUNDANCY-DEFECT INEQUALITY REMAINS OPEN / NO TRIPLE-MIXING THEOREM.**

Work in the strict `s=2` branch frozen and audited in R-904/R-906.  Thus,
after a legal finite-valued channel re-exposure, there are fixed centered
finite-valued readers `phi,psi`, rows

```text
xi_j(t)=d^(-1) phi(T^(a_j+t)x) psi(T^(b_j+t)x),
d=||phi||_2||psi||_2,
```

and `theta in (0,1)` such that every late `i<j<k` has

```text
X_t=xi_i(t),                 Y_t=xi_k(t)-theta xi_j(t),  (0.1)
I(X_0;Y_0)>=gamma>0.                                      (0.2)
```

For a horizon `N` the two output blocks read the six translates of one
fixed finite partition `P=sigma(phi) join sigma(psi)`.  Hence, uniformly
over a moving below-gap triple,

```text
H(X_[0,N),Y_[0,N)) <=6 H(P_[0,N))=o(N).                 (0.3)
```

R-909 asks whether entropy submodularity, copy lemmas, pairwise block
mixing, scalar cycles, or two-sided zero-entropy predictors turn (0.2)
into linear block mutual information.  They do not.  The obstruction can
already be realized by a genuine finite probability law on literal sign
vertices.  Therefore every Shannon inequality, every universal
non-Shannon inequality obtained using copy variables, and every algebraic
sign-cycle identity is compatible with complete temporal screening.

There is also a useful combinatorial closure.  Because the invariant row
gaps `d_j=b_j-a_j` may be thinned to a one-sign ratio-greater-than-three
sequence, varying the row or the Schur triple at each anchor cannot provide
unboundedly many fresh rows while keeping all role evaluations in a fixed
number of dense intervals.  Any remaining entropy proof must use a global
compatibility property of one stationary mixing `Z`-orbit which is absent
from the finite models below; no finite entropy-polymatroid argument alone
can prove the required rate.

---

## 1. The exact redundancy identity and its quantifier warning

For a stationary finite-alphabet pair `(X_t,Y_t)`, put

```text
TC_N(X)=sum_(t<N) H(X_t)-H(X_[0,N)),
TC_N(Y)=sum_(t<N) H(Y_t)-H(Y_[0,N)),
TC_N(X,Y)=sum_(t<N) H(X_t,Y_t)-H((X,Y)_[0,N)).          (1.1)
```

Stationarity and cancellation give the exact identity

```text
I(X_[0,N);Y_[0,N))
 =N I(X_0;Y_0)-TC_N(X)-TC_N(Y)+TC_N(X,Y).               (1.2)
```

Define the temporal redundancy overlap

```text
R_N=TC_N(X)+TC_N(Y)-TC_N(X,Y).                          (1.3)
```

Then `I(X^N;Y^N)=N I(X_0;Y_0)-R_N`.  Nonnegativity of
block mutual information gives only

```text
R_N<=N I(X_0;Y_0).                                      (1.4)
```

It supplies no strict deficit from the upper endpoint.

The order of limits is decisive.  Freeze one late triple `i<j<k`.  Both
output processes in (0.1) are finite factors of the zero-entropy system,
so

```text
H((X,Y)_[0,N))=o_(i,j,k)(N),
I(X_[0,N);Y_[0,N))=o_(i,j,k)(N).                        (1.5)
```

Consequently (1.2) forces

```text
R_N/N -> I(X_0;Y_0)                                     (1.6)
```

for every frozen triple.  Complete asymptotic screening is therefore not
an accidental pathology: on a fixed triple it is forced by zero entropy.
A contradiction can only use the R-904 order

```text
choose N first -> choose a still later triple depending on N.          (1.7)
```

No argument may prove a positive rate for one fixed triple and then send
the rows late.  Such a statement is false under the standing hypothesis.

For the moving triple, R-904 improves (1.5) to the common bound (0.3), but
that is still an upper bound.  The exact missing conclusion is a uniform
strict defect in (1.4): for some `c>0` along a legal moving diagonal,

```text
R_N <= N I(X_0;Y_0)-cN.                                 (1.8)
```

By (1.2), (1.8) is exactly the desired block lower bound
`I(X^N;Y^N)>=cN`; it is not a consequence of the identity itself.

---

## 2. What ordinary mixing legally gives at block scale

Fix `N` before choosing any row.  Each role interval carries one fixed
finite partition, for example

```text
(P_phi)_[a_j,a_j+N),       (P_psi)_[b_j,b_j+N).         (2.1)
```

If two centers separate, ordinary twofold mixing applied to the finitely
many atoms of their two fixed `N`-block partitions makes their joint law
converge in total variation to the product law.  Thus rows can be selected
late enough that **each pair** among the six role blocks in a Schur triple
is as close to product as desired.

This statement uses the legal order

```text
N and an error tolerance fixed first -> row centers sent apart.         (2.2)
```

It asserts neither a mixing rate uniform in `N` nor joint independence of
the six blocks.  Pairwise independence leaves an arbitrary top-order
secret-sharing dependence.  Entropy continuity causes no problem in
(2.2), because the finite alphabets, however large, are frozen before the
rows are selected.

The next construction satisfies the limiting pairwise ledger exactly and
still saturates the redundancy endpoint in (1.4).

---

## 3. Exact finite/block entropy firewall

Fix `m>=3`, a horizon `N>=1`, and `rho in (0,1)`.  Let

```text
S,R_1,...,R_m                                             (3.1)
```

be independent fair signs.  Independently let `B_1,...,B_m` be iid signs
with `E B_l=rho`.  For every `0<=t<N`, define the two role words of row
`l` by

```text
L_l(t)=R_l,                   Z_l(t)=S B_l R_l.          (3.2)
```

Thus every word is constant through the anchor interval.  Its packet is

```text
H_l(t)=L_l(t)Z_l(t)=S B_l.                              (3.3)
```

### 3.1 Exact lower-face and replica ledger

Every role word in

```text
L_1^N,Z_1^N,...,L_m^N,Z_m^N                             (3.4)
```

is a fair two-valued random variable.  Every two distinct role words are
independent.  For example, the common `S` cancels in the only nontrivial
right/right check and

```text
E[Z_l Z_r]=E[B_lB_rR_lR_r]=0,             l!=r.         (3.5)
```

The root word `S^N` is also independent of each individual role word.
Conditional on `S`, the full row pairs `(L_l^N,Z_l^N)` are iid and

```text
P(L_l=r,Z_l=z | S=s)=1/4(1+rho s r z).                  (3.6)
```

Hence this is the exact `s=2` product-proper-face and relative-copy
ledger, not merely an approximate entropy vector.

The packet words are centered, have norm one, and for `l!=r`

```text
E[H_l(t)H_r(t)]=rho^2=:theta in (0,1),
E[H_l(t)|S]=rho S.                                      (3.7)
```

For rows `1,2,3`, set

```text
X_t=H_1(t),                  Y_t=H_3(t)-theta H_2(t).   (3.8)
```

The palettes `{ -1,1 }` and
`{ +/-(1-theta), +/-(1+theta) }` do not depend on `N`, and

```text
Cov(X_t,Y_t)=theta(1-theta)>0.                           (3.9)
```

Thus `I(X_t;Y_t)=:gamma_rho>0` at every anchor.

### 3.2 Complete temporal screening

All variables in (3.8) are constant through `t`.  Therefore

```text
H(X_[0,N))=H(X_0),
H(Y_[0,N))=H(Y_0),
H((X,Y)_[0,N))=H(X_0,Y_0),
I(X_[0,N);Y_[0,N))=gamma_rho.                           (3.10)
```

In particular the mutual information is `O(1)`, not linear.  Moreover

```text
TC_N(X)=(N-1)H(X_0),
TC_N(Y)=(N-1)H(Y_0),
TC_N(X,Y)=(N-1)H(X_0,Y_0),
R_N=(N-1)gamma_rho.                                    (3.11)
```

Equations (1.2) and (3.11) give exactly (3.10).  Each present symbol is
determined by either its one-step past or one-step future, so adding
two-sided zero-entropy predictors does not change the example.

Because (3.1)--(3.8) define an actual finite probability law, its entropy
function is entropic and obeys all Shannon and non-Shannon information
inequalities.  Standard conditionally independent copy variables can be
adjoined to the law.  Hence submodularity, copy-lemma reasoning and the
listed lower-face equalities cannot imply (1.8).

---

## 4. A literal finite sign-field realization and scalar cycles

The preceding abstract role law can be put on the exact six physical
intervals used by one finite Schur block.  Let three rows and `N` be chosen
so that

```text
a_l+[0,N), b_l+[0,N),                 l=1,2,3,          (4.1)
```

are pairwise disjoint.  Define a random sign field `V` on their union by

```text
V_(a_l+t)=R_l,                 V_(b_l+t)=S B_l R_l,
0<=t<N.                                                  (4.2)
```

Give any other finitely requested vertices arbitrary additional sign
values.  Then, with the one fixed sign palette at both endpoints,

```text
V_(a_l+t)V_(b_l+t)=S B_l=H_l(t).                        (4.3)
```

Thus the firewall is locally a literal product of two shifted role
evaluations, not merely a postulated packet variable.  The six complete
interval words in (4.1) are exactly pairwise independent.

For every sign field, define the edge reader

```text
P_q(t)=V_t V_(t+q).                                     (4.4)
```

Then every scalar rectangle satisfies pointwise

```text
P_p(t)P_p(t+q)P_q(t)P_q(t+p)=1.                         (4.5)
```

Consequently all four-edge sign-cycle identities hold in the firewall.
They do not create entropy: uncontrolled cross edges absorb the cycle, and
the selected packet words remain constant.  The more general R-904 cycle
with distinct `phi,psi` likewise is an algebraic identity, but no lower
bound on its new squared or mixed readers follows from the strict Gram.

The scope of this construction is crucial.  The law (4.2) depends on the
chosen horizon and disjoint intervals.  It need not extend, consistently
for all `N`, to the orbit-name law of one shift-invariant mixing scalar
`Z` system.  In particular its constant temporal words are not mixing.
It is therefore **not** a graph counterexample.  It proves only that every
finite entropic ledger and every local product/cycle identity listed above
is insufficient; a successful proof must use global same-one-`T`
compatibility across horizons.

---

## 5. Signed superlacunary gap-packing lemma

Put

```text
d_j=b_j-a_j.                                             (5.1)
```

Full signed separation gives `|d_j|->infinity`.  After passing to a
subsequence, without changing the strict Gram tail, there is one
`sigma in {-1,1}` such that

```text
e_j=sigma d_j>0,                  e_(j+1)>3e_j.          (5.2)
```

The following lemma applies to arbitrary common translations of rows and
does not assume that the original centers are positive or ordered.

### Lemma 5.1 (finite dense-interval packing)

Let

```text
U=union_(r=1)^K J_r                                     (5.3)
```

where every integer interval `J_r` has diameter at most `L`.  Consider row
indices `j` with `e_j>L` for which there is an arbitrary integer anchor
`tau_j` satisfying

```text
a_j+tau_j in U,                  b_j+tau_j in U.         (5.4)
```

Then at most `K^2` distinct row indices can satisfy (5.4).

#### Proof

Translation cancels from the endpoint difference, so

```text
d_j in U-U=union_(r,s) (J_s-J_r).                       (5.5)
```

Multiplication by the fixed sign `sigma` only reflects `U-U`, which is
symmetric.  Every one of the at most `K^2` difference intervals in (5.5)
has diameter at most `2L`.  If `j<k` and both `e_j,e_k>L`, then

```text
e_k-e_j>2e_j>2L.                                        (5.6)
```

Therefore one difference interval contains at most one eligible `e_j`.
This proves the `K^2` bound.  `square`

### Corollary 5.2 (varying triples do not evade fixed interval count)

Fix constants `K,C`.  At horizon `N`, suppose every role evaluation of a
family of moving Schur instances is contained in a union of `K` intervals,
each of diameter at most `CN`, and choose all rows late enough that
`e_j>CN`.  Then only `K^2` row indices and hence at most `K^6` ordered row
triples can occur, regardless of how the common anchor translation varies
from instance to instance.

If all instances are read from one fixed finite partition `P`, the whole
family is measurable with respect to `P` on those `K` intervals and

```text
H(all role evaluations)<=K H(P_[0,CN+1))=o(N).          (5.7)
```

There is a complementary freshness count.  Group the instances by their
at most `K^6` row triples.  For one fixed triple, a chosen endpoint such as
`a_i+tau` lies in `U`.  If the anchors belonging to that triple are
pairwise at distance at least `r_N`, there are at most

```text
K(1+CN/r_N)                                             (5.8)
```

of them.  Across every triple the bound is at most
`K^7(1+CN/r_N)`.  When `r_N->infinity`, this is `o(N)`.  Hence only a
zero-density subfamily can consist of mutually separated translates to
which ordinary mixing can be applied as fresh vector instances; a positive
density must remain densely recycled inside one of finitely many fixed
triple processes.

Thus the proposed maneuver

```text
use a fresh late triple at each anchor to invoke mixing
 +pack every underlying role into O(1) dense intervals for zero entropy
```

cannot work on the legally thinned superlacunary tail.  Fresh row gaps and
finite dense-interval compression are incompatible.  With only finitely
many row triples, dense translated anchors return to the temporal
screening problem of Sections 1 and 3.

Lemma 5.1 does not exclude coverings by a growing number of intervals, nor
does pointwise zero entropy control such a moving sparse union uniformly.
It therefore closes this compression strategy only; it does not prove the
strict graph gate.

---

## 6. Exact surviving graph-origin inequality

For each legal moving triple and horizon, let

```text
D_N=N I(X_0;Y_0)
    -[TC_N(X)+TC_N(Y)-TC_N(X,Y)]
    =I(X_[0,N);Y_[0,N)).                                (6.1)
```

R-904 proves the uniform upper bound `D_N=o(N)`.  Closing the strict branch
requires a theorem using the global origin

```text
X_t=d^(-1)phi(T^(a_i+t))psi(T^(b_i+t)),
Y_t=xi_k(t)-theta xi_j(t),                              (6.2)
```

for two fixed readers of one mixing zero-entropy transformation, with all
signed center separations retained, to force for some legal moving
diagonal

```text
D_N>=cN.                                                (6.3)
```

Equivalently, it must prove the strict redundancy-overlap defect (1.8).
The finite firewall proves that (6.3) cannot follow from:

```text
fixed finite palettes;
pairwise independence of all six N-block roles;
all s=2 product lower faces and any fixed number of relative copies;
uniform positive one-site Schur covariance or mutual information;
zero entropy rate and exact two-sided prediction of the output pair;
entropy submodularity, universal copy-variable inequalities;
literal finite endpoint products and sign four-cycle identities.
```

The additional input must be a genuinely global compatibility inequality
for one stationary mixing orbit across the moving horizons.  Neither that
inequality nor (6.3) is proved here.

The final ledger is

```text
total-correlation identity and fixed-triple screening                 PROVED
N-first/rows-late pairwise role-block mixing scope                    PROVED
exact finite/block lower-face and relative-copy firewall              PROVED
strict packet Gram and positive Schur covariance in the firewall      PROVED
O(1) block MI and exact redundancy saturation                         PROVED
literal finite sign endpoints and every scalar sign four-cycle        PROVED
signed superlacunary K^2 row-packing lemma                             PROVED
fresh-anchor count K^7(1+CN/r_N)=o(N)                                 PROVED
fresh-varying-row plus O(1)-dense-interval strategy                    EXCLUDED

global stationary mixing same-one-T extension of the firewall         ABSENT
graph-origin strict redundancy defect (1.8)/(6.3)                      OPEN
strict centered graph gate G_2                                        OPEN
triple mixing                                                          OPEN
higher gates G_s, s>=3                                                 OPEN
universal multiple mixing                                              OPEN
same-one-T graph counterexample                                        NONE.
```

R-909 therefore narrows the entropy route but does not solve the theorem.
