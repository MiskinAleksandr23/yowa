# R-762: stagewise marked entrance does not force Cartesian release

## 0. Verdict

R-761 removes projective branch fusion from the **rowwise** direct endpoint
route, but it does not remove either release gate in R-755.  Even if one
actual legal row at each selected depth supplies the normalized marked
all-common scalar required by R-757/R-760F, source adaptation and positivity
only put positive mass on the protected all-common Gram diagonal.  They do
not spread that mass to the pair node and do not make the subsequent
ket/bra edge sums coherent.

There is a sharp fixed-mark, fixed-payload conditional-source stress for
this exact stopping point.  It has all of the following properties on one
nested family of finite address sets:

```text
one bounded source mark, unchanged at every size;
one rank-one rolewise pair payload, unchanged at every size;
arbitrarily many protected arms, iid conditional on the marked source;
uniform product one-arm law and exact proper role faces;
positive normalized marked all-common scalar;
positive normalized unmarked all-common diagonal trace;
lambda_k=1 at every diagonal release;
kappa_j=1 at every pair split;
vanishing full-Cartesian source norm and zero CI sector.
```

Thus the stronger marked entrance premise does not imply either missing
square-root gain by a soft conditional-independence, PSD, or atom-feature
argument.  The fixed mark detects the **quadratic energy** of mutually
orthogonal source directions.  It has no linear response to those
directions and supplies no lower bound for their coherent sum.

The exact finite-atom relation confirms the mismatch.  If a label
sigma-field `L` is contained in the protected directing source `C`, then
the endpoint atom feature of a protected source vector `h` is merely its
orthogonal projection `P_L h`.  Consequently

```text
P_L z_(alpha,e)
 =sum_(a_1,...,a_j) P_L h_(a_1,...,a_j,e,alpha).    (0.1)
```

This is an exact sum rule, but in the wrong direction for a lower frame:
`P_L` is a contraction.  A positive marked diagonal quadratic form need
not give a nonzero vector in the mark-atom projection, much less a
`sqrt(M)` coherent release.  The stress below makes the projection onto
the fixed mark identically zero while its normalized marked quadratic
trace stays positive.

The minimal remaining rowwise statement is therefore a **same-row
cumulative release lemma**.  Along the actual stagewise rows selected for
one fixed ordered hierarchy, it must give

```text
liminf_n
 product_(k<t-1)[lambda_(n,k)/sqrt(M_n)]
 product_(j<t)  [kappa_(n,j)/sqrt(M_n)] >0.         (0.2)
```

No prefix agreement between different selected depths is needed.  The
compiler, mark, payload, chronology, and growing determining catalogue do
have to be the actual ones on each individual row, and the constant in
(0.2) has to be uniform along the selected stages.  Equivalently, one may
construct a uniformly bounded same-row reader for the full Cartesian
protected flat.

The construction below is a probability/source implication stress.  It is
not asserted to be a separated off-diagonal recursive graph hierarchy of
one transformation.  Its stationary Bernoulli marginal mixes of all
orders.  Therefore it is neither a multiple-mixing counterexample nor a
proof that an origin-specific one-`T` spreading lemma is false.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. The exact typed handoff at `pi_all`

Fix a completed protected arm space `Y`, its marked directing source
`C`, and the conditional-expectation square root

```text
Q:L2(Y)->L2(C),          QX=E[X|C].                 (1.1)
```

For a role-edge tuple `bold e`, write

```text
h_(bold e)=Q v_(bold e).                            (1.2)
```

If the actual same-row marked all-common response is

```text
S_M=M^(-1/2)sum_(e in E)
    Re E[m X_e(Y^0) conjugate(Y_e(Y^1))]>=tau>0,    (1.3)
```

where `m in L_infinity(C)` and the two arms are iid conditional on `C`,
then

```text
S_M=M^(-1/2)sum_e
    Re E[m (QX_e) conjugate(QY_e)].                 (1.4)
```

R-757 Proposition 2.3 polarizes (1.4) inside one protected Gram and gives
a positive normalized all-common diagonal trace.  Under the actual JOINT
tag of R-760F this closes the covariance/source part of
`G_PSD-identification` **provided that** the R-753 stagewise scalar is
indeed the same typed scalar (1.3).  A general positive bilinear R-753
coefficient cannot silently be renamed as (1.3).

After this entrance, put

```text
A_k=sum_(e_1,...,e_k,e)
    ||h_(e_1,...,e_k,e,...,e)||^2,
lambda_k=A_(k+1)/A_k,             0<=k<t-1.        (1.5)
```

At the later R-754 split `j`, with

```text
z_(alpha,e)=sum_(a_1,...,a_j)
             h_(a_1,...,a_j,e,alpha),
A_j^split=sum_alpha,e ||z_(alpha,e)||^2,
C_j^split=sum_alpha ||sum_e z_(alpha,e)||^2,
kappa_j=C_j^split/A_j^split,                        (1.6)
```

the exact normalized ledger is

```text
Q_pair/Q_all
 =product_(k<t-1)[lambda_k/sqrt(M)],

Q_disc/Q_pair
 =product_(j<t)[kappa_j/sqrt(M)].                   (1.7)
```

Positivity proves only `lambda_k>=1` and `0<=kappa_j<=M`.  The next
sections show that even the fixed marked premise (1.3) permits equality
`lambda_k=kappa_j=1` everywhere.

### 1.1 Endpoint atoms are projections of source vectors

Let `L=sigma(B_gamma:gamma in Gamma)` be a finite label field contained
in `C`, with `p_gamma=P(B_gamma)>0`.  The usual atom feature of `X` is

```text
feat_L(X)
 =(sqrt(p_gamma) E[X|B_gamma])_(gamma in Gamma).    (1.8)
```

The coordinate map in (1.8) is an isometry from the atom-constant
subspace of `L2(C)` to `ell2(Gamma)`.  By the tower property,

```text
E[X|L]=E[QX|L]=P_L(QX).                             (1.9)
```

Hence the R-749/R-750 factorization `A=CJ`, `C^*C=P_L` says exactly that
the endpoint atom column is the coordinate copy of `P_L h`.  Applying
(1.9) term by term to (1.6) proves (0.1).

What follows is only

```text
sum_(alpha,e)||P_L z_(alpha,e)||^2
 <=sum_(alpha,e)||z_(alpha,e)||^2.                 (1.10)
```

There is no reverse inequality unless a new lower-frame hypothesis is
proved.  Moreover, the marked entrance (1.4) controls a quadratic form
such as

```text
sum_e <h_(e,...,e), M_m h_(e,...,e)>,              (1.11)
```

whereas `C_j^split` contains the linear coherent sums
`sum_e z_(alpha,e)`.  Equations (1.9)--(1.11) contain no identity that
converts one quantity into the other.

---

## 2. A fixed marked conditional source

Fix `t>=2`, constants

```text
0<rho_-<rho_+<1,                                   (2.1)
```

and an infinite source consisting of independent fair signs

```text
m, B_1,B_2,... in {-1,1}.                          (2.2)
```

Put `rho_m=rho_+` when `m=1` and `rho_m=rho_-` when
`m=-1`.  Define

```text
c=E rho_m^2=(rho_+^2+rho_-^2)/2,
a=E[m rho_m^2]=(rho_+^2-rho_-^2)/2>0.              (2.3)
```

One protected arm has sign coordinates

```text
z_(i,u) in {-1,1},       i in [t], u in N.         (2.4)
```

For the matching block `e_j={2j-1,2j}`, set

```text
V_j=product_(i=1)^t z_(i,2j-1)z_(i,2j).            (2.5)
```

Conditional on the source `(m,(B_j))`, take different blocks independent
and give block `j` the density

```text
2^(-2t)[1+rho_m B_j V_j]                           (2.6)
```

relative to counting measure on its `2t` signs.  This is a probability
because `|rho_m|<1`.  Take arbitrarily many complete arms iid conditional
on the same source.

Average (2.6) over the fair `B_j`: every complete arm becomes an iid fair
sign array and is independent of `m`.  Conditional on the whole source,
every block marginal omitting at least one of its `2t` coordinates is
already uniform, because summing the missing sign kills `V_j`.  It follows
that all proper role faces have the required product law, including in the
two-arm relative square.

Use, in every role and at every size, the same fixed pair payload

```text
xi(x,y)=xy.                                        (2.7)
```

At address size `N=2L`, let

```text
E_N=binom([N],2),       M=|E_N|=L(2L-1),           (2.8)
v_(bold e)=product_(i=1)^t product_(u in e_i)z_(i,u),
bold e=(e_1,...,e_t) in E_N^t.                     (2.9)
```

Both the source mark `m` and the payload (2.7) are literally fixed as
`L` grows.

### Proposition 2.1 (exact conditional source vectors)

For the conditional expectation `Q_N` onto the source,

```text
Q_N v_(bold e)=
 rho_m B_j,  if e_1=...=e_t=e_j for some j<=L,
 0,          otherwise.                            (2.10)
```

#### Proof

In one block, the only nonconstant Walsh character with nonzero mean under
(2.6) is the full parity `V_j`, whose mean is `rho_m B_j`.  A character
from (2.9) contains exactly two coordinates in every role.  To be a
product of full block parities it must therefore contain exactly one
block, and it must contain that same two-point matching edge in every
role.  This is precisely the first case of (2.10).  QED.

---

## 3. Exact failure of both release gains

For the two conditionally iid protected arms, choose

```text
X_e=Y_e=v_(e,...,e).                                (3.1)
```

The fixed source mark gives

```text
S_N
 =M^(-1/2)sum_(e in E_N) E[m |Q_Nv_(e,...,e)|^2]
 =a L/sqrt(M)
 ->a/sqrt(2)>0.                                    (3.2)
```

Thus this model satisfies the stronger marked all-common entrance premise
which the R-760F selector deliberately did not satisfy.  Its unmarked
trace is likewise

```text
A_0=Lc,
A_0/sqrt(M)->c/sqrt(2)>0.                           (3.3)
```

### 3.1 Diagonal releases

In every sum (1.5), formula (2.10) leaves only the `L` tuples whose role
edges are all one matching edge.  Therefore

```text
A_0=A_1=...=A_(t-1)=Lc,
lambda_k=1,                   0<=k<t-1.             (3.4)
```

The normalized all-common trace in (3.3) consequently loses the full
factor `M^(-(t-1)/2)` before reaching the pair node.

### 3.2 Pair splits

Fix `j<t` in (1.6).  For each fixed pair `(alpha,e)`, at most one summand
in the prefix sum defining `z_(alpha,e)` survives: all released prefix
edges, `e`, and every edge in `alpha` must equal one matching edge `e_l`.
Hence every nonzero `z_(alpha,e)` is the single vector `rho_m B_l`.

When `alpha` is nonempty, its value fixes `l`, so at most one edge label
`e` is nonzero in that tail.  At the final split `j=t-1`, however, the tail
is empty and all `L` matching labels are simultaneously nonzero:

```text
z_(empty,e_l)=rho_m B_l,              l<=L.         (3.5a)
```

These `L` source vectors are pairwise orthogonal, since for `l!=r`

```text
E[rho_m^2 B_l B_r]=0.                               (3.5b)
```

Thus the norm square of their sum is still the sum of their norm squares.
In both the nonempty-tail and final empty-tail cases it follows exactly
that

```text
A_j^split=C_j^split=Lc,
kappa_j=1,                         0<=j<t.          (3.5)
```

Thus every normalized pair split loses another factor `M^(-1/2)`.

### 3.3 The full flat and collision endpoint

For the unit full-Cartesian flat

```text
u_N=M^(-t/2)sum_(bold e in E_N^t)v_(bold e),        (3.6)
```

equation (2.10) gives

```text
Q_Nu_N=M^(-t/2)sum_(j<=L)rho_m B_j,
||Q_Nu_N||_2^2=Lc/M^t ->0.                          (3.7)
```

Every surviving tuple repeats the same two endpoints in all `t` roles.
For `t>=2` the internally injective arm sector, and hence the CI sector,
is exactly zero.

### 3.4 Why the same mark cannot be recycled as a linear reader

For every `j`, independence and centering of `B_j` give

```text
<m,rho_m B_j>=0,                                   (3.8)
```

even though

```text
E[m |rho_m B_j|^2]=a>0.                            (3.9)
```

In particular, for `L=sigma(m)`, the atom projection in (1.9) satisfies

```text
P_L(rho_m B_j)=0                                   (3.10)
```

for every edge while the normalized sum of (3.9) stays positive by
(3.2).  Enlarging the label field to reveal the `B_j` recovers the
orthogonal vectors but still gives (3.5), not coherence.

The adapted-reader inequality of R-755 is sharp here.  Taking the diagonal
reader equal to the unique surviving vector in each tail gives

```text
R_y=A_j^split=Y=Lc,
R_y^2/[sqrt(M) A_j^split Y]=1/sqrt(M)
 =kappa_j/sqrt(M).                                 (3.11)
```

Thus the inherited data meet the reader inequality with equality at the
losing scale.  What is missing is precisely a new lower frame, not a more
careful use of Cauchy--Schwarz.

---

## 4. What the stress does and does not rule out

The family is nested in `L`, its mark and payload do not move, its arm
marginal is product, and its marked protected extension is literal.  It
therefore blocks the following soft implication:

```text
fixed previsible mark
+ conditional-iid protected source
+ exact proper faces
+ fixed finite-projective payload
+ positive normalized marked all-common scalar
 -> diagonal spread or pair coherence.             (4.1)
```

It is not an actual separated graph hierarchy.  One can attach iid time
copies and make the probability model stationary, but that does not prove
that its protected joining is generated by the prescribed off-diagonal
powers of one transformation.  In fact its Bernoulli one-arm marginal
mixes of all orders.  Accordingly (4.1) leaves exactly one possible source
of a positive theorem: an identity or lower bound special to the actual
same-`T` graph chronology before collision deletion.

The obstruction is stronger than the identity-Gram stress in one relevant
sense and weaker in another.  It is stronger because it carries one fixed
source mark with the critical marked response (3.2).  It is narrower
because it deliberately locks even the diagonal releases (`lambda=1`),
whereas the identity Gram spreads diagonal mass but has `kappa=1`.  The two
examples isolate the two independent square-root demands in (1.7).

---

## 5. Minimal stagewise handoff

Let `p_n` be actual pointwise-legal rows at depths `d_n` as in R-761,
approximating the same fixed ordered hierarchy through cofinal tails and a
growing determining catalogue.  Suppose the mark, fixed payload, protected
compiler, and scalar on each `p_n` have the JOINT typing of Section 1, and
suppose the normalized marked entrance is uniformly positive.

Define on that **same row**

```text
D_n=product_(k<t-1)[lambda_(n,k)/sqrt(M_n)],
K_n=product_(j<t)  [kappa_(n,j)/sqrt(M_n)].         (5.1)
```

### `G_row-release` (weakest scalar form)

There are cofinally many such actual rows for which

```text
liminf_n D_n K_n>0.                                (5.2)
```

Together with the positive protected all-common entrance, (1.7) makes
(5.2) exactly the scalar condition needed to retain a positive discrete
coefficient.  It allows compensation between individual releases and
therefore imposes no unnecessarily strong local lower bound.

If R-761 is used to select a row only from positivity of the current
marked scalar, a convenient compiler theorem must be uniform: for every
admissible stagewise row with scalar at least `c_0`, give

```text
D_nK_n>=Phi(c_0)>0,                                 (5.3)
```

with `Phi` independent of depth and of the row.  Alternatively, the legal
moment transport must select the scalar and (5.2) jointly.  Separate
maximum selections cannot be combined after the fact.

A local sufficient version retains R-755 readers.  At every pair split
produce a legally inherited same-row family `y_(n,j,alpha)` such that

```text
R_(n,j)^2
 >=c_(n,j) sqrt(M_n) A_(n,j)Y_(n,j),
inf_n product_(j<t)c_(n,j)>0,                       (5.4)
```

and prove the analogous cumulative diagonal-spread lower bound for `D_n`.
The readers must be available from the same mark and chronology before
collision deletion.  No compatibility of the rows `p_n` across different
depths occurs in (5.2)--(5.4).

The corrected route ledger is therefore

```text
stagewise actual DER scalar with exact JOINT marked-source typing
 -> protected positive normalized all-common trace;             PROVED
                                                               conditionally

that trace on the same actual row
 -> cumulative diagonal release D_n;                            OPEN

pair-node trace on the same actual row
 -> cumulative coherent release K_n;                            OPEN

D_n K_n bounded below + registered collision retention
 -> positive CI endpoint contradiction;                         PROVED
                                                               conditionally.
```

In simple words: after legal stagewise selection, the one remaining
substantive task on this route is to prove that the actual one-`T` graph
compiler cannot keep the marked energy locked on isolated common edges.
It must force that energy to spread and add coherently across roughly
square-root-many new edge directions at every cumulative release.
