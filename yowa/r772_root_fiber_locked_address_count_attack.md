# R-772: root-fiber locked address count and the protected-normalization firewall

## 0. Verdict

There is an exact address count behind the R-771 root-lock alternative, but
it does **not** close that alternative.

Keep two arities distinct.  Let `r` be the number of `P` blocks in the
transverse `2r`-occurrence cycle, and let `b` be the alphabet size of the
old R-730 hierarchy word.  At one hierarchy level an occurrence-digit
pattern is an element of `[b]^(2r)`.  With the inserted `00` occurrence and
its `10` `P`-mate fixed, the level is root-neutral and remote-active exactly
when

```text
the two root-pair digits agree,
and at least one remote P-pair has unequal digits.       (0.1)
```

The number of such patterns and of their complement are

```text
F_(b,r)=b^(2r-1)-b^r,
L_(b,r)=b^(2r)-b^(2r-1)+b^r.                       (0.2)
```

Thus the proportion of depth-`d` patterns with no free level is

```text
theta_(b,r)^d,
theta_(b,r)=1-1/b+b^(-r)<1.                        (0.3)
```

After imposing that every one of the `r` physical word pairs is a nonloop,
the exact count is an inclusion--exclusion sum given in (3.5).  In
particular the same locked proportion is at most

```text
theta_(b,r)^d/(1-b^(-d))^r ->0.                    (0.4)
```

This proves a genuine conditional result.  In the completed R-519
pair-address Hilbert space, where the Cartesian address vectors are
orthonormal, the locked part of the **unit full Cartesian flat** has norm
`o(1)`.  Every contraction and every uniformly bounded reader therefore
kill that linear locked flat.

The R-749/DER entrance is not that object.  Its off-word scalar first
becomes an all-common **quadratic trace** with normalization `M^(-1/2)`,
where

```text
N=b^d,                 M=binom(N,2).                (0.5)
```

A matching contains `floor(N/2) asymp sqrt(M)` edges.  The R-762 fixed-mark
selector can put order-one diagonal energy on the all-common tuples

```text
(e,...,e),             e in one matching,          (0.6)
```

and zero elsewhere.  Every tuple in (0.6) is fully no-free: when the two
digits of `e` agree, all remote pairs agree as well; when they differ, the
root pair moves.  Nevertheless

```text
M^(-1/2) sum_(e in matching) 1 ->1/sqrt(2),         (0.7)
```

while the corresponding Cartesian-flat square is

```text
floor(N/2)/M^r ->0.                                 (0.8)
```

Hence the count kills the locked sector only **after** the missing transfer
to the Cartesian linear flat.  It does not kill the actual protected
all-common trace before release.  Claiming otherwise interchanges the
R-749 `N^(-1)` off-word normalization, the R-753 `M^(-1/2)` all-common
normalization, and the R-519 `M^(-r/2)` Cartesian normalization.

There is also an exact weighted trichotomy.  A positive critical root-fiber
mass must produce at least one of

```text
repeated histories in a common root fiber;
a critical self-diagonal/atomic matching sector;
at least a critical number of distinct moving root fibers.    (0.9)
```

The second alternative is real and is attained by R-762.  Therefore a
two-way assertion saying "many common-root tails or one heavy collision
fiber" is false at the protected normalization.  A successful origin
lemma must additionally eliminate or release the matching-scale atomic
sector, or turn the many-root alternative into a fixed-feature spray.

On the free side, response retention is automatic in one important ordered
situation.  If the free coordinate occurs before one common suffix in the
same frozen R-767 response array, the original-chart values satisfy
`Re A_j>=c`, the exact transpose is `A_j-R_j=Delta_j`, and common-root
Bessel gives `sum_j|Delta_j|^2<=C`, then

```text
#{j:Re R_j<c/2}<=4C/c^2.                            (0.10)
```

Thus almost every member of that packet retains response.  The count does
not construct the required common-suffix positive array: it classifies
address terms, while positivity and R-730 chronology belong to the ordered
physical scalar.  The remaining obstruction is therefore more precise: a
genuinely no-free address sector, a free digit which cannot be placed in
the ordered common-suffix chart, or the critical matching trace.

The exact ledger is

```text
one hierarchy digit pattern
 -> root-neutral/remote-active count (0.2);                   PROVED

no free level through depth d
 -> exponential raw flat proportion (0.3)--(0.4);            PROVED

R519 address isometry + contraction + bounded linear reader
 -> locked full Cartesian flat is o(1);                       PROVED

R749/DER positive all-common trace
 -> positive full Cartesian linear reader;                    NO ARROW
                                                        G_row-release

raw locked-address rarity
 -> decay of the protected all-common trace;                  FALSE
                                                        R762 matching stress

ordered common-suffix free packet + positive original chart
 -> response retention on all but O(1) branches;               PROVED

root lock
 -> common-root Bessel packet or one heavy root fiber;        FALSE
                                                        critical atomic third case

literal one-T graph origin
 -> exclusion/release of the critical atomic case;            OPEN.
```

No nonproduct graph cluster, graph counterexample, or proof of universal
multiple mixing is constructed.

---

## 1. Typed occurrence-digit model

Use the canonical transverse cycle

```text
(P_i,Q_i),             (P_i,Q_(i-1)),        i mod r. (1.1)
```

Choose

```text
x_*=(P_1,Q_0)          the inserted 00 occurrence,
y  =(P_1,Q_1)          its 10 P-mate.               (1.2)
```

This is the R-767/R-771 orientation.  Deleting `x_*` only for bookkeeping
leaves the remote path, but no occurrence is deleted from the physical
coefficient.

Let the old hierarchy word space be

```text
W_d=[b]^d,             N=|W_d|=b^d.                (1.3)
```

An address assignment gives one word `w_x in W_d` to every occurrence
`x` of (1.1).  At level `ell` write

```text
c_ell(x)=w_x(ell) in [b].                           (1.4)
```

When the ordinary row parameter `m_ell` varies, that occurrence receives
the time contribution `p_(c_ell(x))(m_ell)`.  R-730 pairwise separation
gives

```text
c_ell(u)=c_ell(v)
 -> p_(c_ell(u))(m)-p_(c_ell(v))(m)=0,

c_ell(u)!=c_ell(v)
 -> |p_(c_ell(u))(m)-p_(c_ell(v))(m)| ->infinity.  (1.5)
```

Consequently a level is a **combinatorial free candidate** precisely when
(0.1) holds.  Equality of the root digits makes the level contribution to
the `00 -> 10` reader a common gauge, while an unequal remote `P` pair
creates an escaping remote edge.

This is only an address candidate.  R-730 may confine an earlier scale to
a finite legality band after later scales have been frozen, and R-749
response may fail to survive on different values of the scale.  R-767
allows one common boundary-null quantizer for any already prescribed finite
family, but does not create a positive-density response family.  Thus
(1.5) does not by itself prove the R-771 free-packet premise.

The symbols `b` and `r` must not be identified.  R-766 distinguishes the
old word alphabet from the new replica-role/cycle alphabet.  Every count
below uses `b` for old words and `r` only for the number of cycle pairs.

---

## 2. Exact one-level and depth counts

### Proposition 2.1 (one-level free and locked counts)

Among all `b^(2r)` digit assignments on (1.1), the number satisfying (0.1)
is

```text
F_(b,r)=b^(2r-1)-b^r.                               (2.1)
```

The no-free complement has size

```text
L_(b,r)=b^(2r)-b^(2r-1)+b^r.                       (2.2)
```

#### Proof

First require `c(x_*)=c(y)`.  There are `b` choices for that common digit
and `b^(2r-2)` unrestricted choices on the remote occurrences, giving
`b^(2r-1)` patterns.  The remote-active condition fails exactly when the
two digits in each of the `r-1` remote `P` pairs agree.  There are then
`b` choices independently for every `P` pair, hence `b^r` patterns.
Subtracting proves (2.1), and subtracting once more from `b^(2r)` proves
(2.2).  QED.

The no-free set has the disjoint decomposition

```text
C: root digits unequal,      |C|=(b-1)b^(2r-1),
D: root digits equal and every remote P pair equal,
                              |D|=b^r.              (2.3)
```

At depth `d`, different digit levels are Cartesian coordinates.  Hence

```text
|Lambda_d|=L_(b,r)^d,
|Lambda_d|/|W_d|^(2r)=theta_(b,r)^d,               (2.4)
```

with `theta_(b,r)` as in (0.3).  Since `r>=2` and `b>=2`, one has
`b^(-r)<b^(-1)`, so `theta_(b,r)<1`.

There is a useful Hamming refinement.  If exactly `k` levels have unequal
root digits, their number is

```text
binom(d,k)[(b-1)b^(2r-1)]^k[b^r]^(d-k).            (2.5)
```

Summing (2.5) is exactly the binomial expansion of (2.4).  In particular,
the root words are equal only in the `k=0` sector, of size

```text
(b^r)^d=N^r.                                       (2.6)
```

In the pair-entry subcatalogue where this distinguished `P` pair is
literally the R-749 off-word pair `(u,w)`, the condition `u!=w` excludes
that sector.  Thus the number of no-free patterns with distinct root words
is

```text
L_(b,r)^d-b^(rd).                                  (2.7)
```

For a general polynomial root-cycle summand, identifying `x_*,y` with the
outer R-749 off-word pair is an additional typing statement.  Without that
tag, the `k=0` sector remains in its inherited equality/collision partition
and must not be deleted by (2.7).

The important conclusion is not merely that most uniform addresses have a
free candidate.  Equation (2.5) identifies the remaining addresses: at
every level either the root reader moves, or all physical pair digits at
that level are internally diagonal.  This is the exact address form of the
root-lock alternative.

### Proposition 2.2 (ordered-chart retention is automatic)

Fix one finite R-767 hard-atom surrogate and one hierarchy coordinate which
is free in the sense of (0.1).  Suppose one can choose `M` late values of
that coordinate and one common later suffix so that, on the same frozen
physical response array,

```text
Re A_j>=c>0,                 1<=j<=M,              (2.8)
A_j-R_j=Delta_j,                                    (2.9)
sum_(j<=M)|Delta_j|^2<=C,                           (2.10)
```

where `C` is independent of `M`.  Then

```text
#{j:Re R_j<c/2}<=4C/c^2.                            (2.11)
```

In particular the retained proportion tends to one as `M->infinity`.

#### Proof

If `Re R_j<c/2`, equations (2.8)--(2.9) give

```text
Re Delta_j=Re(A_j-R_j)>c/2,
```

and hence `|Delta_j|^2>c^2/4`.  Summing over all bad indices and applying
(2.10) proves (2.11).  QED.

The estimate (2.10) is exactly what the R-771 common-root path Bessel bound
supplies when the root pair is fixed across the packet.  R-767 permits the
same hard quantizer to be frozen for the prescribed finite family.  Thus
no additional positive-density hypothesis is needed **after** (2.8)--(2.10)
have been realized on one ordered common-suffix array.

This proposition does not follow from the count.  A digit pattern says
which occurrence times react to a level; it says neither that `M` legal
values fit before one suffix nor that the positive original-chart scalar
(2.8) survives on that address subcatalogue.  In particular, positivity of
the sum over all address terms cannot be assigned termwise through a signed
polynomial expansion.

---

## 3. Exact nonloop count for the R-519 pair space

R-519 uses unordered nonloop edges, whereas Section 2 allowed loops in the
remote pairs.  The nonloop restriction can be counted exactly.

Temporarily orient the `r` physical pairs and write

```text
(u_i,v_i) in W_d^2,              0<=i<r,           (3.1)
```

with `i=0` the distinguished root pair.  Require `u_i!=v_i` for every
`i`.  For `0<=k<=r-1`, force a specified set of `k` remote pairs to be
loops.  If the root pair is not forced to be a loop, the number of
one-level no-free assignments compatible with those equalities is

```text
B_k=(b-1)b^(2r-1-k)+b^r.                           (3.2)
```

Indeed, when the root digits differ, each forced remote pair costs one
free digit, giving the first term.  When the root digits agree, no-freedom
forces every remote pair to agree, giving `b^r` regardless of `k`.

If the root pair itself is forced to be a loop, no-freedom again forces all
remote pairs to be digitwise loops and the count is `b^r` at every level.
In inclusion--exclusion the total of all subsets containing the root is

```text
-b^(rd) sum_(k=0)^(r-1)(-1)^k binom(r-1,k)=0.      (3.3)
```

Therefore the exact number of **oriented** locked nonloop pair tuples is

```text
A_(d,b,r)^or
 =sum_(k=0)^(r-1)(-1)^k binom(r-1,k) B_k^d.        (3.4)
```

The condition uses only equality or inequality inside each pair, so it is
invariant under independently reversing all `r` pairs.  Hence the unordered
count is

```text
A_(d,b,r)=2^(-r) A_(d,b,r)^or.                     (3.5)
```

With

```text
M=binom(N,2),
phi_(d,b,r)=A_(d,b,r)/M^r
             =A_(d,b,r)^or/[N(N-1)]^r,             (3.6)
```

one has the simple bound

```text
0<=phi_(d,b,r)
 <=L_(b,r)^d/[b^(2rd)(1-b^(-d))^r]
 =theta_(b,r)^d/(1-b^(-d))^r ->0.                 (3.7)
```

The exact formula (3.4) is useful for auditing equality masks; the upper
bound (3.7) is the only estimate needed below.

### Lemma 3.1 (locked Cartesian flat is null)

Let `(v_bold_e)_(bold e in E^r)` be the orthonormal protected R-519
pair-address family, and let `Lambda_d^E` be the locked subset counted by
(3.5).  Put

```text
u_lock=M^(-r/2)sum_(bold e in Lambda_d^E)v_bold_e. (3.8)
```

Then

```text
||u_lock||_2^2=phi_(d,b,r)->0.                     (3.9)
```

For every contraction `K_d` and every reader with `||y_d||<=B`,

```text
|<y_d,K_du_lock>|
 <=B sqrt(phi_(d,b,r))->0.                         (3.10)
```

#### Proof

Orthogonality makes the square norm in (3.9) equal to the number of retained
basis vectors times `M^(-r)`.  Equation (3.7) gives decay.  Contractivity
and Cauchy--Schwarz give (3.10).  QED.

This is a real positive theorem, but its typing is strict.  It applies only
after the physical coefficient has been identified with a bounded reader
of the linear Cartesian subflat (3.8).  It cannot be applied directly to a
marked quadratic all-common trace.

---

## 4. R-749 and R-753 normalization audit

Let `B=(B(u,v))` be the actual finite word kernel and let
`e_N=N^(-1/2)1`.  R-753 gives

```text
E_N
 =Re<e_N,Be_N>-N^(-1)sum_u Re B(u,u)
 =N^(-1)sum_(u!=v)Re B(u,v).                       (4.1)
```

For an unordered edge `e={u,v}`, put

```text
gamma_e=1/2 Re[B(u,v)+B(v,u)].                     (4.2)
```

Then exactly

```text
E_N=(2/N)sum_e gamma_e
   =[2sqrt(M)/N] Q_all,
Q_all=M^(-1/2)sum_e gamma_e,                       (4.3)

[2sqrt(M)/N]^2=2(N-1)/N.                          (4.4)
```

Thus an order-one R-749 off-word scalar is an order-one R-753 normalized
all-common scalar.  It need not occupy a positive fraction of the `M`
edges.  If `S` is a matching of size

```text
J=floor(N/2)                                        (4.5)
```

and `gamma_e=1_S(e)`, then

```text
E_N=2J/N ->1,
Q_all=J/sqrt(M) ->1/sqrt(2),
J/M ->0.                                           (4.6)
```

This is the first normalization firewall: `N^(-1)` in (4.1) is already of
the same scale as `M^(-1/2)`, because `sqrt(M) asymp N`.

The R-519 Cartesian pair flat with `r` pair roles is instead

```text
u=M^(-r/2)sum_(e_1,...,e_r in E)v_(e_1,...,e_r).   (4.7)
```

Passing from the all-common diagonal `(e,...,e)` to (4.7) requires `r-1`
independent edge releases and the cumulative raw compensation
`M^((r-1)/2)`, exactly the R-753/R-762 split ledger.  Address rarity cannot
supply those square roots.

---

## 5. The locked matching sector survives the protected trace

Every all-common tuple

```text
(e,...,e) in E^r                                  (5.1)
```

is no-free at every hierarchy level.  To see this, choose either orientation
`e=(u,v)`.  At a level where `u_ell=v_ell`, every role pair in (5.1) has
equal digits.  At a level where `u_ell!=v_ell`, the distinguished root pair
has unequal digits.  In neither case does (0.1) hold.

Now take the exact R-762 fixed-mark selector on a matching `S`, with
orthogonal source signs, so that schematically

```text
K v_(e_1,...,e_r)
 =h_e,       e_1=...=e_r=e in S,
 =0,         otherwise,

||h_e||_2^2=c,              <h_e,h_f>=0 for e!=f. (5.2)
```

Its protected all-common trace is

```text
A_all=sum_e ||K v_(e,...,e)||_2^2=cJ,
M^(-1/2)A_all ->c/sqrt(2).                         (5.3)
```

But its full Cartesian response is

```text
Ku=M^(-r/2)sum_(e in S)h_e,
||Ku||_2^2=cJ/M^r ->0.                             (5.4)
```

At every diagonal release the same `J` tuples survive, so the R-762 ratios
are

```text
lambda_0=...=lambda_(r-2)=1,
Q_pair/Q_all=M^(-(r-1)/2).                         (5.5)
```

The later coherent split ratios can likewise all equal one, and the
complete-injective sector is zero.  Equations (5.3)--(5.5) exactly reconcile
the apparent conflict with Lemma 3.1: the lemma kills (5.4), not the
quadratic trace (5.3).

The R-762 construction has a fixed mark and fixed vertex-pair payload and
can be made stationary with proper faces, but it is not an off-diagonal
graph hierarchy of the required one transformation.  It is therefore an
implication stress, not a counterexample.  It nevertheless proves that no
argument using only address count, positivity, conditional expectation, or
proper faces can replace `G_row-release`.

---

## 6. A weighted root-fiber trichotomy

The critical matching case can be isolated without a model.

Let `mathcal H` be a finite marked-history set, let

```text
Root:mathcal H ->E                                  (6.1)
```

record the full typed root edge, and let `a_h>=0` be protected diagonal
response weights.  Define

```text
A=sum_h a_h,
A_e=sum_(Root(h)=e)a_h,
D=sum_h a_h^2,
C_off=sum_e sum_(h!=k, Root(h)=Root(k)=e)a_h a_k,
s=#{e:A_e>0}.                                      (6.2)
```

Here `D` is the self-diagonal/atomic part and `C_off` is the distinct-history
common-root collision part.  The exact identity and Cauchy--Schwarz bound are

```text
D+C_off=sum_e A_e^2 >=A^2/s.                       (6.3)
```

### Proposition 6.1 (critical-scale trichotomy)

Assume

```text
A/sqrt(M)>=tau>0.                                  (6.4)
```

For every `eta>0`, at least one of the following holds:

```text
C_off/sqrt(M)>=eta;                                (repeated-root collision)
D/sqrt(M)>=eta;                                    (critical atomic sector)
s/sqrt(M)>=tau^2/(2eta).                           (many moving roots) (6.5)
```

#### Proof

If the first two alternatives fail, (6.3) gives

```text
A^2/s <=D+C_off<2eta sqrt(M).
```

Using `A^2>=tau^2M` and rearranging gives the third line of (6.5).  QED.

For the matching selector, take one history of weight one over each
`e in S`.  Then

```text
A=D=s=J,          C_off=0,
A/sqrt(M),D/sqrt(M),s/sqrt(M) ->1/sqrt(2).         (6.6)
```

No root fiber carries a nonvanishing fraction of the response:
`max_e A_e/A=1/J->0`.  There are also no two distinct histories in one root
fiber.  The response survives entirely in the critical atomic term `D`.
This is the exact missing third case in a naive root-fiber dichotomy.

Proposition 6.1 is available only after a positive protected diagonal
representation has been supplied.  The original R-749 interleaved cross
chart is signed and need not admit the weights `a_h>=0`; R-762's separate
`G_stage-cross` gate remains upstream.  Even in the positive setting, the
third line of (6.5) varies the root reader and is not the common-root Bessel
packet of R-771.  Converting it to decay needs a fixed-feature spray or an
origin-specific reader compactness statement.

---

## 7. Exact handoff

The address calculation sharpens, but does not solve, the R-771 fork.

1. If a response-retaining legal family uses one of the free candidates
   counted by (2.1) while keeping the `00 -> 10` reader common, the R-771
   anchored path Bessel lemma closes that family.  In the ordered
   common-suffix situation of Proposition 2.2, response retention itself is
   automatic on all but `O(1)` members.
2. If the physical coefficient has already been transferred to a bounded
   reader of the full R-519 Cartesian flat, Lemma 3.1 kills its no-free
   component and R-757 handles collision deletion.
3. Before that transfer, a positive R-749/R-753 all-common trace may live on
   the matching-scale atomic sector (5.2).  It has exponentially negligible
   uniform address fraction but order-one protected trace.

Thus the weakest honest new assertion is not a pure count.  It must say
that the actual fixed R-749 mark and literal one-`T` chronology cannot
retain critical `M^(-1/2)` energy on the no-free all-common atomic sector
without either

```text
producing a response-retaining common-root remote packet,
producing a same-compiler bounded reader for the Cartesian flat,
or entering an origin-licensed collision aggregate killed at the
R-478/R-757 normalization.                         (7.1)
```

This is a localized formulation of `G_root-lock-to-release` together with
the old `G_row-release/G_spray-R519` alternatives.  The combinatorial count
does not supply (7.1), and the matching stress shows why a normalization-
blind proof cannot do so.

No universal multiple-mixing conclusion is claimed.
