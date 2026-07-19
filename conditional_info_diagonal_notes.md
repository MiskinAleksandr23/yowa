# R-076: conditional-information diagonals for overlapping bad rows

## 0. Verdict

Let `r>=3` be a least failed mixing order and put `s=r-1`.  Two bad
`r`-rows can be anchored at the same finite variable `A`, with remote petals

```text
U=(U_1,...,U_s),             V=(V_1,...,V_s).
```

There is an exact and useful entropy ledger:

```text
TC(A,U,V)=TC(A,U)+TC(A,V)+I(U;V|A),                  (0.1)

I(U;V)=I(A;U)+I(A;V)-H(A)
       +H(A|U,V)+I(U;V|A).                           (0.2)
```

At a least-order row limit, `U` and `V` separately have product laws, so
the two row defects are `delta_U=I(A;U)` and `delta_V=I(A;V)`.  Formula
(0.2) gives only the shared-capacity bound

```text
I(U;V)>=max(0,delta_U+delta_V-H(A)).                  (0.3)
```

This does not reduce order.  If the first whole row `(A,U)` is frozen and
the `s` sites of the second petal escape, then `(A,U)` is one cluster and
the `s` remote sites are `s` more clusters.  The full conditional
information in (0.1) therefore uses `1+s=r` clusters, exactly the first
unavailable order.  Lower-order mixing kills its restrictions to at most
`s-1=r-2` sites of the second petal, but not the full-petal term.

No rate-free simultaneous diagonal follows from nonnegativity or entropy
submodularity.  In fact the density

```text
1+alpha A product_i U_i+beta A product_j V_j,
|alpha|+|beta|<=1,                                    (0.4)
```

relative to independent fair signs has two nonzero noisy-parity row
defects, satisfies both directions of every proper cross-row product law,
and leaves `U` and `V` exactly independent.  Its positive
`I(U;V|A)` is precisely the Shannon submodularity cost which cancels the
two row defects in (0.2).  A pair-valued split secret is stronger: both row
defects are one bit while

```text
I(U;V)=I(U;V|A)=0.                                    (0.5)
```

There is one sharp positive scalar lemma.  If `A,S,T` are fair signs and

```text
E(AS)=rho,                 E(AT)=sigma,
```

then, in bits,

```text
I(S;T)+I(S;T|A)>=(rho sigma)^2/(4 ln 2).              (0.6)
```

Thus exact endpoint cancellation `E(ST)->0` forces

```text
liminf I(S;T|A)>=(rho sigma)^2/(2 ln 2).              (0.7)
```

For a homogeneous bad sign row this gives a genuine conditional-information
signal.  It still does not finish the argument: evaluating either full
information term treats one whole moving petal as a block plus `r-1`
remote sites and again costs order `r`.  In the future/past cancellation
identity the surviving conditioner is the product of the `r-2` interior
signs, so its apparent three-variable formulation still contains all `r`
orbit clusters.

Consequently there is no induction on `r` from this route.  The explicit
laws below satisfy all Shannon inequalities and even the symmetric proper
multirow laws.  Their deliberately missing property is an unbounded,
projectively consistent realization by powers of **one fixed orbit
observable**, with all overlaps literal and all translated rows present in
one fixed mixing process.  A successful reopening must derive from that
one-orbit provenance either full-petal conditional decoupling on one
diagonal or a compact fixed decoder.  Either conclusion is already the
missing multiple-mixing uniformity, not a consequence of submodularity.

Unless otherwise stated, all entropies below are in bits.

## 1. Exact three-block entropy ledger

Let `A,U,V` be arbitrary finite random blocks.  Total correlation counts
the coordinates inside `U` and `V` separately but treats `A` as one finite
anchor variable.  The chain rule gives

```text
TC(A,U)=TC(U)+I(A;U),                                  (1.1)
TC(A,V)=TC(V)+I(A;V).                                  (1.2)
```

The exact submodularity gap for the overlapping sets `(A,U)` and `(A,V)`
is

```text
gamma = H(A,U)+H(A,V)-H(A)-H(A,U,V)
      = I(U;V|A)>=0.                                   (1.3)
```

Adding (1.1)--(1.3) proves (0.1).  Equivalently,

```text
gamma=TC(A,U,V)-TC(A,U)-TC(A,V).                      (1.4)
```

The endpoint identity is obtained by expanding conditional entropies:

```text
I(U;V)
 =I(A;U)+I(A;V)-H(A)+H(A|U,V)+gamma.                 (1.5)
```

Both final terms are nonnegative, proving (0.3).  Including internal petal
correlations gives

```text
TC(U,V)=TC(U)+TC(V)+I(U;V).                           (1.6)
```

At a least failed order, every proper marginal of a limiting bad row is
product.  In particular `TC(U)=TC(V)=0`, and its full row defect is exactly

```text
TC(A,U)=I(A;U)=delta_U,
TC(A,V)=I(A;V)=delta_V.                               (1.7)
```

Thus (1.5), not a matroid circuit axiom, is the exact soft-elimination
formula.  If `delta_U+delta_V<=H(A)`, it permits a product endpoint even
when both defects are bounded away from zero.

### Perfect-circuit equality case

Suppose every coordinate has entropy `L`, the two rows `{A} union U` and
`{A} union V` meet only at `A`, and both are perfect entropy circuits.  Put
`D=U union V`.  Each petal determines `A`, and each missing petal coordinate
can be recovered after using the opposite petal to reconstruct `A`.  Hence,
with `gamma` as in (1.3),

```text
H(D)=(|D|-1)L-gamma,
H(D\{x})=H(D)                         (x in D),
TC(D\{x})=gamma.                                      (1.8)
```

Therefore `D` is the cost-free eliminated perfect circuit exactly when

```text
I(U;V|A)=0.                                           (1.9)
```

Indeed, the two circuit entropies are `(|U|)L` and `(|V|)L`.  Since either
petal determines `A`, the anchor is a function of `D`, and (1.3) becomes

```text
gamma=|U|L+|V|L-L-H(D)=(|D|-1)L-H(D),                (1.10)
```

which is the first formula in (1.8).  If `x in U`, reconstruct `A` from
`V` and then reconstruct `x` from `(A,U\{x})`; the case `x in V` is
symmetric.  Hence deleting `x` does not lower the entropy.  The sum of the
singleton entropies in `D\{x}` is `(|D|-1)L`, so its total correlation is
exactly `gamma`.  When `gamma=0`, every one-coordinate deletion is product
and hence every proper subset is product; together with
`H(D)=(|D|-1)L` this is precisely a perfect circuit.  The converse follows
from the same total-correlation formula.

For soft rows, entropy saturation and (1.9) are both absent.  The weaker
capacity consequence of two perfect rows is `I(U;V)>=L`; it does not by
itself quantize the eliminated entropy vector.

## 2. What lower-order mixing actually makes vanish

Let `xi_n=P o T^n` be one fixed finite coding, write `Uf=f o T`, and let

```text
C_m={0,c_1(m),...,c_s(m)},
min_(a!=b)|c_a(m)-c_b(m)| -> infinity.                (2.1)
```

After a subsequence the laws on `C_m` converge to a nonproduct law whose
proper marginals are product.  Write

```text
A=xi_0,
U^(i)=(xi_(c_1(i)),...,xi_(c_s(i))),
V^(j)=(xi_(c_1(j)),...,xi_(c_s(j))).                  (2.2)
```

The role functions may instead be fixed functions of one common finite
partition.  That changes no cluster count.

Freeze `i` and send `j` to infinity, after thinning so that the second row
also escapes the finite support of the first.  For every proper
`J subsetneq {1,...,s}`, mixing of order at most `r-1` gives

```text
Law(A,U^(i),V_J^(j))
 -> Law(A,U^(i)) tensor product_(a in J)Law(V_a),      (2.3)

I((A,U^(i));V_J^(j))->0,
I(U^(i);V_J^(j)|A)->0.                                (2.4)
```

The count is exact: the fixed finite block `(A,U^(i))` is one cluster and
the `|J|<=s-1` escaping sites are `|J|` further clusters, for at most
`s=r-1` clusters total.

None of the following is supplied when `J` is the full petal:

```text
I((A,U^(i));V^(j))->I(A;V),
I(U^(i);V^(j)|A)->0,
I(U^(i);V^(j))->0.                                    (2.5)
```

Each assertion in (2.5) requires the full configuration consisting of one
fixed block plus `s=r-1` remote sites, hence `r` clusters.  Expanding the
fixed block into its old sites does not help: in the `j`-limit their mutual
distances are fixed, so they form one cluster.  Conversely, regarding the
moving second petal as one block silently invokes a moving-observable
uniform mixing estimate which is not available.

In the reverse iterated order, for fixed `j` and `i->infinity`, one gets

```text
I((A,V^(j));U_K^(i))->0,
I(V^(j);U_K^(i)|A)->0                                 (2.6)
```

only for proper `K`.  The full-petal submodularity gap `gamma_(i,j)` in
(1.3) is not forced to zero in either iterated order.

There is a legitimate one-sided diagonal: choose `j(i)` late enough that
all finitely many relations (2.3) for the second petal hold to error
`o(1)`.  Both row marginals still converge to the bad law.  This gives no
reverse factorization.  Trying to impose both directions asks for

```text
j>=J_epsilon(i),                 i>=I_epsilon(j),      (2.7)
```

with no relation between the two qualitative mixing thresholds.  The
admissible abstract errors

```text
e_col(i,j)=1_(j<=i),             e_row(i,j)=1_(i<=j)  (2.8)
```

have the required opposite iterated limits but satisfy
`e_col+e_row>=1` everywhere.  Nonnegativity supplies no simultaneous
diagonal.

More decisively, even granting both proper factorization directions would
not suffice: the laws in Sections 4 and 7 satisfy them exactly while the
top conditional-information coefficient remains free.

## 3. A scalar information dichotomy which survives cancellation

The homogeneous sign reduction gives a sharper statement than (0.3), but
not the missing cluster reduction.

### Lemma 3.1

Let `A,S,T` be fair signs and suppose

```text
E(AS)=rho,                    E(AT)=sigma.             (3.1)
```

Put `x=E(ST)`.  Then

```text
I(S;T)       >= x^2/(2 ln 2),
I(S;T|A)     >= (x-rho sigma)^2/(2 ln 2),             (3.2)

I(S;T)+I(S;T|A)>=(rho sigma)^2/(4 ln 2).              (3.3)
```

In particular at least one of the two information terms is at least
`(rho sigma)^2/(8 ln 2)`.  If `x->0`, the conditional term has lower limit
at least `(rho sigma)^2/(2 ln 2)`.

**Proof.**  The pair `(S,T)` has total-variation distance `|x|/2` from the
product of its fair marginals.  Pinsker's inequality in bits gives the first
bound in (3.2).

The two given pair laws imply

```text
E(S|A)=rho A,                  E(T|A)=sigma A.         (3.4)
```

For `A=a`, let

```text
k_a=E(ST|A=a)-E(S|A=a)E(T|A=a).
```

The conditional joint law has total-variation distance `|k_a|/2` from the
product of its conditional marginals.  Conditional Pinsker and Jensen give

```text
I(S;T|A)>=E(k_A^2)/(2 ln 2)
         >=(E k_A)^2/(2 ln 2)
         =(x-rho sigma)^2/(2 ln 2).                  (3.5)
```

Finally `x^2+(x-rho sigma)^2>=(rho sigma)^2/2`.  QED.

The constant in (3.3) is asymptotically sharp.  Take `rho=sigma=epsilon`,
`x=epsilon^2/2`, and, for small `epsilon`, the fair-sign density

```text
1/8[1+epsilon a s+epsilon a t+(epsilon^2/2)s t].       (3.6a)
```

Both KL divergences have their quadratic Pinsker asymptotics, and their sum
is `epsilon^4/(4 ln 2)+o(epsilon^4)`.

For two homogeneous bad rows sharing `A`, take

```text
S=product_i U_i,                  T=product_j V_j.     (3.6)
```

Their row correlations retain fixed nonzero `rho,sigma`.  Lemma 3.1 says
that endpoint cancellation cannot make both marginal and conditional
information disappear.  However, `I(S;T)` and `I(S;T|A)` are functions of
the full two petals.  For fixed first petal, the second one still contributes
`r-1` remote sites beside one fixed block.  Thus lower-order mixing proves
neither term tends to zero.  Lemma 3.1 isolates a signal but does not move it
to a subcritical number of orbit clusters.

### 3.2 Exact dynamical audit of the sum

It is tempting to hope that the particular one-orbit construction might
make the **sum** in (3.3) vanish even though no abstract entropy inequality
does.  Here is the exact calculation showing where that attempt reaches
order `r`.

Use one fair homogeneous orbit sign

```text
X_n=G o T^n,
E_i={0,c_1(i),...,c_s(i)},            P_i=E_i\{0},     (3.7)
```

and define

```text
A=X_0,
S_i=product_(p in P_i)X_p,
T_j=product_(q in P_j)X_q.                            (3.8)
```

After taking `i,j` along the bad subsequence,

```text
rho_i=E(A S_i)->c,                 sigma_j=E(A T_j)->c,
c!=0.                                                    (3.9)
```

For fixed `i`, thin `j` so that every point of `P_j` escapes every point of
`E_i` and the points of `P_j` are mutually escaping.  The endpoint
correlation is

```text
x_(i,j)=E(S_i T_j)
       =E product_(n in P_i triangle P_j)X_n.          (3.10)
```

Eventually the symmetric difference is a disjoint union.  In the
`j->infinity` limit its cluster partition is

```text
P_i | {c_1(j)} | ... | {c_s(j)}.                      (3.11)
```

The old petal `P_i` is one fixed finite block, even if its numerical
diameter is very large, and there are `s=r-1` new singleton clusters.
Thus (3.10) is an `r`-cluster correlation.  Mixing through order `r-1`
does not imply `x_(i,j)->0`.  Rewriting

```text
T_j=U^(c_1(j))
       [G product_(b=2)^s U^(c_b(j)-c_1(j))G]          (3.12)
```

does not turn this into twofold mixing: the bracketed normalized template
depends on `j` and escapes every fixed finite-dimensional or compact family.

The exact conditional information needs the joint law of `(A,S_i,T_j)`.
In a limiting fair-sign law its Fourier density has the form

```text
1/8 [1+rho_i a s+sigma_j a t+x_(i,j)s t
       +y_(i,j)a s t],                                (3.13)
```

where

```text
y_(i,j)=E(A S_i T_j)
       =E product_(n in E_i triangle P_j)X_n.          (3.14)
```

The cluster partition for (3.14) is

```text
E_i | {c_1(j)} | ... | {c_s(j)},                      (3.15)
```

again exactly `r` clusters.  Equivalently,

```text
I(S_i;T_j|A)
 =H(A,S_i)+H(A,T_j)-H(A)-H(A,S_i,T_j),                (3.16)
```

and only the last entropy is unknown; its time support is precisely the
`r`-cluster family (3.15).  The lower-order limits determine the two bad
pair laws in (3.16) but not the full entropy.

Consequently no termwise or summed vanishing follows from the dynamical
construction currently available.  Since both information terms are
nonnegative, forcing their sum to zero would force each to zero and would
contradict (3.3) and (3.9).  Such a theorem would therefore already be a
valid proof of the least-order conclusion.  It cannot be obtained by
applying lower-order mixing to (3.10) or (3.14), because each application
has exactly the forbidden `r` clusters.

There is one legitimate way to make two coalition products into two fixed
blocks: freeze one shape `P_i` and translate two copies of that same shape
far apart.  Twofold mixing then applies.  Their anchors are also translated
far apart, however.  Requiring the copies to share the anchor removes that
free translation; using a second bad shape makes the normalized template
move as in (3.12).  Hence fixed-block mixing and common-anchor overlap cannot
be imposed simultaneously by this construction.

## 4. Noisy parity and split-secret countermodels

### 4.1 Additive two-row noisy parity

Let all signs `A,U_i,V_j` be fair and put

```text
S=product_i U_i,                   T=product_j V_j.
```

For `|alpha|+|beta|<=1`, define the joint density relative to the uniform
law by

```text
f=1+alpha A S+beta A T.                               (4.1)
```

Each row has the canonical noisy-parity law.  If

```text
d(t)=1-h_2((1+t)/2),                                  (4.2)
```

then

```text
I(A;U)=d(alpha),                  I(A;V)=d(beta).      (4.3)
```

Integrating out any one coordinate of a petal kills its row character.
Consequently, for every proper `J,K`,

```text
(A,U) is independent of V_J,
(A,V) is independent of U_K.                          (4.4)
```

Summing over `A` kills both nonconstant characters, so

```text
Law(U,V)=Law(U) tensor Law(V),          I(U;V)=0.      (4.5)
```

The full entropy deficit of (4.1) is

```text
D(alpha,beta)
 =1/4 sum_(s,t=+-1)(1+alpha s+beta t)
                 log_2(1+alpha s+beta t),             (4.6)
```

and therefore

```text
I(U;V|A)=D(alpha,beta)-d(alpha)-d(beta).               (4.7)
```

For nonzero `alpha,beta` this is positive in the interior of the positivity
region.  At `alpha=beta=1/2`, it equals `0.1225562489` bits.  The positive
submodularity gap in (4.7) is exactly what permits (4.5); for small
parameters it begins at fourth order.  Lemma 3.1 gives the explicit bound

```text
I(U;V|A)>=alpha^2 beta^2/(2 ln 2).                    (4.8)
```

This is a valid joint law, so every Shannon and non-Shannon information
inequality holds automatically.  It already satisfies more proper
cross-row factorization than lower-order mixing places on one diagonal.

For comparison, the conditionally independent coupling

```text
f=(1+alpha A S)(1+beta A T)                           (4.9)
```

has `I(U;V|A)=0`, while the endpoint parity correlation is `alpha beta` and

```text
I(U;V)=d(alpha beta).                                 (4.10)
```

Thus soft elimination either stores the cost conditionally, as in (4.1),
or transmits an attenuated endpoint signal, as in (4.9).  Shannon
nonnegativity does not choose between them.

### 4.2 Split secret

Let `U_1,...,U_s,V_1,...,V_s` be independent fair signs and set

```text
A=(A_1,A_2),
A_1=product_i U_i,                 A_2=product_j V_j. (4.11)
```

Every proper marginal of each anchored row is product, but

```text
I(A;U)=I(A;V)=1,
H(A)=2,
H(A|U,V)=0,
I(U;V)=I(U;V|A)=0.                                  (4.12)
```

This saturates (1.5) with equality.  The two defects use disjoint one-bit
channels of the same two-bit anchor.  It rules out every alphabet-free
positive lower bound for either endpoint or conditional information from
the two row defects alone.  A general finite orbit partition can contain
such independent channels; only a separately proved homogeneous scalar
reduction permits Lemma 3.1.

## 5. The future/past endpoint cancellation audit

Consider the limiting fair-sign row

```text
P(x_0,...,x_(r-1))
 =2^(-r)(1+c product_i x_i),             c!=0.        (5.1)
```

Put

```text
C=product_(i=1)^(r-2)X_i,
R=C X_(r-1),
L=X_0 C.                                                (5.2)
```

These are the normalized future coalition at the first endpoint and the
translated past coalition at the last endpoint.  Pointwise,

```text
R L=X_0 X_(r-1).                                      (5.3)
```

All interior signs cancel.  The proper-product marginals give

```text
I(R;L)=I(X_0;X_(r-1))=0,                              (5.4)
I(X_0;R)=I(X_(r-1);L)=d(c).                           (5.5)
```

There is indeed conditional information which survives the cancellation:

```text
I(R;L|C)=I(X_0;X_(r-1)|C)=d(c).                       (5.6)
```

Given `C`, the two endpoints have correlation `cC`, proving (5.6).

Formula (5.6) is exact but not an order reduction.  The apparent single
conditioner `C` is the product of `r-2` pairwise-separated orbit signs.  In
the original process, the entropy `H(X_0,X_(r-1),C)` still sees all `r`
sites.  Alternatively treating `C` as a one-block observable makes that
block depend on the bad tuple and move with its diameter.  Ordinary mixing
has no uniformity for this decoder.  Thus the strongest lower bound surviving
the R-075 cancellation is precisely the original top-row information in
compressed notation.

If the two remote endpoint predictors are kept at a common normalized
origin instead, their supports contain `2r-2` separated sites and their
mutual information is even further above the available order.  Translating
one predictor into the cancellation position changes the endpoint it
predicts and returns to (5.3)--(5.6).

## 6. Exact and nonabelian quasigroup tests

If both anchored rows are perfect single-anchor circuits, then
`I(A;U)=I(A;V)=H(A)=L`; (0.3) forces `I(U;V)>=L`.  Thus the split-secret
escape is a genuinely soft or multi-channel phenomenon.  Exact saturation
is a positive endpoint, but it is not supplied by a least-order defect.

Alternative overlaps do not restore matroid elimination.  Let `G` be a
finite nonabelian group, `L=log_2|G|`, take independent uniform

```text
X,Y_1,...,Y_(r-2),              R_0=Y_1...Y_(r-2),
Z=X R_0,                        W=R_0 X.              (6.1)
```

Both ordered word rows

```text
{X,Y_1,...,Y_(r-2),Z},
{X,Y_1,...,Y_(r-2),W}                              (6.2)
```

are exact quasigroup circuits.  Yet

```text
W=X^(-1) Z X,
H(Z,W)=L+kappa,
kappa=|G|^(-1)sum_(g in G)log_2|Cl(g)|,
0<kappa<L.                                             (6.3)
```

Thus `I(Z;W)=L-kappa` is fractional rather than a perfect two-circuit.
Moreover

```text
I(Z;W|Y_1,...,Y_(r-2))=L,                             (6.4)
```

while conditioning on the full common row intersection makes the two
unique endpoints deterministic.  Large conditional information can
therefore coexist with failure of matroid-grade elimination.  This model
does not contradict the single-anchor perfect-circuit lemma; it shows that
changing the overlap or compressing a common coalition does not supply
global entropy quantization.

## 7. Koszul-grid and simultaneous-diagonal tests

The `r x r` Koszul grid gives a finite exact audit of every proposed
two-scale diagonal.  For fair cell signs `x_(i,j)`, let

```text
C_j=product_i x_(i,j),              R_i=product_j x_(i,j),
H=product_j C_j=product_i R_i.                          (7.1)
```

For sufficiently small nonzero `c`, the density

```text
f_h=product_j(1+c C_j)+product_i(1+c R_i)-1
    +(h-2c^r)H                                          (7.2)
```

is nonnegative for an interval of `h` containing zero.  It has all of the
following exact properties:

1. every proper family of column vectors is a product of canonical
   noisy-parity rows;
2. every proper family of row vectors has the same product law;
3. every two cell signs are independent;
4. the common top row/column moment is the free parameter `h`.

The parity vector of either axis has density

```text
2^(-r)[product_i(1+c z_i)+(h-c^r)product_i z_i],       (7.3)
```

so all its proper marginals are iid signs of mean `c` while its full product
has expectation `h`.  Taking `h=0` leaves product endpoints despite every
nonzero proper row bias.

The common syndrome `H` is determined by either complete axis family, so
block mutual information can be large.  But recovering it consumes exactly
`r` whole line blocks, the first family size not controlled by least-order
mixing, and `H` is an `r^2`-cell moving decoder rather than a fixed orbit
site.  Conditional information merely relocates the free top Fourier
coefficient.

Dynamically, the column laws are proved after freezing one moving shape and
sending the other scale to infinity; the row laws use the reverse iterated
order.  Equations (2.7)--(2.8) show why qualitative mixing gives no common
diagonal.  Law (7.2) shows the logically stronger fact that even a hypothetical
common diagonal with both proper axis laws would not force the missing top
coefficient.

## 8. Zero-entropy moving decoders and tower models

There are two complementary zero-entropy audits.

First, take a concrete mixing rank-one zero-entropy transformation and a
fair binary Krieger generator `Q`.  Every remote future and every remote
past half-line generates the whole coded algebra.  For a fair anchor bit
`A`, choose finite windows receding to the future and past and decoded bits
`D_N^+,D_N^-` with error tending to zero.  Then

```text
I(A;D_N^+)->1,                   I(A;D_N^-)->1,
I(D_N^+;D_N^-)->1,              I(D_N^+;D_N^-|A)->0.   (8.1)
```

This is the saturated equality case of (1.5): the moving blocks recover the
same secret.  It does not contradict mixing because their lengths and
decoder rules diverge with the cutoff.  It explicitly refutes replacing a
moving petal by one fixed block observable before applying twofold mixing.

Second, on a Rokhlin tower one may impose a periodic polynomial-evaluation
or LFSR name.  Every `r-1` chosen sites are independent while selected
separated `r`-sets obey an exact parity relation, and the whole tower name
uses only `O_r(log H)` seed entropy.  Away from the tower boundary every
fixed finite entropy/circuit diagram is exact up to

```text
tower complement + shape diameter / H.                (8.2)
```

The certificate length and the number of translated checks may grow faster
than the reciprocal of (8.2).  These moving tower labels are not a bad
mixing process, but they show that zero entropy supplies no rate coupling
the row error, decoder size, cross-row mixing threshold, or elimination
cost.

## 9. Comparison with R-072, R-075, and R-067

The calculations above were made before reading the three comparison
notes.

* R-072 contains (1.5), the perfect-circuit equality case (1.8), the
  additive noisy-parity and split-secret obstructions, and the nonabelian
  quasigroup audit.  R-076 adds the exact least-order cluster count for the
  proposed two-row CMI diagonal and the scalar dichotomy (3.2)--(3.3).
* R-075 contains the tuple-origin future/past identity (5.3), the moving
  zero-entropy decoder obstruction, and the compact-template criterion that
  would genuinely reduce a cluster.  Formula (5.6) identifies the strongest
  conditional-information signal surviving its cancellation and shows
  explicitly why it is only the original `r`-site defect in compressed
  notation.
* R-067 proves the fixed-block lemma used in (2.3), the opposite-threshold
  obstruction (2.7), and the Koszul extension (7.2).  Its audit confirms
  that a simultaneous diagonal is a new moving-observable theorem and that,
  even if granted, proper multirow laws leave the top coefficient free.

Thus conditional information does not bridge the gaps isolated in those
three routes.  It gives a clean common language for them: the missing term
is always a full-petal submodularity gap, a top row-family coefficient, or a
moving decoder carrying exactly the unavailable number of clusters.

## 10. Exact missing one-orbit property and reopening condition

The finite countermodels deliberately specify only one two-row law or one
fixed finite grid.  What the dynamical problem has, and they do not encode,
is one unbounded projectively consistent family

```text
X_n=G o T^n,
(A,U^(m))=(X_0,X_(c_1(m)),...,X_(c_s(m)))             (10.1)
```

with the same `G`, the same transformation, every integer translate of
every row, and literal equality whenever two supports meet.  Equivalently,
all finite diagrams are marginals of one shift-invariant name law and obey
the cocycle identity `X_(n+q)=X_n o T^q`.  General typed witnesses use fixed
functions of one common finite partition, not fresh variables at each
stage.

A single finite law can be embedded in many stationary constructions, and
a fixed noisy recurrence can realize one template in a mixing process.
Therefore mere stationarity, one finite overlap, or all Shannon inequalities
are not the missing condition.  The required new statement must use (10.1)
**uniformly across the moving unbounded family** to prove at least one of:

```text
(a) I(U^(i);V^(j)|A)->0 on a cross-separated diagonal;
(b) a subcritical fixed-block endpoint certificate using fewer than r rows;
(c) a compact normalized decoder aligned at one remaining orbit site.   (10.2)
```

The additive law (4.1), split secret (4.11), Koszul law (7.2), noisy fixed
recurrences, and moving-tower models satisfy the proposed entropy
consequences while omitting precisely this simultaneous fixed-observable
provenance.  No known entropy or submodularity axiom extracts (10.2) from
(10.1).  Any of (10.2) would combine with lower-order mixing to prove the
least-order conclusion, so the remaining assertion is theorem-strength.

The conditional-information diagonal is therefore blocked.  Reopen it only
with a new one-orbit uniformity identity which lowers the actual number of
clusters or controls the moving decoder, not with another finite entropy
inequality or an interchange of the two iterated limits.
