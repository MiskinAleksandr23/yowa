# R-847: lacunary entropy does not release the Schmidt core, and three rows expose its exact return

## 0. Verdict

**EXACT COMMON-SECRET INFORMATION CERTIFICATE / MAXIMAL SPARSE-SEQUENCE
ENTROPY FIREWALL / EXACT THREE-ROW SCHUR BRIDGE `Theta-Theta^2` /
GRAPH-ORIGIN RELEASE OPEN.**

Retain the attained finite-rank branch of R-838/R-844.  Thus `T` is an
invertible mixing zero-entropy transformation,

```text
|a_j|, |b_j|, |a_j-b_j| ->infinity,
F_j=v(T^(a_j)x,T^(b_j)x) ->f(x) strongly in L2,          (0.1)
```

where `f` is nonzero and centered and

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y))psi_r(z),
s=||f||_2^2=sum_r sigma_r^2,
theta_r=sigma_r^2/s,       Theta=diag(theta_1,...,theta_R), (0.2)
```

with `R>=2` and every `theta_r` strictly between zero and one.  Put
`d_j=b_j-a_j` and

```text
Z_j=M_(U^(-b_j)f)U^(-d_j).                              (0.3)
```

R-847 obtains two exact sharpenings and one decisive entropy firewall.

1. The original decoder rows themselves retain a fixed common secret.
   After a legal all-four-separated diagonal choice,

   ```text
   <F_j,F_(k(j))> ->s.                                  (0.4)
   ```

   More robustly, a nontrivial finite quantization `alpha=q(f)` can be
   chosen so that `alpha_j=q(F_j)` satisfies

   ```text
   I(alpha_j;alpha_(k(j))) ->H(alpha)>0.                 (0.5)
   ```

   Thus any information-theoretic proof must release two **moving
   two-time blocks**, not merely invoke independence of their individual
   time coordinates.
2. Zero Kolmogorov--Sinai entropy gives no such lacunary release.  For
   every finite partition `P` of every mixing system, including a
   zero-entropy one, there is a sufficiently sparse sequence `(n_l)` with

   ```text
   lim_l l^(-1)H(join_(i=1)^l T^(-n_i)P)=H(P).           (0.6)
   ```

   Conversely, an exact binary orthogonal-array construction has
   arbitrarily many pairwise-independent individual row coordinates,
   a fixed XOR decoder of the same secret in every row, and only
   `1+ceil(log_2(N+1))` bits of total `N`-row entropy.  Repetition of the
   common secret therefore does not force a positive entropy rate.
3. Three legal graph rows expose exactly where the R-844 purity defect
   goes.  Let `E=span{phi_r}`, let `P` be its orthogonal projection, and
   set

   ```text
   J_j=s^(-1/2)Z_j|_E,       C_(i,j)=J_i^*J_j.           (0.7)
   ```

   There are triples `i_l<j_l<k_l` for which all six packet times are
   pairwise separated and

   ```text
   C_(i,j), C_(j,k), C_(i,k) ->Theta,
   C_(j,j)->I.                                           (0.8)
   ```

   If `Pi_j=J_j(C_(j,j))^(-1)J_j^*` is the projection onto `ran J_j`, then

   ```text
   J_i^*(I-Pi_j)J_k
     =C_(i,k)-C_(i,j)(C_(j,j))^(-1)C_(j,k)
     ->Theta-Theta^2.                                   (0.9)
   ```

   Its eigenvalues are `theta_r(1-theta_r)>0`, and

   ```text
   Tr(Theta-Theta^2)=1-Tr(Theta^2)=1-p.                 (0.10)
   ```

   Hence the weighted wanderer mass `1-p` from R-844 is exactly the
   three-row component which avoids the middle packet space and returns
   to the third row.  Triple-row composition does not discard it.

When `|f|^2=s`, the normalized `Z_j` are unitaries and (0.9) becomes a
literal relative-unitary cocycle identity with a fixed coefficient-space
`P^perp` bridge.  When `|f|` is not constant, direct relative-operator
composition contains the extra moving multiplier
`M_(U^(-b_j)|f|^2)/s`; ordinary mixing cannot replace this multiplier by
the identity between two moving outer packets.  The range-projection
identity (0.9), however, remains exact without constant modulus.

The sharpened residual can therefore be stated as follows.

### `G_graph-origin-lacunary-wanderer-release`

Use the fact that the six all-separated packets in (0.8) are literal
scalar-power rows of one mixing zero-entropy action to force either the
two-row Schmidt trace to its product value zero, or the three-row bridge
in (0.9) to zero.

Either conclusion contradicts the displayed limits.  R-847 proves neither
release, constructs no same-one-`T` graph counterexample, and does not
prove multiple mixing.  It proves that sparse entropy counting, pairwise
coordinate independence, and formal triple-row operator composition do
not supply the missing step.

---

## 1. The common-secret information certificate

Strong convergence in (0.1) immediately gives, whenever both indices go
to infinity,

```text
||F_j-F_k||_2 ->0,
<F_j,F_k> ->||f||_2^2=s.                                (1.1)
```

For fixed `j`, both times in a sufficiently late `k` row escape the two
fixed times in the `j` row.  Diagonalizing first in `k` and then in `j`
makes all four physical times

```text
a_j, b_j, a_(k(j)), b_(k(j))                            (1.2)
```

pairwise separated while preserving (1.1).  Thus (0.4) is a genuine
four-time common-secret correlation.  Sending it to zero would be a
fourfold/same-sequence release, not ordinary twofold mixing.

There is a finite-alphabet version which is insensitive to cancellation.
Because `f` is nonconstant, choose a Borel set `D` in its range with

```text
0<P(f in D)<1,          P(f in boundary(D))=0.           (1.3)
```

For example, one can use a continuity point of the distribution of a
nonconstant real or imaginary component.  Define

```text
alpha=1_D(f),              alpha_j=1_D(F_j).             (1.4)
```

Convergence in `L2` implies convergence in probability; (1.3) then gives

```text
P(alpha_j !=alpha)->0.                                  (1.5)
```

For finite alphabets, entropy and mutual information are continuous in
the joint law.  Hence, for any two late indices,

```text
(alpha_j,alpha_k) ->(alpha,alpha) in law,
I(alpha_j;alpha_k)->H(alpha)>0.                          (1.6)
```

Each `alpha_j` is the same fixed finite partition
`1_D o v` evaluated on the moving pair `(T^(a_j)x,T^(b_j)x)`.  Ordinary
mixing makes any two fixed one-time partitions independent at a remote
shift.  It does not make two blocks whose internal gaps also move
independent.  Claiming `I(alpha_j;alpha_k)->0` from twofold mixing would
therefore assume exactly the missing block release.

A sufficient information formulation is particularly short:

### Lemma 1.1 (conditional information release)

If literal graph origin and zero entropy imply that some all-separated
selector satisfies

```text
I(alpha_j;alpha_(k(j)))->0                               (1.7)
```

for the fixed binary partition in (1.4), then the attained nonzero decoder
is impossible.

This criterion is stronger than the scalar Schmidt-trace release, but it
clarifies what an entropy argument would actually have to prove.

---

## 2. Zero entropy has no arbitrary sparse-set entropy bound

The following elementary lemma blocks the inference that zero entropy
makes a sufficiently lacunary list predictable.

### Lemma 2.1 (maximal sparse partition entropy)

Let `T` be mixing and let `P` be a finite measurable partition.  There is
an increasing sequence `(n_l)` with `n_(l+1)-n_l->infinity` such that

```text
H(join_(i=1)^l T^(-n_i)P)
   >=l H(P)-sum_(i=1)^l epsilon_i,                       (2.1)
```

where `(epsilon_i)` is any prescribed positive summable sequence.  In
particular (0.6) holds.

**Proof.**  Suppose `n_1,...,n_(l-1)` have been chosen and put

```text
Q=join_(i=1)^(l-1) T^(-n_i)P.                           (2.2)
```

This is one fixed finite partition.  Mixing applied to every pair of
atoms of `Q` and `P` makes the joint law of `(Q,T^(-n)P)` converge to the
product law as `|n|->infinity`.  Continuity of entropy on a finite simplex
therefore gives

```text
I(Q;T^(-n)P)<epsilon_l                                  (2.3)
```

for all sufficiently late `n`.  Choose such an `n_l` with an additionally
large gap.  The entropy chain rule and induction give (2.1).  `QED`

The lemma uses only mixing and remains true when `h(T)=0`.  Kolmogorov--
Sinai entropy controls consecutive Følner intervals; it does not bound
entropy per sample on an arbitrary density-zero selector.  Thus a proof
cannot penalize the graph rows merely for being very far apart.

The lemma does not align its freely selected times with the decoder rows
in (0.1), and hence is not a graph counterexample.  Its role is narrower:
zero entropy alone supplies no general anti-lacunarity estimate that could
turn (1.6) into a contradiction.

---

## 3. A logarithmic-entropy orthogonal-array firewall

There is a complementary obstruction to the claim that repeated decoding
of one secret forces linear entropy.

Let `S,R_1,R_2,...` be independent fair bits.  Enumerate the nonzero
finite binary vectors `ell_t` by the positive integers in binary, and put

```text
Y_t=<ell_t,R> mod 2,
Z_t=S+Y_t mod 2.                                        (3.1)
```

Then, for all distinct row names `t,u`,

```text
Y_t, Z_t, Y_u, Z_u are pairwise independent fair bits,
Y_t+Z_t=S,                                               (3.2)
```

and in fact **every two individual variables** in the infinite catalogue
`{Y_t,Z_t:t>=1}` are independent.  This is immediate from linear algebra:
their coefficient vectors are `(0,ell_t)` and `(1,ell_t)`, and any two
distinct vectors from this displayed catalogue are linearly independent
over `F_2`.

Order the vectors layer by layer according to their largest nonzero
coordinate.  The first `N` vectors span exactly

```text
m_N=ceil(log_2(N+1))                                    (3.3)
```

seed coordinates.  Consequently

```text
H((Y_t,Z_t)_(1<=t<=N))=1+m_N=O(log N),                  (3.4)
```

while, for `t!=u`,

```text
H(Y_t,Z_t)=2,
I((Y_t,Z_t);(Y_u,Z_u))=1=H(S).                          (3.5)
```

Thus the exact common information of every pair of rows costs only one
global secret bit, not one fresh bit per row.  Pairwise independence of all
individual coordinates is compatible with zero entropy rate for the row
catalogue.

This construction is a static orthogonal-array firewall.  Its row labels
are not powers of a stationary mixing transformation.  Turning the row
shift into a dynamics while keeping `Y_t+Z_t=S` exact would visibly retain
the invariant secret `S`; the actual graph problem avoids that immediate
obstruction by using a lacunary selector and only asymptotic decoding.
Therefore (3.1) is not a graph-origin counterexample.  It only invalidates
the proposed entropy-counting inequality.

Together, Sections 2 and 3 show both failures of a naive entropy proof:

```text
zero entropy => every sparse sample has sublinear entropy;       FALSE

pairwise-independent rows sharing one decoded secret
             => their joint entropy grows linearly;              FALSE. (3.6)
```

---

## 4. Full weak packet limit and a legal three-row selector

For bounded `u,w`, graph convergence gives

```text
<w,Z_ju>
 -> integral conjugate(w(z))v(y,z)u(y)dmu(y)dmu(z).     (4.1)
```

Thus `Z_j` converges in the weak operator topology to the finite-rank
integral operator

```text
(Au)(z)=integral v(y,z)u(y)dmu(y),
A phi_r=sigma_r psi_r.                                  (4.2)
```

Uniform boundedness of the `Z_j` extends (4.1) from bounded functions to
all of `L2`.  On `E=span{phi_r}`, R-838 also gives

```text
C_(j,j)=s^(-1)PZ_j^*Z_j|_E ->I,
lim_i lim_k C_(i,k)=s^(-1)A^*A|_E=Theta.                (4.3)
```

For completeness, the nested statement can be upgraded to three rows.
Let

```text
L_i=lim_(k->infinity) C_(i,k).
```

Then `L_i->Theta`.  Choose `i_l` late enough that `L_(i_l)` is close to
`Theta`; choose `j_l` later so that `C_(i_l,j_l)` is close to `L_(i_l)`
and `L_(j_l)` is close to `Theta`; finally choose `k_l` later so that both
`C_(i_l,k_l)` and `C_(j_l,k_l)` are close to their respective `L` limits.
There are only finitely many matrix entries at each stage.

The two packet times of row `m` are `-b_m,-d_m`.  Both escape every fixed
integer, and their within-row difference is `|a_m|->infinity`.  At each
choice make the two new times avoid expanding neighborhoods of every old
time.  This supplies all fifteen escaping pairwise differences among the
six times and proves (0.8).  No simultaneous multiplication of weak
limits is used.

---

## 5. The exact three-row Schur bridge

For late `j`, the matrix

```text
G_j=C_(j,j)=J_j^*J_j                                   (5.1)
```

is invertible because it converges to `I`.  Hence

```text
Pi_j=J_jG_j^(-1)J_j^*                                  (5.2)
```

is the orthogonal projection onto the finite-dimensional range of `J_j`.
Insert this projection between the outer rows:

```text
J_i^*Pi_jJ_k=C_(i,j)G_j^(-1)C_(j,k).                   (5.3)
```

Subtracting (5.3) from `J_i^*J_k=C_(i,k)` proves the exact identity (0.9).
Along the legal triple selector of Section 4, continuity of inversion near
the identity gives

```text
J_i^*(I-Pi_j)J_k ->Theta-Theta^2
 =diag(theta_r(1-theta_r)).                             (5.4)
```

Every diagonal entry is strictly positive at minimal rank `R>=2`.  Taking
the trace gives

```text
Tr(Theta-Theta^2)=sum_r theta_r(1-theta_r)
 =1-sum_r theta_r^2=1-p.                                (5.5)
```

This identifies the R-844 purity defect geometrically.  The part of row
`i` visible through the middle packet contributes `Theta^2`; the part
orthogonal to the whole middle packet range contributes the missing
`Theta-Theta^2` and correlates again with row `k`.  Calling that part a
wandering defect does not mean that it disappears at the next row.

The common-plus-wanderer dilation from R-838 realizes this Schur identity
for arbitrarily many rows: take isometries with diagonal Gram `I` and
off-diagonal Gram `Theta`.  Then the middle-range bridge is exactly
`Theta-Theta^2`.  Consequently (5.4) is compatible with every finite Gram
positivity constraint.

---

## 6. Constant modulus: exact relative-unitary cocycle and fixed `P^perp` return

Assume temporarily that `|f|^2=s` almost everywhere and put

```text
V_j=s^(-1/2)Z_j.                                        (6.1)
```

The literal identities `Z_j^*Z_j=M_(U^(-a_j)|f|^2)` and
`Z_jZ_j^*=M_(U^(-b_j)|f|^2)` make every `V_j` unitary.  Define

```text
R_(i,j)=V_i^*V_j,          Q=I-P.                       (6.2)
```

The relative operators obey the exact cocycle

```text
R_(i,j)R_(j,k)=R_(i,k).                                 (6.3)
```

Compressing (6.3) to `E` and inserting `P+Q` gives

```text
PR_(i,k)P
 =(PR_(i,j)P)(PR_(j,k)P)+PR_(i,j)Q R_(j,k)P.           (6.4)
```

All three compressed relative operators tend to `Theta` along Section
4's selector.  Therefore

```text
PR_(i,j)Q R_(j,k)P ->Theta-Theta^2.                     (6.5)
```

This is the requested fixed-`P^perp` version of the return.  The exact
cocycle does not force the compressed cores to multiply because the
relative packets leave `E`, travel through `E^perp`, and return.  Abstract
isometric packet embeddings extend to unitaries on a common infinite
Hilbert space, so even the full unitary cocycle ledger is not by itself a
contradiction.

---

## 7. Nonconstant modulus: the moving multiplier carrier

Without constant modulus the same normalization satisfies

```text
V_j^*V_j=s^(-1)M_(U^(-a_j)|f|^2),
V_jV_j^*=s^(-1)M_(U^(-b_j)|f|^2).                       (7.1)
```

Thus direct relative composition is

```text
R_(i,j)R_(j,k)
 =V_i^*[s^(-1)M_(U^(-b_j)|f|^2)]V_k,                   (7.2)
```

not `R_(i,k)`.  Mixing makes the middle multiplier converge weakly to the
identity against two fixed tests.  In (7.2), however, both outer tests
move with `i,k`.  Replacing the bracket by `I` would be another
same-sequence higher-order release.

The moving-modulus carrier is therefore an additional obstruction to the
literal relative-operator cocycle.  It is not needed for the general
Schur identity: the projections (5.2) use only `G_j->I`, so (5.4) remains
valid for arbitrary bounded `f`.

---

## 8. Routes tested and stopped

### 8.1 Prediction and mutual information

The decoder gives the strongest possible prediction of one fixed secret:
the row error tends to zero.  The resulting mutual information is exactly
the obstruction (1.6).  Shannon inequalities do not force this one bit to
replicate into linearly many independent bits; Section 3 is an exact
counterledger.

### 8.2 Kolmogorov--Sinai entropy

Zero entropy is a statement about consecutive time windows.  The graph
selector can be arbitrarily lacunary.  Lemma 2.1 proves, using only
ordinary mixing, that a zero-entropy transformation may look maximally
entropic on a deliberately sparse sample of any fixed finite partition.

### 8.3 Pairwise mixing of the six scalar times

Pairwise separation makes every two individual fixed observables
asymptotically independent.  It does not make two two-time rows, or the
three moving packet subspaces, jointly independent.  The common-secret
and Schur-bridge limits quantify precisely the surviving synergy.

### 8.4 Triple-row operator multiplication

At constant modulus the full relative unitaries compose exactly, but their
finite compressions lose multiplicativity through `P^perp`.  At general
modulus there is additionally the moving `|f|^2` carrier.  In neither case
does weak-operator convergence permit multiplication of the crossed
limits.

### 8.5 Same-sequence differences

Subtracting two decoder rows makes them converge strongly to zero, which
produces (0.4), not a product release.  Rewriting the packet trace after a
common time shift still leaves three mutually escaping moving blocks; an
ordinary two-block mixing estimate cannot fix two of them simultaneously.

---

## 9. Final ledger

```text
all-separated decoder-row correlation ->s;                  PROVED

nontrivial quantized row mutual information ->H(alpha);      PROVED

mixing zero-entropy systems admit maximal-entropy
sparse samples of every finite partition;                    PROVED

binary OA: all individual coordinates pairwise independent,
same XOR secret in every row, total N-row entropy O(log N);   PROVED

legal all-six-time-separated triple with all cross Grams
converging to Theta;                                         PROVED

general moving-range Schur bridge ->Theta-Theta^2;            PROVED

bridge trace equals the R-844 defect 1-p;                     PROVED

constant-modulus fixed-P^perp relative-unitary bridge;        PROVED

nonconstant direct composition has moving |f|^2 carrier;      PROVED

zero KS entropy forces sparse row-pair mutual information 0;  FALSE

triple-row cocycle forces compressed multiplicativity;        FALSE

G_graph-origin-Schmidt-cycle-release;                         OPEN

G_graph-origin-lacunary-wanderer-release;                     OPEN

multiple mixing theorem;                                     OPEN

same-one-T graph-origin counterexample;                       NONE.
```

The exact new object is `Theta-Theta^2`.  It is not merely leftover norm:
it is the positive operator carried around the middle Schmidt packet and
returned to a third all-separated row.  Any successful proof must use
literal scalar-power graph origin to kill this return or the earlier
two-row trace.  Entropy rate, pairwise coordinate mixing, and abstract
operator composition do not do so.

---

## 10. Frozen provenance

```text
56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59  r838_graph_origin_protected_feature_elimination_attack.md
b0f8013426b6154b04b1f16ebb92e33897a6c344f3d4794704ccc8ac247d47ff  audit_r838_graph_origin_protected_feature_elimination_hostile.md
31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc  graph_origin_protected_feature_elimination_audited_r838.sha256
24dd922264732b47f3137c0cb1eccaba2997f5b6ffcdb5263e6fb3943ffa8b73  r844_weighted_schmidt_cycle_release_attack.md
48128da1dafbb313ded6e804ee566ebbef0c8b4fb7646bb52d0ad537c4abeb0d  verify_r844_weighted_schmidt_cycle_release_attack.py
4cce6097b7ee8ebb7bdce316811cfe5dafbc073f2f6305c6f255680599344627  weighted_schmidt_cycle_release_r844.sha256
```
