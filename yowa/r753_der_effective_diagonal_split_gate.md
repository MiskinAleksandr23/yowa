# R-753: DER/effective diagonal versus the normalized split gate

## 0. Verdict

Grant the strongest scalar input left by R-750/R-752 on infinitely many
depths: an actual physical interleaved word kernel on one common
pairwise-separated proper-face graph row, with

```text
T_d=Re<e_d,B_de_d>>=tau>0,
D_d=N_d^(-1)sum_w Re B_d(w,w)=o(1).                (0.1)
```

No `G_feat` factorization is needed.  The deleted scalar `T_d-D_d` groups
exactly into a positive unit unordered-edge coefficient with only the
constant factor

```text
c_N=2sqrt(M_d)/N_d=sqrt(2(N_d-1)/N_d).             (0.2)
```

Thus `DER + D=o(1)` closes the entrance to the **physical all-common-edge
node**.  It does not close `G_split`.

For the R-738 address partitions, one adjacent normalized split still asks
for

```text
S_d(new)=sqrt(M_d)S_d(old)
          +o(M_d^(-(R-k-1)/2)),                    (0.3)
```

when the old partition has `k` blocks.  Equality or `o(1)` control of the
raw sums loses a factor `M_d^(-1/2)` in normalized amplitude.  From the
all-common-edge node to the discrete node there are `R-1` splits and the
total raw amplification is `M_d^((R-1)/2)`.  The finite conditional-
expectation stress of R-738 permits energy loss `M_d^(-1)` per split.

There is a sharper probability-law stress obtained from R-752.  It is
invariant, noncompact, a genuine conditional expectation, and its
factor-relative square is product on every proper physical-role face.  It
has an exactly retained unit common-edge flat and effective edge diagonal
`1/M`, but its unrestricted rolewise pair-flat response is `M^(1-t)` and
its complete-injective pair response is exactly zero.  Hence no theorem
based only on response, effective diagonal, positivity, invariance,
conditional expectation or proper faces can prove `G_split`.

That stress uses independent Bernoulli word tracks and is not a separated
graph cluster of its all-orders-mixing marginal.  It therefore does not
refute an origin-sensitive theorem under the full graph hypothesis in
(0.1).  The exact remaining input is a normalized rematching inequality for
the actual one-`T` coefficient field.

No multiple-mixing theorem or counterexample is claimed.

---

## 1. DER gives the common-edge node without G_feat

Let `B=(B(u,v))_(u,v in [N])` be the actual finite polarized word kernel and
put `e_N=N^(-1/2)1`.  Define

```text
T_N=Re<e_N,Be_N>,
D_N=N^(-1)sum_u Re B(u,u),
E_N=T_N-D_N=N^(-1)sum_(u!=v)Re B(u,v).             (1.1)
```

For the unordered edge `a={u,v}`, put

```text
gamma_a=1/2 Re[B(u,v)+B(v,u)],
M=binom(N,2),
Q_all=M^(-1/2)sum_a gamma_a.                       (1.2)
```

Then exactly

```text
E_N=(2/N)sum_a gamma_a
   =(2sqrt(M)/N)Q_all=c_NQ_all.                    (1.3)
```

### Proposition 1.1 (factor-free common-edge entrance)

If `T_N>=tau` and `D_N=o(1)`, then

```text
Q_all>=tau/c_N-o(1),                               (1.4)
```

so `liminf Q_all>=tau/sqrt(2)>0`.  This conclusion needs neither a common
feature space nor sidewise Hilbert--Schmidt estimates.

If every entry of `B` is the declared coefficient of one common physical
graph row, (1.2) is a finite marked scalar grouping on that same row.  It is
not itself a joining, but no graph provenance is lost.  Finite payload
polarization and orientation grouping contribute only depth-independent
constants, exactly as in R-746.

The conclusion is only the all-common-edge address node.  Equation (1.3)
changes the two word labels `u,v` into one edge label shared by all physical
role slots.  It does not create independent edge labels for different roles.

---

## 2. Exact normalized rematching inequality

Use the R-738 notation with `R=2t` edge-role slots and `M` unordered word
edges.  For a partition `pi` with `k` blocks,

```text
Q_d(pi)=M^((R-k)/2)S_d(pi),                         (2.1)
```

where `Q_d` is the unit address coefficient and `S_d` is the literal raw
R-519-weighted sum.  Let

```text
pi_0=pi_all, pi_1,...,pi_(R-1)=pi_disc             (2.2)
```

be any adjacent-split chain, so `|pi_j|=j+1`.  Put `Q_j=Q_d(pi_j)` and
`S_j=S_d(pi_j)`.  The exact defect at split `j` is

```text
Q_(j+1)-Q_j
 =M^((R-j-2)/2)[S_(j+1)-sqrt(M)S_j].               (2.3)
```

Therefore normalized stability `Q_(j+1)-Q_j=o(1)` is equivalent to

```text
S_(j+1)-sqrt(M)S_j=o(M^(-(R-j-2)/2)).              (2.4)
```

If instead `S_(j+1)=S_j`, then

```text
Q_(j+1)=M^(-1/2)Q_j.                               (2.5)
```

Thus the exact cumulative raw scales are

```text
pi_all -> pi_pair:    M^((t-1)/2),
pi_pair -> pi_disc:   M^(t/2),
pi_all -> pi_disc:    M^((R-1)/2).                 (2.6)
```

These are identities, not losses that positivity can absorb.

### Proposition 2.1 (conditional split closure)

Suppose Proposition 1.1 supplies `Re Q_0>=a>0` on infinitely many depths.
Assume all nodes in (2.2) use one fixed physical cut/compiler and satisfy

```text
I_d^split=sum_(j=0)^(R-2)|Q_(j+1)-Q_j|=o(1).       (2.7)
```

Then `Re Q_(R-1)>=a-o(1)`.  If the payloads lie in one uniformly bounded
R-733 cell-projective class, the collision and complete-injective endpoint
theorems give `Q_(R-1)=o(1)`, a contradiction.

For mere positivity, the minimal one-sided replacement for (2.7) is

```text
sum_(j=0)^(R-2) Re(Q_(j+1)-Q_j)>-a+epsilon         (2.8)
```

for some `epsilon>0`.  The still weaker direct formulation simply asks for
a positive normalized discrete/CI coefficient.  None of (2.7), (2.8), or
that direct lower bound follows from (0.1).

No all-depth summability issue is hidden here: `R=2t` is fixed.  The missing
uniformity is in the moving depthwise coefficient field and in the exact
`sqrt(M)` normalization.

---

## 3. Sharp Hilbert and conditional-expectation losses

For cumulative partition vectors, R-738 proves

```text
<v_(pi_j),v_(pi_(j+1))>=M^(-1/2),
<v_(pi_0),v_(pi_j)>=M^(-j/2).                      (3.1)
```

Consequently the positive rank-one contraction

```text
P_all=|v_(pi_0)><v_(pi_0)|                         (3.2)
```

has energy

```text
<v_(pi_j),P_all v_(pi_j)>=M^(-j).                  (3.3)
```

R-738 realizes this compression on first chaos by an actual finite
conditional expectation.  Hence PSD and conditional-expectation structure
permit a factor `M^(-1)` energy loss at the first split and
`M^(-(R-1))` at the discrete cumulative node.  Positivity supplies no
nonvanishing split angle.

The physical graph tag might impose additional identities not present in
this finite stress.  No registered one-`T` identity does so: pure-power
chronology reorders fixed labels, whereas a split introduces a new
independently summed edge label and changes its unit normalization.

---

## 4. An invariant proper-face stress at the DER/D scale

The R-752 independent-track construction can be lifted one degree to the
exact edge scale.  Fix `t>=2` and `N>=3`.  At each time let

```text
xi_(j,w) in {-1,1},       j in [t], w in [N],
F_w=product_j xi_(j,w),   S=sum_w F_w,
G=sigma(S_n:n in Z),      R_G=E(.|G).               (4.1)
```

The time arrays are iid.  For an unordered edge `a={u,v}` and a tuple of
role edges `bold a=(a_1,...,a_t)`, put

```text
H_(bold a)=product_(j=1)^t product_(w in a_j)xi_(j,w). (4.2)
```

### Lemma 4.1 (exact edge regression firewall)

```text
R_G H_(bold a)=0                  unless a_1=...=a_t, (4.3)

R_G H_(a,...,a)=A_N(S)
  =(S^2-N)/[N(N-1)].                                 (4.4)
```

#### Proof

Condition first on the complete vector `(F_w)_w`.  Different word columns
are independent.  In one column, the conditional expectation of a product
over a proper nonempty subset of the `t` role signs is zero; only the empty
product and the product of all `t` roles survive.  Hence (4.2) has nonzero
conditional expectation only when every used word belongs to every role
edge.  Since each role edge has two vertices, all `a_j` must be the same
edge `{u,v}`, and the surviving product is `F_uF_v`.

Exchangeability conditional on `S` makes `E(F_uF_v|S)` independent of the
edge.  From

```text
S^2=N+2sum_(u<v)F_uF_v
```

one obtains (4.4).  Conditioning on other times changes nothing.  QED.

For `M=binom(N,2)`, the exact fourth-moment identity gives

```text
||A_N(S)||_2^2=1/M.                                 (4.5)
```

Define the unit all-common-edge flat in one complete arm by

```text
x_all=M^(-1/2)sum_(a in E_N)H_(a,...,a)
      =(S^2-N)/(2sqrt(M)).                          (4.6)
```

Then

```text
R_Gx_all=x_all,             ||x_all||_2^2=1,
M^(-1)sum_a||R_GH_(a,...,a)||_2^2=1/M.             (4.7)
```

Thus the common-edge flat response is one and its effective edge diagonal
is optimal.

By contrast, the unrestricted rolewise edge flat

```text
x_pair=M^(-t/2)sum_(a_1,...,a_t)H_(a_1,...,a_t)    (4.8)
```

satisfies, by (4.3)--(4.5),

```text
||R_Gx_pair||_2^2=M^(1-t).                          (4.9)
```

If the sum in (4.8) is restricted to tuples whose `2t` endpoints are all
distinct, every surviving all-equal tuple is excluded, so

```text
R_Gx_CI=0.                                          (4.10)
```

Closing `G` under time shifts makes `R_G` invariant and noncompact.  Its
factor-relative square is nonproduct and has product law on every proper
subset of the `2t` physical roles: an incomplete replica misses one role,
whose independent signs one-time-pad every `F_w` and hence the factor.

This stress satisfies the strongest static analytic and proper-face inputs
at the exact split scale.  It is not the required graph model.  The
Bernoulli marginal mixes of all orders, so its nonproduct relative square
has separated graph provenance **CLOSED NO**.  Moreover its different word
tracks are not powers of one fixed payload.  The construction therefore
proves only that the missing implication must use the genuine graph origin
in (0.1).

---

## 5. Exact handoff

The final ledger is

```text
physical DER + effective diagonal o(1)
 -> positive normalized all-common-edge coefficient;          PROVED

DER/D + positivity/invariance/CE/proper faces
 -> normalized role rematching or CI lower frame;              CLOSED NO
                                                               without graph tag

actual one-T graph origin
 -> normalized split influence (2.7) or one-sided (2.8);       G_split OPEN

G_split + bounded R-733 payload compiler
 -> positive CI coefficient -> contradiction;                  PROVED
                                                               conditionally.
```

The exact missing inequality is (2.3)--(2.4): every new independent edge
sum must compensate one `sqrt(M)` unit-normalization factor.  Starting from
DER, no finite-feature provenance is needed; the unresolved information is
only the response-specific one-`T` rematching law.

