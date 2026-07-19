# R-916: independent hostile audit of the R-914 all-arity interval-entropy reduction

## 0. Verdict

**PASS / THE FINITE-VALUED PURE-TENSOR RE-EXPOSURE OCCURS AT THE LEGAL
PRE-ROW-STAGE / MIXING THROUGH ORDER `s` IS USED ONLY ON `s` FIXED
READERS / THE COMPLEX COVARIANCE AND PINSKER CONSTANT ARE CORRECT / THE
MOVING OUTPUT IS CONTROLLED BY `3s` TRANSLATES OF ONE FIXED FINITE
PARTITION / THE ALL-ARITY PARITY LAW HAS EXACTLY THE CLAIMED GLOBAL
ORDER-`s` LOWER FACES AND SATURATES THE TOTAL-CORRELATION ENDPOINT / ONE
SIGNED SUPERLACUNARY GAP TRACK GIVES THE STATED `K^2`, `K^6`, AND `K^7`
BOUNDS / THE TEMPORAL REDUNDANCY DEFICIT, EVERY STRICT GATE `G_s`, AND
UNIVERSAL MULTIPLE MIXING REMAIN OPEN.**

The frozen R-914 primary survives independent hostile audit.  Its real
positive result is an all-finite-arity extension of the audited R-904
fixed-palette observation: at each fixed least failed order `s+1`, the
strict scalar packet obstruction can be represented using fixed
finite-valued readers, and every length-`N` three-row Schur output is
measurable from only `3s` interval names of one fixed partition.  Hence its
entropy is uniformly `o(N)` even when the triple is chosen after `N`.

This does not tensorize the uniformly positive one-site mutual information.
For every frozen triple the exact total-correlation identity instead forces
almost complete temporal screening.  R-914 correctly isolates a *linear
deficit* from that screening as a sufficient missing lemma and explicitly
leaves it unproved at every arity.

The primary checker and every entry of
`all_arity_interval_entropy_attack_r914.sha256` pass.  The independent
R-916 checker freezes the primary bytes, uses different rational parameters,
checks complex conjugations exactly over rational pairs, exhausts global
order-`s` faces for several arities, evaluates the pure `2s` cumulant,
checks the constant-word total-correlation identity, and attacks the signed
packing bound with irregular superlacunary tracks and overlapping intervals.

---

## 1. Frozen provenance and scope

The primary manifest
`all_arity_interval_entropy_attack_r914.sha256` has SHA-256

```text
5b99148f090b8fabebc5bbce53c7d1e23f624a6b7933921279b05d73f2515014.
```

It freezes the primary report and checker as

```text
c5c55a0ea576c2b0ea2e4ec832c7bab10879e92596d54ef323982213d8139c26
  r914_all_arity_interval_entropy_attack.md

d3f4042bb3cec9efb8b61de100407e76276126ed16751702560273a87a66d908
  verify_r914_all_arity_interval_entropy_attack.py
```

and pins the audited R-871/R-875 reduction, the R-904/R-906 fixed-palette
case, and the R-907/R-910 and R-909/R-913 entropy and packing analyses.  The
primary checker prints

```text
R-914 all-arity interval-entropy checks: PASS
Finite palette, 3s accounting, parity/TC and K^2 packing: PROVED
Temporal redundancy deficit, every G_s, and multiple mixing: OPEN
```

The manifest verifies every entry.  R-916 does not alter either primary
file.

The scope is one fixed finite `s>=2`.  Constants and tail thresholds may
depend on `s` and on the exposed tensor.  There is no uniformity claim as
`s->infinity`, no graph counterexample, and no completed induction step.

---

## 2. The finite-valued exposure is legal

After Pinsker-first localization and formation of the nonproduct cluster,
R-871 provides the bounded linear contraction

```text
K_top:H^(tensor s)->H,                 H=L2_0(mu),
K_top!=0.                                                   (2.1)
```

Let `D_fin` be the centered finite-essential-range functions.  Simple
functions are dense in `L2`; subtracting the mean preserves finite range,
so `D_fin` is dense in `H`.  Therefore the algebraic span of

```text
phi_1 tensor ... tensor phi_s,          phi_a in D_fin       (2.2)
```

is dense in the completed Hilbert tensor product.  If `K_top` killed every
pure tensor in (2.2), linearity would kill their algebraic span and
continuity would kill all of `K_top`.  Thus at least one such pure tensor
has nonzero response.  No cancellation issue remains: a nonzero image of a
finite sum has a summand with nonzero image.

This choice is made after the cluster channel exists but before graph rows
are recursively thinned.  R-914 does not round a witness already frozen on
a selected tail.  R-871's weak graph convergence, same-row norm calculation,
and signed Gram selector can therefore be rerun on this new fixed tensor.
Its all-arity norm-one exclusion applies to every bounded centered pure
tensor with nonzero response, so it gives the strict parameter

```text
0<theta=||K_top v||_2^2/||v||_2^2<1.                       (2.3)
```

This is the exact legal order required by R-871; the audit found no
post-selection quantization.

---

## 3. Mixing order and signed tail quantifiers

For one packet row,

```text
||product_a U^(n_(a,j)) phi_a||_2^2
 =int product_a U^(n_(a,j)) |phi_a|^2 dmu.                  (3.1)
```

There are exactly `s` fixed functions in (3.1), not `2s`.  Mixing through
order `s` gives the product of their means and hence the normalized norm
limit one.  The packet mean likewise contains exactly the `s` fixed
centered readers and tends to zero.  Crossed Gram entries contain `2s`
readers, but R-914 imports them only from weak graph convergence plus the
R-871 recursive selector; it never invokes `2s`-fold mixing.

The selector gives uniformity on the late tail.  Given `N`, one first fixes
the covariance and entropy tolerances and then chooses three rows late
enough that all their `3s` physical centers are mutually more than `3N`
apart.  The signed nature of the centers is harmless: only distances and
stationarity are used.  No limit with a frozen triple is exchanged with
this rows-after-`N` selection.

---

## 4. Complex covariance, fixed alphabets, and Pinsker

Use

```text
<f,g>=int conjugate(f)g dmu,
Cov(Z,V)=E[conjugate(Z-EZ)(V-EV)].                           (4.1)
```

For `X=xi_i`, `Y=xi_k-theta xi_j`, means `m_l=E xi_l`, and
`C_(p,q)=<xi_p,xi_q>`, direct expansion gives

```text
Cov(X,Y)
 =C_(i,k)-theta C_(i,j)
  -conjugate(m_i)(m_k-theta m_j).                           (4.2)
```

The coefficient `theta` is real and nonnegative, so no conjugate is missing
from the residual.  Uniform late Gram convergence and `m_l->0` make (4.2)
converge uniformly to `theta(1-theta)>0`.

All packets take values in one finite alphabet `A`; the residual takes
values in the fixed alphabet `A-theta A`.  If `p` is the joint law and
`q=p_X tensor p_Y`, then

```text
Cov(X,Y)=sum_(x,y)(p-q)(x,y) conjugate(x)y.                 (4.3)
```

Thus, with `M_X=max|A|` and `M_Y=max|A-theta A|`,

```text
|Cov(X,Y)|<=M_X M_Y ||p-q||_1.                             (4.4)
```

Natural-log Pinsker is `D(p||q)>=(1/2)||p-q||_1^2`, giving

```text
I(X;Y)>=delta_s^2/(2M_X^2M_Y^2)>0.                         (4.5)
```

The fixed witness makes every constant in (4.5) independent of the late
triple.  The independent checker verifies (4.2)--(4.3) exactly with
rational complex coordinates and separately verifies the Pinsker lower
bound on the parity law.

---

## 5. The `3s` interval bound is uniform in the moving triple

Let

```text
P=join_(a=1)^s sigma(phi_a).                                (5.1)
```

For each of the three rows and each of its `s` roles, the length-`N` output
uses one translate of a subpartition of `P_[0,N)`.  Hence the complete
pair block is measurable with respect to `3s` translated `P`-name
intervals.  Entropy subadditivity and stationarity give, with no
disjointness assumption,

```text
H(W_[0,N))<=3s H(P_[0,N)).                                 (5.2)
```

Zero entropy of the scalar generator gives `H(P_[0,N))=o(N)`.  The right
side of (5.2) contains neither the row indices nor their diameter, so the
bound remains uniform when rows are chosen after `N`.  Counting `3s`
intervals does not assert independence of those intervals and uses no
`3s`-fold mixing.

For an integer interval of real diameter at most `CN`, its name length is
at most `floor(CN)+1` (and may harmlessly be bounded by `ceil(CN)+1`).
This rounding convention leaves every `o(N)` estimate unchanged.

---

## 6. Total correlation and the exact remaining gate

For a frozen stationary finite pair process `W_t=(X_t,Y_t)`, define

```text
TC_N(Z)=sum_(t<N)H(Z_t)-H(Z_[0,N)).                         (6.1)
```

Expanding all three block entropies gives the identity

```text
I(X_[0,N);Y_[0,N))
 =N I(X_0;Y_0)-TC_N(X)-TC_N(Y)+TC_N(W).                    (6.2)
```

Thus R-914's

```text
Omega_N=TC_N(X)+TC_N(Y)-TC_N(W)                            (6.3)
```

satisfies `I_N=N I_0-Omega_N` exactly.  Since every fixed output is a
finite factor of the zero-entropy system, `I_N/N->0`, and consequently
`Omega_N/N->I_0` for every frozen triple.  This is screening, not a linear
lower bound.

R-914 correctly asks for triples chosen after `N` on which `Omega_N` has a
uniform linear deficit from `N I_0`.  Such a deficit is sufficient to
contradict (5.2), but it is not derived from the one-site information or
from Shannon inequalities.  The report labels this assertion open for
every `s`, and correctly warns that proving it only for `s=2` would not
delete the extra fixed roles at higher arity.

---

## 7. All-arity parity lower faces and temporal saturation

For a fair root sign `S`, independent biased signs `B_l` with mean `rho`,
and independent fair masks `A_(a,l)`, R-914 defines

```text
Z_(a,l)=A_(a,l)                                      (a<s),
Z_(s,l)=S B_l product_(a<s)A_(a,l),
H_l=product_(a=1)^s Z_(a,l)=S B_l.                         (7.1)
```

Conditional on `S`, different rows are independent.  In any selection of
at most `s` variables from the root and all row roles, either every selected
row is incomplete, in which case one omitted fair mask makes that row
uniform even conditional on `S`, or one full row of `s` roles is selected,
in which case cardinality leaves no other variable and the fair root masks
its parity.  Therefore every global marginal of size at most `s` is the
fair product law.  This includes cross-row selections and selections that
contain `S`.

For distinct rows,

```text
E H_l=0,       E H_l^2=1,       E(H_l H_q)=rho^2=theta.     (7.2)
```

The complete two-row `2s`-role moment is `rho^2`.  Every nontrivial
partition of those `2s` variables has a block of size at most `s`; its
cumulant vanishes by the controlled product face.  Hence the full moment is
the pure `2s` cumulant, exactly as scoped.

Repeating every sign as a constant word gives

```text
I(X_[0,N);Y_[0,N))=I(X_0;Y_0)=gamma,
Omega_N=(N-1)gamma.                                         (7.3)
```

Thus the total-correlation endpoint can be saturated despite strict
one-site covariance and all controlled lower faces.  The construction is
horizon-dependent and nonmixing; R-914 explicitly denies a stationary
same-one-`T` graph realization.  It is a firewall to generic entropy
tensorization, not a counterexample.

---

## 8. One-gap `K^2`, `K^6`, and `K^7` packing

Full within-row separation makes

```text
d_j=n_(2,j)-n_(1,j),             |d_j|->infinity.            (8.1)
```

One sign class is infinite.  Thinning it gives positive
`e_j=sigma d_j` with `e_(j+1)>3e_j`; all strict Gram and separation
properties survive subsequences.

If a common translation places every center of row `j` in a union `U` of
`K` intervals of diameter at most `L`, then in particular

```text
d_j in U-U.                                                  (8.2)
```

The symmetric set `U-U` is covered by at most `K^2` difference intervals,
each of diameter at most `2L`.  For eligible tail gaps `e_j>L`, any two
have distance greater than `2L`, so each difference interval contains at
most one.  This proves the row bound `K^2`; overlap among difference
intervals only lowers the count.

At most `(K^2)^3=K^6` ordered triples can be formed.  For one fixed triple,
anchors separated by at least `r_N` send any one fixed endpoint to
`r_N`-separated positions in `U`, of which there are at most

```text
K(1+CN/r_N).                                                (8.3)
```

Multiplying gives the deliberately coarse bound

```text
K^7(1+CN/r_N).                                              (8.4)
```

For fixed `K,C` and `r_N->infinity`, division by `N` tends to zero.  The
quantifier is separation of the anchors within each fixed triple; R-914
does not assert that every dense family has this property.  It also says
nothing about a number of compression intervals growing with `N`.

---

## 9. Final audit ledger

```text
primary checker and complete manifest                               PASS
legal pre-row finite-valued pure-tensor exposure                     PASS
same-row norm and mean use only mixing through order s               PASS
crossed Gram imported without 2s-fold mixing                         PASS
complex covariance convention and fixed-theta residual               PASS
Pinsker L1 constant and uniform fixed alphabets                       PASS
uniform 3s fixed-partition interval entropy                           PASS
exact TC identity and frozen-triple screening                         PASS
global all-arity <=s parity faces and pure 2s cumulant                PASS
constant-word O(1) block information firewall                        PASS
signed one-gap K^2 / triple K^6 / anchor K^7 packing                 PASS

linear moving temporal-redundancy deficit                            OPEN
strict graph gate G_s for any s                                      OPEN
least-failed-order induction / universal multiple mixing             OPEN
same-one-T graph counterexample                                      NONE.
```

R-914 may therefore be used as an audited all-arity fixed-palette and
uniform interval-entropy reduction.  Its exact surviving bottleneck is
unchanged: prove that literal fully separated powers of fixed centered
readers of one mixing zero-entropy generator cannot screen the strict
synchronous Schur dependence at essentially every temporal anchor.
