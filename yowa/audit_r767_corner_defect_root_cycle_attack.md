# Independent hostile audit of R-767A corner-defect root-cycle reduction

## 0. Verdict

**ACCEPT, WITH THE EMPTY-FACE, SECOND-ROOT-OCCURRENCE, AND GATE-SCOPE
FIREWALLS ESSENTIAL.**

The corrected R-767A reduction is sound.  The complete side-corner
transpose defect first telescopes to a finite sum of transverse all-two
cycle terms with one fixed centered inserted color

```text
d=(U^[p_i(L)]-U^[p_i(R)])f.                        (0.1)
```

Taking the matching row first and then normalizing the remaining row at the
inserted occurrence label gives, after removal of the empty face, the exact
full-top tail

```text
D_n(kappa)
 =<U^[q_w(n)]f_y,
    P_0 M_d V_kappa P_top h_n>.                    (0.2)
```

Both vectors in (0.2) are weakly null.  This is the same operator type as
the R-766B reverse-`HA` obstruction, but it is not the same registered
incidence chart.  The transverse root cycle remains all-two: the second
occurrence of the normalized label is still present in a remote quadratic
payload.  Recoloring the inserted occurrence does not create a singleton
fiber.  Therefore the existing non-all-two `G_PG-HA` statement does not
logically cover (0.2).

The independently checked ledger is

```text
four-corner flat difference
 -> one antisymmetric flat coboundary;                        PROVED

polynomial response difference
 -> finite sum of one-d-insertion cycle terms;                PROVED

one-insertion physical scalar
 -> product of coordinate means + full-top tail (0.2);        PROVED

product of coordinate means
 -> zero;                                                     PROVED
                                                    asymptotically, not exact

all remote centered payloads and the leaf vector
 -> weakly zero;                                              PROVED

root-cycle incidence after recoloring
 -> non-all-two singleton incidence;                          FALSE

registered G_PG-HA alone
 -> root-cycle coefficient tends to zero;                     NO ARROW

G_PG-synchronized-root
 -> both the singleton and root-cycle coefficients decay;     SUFFICIENT,
                                                              OPEN

K_(kappa,d) compact for nonzero d
 -> kappa=mu^[r];                                             PROVED,
                                                              too strong.
```

No graph-origin counterexample and no multiple-mixing theorem is obtained.

The frozen primary is

```text
r767_corner_defect_root_cycle_attack.md
  843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553

verify_r767_corner_defect_root_cycle_attack.py
  233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f

corner_defect_root_cycle_attack_r767.sha256
  59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35
```

---

## 1. Legal cluster order and incidence

For a one-insertion term, the active incidence partitions are two
transverse perfect matchings

```text
P=ker A,                    Q=ker theta.             (1.1)
```

Taking the `P` matching row first is the correct physical order.  Its
literal separated graph joinings have an ordinary cluster `kappa`; mixing
below order `r` makes every proper marginal of `kappa` product.  No abstract
proper-product joining is substituted for that cluster.

Let `x_*` carry the inserted color, let `a_*=A(x_*)`, let `y` be its mate in
the `P` edge, and set

```text
v=theta(x_*),                 w=theta(y).            (1.2)
```

Transversality means the `P` edge is not a `Q` loop, so `w!=v`.  Normalize
the remaining row by

```text
q_j(n)=p_j(n)-p_v(n).                                (1.3)
```

The distinguished matching payload is then exactly

```text
g_(a_*,n)=d U^[q_w(n)]f_y.                          (1.4)
```

The second matching `Q` is all-two.  Thus label `v` has one further
occurrence, and that occurrence lies on one unique remote `P` edge.  This
fact is the decisive difference from the R-507/R-766B singleton chart.

The opening of Section 4 restricts to the surviving centered occurrence
colors in the full-top Hoeffding sector.  That restriction is essential.
Constants and lower components must already have been routed to their
proper-image, proper-face, or non-all-two ledgers; the weak-null argument is
not a theorem for an arbitrary uncentered escaping mate.

---

## 2. Weak-null audit

There are two kinds of remote `P` edge.

1. If neither endpoint has label `v`, its labels `i,j` satisfy

   ```text
   |q_i(n)|, |q_j(n)|, |q_i(n)-q_j(n)| ->infinity.  (2.1)
   ```

   Against a fixed bounded test `phi`, mixing of order at most three gives

   ```text
   int phi U^[q_i(n)]f_i U^[q_j(n)]f_j dmu ->0.     (2.2)
   ```

2. The unique remote edge containing the other occurrence of label `v`
   has one fixed factor after (1.3).  Write its other label as `u!=v`.  Its
   pairing against `phi` is an ordinary two-point mixing coefficient between
   the fixed bounded product `phi f_v` and the centered escaping color
   `U^[q_u(n)]f_u`, so it also tends to zero.

Subtracting the scalar mean preserves weak convergence.  Hence every
centered remote matching payload `g_(a,n)^0` is weakly null and uniformly
bounded in `L2`.  For

```text
h_n=tensor_(a!=a_*)g_(a,n)^0,                      (2.3)
```

pairing with an elementary remote tensor factorizes into scalar pairings.
Tensor density and the uniform norm bound then give `h_n->0` weakly in the
remote product space.

The mate color `f_y` is centered and `w!=v`, so ordinary mixing also gives

```text
U^[q_w(n)]f_y ->0 weakly.                           (2.4)
```

The fixed insertion color (0.1) is centered even when its precursor `f`
is not, because the two translates have the same integral.  It is bounded
in the frozen polynomial catalogue.

---

## 3. Empty face and exact operator normal form

Product proper marginals give the exact mean/top decomposition

```text
J_n^Delta(kappa)
 =product_(a<r) int g_(a,n)dmu
  +D_n(kappa).                                      (3.1)
```

Every nonempty proper centered face is exactly zero.  The empty face is not
zero identically: it is the product of the coordinate means.  Each mean is
a separated two-point correlation (or a fixed-factor/escaping-factor
correlation on the second-root edge), hence tends to zero.  Consequently
the first term in (3.1) is `o(1)`.  This is the precision repair incorporated
in the frozen primary as formula (4.6a).

On the full remote top tensor, let

```text
V_kappa:L2(mu^[r-1])->L2(mu)
```

be conditional expectation from the other matching coordinates to
coordinate `a_*`.  The full-top moment equals the pairing of the centered
distinguished payload with `V_kappa h_n`.  The scalar mean subtracted from
`d U^[q_w(n)]f_y` pairs to zero against the centered output.  Pairing the
remaining multiplication factor with the centered leaf vector yields

```text
D_n(kappa)
 =<U^[q_w(n)]f_y,
    P_0 M_d V_kappa P_top h_n>.                    (3.2)
```

Thus the operator

```text
K_(kappa,d)=P_0M_dV_kappa P_top:
 tensor_(a!=a_*)L2_0(mu) -> L2_0(mu)               (3.3)
```

is correctly typed.  For complex response arms, the inherited conjugation
changes the multiplication adjoint convention but not the domain, range, or
compactness argument.

Both sides of (3.2) are weakly null.  Boundedness of (3.3), positivity of a
relative square, or WAP of the decoupled two-parameter table does not control
their synchronized diagonal.

---

## 4. Compactness scope

The R-766B compactness-collapse theorem applies with the fixed leaf weight
`f=d`.  If `d!=0`, then

```text
P_0M_dV_kappa P_top compact
 <-> V_kappa P_top=0
 <-> kappa=mu^[r].                                  (4.1)
```

All hypotheses are present: `kappa` is diagonally invariant, its proper
marginals are product, `T` is mixing, and `d` is one nonzero bounded frozen
color.  If `d=0`, the particular insertion term vanishes and no conclusion
about `kappa` follows; the primary correctly conditions (4.1) on `d!=0`.

Compactness therefore cannot be inferred as a local side-corner gain.  It
would erase the entire order-`r` cluster defect, exactly as in R-766B.

---

## 5. Why current `G_PG-HA` is not enough

The registered `G_PG-HA` has a surjective non-all-two incidence map.  Its
singleton label occurs only at the inserted/leaf occurrence.  After
normalization, no second occurrence of that label remains in the remote
tensor.

The R-767A root cycle has a transverse perfect matching `Q`; every label,
including `v`, has degree two.  Replacing the color at `x_*` by `d` leaves
all incidence degrees unchanged.  Visually deleting the root vertex would
create degree-one path endpoints, but the telescoping identity deletes no
coordinate or occurrence.  Marginalizing an actual coordinate would discard
the full-top term, while conditioning retains an arbitrary full-top
operator.

Nor can one split label `v` into a new singleton label without changing the
times: the two new labels would carry the same normalized time, violating
the pairwise-separated row required by `G_PG-HA`.  Absorbing the fixed second
root occurrence into its remote matching payload gives exactly the weak-null
sequence audited in Section 2, not a legal relabeling of the incidence map.

Therefore

```text
registered G_PG-HA -> root-cycle decay
```

has no established logical arrow.  The proposed
`G_PG-synchronized-root` is a genuine stability extension covering the two
explicit physical families of coefficients; it is not claimed proved and
does not rename either family as the other.

---

## 6. Final scope

R-767A successfully merges the analytic form of the non-all-two and
root-cycle obstructions.  It does not merge their incidence hypotheses or
prove decay of the common synchronized coefficient.  Its finite positive
cyclic calculation is only a stress against algebraic cancellation, not a
literal off-diagonal graph cluster.

The corrected handoff is therefore honest:

```text
corner transpose defect
 -> finite sum of synchronized-root graph coefficients;       PROVED

those coefficients ->0;                                       OPEN

hard-atom transfer;                                           separate R767B/C

later compatible swaps, release, terminal contradiction;      OPEN.
```

The primary is accepted in exactly this scope.
