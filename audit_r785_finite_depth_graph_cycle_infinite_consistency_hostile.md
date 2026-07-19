# Hostile audit of R-785: finite graph depth is not cofinal consistency

## 0. Verdict

**PASS after one material scope repair.**  The ternary leaf expansion, the
locked-slope cross ledger, the finite graph-map typing, the long-block
residual and the finite-cutoff lower bound are correct.  They prove a sharp
finite-depth no-uniform-modulus statement and nothing cofinal.

The original verdict said that after freezing the constructed data and
sending the depth past the block scale, Bernoulli mixing "removes the
coefficient."  Taken leafwise this is false: the start address `x=0` keeps
one displacement equal to `R`, so its individual coefficient can persist.
The primary has been repaired to state and prove the exact conclusion:

```text
the normalized packet tends to zero,
while at most O_(R,L)(1) exceptional leaves may persist.       (0.1)
```

Their density is `O_(R,L)(2^(-d))`.  This correction strengthens the
finite-versus-cofinal boundary and does not weaken the main R-785 verdict.

The corrected primary checker, primary manifest, this audit checker and
both audit manifests pass.  No universal multiple-mixing theorem and no
graph-origin counterexample is obtained.

---

## 1. Independent recursion audit

Write

```text
C_d=(3^d-1)/2,       epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
K_d={M_d-x:x in W_(d-1)}.                           (1.1)
```

For `q<D`, split a depth-`D` start uniquely as

```text
x=x_old+z,
x_old in W_(q-1),
z=sum_(j=q-1)^(D-2)theta_j3^j.                     (1.2)
```

Then

```text
k_D=M_D-x=(M_q-x_old)+c_z,
c_z=M_D-M_q-z.                                     (1.3)
```

This proves the disjoint packet decomposition in R-785 (1.4).  The payload
shift

```text
L_z=C_D-C_q-2z=2c_z+epsilon_D-epsilon_q            (1.4)
```

gives, by checking the two exponents separately,

```text
A_(k+c_z)^(epsilon_D)(xi)
 =U^(-c_z)A_k^(epsilon_q)((I tensor U^(L_z))xi).   (1.5)
```

Covariance of `Q` and the centered-square map yields the leaf expansion
without changing coefficients.  If `w-z=n`, direct subtraction gives

```text
c_z-c_w=n,             L_w=L_z-2n,                (1.6)
```

and hence the cross term

```text
<H_q(xi_(L_z)),V^nH_q(xi_(L_z-2n))>.              (1.7)
```

The two tests in (1.7) genuinely move on the locked slope.  Replacing either
one by a fixed test would be an unlicensed quantifier exchange.

### 1.1 Far-energy extraction

If the barycenter of `N` vectors of norm at most `B` has norm at least
`eta`, and `p` is the proportion of ordered pairs with real inner product
at least `eta^2/4`, then

```text
eta^2<=pB^2+(1-p)eta^2/4,
p>=3eta^2/(4B^2-eta^2)>0.                          (1.8)
```

For each fixed integer difference and each `z` there is at most one `w`.
Thus only `(2A+1)N` of the `N^2` pairs have `|w-z|<=A`.  The positive-density
set from (1.8) consequently contains differences escaping every fixed
window.  R-785 Lemma 2.1 is correct; it does not claim that the moving test
in (1.7) becomes fixed.

---

## 2. Literal graph-map typing

For the graph row

```text
lambda_R=(id,T^R,T^(2R))_*mu                       (2.1)
```

the two-coordinate remote marginal is

```text
nu_R=(T^R,T^(2R))_*mu.                             (2.2)
```

It is not `mu tensor mu` at a finite row.  On the correct domain

```text
Q_R:L2(nu_R)->L2(mu),
(Q_Ra)(x)=a(T^Rx,T^(2R)x),                         (2.3)
```

change of variables against the pushforward law proves

```text
||Q_Ra||_(L2(mu))=||a||_(L2(nu_R)).                (2.4)
```

Point evaluation on the graph proves positivity, unitality and
multiplicativity, while commutation of powers of one transformation gives

```text
Q_R(U tensor U)=UQ_R.                              (2.5)
```

Thus R-785 does not use the unbounded diagonal restriction from
`L2(mu tensor mu)`.  The three charts `(0,R,2R)`, `(-R,0,R)` and
`(-2R,-R,0)` are genuine rerootings of the same row, and multiplication
commutativity gives the advertised finite zero-holonomy identities.

---

## 3. Long-block calculation

The clipped sign block has

```text
f_L=phi_floor(sqrt(L))(sum_(j=1)^L X_j)/sigma_L,
int f_L=0,             int f_L^2=1,                (3.1)
```

and similarly for the independent `Y` lane.  The central limit theorem
gives `sigma_L asymp sqrt(L)` and hence a uniform `L_infinity` bound.  The
one-Lipschitz clipping and the `2|n|` boundary signs give

```text
||U^nf_L-f_L||_2=O(sqrt(|n|/L))                    (3.2)
```

uniformly on each prescribed finite window.  The fourth moment has a
strictly nonconstant Gaussian clipped-square limit, so

```text
||h_L||_2^2=(int f_L^4)^2-1 ->gamma_*>0,
h_L=f_L^2g_L^2-1.                                  (3.3)
```

For `A_(d,k)=(U^(-k)f_L)(U^(k+epsilon_d)g_L)`, the graph pullback is

```text
Q_RA_(d,k)
 =(U^(R-k)f_L)(U^(2R+k+epsilon_d)g_L).             (3.4)
```

Independence of the lanes and expansion of the two centered products give
exactly

```text
<U^(-M_d)h_L,|Q_RA_(d,k)|^2-1>
 =C_L(R-k+M_d)C_L(2R+k+epsilon_d+M_d)-1.           (3.5)
```

For fixed `D,R`, choose `L` so large that every displayed shift lies in the
almost-invariant window.  Both `C_L` factors approach `int f_L^4`, uniformly
over the finite tree, and (3.5) approaches (3.3).  The uniform positive
cutoff is therefore valid.

The three physical times are

```text
-M_d,              R-k,              2R+k+epsilon_d. (3.6)
```

Since `0<=k<=M_d` in the canonical packet and
`R>S+2M_D+2`, every pairwise gap exceeds `S`.  Thus the construction does
not conceal a finite collision.

At top depth the leaf square differs in `L2` from the one common `h_L` by
`o_(L;D,R)(1)`.  Every cross covariance is consequently positive, including
newest-digit-separated leaf pairs.  This is a valid finite graph
realization of the locked slope, not a fixed-test mixing coefficient.

---

## 4. Exact finite/cofinal boundary

The order of choices is binding:

```text
(D,S) first  -> R>S+2M_D+2 -> L much larger than D,R
             -> f_L,g_L,h_L.                       (4.1)
```

Thus neither the graph row nor the observables are held fixed while
`D->infinity`.  Moreover `nu_R` is the singular graph marginal at that one
row; it is not already the product remote law of a separated WOT limit.

The repaired primary Section 3.4 computes what happens if the data really
are frozen.  With `x=M_d-k`,

```text
a_(d,k)=C_L(R+x)C_L(2R+C_d-x)-1.                   (4.2)
```

For a length-`L` Bernoulli block, `C_L(n)=1` whenever `|n|>=L`.  Since

```text
2R+C_d-x>=2R+3^(d-1),                              (4.3)
```

the second factor is eventually one for every leaf.  The first can differ
from one only for the bounded set `x<L-R`.  Hence

```text
# exceptional leaves <=max(L-R,0),
2^(-(d-1))sum_(k in K_d)|a_(d,k)| ->0.             (4.4)
```

The leaf `x=0` shows why leafwise disappearance is too strong; its first
gap remains `R`.  Its normalized weight is `2^(-(d-1))`.  This exact count,
not a qualitative appeal to all-order Bernoulli mixing, proves the required
scope boundary.

Consequently the construction establishes only

```text
every finite recursion/cycle catalogue
 -> admits cutoff-dependent literal graph data with a positive packet;

one fixed payload + one cofinal separated graph compiler
 -> persistent packet;                                      NOT SHOWN. (4.5)
```

There is no diagonal selection which keeps the same `f_L,g_L,h_L` while
also allowing `R,D,L` to follow (4.1).  A sequence of different witnesses
for every cutoff is not one counterexample witness.

---

## 5. Audit ledger

```text
ternary packet decomposition and payload shift;                   PASS
locked-slope cross coefficient;                                   PASS
positive-density far-pair extraction;                             PASS
correct graph marginal/domain/norm;                               PASS
multiplicativity, covariance and reroot charts;                    PASS
long-block normalization and almost invariance;                   PASS
exact residual and finite pairwise separation;                    PASS
uniform positive residual for each prescribed finite cutoff;      PASS
positive far leaf cross term on that cutoff;                       PASS

frozen data -> every individual leaf vanishes;                   FALSE
                                      repaired to normalized packet

frozen data -> normalized packet tends to zero;                   PASS
one fixed data set independent of D,S;                              NO
one cofinal separated graph-WOT obstruction;                        NO
counterexample to multiple mixing;                                  NO
universal affirmative proof;                                       NO.
```

The exact remaining target remains
`G_infinite-branch-graph-consistency/transfer`: a same-row cofinal release
or strong compact tightness for one fixed-data locked-slope compiler.  No
finite graph-cycle audit supplies it.

## Frozen primary

```text
r785_finite_depth_graph_cycle_infinite_consistency_firewall.md
verify_r785_finite_depth_graph_cycle_infinite_consistency_firewall.py
finite_depth_graph_cycle_infinite_consistency_r785.sha256
```
