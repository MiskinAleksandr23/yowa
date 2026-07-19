# Independent hostile audit of R-768

## 0. Verdict

The frozen R-768 synchronized-root/equivariant-frame attack is
**ACCEPTED at its stated scope**.  Its two positive calculations are exact:

```text
K_(U^t f)=U^t K_f mathcal R^(-t),
K_(U^L f-U^R f)
 =U^L K_f mathcal R^(-L)-U^R K_f mathcal R^(-R),   (0.1)
```

and the max-orbit weights give a bounded positive frame for the grouped
self-square, retaining at least a factor `delta` of the rare-truncated
energy.  Neither calculation proves the desired physical coefficient
decays.

The first exact obstruction is a difference of two synchronized moving
diagonals.  A positive invariant parity joining with product proper
marginals realizes the special coboundary and gives coefficient exactly
one while both vector sequences are weakly null.  It lacks literal
separated graph origin, so it is a barrier to a soft operator argument, not
a counterexample to the graph-origin gate.

The second exact obstruction is a typing failure.  The max-orbit frame is a
swap-closed grouped catalogue with symmetric numerical weights.  Unless the
grouped law is exchangeable, it is not a transpose-invariant operator on
one Hilbert space, and it does not identify the physical cross chart
`C_L C_R^*`.  Same, independent, and opposite couplings with identical
one-arm data give cross responses `+1,0,-1`.

Thus the frozen conclusion is correct:

```text
special coboundary + weak nullness + proper marginals
 -> synchronized-root decay;                              FALSE as a
                                                        soft implication

max-orbit grouped frame
 -> positive fraction of grouped self-square;             PROVED

max-orbit grouped frame
 -> positive physical interleaved cross response;          NO ARROW

literal separated graph provenance
 -> synchronized-root decay;                              OPEN as
                                             G_PG-synchronized-root.
```

No graph-origin counterexample and no proof of multiple mixing is present.

The audited frozen primary is

```text
r768_synchronized_root_equivariant_frame_attack.md
  f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95
verify_r768_synchronized_root_equivariant_frame_attack.py
  7205a2ff32da996802e4d2b4b88b4f5b9affcb4fed04cb4107ac65919d8a6d1f
synchronized_root_equivariant_frame_attack_r768.sha256
  791cc248a31b431a5298063e3d2870f6cda8ce64b78309ed4f749990ffb36b61
```

---

## 1. Operator identity and its exact limitation

Diagonal invariance gives

```text
V_kappa mathcal R^t=U^t V_kappa,                  (1.1)
```

while `P_0,P_top` commute with the relevant Koopman actions and

```text
M_(U^t f)=U^tM_fU^(-t).                            (1.2)
```

For `K_f=P_0M_fV_kappa P_top`, equations (1.1)--(1.2) give

```text
K_(U^t f)=U^tK_fmathcal R^(-t).                   (1.3)
```

Subtracting at `t=L,R` proves (0.1).  Consequently

```text
<x_n,K_(U^L f-U^R f)h_n>
 =B_n(L)-B_n(R),

B_n(t)=<U^(-t)x_n,K_fmathcal R^(-t)h_n>.          (1.4)
```

The signs and inverse powers in the frozen report are correct.  Formula
(1.4) is not a commutator with a fixed vector.  Both arguments of `K_f`
move in synchrony.  Weak convergence is stable under each fixed unitary,
but not uniformly under a diagonal sequence of moving unitaries.

For fixed tests, mixing makes the two shifted branches approach the same
constant when `L,R` both escape, so their difference vanishes.  Substituting
the actual moving `x_n,h_n` into that fixed-test statement is precisely the
unlicensed quantifier exchange under audit.

---

## 2. Exact parity barrier

On a fair Bernoulli shift, let `kappa_par` be the `r`-fold joining obtained
from independent remote signs by

```text
z_0(k)=product_(a=1)^(r-1)z_a(k).                 (2.1)
```

Every proper marginal is product, and for every nonempty finite Walsh
support `A`,

```text
V_(kappa_par)(tensor_(a=1)^(r-1)chi_A)=chi_A.      (2.2)
```

For distinct fixed `L,R` and escaping `q_n`, choose

```text
d=chi_L-chi_R,
x_n=chi_(q_n),
h_n=tensor_(a=1)^(r-1)chi_({L,q_n}).              (2.3)
```

Then `x_n,h_n` are weakly null and lie in the centered top spaces, but

```text
<x_n,P_0M_dV_(kappa_par)P_top h_n>=1.              (2.4)
```

The audit checker verifies (2.1)--(2.4) exactly, including every proper
Walsh marginal rather than only codimension-one marginals.  Since the
Bernoulli shift mixes of all orders, this nonproduct joining is not a
separated off-diagonal graph cluster.  Literal graph origin is therefore
the only remaining possible source of decay in this route.

R-768's two-branch tracking lemma preserves that origin but adds no decay.
Its equivalence must be read only for graph diagonals selected to track the
two fixed branch tests with error `o(1)`.  The frozen report now states this
accurately; an arbitrary premature graph-row diagonal can contain unrelated
finite-row error.

---

## 3. Max-orbit lemma

Let `{C_gamma}` be a finite measurable partition, let
`p_gamma=mu(C_gamma)`, let `sigma` be an involution of its names, and assume
`0<delta<=1`.  For `a_gamma=int_(C_gamma)v dmu`, put

```text
T_delta=sum_(p_gamma>=delta)|a_gamma|^2/p_gamma,

omega_gamma=
  1/max(p_gamma,p_(sigma gamma))
```

on the swap-closed orbits whose maximum mass is at least `delta`, and zero
on the other orbits.  If `p_gamma>=delta`, then

```text
omega_gamma |a_gamma|^2
 =[p_gamma/max(p_gamma,p_(sigma gamma))]
   |a_gamma|^2/p_gamma
 >=delta |a_gamma|^2/p_gamma.                     (3.1)
```

Indeed `max(p_gamma,p_(sigma gamma))<=1`, so the bracket in (3.1) is at
least `p_gamma>=delta`.  Summing proves the claimed retention.

For

```text
S_sym=sum_gamma omega_gamma
      |1_(C_gamma)><1_(C_gamma)|,                 (3.2)
```

the atom indicators are orthogonal and the eigenvalue on the normalized
`gamma` direction is

```text
omega_gamma p_gamma
 =p_gamma/max(p_gamma,p_(sigma gamma))<=1.         (3.3)
```

Hence `0<=S_sym<=I` and `rank(S_sym)<=M`, where `M` is the number of pair
atoms.  For the grouped orthogonal word family of common squared norm
`||q||_2^2`, the trace estimate gives

```text
N_d^(-1)sum_w <X_w,S_sym X_w>
 <=M||q||_2^2/N_d.                                (3.4)
```

Zero-mass partner atoms are harmless `L2`-zero tests.  What is not supplied
is a measure-preserving swap of the grouped probability space when
`p_gamma!=p_(sigma gamma)`.  Equations (3.1)--(3.4) prove a swap-closed
weighted catalogue, not a physical common coupling.

---

## 4. Cross-chart and scalar-symmetrization no-arrows

For a uniform two-atom label, use the centered unit direction
`z=2^(-1/2)(1,-1)`.  Identity, independent, and opposite couplings have the
same one-arm marginals and yield

```text
<z,S_cross z>=1, 0, -1,                            (4.1)
```

respectively.  Thus symmetric atom names and weights do not determine the
cross response.

There is also no general way to retain only physically present
transpose-paired atoms.  If `V` is uniform on `Z/3` and `W=V+1`, the support
`{(0,1),(1,2),(2,0)}` is disjoint from its transpose.  Every positive
transpose-invariant submeasure dominated by this law is zero, while the
payload `(1,-1,0)` has conditional energy `2/3`.

Finally, `H(a,b)=E(a,b)+E(b,a)` is symmetric but contains only the sum of
the two ordered limits.  The coherent abstract array

```text
E(a,b)=1  if b>a,
      =-1 if a>b,
      =0  if a=b                                  (4.2)
```

has ordered limits `1,-1` and `H=0` pointwise.  This is only a formal
implication stress; no graph provenance is assigned to (4.2).  It correctly
rules out extracting either physical component from symmetry of the sum.

---

## 5. Remaining frontier

R-768 closes two proposed shortcuts.  It does not close
`G_PG-synchronized-root`.  A successful next lemma must use more than
proper marginals, diagonal invariance, intertwining, weak nullness, and the
special coboundary.  It must extract an origin-sensitive restriction from
one actual separated graph row which rules out the parity-type moving
diagonal.

The adaptive hard-boundary chronology is closed only at the fixed-depth,
finite-family scope pinned from R-767.  The physical cross-chart input,
later legal-current selection, protected release, `G_PG-HA`, and the final
terminal contradiction remain separate.

