# R-820: four-vertex projected zero-loop and chronology transport

## 0. Verdict

R-802 and R-818 leave one exact finite object which had not yet been
projected without deleting its intermediate vertices.  Write

```text
Delta_0=n_0-t_0,                  Delta_1=n_1-t_1
v_1=Delta_0 t_1,                 v_2=n_0 Delta_1,
v_3=t_0 Delta_1,                 v_4=Delta_0 n_1.       (0.1)
```

The two legal replacement paths give the pointwise zero-loop

```text
v_1+v_2-v_3-v_4=0.                                  (0.2)
```

Let `P_C=E(.|C)` be any common previsible anchor projection and put

```text
Gamma_C(a,b)=P_C(ab)-(P_Ca)(P_Cb).                  (0.3)
```

Projecting all four vertices does not turn (0.2) into a useful
commutator estimate.  More strongly, its anchor-product part and its
conditional-covariance part vanish **separately**:

```text
(P Delta_0)(P t_1)+(P n_0)(P Delta_1)
 -(P t_0)(P Delta_1)-(P Delta_0)(P n_1)=0,          (0.4)

Gamma(Delta_0,t_1)+Gamma(n_0,Delta_1)
 -Gamma(t_0,Delta_1)-Gamma(Delta_0,n_1)=0.          (0.5)
```

Thus a common anchor preserves equality of the two complete paths; it
does not make either path small and does not route its value into a new
covariance error.  There can be a nonzero anchor path and a nonzero
covariance path at the same time.

The actual R-816 response applies different readers, output functionals,
weights, phases, multipliers, inverse shifts and normalized tails to the
four vertices.  Once these are represented by four linear response maps
`L_i` on a common typed source and `s=(+1,+1,-1,-1)`, the exact obstruction
is

```text
D_transport=sum_i s_i L_i(v_i)
            =sum_i s_i (L_i-L_*)(v_i),             (0.6)
```

for every common reference map `L_*`.  For any selected set `I`,

```text
R_selected(I)=-R_omitted(I^c)+D_transport.          (0.7)
```

Equation (0.7) is the sharp four-vertex boundary ledger.  The bare
zero-loop can kill the selected `00/P,11/Q` response only after both

```text
R_omitted=o(1),             D_transport=o(1)        (0.8)
```

are proved in the original target order.  Neither conclusion follows
from projection, conditional covariance, or the finite sorting identity.

There is an exact multiplier boundary formula.  If `M_a` denotes
multiplication by `a`, then

```text
P_C M_a-M_(P_Ca)P_C = Gamma_C(a,.),
[P_C,M_a]f
 =Gamma_C(a,f)+(P_Ca-a)P_Cf.                       (0.9)
```

It identifies precisely where a mark or tail crossing the anchor must be
paid for by conditional correlation or by failure of previsibility.
Moving all remaining reader/chart factors to a reference chronology is a
finite operator telescope; it is not licensed by (0.2).

The R-802 numerical row gives a sharp firewall.  Its two complete paths
both equal `4`, although their difference is zero.  If the two omitted
vertices carry an independent mean-zero chronology tag while the selected
vertices do not, then the omitted projected response is zero, the selected
response is `4`, and the transport defect is exactly `4`.  This is a
finite algebraic/common-law stress, not a graph-origin counterexample.

The remaining gate is therefore

```text
G_four-vertex-chronology-transport-release:          (0.10)

on the actual R-816 decorated catalogue, retain all four vertices in one
previsible common typing and prove, uniformly over every later legal tail,
that each omitted response has a registered release and the complete
operator-transport telescope is o(1) in the target order.
```

Under (0.10), (0.7) closes the anchor-visible matching-row scalar.  The
gate itself is open.  No matching-row closure, universal multiple-mixing
theorem, or graph-origin counterexample is claimed.

---

## 1. The complete finite sorting square

At one fixed source row, multiplication is commutative and the two slot
replacements have the exact telescopes

```text
n_0n_1-t_0t_1
 =Delta_0 t_1+n_0 Delta_1                         (path A)
 =t_0 Delta_1+Delta_0 n_1.                        (path B) (1.1)
```

This proves (0.2) pointwise.  No probability, limit, graph separation or
mixing has been used.  In particular, every linear map `L` defined on the
common vertex space satisfies

```text
L(v_1)+L(v_2)-L(v_3)-L(v_4)=0.                    (1.2)
```

The force and the limitation of the identity are the same: the **same**
map must act on all four vertices.  In the physical compiler, selecting a
corner also selects its row orientation, reader, occurrence offset,
output vector and tail.  Those selections need not define the same map.

For the R-802 constants

```text
t_0=1,       t_1=5,       n_0=3,       n_1=3,
Delta_0=2,   Delta_1=-2,                              (1.3)
```

the four vertices are

```text
(v_1,v_2,v_3,v_4)=(10,-6,-2,6).                    (1.4)
```

Consequently

```text
v_1+v_2=4=v_3+v_4,
v_1+v_2-v_3-v_4=0.                                (1.5)
```

The first equality does not imply that either side tends to zero.  It is
exactly the warning already present in R-779, now retained at all four
intermediate vertices.

---

## 2. Conditional projection gives two tautological loops

Let all four fields be bounded on one probability space and let `P=P_C`.
Since

```text
Pn_0=Pt_0+PDelta_0,       Pn_1=Pt_1+PDelta_1,       (2.1)
```

the anchor-product loop is

```text
A_C
 =(PDelta_0)(Pt_1)+(Pn_0)(PDelta_1)
   -(Pt_0)(PDelta_1)-(PDelta_0)(Pn_1)
 =(PDelta_0)(Pt_1-Pn_1)+(Pn_0-Pt_0)(PDelta_1)
 =-(PDelta_0)(PDelta_1)+(PDelta_0)(PDelta_1)
 =0.                                                   (2.2)
```

The conditional covariance (0.3) is bilinear.  Hence

```text
K_C
 =Gamma(Delta_0,t_1)+Gamma(n_0,Delta_1)
   -Gamma(t_0,Delta_1)-Gamma(Delta_0,n_1)
 =Gamma(Delta_0,t_1-n_1)+Gamma(n_0-t_0,Delta_1)
 =-Gamma(Delta_0,Delta_1)+Gamma(Delta_0,Delta_1)
 =0.                                                   (2.3)
```

Expanding every projected vertex gives

```text
P(v_1)+P(v_2)-P(v_3)-P(v_4)=A_C+K_C=0,             (2.4)
```

but (2.2)--(2.3) show that no cancellation between `A_C` and `K_C` took
place.  Conditional projection has merely copied the same zero-loop into
two bilinear components.

Both copied paths can be nonzero.  Let `C` be trivial, let `X` be a fair
sign, and take

```text
t_0=1,       t_1=X,       Delta_0=X,       Delta_1=1,
n_0=1+X,     n_1=1+X.                                 (2.5)
```

For either path in (1.1), the anchor-product contribution is `1` and the
covariance contribution is `1`; their sum is the nonzero expected path
value `2`.  The two anchor paths agree, the two covariance paths agree,
and both zero-loops vanish.  Thus

```text
project all four vertices through one common anchor
 -/-> selected anchor response is zero;
project all four vertices through one common anchor
 -/-> selected covariance response is zero.          (2.6)
```

This also shows why enlarging the anchor cannot be declared a solution.
It can redistribute a path value between its anchor and covariance parts,
but equality of the two complete paths survives at every anchor.

---

## 3. Different response maps and the exact transport defect

After the R-816 decorated common-law construction, fix one finite response
catalogue.  Assume first that every vertex has been embedded in a common
source space `H` and common response space `Y`.  Let

```text
L_i:H->Y,       s_1=s_2=1,       s_3=s_4=-1.        (3.1)
```

Here `L_i` includes the vertex-specific output functional, response
weight and phase, reader orientation, insertion multiplier, inverse shift,
normalized tail and final chart.  If any of these objects initially lives
in a different space, constructing the common embeddings is itself part
of the chart-transport problem; it cannot be suppressed by notation.

For any bounded common reference map `L_*`, linearity and (0.2) give

```text
sum_i s_i L_i(v_i)
 =sum_i s_i L_*(v_i)+sum_i s_i(L_i-L_*)(v_i)
 =sum_i s_i(L_i-L_*)(v_i).                         (3.2)
```

Define the last member to be `D_transport`.  If `I` is the set of corners
kept by the selected `00/P,11/Q` response, put

```text
R_selected=sum_(i in I)s_iL_i(v_i),
R_omitted =sum_(i notin I)s_iL_i(v_i).             (3.3)
```

Then (0.7) follows exactly.  In norm,

```text
||D_transport||
 <=sum_i ||L_i-L_*|| ||v_i||                       (3.4)
```

whenever operator-norm control is available.  The compiler presently has
no such uniform bound tending to zero: its tails and readers move in the
target order.  Weak convergence of each fixed reader does not imply (3.4)
for moving vertices.

The statement remains useful without operator-norm convergence.  It asks
only for the response-specific scalar estimate

```text
sum_i s_i (L_i-L_*)(v_i)=o(1),                     (3.5)
```

with the actual moving `v_i`.  Every future cancellation proof must prove
(3.5), or an equivalent catalogue-wide pairing, rather than appeal to the
bare loop.

---

## 4. Projection, multiplier and covariance boundary ledger

For bounded `a,f`, conditional expectation has the exact product split

```text
P_C(af)=(P_Ca)(P_Cf)+Gamma_C(a,f),                 (4.1)
Gamma_C(a,f)
 =P_C[(a-P_Ca)(f-P_Cf)].                           (4.2)
```

Consequently

```text
(P_CM_a-M_(P_Ca)P_C)f=Gamma_C(a,f),                (4.3)
(P_CM_a-M_aP_C)f
 =Gamma_C(a,f)+(P_Ca-a)P_Cf.                       (4.4)
```

There are exactly two ways for a multiplier to cross the anchor without a
cost: `a` is `C`-measurable, or its two displayed errors cancel for the
particular response.  Merely putting `a` on the simultaneous decorated law
does not make it previsible.

The unconditional scalar covariance obeys

```text
|E Gamma_C(a,f)|
 <=||a-P_Ca||_2 ||f-P_Cf||_2.                     (4.5)
```

If the two centered factors are legally typed into fields `A` and `B` over
`C`, the R-751 maximal-correlation coefficient sharpens this to

```text
|E Gamma_C(a,f)|
 <=rho(A,B|C)||a-P_Ca||_2||f-P_Cf||_2.            (4.6)
```

Formula (4.6) is a registered release only after that typing and the
response-specific `rho` decay have been proved.  It cannot be applied to
two factors in the same reader field, nor can the full graph anchor be
used if it reveals the moving secret and trivializes the chronology.

For a complete response map, choose a fixed factor order and write

```text
L_i=B_(i,m)...B_(i,1),       L_*=B_(*,m)...B_(*,1). (4.7)
```

After common typing, the exact noncommutative telescope is

```text
L_i-L_*
 =sum_(k=1)^m B_(i,m)...B_(i,k+1)
      (B_(i,k)-B_(*,k))B_(*,k-1)...B_(*,1).       (4.8)
```

This assigns every transport term once and only once.  In the R-816/R-818
chronology, the factor differences fall into the following boundary
classes:

```text
output/weight/phase difference;       fixed finite response boundary,
frame/chart difference;               R-814 o(1) only where typed,
anchor/multiplier interchange;         (4.3)--(4.6),
P/Q reader difference;                 physical graph-reader boundary,
inverse-shift/tail difference;          later-tail boundary,
intermediate-vertex deletion;          omitted response in (3.3),
factor-order change;                    chronology/commutator boundary.
                                                               (4.9)
```

R-814 controls the frozen finite frame normalization, and R-816 retains
the common-law covariance.  Neither report proves that the remaining
terms in (4.8) vanish uniformly over later tail choices.

---

## 5. A sharp four-vertex chronology firewall

Use the numerical vertices (1.4) on a product space carrying an independent
fair sign `epsilon`.  Let `C` be the trivial anchor and decorate the four
vertices by

```text
m_1=m_2=1,             m_3=m_4=epsilon,
L_i(v)=E(m_i v).                                      (5.1)
```

All four bare vertices live on one probability space and satisfy (0.2).
Nevertheless,

```text
R_selected=L_1(v_1)+L_2(v_2)=10-6=4,
R_omitted =-L_3(v_3)-L_4(v_4)=0,
sum_i s_iL_i(v_i)=4.                                (5.2)
```

Taking `L_*(v)=E(v)`, (3.2) gives

```text
D_transport
 =-E[(epsilon-1)v_3]-E[(epsilon-1)v_4]=4.           (5.3)
```

Thus sending the omitted cross vertices to a mean-zero release does not
make them cancel the selected path; it transfers the entire value to the
decoration/chronology defect.  Conversely, if all four maps are identified,
then `D_transport=0`, but the omitted response is `-4` and cancels the
selected `4` only in the **complete** loop.  The two requirements in (0.8)
cannot be conflated.

The independent sign in (5.1) is only a bounded chronology-tag stress.
No claim is made that it occurs as the frozen R-767 compiler, as a separated
off-diagonal graph cluster of one transformation, or as a counterexample
to the theorem.  It refutes only the formal implication

```text
bare four-vertex zero-loop + common conditional projection
 -> selected decorated response vanishes.            (5.4)
```

---

## 6. What a successful catalogue-wide completion must prove

The four vertices cannot be checked one isolated scalar at a time.  For
every fixed finite R-816 catalogue and in the original nested limit order,
a valid completion must provide:

1. one previsible field `C_d` and common typed spaces which retain all four
   actual sorting vertices before selecting `00/P,11/Q` corners;
2. one reference chronology `L_(*,d)`, fixed independently of later legal
   tail choices, for which the full telescope

   ```text
   D_(transport,d)
    =sum_i s_i(L_(i,d)-L_(*,d))(v_(i,d))=o(1);       (6.1)
   ```

3. a registered destination for every omitted vertex, proving

   ```text
   R_(omitted,d)=o(1),                              (6.2)
   ```

   or an exact catalogue-wide pairing whose decorations and signs match;
4. a proof that each use of (4.6) has the required `A/B` field typing and
   response-specific conditional-rho decay; and
5. uniformity of (6.1)--(6.2) over every tail which is chosen later in the
   target order.

Then (0.7) yields `R_(selected,d)=o(1)`.  Adding the already frozen R-814
frame error and the R-816 covariance release gives the corresponding
matching-row conclusion.  This is an exact conditional implication.

No frozen report currently supplies (6.1) or (6.2).  In particular:

* the bare equality of the two sorting paths supplies neither one;
* the full graph anchor makes the covariance zero but may reveal all
  response information;
* the Halmos completion in R-818 replaces the actual omitted vertices by
  nonlinear square-root blocks and therefore does not prove (6.2); and
* separate P/Q reader marginals do not identify the four maps `L_i` on one
  coupling.

The precise surviving gate is

### `G_four-vertex-chronology-transport-release`

Prove (6.1)--(6.2), with all five requirements above, for the actual
decorated matching-row catalogue.  This gate is narrower than asking for
an arbitrary abstract projection commutator: it exposes exactly the
omitted physical vertices and the response maps which must be transported.

---

## 7. Final ledger

```text
two complete finite sorting paths
 -> pointwise four-vertex zero-loop;                              PROVED

common conditional projection of all four vertices
 -> projected zero-loop;                                         PROVED

projected zero-loop
 -> separate anchor-product and covariance zero-loops;            PROVED

separate anchor/covariance zero-loops
 -> either complete path is zero;                                 FALSE

four differently decorated response maps
 -> exact reference-map transport identity (3.2);                 PROVED

selected versus omitted vertices
 -> R_selected=-R_omitted+D_transport;                            PROVED

conditional projection across a multiplier
 -> exact covariance/previsibility boundary (4.3)--(4.4);        PROVED

mean-zero release of omitted decorated vertices
 -> selected decorated path vanishes;                             FALSE

actual R-816 catalogue
 -> omitted-vertex release (6.2);                                 OPEN

actual R-816 catalogue
 -> target-order chronology transport (6.1);                      OPEN

G_four-vertex-chronology-transport-release
 -> anchor-visible selected response tends to zero;               PROVED
                                                         conditionally

matching-row compiler closed;                                     NO
universal multiple-mixing theorem;                                OPEN
graph-origin counterexample;                                      NONE CLAIMED.
```

The four-vertex attack therefore removes one ambiguity from R-818.  The
missing diagonal completion is not an unspecified projection block: it is
the actual omitted path plus the exact transport telescope.  The proof now
has to make both terms small without changing the physical chronology.

---

## 8. Frozen provenance

```text
6cc44c3bc1497df6c5e6a7e484a619fbefcf98b672d9832ce66aba436e69f371  r818_projected_path_halmos_completion_attack.md
fbe6d7d81d049ece336417fb0172f3863e30230bdbee9b2ba875d48b3b8568d1  verify_r818_projected_path_halmos_completion_attack.py
469ed8035dac36ac1a276e3293f18ecfc1840a4c485bd6aa3a744e9598336b86  projected_path_halmos_completion_r818.sha256
b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc  r816_decorated_common_reader_covariance_attack.md
a8d601ceb19cbf758f532934770afe807e4d75728a6c9b258ea5c30612770e4d  verify_r816_decorated_common_reader_covariance_attack.py
24328c49b2e0172c42e5bff96389853d73ad3f6b81631ab5976916ff72610c96  decorated_common_reader_covariance_r816.sha256
7aed7103e67b51666f1c7c7c09131b0f293eb50be1ff31387bea8f10d9934802  audit_r816_decorated_common_reader_covariance_hostile.md
027903405dd22770fd098503adcfb32aaec90e87fcd40af5d90953169c2096d9  verify_audit_r816_decorated_common_reader_covariance_hostile.py
1acaf22c5967c58e02f3926419039e0a7c479d2973d545830e4d17d9ca13288d  audit_decorated_common_reader_covariance_r816.sha256
8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7  r802_actual_physical_path_commutator_attack.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
```
