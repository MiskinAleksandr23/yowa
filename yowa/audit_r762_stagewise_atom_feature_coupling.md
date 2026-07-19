# Hostile audit of R-762 stagewise atom-feature coupling

## 0. Verdict: ACCEPT AFTER REVISION

The central negative result is correct.  Separate normalized atom
catalogues determine the two coisometries `C_L,C_R` but not their cross
chart `S=C_L C_R^*`.  The fair binary couplings give the claimed exact
responses `+1,0,-1`, and the shared-anchor majority calculation has the
claimed normalization and exact residual cancellation.  These parts pass
an independent finite enumeration.

Proposition 5.1 is also a valid **conditional** selection lemma under the
recursive tail meaning of “ordered vector iterated limit” used in R-761.
Its perturbation constant `2R` is correct.  It does not prove that the
required separated factorization exists.

The initially audited primary needed revision for two reasons.

1. Two operative references point to the wrong equation.  Section 5 says
   that a response-directed atom condition may ask for the cross charts to
   satisfy `(2.5)`, and Section 6 lists a positive response-weighted cross
   chart `(2.5)`.  But `(2.5)` is the opposite-label matrix and records
   response `-1`.  The required positive condition is `(2.6)`.  Following
   the printed references literally reverses the intended sign.
2. Proposition 5.1 should state its limit and depth quantifiers explicitly.
   The proof uses a recursively selectable norm-tail system after every
   previously chosen prefix, not merely an unspecified existence of vector
   limits.  The conclusion `c-o(1)` also requires a diagonal choice
   `epsilon_d->0`, giving the explicit bound

   ```text
   Re K_d>=c-2R epsilon_d-delta_d.                  (0.1)
   ```

   The proof describes this argument informally, so this is a statement
   repair rather than a counterexample to the lemma.  It is still needed
   to prevent a weaker pointwise/diagonal convergence reading from being
   substituted later.

The current frozen revision has made both repairs.  Both operative cross
references now point to `(2.6)`.  Proposition 5.1 now defines recursive
tail maps `V_(d,j)^sharp`, requires their prefixwise norm-tail convergence,
allocates `epsilon_d/d` at every level, and records the exact conclusion
(0.1).  Its checker and refreshed source manifest pass.  No change to the
cross-chart obstruction, majority stress, or global scope was required.

No proof or counterexample for multiple mixing is supplied by either the
primary or this audit.

---

## 1. Cross-chart algebra

With the primary convention

```text
C_L f=(<f,h^L_gamma>)_gamma,
C_R f=(<f,h^R_delta>)_delta,                        (1.1)
```

orthonormality inside each catalogue gives

```text
C_L C_L^*=I,       C_R C_R^*=I.                    (1.2)
```

For `z_L=C_Lf_L`, `z_R=C_Rf_R`, the finite-label visible pieces are
`C_L^*z_L=P_Lf_L` and `C_R^*z_R=P_Rf_R`.  Therefore

```text
<P_Lf_L,P_Rf_R>
 =<z_L,C_L C_R^*z_R>.                              (1.3)
```

This verifies the orientation of

```text
S=C_L C_R^*,
S_(gamma,delta)=<h^R_delta,h^L_gamma>.             (1.4)
```

The word “physical cross term” in the verdict must be read as the cross
term of the two finite-label projections.  Equation (1.3) is not an
identity for the unprojected `<f_L,f_R>`; Section 1 of the primary makes
that restriction clear.

For arbitrary atom masses and joint masses `q_(gamma,delta)`, the chart is

```text
S_(gamma,delta)
 =q_(gamma,delta)/sqrt(p^L_gamma p^R_delta).        (1.5)
```

It is a contraction because it is the change map between two orthonormal
indicator systems in one `L2` space.  Marginals determine the denominators
in (1.5), not the joint numerators.  Thus the stated information loss is
exactly a coupling loss and occurs before limits or graph chronology.

---

## 2. Exhaustive fair-binary chart

Every coupling of two fair signs has, for some `0<=q<=1/2`, joint table

```text
Q_q=[[q,1/2-q],
     [1/2-q,q]].                                    (2.1)
```

The normalized atom readers multiply (2.1) by two, so

```text
S_q=[[2q,1-2q],
     [1-2q,2q]].                                    (2.2)
```

Its eigenvalues are `1` on the constant direction and `4q-1` on
`z=2^(-1/2)(1,-1)`.  Hence `||S_q||=1` and

```text
<z,S_qz>=4q-1.                                     (2.3)
```

The three primary cases are

```text
q=1/2: same label,        response +1;
q=1/4: independent,       response  0;
q=0:   opposite label,    response -1.             (2.4)
```

All have the same fair left and right marginals.  If the sidewise payloads
are the respective label signs, their conditional-mean feature columns
are numerically the same centered vector `z`.  Thus (2.4) verifies not only
the matrices but the advertised equality of all separate two-atom data.

The positive response condition printed in the primary is

```text
Re<z_L,Sz_R>>=c_0.                                  (2.5)
```

It is numbered `(2.6)` there.  Its preceding `(2.5)` is specifically
`S^opp` and the negative response.  The current primary now uses `(2.6)`
in both operative references, so the sign defect found in the first audit
is closed.

---

## 3. Shared-anchor majority normalization

For odd `N`, let `X_1,...,X_N` be independent fair signs,

```text
S_N=sum_w X_w,
L=sign(S_N),
v_N=S_N/sqrt(N),
beta_N=E|S_N|/N,
c_N=E|S_N|/sqrt(N)=sqrt(N) beta_N.                 (3.1)
```

The sign has no tie and is fair.  Permutation symmetry gives

```text
E[X_w L]=beta_N,
P_LX_w=beta_NL,
P_Lv_N=c_NL.                                       (3.2)
```

For all word indices,

```text
<P_LX_u,P_LX_w>=beta_N^2.                          (3.3)
```

The bare Gram is the identity.  Consequently the residual Gram is

```text
<(I-P_L)X_u,(I-P_L)X_w>
 =1_(u=w)-beta_N^2.                                (3.4)
```

For `u!=w`, (3.4) is exactly `-beta_N^2`, as claimed.  The residual matrix
is positive semidefinite: it has eigenvalue `1` on the centered word
subspace and eigenvalue

```text
1-N beta_N^2=1-c_N^2>=0                            (3.5)
```

on the constant word direction.  Thus the negative off-diagonal entries
are compatible with an actual orthogonal projection; no sign paradox is
hidden in the stress.

At the primary normalization,

```text
E_bare
 =||v_N||^2-N^(-1)sum_w||X_w||^2=1-1=0,

E_grouped
 =c_N^2-beta_N^2
 =c_N^2(1-1/N)>0,

E_residual
 =(1-c_N^2)-(1-beta_N^2)
 =-c_N^2(1-1/N),                                   (3.6)
```

so `E_bare=E_grouped+E_residual` exactly.  Direct enumeration for
`N=1,3,5,7,9` confirms (3.1)--(3.6); for `N=1` the two off-word terms are
both zero, and for every odd `N>=3` the grouped term is strictly positive.

For two independent anchors, matching atom `gamma` has mass `p_gamma^2`.
Multiplication by `1/p_gamma` changes this to `p_gamma`, exactly as in the
primary.  This is a change of density, not an unweighted same-row
identification.  The shared/independent-anchor trilemma therefore passes.

---

## 4. Proposition 5.1

### 4.1 Correct recursive hypothesis

At a fixed depth `d`, define the nested limits for the left map by

```text
V^L_j(a_1,...,a_j)
 =lim_(a_(j+1))->infinity ... lim_(a_d)->infinity
   phi_d^L(a_1,...,a_d),                           (4.1)
```

with `V^L_0=v_d^L`, and similarly on the right.  The selection proof needs
the following tail form: after every prefix already chosen in the good
tails and every tolerance `eta>0`, there is a threshold for the next
coordinate such that

```text
||V^L_j(a_1,...,a_j)-V^L_(j-1)(a_1,...,a_(j-1))||<eta             (4.2)
```

for all later `a_j`; likewise for the right map.  This is the usual
recursive meaning of the norm-valued ordered iterated limit in R-761.
Allocating tolerances `eta_j` with `sum_j eta_j<epsilon` gives the final
two estimates in primary (5.4).  Merely knowing convergence along one
diagonal sequence would not give (4.2).

Assumption 5 then does the exact simultaneous work required: after each
coupled legal prefix it realizes one physical pair beyond the current left
tail, right tail, dominance, and catalogue thresholds.  Separated arm
dependence ensures that the newly chosen right coordinate cannot alter the
left prefix ledger, or conversely.

### 4.2 Constants and depth diagonal

On the selected row, assume both feature errors are below `epsilon`.  The
uniform tail bound implies `||v_d^L||,||v_d^R||<=R`.  Therefore

```text
|<phi_d^L,phi_d^R>-<v_d^L,v_d^R>|
 <=||phi_d^L-v_d^L|| ||phi_d^R||
   +||v_d^L|| ||phi_d^R-v_d^R||
 <=2R epsilon.                                     (4.3)
```

Taking real parts and using primary (5.2) gives precisely

```text
Re K_d>=c-2R epsilon-delta_d.                       (4.4)
```

Because the fixed-depth construction works for every `epsilon>0`, select
`epsilon_d->0` on the cofinal depths; for example, when `R>0`,

```text
epsilon_d=min(1/d,c/(8R)).                          (4.5)
```

Then (4.4) is `c-o(1)` and is eventually positive.  If `R=0`, the premise
`c>0` is impossible, so no missing case occurs.  No comparison between the
varying spaces `H_d` is used.

The revised Proposition 5.1 explicitly states this recursive meaning and
depth diagonal, so it is accepted.  It remains a conditional theorem: the
primary correctly keeps the construction of such separated maps inside
`G_stage-cross`/`G_legal-current`.

---

## 5. Scope audit

The binary examples are probability-coupling obstructions.  The majority
example has literal finite Bernoulli one-`T` coordinates, but the primary
explicitly does not identify its scalar with the actual R-425 adjacent
swap.  None is presented as a nonmixing graph hierarchy or as a
counterexample.

The accepted logical ledger, after the local revisions, is

```text
separate atom catalogues
 -> sidewise coisometries;                              PROVED

sidewise coisometries
 -> fixed cross chart or positive cross response;       FALSE as a soft arrow

recursive stagewise separated factorization
 -> positive same-row current scalar;                   PROVED conditionally

actual one-T legal catalogue
 -> such a factorization / direct positive legal row;    OPEN

positive legal row -> DER_row;                           PROVED R-761

DER_row -> all-common coefficient;                       PROVED conditionally

all-common coefficient -> normalized terminal split;     G_split OPEN.
```

The audit does not change the theorem frontier.  The current primary points
to its positive equation and freezes the quantifiers used by its own
conditional proof; no audited defect remains.
