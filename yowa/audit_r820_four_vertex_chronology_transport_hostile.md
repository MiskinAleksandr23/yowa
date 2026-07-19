# Hostile audit of R-820: the four-vertex boundary is exact and conditional

## 0. Audit verdict

**PASS WITH SCOPE CLARIFICATION; no algebraic repair is required.**

The frozen primary bundle passes its manifest and checker:

```text
r820_four_vertex_chronology_transport_attack.md
  5ab13fcef3365c01d2d923508ad40f169bc0fc8fd5d84a38e32772f93ac30e2d

verify_r820_four_vertex_chronology_transport_attack.py
  4ccc00d7133d7994df738f0481ca51f775f879f98eb5ad9c8bc2f7c5c9971afc

four_vertex_chronology_transport_r820.sha256
  manifest check: PASS
```

The hostile audit independently verifies all central identities.

1. The four sorting vertices satisfy the pointwise loop

   ```text
   v_1+v_2-v_3-v_4=0.                              (0.1)
   ```

2. Under one common conditional expectation, the anchor-product loop and
   conditional-covariance loop vanish separately.  Neither complete path
   need vanish; the primary two-point stress gives anchor value `1`,
   covariance value `1`, and total path value `2` on both paths.
3. With vertex-specific linear response maps and signs `(+,+,-,-)`,

   ```text
   D_transport=sum_i s_i(L_i-L_*)(v_i),
   R_selected=-R_omitted+D_transport                (0.2)
   ```

   has the correct signs for every selected subset.
4. The multiplier/anchor identities and the ordered noncommutative
   operator telescope are exact.
5. In the chronology-tag stress, the selected value is `4`, the signed
   omitted value is `0`, and `D_transport=4`.  Sending the omitted vertices
   to mean zero has merely moved the full boundary into transport.

The result is a boundary ledger, not a decay theorem.  The scope
clarification concerns the phrase “R-816 covariance release”: R-816 proves
the common-law anchor/covariance decomposition but does **not** prove that
the covariance term is `o(1)`.  R-820 closes only the anchor-visible scalar
conditional on both its new omitted/transport gate and the still-separate
R-816 covariance release.  The primary verdict and final gate state this
conditional status correctly; the phrase must not be read as declaring the
covariance release already frozen as small.

No omitted physical compiler vertex, target-order transport estimate,
conditional-`rho` decay, matching-row closure, universal multiple-mixing
theorem, or graph-origin counterexample is certified by this audit.

---

## 1. Independent four-vertex sign check

Let

```text
Delta_0=n_0-t_0,
Delta_1=n_1-t_1,

v_1=Delta_0 t_1,
v_2=n_0 Delta_1,
v_3=t_0 Delta_1,
v_4=Delta_0 n_1.                                  (1.1)
```

Then

```text
v_1+v_2
 =(n_0-t_0)t_1+n_0(n_1-t_1)
 =n_0n_1-t_0t_1,                                  (1.2)

v_3+v_4
 =t_0(n_1-t_1)+(n_0-t_0)n_1
 =n_0n_1-t_0t_1.                                  (1.3)
```

Thus (0.1) is pointwise and uses only commutativity of scalar
multiplication.  In particular, applying one and the same linear map to all
four vertices preserves it.

For the numerical row

```text
(t_0,t_1,n_0,n_1)=(1,5,3,3),
(v_1,v_2,v_3,v_4)=(10,-6,-2,6),                   (1.4)
```

both complete paths equal `4`.  Their equality says nothing about either
path being small.

The audit checker also tests the identity pointwise on several finite
rational probability spaces before taking any conditional expectation.

---

## 2. Projection splits the zero-loop into two zero-loops

Let `P=E(.|C)` and define the bilinear conditional covariance

```text
Gamma(a,b)=P(ab)-(Pa)(Pb).                         (2.1)
```

Since

```text
Pn_j=Pt_j+PDelta_j,                                (2.2)
```

the anchor-product signed loop is

```text
A=(PDelta_0)(Pt_1)+(Pn_0)(PDelta_1)
  -(Pt_0)(PDelta_1)-(PDelta_0)(Pn_1)

 =(PDelta_0)(Pt_1-Pn_1)
   +(Pn_0-Pt_0)(PDelta_1)

 =-(PDelta_0)(PDelta_1)+(PDelta_0)(PDelta_1)=0.   (2.3)
```

Bilinearity gives the covariance loop

```text
K=Gamma(Delta_0,t_1)+Gamma(n_0,Delta_1)
  -Gamma(t_0,Delta_1)-Gamma(Delta_0,n_1)

 =Gamma(Delta_0,t_1-n_1)
   +Gamma(n_0-t_0,Delta_1)

 =-Gamma(Delta_0,Delta_1)+Gamma(Delta_0,Delta_1)=0. (2.4)
```

Thus

```text
P(v_1)+P(v_2)-P(v_3)-P(v_4)=A+K=0                (2.5)
```

with `A=K=0` separately.  There is no hidden transfer of the complete path
value from one component into the other.

### 2.1 Independent two-point stress

On two equiprobable points let `X` be the fair sign and `C` trivial.  Take

```text
t_0=1,       t_1=X,
Delta_0=X,   Delta_1=1,
n_0=n_1=1+X.                                        (2.6)
```

For path A, the anchor and covariance pieces are

```text
(E Delta_0)(E t_1)+(E n_0)(E Delta_1)=0+1=1,

Cov(Delta_0,t_1)+Cov(n_0,Delta_1)=1+0=1.           (2.7)
```

For path B they are

```text
(E t_0)(E Delta_1)+(E Delta_0)(E n_1)=1+0=1,

Cov(t_0,Delta_1)+Cov(Delta_0,n_1)=0+1=1.           (2.8)
```

Both projected paths therefore equal `2`.  Equations (2.3)--(2.4) only say
that the two anchor values agree and the two covariance values agree.

This independently confirms the primary warning:

```text
separate anchor/covariance zero-loops
 -/-> either complete component path is zero.       (2.9)
```

---

## 3. Transport identity and selected/omitted signs

Assume all vertices have genuinely been placed in one common source space
and let

```text
s=(1,1,-1,-1),             L_i:H->Y.               (3.1)
```

For any common linear reference `L_*`, (0.1) gives

```text
sum_i s_iL_i(v_i)
 =sum_i s_iL_*(v_i)+sum_i s_i(L_i-L_*)(v_i)
 =sum_i s_i(L_i-L_*)(v_i).                         (3.2)
```

Define the last expression as `D_transport`.  If `I` is any selected set,
with both selected and omitted responses retaining their inherited signs,

```text
R_selected=sum_(i in I)s_iL_i(v_i),
R_omitted=sum_(i notin I)s_iL_i(v_i).              (3.3)
```

Then the full decorated signed sum is

```text
D_transport=R_selected+R_omitted,                  (3.4)
```

and hence

```text
R_selected=-R_omitted+D_transport.                 (3.5)
```

The minus sign in (3.5) is correct.  A common source space and common
reference map are premises, not consequences of separate `P/Q` WOT limits.
If charts or tail spaces differ, their embeddings belong inside the
transport ledger.

The operator-norm bound

```text
||D_transport||<=sum_i||L_i-L_*|| ||v_i||          (3.6)
```

is valid but currently unavailable uniformly in the later moving tails.
The response-specific scalar identity (3.2) is exact even when an
operator-norm convergence theorem is too strong.

---

## 4. Multiplier boundary and conditional correlation

For bounded scalar functions `a,f`, conditional expectation gives

```text
P(af)=(Pa)(Pf)+Gamma(a,f).                         (4.1)
```

Therefore

```text
(PM_a-M_(Pa)P)f=Gamma(a,f),                        (4.2)

[P,M_a]f
 =P(af)-aPf
 =Gamma(a,f)+(Pa-a)Pf.                             (4.3)
```

The sign of the previsibility term in (4.3) is `Pa-a`, as stated in the
primary.  It vanishes when `a` is `C`-measurable; otherwise it is a real
boundary term and cannot be discarded merely because `a` appears on the
common decorated law.

Moreover,

```text
Gamma(a,f)=P[(a-Pa)(f-Pf)].                        (4.4)
```

After expectation, Cauchy--Schwarz yields

```text
|E Gamma(a,f)|
 <=||a-Pa||_2||f-Pf||_2.                           (4.5)
```

The R-751 sharpening by `rho(A,B|C)` is legal only when the two centered
factors have already been typed into the two appropriate fields over `C`.
It is unavailable for two factors in one reader field or for a
future-dependent anchor which reveals the response.

Thus the multiplier formula identifies the cost; it does not prove that
the cost tends to zero.

---

## 5. Ordered noncommutative telescope

For two products in the same declared factor order,

```text
L_i=B_(i,m)...B_(i,1),
L_*=B_(*,m)...B_(*,1),                              (5.1)
```

the exact identity is

```text
L_i-L_*
 =sum_(k=1)^m B_(i,m)...B_(i,k+1)
    [B_(i,k)-B_(*,k)]
    B_(*,k-1)...B_(*,1).                           (5.2)
```

The audit expands (5.2) independently for noncommuting `3 by 3` rational
matrices.  Each boundary factor occurs once.  The `B_i` factors stand to
the left of the changed position and the `B_*` factors to its right; the
order in the primary is correct.

Equation (5.2) is bookkeeping.  It yields an `o(1)` estimate only after
each response-specific boundary is controlled with compatible norms and
the original nested chronology.  In particular, a weak limit of fixed
reader tests does not give uniform control when `v_i` and the later tails
move with the row.

---

## 6. Chronology-tag firewall

Use the numerical vertices (1.4) and an independent fair sign `epsilon`.
Let

```text
L_1(v)=E(v),       L_2(v)=E(v),
L_3(v)=E(epsilon v),
L_4(v)=E(epsilon v).                               (6.1)
```

With `s=(1,1,-1,-1)`,

```text
R_selected=10-6=4,
R_omitted=-E(-2epsilon)-E(6epsilon)=0.             (6.2)
```

For the bare expectation reference `L_*(v)=E(v)`,

```text
D_transport
 =-E[(epsilon-1)(-2)]-E[(epsilon-1)6]
 =-2+6=4.                                          (6.3)
```

Equation (3.5) reads `4=-0+4`, exactly.

If instead all four response maps are identified with `L_*`, then
`D_transport=0` but the signed omitted response is `-4`, giving
`4=-(-4)`.  Hence the two required releases

```text
R_omitted=o(1),             D_transport=o(1)        (6.4)
```

are logically distinct.  A mean-zero tag on the omitted vertices does not
close the selected path.

The tag is an abstract bounded decoration, not an actual realization of
the full graph compiler.  This is a formal firewall, not a counterexample
to multiple mixing.

---

## 7. Physical and quantifier scope

The primary gate is sufficient only after all its hypotheses are proved on
one physical decorated graph-row law:

1. all four actual vertices have common typing before corner selection;
2. the reference chronology is chosen before every later legal tail;
3. every omitted vertex has a registered release or exact matched partner;
4. every use of conditional `rho` has valid `A/B/C` field typing; and
5. the omitted and transport estimates are uniform in the target order.

Under those hypotheses, (3.5) proves decay of the **anchor-visible**
selected response.  It does not by itself control the separate conditional
covariance term of R-816.  R-816 proves

```text
R^mr=R_C^anchor+R_C^cov+E^frame,
```

and leaves `R_C^cov` (or a response-specific `rho=o(1)` statement) open.
Accordingly, the sentence about adding the R-816 covariance release must
be interpreted conditionally: that release is another required input, not
an achievement of R-816 or R-820.

The full graph anchor can make covariance zero only by revealing all moving
decorations and collapsing the reader projections.  Such an anchor is not
automatically previsible.  Separate `P/Q` marginals likewise do not place
the four maps on one response-preserving coupling.

R-818's abstract Halmos completion does not fill this gap: its nonlinear
square-root blocks are not the actual omitted vertices in (3.3).

---

## 8. Hostile conclusion

```text
primary bundle manifest and checker;                          PASS

pointwise four-vertex zero-loop;                              PASS

common projection
 -> separate anchor and covariance zero-loops;                PASS

separate zero-loops
 -> either complete path is small;                            FALSE
                                      two-point value 1+1

transport identity and selected/omitted sign;                 PASS

multiplier/previsibility boundary sign;                       PASS

ordered noncommutative telescope;                             PASS

omitted mean-zero tag
 -> selected response small;                                  FALSE
                                      transport defect 4

actual omitted-vertex release;                                OPEN

actual target-order transport release;                        OPEN

R-816 covariance/rho release;                                 OPEN

conditional full gate
 -> anchor-visible response small;                            PASS

matching-row compiler / universal theorem;                    OPEN

graph-origin counterexample;                                  NONE.
```

R-820 is accepted as an exact conditional reduction.  Its gain is to name
the physical missing completion as the signed omitted response plus a
chronology-transport telescope; it does not estimate either term.

