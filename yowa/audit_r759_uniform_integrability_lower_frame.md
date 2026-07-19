# Independent hostile audit of R-759C: uniform integrability and the lower-frame firewall

## 0. Verdict

**INDEPENDENT AUDIT ACCEPT.**  The positive half of Route C proves a
depth-uniform `L4` bound for the protected Cartesian flat under the stated
R-733 finite-projective payload hypothesis and for the canonical R-757
Markov source factor.  The truncation lemma then gives a bounded reader only
after a separate protected `L2` lower frame is known.  The negative half
correctly shows that a grouped marked response does not by itself provide
that lower frame.

The audit found no material theorem error.  During the audit two inner-product
inequalities received a spacing-only repair and the collider proof received
an explicit finite-alphabet uniqueness argument for its trivial iid
directing source.  Neither change alters a hypothesis, constant, conclusion,
or dependency status.

The frozen primary inputs are

```text
df5709cc85dbfb581310f18c5b0ac35d6f7a16e1ce8e7fd8fb564ca28b62ab32
  r759_uniform_integrability_lower_frame.md

814d369c14794983e11e2f368481c8b0b1a02a8d8a61c10a018157a35ee86b63
  verify_r759_uniform_integrability_lower_frame.py
```

No proof or counterexample for Rokhlin multiple mixing is claimed.  The
surviving implication from the R-749 grouped scalar to a physical protected
lower frame remains open.

---

## 1. R-478 scope and exact pair normalization

The protected arity is `R=2t>=6`.  R-478 supplies complete-grid mixed
moments for `k<=2R-1`; hence both required orders are licensed:

```text
k=4,8 <= 2R-1,                  since 2R-1>=11.     (1.1)
```

There is no hidden use of a higher moment.  The product term in the pair
formula uses Holder as

```text
||A_df A_dg||_4<=||A_df||_8||A_dg||_8,             (1.2)
```

and the centered diagonal term uses order four.

For

```text
xi(x,y)=[f(x)g(y)+g(x)f(y)]/2,
M=N(N-1)/2,
A_df=N^(-1/2)sum_u f_u,
h_u=f_ug_u-m_fg,
```

direct expansion gives

```text
M^(-1/2)sum_(u<v)xi(f_u,g_v)
 =N/(2sqrt(M))[A_df A_dg-m_fg]
  -sqrt(N)/(2sqrt(M))A_dh.                          (1.3)
```

Indeed, multiplying (1.3) by `2sqrt(M)` cancels the arbitrary centering
constant and leaves on both sides

```text
(sum_u f_u)(sum_v g_v)-sum_u f_ug_u.               (1.4)
```

Thus the coefficients `alpha_N=N/(2sqrt(M))` and
`beta_N=sqrt(N)/(2sqrt(M))`, including the common `M^(-1/2)` normalization,
are exact.  They are uniformly bounded.  The audit checker tests (1.3) with
centering constants independent of the finite samples, so the diagonal
correction is genuinely nonzero in the test.

R-733 gives a uniformly bounded finite projective expansion and a uniform
coefficient `ell1` bound.  Applying (1.3) termwise therefore gives one
depth-independent `L4` bound for each normalized role flat.  Pair-synthesis
orthogonality and `||xi_(i,d)||_2=1` give its exact unit `L2` normalization.

---

## 2. Product-role `L4` and the canonical source

One complete protected arm contains `t` of the `2t` physical roles, hence
it is a proper role marginal.  The registered proper-face product law gives

```text
u_d=tensor_(i<=t)b_(i,d),
||u_d||_4=product_(i<=t)||b_(i,d)||_4.              (2.1)
```

This uses independence among the roles inside one arm.  It does not assert
independence of the two complete arms.  Consequently the one-role bounds
multiply only a fixed number `t` of times.

The map used after (2.1) is not an arbitrary Hilbert square root.  For the
canonical directing source it has the probability representation

```text
(Q_dF)(theta)=theta(F).                             (2.2)
```

Pointwise Jensen and the barycentre identity give, for finite `p`,

```text
|Q_dF(theta)|^p<=theta(|F|^p),
||Q_dF||_p<=||F||_p.                               (2.3)
```

This validates the final `L4` contraction.  The rare-spike construction in
the primary correctly shows why the same conclusion cannot be assigned to
an arbitrary factor `K` with only `K^*K=P` known: its input Gram stays fixed,
while the output fourth moment diverges.

---

## 3. What truncation does and does not prove

For `y_L=z 1_(|z|<=L)`, the discarded quadratic mass satisfies

```text
E[|z|^2 1_(|z|>L)]
 <=L^(-epsilon)E|z|^(2+epsilon).                   (3.1)
```

Thus `||z||_2^2>=eta` and `||z||_(2+epsilon)<=C_p` imply

```text
<y_L,z> >=eta-C_p^(2+epsilon)L^(-epsilon).         (3.2)
```

Choosing one fixed `L` gives response at least `eta/2`, and the canonical
`L2` contraction bounds the reader budget.

The premise `||z||_2^2>=eta` is separate and indispensable.  Uniform
integrability controls the tails of an already nonzero protected flat; it
cannot create its lower frame.  The primary maintains this logical
direction throughout.

---

## 4. Majority collider and corrected source typing

For odd `M`, let independent fair signs satisfy

```text
F_e=A_eB_e,
X_M=M^(-1/2)sum_eF_e,
m_M=sgn(X_M).                                      (4.1)
```

Then

```text
M^(-1/2)sum_eE[m_MA_eB_e]
 =E|X_M|>=1/sqrt(2).                               (4.2)
```

Conditioning on the full `A` vector turns the independent `B` signs into
iid fair `F` signs, so `m_M` remains fair and is independent of the whole
`A` arm.  The symmetric statement holds for `B`.  In particular

```text
E(A_e|m_M)=E(B_e|m_M)=0.                           (4.3)
```

There are two different source choices, and the primary now keeps them
separate.

1. For the unmarked product law, the unique iid directing source is the
   constant product measure `mu`: if
   `mu^(tensor 2)=int theta^(tensor 2)dPi(theta)`, first marginals give
   `int theta dPi=mu`, and the two-sample identity gives zero variance for
   every atom mass `theta(C)`.  Hence `theta=mu` almost surely.  All centered
   conditional arm means and the product-of-means protected flat are zero.
2. After adjoining `m_M`, the mark is source measurable and the individual
   arm means still vanish, but the two arms are not conditionally
   independent.  Their nonzero conditional covariance is exactly the
   response in (4.2).

Thus the positive marked scalar cannot be reinterpreted as an unmarked
source mean.  The mark is derived from both completed arms, not inherited as
a previsible fixed graph role.  This finite-stage one-`T` realization is an
implication stress only; it lacks the R-519/R-730 pair-address provenance
and is not a completed graph counterexample.

---

## 5. Surviving dependency

The audited ledger is

```text
R733 finite-projective payload
+ R478/R446 moments at orders 4 and 8
+ canonical R757 Markov source
 -> uniform protected-flat L4;                              PROVED

protected Cartesian L2 lower frame
 -> one fixed bounded same-source truncation reader;        PROVED

R749 grouped marked scalar
 -> physical protected Cartesian L2 lower frame;            OPEN
```

The last line still contains the same-source marked PSD/anchor alignment
and, when starting from an all-common-edge quantity, the normalized
diagonal-spread gate.  Moment bounds compare neither source fields nor
address supports.

---

## 6. Independent checker coverage

The independent checker verifies:

- the `R=2t>=6`, `k=4,8` range;
- the exact quadratic identity with a nonzero centered diagonal correction;
- `M`, `alpha_N`, `beta_N`, pair-flat `L2` normalization, and finite `L4`
  moments;
- exact product-role fourth-moment factorization;
- finite Markov-kernel Jensen contraction and the barycentre identity;
- the truncation tail inequality and the abstract square-root spike;
- exhaustive majority-collider identities for several odd sizes, including
  full-arm independence, centered marked arm means, nonzero marked
  conditional covariance, and zero unmarked product-source flat;
- frozen-primary hashes and provenance/status guards.

These finite checks audit the displayed algebra and typing.  They do not
purport to prove the open graph-origin transfer.
