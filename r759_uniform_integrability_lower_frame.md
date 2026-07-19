# R-759: protected-flat uniform integrability and the lower-frame firewall

## 0. Verdict

Route C has a positive analytic half and a negative origin half.

On the actual protected R-519 arm, assume the pair payloads lie in one
uniformly bounded finite cell-projective class of R-733.  Let

```text
u_d=M_d^(-t/2)sum_(bold e in E_d^t)v_(d,bold e)     (0.1)
```

be the full Cartesian unit address flat.  The unmarked protected source
dilation of R-757 gives a canonical state-preserving Markov factor

```text
Q_d:L2(one arm)->L2(Theta_d),
P_d^arm=Q_d^*Q_d.                                   (0.2)
```

For

```text
z_d=Q_du_d,                                         (0.3)
```

one has a depth-uniform fourth-moment bound

```text
sup_d ||z_d||_4<infinity.                           (UI4)
```

The proof is origin-typed.  Each one-role pair flat has an exact quadratic
formula in complete-grid averages.  R-478's uniform mixed-moment theorem at
orders `4` and `8` bounds that formula in `L4`; the complete arm is a product
of the fixed `t` role flats; and the canonical `Q_d` is an `L4` contraction
by Jensen.  The factors and coefficients may move with completed depth, but
their R-733 projective bounds may not grow.

Consequently, if a separate argument gives

```text
||z_d||_2^2>=eta>0,                                 (0.4)
```

then one fixed truncation level produces bounded same-source readers

```text
y_d=z_d 1_(|z_d|<=L),
||y_d||_infinity<=L,
<y_d,z_d> >=eta/2.                                  (0.5)
```

Thus uniform integrability removes a **reader-regularity** objection after
a protected lower frame is known.

It does not produce that lower frame.  The retained R-749 grouped scalar is
positive in its grouped label/anchor law.  Identifying it with a correlation
against (0.3) in the physical protected source is precisely the unproved
marked common-anchor transfer.  A normalized majority collider makes the
failure exact.  For independent sign arms `(A_e)` and `(B_e)`, let

```text
X_M=M^(-1/2)sum_e A_eB_e,
m_M=sgn(X_M)                           (M odd).      (0.6)
```

Then `m_M` is a bounded binary mark, is independent of either complete arm
separately, and

```text
M^(-1/2)sum_e E[m_M A_eB_e]
 =E|X_M|>=1/sqrt(2).                                 (0.7)
```

The unmarked two-arm source is the trivial iid source, so every centered
arm observable has conditional mean zero and its protected product-of-means
flat is

```text
z_M=0.                                              (0.8)
```

This example has better than uniform `L4`: the proposed protected flat is
identically zero, while the source arm sums have uniformly bounded moments
of every fixed order.  All response in (0.7) is marked conditional
covariance.  Uniform integrability cannot convert it into a source-adapted
mean.

There is a second typing firewall.  An arbitrary Hilbert square root
`P=K^*K` need not be `L4` bounded even when `P` and the whole Gram field are
fixed.  A rank-one contraction can send the unit flat to a rarer and rarer
unit `L2` spike with `L4` norm tending to infinity.  Therefore `(UI4)` uses
the canonical Markov source factor `Q_d`; it is not a consequence of PSD,
trace, incidence estimates, or the symbol `K_d` alone.

The exact surviving lower-frame input is

```text
actual retained marked scalar
 -> a same-source representation <reader_d,z_d>+o(1)
    with uniformly bounded reader budget,

or directly

actual protected Cartesian flat -> ||z_d||_2^2>=eta.          (0.9)
```

The first formulation contains the still-open marked PSD/anchor alignment;
passing from an all-common-edge scalar to the Cartesian pair flat also
contains the separate diagonal-spread gate.  Fourth moments close neither.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. Typed protected pair flats

Fix a protected even arity

```text
R=2t>=6.                                             (1.1)
```

At completed hierarchy depth `d`, put

```text
W_d=[R]^d,             N=R^d,
E_d=binom(W_d,2),      M=N(N-1)/2.                  (1.2)
```

For a centered bounded one-cell function `f`, write

```text
A_df=N^(-1/2)sum_(w in W_d)J_wf.                   (1.3)
```

R-478, through the R-446 moment theorem and multilinear uniform
boundedness, gives constants `C_(R,k)` such that

```text
|int product_(j<=k) A_df_j d eta_d|
 <=C_(R,k)product_j||f_j||_infinity,               (1.4)
```

for centered bounded `f_j` and `k<=2R-1`.  In particular, the orders
`k=4,8` are available because `R>=6`.

At role `i<=t`, let the normalized symmetric pure pair payload be

```text
xi_(i,d)(x,y)
 =sum_(a<=K)c_(i,d,a)
   [f_(i,d,a)(x)g_(i,d,a)(y)
    +g_(i,d,a)(x)f_(i,d,a)(y)]/2,                  (1.5)
```

where all factors are centered and

```text
sum_a|c_(i,d,a)|<=B,
||f_(i,d,a)||_infinity,||g_(i,d,a)||_infinity<=B,
||xi_(i,d)||_2=1.                                  (1.6)
```

This is exactly the R-733 class.  The factors and coefficients may depend
on the completed depth.  They may not depend on an ordinary row parameter
whose limit is still active.

For `e={u,v}`, denote the persistent pair copy of `xi_(i,d)` by
`K_e xi_(i,d)` and define the one-role pair flat

```text
b_(i,d)=M^(-1/2)sum_(e in E_d)K_e xi_(i,d).         (1.7)
```

R-733's pair-synthesis isometry gives `||b_(i,d)||_2=1` under the displayed
normalization.  The complete protected arm is the product of its `t` role
grids, so

```text
v_(d,bold e)=tensor_(i<=t)K_(e_i)xi_(i,d),

u_d=M^(-t/2)sum_(bold e in E_d^t)v_(d,bold e)
   =tensor_(i<=t)b_(i,d),                           (1.8)

||u_d||_2=1.                                       (1.9)
```

The tensor notation is probability-typed: one complete arm is a proper
subset of the `2t` protected roles and therefore has the product role
marginal.  No independence between the two complete arms is asserted.

---

## 2. Exact quadratic formula and the uniform fourth moment

Consider first one real elementary summand

```text
xi(x,y)=[f(x)g(y)+g(x)f(y)]/2.                     (2.1)
```

Let

```text
m_fg=int fg dmu,
h_fg=fg-m_fg,

alpha_N=N/(2sqrt(M)),
beta_N=sqrt(N)/(2sqrt(M)).                          (2.2)
```

Finite summation gives the exact identity

```text
M^(-1/2)sum_(u<v)K_{u,v}xi
 =alpha_N[A_df A_dg-m_fg]-beta_N A_dh_fg.          (2.3)
```

Indeed,

```text
sum_(u<v)[f_u g_v+g_u f_v]
 =(sum_u f_u)(sum_v g_v)-sum_u f_ug_u,             (2.4)
```

and `A_d(fg)=sqrt(N)m_fg+A_dh_fg`.

### Theorem 2.1 (uniform protected-flat `L4` bound)

Under (1.1)--(1.8), there is a constant

```text
C=C(R,t,K,B)<infinity                               (2.5)
```

such that

```text
sup_d ||u_d||_4<=C.                                 (2.6)
```

Let `Q_d` be the canonical protected source factor in (0.2).  Then

```text
z_d=Q_du_d,
sup_d||z_d||_4<=C.                                  (2.7)
```

#### Proof

For real centered `f,g`, Holder and (1.4) give

```text
||A_df A_dg||_4
 <=||A_df||_8||A_dg||_8
 <=C_(R,8)^(1/4)||f||_infinity||g||_infinity.      (2.8)
```

Also

```text
|m_fg|<=||f||_infinity||g||_infinity,
||h_fg||_infinity<=2||f||_infinity||g||_infinity,

||A_dh_fg||_4
 <=C_(R,4)^(1/4)||h_fg||_infinity.                 (2.9)
```

The coefficients `alpha_N,beta_N` are uniformly bounded for `N>=2`.
Equations (2.3), (2.8), and (2.9), followed by the coefficient `ell1`
bound in (1.6), give

```text
sup_(i,d)||b_(i,d)||_4<=C_0(R,K,B).                (2.10)
```

Complex payloads are handled by a fixed real/imaginary polarization,
changing only `C_0`.

The product role marginal and (1.8) now give exactly

```text
||u_d||_4=product_(i<=t)||b_(i,d)||_4
          <=C_0^t.                                 (2.11)
```

Finally, the de Finetti source map has the probability representation

```text
(Q_dF)(theta)=int F dtheta.                         (2.12)
```

Jensen and integration over the directing law imply

```text
||Q_dF||_p<=||F||_p,
1<=p<infinity.                                     (2.13)
```

Apply (2.13) at `p=4` to (2.11).  QED.

The use of the canonical source factor is harmless for the protected Gram:
`P_d^arm=Q_d^*Q_d`, so every Gram entry and `||Q_du_d||_2^2` are the same
protected quantities.  The benefit is that `Q_d` has an actual probability
target on which Jensen and truncation make sense.

### 2.1 Scope of the moment theorem

The finite-projective hypothesis is material.  R-478 controls complete-grid
averages of bounded one-cell factors, and R-733 permits a uniformly bounded
finite expansion into such factors.  Neither theorem supplies (2.10) for an
arbitrary moving entangled unit vector in the pair `L2` space, for growing
projective rank, or for unbounded coefficient mass.

The theorem also does not say that the directing source `Theta_d` is a
visible graph coordinate.  R-757 constructs it after the protected two-arm
limit.  It is a legitimate probability dilation for the Gram and its
reader, not an extra physical arm or time of the original transformation.

---

## 3. Uniform integrability gives a bounded reader after a lower frame

The following lemma is independent of the hierarchy.

### Lemma 3.1 (`L^(2+epsilon)` truncation reader)

Let `z` be a complex random variable satisfying

```text
||z||_2^2>=eta>0,
||z||_(2+epsilon)<=C_p,       epsilon>0.            (3.1)
```

For

```text
y_L=z 1_(|z|<=L),                                  (3.2)
```

one has

```text
||y_L||_infinity<=L,
||y_L||_2<=||z||_2,

<y_L,z>
 =int |z|^2 1_(|z|<=L)
 >=eta-C_p^(2+epsilon)L^(-epsilon).                (3.3)
```

Thus the fixed choice

```text
L^epsilon>=2C_p^(2+epsilon)/eta                    (3.4)
```

gives `<y_L,z> >=eta/2`.

#### Proof

On `{|z|>L}`,

```text
|z|^2<=L^(-epsilon)|z|^(2+epsilon).                (3.5)
```

Subtract this tail from `||z||_2^2`.  QED.

For Theorem 2.1 take `epsilon=2`.  If `||z_d||_2^2>=eta` along infinitely
many depths, one depth-independent `L` gives bounded source readers `y_d`
with response at least `eta/2`.  Since `Q_d` is an `L2` contraction and
`||u_d||_2=1`, their squared reader budgets are at most one.

This reader may move with the completed depth.  It is used only to lower
bound the unmarked protected square and need not be inserted as an R-733
payload.  If a later argument requires it to be a visible inherited graph
mark or a fixed finite cylinder catalogue, that is another origin statement;
the post-limit truncation does not prove it.

Also notice that an `L2` reader already exists once (0.4) is known: take
`y_d=z_d`.  The content of Lemma 3.1 is boundedness/uniform integrability,
not the lower frame itself.

---

## 4. A Gram square root alone has no uniform integrability

Let `H` contain a unit vector `u`.  For each `n`, on one probability target
choose two mutually disjoint events `A_n^+,A_n^-` of mass `1/(2n)` (no
disjointness between different values of `n` is asserted), and put

```text
w_n=sqrt(n)[1_(A_n^+)-1_(A_n^-)].                  (4.1)
```

Then

```text
int w_n=0,
||w_n||_2=1,
||w_n||_4=n^(1/4).                                  (4.2)
```

Define the Hilbert contraction

```text
K_n h=<u,h>w_n.                                    (4.3)
```

For every `n`,

```text
K_n^*K_n=|u><u|,                                   (4.4)
```

so the positive operator and all of its Gram entries are independent of
`n`, while `||K_nu||_4->infinity`.

This is a sharp typing stress.  Incidence estimates and the R-733 endpoint
see the Gram `K_n^*K_n`; they cannot control which probability-space square
root realizes it.  The maps (4.3) are not positive unital Markov maps.
Theorem 2.1 avoids the stress by choosing the canonical conditional-iid
source factor `Q_d`, for which Jensen is available.

---

## 5. The normalized majority collider

Let `M` be odd.  On one probability space take independent fair signs

```text
A_1,...,A_M, B_1,...,B_M.                          (5.1)
```

Put

```text
F_e=A_eB_e,
X_M=M^(-1/2)sum_(e<=M)F_e,
m_M=sgn(X_M).                                       (5.2)
```

There is no zero tie.  The variables `F_e` are iid fair signs, so

```text
S_M:=M^(-1/2)sum_e E[m_MA_eB_e]
    =E[m_MX_M]
    =E|X_M|
    >=1/sqrt(2).                                    (5.3)
```

The last inequality is the `p=1` Khintchine bound; any fixed positive
constant would suffice.

### Lemma 5.1 (all response is conditional covariance)

The mark `m_M` is independent of the full `A` arm and independent of the
full `B` arm.  The two unmarked arms are independent.  For their unique iid
directing source `mathcal C`, which may be taken trivial,

```text
E(A_e|mathcal C)=E(B_e|mathcal C)=0.                (5.4)
```

Every product-of-conditional-means Gram made from centered arm characters
is zero.  In particular its normalized protected flat `z_M` is zero despite
(5.3).  If one instead enlarges the source to `sigma(m_M)` so that the mark
is measurable, the arms cease to be conditionally iid and

```text
E(A_e|m_M)=E(B_e|m_M)=0,
E[m_MA_eB_e]
 =E[m_M Cov_(sigma(m_M))(A_e,B_e)].                 (5.5)
```

Thus the response is either invisible to the unmarked iid source or is
entirely conditional covariance after the mark is adjoined.

#### Proof

Condition on the entire `A` vector.  Multiplication by its fixed signs sends
the independent fair `B_e` to independent fair `F_e`; since `M` is odd,
the sign of their sum is fair.  Thus the conditional law of `m_M` does not
depend on `A`, and `E(m_M|A)=0`.  The same argument holds with the arms
reversed.  Independence of the unmarked arms is part of (5.1).  Their
conditional means over the trivial iid source vanish, proving (5.4) and the
zero Gram.  The trivial directing source is unique here: if the iid law
`mu` admitted a representation `mu^(tensor 2)=int theta^(tensor 2)dPi(theta)`,
then its one-coordinate marginal gives `int theta dPi=mu`, while applying
the two-coordinate identity to each atom `C` of the finite sign alphabet
gives

```text
int |theta(C)-mu(C)|^2 dPi(theta)=0.
```

Hence `theta=mu` almost surely.  Conditioning only on `m_M` leaves each arm
sign centered by the same one-time-pad symmetry.  Since `m_M` is then source
measurable, the ordinary conditional-covariance identity gives (5.5).  QED.

The construction has the exact normalized scale and a binary mark with
atoms of mass `1/2`.  The arm sums and the product sum have uniformly
bounded moments of every fixed order.  Therefore no `L4`, `L^(2+epsilon)`,
Paley--Zygmund, or truncation argument can turn (5.3) into a lower bound for
the protected source mean.

The table can be placed at disjoint coordinate blocks of one Bernoulli
shift, so it has a literal finite-stage one-`T` realization and exact
off-block mixing.  Its mark is derived from both completed arms, not a
previsible fixed graph role.  Its independent edge labels are not the full
R-730/R-519 pair-address compiler.  It is an implication stress, not a bad
completed graph hierarchy and not a multiple-mixing counterexample.

The collider is the normalized many-edge version of `m=YZ`.  It shows
exactly why the positive R-749 grouped label coefficient cannot be moved to
the protected source by a moment argument: grouped self-generation permits
the mark to store the arm covariance.

---

## 6. What the grouped R-749 norm actually controls

At its completed grouped depth, R-749 proves for its quantized orbit-window
label `L_d` that

```text
T_d^grp
 =||E(v_d|sigma(L_d))||_2^2
 >=c_*>0.                                           (6.1)
```

This is already a valid lower norm, but it belongs to the **grouped label
source**.  The protected Route-C flat is

```text
z_d=Q_du_d                                           (6.2)
```

on the R-519 conditional-iid source after the physical interleaved
compiler.  Neither equality nor a bounded intertwiner between the two
conditional expectations is registered.

The only elementary implication is the correctly typed one.  If, on the
same protected source, one has readers `r_d` with

```text
||r_d||_2<=B_0,
|S_d-<r_d,z_d>|=o(1),
S_d>=tau>0,                                         (6.3)
```

then Cauchy--Schwarz gives

```text
||z_d||_2>=tau/(2B_0)                               (6.4)
```

eventually, and Theorem 2.1 plus Lemma 3.1 supplies bounded readers.  But
(6.3) is exactly a same-row marked source-adaptation/PSD-alignment estimate.
Writing it down does not prove it.

There is also an address distinction.  The first protected scalar produced
by marked covariance transfer lives on an all-common-edge diagonal.  The
flat in (0.1) sums independent role-edge labels.  Moving a lower bound from
the former to the latter is `G_diagonal-spread`.  Uniform moments of either
vector do not compare their supports or their normalized inner product.

Accordingly Route C factors as

```text
R733 finite-projective protected flat
 + R478/R446 moments + canonical source Q_d
 -> uniform L4;                                             PROVED

protected L2 lower frame
 -> bounded truncation reader;                              PROVED

R749 grouped scalar
 -> physical protected L2 lower frame;                      OPEN
   (contains marked anchor alignment and diagonal spread)

uniform L4 / bounded truncation
 -> that lower frame;                                       CLOSED NO
                                                               softly.
```

The word `softly` records the provenance firewall: the majority collider is
a finite-stage moving-mark stress, not the actual completed nonproduct
one-`T` hierarchy.
