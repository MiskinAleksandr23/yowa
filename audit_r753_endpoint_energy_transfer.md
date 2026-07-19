# Independent R-753 audit: endpoint energy transfer and its exact normalization

## 0. Verdict

**ACCEPT, with one wording correction and one quantifier firewall.**  The
R-742 additive-energy ledger gives a valid finite-array estimate for the
actual retained endpoint kernel, without splitting the two roles driven by
one row index.  The exact estimate is

```text
|Avg_m K_m|^2
 <=[Avg_m (E_m-N^2)/N^3]
   [N Avg_m sum_(g!=0)|b_m(g)|^2],                 (0.1)
```

where

```text
K_m=N^(-1)sum_(u!=w)B_m(u,w),
b_m(g)=M_m(g)^(-1)sum_(s_w-s_u=g)B_m(u,w).         (0.2)
```

For R-742 rows, the first bracket is at most `theta_r^d`.  The second
bracket is a moving marked gap-profile norm and is not controlled by any
registered theorem.  Thus (0.1) is a conditional endpoint-transfer
criterion, not a source of a positive endpoint mean.

The normalization is sharp.  Energy controls

```text
N^(-3/2)sum_g M(g)c_g,
```

for a bounded `ell2` gap profile.  The endpoint has `N^(-1)` and is
therefore larger by `sqrt(N)` at the same profile.  Even the minimum possible
off-word energy is of order `N^2`, so energy alone cannot make the endpoint
normalization small.

The Bernoulli majority kernel gives exact compensation: its positive
response is spread over all `N(N-1)` off-word pairs, while decreasing gap
energy forces more occupied gap fibres and enlarges the second bracket in
(0.1).  It is not necessary, and is generally not correct, to say that
there are "mostly distinct gaps" or `Theta(N^2)` distinct gaps.  The safe
statement is that all off-word pairs contribute with the same sign across
all occupied gap fibres.

Finally, R-730 constructs an all-legal finite product box at each fixed
depth.  A positive mean on such a box conditionally selects a legal row.
Neither R-742 nor the box construction supplies that mean.  A compatible
all-depth branch additionally requires the positive means to hold on one
predeclared nested system; separately rebuilding a good box at every depth
does not prove this quantifier.

No AFS theorem, graph-origin theorem, or multiple-mixing theorem follows.

---

## 1. Coupled finite arrays and the actual kernel

Fix depth `d`, put

```text
W=[r]^d,                 N=r^d,
m=(m_1,...,m_d),
s_(m,u)=sum_(j=1)^d p_(u_j)(m_j).                  (1.1)
```

The same `m_j` selects both physical roles at level `j`.  No argument below
introduces `2d` independently moving indices.

After the R-749 quantizer, rare-atom deletion, cylinder representatives and
polarization have been frozen, collect the finite summands of the actual
physical endpoint into its word kernel `B_m(u,w)`.  This is only a grouping
of the concrete scalar sum; it asserts no common feature factorization.
Then exactly

```text
K_m=N^(-1)sum_(u!=w)B_m(u,w).                      (1.2)
```

For a legal R-730 row define

```text
M_m(g)=#{(u,w):s_(m,w)-s_(m,u)=g},
E_m=sum_g M_m(g)^2.                                (1.3)
```

The word times are distinct, so `M_m(0)=N`, consisting only of `u=w`.
Consequently the off-word energy is

```text
E_m^o=E_m-N^2=sum_(g!=0)M_m(g)^2.                 (1.4)
```

For every occupied nonzero gap put

```text
b_m(g)=M_m(g)^(-1)
       sum_(s_(m,w)-s_(m,u)=g)B_m(u,w).            (1.5)
```

Equations (1.2) and (1.5) give the exact identity

```text
K_m=N^(-1)sum_(g!=0)M_m(g)b_m(g).                 (1.6)
```

This is the maximal gap reduction available for an arbitrary marked
kernel.  The kernel need not be constant on one gap fibre; only its fibre
mean enters the scalar.

---

## 2. Exact array Cauchy inequality

Let `Lambda` be any finite set of legal coupled rows.  Apply
Cauchy--Schwarz to the disjoint array of coordinates `(m,g)` in (1.6):

```text
|Avg_m K_m|^2
 <=1/(|Lambda|^2 N^2)
   [sum_(m,g!=0)M_m(g)^2]
   [sum_(m,g!=0)|b_m(g)|^2].                       (2.1)
```

Regrouping the two factors gives (0.1):

```text
|Avg_m K_m|^2
 <=[Avg_m E_m^o/N^3]
   [N Avg_m sum_(g!=0)|b_m(g)|^2].                 (2.2)
```

R-742 gives, on a uniformly separated finite box,

```text
E_m/N^3<=theta_r^d,
theta_r=1-1/r+1/r^2<1,                             (2.3)
```

for every row in the box.  Hence, with

```text
R_Lambda(B)^2=N Avg_m sum_(g!=0)|b_m(g)|^2,         (2.4)
```

one has

```text
|Avg_m K_m|<=theta_r^(d/2) R_Lambda(B).            (2.5)
```

The same estimate applied to the difference between actual physical and
grouped finite endpoint kernels gives a legitimate conditional AFS
criterion:

```text
R_Lambda(B^int-B^grp)=o(theta_r^(-d/2))
 -> Avg_m(K_m^int-K_m^grp)=o(1).                   (2.6)
```

Equation (2.6) does not prove its hypothesis.  It is useful only after the
two endpoint kernels have been realized on the same frozen finite
catalogue and a separate origin-sensitive estimate controls their moving
gap-fibre means.

Jensen on every fibre gives the weaker raw-kernel bound

```text
R_Lambda(B)^2
 <=N Avg_m sum_(u!=w)
       |B_m(u,w)|^2/M_m(s_(m,w)-s_(m,u))
 <=N Avg_m ||B_m||_(HS,o)^2.                       (2.7)
```

Even granting `||B_m||_(HS,o)=O(1)` gives only
`R_Lambda=O(sqrt(N))`.  Since

```text
N theta_r^d=(r-1+1/r)^d,                           (2.8)
```

this bound grows for every `r>=2`; it does not close (2.5).

---

## 3. The legitimate large-sieve normalization

For one row and an arbitrary gap profile `c in ell2(Z)`, Cauchy gives

```text
|N^(-3/2)sum_(g!=0)M_m(g)c_g|
 <=sqrt(E_m^o/N^3)||c||_2
 <=theta_r^(d/2)||c||_2.                           (3.1)
```

This is the scalar large-sieve form of R-742.  More generally, if `f` has
Haar spectral density `rho_f<=L`, put

```text
Y_m=N^(-3/2)sum_(g!=0)M_m(g)U^(-g)f.               (3.2)
```

Parseval gives

```text
||Y_m||_2^2<=L E_m^o/N^3.                          (3.3)
```

Consequently, even for moving tests `h_m`, another Cauchy inequality gives

```text
|Avg_m <Y_m,h_m>|
 <=sqrt(L Avg_m E_m^o/N^3)
   sqrt(Avg_m ||h_m||_2^2).                        (3.4)
```

Equivalently, the cross-correlation coefficients obey

```text
sum_g |<U^g f,h>|^2<=L||h||_2^2.                  (3.5)
```

This follows in the direct-integral spectral representation from
`|<f(z),h(z)>|^2<=rho_f(z)||h(z)||^2`, followed by Parseval.

To identify the endpoint (1.2) with (3.4), one would need an exact
representation such as

```text
B_m(u,w)=N^(-1/2)<U^(s_(m,w)-s_(m,u))f,h_m>        (3.6)
```

or a uniformly bounded finite matrix version.  R-749 supplies no such
representation for its nonlinear future-dependent mark, and a general
mixing payload need not have bounded Haar spectral density.

Without the factor `N^(-1/2)` in (3.6), the endpoint is `sqrt(N)` times the
quantity in (3.4).  Its energy factor is then

```text
sqrt(N E_m^o/N^3)=sqrt(E_m^o/N^2).                 (3.7)
```

Since the positive integers `M_m(g)` have total mass `N(N-1)`,

```text
E_m^o=sum_(g!=0)M_m(g)^2
     >=sum_(g!=0)M_m(g)=N(N-1).                    (3.8)
```

Thus even the smallest possible off-word energy makes (3.7) at least
`sqrt(1-1/N)`.  No improvement of additive energy alone can make the
endpoint normalization vanish.

---

## 4. Sharp majority compensation

In the Bernoulli majority model,

```text
P X_w=beta_N L,
beta_N=c_N/sqrt(N).                                 (4.1)
```

Therefore its grouped word kernel is constant:

```text
B(u,w)=beta_N^2=c_N^2/N,                           (4.2)
```

and

```text
K=N^(-1)sum_(u!=w)B(u,w)
  =c_N^2(1-1/N).                                   (4.3)
```

Let

```text
D=#{g!=0:M(g)>0}.                                  (4.4)
```

For (4.2), every gap-fibre mean equals `beta_N^2`, so the second bracket in
(2.2) is

```text
N sum_(g!=0)|b(g)|^2
 =N D beta_N^4=c_N^4 D/N.                          (4.5)
```

On the other hand, Cauchy applied to the multiplicities gives

```text
(E-N^2)D
 >=[sum_(g!=0)M(g)]^2
 =N^2(N-1)^2.                                      (4.6)
```

Multiplying the two brackets from (2.2) therefore gives at least

```text
beta_N^4(N-1)^2=K^2.                               (4.7)
```

If all occupied nonzero gap fibres have equal multiplicity, (4.6), and
hence the energy-transfer bound, is equality.  In particular a Sidon-type
set with all oriented nonzero gaps distinct has `D=N(N-1)` and
`E-N^2=N(N-1)`, and (2.2) is exact.

Thus low energy increases the number of occupied fibres and forces exactly
the gap-profile growth needed to preserve the order-one constant marked
response.  This is the sharp normalization obstruction.

The block-index kernel

```text
e_N(j,k)=E_N^grp 1_(j=k)                           (4.8)
```

then shows the independent obstruction in the external row indices: the
synchronized mean is order one and a diffuse rectangular mean is `O(1/J)`.
The word-gap energy inside each block is unchanged.  This is a literal
one-`T` Bernoulli implication stress, but it is not identified with the
actual R-425 endpoint and is not an AFS counterexample.

---

## 5. External row averaging and selection

R-742 bounds each internal `E_m`; it does not bound cross-row gap
collisions.  For a common, nonmoving profile `c(g)`, define

```text
R_Lambda(g)=sum_(m in Lambda)M_m(g),
E_Lambda^cross=sum_g R_Lambda(g)^2.                (5.1)
```

Then the legitimate common-profile bound is

```text
|1/(|Lambda|N) sum_(m,g)M_m(g)c(g)|
 <=sqrt(E_Lambda^cross)/(|Lambda|N)||c||_2.         (5.2)
```

Per-row R-742 only gives

```text
E_Lambda^cross
 <=[sum_m sqrt(E_m)]^2,                            (5.3)
```

which has no `|Lambda|^(-1/2)` gain.  Such a gain would require a new
cross-row gap-incidence bound.  For the actual endpoint the profiles
`b_m` move with the row, so the direct-sum estimate is (2.2), again with no
averaging gain.

A positive average of `Re K_m` on one finite all-legal box does select a
positive legal row by the elementary maximum principle.  This implication
is conditional on that positive average.  R-742 supplies neither its sign
nor its size.  To obtain one compatible infinite hierarchy, the positive
means must moreover occur on one nested system of boxes; good rows selected
from independently rebuilt boxes need not form a branch.

The exact ledger is therefore

```text
finite-array energy inequality (2.2);                 PROVED
matched N^(-3/2) large-sieve estimate;                 PROVED
sharp majority compensation;                          PROVED
R-742 -> positive physical endpoint mean;              CLOSED NO
positive mean -> one legal row at fixed depth;         CONDITIONAL/PROVED
positive means on one nested system -> limsup branch;  CONDITIONAL/PROVED
origin-sensitive endpoint mean or direct DER;          OPEN.
```

The companion checker `verify_audit_r753_endpoint_energy_transfer.py`
reconstructs (2.2), (3.8), and the exact majority compensation with integer
and rational arithmetic.

