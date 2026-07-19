# R-169: innermost-slab Bessel regrouping of every collision word

## 0. Scope and conclusion

Fix a least failed order `r>=3` and the homogeneous balanced-sign reduction
of R-141.  Retain the notation and the ordered recursive grid hierarchy
`eta_d` of R-109 and R-161.  Thus `f` is centered, `||f||_2=1`, the marked
row has top coefficient `Phi`, and the normalized coefficient vector at
scale `q` is

```text
d_i^(q)=c_i^(q)/(sum_j(c_j^(q))^2)^(1/2),
alpha_q=sum_i(d_i^(q))^r,
beta_q=r! product_i d_i^(q).                           (0.1)
```

R-161 showed that, after constant faces are removed, every nonzero sector
word ends in a permutation, but an arbitrary string of collision and
permutation letters may precede that last permutation.  The purpose of
this note is to sum all those preceding letters at once.

The exact result is

```text
K_d=(product_(q=1)^d alpha_q)K
    +sum_(q=1)^d beta_q(product_(ell=q+1)^d alpha_ell)Psi_q,              (0.2)

|Psi_q|<=1.                                                (0.3)
```

Here `K=kappa_r(f,...,f)`, and `Psi_q` is one ordinary top moment of a
variance-one linear statistic on the `r` innermost slabs of `eta_q`.
In particular `Psi_1=Phi`.  Every word such
as `HM`, `H^2M`, `MHM`, and every longer word ending in `M` is already
contained in exactly one `Psi_q`.

Combining (0.2) with the sharp coefficient gap of R-161 gives

```text
|K_d|<=|K|+C_r(1-product_q|alpha_q|)<=|K|+C_r,
C_r=r!/(r^(r/2)-r).                                    (0.4)
```

Thus the static proper-slab and axis-line laws already control the complete
collision sum strongly enough to close the proposed cumulant-growth route:
no choice
of step-dependent Laurent rows can make these standardized cumulants
unbounded.  This is not a proof of multiple mixing; it is a strict no-go
for that amplification mechanism.

R-172 subsequently adds R-151's genuinely dynamic arbitrary-face
reduction and proves the sharper identity

```text
Psi_q=Phi product_(ell<q)alpha_ell.                   (0.5)
```

Equivalently, every sector with two or more nonconstant letters is zero.
The arguments below remain the standalone static regrouping and Bessel
audit which precede that sharpening.

---

## 1. Pairwise orthogonality of all cells

Write

```text
V_d=[r]^d,
e_u=f o pi_u in L^2(eta_d),       u in V_d.             (1.1)
```

### Lemma 1.1

For every `d>=0`, the family `(e_u)_(u in V_d)` is orthonormal.

#### Proof

Each coordinate marginal of `eta_d` is `mu`, so every `e_u` has mean zero
and norm one.  Take distinct cells `u,v`.  Remove their common innermost
coordinates one at a time using the coordinate-face marginal law.  At the
first coordinate at which the two remaining cell labels differ, the two
variables lie in two distinct innermost slabs.  R-109 says that every
proper family of innermost slabs has product law.  Since `r>=3`, two slabs
are a proper family, and hence

```text
int e_u e_v d eta_d=0.                                  (1.2)
```

This proves orthonormality.  No permutation of ordered limits is used.
QED.

For later use, if `a_u` is any real coefficient vector on `V_d`, then

```text
||sum_u a_u e_u||_2^2=sum_u a_u^2.                     (1.3)
```

---

## 2. The innermost-slab response tensor and its Bessel bounds

Regard `eta_(d+1)` as a coupling of its `r` **innermost** slabs, each of
which has law `eta_d`.  This is the proper-slab decomposition, not the
dynamic cluster decomposition: the R-109 recursion adds a new outermost
scale.  Put `s=r-1`, distinguish innermost slab zero as target, and write
the other slabs as `z_1,...,z_s`.  Their joint marginal is exactly
`eta_d^(tensor s)`.  Conditional expectation therefore defines a
contraction

```text
A_d:L^2(eta_d)->L^2(eta_d^(tensor s)),
A_dF=E_(eta_(d+1))(F(z_0)|z_1,...,z_s).                (2.1)
```

For cells `u_0,...,u_s in V_d`, define

```text
c_d(u_0,...,u_s)
 =int product_(j=0)^s e_(u_j)(z_j)d eta_(d+1)
 =<A_de_(u_0), e_(u_1) tensor...tensor e_(u_s)>.       (2.2)
```

The remote tensors in (2.2) are orthonormal by Lemma 1.1.  Bessel and
contractivity give, for every fixed target cell,

```text
sum_(u_1,...,u_s in V_d)|c_d(u_0,...,u_s)|^2<=1.       (2.3)
```

Applying the same argument to `A_d^*` gives, for every fixed remote tuple,

```text
sum_(u_0 in V_d)|c_d(u_0,...,u_s)|^2<=1.               (2.4)
```

Every axis line of `eta_(d+1)` has the original line law `lambda`.
Consequently, fixing the outer cell `u` and varying only the innermost slab
label gives the original coefficient:

```text
c_d(u,...,u)=Phi.                                      (2.5)
```

Consequently the genuinely transverse entries satisfy the sharper row
reserve

```text
sum_((u_1,...,u_s)!=(u_0,...,u_0))
 |c_d(u_0,u_1,...,u_s)|^2<=1-|Phi|^2.                 (2.6)
```

Equations (2.3)--(2.6) are exact consequences of the static proper-slab and
axis-line laws.  They do not by themselves create
a common-target sunflower: (2.5) pairs different predictors with the
orthogonal family of different targets `e_u`.

---

## 3. Identification of every surviving sector

Let a depth-`d+1` sector word end in a permutation:

```text
Theta=(theta_1,...,theta_d,sigma),       sigma in S_r. (3.1)
```

For argument role `j`, put

```text
u_j=(theta_1(j),...,theta_d(j)) in V_d.                (3.2)
```

The permutation `sigma` merely assigns the `r` identical role functions
to the `r` innermost slabs.  Relabeling the slab indices in (2.2) gives

```text
C(Theta)=c_d(u_(sigma^(-1)(0)),...,u_(sigma^(-1)(r-1))).               (3.3)
```

Thus the innermost-slab response tensor is not a new relaxation: it is exactly
the complete collection of R-161 sectors whose rightmost nonconstant
letter is `M`.  In particular, at `r=3`, an `HM` word is an off-diagonal
entry such as `c_1(a,a,b)` after a role permutation.  Formula (2.6) bounds
the sum of the squares of every such entry sharing one literal target.

---

## 4. Regrouping by the rightmost nonconstant letter

Let `K_d` denote the ordered depth-`d` normalized cumulant in R-161,

```text
K_d=(L_(c^(1))...L_(c^(d))C)(empty).                  (4.1)
```

Expand (4.1) into map words and classify them by their rightmost
nonconstant letter.

* The unique class with no nonconstant letter consists entirely of
  constant maps.  Face deletion and summation of their weights gives
  `(product_q alpha_q)K`.
* A word whose rightmost nonconstant letter is intermediate vanishes by
  the innermost proper-slab rule.
* If the rightmost nonconstant position is `q`, its letter is a
  permutation.  Every later position `ell>q` is constant and contributes
  the scalar `alpha_ell`.  At position `q`, summing the permutation weights
  contributes `beta_q`.  It remains to sum without restriction over every
  map at the earlier positions `1,...,q-1`.

For the last sum put

```text
a_u^(q)=product_(ell=1)^(q-1)d_(u_ell)^(ell),
F_q=sum_(u in V_(q-1))a_u^(q)e_u.                     (4.2)
```

Multilinearity shows exactly, with no estimate, that the unrestricted
prefix sum is

```text
Psi_q=int product_(j=0)^(r-1)F_q(z_j)d eta_q.          (4.3)
```

Indeed, independently choosing the cell `u_j` in the expansion of each
copy of `F_q` is the same as choosing the maps
`theta_1,...,theta_(q-1)` argument by argument.  Because every slab carries
the same `F_q`, the permutation average at position `q` does not change
(4.3).  This proves the exact decomposition (0.2).

By Lemma 1.1 and (0.1),

```text
E_(eta_(q-1))F_q=0,
||F_q||_2^2=sum_u(a_u^(q))^2
           =product_(ell<q)sum_i(d_i^(ell))^2=1.      (4.4)
```

The marginal of the remote `r-1` slabs in (4.3) is the product law.
Therefore, using (2.1) with `F_q` in every slot,

```text
|Psi_q|
 =|<A_(q-1)F_q,F_q^(tensor(r-1))>|
 <=||F_q||_2 ||F_q^(tensor(r-1))||_2=1.               (4.5)
```

Because every proper slab marginal is product and `F_q` is centered, its
top cumulant in `eta_q` equals the moment (4.3).  Thus no cumulant term was
lost in the use of conditional expectation.

For `q=1`, `V_0` has one cell, `F_1=f`, and the original axis-line law
gives `Psi_1=Phi`.

---

## 5. The uniform telescoping bound

Let `a_q=|alpha_q|`.  R-161's sharp gap says

```text
|beta_q|<=C_r(1-a_q).                                  (5.1)
```

Taking absolute values in (0.2), using (0.3), and observing the exact
telescoping identity

```text
sum_(q=1)^d(1-a_q)product_(ell=q+1)^d a_ell
 =1-product_(q=1)^d a_q,                              (5.2)
```

gives

```text
|K_d|
 <=|K|product_q a_q
   +C_r(1-product_q a_q)
 <=max(|K|,C_r)
 <=|K|+C_r.                                           (5.3)
```

The slightly looser last form is (0.4).  This bound is independent of
depth, all scale choices, all signs of the coefficients, and every
collision pattern.

Negative original times are harmless: the construction uses only common
translation invariance, pairwise separation, and the ordered cluster
limits.  No rate of mixing, common-scale limit, or exchange of weak limits
appears.

---

## 6. Why the Bessel estimate is not yet an order-lowering theorem

For every `u`, (2.5) supplies a predictor with coefficient `Phi`, but its
target is `e_u`.  The targets are orthonormal.  If `N` face copies are
averaged into one unit target

```text
G=N^(-1/2)sum_(j=1)^N e_(u_j),                         (6.1)
```

then the coefficient of the `j`th diagonal predictor is only
`Phi/sqrt(N)`, and the Bessel sum remains `|Phi|^2`.  This is exactly the
target--overlap conservation identified in R-163.

Likewise, (2.6) says that a nonzero collision entry consumes some of the
fixed row energy `1-|Phi|^2`; it does not force that energy to branch into
arbitrarily many equal entries.  A proof of multiple mixing would still
need an origin-specific branching or fixed-target identity.  The present
result proves that the variance-normalized partition/cumulant transfer
cannot manufacture such branching merely by iterating its collision
alphabet.

R-172 later shows that the same-source recursion does not branch these
entries: it annihilates them.  What remains is the single axis coefficient
`Phi` on mutually orthogonal targets, so even that stronger identity does
not by itself force `Phi=0`.
