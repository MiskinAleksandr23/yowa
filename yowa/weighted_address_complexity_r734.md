# R-734: full Schur-weighted address masks and exponential complexity escape

## 0. Verdict

The R-506/R-516 complete-injective endpoint is uniform under a much larger
moving address class than a fixed dictionary.  No digitwise factorization is
needed: it is enough to control the trace-class Schur multiplier norm of the
**whole depth-`d` occurrence weight** in every physical target cut.

Fix `r>=5`.  For an occurrence history

```text
phi:O=[r] times {0,1} ->W_d=[r]^d                  (0.1)
```

let `w_d(phi)` be a complex scalar weight.  In target role `a`, view `w_d`
as the rectangular matrix whose rows are the two target occurrence words and
whose columns are the `2r-2` remote occurrence words.  Let

```text
Lambda_S(w_d)
 =max_(a in[r]) ||A ->w_(d,a) Schur-product A||_(S1->S1). (0.2)
```

For uniformly bounded depth-moving cell-local payloads in the R-733 class,
the weighted complete-injective endpoint obeys

```text
|D_d^inj[w_d]|
 <=C_(r,payload)sqrt(d+1)exp(-kappa_r d)
       Lambda_S(w_d),                               (0.3)
```

where `kappa_r>0` is the exact R-516 exponent.  Hence, if on an infinite
depth set `J`,

```text
|D_d^inj[w_d]|>=epsilon>0,                 d in J,  (0.4)
```

then

```text
Lambda_S(w_d)
 >=[epsilon/C_(r,payload)](d+1)^(-1/2)
       exp(kappa_r d),                    d in J.   (0.5)
```

This includes arbitrary depth-dependent rank-one target/remote weights,
bounded full-depth Schur multipliers, and bounded mixtures of digitwise
completely contractive Schur factors.  A survivor must therefore pay an
explicit exponential occurrence-mask complexity.

There is a crucial normalization firewall.  A unit Hilbert product
`q_d tensor g_d` tested directly against the cochannel corresponds in (0.3)
to the physical weight

```text
w_d=N_d^r conjugate(g_d)q_d,                        (0.6)
```

because `D_d^inj` carries the factor `N_d^(-r)`.  Its Schur norm need not be
small.  Moreover a general response product may have support outside the
complete-injective selector, in which case its direct correlation is not a
weighted endpoint at all.  R-734 therefore does not bypass R-731's
whole-rectangle CI condition or prove Route B.

The norm in (0.2) is also different from R-731's CI atomic gauge and
R-720's representation-theoretic coefficient mass.  No comparison among
the three is asserted.

---

## 1. The weighted endpoint and its full-depth matricization

Put

```text
N_d=r^d,
Gamma_d(phi;h)
 =int_(eta_d) product_(x in O)J_(phi(x))h_x,         (1.1)
```

where the occurrence functions `h_x` are centered and bounded.  Define

```text
D_d^inj[w;h]
 =N_d^(-r) sum_(phi:O hookrightarrow W_d)
       w_d(phi)Gamma_d(phi;h).                      (1.2)
```

Finite symmetric pair-payload expansions are handled by R-733; it is enough
to prove the theorem for

```text
max_(x in O)||h_x||_infinity<=B.                    (1.3)
```

For target role `a`, identify a complete occurrence map with a rectangular
index

```text
row=(phi(a,0),phi(a,1)) in W_d^2,
column=(phi(i,b))_(i!=a,b=0,1) in W_d^(2r-2).       (1.4)
```

Extend `w_d` arbitrarily to noninjective maps if it was initially specified
only on the injective set; (0.2) is an assumption on one such displayed
extension.  The endpoint itself depends only on the injective entries.
Different extensions may have different Schur norms, so one may equivalently
take the infimum over all extensions.  To avoid an extra symbol, the report
uses a fixed extension and the upper bound (0.2).

Testing the Schur map on a matrix unit gives

```text
sup_phi |w_d(phi)|<=Lambda_S(w_d).                  (1.5)
```

The weight is paired only after the literal chronological depth-`d`
coefficient field has been formed.  It never changes a row parameter or the
order of limits.

---

## 2. Late first-separation chambers

Fix a first-separation length `ell` and the non-discrete equality partition
`pi` of the innermost `ell-1` suffix.  R-516 chooses a physical target role
`a=a(pi)` and constructs the normalized **unweighted** exact chamber mask
`W_(d,ell,pi)` with

```text
||W_(d,ell,pi)||_1
 <=r |pi|! r^(-(ell-1)/2).                          (2.1)
```

This bound already includes the quotient-Moebius exact-kernel Schur filter.
It follows from the tensor mask

```text
J_r^(tensor(d-ell)) tensor S_(r,pi)
       tensor E_(r,pi)^(tensor(ell-1)),              (2.2)
```

with `||J_r||_1=1`, `||S_(r,pi)||_1<=r`, and
`||E_(r,pi)||_1<=r^(-1/2)`.

The weighted chamber mask is simply

```text
W_(d,ell,pi)[w]
 =w_(d,a(pi)) Schur-product W_(d,ell,pi).            (2.3)
```

Therefore the definition (0.2), applied only after the full unweighted mask
has been assembled, gives

```text
||W_(d,ell,pi)[w]||_1
 <=Lambda_S(w_d) r |pi|! r^(-(ell-1)/2).            (2.4)
```

Pair this once against the completed physical cochannel contraction.  With
the uniform payload scale from (1.3),

```text
|D_(d,ell,pi)[w;h]|
 <=C_(r,B)Lambda_S(w_d)|pi|!r^(-(ell-1)/2).         (2.5)
```

No monotonicity under support restriction and no digitwise multiplier
tensorization is used.  This is why the full-depth Schur norm is the clean
quantity.

---

## 3. Early separation remains uniform

R-506 handles first separation below a fixed fraction of `d` by an exact
physical support automaton and one Hilbert--Schmidt budget.

1. Every coefficient outside the automaton support is exactly zero.  A
   scalar weight cannot revive it.
2. On the surviving support, (1.5) bounds the absolute weight by
   `Lambda_S(w_d)`.  Cauchy--Schwarz therefore gives the unweighted R-506
   estimate multiplied by at most `Lambda_S(w_d)`.

Thus R-506 (5.7) remains valid with the same exponential factor and the one
extra multiplier norm.  Balance it with (2.5) at

```text
delta_r=log(r^(2r-2)/(r+L_r))>0,
theta_r=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.         (3.1)
```

After summing the fixed Bell number of suffix partitions,

```text
|D_d^inj[w;h]|
 <=C_(r,B)sqrt(d+1)exp(-kappa_r d)Lambda_S(w_d).    (3.2)
```

This proves (0.3).  Rearrangement on `J` proves (0.5).

The same proof is uniform in a finite physical cut/state set because (0.2)
is imposed in every target role which the suffix proof may select.

---

## 4. Concrete subclasses

### 4.1 Full-depth rank-one weights

If in one target cut

```text
w_(d,a)(row,column)=u(row)v(column),                (4.1)
```

then Schur multiplication is left and right diagonal multiplication, so

```text
||S_w||_(S1->S1)=||u||_infinity||v||_infinity.      (4.2)
```

To use (0.3) through every possible rerooting, the corresponding bound is
needed in all physical target cuts.  A role-product occurrence weight

```text
w_d(phi)=product_(i<r)u_i(phi(i,0),phi(i,1))        (4.3)
```

has (4.1) in every cut and

```text
Lambda_S(w_d)<=product_i||u_i||_infinity.           (4.4)
```

This is the address-side form naturally compatible with R-731's role
products, subject to the normalization and support firewalls in Section 5.

### 4.2 Digitwise Schur-factorized weights

Suppose

```text
w_d(phi)=sum_k c_(k,d)product_(j=1)^d
                    m_(k,d,j)(theta_j(phi)),        (4.5)
```

and every one-digit Schur multiplier is **completely** trace-class
contractive in every physical cut.  After the fixed coordinate
permutations, a product in (4.5) is the tensor amplification/composition of
those multipliers and is a full-depth contraction.  Hence

```text
Lambda_S(w_d)<=sum_k|c_(k,d)|.                      (4.6)
```

The word ``completely'' prevents an unproved claim that an arbitrary
bounded map on one finite trace class retains the same norm under tensor
amplification.  Rank-one digit tables are elementary completely contractive
examples.

Thus bounded finite mixtures, fixed-cylinder weights with bounded
Schur-atomic variation, and any subexponential right side of (4.6) are
excluded by (0.5).

---

## 5. Relation to the exposed-response program

Let `B_d` be the physical target-versus-remote pair cochannel.  A direct
unit-vector response is

```text
<B_d q_d,g_d>
 =sum_(row,column)B_d(column,row)
     q_d(row)conjugate(g_d(column)).                (5.1)
```

There are two separate reasons why (0.3) does not automatically kill it.

1. **Selector.**  Equation (1.2) retains only globally complete-injective
   occurrence tuples.  Formula (5.1) equals such an endpoint only if the
   whole coefficient rectangle of `q_d tensor g_d` lies in that selector,
   or after explicitly multiplying (5.1) by it.  This is exactly why
   R-731 builds whole-rectangle CI admissibility into its atom set.
2. **Normalization.**  When the selector condition holds, (5.1) is (1.2)
   with the weight (0.6), not with the unscaled Hilbert product.  Even though
   `||q_d||_infinity,||g_d||_infinity<=1`, the physical Schur bound allowed
   by (0.6) is as large as `N_d^r`.  A useful Route-A conclusion needs the
   coefficients spread at the physical `N_d^(-r)` scale.

Consequently R-734 identifies an exact third quantitative requirement:
support-preserving factorization must also be physically flat enough that
the rescaled occurrence Schur norm is subexponential below `exp(kappa_r d)`.
Neither a merely nonzero singular response nor abstract rank one supplies
this.

### 5.1 Three distinct projective norms

```text
Lambda_S(w_d): full occurrence-mask Schur norm across target cuts;
pi_CI(T):      atomic gauge of an exposed remote response vector;
L:             coefficient ell1 mass of a coherent finite-group field.
```

They are typed on different objects.  R-734 proves no arrow among them.
In particular exponential `Lambda_S` does not select a character, while a
small unrestricted projective decomposition may leak outside the CI
selector.

The R-704 majority compiler is an abstract stationary joining rather than a
one-`T` hierarchy.  If an analogous genuinely origin-generated weighted
endpoint survived, (0.5) would force exponential full Schur complexity.
No exact `Lambda_S` for that compiler is claimed.

---

## 6. Firewalls and status

1. **Complete-injective endpoint only.**  An arbitrary weighted collision
   selector need not preserve R-478's canonical `U`-statistic regrouping.
2. **Extension cost.**  A weight given only on injective entries needs a
   full matrix extension with controlled Schur norm; entrywise boundedness
   alone is insufficient.
3. **Every relevant cut.**  A small norm in one convenient matricization
   need not survive rerooting at `a(pi)`.
4. **Trace-class Schur norm, not sup norm.**  The latter controls the early
   Cauchy step but not the late nuclear mask.
5. **No limit exchange.**  The weight acts on the completed chronological
   coefficient matrix.
6. **No lower frame or full proof.**  Nothing derives a subexponential
   `Lambda_S` weight retaining the raw defect.

Subject to independent audit, the conclusion is (0.3)--(0.5): every
nondecaying complete-injective response must escape even the full-depth
Schur-multiplier class at an explicit exponential rate.  This sharpens
Route A but leaves the origin-to-flat-response theorem open.
