# Independent hostile audit of R-745

## 0. Verdict

**ACCEPT WITH ONE MATERIAL SPECTRAL-TYPING CORRECTION.**  The frozen R-745
primary correctly proves the completed linear inheritance, the bounded
full-role-top extraction, its positive response pairings, and the
arbitrarily small approximate spectral/word-average defect.  It also gives
valid abstract stresses showing that none of those facts alone yields an
exact uniform nonlinear Rajchman tail.

The correction concerns only the last abstract intertwiner formulation in
R-745 (5.15)--(5.16).  The frozen sentence

```text
"any fixed cyclic Lebesgue representation with ||y_0||_2^2=10"
```

is too broad if "Lebesgue representation" means only Lebesgue spectral
type.  Equality of norms does not determine a cyclic vector's spectral
measure.  The map

```text
I_n(V^k y_0)=W_n^kY
```

is isometric precisely when the distinguished cyclic vectors have the same
spectral measure.  The binding corrected hypothesis is

```text
sigma_(y_0)^(V)=10 m_Haar.                            (C)
```

For example, a cyclic vector with density
`(10+2 cos(theta))dm` has squared norm `10` and Lebesgue spectral type, but
its lag-one coefficient is `1`; it cannot be sent isometrically to the
R-745 vector `Y`, whose every nonzero coefficient is zero.  Under (C), the
standard cyclic spectral theorem makes (5.15)--(5.16) exact.  Thus the
`Z/3` construction and its intended implication stress survive unchanged;
only the norm-only wording is rejected.

No multiple-mixing theorem and no counterexample is obtained.  The missing
step remains a completed-origin address compiler from a positive common-word
pairing to a normalized pair-flat/complete-injective object, or the separate
P0+P1 route.

---

## 1. Frozen primary and verification

The independently reviewed primary is frozen at

```text
785dfd3259ada54e5ffe5bb78ff916c264b97f74645388d5a083a294fcabbb4d
  completed_nonlinear_spectral_inheritance_r745.md

cee7663d7c62bafa3668aa36427cacbf9ec02a5c56ea647a292e57f752c1d428
  verify_r745_completed_nonlinear_spectral_inheritance.py

9e171774ea6ebe6fec7d5faf2c12b914bddf86fa64ba55c972b494e714e39d56
  completed_nonlinear_spectral_inheritance_r745.sha256
```

The primary manifest and checker pass.  The audit checker pins those three
files, reruns the primary checker, reconstructs the exact `Z/3` ledger,
checks the quantitative extraction constants, exhibits the norm-only cyclic
counterstress, and enforces the approximate-versus-exact and
common-word-versus-pair/CI firewalls.

---

## 2. Completed linear and role-top ledgers

Let

```text
Y_d=B_[d]y=I_dy,       tau=||y||_2>0,
a_d=<H_d,Y_d>/tau^2.
```

The R-741 audit correction and the completed intertwiner give

```text
W_dI_d=I_dV,
<W_d^hY_d,Y_d>=<V^hy,y>,
sigma_(Y_d)=sigma_y.                                  (2.1)
```

For the fixed R-445 clipping level,

```text
|a_d-1|<=delta<=1/2,
a_-:=1-delta<=a_d<=A:=1+delta.                        (2.2)
```

The base cochannel is full Hoeffding-top in the remote roles.  Deleting any
one role kills it by the proper-product marginal, and the completed common
cell maps preserve that cancellation term by term.  Hence

```text
Pi_topY_d=Y_d.                                        (2.3)
```

It follows that `L_d=a_dY_d` is full-role-top and has the common uniform
Rajchman autocorrelation bound

```text
sup_d|<W_d^hL_d,L_d>|
 <=A^2|<V^hy,y>| ->0.                                 (2.4)
```

This is an `L2` statement.  The only registered pointwise estimate is

```text
||Y_d||_infinity<=r^(d/2)||y||_infinity,              (2.5)
```

and orthogonal projection onto `span{Y_d}` carries no cell-local or address
rematching provenance.

For `T_d=Pi_topH_d`, the centered clipping has norm at most `2L` and
`||Pi_top||_(infinity->infinity)<=2^s`.  Therefore

```text
||T_d||_infinity<=2^(s+1)L,
<T_d,Y_d>=a_dtau^2,
||T_d||_2>=a_-tau.                                    (2.6)
```

These constants and the distinction between role topness and cell/address
topness are correct.

---

## 3. The bounded extraction and the exact response pairings

Put

```text
q_K(t)=max(-K,min(t,K)),
Q_(d,K)=Pi_topq_K(a_dY_d),
C_0=sqrt(3)||y||_4^2,
delta_K=A^2C_0/K.                                    (3.1)
```

The pointwise clipping inequality

```text
|x-q_K(x)|<=|x|^2/K
```

and `||Y_d||_4<=3^(1/4)||y||_4` give

```text
||a_dY_d-q_K(a_dY_d)||_2<=a_d^2C_0/K<=delta_K.       (3.2)
```

Since `Pi_top(a_dY_d)=a_dY_d` and `Pi_top` is an `L2` contraction,

```text
||Q_(d,K)-a_dY_d||_2<=delta_K.                        (3.3)
```

The overlap estimate is

```text
<Q_(d,K),Y_d>
 >=a_dtau(tau-a_dC_0/K).                              (3.4)
```

Thus `K>=2AC_0/tau` gives the stated positive overlap, norm lower bound,
and `L-infinity` bound.

Let `Z_d` be the centered full remote response, let
`H_d=E(Z_d|Y_d)`, and retain `T_d=Pi_topH_d`.  Topness and conditional
expectation give the exact identities

```text
<Z_d,T_d>=||H_d||_2^2,
<Z_d,Q_(d,K)>=<H_d,q_K(a_dY_d)>,
<T_d,Q_(d,K)>=<T_d,q_K(a_dY_d)>.                     (3.5)
```

Moreover `||H_d||_2,||T_d||_2<=||Z_d||_2<=sigma` and
`<H_d,a_dY_d>=<T_d,a_dY_d>=a_d^2tau^2`.  Subtracting the clipping error in
(3.2) yields, for both pairings,

```text
>=a_d^2(tau^2-sigma C_0/K).                           (3.6)
```

Consequently the frozen threshold

```text
K>=max{2AC_0/tau, 2sigma C_0/tau^2}
```

does imply

```text
<Z_d,Q_(d,K)>,<T_d,Q_(d,K)>
 >=a_-^2tau^2/2>=tau^2/8.                             (3.7)
```

This is a genuine pairing with the actual completed response, not merely
with the abstract linear direction.

---

## 4. Approximate spectral control is not exact Rajchman inheritance

Writing `Q_(d,K)=a_dY_d+e_(d,K)` with `||e_(d,K)||_2<=delta_K`, unitarity
gives, uniformly in `d` and `h`,

```text
|<W_d^hQ_(d,K),Q_(d,K)>-a_d^2<V^hy,y>|
 <=delta_K(2Atau+delta_K).                            (4.1)
```

This proves the two-stage statement

```text
lim_(K->infinity) limsup_(H->infinity)
 sup_d sup_(|h|>H)|<W_d^hQ_(d,K),Q_(d,K)>|=0,         (4.2)
```

but it does not prove that the inner tail is zero for any fixed finite `K`.
The frozen primary preserves this distinction.

The R-736 word-gap estimate applies to the uniformly Rajchman family
`a_dY_d`; the normalized word average is a contraction.  Hence

```text
limsup_d||mathcal A_dQ_(d,K)||_2<=delta_K.            (4.3)
```

Again, the right side can be chosen before depth and made smaller than a
fixed contradiction margin, but is not asserted to vanish at fixed `K`.

Finally, bounded finite top tensors are dense in the base top sector and the
completed common-word map is isometric.  Thus for fixed finite-tensor
`y^(eta)`,

```text
||Q_(d,K)-a_dB_[d]y^(eta)||_2<=delta_K+Aeta.          (4.4)
```

Equation (4.4) controls payload rank only.  `B_[d]y^(eta)` is still a
common-word diagonal: one address is repeated across all remote roles.  It
is not a pure two-cell pair payload, the protected `pi_pair` flat, a
complete-injective occurrence rectangle, or the R-730/R-733 canonical-flat
normalization.  No address compiler follows from (3.7), (4.1), or (4.4).

---

## 5. Residual gate

For

```text
R_d=T_d-a_dY_d,
```

the frozen four-term correlation expansion is exact.  A uniform matrix
tail for the residual autocorrelation and both cross-correlations is a clean
sufficient input for exact uniform Rajchman decay of `T_d`.  Positive overlap
at lag zero does not control those terms.

The approximate extraction shows that this exact residual theorem is
stronger than necessary for a later contradiction with a fixed positive
margin.  It does not remove the physical typing gate: even exact residual
decay would not split a protected pair or produce a CI rectangle.

---

## 6. The two fixed-representation implication stresses

### 6.1 Perfect-secret generator and moving majority

The balanced-ternary parity generator has

```text
||Y||_2=1,
||Y||_infinity<=sqrt(2),
sigma(Y)=sigma(S_n:n in Z).
```

The first differing digit dominates the entire remaining tail, so the
coding is injective and has a Borel inverse on its compact image.  Every
centered function of the parity path is full role-top.  The coefficient
sequence lies in `ell^1 intersect ell^2`, so the autocorrelation of `Y`
tends to zero.

For the two disjoint odd majority blocks, disagreement at shift `h` forces
the shared Rademacher sum into `[-h,h]`.  With
`ell=2h^4+1`, the disagreement probability is `O(1/h)`.  The two enlarged
block pairs remain disjoint, so the product correlation tends to one.
First-chaos orthogonality kills both cross terms with `Y`.  Hence

```text
H_d=Y+bF_d,
<H_d,Y>=1,
<U^(h_d)H_d,H_d>->b^2.
```

This correctly refutes exact nonlinear spectral inheritance when the Borel
response maps move.

### 6.2 Exact `Z/3` fixed-clipping ledger

For the frozen matrices `M`, `C=clip_1(M)`, and centered `Q=C-1/9`, direct
averaging gives

```text
EM=0,               E M^2=10,
rowmean(M)=(-4,1/3,11/3),
colmean(M)=(0,0,0),

E Q^2=62/81,        <Q,M>=8/3,
rowmean(Q)=(-10/9,2/9,8/9),
colmean(Q)=(-1/9,-1/9,2/9).                          (6.1)
```

For `Y_n=M(A_0,A_(-n))`, only lags `0,+n,-n` can share a coordinate.  The
row/column product at `+/-n` is zero for `M`, so

```text
sigma_(Y_n)=10m_Haar.                                (6.2)
```

For `Q_n=Q(A_0,A_(-n))`, the same row/column product is `8/81`.  Therefore
`H_n=(15/4)Q_n` satisfies

```text
<H_n,Y_n>=10=||Y_n||_2^2,
||H_n||_2^2=775/72,
<U^(+/-n)H_n,H_n>=25/18.                             (6.3)
```

All these variables are centered functions of the full `Z/3` parity path,
which is independent of every proper role coalition.  Their full-role-top
typing is therefore exact.

For the conjugated version, a rolewise coordinate permutation `J_n` sends
the fixed `Y` and `Q` to `Y_n` and `Q_n`.  Consequently

```text
W_n=J_n^(-1)UJ_n
```

is mixing and has exactly the correlations in (6.2)--(6.3) for the fixed
scalar and fixed clipping.  The abstract cyclic intertwiner is valid only
under correction (C).  The `W_n`, `J_n`, and corrected `I_n` do not arise as
the canonical completed maps of one marked graph hierarchy.

---

## 7. Finite proper-product regression and scope

The four-point target ledger is exact.  In particular,

```text
||a||_infinity=3/5,
||b_0||_infinity=6,
E(fa)=1,       E(fb_0)=0,
E(qa)=7/10,    E(qb_0)=1.
```

Since `||Y||_infinity<=sqrt(2)` and `||F_d||_infinity=1`, one fixed

```text
epsilon<=((3/5)sqrt(2)+6b)^(-1)
```

makes every density nonnegative.  Deleting the target uses
`Ea=Eb_0=0`; deleting any remote role kills the two full-top parity
functions.  Thus every proper role marginal is product, and

```text
C_df=epsilon Y,
C_dq=epsilon[(7/10)Y+bF_d].                          (7.1)
```

Because `F_d` is measurable with respect to `Y`, (7.1) is the claimed fixed
clipping regression.  Its moving spike is exact.  The densities vary with
`d`; they are not levels of one invariant completed hierarchy.

The final audited frontier is therefore

```text
completed linear direction -> common Rajchman tail;              PROVED
bounded full-top Q with positive actual-response pairing;        PROVED
Q has arbitrarily small approximate spectral/average defect;     PROVED

positive overlap -> exact nonlinear tail;                        FALSE abstractly
fixed clipping + exact Haar linear inputs -> nonlinear tail;     FALSE abstractly
norm equality alone -> cyclic isometric intertwiner;             FALSE
exact Haar spectral equality -> corrected cyclic intertwiner;    PROVED

completed origin -> exact residual tail (NR);                     OPEN
positive common-word pairing -> pair-flat/CI compiler;            OPEN
origin -> R-730 OA, or origin -> P0 then P1;                       OPEN
```

**Final audit status:** accepted only with correction (C).  The frozen
primary remains untouched.

