# R-710 — moving response coercivity and the two-axis calibration firewall

## 0. Verdict

Fix `r>=5`, one signed pairwise-separated bad row, one actual oldest-role
cut in its physical pair compression, and the scalar payload `h tensor h`.
Write `N_d=r^d`.  Suppose that on an infinite set `J`

```text
|D_d|>=epsilon>0,                                   (0.1)
```

where `D_d` is the normalized complete-injective pair response at that cut.
This note proves the following exact replacement for the false fixed-address
compactness route of R-704.

> **Moving response coercivity.**  For every `d in J` there are a unit
> physical target quadratic `q_d`, still made from the fixed payload
> `h tensor h` at the actual oldest-role cut, and a unit remote vector `g_d`
> such that
>
> ```text
> |<B_d q_d,g_d>| >= epsilon N_d^r/||A_(N_d)||_1
>                  =epsilon/(kappa_r+o(1)),          (0.2)
> ```
>
> where `q_d,g_d` may move with `d`, `g_d` need not be a role tensor, and
>
> ```text
> p=2r-2,
> kappa_r=2^(r/2)+sqrt(2^(r+1)p)
>          +(1/2)sqrt(2^(r+1)p(p-1)).                (0.3)
> ```

The proof is a response-weighted singular-value decomposition of the exact
injective mask, not compactness and not an unrelated operator-norm maximum.
The nuclear norm in (0.2) is computed exactly from the three eigenspaces of
the Johnson scheme `J(N,2)`.  Thus R-700/R-707 may legitimately be invoked
uniformly over the resulting moving physical addresses; no fixed address is
needed at this stage.

This does **not** reach the terminal hypotheses of R-708/R-709.  The remote
vector in (0.2) can be entangled across the `r-1` roles, the scalar is only
uniformly positive rather than close to one, and neither fair-cube nor
Boolean-modulus calibration follows.

A stronger exact stress test shows that these gaps are genuine for the
currently retained local axioms.  One fixed positive proper-product
cochannel can have, on every sufficiently deep moving track,

* a complete-injective response with a positive limit;
* literal product reduction on every selected row face and every selected
  column face, in both the forward and adjoint channel directions;
* pair histories transverse to the alternating `P` and `Q` axes;

while its canonical flat response has

```text
scalar             ->(2/pi)^r<1,
Boolean defect     ->2-4/pi>0,
product defect     ->2-2(2/pi)^r>0.                 (0.4)
```

The stress is not a counterexample to multiple mixing.  It leaks to joint
and tail faces, its projective maps drop independent payload tracks rather
than literal address coordinates, and its Bernoulli source has product
off-diagonal clusters.  Hence the genuine one-`T` bridge remains open.

The first missing assertion is now sharply localized:

> nondecay of the **origin-generated complete-injective mask** must force a
> response which is simultaneously role-factorized and nearly Boolean (or
> must force an equivalent calibrated trajectory) through all literal
> address faces.  Positivity, one-matrix contraction, two transverse face
> axes, track projectivity, and a merely nonzero moving singular response do
> not force that conclusion.

All statements below retain absolute values and therefore apply to real or
complex signed coefficients.  No positivity of the response coefficients
is assumed.

---

## 1. The physical mask at the actual cut

Let

```text
W_d=[r]^d,                 |W_d|=N_d,
E_d=binom(W_d,2),          |E_d|=M_d=binom(N_d,2).   (1.1)
```

At the oldest-role cut supplied by the physical expansion, use the fixed
scalar cell-pair payload `h tensor h`.  The associated pair compression is
a contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)).            (1.2)
```

Its coefficient table is

```text
c_d(e_0,e_1,...,e_(r-1))
   =<B_d delta_(e_0),delta_(e_1) tensor ... tensor
                         delta_(e_(r-1))>.           (1.3)
```

The complete physical endpoint retains precisely the tuples of pairwise
vertex-disjoint unordered edges.  Every such tuple has `2^r` oriented
occurrence lifts.  Define the deterministic injective mask, in the same
matricization as `B_d`, by

```text
A_N(e_1,...,e_(r-1);e_0)
 =2^r  if e_0,...,e_(r-1) are pairwise disjoint,
 =0    otherwise.                                   (1.4)
```

Then the physical aggregate is exactly

```text
D_d=N_d^(-r)<B_d,A_(N_d)>_HS.                       (1.5)
```

No relabeling changes the target role in (1.2): it is the role selected by
the oldest-role cut.  Only the unit linear combination of its physical
edges will move.

If the physical expansion has a finite cut/state set `S` and
`D_d=sum_(s in S)D_(d,s)`, (0.1) gives

```text
max_(s in S)|D_(d,s)|>=epsilon/|S|.                 (1.6)
```

A finite pigeonhole fixes one actual state on a further infinite subset.
When each licensed state table is itself a contraction of the form (1.2),
all conclusions below then hold with `epsilon/|S|`; with a uniform state
norm bound, that bound is inserted as one further fixed constant.  This
legitimate finite step must not be confused with fixing one address or
payload direction.

---

## 2. Exact Johnson spectrum of the injective mask

Put `p=2r-2` and assume `N>=2r`.  The columns of `A_N` are indexed by target
edges.  For target edges `e,f`, the Gram entry depends only on
`|e union f|`.  With falling factorial `(x)_k=x(x-1)...(x-k+1)`, put

```text
a=4^r (N-2)_p/2^(r-1),
b=4^r (N-3)_p/2^(r-1),
c=4^r (N-4)_p/2^(r-1).                              (2.1)
```

Then

```text
(A_N^* A_N)(e,f)=a  if e=f,
                   =b  if |e intersect f|=1,
                   =c  if e intersect f=empty.      (2.2)
```

Here `A_N^*A_N` is written on the target edge space.  If `K_N` is the
adjacency matrix joining two edges with one common vertex and `J` is the
all-ones matrix, then

```text
A_N^*A_N=(a-c)I+(b-c)K_N+cJ.                        (2.3)
```

The three Johnson eigenspaces have multiplicities

```text
1,                 N-1,                 N(N-3)/2,   (2.4)
```

and `K_N` has eigenvalues `2(N-2), N-4, -2` on them.
Consequently the three squared singular values of `A_N` are

```text
lambda_0=2^r (N-2)_p (N-p)(N-p-1),

lambda_1=2^(r+1)p(N-3)(N-p-1)(N-4)_(p-2),

lambda_2=2^(r+1)p(p-1)(N-4)_(p-2),                 (2.5)
```

with the multiplicities in (2.4).  The two nonconstant formulas are just
the first and second finite differences of `(x)_p`.  As checks,

```text
lambda_0+(N-1)lambda_1+[N(N-3)/2]lambda_2
 =tr(A_N^*A_N)=2^r (N)_(2r).                        (2.6)
```

Thus the exact nuclear norm is

```text
||A_N||_1=sqrt(lambda_0)+(N-1)sqrt(lambda_1)
                    +[N(N-3)/2]sqrt(lambda_2),       (2.7)
```

and termwise division by `N^r` gives

```text
lim_(N->infinity)||A_N||_1/N^r=kappa_r              (2.8)
```

with `kappa_r` as in (0.3).  For example,
`kappa_5=58.2175...`.

---

## 3. Response-weighted moving exposure

Choose a singular decomposition in the physical orientation

```text
A_N=sum_j sigma_j |g_j><q_j|,                       (3.1)
```

where `q_j in ell_2(E_d)` and
`g_j in ell_2(E_d)^(tensor(r-1))` are unit vectors.  Equations (1.5) and
(3.1) give the signed identity

```text
N_d^r D_d=sum_j sigma_j <B_d q_j,g_j>.              (3.2)
```

Taking absolute values only after summation,

```text
N_d^r|D_d|
 <=||A_(N_d)||_1 max_j|<B_d q_j,g_j>|.              (3.3)
```

This proves (0.2).  It is important that the chosen singular pair is
selected with weights `sigma_j` from the very mask which defines `D_d`.
An arbitrary operator-norm maximizing pair would not prove (3.3).

The estimate is optimal if the only information about `B_d` is that it is
a contraction: the polar partial isometry of `A_N` is a contraction and
attains

```text
sup_(||B||<=1)|<B,A_N>|=||A_N||_1.                  (3.4)
```

Extra cochannel and origin identities may improve the conclusion, but that
improvement cannot come from the one-matrix norm bound alone.

### 3.1 What has and has not been exposed

The vector

```text
q_d=sum_(e in E_d)alpha_(d,e)
            (h tensor h at the physical pair e)     (3.5)
```

is an honest moving physical quadratic at the actual cut.  R-700/R-707 are
uniform in the address choice and therefore apply if their other hypotheses
are met.

But (3.3) gives none of the following:

```text
g_d=g_(d,1) tensor ... tensor g_(d,r-1),
|<B_d q_d,g_d>|->1,
q_d or g_(d,i) is a fair-cube quadratic,
|| |q_d|-1 ||_2->0,
||q_d product_i g_(d,i)-1||_2->0.                  (3.6)
```

R-709 needs role-local fair-cube quadratics with the last two defects
tending to zero.  A fixed positive scalar against an entangled remote
vector is strictly earlier than that terminal input.  R-664 also rules out
promoting (3.3) by a naive common-norm iteration through changing
rematchings.

---

## 4. A two-axis, one-cochannel majority stress

This section strengthens the R-699/R-704 compiler exactly in the direction
needed to test (3.6).  It satisfies two literal transverse face families,
but Section 6 records the origin firewall.

Fix

```text
k=floor((r-1)/2),            so that 2k<r,           (4.1)
```

and, for every `d>=2`, write

```text
W_d=[r] times [r] times [r]^(d-2).                  (4.2)
```

Choose disjoint row-label sets `R_U,R_V` and disjoint column-label sets
`C_U,C_V`, all of size `k`.  Inside the rectangles

```text
R_U times C_U times [r]^(d-2),
R_V times C_V times [r]^(d-2),                      (4.3)
```

choose subsets `U_d,V_d` of the same odd size

```text
L_d=largest odd integer <=k^2 r^(d-2).              (4.4)
```

Thus

```text
L_d/N_d->c_r=k^2/r^2.                               (4.5)
```

For finitely many initial depths one can have `L_d<r`; the complete
injective response begins at the first depth with `L_d>=r`.  Every limit
and every nondecay assertion below is restricted to these sufficiently
large depths.

Let the cells carry independent fair signs `X_w`.  For `L=L_d`, define

```text
M_U=sign(sum_(u in U_d)X_u),
M_V=sign(sum_(v in V_d)X_v),
A_d=M_U M_V.                                        (4.6)
```

Both majorities are centered signs.  On `r` roles use the law

```text
d lambda_d/d(mu_d^r)=1+product_(i=0)^(r-1)A_d(x_i). (4.7)
```

This density is zero or two, integrates to one, and every proper role
marginal is product.  On its support,

```text
A_d(x_0)=product_(i=1)^(r-1)A_d(x_i).               (4.8)
```

As in R-704, put all `d`-tracks and all time coordinates into one product
alphabet and take the Bernoulli shift.  The product of the `lambda_d` laws
over tracks and times is one fixed stationary mixing joining `Lambda`, and
dropping a track reduces both the forward and adjoint cochannels exactly.

### 4.1 Exact selected-face identities

Let `F_(row,a)` be the sigma-field of cells whose first coordinate is `a`.
Because the row projections of `U_d,V_d` are disjoint, a row face meets at
most one majority block.  The other centered majority is independent, so

```text
E_mu[A_d | F_(row,a)]=0             for every a.    (4.9)
```

The same argument with the second coordinate gives

```text
E_mu[A_d | F_(column,b)]=0          for every b.   (4.10)
```

The target-to-remote cochannel on one track has the explicit form

```text
C_d f=E_mu f+<f,A_d> product_(i=1)^(r-1)A_d(x_i).  (4.11)
```

If `f` is measurable on any one row or column face, (4.9)--(4.10) make
`C_d f` the product-channel constant.  Conversely, if `g` is measurable on
the product of the corresponding face fields in the remote roles, then

```text
<g,product_(i=1)^(r-1)A_d(x_i)>=0,                  (4.12)
```

so `C_d^*g` is also the product-channel constant.  These are literal face
identities for every selected row and column slice, in both channel
directions; they are stronger than payload-track projectivity alone.

Every edge joining `U_d` to `V_d` changes both distinguished address
coordinates.  On the occurrence set `O={0,...,2r-1}`, the alternating
matchings

```text
P={{0,1},{2,3},...,{2r-2,2r-1}},
Q={{1,2},{3,4},...,{2r-1,0}}                        (4.13)
```

Every edge in these two displayed matchings joins one even and one odd
occurrence.  Consider an actual complete cross history: choose pairwise distinct cells
`w_x`, with `w_x in U_d` for even `x` and `w_x in V_d` for odd `x`.  Its
literal row and column words are

```text
theta(x)=first coordinate of w_x,
eta(x)=second coordinate of w_x.                    (4.14)
```

Every edge of `P union Q` joins an even occurrence to an odd occurrence.
The disjoint row projections `R_U,R_V` therefore split every such edge for
`theta`, and the disjoint column projections `C_U,C_V` split every such
edge for `eta`.  Moreover `theta` uses at most the `2k<r` labels in
`R_U union R_V`, and `eta` at most the `2k<r` labels in `C_U union C_V`.
Each word omits at least one of the `r` address labels, so neither can have
the balanced multiplicity vector `(2,...,2)`.  Hence these **actual**
row/column words lie simultaneously in the transverse nonbalanced `P` and
`Q` masks.  The strict inequality `2k<r` is essential: for even `r`, the
old choice `k=r/2` admitted histories using every label exactly twice.
This is an address statement; it does not assert the unproved full ordered
matching hierarchy.

---

## 5. Exact response and noncalibration

For odd `L`, put

```text
a_L=2^(-(L-1)) binom(L-1,(L-1)/2),
b_L=L a_L^2.                                        (5.1)
```

The majority identities are

```text
E[M_U X_u]=a_L,
E[A_d X_u X_v]=a_L^2       (u in U_d, v in V_d),
b_L->2/pi.                                           (5.2)
```

The normalized flat cross quadratic

```text
v_d=L^(-1)sum_(u in U_d,v in V_d)X_uX_v
    =[sum_U X_u/sqrt L][sum_V X_v/sqrt L]           (5.3)
```

has

```text
E v_d=0,       E v_d^2=1,       E[A_d v_d]=b_L.     (5.4)
```

Under `lambda_d`, therefore,

```text
E_(lambda_d) product_(i=0)^(r-1)v_d(x_i)=b_L^r.     (5.5)
```

This is a role-product response bounded away from both zero and one.  Its
complete-injective physical aggregate is also exact.  There are

```text
2^r (L)_r^2                                          (5.6)
```

oriented histories whose `r` cross edges have pairwise distinct endpoints,
and every one has coefficient `a_L^(2r)`.  Hence

```text
D_d=N_d^(-r) 2^r (L_d)_r^2 a_(L_d)^(2r)
   =(2L_d/N_d)^r b_(L_d)^r [(L_d)_r/L_d^r]^2
   ->[4k^2/(pi r^2)]^r>0.                           (5.7)
```

Nevertheless the exact calibration defects do not shrink.  Since
`E|sum_(j=1)^L X_j|=L a_L`,

```text
E|v_d|=b_L,
E(|v_d|-1)^2=2-2b_L ->2-4/pi>0.                     (5.8)
```

Odd symmetry gives `E[A_d v_d^2]=0`, so under the hard joining

```text
E_(lambda_d)(product_i v_d(x_i))^2=1,
E_(lambda_d)(product_i v_d(x_i)-1)^2
 =2-2b_L^r ->2-2(2/pi)^r>0.                         (5.9)
```

Thus nondecay, even together with an explicit role-product response and the
two selected literal face axes, does not by itself yield the near-unit or
Boolean conclusions required by R-709.

---

## 6. Exact firewall: why this is not a one-`T` counterexample

### 6.1 Joint and tail faces still see the interaction

For any `u in U_d`, `v in V_d`,

```text
E[A_d | X_u,X_v]=a_L^2 X_uX_v !=0.                  (6.1)
```

A tail face or a joint row/column algebra containing such a cross pair
therefore retains the interaction.  Equations (4.9)--(4.12) cover each
selected row face and each selected column face separately; they do not
give the full commuting hierarchy of every literal address face and every
ordered rematching.

There is also a simple density obstruction to extending this particular
disjoint-projection mechanism to all `d` coordinates.  If sets `U,V` have
disjoint coordinate projections in every coordinate and

```text
a_q=|proj_q U|,          b_q=|proj_q V|,             (6.2)
```

then `a_q+b_q<=r` and

```text
|U|<=product_q a_q,       |V|<=product_q b_q,
min(|U|,|V|)/r^d
 <=[sqrt(floor(r^2/4))/r]^d ->0.                    (6.3)
```

So the rectangle separation which makes (4.9)--(4.10) automatic cannot keep
positive density through arbitrarily many address axes.  Formula (6.3) is
only a no-go for this separation mechanism, not for a more subtle positive
recursive completion.

### 6.2 Track projectivity is not address projectivity

The fixed source factors drop one independent payload track.  They do not
satisfy, merely by relabeling the track index as depth,

```text
(pi_(q,a))_* eta_(d+1)=eta_d                        (6.4)
```

for all literal coordinate-face maps.  Equation (6.1) is the explicit
coefficient which would have to be recursively completed.

### 6.3 The joining is not generated by separated powers

For the Bernoulli marginal source, every fixed family of cylinder readers
has disjoint time windows along every signed row satisfying

```text
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                 (6.5)
```

Consequently its off-diagonal graph joinings tend to the product law.  But
the compiler joining has

```text
E_Lambda product_(i=0)^(r-1)A_d(x_i)=1,             (6.6)
```

whereas the product law gives zero.  Thus `Lambda` is a joining of one
mixing source, not an off-diagonal cluster generated from that source.

These three failures are the exact firewall.  The construction invalidates
only attempts to infer calibration from the weaker local data; it does not
invalidate an origin-sensitive theorem.

---

## 7. Remaining bridge and signed quantifier ledger

The unconditional implication now available is

```text
there exist epsilon>0 and infinite J such that
for every d in J, |D_d|>=epsilon

=>

for every d in J there exist unit q_d,g_d such that
|<B_d q_d,g_d>|>=epsilon/(kappa_r+o_d(1)).           (7.1)
```

After a finite cut decomposition, one may first pass to one infinite
`J' subset J` and replace `epsilon` by `epsilon/|S|`.  The vectors and their
phases may depend on `d`; no unsigned or positivity reduction is used.

What R-708/R-709 still require is an origin-sensitive strengthening of the
form

```text
there exist role-local fair-cube quadratics q_(d,i) such that
|E product_i q_(d,i)|->1
and max_i E(|q_(d,i)|-1)^2->0,                       (7.2)
```

or another statement already known to imply their terminal hypotheses.
Neither (7.1) nor a per-depth norm trajectory provides (7.2) without a new
factorization/calibration input.  R-502 supplies contraction after one
aligned exposed layer, while R-664 prevents its unlicensed iteration
through changing rematchings.  The remaining theorem must therefore use
the origin and all literal faces of the particular complete-injective mask,
not a generic compactness or common-norm argument.

---

## 8. Reproducibility

The companion checker

```text
verify_r710_moving_response_coercivity.py
```

verifies in exact integer or rational arithmetic:

* the Johnson Gram counts, all three eigenvalues, multiplicities, and trace;
* a direct small incidence matrix against the Gram formula;
* the nuclear-norm asymptotic and response-weighted inequality ledger;
* majority Fourier coefficients, flat moments, injective counts, and both
  calibration defects;
* positivity, proper marginals, and the hard relation of the finite law;
* every selected row/column conditional expectation in a finite rectangle;
* tail-face leakage, actual row/column-word `P/Q` transversality, the `r=6`
  regression excluding the old even-arity choice, and the all-coordinate
  rectangle density bound.

The SHA-256 manifest is `moving_response_coercivity_r710.sha256`.
