# R-520: the marked triple--pair endpoint and the first higher-cell entropy wall

## 0. Scope and theorem

Fix a marked proper-product physical row of arity

```text
r>=6,
```

and its literal ordered complete-grid hierarchy `(eta_d)`.  Put

```text
W_d=[r]^d,             N_d=r^d,                     (0.1)
```

and let `h` be a fixed bounded centered real observable.  R-511/R-516,
independently audited in R-517, closes all polarized physical moments
through degree `2r`.  R-523 shows that the only new closed load at degree
`2r+1` is

```text
(3,2,...,2).                                          (0.2)
```

This note closes (0.2).  If

```text
S_d=A_[d]h,
Q_d=S_d^2-||h||_2^2,
P_d=S_d^3-3||h||_2^2S_d-E(S_d^3),                  (0.3)
```

then, for every marked triple role `t`,

```text
M_(t,d)=Delta_(eta_(d+1))
          (P_d at t,(Q_d)_(i!=t)) ->0.              (0.4)
```

The assertion is multilinear: every polarized form with one cubic Wick
role and `r-1` quadratic Wick roles tends to zero.  Consequently the
R-523 cumulant recursion proves all joint physical Gaussian moments
through total degree `2r+1`.

The proof has four independent pieces.

1.  The one- and two-cell parts of the cubic Wick polynomial, and the
    one-cell parts of the quadratic Wick polynomials, are `o(1)` by their
    exact cell-Hoeffding norms.  The only critical term has three distinct
    cells at the marked role and two distinct cells at every other role.
2.  Reroot at one of the **pair** roles.  The domain of the resulting
    triple--pair cochannel has dimension `binom(N_d,2)`.  The remote
    triple-cell synthesis is an isometry when `r>6`; at `r=6` its Gram
    operator has norm at most two.  Thus the cochannel Hilbert--Schmidt
    budget loses at most one fixed factor `sqrt(2)`.
3.  Every repeated-source sector is killed by the R-478 canonical
    injection argument with the newly available uniform moment range
    through degree `2r`.
4.  In the disjoint sector, the R-516 common-suffix mask still costs at
    most `r^(-1/2)` per common digit.  The generalized R-506 automaton has
    strict entropy below the pair-target Hilbert--Schmidt threshold

    ```text
    r^(2r-1).                                        (0.5)
    ```

At the first even marked arity, `r=6`, the exact recurrent transition
count is

```text
146623680 < 6^11=362797056.                         (0.6)
```

The next closed-load layer, degree `2r+2`, already contains a new typing
obstruction.  At `r=6` its two all-small recurrent profiles are

```text
(4,2,2,2,2,2),             (3,3,2,2,2,2),          (0.7)
```

and their exact active nonconstant successor row counts are respectively

```text
2278518720,                 2551262400,             (0.8)
```

both larger than the optimal pair-target threshold

```text
6^12=2176782336.                                    (0.9)
```

This defeats the crude maximum-row-sum estimate, but not the exact profile
entropy: the weighted profile matrix in Section 8 has spectral radius below
(0.9).  The genuine next obstruction is the four-cell synthesis at the
`(4,2,...,2)` role, whose Gram operator has no certified depth-uniform
bound.  Thus multiplicity four is the first fully typed cochannel boundary;
the address automaton itself first loses its exact entropy gap at
multiplicity five.  Neither boundary is a counterexample to the
corresponding moment statement.

---

## 1. Exact cell-Hoeffding reduction

Write `sigma=||h||_2`; the case `sigma=0` is trivial.  For distinct cells
put

```text
X_u=J_uh,

Q_d^[2]=(2/N_d)sum_(e={u,v})X_uX_v,

P_d^[3]=(6/N_d^(3/2))sum_(F in binom(W_d,3))
                         product_(u in F)X_u.        (1.1)
```

The exact address expansion and within-cell centering give

```text
Q_d=Q_d^[2]+R_d^[1],
P_d=P_d^[3]+R_d^[2]+R_d^[1],                        (1.2)
```

where

```text
||R_d^[1](quadratic)||_2=O(N_d^(-1/2)),
||R_d^[2](cubic)||_2=O(N_d^(-1/2)),
||R_d^[1](cubic)||_2=O(N_d^(-1)).                   (1.3)
```

All constants depend only on the fixed bounded payloads and `r`.

To verify (1.3), the quadratic one-cell term is

```text
N_d^(-1)sum_u J_u(h^2-sigma^2).                     (1.4)
```

Distinct cell spaces are orthogonal, so its squared norm is `O(N_d^-1)`.
For the cubic polynomial, write `mu_3=int h^3dmu`.  Subcritical cell
productness gives the exact formulas

```text
R_d^[2]=3N_d^(-3/2)sum_(u!=v)
          J_u(h^2-sigma^2)J_vh,

R_d^[1]=N_d^(-3/2)sum_u
          J_u(h^3-3sigma^2h-mu_3).                 (1.4a)
```

Indeed `E(S_d^3)=N_d^(-1/2)mu_3`; the apparent order-one linear
projection cancels between the repeated-cell terms and
`3sigma^2S_d`.  More generally, after polarizing, the two-cell part is a
fixed linear combination of sums

```text
N_d^(-3/2)sum_(u!=v)J_u f J_v g,
int f=int g=0,                                      (1.5)
```

and its one-cell part is a fixed linear combination of sums

```text
N_d^(-3/2)sum_uJ_uk,              int k=0.          (1.6)
```

The unions occurring in inner products in (1.5) have at most four cells,
hence product law because `r>=6`.  The usual diagonal matching leaves
`O(N_d^2)` terms in the squared norm of (1.5), proving `O(N_d^-1)`.
Likewise (1.6) has squared norm `O(N_d^-2)`.  This proves (1.3).

Every proper family of outer roles has product marginal.  Hence, rerooting
at a role carrying a remainder in (1.2) and applying Cauchy--Schwarz gives

```text
|Delta(R_d, Z_(d,1),...,Z_(d,r-1))|
 <=||R_d||_2 product_i||Z_(d,i)||_2.                (1.7)
```

The quadratic and cubic norms on the right are uniformly bounded by the
already proved moment range through degree `2r`.  Therefore every term in
(0.4) containing a remainder in (1.2) is `o(1)`.  It remains to prove

```text
Delta_(eta_(d+1))(P_d^[3] at t,
                         (Q_d^[2])_(i!=t))->0.       (1.8)
```

The polarized argument is identical, with a fixed centered function at
each occurrence.

---

## 2. The pair-target triple--pair cochannel

Let the occurrence set be

```text
O=({0} times {0,1,2})
  union union_(i=1)^(r-1)({i} times {0,1}),
|O|=n=2r+1.                                         (2.1)
```

Relabel the marked triple role `t` as role zero.  Choose once a cochannel
target role

```text
b in {1,...,r-1};                                   (2.2)
```

thus the target is a pair role.  Put

```text
E_d=binom(W_d,2),             T_d=binom(W_d,3).     (2.3)
```

For a unit centered payload `h/sigma`, define the pair and triple synthesis
maps

```text
K_(2,d)delta_{ {u,v} }=sigma^(-2)X_uX_v,

K_(3,d)delta_F=sigma^(-3)product_(u in F)X_u.       (2.4)
```

### Lemma 2.1 (pair isometry and triple Gram bound)

One has

```text
K_(2,d)^*K_(2,d)=I,
||K_(3,d)||<=g_r,

g_r=1       if r>6,
g_6=sqrt(2).                                         (2.5)
```

#### Proof

Two distinct pair addresses have a symmetric-difference cell carrying one
centered factor, and their union has at most four cells.  Subcritical cell
productness therefore makes the pair monomials orthonormal.

The same argument makes two distinct triple monomials orthogonal whenever
their triples meet.  If they are disjoint, their union has six cells.  For
`r>6` this is still subcritical and the inner product is zero.  At `r=6`,
the six-cell source dichotomy of R-478 says it is zero unless the union is
one coordinate-axis line.  A three-subset lies on at most one such line,
and on a six-point line it has exactly one disjoint three-subset, its
complement.  The Gram matrix is therefore a direct sum of singleton blocks
`[1]` and blocks

```text
[ 1    rho ]
[ rhobar 1 ],              |rho|<=1.                (2.6)
```

Every block has norm at most two.  Hence the synthesis norm is at most
`sqrt(2)`.  The same proof works for polarized triple-cell Hilbert tensors:
the off-diagonal entry in (2.6) is then a contraction between two
three-cell tensor spaces.  QED.

Let

```text
C_(b,d):L2_0(eta_d)->L2_0(eta_d)^(tensor(r-1))       (2.7)
```

be the physical cochannel rerooted at the pair role `b`.  The remote
marginal is the product of its `r-1` role marginals.  Define

```text
B_(b,d)
 =(K_(3,d)^* tensor K_(2,d)^*(tensor(r-2)))
     C_(b,d)K_(2,d).                                (2.8)
```

Thus

```text
B_(b,d):ell_2(E_d)
 ->ell_2(T_d) tensor ell_2(E_d)^(tensor(r-2)),

||B_(b,d)||<=g_r,
||B_(b,d)||_(S_2)^2<=g_r^2|E_d|.                   (2.9)
```

The last estimate is the domain-dimension Hilbert--Schmidt budget; it is
the reason for targeting a pair role.  Targeting the triple role would
replace `|E_d|=Theta(N_d^2)` by `|T_d|=Theta(N_d^3)` and lower the entropy
threshold by one power of `r`.

For a tuple `(F,(e_i)_(i>0))`, write

```text
c_(b,d)(e_b;F,(e_i)_(i!=0,b))                       (2.10)
```

for the corresponding matrix entry of (2.8).  It is the normalized
physical coefficient in (1.8).

### 2.2 Ordered occurrence lift

Let

```text
V_2delta_{ {u,v} }
 =2^(-1/2)(delta_(u,v)+delta_(v,u)),

V_3delta_{ {u,v,w} }
 =6^(-1/2)sum_(tau in S_3)delta_(u_(tau1),u_(tau2),u_(tau3)). (2.11)
```

Conjugate (2.8) by `V_2` on every pair role and by `V_3` on the triple
role, and extend the lifted operator by zero on ordered tuples with a
repeated within-role address and on the orthogonal permutation-symmetry
complements.  For every occurrence map `phi:O->W_d` which is injective within
each physical role, the lifted matrix entry is

```text
(6*2^(r-1))^(-1/2)c_(b,d)(phi).                     (2.12)
```

The actual physical coefficients in (1.1) satisfy

```text
(6/N_d^(3/2))(2/N_d)^(r-1)
 sum_(unordered F,e_i)sigma^n c_(b,d)

=sigma^nN_d^(-n/2)
 sum_(oriented phi)c_(b,d)(phi).                    (2.13)
```

For a family `CalF` of oriented occurrence maps, define the normalized
target-versus-remote mask

```text
W_CalF=N_d^(-n/2)sum_(phi in CalF)
 |remote(phi)><target(phi)|.                        (2.14)
```

Trace duality and (2.9)--(2.12) give

```text
|N_d^(-n/2)sum_(phi in CalF)sigma^n c_(b,d)(phi)|
 <=sqrt(6*2^(r-1)) g_r sigma^n ||W_CalF||_(S_1).   (2.15)
```

All orientation and the exceptional `r=6` Gram costs are fixed in depth.

For completeness, distinct polarized payloads do not require a symmetry
assumption hidden in (2.11).  For one fixed ordered pair of centered
payloads, synthesize over ordered nonloop addresses `(u,v)`.  After grouping
the two orientations over each unordered edge, every block has dimension
two and synthesis norm at most `sqrt(2)`; different edge blocks are
orthogonal.  For a fixed ordered triple of payloads, group the six
orientations over each unordered triple.  Each such block has synthesis
norm at most `sqrt(6)`.  At `r=6`, only complementary triples on one axis
line couple, so a paired block has norm at most `sqrt(12)`; for `r>6` the
blocks are orthogonal.  Tensoring over the fixed `r` physical roles changes
(2.9) and (2.15) only by a constant depending on `r` and the fixed payload
norms.  The target ordered-pair domain still has dimension `N_d(N_d-1)`.
Thus the Hilbert--Schmidt exponent, every digit-mask exponent, and the
automaton support are unchanged.  This proves the fully polarized form,
not merely the diagonal scalar specialization.

---

## 3. Every repeated-source sector vanishes

We generalize the R-478 source-incidence argument to one triple hyperedge
and `r-1` pair edges.

Fix an incidence pattern with `v` source vertices.  The triple role uses
three distinct vertices and every pair role uses two distinct vertices;
the total number of role incidences is

```text
n=2r+1.                                             (3.1)
```

At the next physical row, group the finite integrand by source vertex.
For a vertex `z`, let `I_z` be the set of physical roles incident with it.
No role occurs twice at one vertex.  Its line payload is

```text
F_(z,m)=product_(i in I_z)U^(p_i(m))f_(z,i),        (3.2)
```

where the `f_(z,i)` are fixed bounded centered payloads.  Proper-product
row marginals imply

```text
lim_m int F_(z,m)dmu=0       if |I_z|<r.            (3.3)
```

The mean may be nonzero only at a full-degree vertex `|I_z|=r`.

### Lemma 3.1 (canonical injection bound through `2r`)

For every `k<=2r` and every bounded centered `f_1,...,f_k`,

```text
N_d^(-k/2)sum_(psi:[k] hookrightarrow W_d)
 int_(eta_d)product_jJ_(psi(j))f_j                 (3.4)
```

is bounded uniformly in `d`, with a bound depending only on the fixed
supremum norms.

#### Proof

R-516/R-517 and the preceding moment ledger give convergence, hence
pointwise boundedness, of every mixed complete-grid moment through degree
`2r`.  Multilinear uniform boundedness makes these estimates uniform over
the unit ball of bounded centered payloads.  Partition-lattice Moebius
inversion of address equalities is exactly R-478 (4.4).  For a partition
with `p` blocks and `s` singleton blocks, every nonzero centered/constant
term has at least `s` centered factors, and

```text
k>=2p-s.                                            (3.5)
```

Thus its residual power is at most

```text
p-(k+s)/2<=0.                                       (3.6)
```

Summing the finitely many partition terms proves (3.4).  The uniform form
allows the functions (3.2) to vary with the current outer row parameter.
QED.

### Theorem 3.2 (subcritical incidence decay)

The contribution of every fixed incidence pattern with

```text
v<n=2r+1                                             (3.7)
```

tends to zero after the physical normalization `N_d^(-n/2)`.

#### Proof

Let `t` be the number of full-degree vertices.  Center (3.2) at finite
row index.  Scalar means from non-full vertices vanish by (3.3).  If `q`
of the `t` full vertices are replaced by scalar means, inject the remaining
`v-q` vertices and then extend the injection to the scalar vertices.
Lemma 3.1 gives the unnormalized bound

```text
O(N_d^((v+q)/2)).                                   (3.8)
```

There are only the following cases.

* If `t=0`, (3.7) makes the normalized exponent at most `-1/2`.
* If `t=1`, the full vertex consumes `r` incidences, so

  ```text
  v-1<=n-r=r+1,       v<=r+2.                       (3.9)
  ```

  The worst normalized exponent is

  ```text
  (v+1-n)/2<=(2-r)/2<0.                             (3.10)
  ```

* If `t=2`, the two vertices consume `2r` incidences; hence `v<=3`, and
  the worst exponent is

  ```text
  (v+2-n)/2<=2-r<0.                                 (3.11)
  ```

Three full vertices are impossible.  The finite number of incidence
patterns completes the proof.  QED.

Thus only the fully disjoint sector `v=n` remains.  In that sector every
source vertex has incidence degree one, and (2.13) is exactly the critical
oriented occurrence sum.

---

## 4. The generalized small-fiber automaton

Assume an innermost suffix already distinguishes all `n=2r+1`
occurrences.  Let

```text
alpha:O->[r]             (inner digit),
theta:O->[r]             (next outer digit).        (4.1)
```

The proof of R-506 Proposition 1.1 depends only on a fiber containing
fewer than `r` distinct lower cells.  It therefore applies without change:
if an `alpha`-fiber of size below `r` is `theta`-monochromatic with color
`b`, then nonvanishing forces every other small `alpha`-fiber to be
monochromatic with the same color `b`.

### 4.1 Complete state classification

If `alpha` is surjective and every fiber has size below `r`, then either
it has a singleton or its profile is

```text
Q=(3,2,...,2).                                      (4.2)
```

Indeed subtracting two from every positive fiber leaves total excess one.
Every all-small profile with a singleton is terminal: its only outer
successors are constants.

If a surjective profile has a heavy fiber, there is only one heavy fiber,
and the possibilities are

```text
H_1=(r+2,1,...,1),
H_2=(r+1,2,1,...,1),
H_3=(r,3,1,...,1),
H_4=(r,2,2,1,...,1).                                (4.3)
```

All occurrences outside the heavy fiber have one common outer color;
only the heavy fiber is free.  Hence every heavy state has at most

```text
r^(r+3)                                             (4.4)
```

nonconstant successors.

For a proper-image `alpha`, its row coefficient factors over the used
slabs.  A fiber of size below `r` has zero centered moment.  Apart from a
constant digit, the only possible proper-image state is therefore

```text
P=(r+1,r).                                          (4.5)
```

The `r`-fiber must be one lower coordinate-axis line and must be outer
monochromatic.  The other `r+1` occurrences are unrestricted, so `P` has
at most `r^(r+2)` successors.

Finally, a nonconstant successor of `Q` must split every block of the
inner `Q`-partition.  Its own active nonterminal state can only be `Q`,
one of (4.3), or `P`.  State `H_1` is impossible: a subset containing no
whole inner block has size at most

```text
2+(r-1)=r+1<r+2.                                   (4.6)
```

### 4.2 Exact transition polynomial

For a partition with block sizes `p=(p_1,...,p_r)`, define

```text
CalP_p(x_1,...,x_r)
 =product_(i=1)^r
   [(x_1+...+x_r)^(p_i)-sum_(j=1)^r x_j^(p_i)].    (4.7)
```

For `q=(q_1,...,q_r)`, the coefficient `[x^q]CalP_p` is exactly the
number of digit maps with outer fiber sizes `q` which are nonconstant on
every inner block.  Equivalently, if `D_0(0)=1`, its coefficients obey the
integer recurrence

```text
D_i(q)=sum_(a_1+...+a_r=p_i, max_j a_j<p_i)
       p_i!/(a_1!...a_r!) D_(i-1)(q-a).             (4.8)
```

Let `CalA_(r,n)` consist of those `q` which either

```text
(i)  have all r entries positive and
     [min_j q_j>=2 or max_j q_j>=r],

(ii) have exactly two positive entries, both at least r.      (4.9)
```

These are exactly the active nonterminal outer profiles: all-small
no-singleton surjections, heavy surjections, and the possible proper
two-image states.  Therefore the exact active transition count out of `Q`
is

```text
T_r=sum_(q in CalA_(r,2r+1))[x^q]CalP_(3,2,...,2). (4.10)
```

For a closed-form upper audit, put

```text
d_(m,k)=sum_(j=0)^k(-1)^j binom(k,j)(2(m-j)-1)!!,

U_r=r! sum_(a=0)^2 binom(3,a)binom(r-1,3-a)
                    2^(3-a)d_(r-1,r-4+a),          (4.11)
```

where an out-of-range binomial term is zero.  Here `U_r` is the exact
number of `Q->Q` transitions.  To see (4.11), choose `a` points from the
inner triple for the outer triple, choose the remaining `3-a` points from
distinct inner pairs, and match the remaining `2r-2` points while avoiding
the untouched inner pair edges.  The factor `r!` labels the outer triple
and the `r-1` outer pairs.

The raw counts for the possible heavy and proper successors are

```text
H_(2,r)=r(r-1)(2r+1)!/[2(r+1)!],
H_(3,r)=r(r-1)(2r+1)!/[6r!],
H_(4,r)=r binom(r-1,2)(2r+1)!/[4r!],
P_r=3*2^r binom(r,2).                               (4.12)
```

The first three expressions correspond to `H_2,H_3,H_4`; `P_r` is exact
under the splitting constraint.  Consequently

```text
T_r<=U_r+H_(2,r)+H_(3,r)+H_(4,r)+P_r.              (4.13)
```

At `r=6`, the exact recurrence (4.8) gives

```text
small Q successors:             114307200,
heavy successors:                32313600,
proper two-image successors:         2880,
T_6:                             146623680.         (4.14)
```

The sum of all five raw upper bounds in (4.13) is `305815680`, still below
`6^11=362797056`.

For `r>=7`, replace `U_r` by the total number

```text
Q_r=r(2r+1)!/[6*2^(r-1)]                           (4.15)
```

of `Q`-profile maps.  At `r=7`,

```text
Q_7+H_(2,7)+H_(3,7)+H_(4,7)+P_7
 =33145920864 <7^13=96889010407.                   (4.16)
```

Every summand divided by `r^(2r-1)` decreases for `r>=7`.  The consecutive
ratios are respectively

```text
[(2r+3)/(r+1)] [r/(r+1)]^(2r-2),

[2(2r+3)/((r-1)(r+2))] [r/(r+1)]^(2r-1),

[2(2r+3)/((r-1)(r+1))] [r/(r+1)]^(2r-1),

[2(2r+3)/((r-2)(r+1))] [r/(r+1)]^(2r-1),

[2/((r-1)(r+1))] [r/(r+1)]^(2r-1),                (4.17)
```

all strictly below one.  The additional normalized constant-letter term
`r/r^(2r-1)=r^(2-2r)` also decreases.  Thus the strict inequality, with
the `r` constants included, holds for every `r>=7`.

Define

```text
L_r=max(T_r,r^(r+3)),          b_r=r+L_r.           (4.18)
```

For `r>=7`, equations (4.16)--(4.17) give `r+T_r<r^(2r-1)`.
Independently,

```text
r+r^(r+3)<r^(2r-1)                                  (4.18a)
```

because `r>=7` implies `r+3<2r-1` (and the remaining gap is more than
the added `r`).  Hence either branch of the maximum in (4.18), after the
same added constant-letter term, is strictly below the threshold.  At
`r=6`, (4.14) gives `T_6>6^9`, so the exact checked branch is `L_6=T_6`.
Thus (4.14)--(4.18) prove

```text
b_r<r^(2r-1)                  for every r>=6.       (4.19)
```

### Proposition 4.2 (separated-suffix entropy)

For an injective fixed innermost suffix, the number of histories not
already forced to zero is

```text
O_r((d+1)b_r^(d-ell)).                              (4.20)
```

The suffix choices are absorbed in the fixed leading factor.

#### Proof

The recurrent states are `Q`, the four heavy types, and `P`; constants
give the `r` in (4.18).  A light all-small state can occur only as the last
nonconstant letter, so its position costs `d+1`.  Equations
(4.4), (4.10), and the bound after (4.5) give at most `L_r` nonconstant
successors from any recurrent state.  Every other proper-image letter is
zero at its own licensed row limit.  This proves (4.20).  QED.

---

## 5. Early first-separation decay

Let `pi` be the equality partition of the innermost `ell-1` suffix and put

```text
v=|pi|<n.                                           (5.1)
```

Write

```text
D_(d,ell,pi)=sigma^nN_d^(-n/2)
 sum_(phi in CalF_(d,ell,pi))c_(b,d)(phi)           (5.1a)
```

for the actual physically normalized signed sum over exactly those
oriented injective complete occurrence histories whose
`(ell-1)`-suffix kernel is `pi` and whose next digit first makes the suffix
injective.  These chambers are disjoint in `(ell,pi)`.

The suffix has at most `r^(v(ell-1))` assignments, the separating digit
has at most `r^n` assignments, and Proposition 4.2 controls every outer
continuation.  Cauchy--Schwarz with (2.9) therefore gives

```text
|D_(d,ell,pi)|
 <=C_(r,h)sqrt(d+1)
 exp{-1/2[delta_r d-(delta_r+log r)ell]},           (5.2)

delta_r=log(r^(2r-1)/b_r)>0.                        (5.3)
```

Here (5.2) uses the worst value `v=n-1`.  Indeed, before fixed constants,
the squared support/normalization exponent is

```text
(d-ell)log b_r+v ell log r-(n-2)d log r.            (5.4)
```

The term `(n-2)d` comes from the physical normalization `N_d^(-n/2)` and
the square root of the pair-target domain dimension `Theta(N_d^2)`.
Thus the exact Hilbert--Schmidt entropy threshold is `r^(n-2)=r^(2r-1)`.

---

## 6. Late common-suffix nuclear decay

The R-516 trace-mask proof extends to the nonuniform occurrence
multiplicities without changing its exponent.

Let `pi` be a nontrivial partition of `O`, with

```text
v=|pi|=n-q,                  q>=1.                  (6.1)
```

For a pair role `b in {1,...,r-1}`, let `c_b(pi)` be the number of
`pi`-blocks crossing the cut between its two target occurrences and all
remote occurrences.

### Lemma 6.1 (a subcritical pair target)

Some pair role satisfies

```text
c_b(pi)<=floor(2q/(r-1))<=q-1.                     (6.2)
```

#### Proof

If `t` is the number of nonsingleton blocks, then, summing only over the
`r-1` pair roles,

```text
sum_(b=1)^(r-1)c_b(pi)
 <=sum_(B:|B|>=2)|B|=q+t<=2q.                      (6.3)
```

Average over the pair roles.  Since `r>=6`, `2q/(r-1)<q`; integrality
gives (6.2).  The chosen target depends only on `pi`, not on a digit,
depth, or row parameter.  QED.

In that target-versus-remote flattening, the normalized one-digit equality
tensor which is constant on every `pi`-block has exact trace norm

```text
r^(-n/2) r^((v-c_b)/2)r^(c_b)
 =r^(-(q-c_b)/2)<=r^(-1/2).                        (6.4)
```

The unrestricted one-digit mask has trace norm one because its row and
column dimensions are `r^2` and `r^(n-2)`.  The digit which separates
every `pi`-block has Hilbert--Schmidt norm at most one and rank at most
`r^2`, hence trace norm at most `r`.  On the base equality support,
requiring the suffix kernel to equal exactly `pi` is injectivity on the
`v` quotient blocks.  Partition-lattice Moebius inversion implements this
as a Schur multiplier of norm at most

```text
sum_(rho in Part([v]))|mu(hat0,rho)|=v!.            (6.5)
```

Crossing quotient blocks are common-label rectangle selectors and have
Schur norm one exactly as in R-516/R-517.

### Theorem 6.2 (late marked triple--pair mask)

For the histories whose innermost `ell-1` suffix has exact kernel `pi`
and whose next digit first makes the occurrence suffix injective,

```text
||W_(d,ell,pi)||_(S_1)
 <=r v! r^(-(ell-1)/2),                             (6.6)

|D_(d,ell,pi)|
 <=sqrt(6*2^(r-1))g_r r v! sigma^(2r+1)
      r^(-(ell-1)/2).                               (6.7)
```

#### Proof

The word mask is the chronological Kronecker product of unrestricted
outer digits, one separating digit, and `ell-1` equality digits.  Apply
(6.4), the separator rank bound, and (6.5), obtaining (6.6).  Pair the
single completed depth-`d` cochannel against this whole mask and use
(2.15), obtaining (6.7).  No row limits are exchanged and no moving test
is inserted into twofold mixing.  QED.

Summing (6.7) over the fixed Bell number of partitions and over
`ell>theta d` gives

```text
O_(r,h)(r^(-theta d/2)).                            (6.8)
```

---

## 7. Closure of the disjoint endpoint and degree `2r+1`

Every injective occurrence history has a unique first-separation length
and a unique nontrivial suffix partition immediately before separation.
With `D_(d,ell,pi)` defined by (5.1a), put

```text
D_d^disj=sum_(ell,pi)D_(d,ell,pi).                 (7.0)
```

The critical form (1.8) is the sum of `D_d^disj` and the finitely many
repeated-source incidence sectors from Theorem 3.2; the factor
`sigma^(2r+1)` is already included in every `D_(d,ell,pi)`.
Split the sum at `ell=theta d`.  Equations (5.2) and (6.8) give exponential
decay when

```text
theta=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.        (7.1)
```

More precisely, the complete disjoint contribution obeys

```text
|D_d^disj|
 <=C_(r,h)sqrt(d+1)exp(-kappa_r d)->0.              (7.2)
```

At `r=6`, using the exact count in (4.14),

```text
b_6=146623686,
delta_6=0.9059742582...,
theta_6=0.2017987819...,
kappa_6=0.1807874391...,
exp(-kappa_6)=0.8346127458....                       (7.3)
```

Theorem 3.2 removes every non-disjoint source-incidence sector.  Therefore
(1.8) tends to zero, and Section 1 proves (0.4) for every marked
orientation and every polarized payload.

R-523 gives the exact scalar recursion

```text
kappa_(2r+1,d+1)
 =r^(1/2-r)kappa_(2r+1,d)
  +[(2r+1)!/(3!(2!)^(r-1)r^((2r+1)/2))]
       sum_(a<r)M_(a,d)+o(1).                       (7.4)
```

All singleton profiles in that recursion were already removed by the
one-cell and adjoint identities using moments only through degree `2r`.
Since `|r^(1/2-r)|<1` and (0.4) holds, iteration of (7.4) proves the
degree-`2r+1` cumulant tends to zero.  Polarization gives every joint
cumulant of that degree, and the moment--cumulant formula gives:

### Corollary 7.1

Every fixed finite family of bounded centered complete-grid averages in a
marked proper-product physical hierarchy of arity `r>=6` has its joint
Gaussian moments through total degree `2r+1`.

---

## 8. The next layers: exact entropy versus higher-cell typing

At degree `2r+2`, the all-small no-singleton profiles are

```text
A=(4,2,...,2),             B=(3,3,2,...,2).         (8.1)
```

The late partition mask and the repeated-source argument generalize
formally once moments through degree `2r+1` are available.  There are two
distinct questions: the exact address entropy and the Hilbert typing of a
four-cell role.  They have different answers.

### 8.1 The crude row count fails, but exact profile entropy survives

Use the exact coefficient recurrence (4.8), now with `r=6` and total
`n'=14`.  The two all-small rows are

```text
inner profile A=(4,2,2,2,2,2):
  active small surjections       1636848000
  active heavy surjections        641664000
  active proper two-image maps         6720
  total active successors        2278518720

inner profile B=(3,3,2,2,2,2):
  active small surjections       1814866560
  active heavy surjections        736387200
  active proper two-image maps         8640
  total active successors        2551262400.         (8.2)
```

These row sums exceed the optimal pair-target threshold

```text
6^(n'-2)=6^12=2176782336.                           (8.3)
```

However, most heavy transitions point into states with far smaller future
branching.  The certified profile entropy is bounded by the Perron radius
of a finite equitable domination matrix, not by its largest row sum.

Order the recurrent profiles as

```text
(9,1,1,1,1,1),
(8,2,1,1,1,1),
(7,3,1,1,1,1),
(7,2,2,1,1,1),
(6,4,1,1,1,1),
(6,3,2,1,1,1),
(6,2,2,2,1,1),
A,
B,
(8,6),
(7,7).                                              (8.4)
```

For an all-small row, matrix entries are the coefficient sums from (4.7).
For a heavy row, all occurrences outside the heavy block have one common
color.  For `(8,6)`, the six-block is monochromatic; `(7,7)` has no
size-six block and is left unrestricted by the present axis theorem.
Geometric axis-line requirements are deliberately discarded, so the
result is an entrywise domination matrix for every history not already
forced to zero.  Including the six constant letters on the diagonal gives

```text
M_14=
[90726 907200 907200 2721600 453600 3628800 2721600 0 0 2790 1080;
 40320 302406 201600 604800 50400 403200 302400 0 0 870 240;
 15120 75600 25206 75600 0 0 0 0 0 210 30;
 15120 75600 25200 75606 0 0 0 0 0 210 30;
 4320 10800 0 0 6 0 0 0 0 30 0;
 4320 10800 0 0 0 6 0 0 0 30 0;
 4320 10800 0 0 0 0 6 0 0 30 0;
 0 1382400 11750400 36403200 34905600 311500800 245721600
   354700806 1282147200 3840 2880;
 0 1555200 13478400 41472000 40936320 358594560 280350720
   394994880 1419871686 4320 4320;
 40320 302400 201600 604800 50400 403200 302400 0 0 876 240;
 1441440 32432400 86486400 259459200 151351200 1210809600
   908107200 681080400 2270268000 90090 51486].          (8.5)
```

Its entries are exact integer counts for this certified domination
language; actual physical support can only be smaller.  A rational
Perron--Frobenius certificate
is supplied by

```text
w=(1006,1001,1001,1001,1001,1000,1001,
   11252,12378,1001,20208)^T.                       (8.6)
```

Direct integer multiplication gives

```text
M_14 w <=1902000000 w
       <2176782336 w.                               (8.7)
```

Hence

```text
rho(M_14)<=1902000000<6^12.                        (8.8)
```

The numerical Perron root is `1776162308.42...`, but only the exact
integer certificate (8.7) is used.  Thus the address automaton does **not**
fail at excess layer two; a weighted profile norm repairs the crude row
bound.

### 8.2 Multiplicity four is nevertheless the first typed obstruction

Profile `B` contains only triple and pair roles.  Rerooting at a pair role
uses two remote copies of the bounded triple synthesis from Lemma 2.1, so
its fixed Hilbert loss remains harmless.  Profile `A` instead requires the
four-cell synthesis

```text
K_(4,d)delta_F=sigma^(-4)product_(u in F)X_u,
F in binom(W_d,4).                                  (8.9)
```

The proof of Lemma 2.1 no longer bounds its Gram operator.  At `r=6`, two
distinct four-subsets can have a union of seven or eight cells.  Neither
subcritical productness nor the exact six-cell axis dichotomy determines
their inner product.  A fixed four-subset has `Theta(N_d^4)` disjoint
four-subsets, so the Gram graph is not a bounded matching as it was for
triples.  The moment theorem through degree `13` bounds flat aggregate
vectors; it does not imply

```text
sup_d||K_(4,d)||<infinity.                           (8.10)
```

Without (8.10), rerooting profile `A` at a pair role does not give a
depth-uniform cochannel or Hilbert--Schmidt budget.  Rerooting at the
four-cell role avoids a remote `K_4`, but its domain dimension is
`Theta(N_d^4)` and lowers the support threshold from `6^12` to `6^10`,
far below the recurrent entropy.  Splitting the four-cell monomial into
two formal pairs would assert an unproved reducing tensor factor inside
one physical role.

Therefore multiplicity four is the first point at which the **fully typed
cochannel induction** stops.  The missing statement is the uniform
four-cell synthesis bound (8.10), or a genuinely different Schatten
factorization which avoids it.  It is not supplied by the newly proved
degree-`2r+1` scalar moments.

### 8.3 The exact address entropy first fails at multiplicity five

For completeness, the profile automaton itself first becomes
supercritical one layer later.  At `r=6,n''=15`, the all-small profiles are

```text
C=(5,2,2,2,2,2),
D=(4,3,2,2,2,2),
E=(3,3,3,2,2,2).                                   (8.11)
```

Their exact recurrent submatrix, including six constant letters, is

```text
M_15^small=
[ 910972806   8787744000   8337600000;
 1044610560   9911687046   9318205440;
 1172931840  11067114240  10358072646].            (8.12)
```

Every row sum is larger than

```text
6^(15-2)=6^13=13060694016;                          (8.13)
```

the smallest is `18036316806`.  Applying the lower Collatz--Wielandt bound
to the all-ones vector gives

```text
rho(M_15^small)>=18036316806>6^13.                 (8.14)
```

Thus no weighting of these recurrent small profiles repairs the
one-target Hilbert--Schmidt entropy at excess layer three.  This layer
contains multiplicity five, together with the `(4,3,2,...)` and
`(3,3,3,2,...)` companions.

No conclusion about the actual degree-`2r+2` or degree-`2r+3`
coefficients follows from these boundaries.  They identify precisely the
first missing Hilbert typing (`k=4`) and the first genuinely supercritical
address entropy (`k=5`) of this induction.

---

## 9. Quantifier and circularity audit

1.  The arity `r>=6` and every payload are fixed before `d->infinity`.
2.  The cochannel is rerooted at a pair role once for each fixed suffix
    partition.  This is legal because the scalar physical coefficient is
    the same in every orientation and every rerooted cochannel is a
    contraction.
3.  The exceptional triple Gram factor at `r=6` is a fixed `sqrt(2)`, not
    a growing line count.  A triple belongs to at most one six-point axis
    line, so no hidden factor `d` or `N_d` occurs.  The six-cell non-axis
    product dichotomy used here is R-478 Lemma 2.1, proved from the
    R-172/R-442 axis theorem; it does not import the degree-`2r+1` moment
    now being proved.
4.  The repeated-source theorem uses uniform moments only through degree
    `2r`, already proved by R-516/R-517.  It does not assume the desired
    degree `2r+1` moment.
5.  The small-fiber projection is used only after the lower occurrence
    suffix is injective.  Every involved fiber then consists of distinct
    complete cells.
6.  The late mask is paired once against an already completed chronological
    cochannel.  Tensorizing address digits does not permute row limits.
7.  Exact suffix kernels are imposed by a bounded Schur multiplier, not by
    a false monotonicity of trace norm under deleting entries.
8.  The early estimate sums actual nonzero-support histories.  The only
    moving suffix dependence is displayed in (5.4), and the worst
    partition has `v=n-1`.
9.  Signed integer times and negative configurations are already contained
    in the physical row hierarchy; only commutativity of integer powers
    and invertibility are used upstream.
10. Corollary 7.1 is one further fixed-moment theorem.  It is not a full
    all-moment induction, a positive rematching theorem, or a proof of the
    original multiple-mixing conjecture.

## 10. Registered conclusion

Completed.  The marked cubic-versus-pair coefficient of R-523 vanishes at
every even marked arity `r>=6`.  The proof combines a pair-target
triple--pair cochannel, a fixed exceptional Gram bound at `r=6`, the
degree-`2r` canonical injection theorem, an exact `(3,2,...,2)` support
automaton, and the generalized common-suffix nuclear mask.  Hence the
physical joint Gaussian moment theorem advances from degree `2r` through
degree `2r+1`.  The fully typed continuation first lacks a four-cell Gram
bound at multiplicity four; the exact weighted address entropy remains
subcritical there and first becomes supercritical at multiplicity five.
