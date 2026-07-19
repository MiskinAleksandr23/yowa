# R-514: weighted-norm audit of the late `(P,pi)` transfer and the common-suffix bypass

## 0. Scope and verdict

Fix the physical quadratic pair endpoint

```text
r=s+1>=5,                 O=[r] times {0,1},
W_d=[r]^d,                N_d=r^d.                  (0.1)
```

R-505 formulates the late-collision residue as a finite transfer with a
current perfect matching `P` and a suffix equality partition `pi`.  Its
local trace-norm majorant is supercritical because all-two `A` letters can
realign `P`.  The requested weighted/intersection norm exists, but for the
complete first-separation aggregate it has a simpler form: sum the entire
address chamber before resolving it into `C/A/H` paths.  Then `P`
disappears from the mask.

Fix a first-separation length `ell` and the equality kernel `pi` of the
innermost `ell-1` digits.  With one physical target role `a=a(pi)`, the
normalized complete-address mask is

```text
J_outer^(tensor(d-ell)) tensor S_pi
             tensor E_pi^(tensor(ell-1)),           (0.2)
```

followed by a depth-independent exact-kernel Schur multiplier.  Here

```text
||J_outer||_1=1,
||E_pi||_1<=r^(-1/2),
||S_pi||_1<=r.                                      (0.3)
```

The exact-kernel multiplier has trace-class norm at most `|pi|!`.  Pairing
(0.2) once with the completed ordered lift of the physical pair cochannel
therefore gives

```text
|D_(d,ell,pi)|
 <=2^(r/2) r |pi|! ||h||_2^(2r)
       r^(-(ell-1)/2).                              (0.4)
```

For the dominant unique-collision partition, the separating norm is
exactly `sqrt(1-1/r)` and

```text
|D_(d,ell,c)|
 <=2^(r/2)(2r-1)!sqrt(1-1/r)||h||_2^(2r)
       r^(-(ell-1)/2).                              (0.5)
```

Thus the common-suffix Lyapunov radius is at most

```text
rho_late=r^(-1/2)<1.                                (0.6)
```

This is stronger than a joint spectral-radius estimate on filtered
`(P,pi)` paths.  Matching realignments occur inside the unrestricted
outer factor or inside the finite separating factor, both already summed
in (0.2).  No Schur factor `mu_r`, all-two entropy factor, or density split
is needed.

Combining (0.4) with the early-separation Hilbert--Schmidt estimate of
R-506 closes every first-separation partition exponentially.  Put

```text
b_r=r+L_r,
delta_r=log(r^(2r-2)/b_r)>0,
theta_r=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)].           (0.7)
```

Then the complete disjoint-address endpoint obeys

```text
|D_d|<=C_(r,h)sqrt(d+1)exp(-kappa_r d).             (0.8)
```

At the first two relevant orders,

```text
r=5: theta_5=0.2913375574..., exp(-kappa_5)=0.7910098528...,
r=6: theta_6=0.4094403784..., exp(-kappa_6)=0.6929417503.... (0.9)
```

The finite pair endpoint is therefore closed for every `r>=5`, in
particular for every even amplified arity `r>=6` from R-510.

The central audit verdict is exact.  A recursion containing
`F_(P(theta))-F_P` is appropriate only after one artificially filters the
complete chamber by matching-state paths.  The physical quantity under
audit has no such future mask: it is selected solely by complete word
addresses, and its selector is (0.2).  Consequently the filtered JSR is a
strictly harder quotient problem which need not be solved.

---

## 1. One completed physical coefficient matrix

Let

```text
E_d=binom(W_d,2).                                    (1.1)
```

For every target role `a`, R-499/R-505 give the scalar physical pair
cochannel

```text
B_(d,a):ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
||B_(d,a)||<=1.                                     (1.2)
```

All depth-`d` chronological row limits are already encoded in (1.2).  Its
matrix entries are the normalized physical coefficients indexed by the
complete role edges.

Expose endpoint orientations with the isometry

```text
V_d delta_{ {u,v} }
 =2^(-1/2)(delta_(u,v)+delta_(v,u))                 (1.3)
```

from `ell_2(E_d)` into `ell_2(W_d^2)`, and put

```text
Btilde_(d,a)=V_d^(tensor(r-1))B_(d,a)V_d^*.          (1.4)
```

Extend it by zero on diagonal and antisymmetric pair vectors.  Then

```text
||Btilde_(d,a)||<=1.                                (1.5)
```

For every ordered occurrence map whose physical role pairs are nonloops,
the corresponding entry of `Btilde_(d,a)` is `2^(-r/2)` times the
unordered coefficient.  Hence, for any oriented history family `F` with
normalized target-versus-remote mask `W_F`,

```text
|N_d^(-r)sum_(phi in F)||h||_2^(2r)c_d(e(phi))|
 <=2^(r/2)||h||_2^(2r)||W_F||_(S_1).               (1.6)
```

This is the only coefficient estimate used below.  In particular, there
is no family of history-dependent contractions and no summation of
separate Hilbert--Schmidt budgets.

---

## 2. First separation is an address property, not a matching path

Write every occurrence word as

```text
phi(z)=(omega(z),alpha(z),psi(z)),                  (2.1)
```

where `omega` has length `d-ell`, `alpha` is one digit, and `psi` has
length `ell-1`.  Fix a non-discrete partition `pi` of `O`.  The exact
first-separation chamber `F_(d,ell,pi)` is defined by

```text
ker psi=pi,
alpha is injective on every pi-block,
omega arbitrary.                                   (2.2)
```

Different `pi`-blocks already have different lower words, so `alpha`
only has to separate occurrences inside each block.  Conditions (2.2)
make the innermost `ell`-suffix injective, while the `ell-1` suffix is not.
Conversely every first-separating injective history has one unique pair
`(ell,pi)` satisfying (2.2).

Crucially, (2.2) contains no perfect matching.  An all-two digit may
realign the auxiliary matching used in the R-505 filtered analysis, but it
does not change whether the complete words satisfy (2.2).  Nor does the
physical coefficient acquire an extra state label: it remains one entry
of `Btilde_(d,a)` indexed by the complete role edges.

Before imposing equality **exactly**, the three pieces of (2.2) give the
literal Kronecker mask

```text
J_r^(tensor(d-ell)) tensor S_(r,pi)
             tensor E_(r,pi)^(tensor(ell-1)).       (2.3)
```

Here, with the common normalization `r^(-r)` per digit,

```text
J_r       =r^(-r)1_(all digit maps),
E_(r,pi)  =r^(-r)1_(pi<=ker theta),
S_(r,pi)  =r^(-r)1_(theta injective on each pi-block). (2.4)
```

Formula (2.3) is an identity of complete-address masks.  It does not
commute, compare, or multiply weak operator limits.

---

## 3. Exact one-digit Schatten norms

For a physical role `a`, let

```text
c_a(pi)=#{B in pi:B meets role a and its complement},
v=|pi|,                    q=2r-v.                  (3.1)
```

### Lemma 3.1 (a subcritical physical cut)

For every non-discrete `pi` and `r>=5`, some physical role `a=a(pi)`
satisfies

```text
c_a(pi)<=floor(2q/r)<=q-1.                          (3.2)
```

#### Proof

If `t` is the number of nonsingleton blocks, then `t<=q` and

```text
sum_(a<r)c_a(pi)
 <=sum_(B:|B|>=2)|B|=q+t<=2q.                      (3.3)
```

Average over `a`.  Since `2q/r<q` for `q>=1` and `r>=5`, integrality gives
(3.2).  QED.

Fix the target orientation `a(pi)` from Lemma 3.1 for the whole suffix.
Tensoring over the blocks of `pi` gives

```text
||E_(r,pi)||_(S_1)
 =r^((v+c_a(pi))/2-r)
 =r^(-(q-c_a(pi))/2)
 <=r^(-1/2).                                        (3.4)
```

A block wholly on one side contributes an all-one vector of norm
`sqrt(r)`; a crossing block contributes the `r by r` equality matrix,
whose trace norm is `r`.  This proves the equality in (3.4), not only its
upper bound.

The unrestricted tensor is rank one and has exact norm

```text
||J_r||_(S_1)
 =r^(-r)sqrt(r^2)sqrt(r^(2r-2))=1.                 (3.5)
```

For the separating tensor, Frobenius norm is at most one and the target
row space has dimension `r^2`.  Therefore

```text
||S_(r,pi)||_(S_1)<=r.                              (3.6)
```

If `pi` consists of one double block `c={x,y}` and all other blocks are
singletons, choose a target role disjoint from `c`.  The equality and
separating constraints are then column-only rank-one masks, and

```text
||E_(r,c)||_(S_1)=r^(-1/2),
||S_(r,c)||_(S_1)=sqrt(1-1/r).                      (3.7)
```

Equations (3.4)--(3.7) are invariant statements about the mask in one
fixed physical target cut.  No `P->P'` realignment is performed.

---

## 4. The exact-kernel multiplier

The base mask in (2.3) imposes only

```text
pi<=ker psi.                                        (4.1)
```

Identify each `pi`-block and regard `psi` as a map on the `v=|pi|`
quotient blocks.  The requirement `ker psi=pi` is injectivity of this
quotient map.  Partition-lattice Möbius inversion gives

```text
1_(ker psi=pi)
 =sum_(rho in Part([v]))mu(hat 0,rho)
       1_(rho<=ker psibar).                         (4.2)
```

### Lemma 4.1

In the fixed target cut `a(pi)`, every equality selector on the right of
(4.2) is a contractive Schur idempotent on both operator and trace class.
Consequently the exact-kernel multiplier has norm at most

```text
sum_rho|mu(hat 0,rho)|=v!.                          (4.3)
```

#### Proof

Equalities wholly within the target or remote variables are row or column
projections.  For every quotient block crossing the cut, condition on its
common complete suffix word `z`.  The remaining support is a disjoint
union

```text
union_z R_z times C_z,                              (4.4)
```

with the row sets pairwise disjoint and the column sets pairwise disjoint.
Its Schur multiplier is the block-diagonal conditional expectation

```text
X |->sum_z P_(R_z) X P_(C_z),                       (4.5)
```

which is contractive.  Disjoint quotient blocks tensor/direct-sum these
maps and retain norm one.

Finally,

```text
|mu(hat 0,rho)|=product_(B in rho)(|B|-1)!,         (4.6)
```

and summing (4.6) counts permutations by cycle partition, giving `v!`.
QED.

This step is why deleting unwanted collision histories is legal here.
Trace norm is not claimed to be monotone under an arbitrary zero-one
restriction; the particular exact-kernel selector has the explicit
depth-independent factor (4.3).

---

## 5. Late nuclear decay

Nuclear multiplicativity, (2.3), and (3.4)--(3.6) give before the exact
kernel filter

```text
||W_(d,ell,pi)||_(S_1)
 <=r [r^(-1/2)]^(ell-1).                            (5.1)
```

Apply Lemma 4.1 and pair against the single completed coefficient matrix
using (1.6).  This proves

```text
|D_(d,ell,pi)|
 <=2^(r/2) r |pi|! ||h||_2^(2r)
       r^(-(ell-1)/2),                              (5.2)
```

which is (0.4).  In the unique-collision chamber, insert (3.7) and
`|pi|=2r-1` to obtain (0.5).

All `d-ell` outer digits are present in (5.1).  Their cost is exactly one
per coordinate by (3.5), regardless of how often their `A` letters
rematch the auxiliary state `P`.  This is the promised weighted-norm
bypass of the matching JSR.

Loops created in the larger pre-filtered mask cause no typing problem:
`Btilde_(d,a)` was extended by zero on loop pair vectors.  After the exact
kernel and separating conditions are imposed, all complete occurrence
words are distinct, so every physical role pair is a genuine nonloop.

---

## 6. Combining early and late separation

There are finitely many partitions of `O`.  For each `ell`, sum (5.2) over
them at a fixed cost depending only on `r`.

R-506 (5.7)--(5.9), summed over

```text
ell<=theta d,                                       (6.1)
```

gives for the worst state `v=2r-1`

```text
C_(r,h)sqrt(d+1)
 exp{-d[delta_r-(delta_r+log r)theta]/2}.           (6.2)
```

For the complementary range, (5.2) and a geometric sum give

```text
C'_(r,h)r^(-theta d/2).                             (6.3)
```

Choose

```text
theta=theta_r=delta_r/(delta_r+2log r).             (6.4)
```

The exponents in (6.2) and (6.3) are then equal to

```text
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.        (6.5)
```

This proves (0.8).  At `r=5`, `b_5=104005`; at `r=6`, `b_6=5040966`.
Direct substitution gives the values in (0.9).

Every injective oriented occurrence history has a unique first-separation
pair `(ell,pi)`, so this exhausts the disjoint-address endpoint.  R-478
already removes the sectors with fewer than `2r` distinct complete source
addresses.

---

## 7. Adversarial audit of the `(P,pi)` interpretation

### 7.1 Why the filtered recursion looked necessary

If one first partitions histories by the auxiliary matching state, a
partition-preserving coordinate acts schematically as

```text
C_pi F_P+H_pi F_P+A_pi F_(P(theta)).                (7.1)
```

Algebraically this can be rewritten as

```text
R_pi F_P+A_pi[F_(P(theta))-F_P].                    (7.2)
```

Equation (7.2) is correct for that **filtered** transfer.  Bounding its
two all-two corrections leads naturally to a weighted `(P,pi)` norm.

It is not the mask of `D_(d,ell,pi)`.  The physical first-separation
aggregate does not retain the filter `F_P`; it includes every outer digit
assignment and selects histories only by (2.2).  Summing before filtering
turns its mask into (2.3), with no correction term.  Thus using (7.2) for
the complete chamber would solve an unnecessarily refined problem and
would obscure the exact Kronecker product.

### 7.2 Why one completed cochannel remains legal

Changing a digit word changes an entry of `Btilde_(d,a)`; it does not
select a new contraction.  All outer `C/A/H` histories in (2.3) are paired
simultaneously with the one completed depth-`d` matrix.  Nuclear duality is
therefore applied after all chronological limits have been taken, without
interchanging any of them.

### 7.3 The separating digit

The separator does not tensorize into a contraction repeated with depth;
it occurs once.  Its exact norm is `sqrt(1-1/r)` for a unique collision and
at most `r` for an arbitrary partition.  Either is a depth-independent
factor and cannot affect the spectral radius.

### 7.4 Is `sum_a c_a<=2q` enough?

Yes for the first-separation mask, and for a reason narrower than a full
partition-chain JSR.  The partition `pi` is fixed, and **every** one of the
`ell-1` lower digits is constant on its blocks.  Lemma 3.1 chooses one
target `a(pi)` and uses it for the entire suffix.  There is no need to
choose compatible targets for a sequence of changing partitions.

The averaging inequality would not, by itself, license rerooting between
separate long blocks of a genuinely filtered partition-state transfer.
That stronger common-chain issue is simply absent from (2.3).

### 7.5 Relation to the R-505 stresses

The Hall isometry and the Schur extremizers of R-505 are supported on
arbitrary masks in the `v=2r-1` shell.  They need not contain the Cartesian
common-suffix factor `E_pi^(tensor(ell-1))`.  They therefore do not
contradict (5.2).  Likewise the norm-one mixed-anchor residue concerns a
filtered rerooting transfer; it disappears when the full address chamber
is paired in one fixed physical role.

---

## 8. Registered conclusion

The late collision transfer has a global subcritical Lyapunov norm, but
the decisive norm is the nuclear norm of the complete first-separation
address mask rather than an intersection of the filtered matching
matricizations.  Its repeated common-suffix block has exact radius at most

```text
r^(-1/2)<1.                                         (8.1)
```

The unrestricted outer block has radius one and the separating/exact-
kernel factors occur only once.  Combining the late nuclear estimate with
R-506's early Hilbert--Schmidt estimate proves exponential decay of the
entire disjoint-address endpoint for every `r>=5`.

Independent verdict on the stronger common-suffix argument of R-516: all
three delicate steps are type-correct--the ordered physical lift, the
Kronecker outer/common/separating factorization, and the quotient
partition Möbius multiplier.  No erroneous equality or hidden matching
state was found.

Status: completed and ready for registry.
