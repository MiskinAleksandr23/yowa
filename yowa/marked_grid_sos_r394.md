# R-394 — the marked projective moment/SOS hierarchy and its first missing coefficient

## 0. Outcome

This note separates three levels which must not be conflated.

1.  An actual one-`T` sum grid supplies a projective family of finite
    probability laws, proper-slab products, rerooted conditional-iid
    stars, forward and adjoint face channels, cross-face Gram operators,
    and exact interlevel reductions.  For a finite alphabet all these
    statements have a literal finite moment formulation.  Full atom
    positivity is an LP; equivalently, on a finite abelian alphabet, the
    full character moment matrix is a group-circulant PSD matrix.  Marked
    graph origin adds crossed-product word Gram matrices which are not
    determined by the static array law.

2.  The strictly positive depth-three quotient-Fourier completion of
    R-384 does **not** satisfy the literal ordered forward face channel.
    Write the axes from newest to oldest as `(i,j,k)`; thus the cochannel is
    across the innermost `k`-slabs and the certified outer face is `i=0`.
    Put

    ```text
    L =Y_(axis j; i=0,k=0),
    M_1=Y_(axis i; j=0,k=1),
    M_2=Y_(axis i; j=0,k=2).                          (0.1)
    ```

    The R-151 forward identity for the literal newest face `i=0` forces

    ```text
    E(L M_1 M_2)=rho^3.                               (0.2)
    ```

    R-384 assigns this moment zero.  This is the first explicit missing
    marked coefficient and is minimal in the line-syndrome degree ledger:
    singleton and pair coefficients are already fixed by the star/slab
    package, while this one has degree three, before the 18-line loop.

    The identity alone gives no soft-response inequality.  If `F_3` is
    R-384's density and `chi_A=LM_1M_2`, then

    ```text
    F_3'=F_3+rho^3 chi_A                              (0.3)
    ```

    preserves every already certified star, proper slab, and face
    marginal, satisfies (0.2), and remains strictly positive whenever

    ```text
    P(|rho|)+|rho|^3<1,                               (0.4)
    ```

    where `P` is the exact polynomial in R-384 (0.10).  Thus the first
    marked equation fills a free quotient coefficient; it does not force
    `rho=0`.

3.  There is an exact rational all-depth feasible table for the entire
    **static projective** package, including all stars, all forward and
    adjoint reductions, and all R-179/R-273 equations with zero cross-face
    operators.  For every `r>=3`, let

    ```text
    W_r={u in F_2^r: sum_i u_i=0},
    V_d=W_r^(tensor d) subset F_2^([r]^d).             (0.5)
    ```

    Take `K` Haar-uniform on `V_d` and independent cell noises `Z_v` with
    `E Z_v=a`.  The cell is `X_v=(K_v,Z_v)`.  For the centered unit sign

    ```text
    f(K,Z)=(-1)^K Z                                   (0.6)
    ```

    every axis line has pure top coefficient `a^r`.  With `a=1/2` all
    probabilities and all moments are rational.  The complete character
    table is

    ```text
    E[(-1)^(sum_v alpha_v K_v) product_(v in B) Z_v]
       =1_(alpha in V_d^perp) a^|B|.                 (0.7)
    ```

    This supplies exact depth-three and depth-four PSD moment tables, and
    in fact a projective table at every depth.  Its full cell channel has
    the exposed hard factor `sum_i K_i=0`.  It therefore stresses every
    proposed SOS inequality valid for arbitrary positive completions, but
    it is not a strict-soft/no-hard-factor model.

The table (0.7) lacks one precise datum: transformations `S_d` for which
the next law is the ordinary off-diagonal cluster of `(eta_d,S_d)` along
the **same marked integer row**.  In symbols, it does not realize

```text
eta_(d+1)=lim_m (id,S_d^(p_1(m)),...,S_d^(p_(r-1)(m)))_*eta_d. (0.8)
```

For the natural Bernoulli temporal lift the limit in (0.8) is product, not
the tensor-code law.  Consequently no rational SOS contradiction is found:
the static full-depth hierarchy is exactly feasible, while the remaining
marked crossed-product extension is an origin condition rather than an
unfilled static moment.

---

## 1. What an actual ordered one-`T` grid forces

Let `r>=3` be a least failed order, normalize `p_0(m)=0`, and assume

```text
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                  (1.1)
```

After the usual successive subsequence extraction, let `eta_d` be the law
on cells indexed by `[r]^d`.  A finite-stage cell `w=(w_1,...,w_d)` has
physical time

```text
tau_w(m_1,...,m_d)=sum_(q=1)^d p_(w_q)(m_q).          (1.2)
```

Write `S_d` for the diagonal action of `T` on the already constructed
depth-`d` array.  The finite graph map and the minimal recursion are

```text
Gamma_(d,m)(x)
 =(S_d^(p_0(m))x,...,S_d^(p_(r-1)(m))x),

eta_(d+1)=ordinary-weak-lim_m (Gamma_(d,m))_*eta_d.   (1.2a)
```

Every literal face restriction `pi_(q,a)` is equivariant:

```text
pi_(q,a) S_d=S_(d-1) pi_(q,a).                        (1.2b)
```

Equations (1.2a)--(1.2b), with the same marked row at every level, are the
origin statements from which the operator identities below are derived.

The limits in `m_1,...,m_d` are ordered.  Earlier scales and all functions
created from them are fixed before ordinary mixing is invoked at the next
scale.  Nothing below exchanges two WOT limits.

### 1.1 Faces, slabs, and projectivity

For an axis `q` and label `a`, write

```text
iota_(q,a):[r]^(d-1)->[r]^d                          (1.3)
```

for insertion of `a` in coordinate `q`.  The following laws are forced.

* Every face `iota_(q,a)` has law `eta_(d-1)` in the orientation supplied
  by the ordered construction.
* Every proper family of the innermost `r` slabs is the product of its
  `eta_(d-1)` marginals.  Whenever the ordered construction has already
  certified a different axis as an honest slab direction, the same
  statement holds in that direction.  One may not insert full axis
  exchangeability without separately deriving it.
* Repeated face restrictions commute as literal coordinate maps.  Hence
  all depth `d ->d-1 ->...->k` projective marginals agree.
* The label `0` is an ordinary zero-power face.  Negative `p_i(m)` cause
  no change: all arguments use absolute escape and adjoints of Koopman
  powers.

If two physical addresses in a fixed finite configuration become equal,
their cell functions must first be multiplied at that common site.  If all
remaining blocks are separated and one block involves a proper subset of
the `r` roles, lower-order mixing factors it.  This collision-and-factor
rule, not an assumed cube independence, is the exact signed/affine rule.

### 1.2 Conditional stars

Let `v in [r]^d`.  For every axis through `v`, delete the center and call
the remaining `r-1` cells an arm.  The R-235 rerooting argument gives

```text
Law((arms_q)_q | X_v=x)
   =tensor_q kappa_(v_q,x),                           (1.4)
```

where `kappa_(a,x)` is the conditional law of the other `r-1` coordinates
in the base joining given role `a` equal to `x`.  Equation (1.4) is a full
finite-dimensional marginal identity.  It is stronger than equality of
one selected star moment and weaker than conditional independence of
complete intersecting faces.

### 1.3 Forward and adjoint face channels

Fix a target role `i`.  Put `H_d=L2_0(eta_d)` and let

```text
C_(d,i):H_d->tensor_(j!=i) H_d                       (1.5)
```

be the pure-top cochannel of `eta_(d+1)` when it is viewed as a joining of
its innermost slabs.  If `J_(d,a):H_(d-1)->H_d` is a certified face
pullback, the actual common-row graph calculation gives both

```text
C_(d,i)J_(d,a)
 =J_(d,a)^(tensor(r-1)) C_(d-1,i),                   (1.6)

C_(d,i)^* J_(d,a)^(tensor(r-1))
 =J_(d,a) C_(d-1,i)^*.                               (1.7)
```

The second equation is not obtained by merely compressing the adjoint of
(1.6); it is the reducing/no-leakage orientation supplied by the reverse
marked calculation.

For finite alphabets, (1.6)--(1.7) are finite lists of moment equalities.
For example, with

```text
B_(d,i)(phi_0,...,phi_(r-1))
 =E_(eta_(d+1)) product_j phi_j(slab j),              (1.8)
```

(1.6) says

```text
B_(d,i)(J phi,psi_1,...,psi_(r-1))
 =B_(d-1,i)(phi,J*psi_1,...,J*psi_(r-1)),            (1.9)
```

and (1.7) is the analogous formula with all remote tests in the face and
the target test arbitrary.  Here `J*` is the genuine conditional
expectation for the already fixed law `eta_d`.  Thus the equations are
linear in the next-level atom probabilities once the preceding level is
fixed.

### 1.4 Cross-face operators and marked reductions

For two newest outer faces define

```text
R_(ab)^[d]=J_(d+1,a)^*J_(d+1,b):H_d->H_d.            (1.10)
```

Actual graph rows force

```text
R_(aa)^[d]=I,              (R_(ab)^[d])*=R_(ba)^[d],
(R_(ab)^[d])_(a,b) >=0,                              (1.11)
```

and all `R_(ab)^[d]` lie in the same abelian algebra `W*(U_d)`.  The
same marked powers give

```text
R_(ab)^[d+1] J_(d+1,c)=J_(d+1,c)R_(ab)^[d],          (1.12)

C_(d,i)R_(ab)^[d]
 =(R_(ab)^[d])^(tensor(r-1)) C_(d,i),                (1.13)

C_(d,i)^*(R_(ab)^[d])^(tensor(r-1))
 =R_(ab)^[d]C_(d,i)^*.                               (1.14)
```

At the base, twofold mixing gives `R_(ab)^[0]=0` on `L2_0(mu)` for
`a!=b`.  Iterating (1.12), every cross operator and its adjoint kill every
persistent base-face copy.  Composite face words satisfy the exact
R-179 product formula obtained by pushing (1.12) one level at a time.

No same-index cocycle law follows.  In particular, neither

```text
R_(ab)R_(bc)=R_(ac)       nor       R_(ab)^2=R_(ab)   (1.15)
```

is licensed: the products on the left are ordered double limits, whereas
`R_(ac)` is a direct same-index WOT limit.

### 1.5 Provenance ledger

The finite-depth hierarchy used below consists exactly of the following
derived clauses.

```text
P0  ordinary graph recursion (1.2a) and face equivariance (1.2b);
P1  literal face/projective marginals;
P2  lower-order proper-slab products in certified directions;
P3  rerooted conditional-iid stars (1.4);
P4  forward face channels (1.6);
P5  adjoint/reducing face channels (1.7);
P6  cross-face Gram positivity, adjoints, and commutativity (1.11);
P7  interlevel and cochannel reductions (1.12)--(1.14);
P8  every finite marked-word Gram matrix (2.16), with literal collision
    before lower-order factorization.                              (1.16)
```

Deletion and relabelling of one marked row are finite-stage operations on
`P0`; their exact audit is in Section 6.1.  The list does **not** include
axis exchangeability of ordered limits, conditional independence of
complete crossing faces, a same-index cocycle, multiplication of WOT
limits, a quantitative mixing rate, or a uniform density bound.  Any SDP
constraint used later must be an atom/word instance of `P0`--`P8`.

---

## 2. Exact finite moment and SOS encoding

### 2.1 Binary signs

For a sign array on `I_d=[r]^d`, write

```text
y_d(A)=E product_(v in A)X_v,          A subset I_d. (2.1)
```

The atom probabilities are the inverse Walsh transform

```text
p_d(x)=2^(-|I_d|) sum_(A subset I_d)y_d(A)product_(v in A)x_v. (2.2)
```

Therefore full probability positivity is exactly the finite LP

```text
y_d(empty)=1,                p_d(x)>=0 for every x.   (2.3)
```

Equivalently form the full moment matrix

```text
M_d(A,B)=y_d(A triangle B).                           (2.4)
```

It is group-circulant.  The Walsh vectors diagonalize it, with eigenvalues
`2^|I_d| p_d(x)`.  Hence

```text
M_d>=0  iff  p_d(x)>=0 for all x.                    (2.5)
```

At a truncated degree, principal submatrices of (2.4) are the ordinary
Boolean SOS hierarchy.  At the full degree it is exact, not a relaxation.

Face projectivity and proper slabs become

```text
y_d(iota_(q,a)A)=y_(d-1)(A),                         (2.6)

y_d(union_(a in J)iota_(q,a)A_a)
 =product_(a in J)y_(d-1)(A_a),       J proper.      (2.7)
```

For the homogeneous noisy-parity base line,

```text
y_1(empty)=1,
y_1([r])=rho,
y_1(A)=0                 (empty!=A proper [r]).       (2.8)
```

The star law (1.4) is imposed most cleanly on its atoms.  In the binary
case (2.8), conditional on the center sign `x`, one arm has density

```text
2^(-(r-1))[1+rho x product_(remote arm)y].            (2.9)
```

Thus a depth-`d` star has the exact density

```text
2^-1 product_(q=1)^d
 {2^(-(r-1))[1+rho x product_(u in arm q)y_u]}.       (2.10)
```

Equating the marginal of (2.2) with (2.10) is a finite linear system in
the `y_d(A)`.

### 2.2 Finite abelian alphabets

Let the cell alphabet be a finite abelian group `G` and let
`gamma=(gamma_v) in Ghat^(I_d)`.  Put

```text
y_d(gamma)=E product_v gamma_v(X_v).                 (2.11)
```

Then

```text
M_d(gamma,delta)=y_d(gamma^(-1)delta)                 (2.12)
```

is PSD exactly when `y_d` is the Fourier transform of a nonnegative atom
law.  All face, slab, star, and channel equations are linear equations
between entries of (2.12), with coefficients determined by the preceding
level.  This is the convenient exact encoding for the `F_2^2` typed line
model.

### 2.3 Symmetry reduction

Let

```text
H_d^label=(S_r)^d,
H_d^stat=(S_r)^d semidirect Sym(d).                  (2.13)
```

The first group relabels roles separately at each marked scale; the second
also permutes depth axes.  Only a subgroup which preserves the base line
law and every chosen target orientation may be used.  In particular, the
chronological ordered limits do not license the `Sym(d)` factor.  That factor
is available only for a separately imposed static axis-symmetric ansatz
such as R-384 or Section 5.

For any licensed finite group `H`, including its induced permutation of
typed role characters, Reynolds averaging shows that one may set

```text
y_d(gamma)=Y_(H-orbit(gamma)).                        (2.14)
```

The PSD matrix (2.12) is then an orbit matrix and block diagonalizes over
the irreducible representations of `H`.  This is an exact symmetry
reduction.  Infeasibility inside the stronger `H_d^stat` ansatz is not a
universal contradiction unless axis exchangeability has independently
been derived; a symmetric feasible point is nevertheless a valid feasible
point for the weaker ordered problem.

### 2.4 The marked crossed-product layer

Static moments do not encode (0.8).  At level `d`, for every finite list
of bounded atom functions `phi_j` and integer affine forms `L_j` in the
marked row, an actual system supplies

```text
omega_(d,m)(w)
 =int product_j S_d^(-L_j(p(m)))phi_j d eta_d.        (2.15)
```

For every finite word list `(w_alpha)`, the matrix

```text
[omega_(d,m)(w_alpha^*w_beta)]_(alpha,beta)           (2.16)
```

is positive.  Same-site affine forms are multiplied before taking limits;
proper separated blocks factor by the already proved lower orders.  After
the ordered extraction, (2.16) remains PSD and its face restrictions give
(1.6)--(1.14).

Conversely, a static law satisfying Sections 2.1--2.3 does not supply a
unitary `U_d`, covariance

```text
U_d M_phi U_d^*=M_(phi after S_d),                    (2.17)
```

or the marked word values (2.15).  The full marked SOS hierarchy is the
union, over all finite word lists, of (2.16), covariance, the projective
face maps, and the ordinary-limit identifications in (0.8).  Dropping this
layer is precisely dropping off-diagonal origin.

---

## 3. Depth three: the exact failure of the R-384 completion

Use the typed alphabet `E=F_2^2` with its three nontrivial characters

```text
e_0=a,          e_1=b,          e_2=c=ab.             (3.1)
```

For a line in axis `q`, the syndrome character is the product of
`e_0,e_1,e_2` at its three ordered cells.  R-384's depth-two density is
the product of its six line factors.  Its depth-three density chooses one
Fourier coefficient per actual quotient character and prescribes
`rho^|A|` exactly when `A` is contained in a one- or two-slab family, or
in one three-line cell star.  Every other quotient coefficient is zero.

### Proposition 3.1 (first omitted line-syndrome marked coefficient)

For the three lines in (0.1), the full forward face identity forces (0.2),
whereas R-384's completion gives zero.

#### Proof

Fix the innermost slabs `k=0,1,2` and the literal newest face `i=0`.  The
line `L` is internal to that face in source slab `k=0`.  In output slab
`k=1`, the line `M_1` crosses the corresponding face only at `(0,0,1)`.
Under the
depth-two product-of-line-factor law,

```text
E(M_1 | complete face i=0)=rho.                      (3.2)
```

Indeed, let `R` be the one syndrome internal to the face.  The six
depth-two line characters are independent Walsh characters, and direct
integration gives

```text
E_unif[M_1 F_2 | face]=rho+rho^2R=rho(1+rho R),
E_unif[F_2 | face]=1+rho R.                          (3.2a)
```

Division gives (3.2).  At the crossing cell both line characters use
`e_0=a`; (3.2a) also makes explicit that no other line factor was silently
discarded.  The same calculation gives

```text
E(M_2 | complete face i=0)=rho.                      (3.3)
```

Apply the all-function form (1.9).  The selected `i=0` plane has the
depth-two law, under which `E L=rho`; hence

```text
E(LM_1M_2)=E_(selected plane)[L rho rho]=rho^3.       (3.4)
```

Equivalently, using centered remote signs, the forward identity says

```text
E[L(M_1-rho)(M_2-rho)]=0.                            (3.5)
```

R-384's pairwise-line identities turn (3.5) into (3.4).

Let `A={L,M_1,M_2}`.  It is not supported in a proper slab family:

* in the `k` direction its three lines use all labels `0,1,2`;
* in the `i` direction it contains lines parallel to `i`;
* in the `j` direction it contains a line parallel to `j`.

It is not a cell star.  In the unique 18-line relation `D`, the line `L`
is outside `D` and `M_1,M_2` are in `D`, so

```text
|A triangle D|=17.                                   (3.6)
```

Every proper two-slab support contains at most 12 lines and a star at most
three.  Thus neither representative of the quotient class `[A]` is in
R-384's prescribed family.  Its coefficient, and therefore
`E(LM_1M_2)`, is zero.  QED.

### Proposition 3.2 (the first identity has an exact soft repair)

The density (0.3) has every property asserted in (0.3)--(0.4).

#### Proof

The actual cell character `chi_A` equals `chi_(A triangle D)`, so (0.3)
adds one coefficient to the quotient class `[A]`.  The support-rank audit
in R-384 Proposition 5.2 says that a line-span character visible in a
certified star or proper slab is represented by the corresponding internal
line family.  Proposition 3.1 shows that neither representative of `[A]`
is such a family.  Therefore `chi_A` integrates to zero on every certified
star, proper slab, and old face, and all those marginals are unchanged.

The old coefficient of `[A]` is zero, so the new moment is exactly
`rho^3`.  Finally `|chi_A|=1` and R-384 gives `F_3>=1-P(|rho|)`.  Hence

```text
F_3'>=1-P(|rho|)-|rho|^3,                            (3.7)
```

which proves positivity under (0.4).  QED.

If symmetry under all coordinate and label permutations is required, add
the entire finite orbit of `[A]` with the same coefficient and deduplicate
equal quotient characters.  The same proof gives positivity for
`P(t)+N_At^3<1`, where the exact static orbit size `N_A` is finite (and is
at most `|H_3^stat|=1296`).  Thus even the symmetric closure of the first marked
identity has a nonzero interval.

---

## 4. The depth-three and depth-four reduced moment problems

Let `mathcal L_d` be the typed line set and `Z_d` its relation code.  The
line-character quotient is

```text
Q_d=F_2^(mathcal L_d)/Z_d.                            (4.1)
```

At the first two relevant depths,

```text
d=3: |mathcal L_3|=27, dim Z_3=1,  dim Q_3=26,
d=4: |mathcal L_4|=108,dim Z_4=10, dim Q_4=98.        (4.2)
```

The depth-four relation space is generated by the twelve embedded
18-line faces; two linear dependencies leave rank ten.

### 4.1 Static quotient sector

Choose the licensed role-label symmetry subgroup `H` from Section 2.3 and
introduce one real variable `y_d([A])` for every `H`-orbit in `Q_d`.
For the R-384 static ansatz one may additionally use `H_d^stat`; the
literal marked channel (3.4) must then either be kept in its ordered orbit
or all of its axis images must be added explicitly as a stronger test.
The exact syndrome moment matrix is

```text
M_d([A],[B])=y_d([A+B]).                              (4.3)
```

The constraints are:

```text
y_d([empty])=1,                 M_d>=0;               (4.4)

y_d([A])=rho^|A|  on every certified syndrome-star set;  (4.5)

y_d(restrict/insert [A])=y_(d-1)([A]), with products
across every certified proper family of distinct slabs;             (4.6)

the atom versions of every certified star and channel identity. (4.7)
```

At depth three, where every proper slab has the depth-two product-of-line-
factor law, (4.6) reduces to `rho^|A|` on the R-384 slab family.  At higher
depth it copies the already completed preceding-level moments; it must not
be replaced by `rho^|A|` inside one complete slab.

Because (4.3) is group-circulant, (4.4) is equivalently nonnegativity of
the inverse Fourier law on the syndrome code.  A uniform lift over cell
fibers gives a genuine cell law whose density lies in the line-character
span.  Full all-function channel tests may also require characters outside
that span; those are included by replacing `Q_d` with the complete cell
character group `(E^*)^([3]^d)`.  The quotient block (4.3) remains a
principal PSD block and already detects Proposition 3.1.

At depth three, R-384 fixes 36,045 nonconstant quotient coefficients.
Equation (3.4) fixes the orbit of one previously free degree-three class.
At depth four, (4.6) copies all depth-three coefficients into every face,
while the forward/adjoint equations add mixed face/outside coefficients.
All entries are rational functions of a rational `rho` after the preceding
level Gram matrices are fixed.  Clearing their positive denominators gives
an exact rational SDP/LP.  Numerical eigenvalues can locate candidate dual
certificates, but only a rational linear combination of (4.4)--(4.7) whose
slack is an explicit sum of squares would prove infeasibility.

No such certificate is obtained.  Proposition 3.2 proves that the first
new row of the system is feasible.  The exact table in Section 5 proves
that the full static system, on a finite alphabet with an exposed hard
coordinate, is feasible at depths three and four and at every depth.

### 4.2 Marked word sector

For a cutoff word list `mathcal W`, append variables

```text
z_(alpha,beta)=lim omega_(d,m)(w_alpha^*w_beta)       (4.8)
```

and impose `[z_(alpha,beta)]>=0`, covariance, all collision reductions,
and the face maps to the preceding depth.  This is a genuine SDP rather
than the diagonal LP (4.4).  Enlarging `mathcal W` gives the projective
marked hierarchy.

The raw off-diagonal requirement (0.8) says that all these finite matrices
come from one Koopman automorphism and one marked row at each level.  An
arbitrary compatible family of static `M_d` does not define the `z`'s.
Conversely, choosing a separate abstract PSD completion for every cutoff
does not produce one common automorphism.  This is the precise point at
which a finite SOS computation ceases to be a proof about one-`T` origin.

---

## 5. An exact rational projective feasible table at every depth

This section gives the promised table, not a numerical feasibility claim.

Fix `r>=3`, set `A=F_2`, and let

```text
W_r={u in A^r:sum_i u_i=0},
V_d=W_r^(tensor d) subset A^([r]^d),       V_0=A.    (5.1)
```

Let `K^(d)` be Haar-uniform on `V_d`.  Independently let `Z_v` be iid
signs of mean `a in Q intersect [-1,1]`; for the concrete tables take
`a=1/2`.  Define

```text
X_v=(K_v,Z_v) in F_2 times {+-1}.                    (5.2)
```

At depth zero this means one cell with `K` uniform on `F_2` and `Z` of
mean `a`; call its law `eta_0`.  This is the convention used by every
depth-zero assertion below.

Since `dim W_r=r-1`,

```text
dim V_d=(r-1)^d.                                     (5.3)
```

For `r=3,a=1/2`, the exact atom law is

```text
eta_d(k,z)
 =1_(k in V_d) 2^(-2^d) 3^(N_+(z)) 4^(-3^d).        (5.4)
```

There are `2^(2^d)` allowed hard arrays, and
`sum_z 3^(N_+(z))=4^(3^d)`.  Thus (5.4) is normalized atom by atom and
has no hidden signed mass.

Thus depth three has `27` cells, `dim V_3=8`, and support size `2^(8+27)`;
depth four has `81` cells, `dim V_4=16`, and support size `2^(16+81)`.
Every displayed mass is rational and nonnegative.

### Proposition 5.1 (complete character table)

For `alpha in F_2^([r]^d)` and `B subset [r]^d`, equation (0.7) holds.

#### Proof

Haar orthogonality gives

```text
E(-1)^(alpha dot K)=1_(alpha in V_d^perp).            (5.5)
```

Independence of the noise gives `E product_(v in B)Z_v=a^|B|`.  Multiply
the two identities.  QED.

Consequently the full moment matrix

```text
M_d((alpha,B),(alpha',B'))
 =1_(alpha+alpha' in V_d^perp)a^|B triangle B'|      (5.6)
```

is PSD: it is the literal Gram matrix of the characters under (5.4).
This is an exact SOS-feasible table at depths three and four.

### Proposition 5.2 (projective static package)

The laws `(eta_d)` satisfy, at every depth and in every axis:

1. every proper complete slab family is product;
2. every face has law `eta_(d-1)` and all face restrictions are
   projectively consistent;
3. the arms through every cell are iid conditional on the full cell;
4. all forward and adjoint face-channel identities hold on full `L2`;
5. every cross-face operator between distinct parallel faces is zero, so
   (1.11)--(1.14) and every R-179 finite face-word composite reduction
   hold;
6. the laws are invariant under label permutations and axis permutations.

#### Proof

Restriction `W_r->F_2^J` is onto for every proper `J subsetneq[r]`: choose
one omitted coordinate to make the total sum zero.  Tensoring proves the
proper-slab assertion and, for a singleton, face projectivity.

On a star, the only restrictions on the hard bits are the incident line
equations.  Here is the finite extension check.  Put the center at the zero
word and write a member of `V_d` in the last axis as

```text
(q_0,...,q_(r-1)) in V_(d-1)^r,       sum_b q_b=0.   (5.6a)
```

Inductively extend the prescribed old-axis star inside `q_0`.  Choose
`q_1,...,q_(r-2)` with their prescribed origin values (evaluation on
`V_(d-1)` is onto), and define `q_(r-1)=sum_(b<r-1)q_b`.  Its origin has
the prescribed last value exactly when the new incident line equation
holds.  Thus there is no further star relation.  After the center is
fixed, a surjective linear map sends Haar measure to Haar measure, and the
star image is the direct product of the `d` arm affine spaces because the
incident equations use disjoint remote coordinates.  Hence the arms are
independent copies of the base conditional line kernel.  The noise is
already iid.  This proves the star law.

View the next grid as `r` slabs.  The exact identification is

```text
V_(d+1)={(k_0,...,k_(r-1)) in V_d^r:sum_i k_i=0}.    (5.6b)
```

Conditional on the remote hard slabs, the target hard slab is their sum;
its noise slab is fresh iid.  Face restriction commutes with that sum, so
the restricted target kernel depends only on the corresponding remote
faces and is the previous-level target kernel.  This is (1.6).

Conversely, given the target slab, the remote hard tuple is uniform on the
affine set with prescribed sum.  For the surjective face map
`q:V_d->V_(d-1)`, the induced map from this affine set onto

```text
{(u_j)_(j!=i) in V_(d-1)^(r-1):sum_(j!=i)u_j=q(k_i)}
```

is onto with constant fibers: choose lifts for `r-2` remote faces and the
last full slab is forced.  It is therefore the previous-level reverse
kernel.  Proper-slab independence kills all lower Hoeffding components,
and pure tensors span these finite `L2` spaces.  The two conditional-kernel
statements consequently give the full operator identities (1.6) and
(1.7), not only selected scalar moments.

Two distinct parallel faces belong to a proper slab family and are
independent; hence their centered cross operator is zero.  Distinct face
words have a first differing label and reduce to such a pair, proving all
R-179 face-word reductions.  This does not assign arbitrary marked
crossed-product words.  Finally, `W_r` and its tensor powers are invariant
under the stated finite symmetry groups.  QED.

### Proposition 5.3 (fixed soft scalar top coefficient)

The function `f` in (0.6) is centered, has norm one, and on every axis
line

```text
E product_(i=0)^(r-1) f(X_i)=a^r.                   (5.7)
```

Every proper subtuple of these signs is fair product.

#### Proof

Each hard coordinate `K_v` is fair and independent of `Z_v`, so `f` is a
centered unit sign.  On a line,

```text
product_i f(K_i,Z_i)
 =(-1)^(sum_i K_i)product_i Z_i=product_i Z_i.       (5.8)
```

Taking expectations gives (5.7).  Proper hard coordinates are independent
by Proposition 5.2, which proves the last assertion.  QED.

For `a=1/2`, the visible line law is exactly noisy parity with parameter
`rho=2^(-r)`.  A negative coefficient is obtained by changing the sign of
one role observable; no time-order assumption is involved.

The table is nevertheless hard on the full alphabet:

```text
sum_i K_i=0                                           (5.9)
```

pointwise on every line.  Hiding `K` leaves the full-support visible noisy
parity law but destroys conditional independence of distinct arms by the
posterior-mixture defect calculated in R-249.  Hence (5.4) is a decisive
stress for arbitrary finite-alphabet positivity certificates, not a
strict-soft sign-only countermodel.

---

## 6. Why the exact table still lacks one-`T` origin

Take iid temporal copies of the whole spatial array with one-time law
`eta_d`.  Denote the resulting process law by
`bar_eta_d=eta_d^(tensor Z)`, and let `S_d` be its Bernoulli shift.  It is
mixing.  For separated powers its graph self-joinings converge to the
product:

```text
(id,S_d^(p_1(m)),...,S_d^(p_(r-1)(m)))_*bar_eta_d
   ->bar_eta_d^r.                                     (6.1)
```

Projecting every copy to time zero gives `eta_d^r`, not `eta_(d+1)`.  The
static tensor constraint in a new spatial direction is not created by
temporal separation.

More generally, (5.4) by itself specifies no transformation `S_d`.  It passes
the static marginal equations of Sections 1.1--1.2 and the operator
identities (1.6)--(1.14): its cross operators vanish and its conditional
kernels reduce correctly.  It does not instantiate the physical-time
collision rule or assign the crossed-product words (2.15).  Supplying them
with (0.8) would require:

```text
one probability algebra at level d,
one automorphism S_d,
one common marked row p_i(m),
ordinary convergence for every finite test family,
and equivariance of every face map with S_d.          (6.2)
```

This is not a regularity or positivity condition on the atom table.  It is
the missing off-diagonal-origin tag.

The distinction also explains the status of the depth-three repair.
Adding (0.3) fills one coefficient forced by (1.9), but it neither fills all
marked word Gram matrices nor produces `S_3`.  Iterating coefficient repair
at depths four and five may remain statically feasible while never solving
(6.2).

### 6.1 Deleting and renaming marked rows

The distinction survives the elementary functorial tests.

At an actual finite graph stage, deleting role `a` means setting its test
function equal to one in

```text
int product_(i<r) Phi_i(S_d^(p_i(m))x)d eta_d(x).     (6.3)
```

The resulting proper-row limit is the product prescribed by lower-order
mixing.  With the convention `(sigma x)_i=x_(sigma^(-1)i)`, renaming roles
replaces the marked list by

```text
p'_i(m)=p_(sigma^(-1)i)(m)                            (6.4)
```

and permutes the output slabs of the **same finite graph**.  If one
renormalizes to `p'_0=0`, subtract the common integer `p'_0(m)` from every
entry; diagonal invariance justifies this rerooting.  Role renaming does
not permute the chronological depth limits.  Face deletion commutes with
these operations because of the equivariance (1.2b).

The table (5.4) passes the static shadows exactly:

* restriction to every proper role set is the required product Haar/noise
  law;
* evaluation on a fixed face pushes Haar `V_d` to Haar `V_(d-1)`;
* label renaming preserves `W_r`, and axis renaming permutes its tensor
  factors;
* successive face deletions agree as literal coordinate restrictions.

It cannot be audited against (6.3), because no `S_d` and no marked powers
have been supplied.  This is the minimal failure, not a defect in atom
nonnegativity or static projectivity.

---

## 7. Stress and quantifier audit

### 7.1 Soft noisy parity and finite groups

The visible signs in Proposition 5.3 have a strict noisy-parity law at one
fixed parameter for every depth.  The full finite group coordinate exposes
a hard response.  Therefore an SOS dual valid for *all* finite-alphabet
completions cannot conclude that the visible coefficient vanishes.  A
certificate intended only for strict-soft/no-hard-factor channels must
include that hypothesis in a finite algebraic form; ordinary positivity,
stars, slabs, and reducing channels do not express it.

### 7.2 Hard horns and Latin endpoints

At `|a|=1` the noise is deterministic and (5.7) is a hard endpoint.  Typed
horn and Latin models likewise satisfy every pointwise group relation but
may carry different hidden gauge algebras.  The static SOS hierarchy sees
their exact moments; it does not select one hard wiring type or manufacture
a compact factor in the original system.

### 7.3 Signed rows and zero faces

All moment identities are indexed by role labels, not by an ordering of
the integers `p_i(m)`.  Negative powers replace cross operators by the
appropriate adjoints.  The `p_0=0` face is explicitly retained.  Affine
collisions at higher marked words are handled by multiplying functions at
the common physical site before applying lower-order mixing.  No positive
chamber or arithmetic progression is assumed.

### 7.4 All arities

The construction uses `W_r` and works verbatim for every finite `r>=3`.
Its scalar top coefficient is `a^r`, its hard-space dimension at depth `d`
is `(r-1)^d`, and every proper slab restriction is onto.  Thus the static
obstruction is not peculiar to order three.  The explicit R-384 coefficient
audit is order three because the typed 18-line loop first appears there.

### 7.5 No numerical certificate

The only computational use in this branch was finite `F_2` row reduction
to locate the class `[A]`.  Proposition 3.1 gives a hand proof of its two
values, and Proposition 3.2 gives an exact analytic repair.  Feasibility of
Section 5 is proved by the explicit rational probability table (5.4), not
by floating-point eigenvalues.  No numerical infeasibility is promoted to
a theorem.  Independent audits separately checked the literal R-151 axis
orientation in Proposition 3.1 and the atom/channel/projectivity ledger in
Sections 5--6.

---

## 8. Exact frontier

The strongest surviving statement is:

```text
actual one-T bad row
 => full projective atom moment laws
 => star/slab and forward/adjoint linear identities
 => positive commuting cross-face Gram operators and interlevel reductions
 => a projective family of marked crossed-product Gram matrices.       (8.1)
```

R-384 stopped before the third arrow; Proposition 3.1 identifies its first
missing coefficient exactly.  Proposition 3.2 shows that this coefficient
is a free soft direction of the positive cone.  The rational tensor/noise
table satisfies every static consequence through all depths with a nonzero
visible pure-top coefficient, but stops before the last marked-origin
arrow.

A genuine reopening must therefore produce one of two concrete objects:

1. an exact rational dual/SOS certificate using a finite crossed-product
   word list whose hypotheses follow from (2.15)--(2.17), not merely from
   the static array table; or
2. a common automorphic marked-word completion of a strict-soft projective
   table, which would have to satisfy the ordinary limits (0.8) on every
   finite test family.

Neither object is produced here.  Choosing arbitrary PSD completions for
successive cutoffs, assuming the cocycle law (1.15), or treating the
static tensor-code axis as a temporal graph row would be unjustified.

**Status.**  Completed exact hierarchy derivation; depth-three R-384
forward-channel falsification; exact one-coefficient soft repair; depth
three/four symmetry-reduced LP/SDP encoding; rational all-depth finite-
alphabet feasible table; and noisy-parity, hard-group, signed-row, and
all-arity audits.  The remaining tag is the common one-automorphism,
same-marked-row crossed-product realization.
