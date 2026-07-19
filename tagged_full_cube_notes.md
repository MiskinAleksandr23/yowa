# Tagged full Boolean cubes and selector-coded toggles

## 0. Outcome

Let `r>=3` be a least failed mixing order, put `s=r-1`, and use the
homogeneous sign row of R-081.  The interior Boolean cube there loses the
vertices `emptyset` and `R={1,...,s}` because the repeated constant vectors
and full-row vectors do not define bounded synthesis maps.  There are two
natural repairs.

1. Multiplying every coalition in row `m` by an independent fair sign `h_m`
   makes *all* `2^s` vertices row-orthogonal.  The resulting full-cube Gram
   and multiplier matrices are exact block sums, and after blockwise Gram
   normalization their symbol is

   ```text
   D_full(f)=tau(f)I+lambda(f)L_R,                         (0.1)
   ```

   where `L_D e_E=e_(E triangle D)`.  Tags repair the boundary vectors, but
   a row multiplier still toggles only its own finite block.
2. On an independent selector space, take disjoint positive atoms `B_m` and
   define fixed signs

   ```text
   A_j=sum_m 1_(B_m) U^(n_j(m))G                          (0.2)
   ```

   (with value `1` on any leftover atom).  On the normalized selected
   subspace every `A_D=product_(j in D)A_j` acts exactly as
   `I tensor L_D`.  Thus the whole Boolean cube, including both boundary
   vertices, becomes invariant under one fixed commuting family of
   multipliers.

This stronger repair still does not kill the soft defect.  Multiplication
by the anchor sign `G` commutes with all the `A_j`, but the selected subspace
need not reduce `M_G`.  Its compression is

```text
V^*M_GV=rho(I tensor L_R) modulo trace class,             (0.3)
```

and the omitted-range channel has squared modulus
`(1-rho^2)I` in the Calkin algebra.  The leakage intertwines the same full
Boolean action, so the equivariant Halmos matrix

```text
[[rho L_R, sqrt(1-rho^2)I],
 [sqrt(1-rho^2)I, -rho L_R]]                              (0.4)
```

is a selfadjoint unitary commuting with every doubled toggle.  For
`0<|rho|<1`, the compression is Fredholm of index zero.  No index or
multiplicative-domain obstruction is created.

The exact countermodel is the finite noisy-parity law: its remote Walsh
space is the full regular Boolean representation, all remote coordinate
signs commute with the anchor sign, and the anchor compression is exactly
`rho L_R` for every `|rho|<=1`.  Replicating this law gives the infinite
operator model, and an iid time replication gives a mixing stationary
*typed local* model.

The selector construction itself can be performed in a mixing product
extension of the hypothetical bad system.  Under the Bernoulli product
shift, however, `B_m={label at time 0=m}` moves to the label atom at time
`k`.  The selected Boolean subspace is not Koopman invariant, and the
selector-coded `A_j` has no fixed covariance relation.  A nontrivial
invariant or permuted positive selector partition would give a
finite-dimensional invariant subspace and is impossible in a mixing
system.  Therefore the construction yields a fixed zero-lag noisy-parity
representation, not a forbidden remote two-point correlation.

## 1. Homogeneous least-bad row and the full group algebra

Let `(X,mu,T)` be mixing and mixing of every order below the least failed
order `r`.  Write `Uf=f o T`.  After the homogeneous sign reduction and a
common translation, there are a centered real sign `G`, integers

```text
n_0(m)=0, n_1(m),...,n_s(m),
min_(i<j)|n_i(m)-n_j(m)| -> infinity,                    (1.1)
```

and a nonzero real number `rho` such that

```text
int G product_(j=1)^s U^(n_j(m))G dmu ->rho.             (1.2)
```

For `R={1,...,s}` and every `E subset R`, put

```text
z_(E,m)=product_(j in E)U^(n_j(m))G,
z_(emptyset,m)=1,
q_m=z_(R,m).                                             (1.3)
```

After a subsequence,

```text
q_m ->p weak-star in L^infinity,
|p|<=1,      int p=0,      int Gp=rho.                   (1.4)
```

For every nonempty proper `D subset R`, lower-order mixing gives

```text
z_(D,m) ->0 weakly in L^2.                               (1.5)
```

Let `K=2^R` be the Boolean group under symmetric difference and let
`H_K=C^(2^s)` with basis `(e_E)_(E subset R)`.  Its regular signs are

```text
L_D e_E=e_(E triangle D),
L_D=L_D^*=L_D^(-1),
L_D L_F=L_(D triangle F).                                (1.6)
```

For a bounded base multiplier `f`, define the Boolean Fourier coefficients

```text
gamma_m(D)=int z_(D,m)dmu,
c_m^f(D)=int f z_(D,m)dmu,                               (1.7)
```

and the group-circulant matrices

```text
Gamma_m=sum_(D subset R) gamma_m(D)L_D,
C_m(f)=sum_(D subset R)c_m^f(D)L_D.                      (1.8)
```

Equivalently,

```text
(Gamma_m)_(E,F)=int z_(E,m)z_(F,m)dmu
                       =gamma_m(E triangle F),           (1.9)
(C_m(f))_(E,F)=int f z_(E,m)z_(F,m)dmu
                       =c_m^f(E triangle F).             (1.10)
```

Every matrix in (1.8) commutes with every `L_D`.  Equations
(1.4)--(1.5) imply, in the fixed finite dimension `2^s`,

```text
Gamma_m ->I,                                             (1.11)
C_m(f) -> D_full(f):=tau(f)I+lambda(f)L_R,               (1.12)
tau(f)=int f dmu,       lambda(f)=int fp dmu.             (1.13)
```

The `D=emptyset` coefficient in (1.12) is `tau(f)`, the `D=R`
coefficient is `lambda(f)`, and every other coefficient vanishes.  In
particular,

```text
D_full(G)=rho L_R,
D_full(G^2)-D_full(G)^2=(1-rho^2)I.                      (1.14)
```

These are the full-cube versions of the interior matrices in R-081.

## 2. Independent Bernoulli tags

Let `(Omega_h,kappa)` carry independent fair signs `(h_m)_(m>=1)`,
independently of `X`, and work on `X x Omega_h`.  For every Boolean vertex,
including the two former boundary vertices, define

```text
w_(E,m)=h_m z_(E,m).                                    (2.1)
```

Thus

```text
w_(emptyset,m)=h_m,       w_(R,m)=h_mq_m.               (2.2)
```

Both families in (2.2) are bounded orthonormal sequences.  For every base
multiplier `f`, pulled back from `X`, independence gives the exact formula

```text
<w_(E,m),M_f w_(F,n)>
 =1_(m=n)c_m^f(E triangle F).                            (2.3)
```

Let

```text
X_h(e_m tensor e_E)=w_(E,m).                            (2.4)
```

Then, as exact block-matrix identities,

```text
X_h^*X_h=direct_sum_m Gamma_m,
X_h^*M_fX_h=direct_sum_m C_m(f).                         (2.5)
```

Discard finitely many rows so that every `Gamma_m` is invertible and set

```text
V_h=X_h (direct_sum_m Gamma_m^(-1/2)).                   (2.6)
```

This is an isometry and

```text
V_h^*M_fV_h
 =direct_sum_m Gamma_m^(-1/2)C_m(f)Gamma_m^(-1/2).       (2.7)
```

Because the blocks have fixed finite size, a diagonal thinning gives, for
any prescribed countable unital star algebra `A_0` of base multipliers,

```text
V_h^*M_fV_h-I_(l^2) tensor D_full(f) in S_1,
f in A_0.                                                (2.8)
```

Indeed choose row `m` so that the trace norm of the block error for the
first `m` tests is at most `2^(-m)`; the block-diagonal sum is trace class.
Unlike R-081, no old-new gliding-hump estimates are needed: tags make every
cross-row coefficient exactly zero.

The restriction to base multipliers in (2.3) is genuine.  If `f` depends on
the tag coordinates, `E[h_mh_nf]` need not vanish.  Fixed finite tag
cylinders can be avoided by choosing fresh tag indices, and a countable
family can again be diagonalized, but there is no uniform statement over
all row-dependent tag multipliers.

### What tagging does not fix

For a fixed row `k` and `D subset R`, literal multiplication gives

```text
M_(z_(D,k)) w_(E,k)=w_(E triangle D,k).                  (2.9)
```

Since `Gamma_k` commutes with `L_D`, the normalized `k`-th block of
`V_h^*M_(z_(D,k))V_h` is exactly `L_D`.  On rows `m!=k`, however,
`z_(D,k)` is only one fixed base multiplier and need not toggle row `m`.
The exceptional `k`-th block is finite rank in the infinite direct sum.
Consequently no one row multiplier represents `I tensor L_D` in the
Calkin algebra.  Tags repair the missing vectors, but not the moving
multiplier type error.

## 3. Disjoint selectors make every toggle fixed

Let `(Lambda,nu)` be independent of `X` and contain disjoint measurable
atoms `(B_m)_(m>=1)` with

```text
b_m=nu(B_m)>0,       sum_m b_m<=1.                       (3.1)
```

Write `B_*` for the leftover set.  Define the raw selected vectors

```text
x_(E,m)=b_m^(-1/2)1_(B_m)z_(E,m),                        (3.2)
```

and the synthesis map `X_B(e_m tensor e_E)=x_(E,m)`.  Disjointness and
independence reproduce (2.5) exactly:

```text
X_B^*X_B=direct_sum_m Gamma_m,
X_B^*M_fX_B=direct_sum_m C_m(f)                          (3.3)
```

for every base multiplier `f`.  Normalize blockwise:

```text
V=X_B(direct_sum_m Gamma_m^(-1/2)),      P=VV^*.         (3.4)
```

After the same thinning, (2.8) holds with `V` in place of `V_h`.

Now put, for `j in R`,

```text
A_j=sum_m 1_(B_m)U^(n_j(m))G+1_(B_*),                   (3.5)
```

and for `D subset R`,

```text
A_D=product_(j in D)A_j
   =sum_m1_(B_m)z_(D,m)+1_(B_*).                         (3.6)
```

All `A_j` are fixed commuting real signs.  Equations (3.2) and (3.6) give

```text
M_(A_D)X_B=X_B(I tensor L_D).                            (3.7)
```

Since each `Gamma_m` is group-circulant, its inverse square root commutes
with every `L_D`; hence Gram normalization preserves the relation exactly:

```text
M_(A_D)V=V(I tensor L_D),
V^*M_(A_D)V=I tensor L_D.                                (3.8)
```

The range of `V` is invariant under every selfadjoint unitary `M_(A_D)`,
so it is reducing and

```text
[P,M_(A_D)]=0.                                           (3.9)
```

Thus the selector partition repairs the full boundary *and* turns all
row-dependent toggles into one fixed regular Boolean action.  This is a
literal identity, not a Calkin or asymptotic formula.

For the anchor multiplier, (1.12) still gives

```text
C:=V^*M_GV,
C-rho(I tensor L_R) in S_1                               (3.10)
```

after thinning.  Because `M_G` commutes with every `M_(A_D)` and `P`
commutes with them as well,

```text
[C,I tensor L_D]=0               for every D subset R.   (3.11)
```

The hoped-for full-cube invariance and commutation have therefore been
obtained exactly.  The next section shows why they do not imply
multiplicativity of the `G` compression.

### The selected one-time law is asymptotically noisy parity

Take `sum_m b_m=1` and support the selector distribution on a sufficiently
late subsequence.  For every nonempty `D proper_subset R`, lower-order
mixing gives

```text
int A_D=sum_m b_m int z_(D,m),
int G A_D=sum_m b_m int Gz_(D,m),                        (3.12)
```

and both absolute values are at most `epsilon` once the support lies beyond
one threshold `M(epsilon)`, uniformly over the finitely many proper `D`.
For the full coalition the same choice gives

```text
|int A_R|<=epsilon,       |int G A_R-rho|<=epsilon.       (3.13)
```

These are all Walsh coefficients of the one-time sign vector
`(G,A_1,...,A_s)`.  Hence its law can be made arbitrarily close in total
variation (within `2^s epsilon`) to

```text
2^(-(s+1))(1+rho g product_j a_j).                       (3.14)
```

The selector repair therefore standardizes the operator algebra precisely
to a local noisy-parity law, not to a lower-order correlation.

## 4. Equivariant leakage and the absence of an index obstruction

Let

```text
L=(I-P)M_GV.                                             (4.1)
```

Since `G^2=1` and `C=C^*`,

```text
L^*L=I-C^2.                                              (4.2)
```

Equation (3.10) gives in the Calkin algebra

```text
[L^*L]=(1-rho^2)I.                                      (4.3)
```

Moreover (3.8)--(3.9) and commutation of multiplication operators give the
exact equivariance identity

```text
M_(A_D)L=L(I tensor L_D).                                (4.4)
```

Thus the leakage does not break the repaired Boolean symmetry.  For
`0<|rho|<1`, polar-normalize `L` modulo compacts.  Relative to the selected
channel and its leakage channel, multiplication by `G` has the Calkin
matrix

```text
H_rho=
 [[rho L_R, sqrt(1-rho^2)I],
  [sqrt(1-rho^2)I, -rho L_R]].                           (4.5)
```

It satisfies

```text
H_rho=H_rho^*,      H_rho^2=I,                          (4.6)
[H_rho, diag(L_D,L_D)]=0       for every D.              (4.7)
```

Hence full-cube commutation is compatible with the entire soft interval
`-1<rho<1`.

This can also be read one Boolean character at a time.  The Fourier
transform of the finite group `K` diagonalizes every `L_D`.  On a character
`chi`, the selected compression of `G` is the scalar

```text
rho chi(R),                                              (4.8)
```

and (4.5) becomes an ordinary two-dimensional sign dilation with off-diagonal
entry `sqrt(1-rho^2)`.  The Boolean symmetry merely repeats this scalar
dilation on `2^s` characters; it supplies no new positivity inequality.

### Fredholm ledger

For `rho!=0`, (3.10) makes `C` a trace-class perturbation of the invertible
operator `rho(I tensor L_R)`.  Therefore

```text
C is Fredholm,        index(C)=0.                        (4.9)
```

Every Boolean character compression is a compact perturbation of the
nonzero scalar `+rho` or `-rho` and also has index zero.  The exact toggle
operators are unitaries.  Thus neither the full boundary nor its character
decomposition creates a Fredholm or `K`-theoretic obstruction.

If one could additionally prove

```text
[P,M_G]=0,                                               (4.10)
```

then `L=0`, `C^2=I`, and (3.10) would force `rho^2=1` in the Calkin
algebra.  This would eliminate the soft case, but would not force `rho=0`;
it would move the problem to R-081's maximal endpoint.  Equation (4.10) is
not a consequence of commutation of `M_G` with the `A_j`.  The noisy-parity
model below violates (4.10) for every `0<|rho|<1` while satisfying every
other displayed identity.

## 5. Exact abstract countermodels

### 5.1 One finite noisy-parity cube

Let `(A,X_1,...,X_s)` be signs with law

```text
P(a,x_1,...,x_s)
 =2^(-(s+1))(1+rho a product_(j=1)^s x_j),               (5.1)
```

where `|rho|<=1`.  The remote vector `(X_1,...,X_s)` is uniform and every
proper marginal involving `A` is product.  On

```text
H_0=L^2(sigma(X_1,...,X_s)),
e_E=product_(j in E)X_j,                                 (5.2)
```

multiplication by `X_D=product_(j in D)X_j` is exactly `L_D`.  All these
signs commute with multiplication by `A`.  Since

```text
E[A|X_1,...,X_s]=rho product_jX_j,                       (5.3)
```

the compression to `H_0` is

```text
P_0M_AP_0=rho L_R.                                      (5.4)
```

Its defect is `(1-rho^2)I`, and the orthogonal complement supplies exactly
the matrix (4.5).  Thus full-cube invariance, fixed commuting signs, exact
commutation with the anchor, positivity, and soft leakage coexist in one
finite probability law.

### 5.2 Infinite selector replication

Take a disjoint union of copies of (5.1) with weights `b_m`.  The normalized
remote Walsh spaces form `l^2(N) tensor H_K`; define each fixed toggle
piecewise by the corresponding `X_j` and define the anchor piecewise by
`A`.  Then (3.8), (3.10), and (4.5) hold exactly on every row, with no
compact errors.  If the label `m` is held fixed by a putative dynamics, the
label sigma-algebra is invariant, so the dynamics is not ergodic unless the
selector is trivial.  This is an exact operator/probability countermodel,
not a mixing one-orbit model.

### 5.3 A stationary typed local model

Take iid copies

```text
(A_t,X_(t,1),...,X_(t,s)),       t in Z,                 (5.5)
```

of (5.1) and let the Bernoulli shift move `t`.  The transformation is
mixing of all orders.  At every time `t`, the local remote Walsh space has
the full Boolean action and the local anchor compression `rho L_R`; the
shift carries this package to the identical package at time `t+1`.
Ordinary correlations between distinct time packages factor, exactly as
mixing requires.

This is the stationary local noisy-parity representation encoded by
(4.5).  Its variables are typed: `A_t` is the anchor type and the
`X_(t,j)` are `s` remote types.  It does not assert

```text
X_(t,j)=G_(t+n_j(m))
```

for one fixed scalar process `G` along infinitely many moving hyperpower
shapes.  The distinction is precisely the remaining one-orbit provenance.

## 6. Realizing the selector construction in a mixing product extension

The selector-coded operators are not merely formal.  Starting from the
hypothetical bad system, let `(Lambda^Z,nu^Z,sigma)` be an iid label shift
with

```text
nu{ell_0=m}=b_m,                                         (6.1)
```

and let

```text
S=T x sigma.                                             (6.2)
```

The product is mixing.  Put

```text
B_m={ell_0=m}.                                           (6.3)
```

Equations (3.2)--(3.10) now hold on this honest mixing extension, with the
original base functions pulled back from `X`.  Thus if the repaired cube
identities alone contradicted twofold mixing, they would already solve the
least-order problem.

The exact shift dynamics explains why they do not.  With the convention
`U_Sf=f o S`, define `B_m^(k)={ell_k=m}`.  Then

```text
U_S^k1_(B_m)=1_(B_m^(k)),                                (6.4)
nu(B_m intersect B_n^(k))=b_mb_n       (k!=0),           (6.5)
U_S^k A_j
 =sum_m1_(B_m^(k))U_T^(n_j(m)+k)G
   +U_S^k1_(B_*).                                       (6.6)
```

The image under `U_S^k` of the selected row-`m` space is supported on
`B_m^(k)`, not on `B_m`.  For `k!=0`, that atom crosses every time-zero
selector atom with the product weights in (6.5).  Hence the range projection
`P` in (3.4) is not Koopman invariant, and (6.6) is not one of the original
fixed toggle formulas.

For normalized selector functions `e_m=b_m^(-1/2)1_(B_m)`,

```text
<e_m,U_S^k e_n>=sqrt(b_mb_n)       (k!=0),               (6.7)
```

while their centered correlations are zero.  Reusing the same label at a
remote time has probability `sum_m b_m^2`, not probability one.  If the
weights are spread over more small atoms, this collision probability can be
made arbitrarily small rather than standardizing a common row.

### Invariant-label lemma

Let `S` be weakly mixing and let `(B_m)` be disjoint positive-measure sets.
There is no nontrivial permutation `pi` with

```text
S^(-1)B_m=B_(pi(m)) modulo null sets for every m.         (6.8)
```

Indeed measures are constant on every `pi`-orbit.  An infinite orbit would
contain infinitely many disjoint sets of the same positive measure, which
is impossible.  Every orbit is therefore finite, and the indicators of one
orbit span a nonconstant finite-dimensional invariant subspace, contradicting
weak mixing.  The only surviving partition is the trivial one-atom
partition.

Even approximate invariance of one fixed nontrivial atom along remote times
is impossible in a mixing system:

```text
mu(B triangle S^(-k)B) ->2mu(B)(1-mu(B)).                (6.9)
```

For moving atoms with `b_m->0`, the unnormalized error in (6.9) can be
small only because their mass vanishes; after the normalization in (3.2),
the remote same-label overlap is `b_m`, which also vanishes.

Independent Rademacher tags have the same dynamical issue.  If they are
fixed by the action, the extension has a nontrivial invariant factor and is
not mixing.  If they are coordinates of a Bernoulli shift, then
`U_S^kh_t=h_(t+k)`; a fixed shift cannot carry an arbitrary selected tag
sequence and all arbitrary row schedules to their successors.  Tag
orthogonality repairs synthesis only at the chosen time slice.

## 7. Why no twofold-mixing contradiction follows

Let `A_R=product_jA_j`.  It is a single fixed sign and

```text
int G A_R d(mu x nu)
 =sum_m b_m int Gq_m dmu.                                (7.1)
```

Choosing the selector weights on a sufficiently late bad subsequence makes
(7.1) nonzero and as close to `rho` as desired.  This is only a zero-lag
correlation of two fixed observables.  Mixing places no restriction on it.
The function `A_R` is a selector-coded nonlinear mixture of complete remote
rows, not a remote translate `U_S^kH` of one fixed observable.

Twofold mixing instead gives, for this fixed `A_R`,

```text
int G U_S^kA_R d(mu x nu)
 ->(int G)(int A_R)=0.                                   (7.2)
```

There is no equality transporting (7.1) to the left side of (7.2).
Commutation of multiplication by `G` and `A_R` is a same-time algebraic
identity and supplies no Koopman covariance.  Formula (6.6) displays the
missing moving labels explicitly.

Equivalently, the full-cube projection `P` reduces every toggle multiplier
but not the Koopman operator and not `M_G`.  The first failure prevents the
zero-lag matrix coefficient from being shifted to infinity; the second is
exactly the noncompact leakage (4.3).  Proving either missing invariance from
one-orbit graph provenance would eliminate the soft least-order obstruction
and is theorem-strength.

One can form a fixed vector by summing selected row vectors with square
summable coefficients.  Its Boolean toggles remain fixed and its zero-lag
`G` coefficient is a weighted average of the bad coefficients.  After a
large Koopman shift, ordinary twofold mixing still factors that *fixed*
vector coefficient.  Concentrating successively on different selector
atoms instead uses moving normalized observables with
`L^infinity` norm `b_m^(-1/2)`; qualitative twofold mixing is not uniform
over that moving family.

Thus no unweighted correlation with two separated clusters has been
constructed.  Retaining an invariant label would create such reuse only by
destroying weak mixing, while allowing the Bernoulli label to move produces
the local noisy-parity countermodel.

## 8. CP, endpoint, and quantifier audit

The full-cube symbol (0.1) diagonalizes with

```text
P_+=(I+L_R)/2,       P_-=(I-L_R)/2,
D_full(f)=phi_+(f)P_+ +phi_-(f)P_-,                     (8.1)
phi_+(f)=int f(1+p)dmu,
phi_-(f)=int f(1-p)dmu.                                 (8.2)
```

The two states now occur with multiplicity `2^(s-1)`.  Restoring the
boundary vertices adds no determinant or positivity inequality beyond
R-081.

For `|rho|=1`, (4.3) vanishes and `q_m->rho G` strongly, exactly as in
R-081.  The full selector cube then becomes reducing for `G` modulo trace
class, but the resulting perfect parity equation still concerns moving
shapes.  For `0<|rho|<1`, leakage is bounded below modulo compacts and is
necessarily noncompact; full Boolean symmetry does not change this.

All formulas hold for every finite `r>=3`.  Arbitrary signed schedules are
handled by the common translation used in (1.1); no positive ordering or
arithmetic form is assumed.  Trace-class statements use one ordinary
subsequence and a prescribed countable algebra of fixed base multipliers.
The selector multipliers `A_j` are then fixed and satisfy their relations
exactly.  No PID, conditional iid, or product-joining hypothesis is used in
deriving the tagged or selected cube from the hypothetical row.  Noisy
parity is used only as an adversarial model showing that the resulting
operator identities are insufficient.

## 9. Exact frontier and status

The strongest completed statement is the following.

> **Tagged full-cube theorem.**  Every homogeneous least-order bad row has,
> after a product extension and thinning, an isometric full-cube channel
> `V:l^2(N) tensor C^(2^(r-1))->L^2` and fixed commuting signs
> `A_1,...,A_(r-1)` such that
> `M_(A_D)V=V(I tensor L_D)` for every Boolean coalition `D`, while
> `V^*M_GV=rho(I tensor L_R)` modulo trace class.  The full Boolean action
> also intertwines the leakage channel.

This completely repairs R-081's deleted boundary and row-dependent-toggle
type error.  It does not force `rho=0`, because the selected subspace is not
Koopman invariant and the anchor leakage is a legitimate equivariant
scattering channel.  The soft compression is Fredholm with index zero and
is realized by noisy parity.

The first unresolved assertion is now exact:

> Use the fact that the piecewise signs in (3.5) were assembled from powers
> of one fixed observable to obtain either a nontrivial Koopman-invariant
> selector label, a compact `G`-leakage channel, or an unweighted remote
> two-point graph coefficient.

An invariant positive selector partition is impossible in a mixing system;
compact leakage would force the soft defect to disappear; and an unweighted
remote coefficient would contradict twofold mixing.  None follows from the
full-cube algebra.  The selector shift calculation shows that the missing
step is precisely stationary label reuse, not Boolean boundary control,
commutation, positivity, or Fredholm theory.
