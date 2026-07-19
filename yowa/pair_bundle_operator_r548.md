# R-548: the centered pair-bundle operator, its sharp linear-size bound, and a global-line-twist stress

## 0. Scope and verdict

Fix an arity `r>=6` marked proper-product hierarchy and write

```text
W=[r]^d,                 N=|W|=r^d.
```

R-541/R-545 show that weight `2r` is the first support at which an
all-two-slab residual can occur.  This report does not count that residual
support.  It instead keeps its complete signed coefficient tensor.

There are three exact conclusions.

1.  On a fixed `q`-dimensional polarization, the pure all-two Gram block
    is the adjacency realignment

    ```text
    Gamma_N(C)=sum_(e_0,...,e_(r-1))
                  C_(e_0,...,e_(r-1))
                  S_(e_0) tensor ... tensor S_(e_(r-1)),       (0.1)
    ```

    where `e_a` is a two-cell suffix support and `S_{uv}` flips the two
    vertices `u,v`.  Every physical one-role cochannel flattening is a
    contraction.  Consequently

    ```text
    ||Gamma_N(C)||
      <=2^(r/2)||C||_2
      <=2^((r-1)/2) q sqrt(N(N-1)).                 (0.2)
    ```

    Exact removal of the scalar mean changes the right side only by
    `O_(r)(Nq)`.  Thus the exponentially dense support has an `O(N)`
    signed Gram bound.  The same estimate holds, with a fixed constant,
    in every fixed-load, fixed-polarization all-two context.

2.  The power of `N` in (0.2) cannot be improved from the accepted static
    hierarchy identities.  There is an all-depth hierarchy satisfying
    proper newest-slab marginals, product law for every family of at most
    `r` persistent cells, and the forward and adjoint one-cell cochannel
    identities, but for which

    ```text
    ||K^0_(ell,d+1)||^2 >= N-(ell-r),       ell>=r. (0.3)
    ```

    Here `K^0` is the synthesis followed by exact projection onto
    `L2_0`; every displayed extremizing monomial already has zero scalar
    mean and is a pure cell-Hoeffding monomial.  Hence neither a uniform
    nor a polynomial-in-depth centered synthesis estimate is a consequence
    of the static identities.

3.  The three principal stresses are genuinely different.  R-541's
    mean-zero dense block is a rank-one tensor and remains uniformly
    bounded; its finite one-time-pad bundle has norm one.  The new
    global-line-twist tensor is diagonal in the pair basis and has
    adjacency norm at least `N-1`.  One-role flattening contractivity does
    not distinguish them.

The estimate improves the first all-two support bound but does not close a
new full moment layer.  In a pair-target Hilbert--Schmidt ledger it costs
one extra power of `N`, changing the early raw threshold from `r^(n-2)` to
`r^(n-3)`.  The corresponding `N^(1/2)` amplitude loss destroys the
present late-suffix estimate.  No unrestricted moment or multiple-mixing
conclusion is claimed.

---

## 1. The exact finite pair space

Let `E` be an arbitrary `q`-dimensional real subspace of bounded centered
one-cell functions, with its `L2` norm.  Complex polarizations are handled
by replacing `E tensor E` below with `conjugate(E) tensor E`; all constants
are unchanged.

For distinct `u,v in W`, let

```text
U_(uv):E tensor E -> L2_0(eta_d),
U_(uv)(f tensor g)=J_u f J_v g.                    (1.1)
```

Every family of fewer than `r` cells has product law.  Since `r>=6`, the
union of two pair supports has at most four cells.  It follows that the
maps in (1.1), indexed by unordered pairs, have mutually orthogonal
ranges and are isometries.  Thus

```text
P_N=direct_sum_(e in binom(W,2)) E tensor E,
dim P_N=Mq^2,                 M=N(N-1)/2,            (1.2)
```

embeds isometrically into `L2_0(eta_d)`.

Let `Lambda` be the proper-product joining of the `r` newest slabs.  Its
restriction to `P_N` in every role is the coefficient tensor

```text
C in P_N tensor ... tensor P_N,
<C,p_0 tensor ... tensor p_(r-1)>
 =int product_a p_a(x_a) dLambda.                  (1.3)
```

For every target `a`, properness of the remote marginal and conditional
expectation give

```text
||Flat_a C||_op<=1.                                 (1.4)
```

This is the `r`-role version of R-543's simultaneous physical cochannel
contraction.  In particular, using any one target,

```text
||C||_2^2=||Flat_a C||_2^2<=dim P_N=Mq^2.           (1.5)
```

No density, finite entropy, or quantitative mixing input enters (1.4).

---

## 2. Adjacency realignment of the all-two block

For an unordered edge `e={u,v}`, let

```text
S_e=|u><v|+|v><u|                                   (2.1)
```

on `ell_2(W)`.  With payload indices retained, (2.1) is the corresponding
block flip from `ell_2(W) tensor E` to itself.  Define `Gamma_N(C)` by
(0.1), first on coefficient tensors and then by linearity.

### Theorem 2.1 (exact all-two realignment bound)

Let `G^(2,...,2)` be the Gram component comparing two transversal
monomials for which the two suffix cells are distinct in every newest
slab.  Then

```text
G^(2,...,2)=Gamma_N(C),                             (2.2)

||Gamma_N(C)||_(S_2)^2=2^r||C||_2^2,               (2.3)

||Gamma_N(C)||
 <=2^((r-1)/2)q sqrt(N(N-1)).                      (2.4)
```

The estimates are uniform over the choice of the bounded polarized
payload subspace `E` and all unit payloads in it.

#### Proof

Index a transversal monomial by one suffix vertex and one payload in each
of the `r` physical roles.  Comparing row `(u_a,f_a)_a` to column
`(v_a,g_a)_a`, with `u_a!=v_a` for every `a`, produces in slab `a` the
centered two-cell vector

```text
J_(u_a)f_a J_(v_a)g_a in P_N.                      (2.5)
```

Its full correlation is exactly the coefficient (1.3).  This is (2.2).

Every unordered edge-payload coefficient of `C` occurs in (2.2) once for
each of the two orientations of its edge, independently in each role.
The coefficient bases are orthonormal by (1.2).  Hence the Hilbert--Schmidt
identity (2.3) is exact.  Operator norm is bounded by Hilbert--Schmidt
norm, and (1.5) gives

```text
||Gamma_N(C)||
 <=2^(r/2)sqrt(M)q
 =2^((r-1)/2)q sqrt(N(N-1)).                        (2.6)
```

This proves the theorem.  QED.

### 2.1 Exact scalar removal

Let `Y_z` denote a transversal monomial, let

```text
m_z=int Y_z dLambda,
Y_z^0=Y_z-m_z,                                     (2.7)
```

and let `Q_ne` be the Schur mask which retains a matrix entry only when
the two suffix vertices differ in every role.  The scalar-free all-two
component is exactly

```text
Q_ne[ <Y_z^0,Y_w^0> ]
 =Gamma_N(C)-Q_ne(mm^*).                            (2.8)
```

This is an identity, not an asymptotic Wick approximation.

The exact `r`-cell axis theorem says that `m_z` can be nonzero only when
all suffix vertices of `z` coincide.  For each of the `N` possible
suffixes, the mean coefficients form an `r`-tensor on `E`.  A one-role
flattening is a contraction, and therefore its squared Hilbert norm is at
most `q`.  Consequently

```text
||m||^2<=Nq.                                        (2.9)
```

On one role the off-diagonal block Schur map is `I-D`, where `D` is the
block-diagonal conditional expectation.  Its completely bounded norm is
at most two.  Applying this in all roles gives

```text
||Q_ne(mm^*)||<=2^r Nq.                             (2.10)
```

Combining (2.4), (2.8), and (2.10) proves the explicit scalar-free bound

```text
||G_0^(2,...,2)||
 <=q[2^((r-1)/2)sqrt(N(N-1))+2^rN]
 =O_(r,q)(N).                                      (2.11)
```

Thus scalar removal is fully accounted for; it does not license replacing
the physical tensor by its absolute support.

### 2.2 Fixed loads `ell>=r`

The same proof applies inside a general fixed-load Gram expansion.  Fix:

```text
the ordered occurrence matching between the two monomials;
the newest-slab digit of every occurrence;
the scalar/centered choice at every shared cell;
and the requirement that exactly two suffix cells remain centered
in every one of the r slabs.                        (2.12)
```

All scalarized shared cells are common row/column labels.  After those
labels are fixed, they give a diagonal amplification and do not multiply
an operator norm.  The two residual cells in each slab give precisely the
pair space (1.2), possibly with a fixed finite payload enlargement coming
from a same-cell centered product.  Hence every block in (2.12) is a
compression or diagonal amplification of (2.2).

For fixed `r,ell` there are only finitely many occurrence matchings,
slab assignments, and scalar/centered choices.  Therefore, for every
fixed finite bounded polarization algebra `A`, the sum of all pure
all-two contexts satisfies

```text
||G_(ell,d)^(all-two,0)||<=C_(r,ell,A) N.           (2.13)
```

The constant is uniform in depth and in all unit payloads from `A`.  If
the allowed polarization dimension grows with `d`, that growth must be
kept in (2.11); no dimension-free claim is made.  Equation (2.13) concerns
the all-two residual only, not the full scalar-free `K_ell` Gram matrix at
all higher support weights.

---

## 3. The adjacency projective norm

In the scalar pair basis define

```text
sigma_N(e)=S_e.                                     (3.1)
```

Then `Gamma_N=sigma_N^(tensor r)`.  The natural signed projective bound is

```text
h_N(C)=inf_(C=sum_s c_(s,0) tensor ... tensor c_(s,r-1))
          sum_s product_a ||sigma_N(c_(s,a))||,

||Gamma_N(C)||<=h_N(C).                             (3.2)
```

This is the exact adjacency/Haagerup-type quantity relevant to the first
pair bundle.  It retains tensor cancellation, unlike a support Schur
count.  However, the simultaneous physical norm

```text
epsilon(C)=max_a||Flat_a C||_op                     (3.3)
```

does not bound `h_N(C)` independently of `N`; Section 5 gives a physical
example with `epsilon(C)=1` and `||Gamma_N(C)||>=N-1`.

---

## 4. Two accepted stresses remain small

### 4.1 The mean-zero dense block

In R-541/R-545,

```text
psi=sum_(u<v)c_(uv)Y_uY_v,
A_(uv)=c_(uv),                  ||A||<=1/2,         (4.1)
```

and the top pair coefficient is the rank-one tensor

```text
C=delta c^(tensor r).                               (4.2)
```

Therefore (0.1) gives the exact identity

```text
Gamma_N(C)=delta A^(tensor r),
||Gamma_N(C)||<=delta 2^(-r).                       (4.3)
```

Every row may have `(N-1)^r` nonzero entries.  The uniform bound comes
from rank-one physical alignment, not sparsity.

### 4.2 The finite one-time pad

For one prescribed pair `e_a` in each slab, the R-541 one-time-pad top
coefficient is

```text
C=e_(e_0) tensor ... tensor e_(e_(r-1)).            (4.4)
```

Its adjacency image is a tensor product of `r` two-vertex flips, so

```text
||Gamma_N(C)||=1.                                   (4.5)
```

Thus neither accepted stress produces the worst possible physical
realignment.  The next construction does.

---

## 5. An all-depth centered global-line-twist hierarchy

Work additively over `F_2`.  Put `W_d=[r]^d`, let `1_d` be the constant-one
word on `W_d`, and define finite-dimensional subspaces recursively by

```text
V_0=F_2,

V_(d+1)={ (x_0,...,x_(r-1)) in V_d^r:
           sum_a x_a in span{1_d} }.                (5.1)
```

Let `eta_d` be Haar measure on `V_d`.  Constants belong to every `V_d`.
Equivalently, one samples (5.1) by choosing

```text
x_0,...,x_(r-2) iid Haar(V_d),
c iid Haar(F_2),
x_(r-1)=c1_d+sum_(a<r-1)x_a.                       (5.2)
```

The definition (5.1) is symmetric in the slab labels despite the
parameterization (5.2).

### Theorem 5.1 (static identities and centered line clique)

For every depth:

1. every proper family of newest slabs has product law with marginal
   `eta_d`;
2. every family of at most `r` persistent cells has product law;
3. the one-cell forward common-word cochannel and its adjoint are both
   zero, exactly as for the product base joining;
4. if `chi(t)=(-1)^t` and

   ```text
   L_v={(a,v):a in [r]},                            (5.3)
   ```

   then

   ```text
   Z_v=product_a chi(x_a(v))=chi(c)                 (5.4)
   ```

   for every `v in W_d`.  The common value has mean zero and norm one.

#### Proof

Fix any `q<r` slabs in (5.1).  After their values are prescribed, choose
`r-q-1` omitted slabs freely and choose `c in F_2`; the final omitted slab
is forced.  The fiber cardinality is independent of the prescribed slabs.
This proves item 1.

Item 2 follows by induction.  Fewer than `r` cells occupy a proper slab
family, whose law factors, and one applies the induction hypothesis inside
each slab.  For exactly `r` cells, the only new case is one cell in every
slab.  Conditional on all remote slabs, the target vector has the two
equiprobable values `z,z+1_d`; hence its selected coordinate is a fair bit
independent of the remote selected cells.  The remote `r-1` cells are
already product by properness.

The same conditional flip shows that a centered function of one target
cell has zero conditional expectation given all remote slabs.  For the
adjoint common-word identity, condition on the complete target slab.  The
product of the `r-1` remote centered binary characters at one suffix `v`
is

```text
chi(sum_(b!=a)x_b(v))=chi(x_a(v)+c),                (5.5)
```

whose average over the uniform `c` is zero.  Binary centered functions
are scalar multiples of `chi`, proving item 3 for arbitrary bounded
tests.

Finally the defining relation in (5.1) gives (5.4).  The parameter `c` is
uniform, proving centeredness and item 4.  QED.

### 5.1 Exact pair tensor and sharpness of (0.2)

For an edge `e={u,v}` put

```text
p_e(x)=chi(x(u)+x(v)).                              (5.6)
```

The family `(p_e)` is orthonormal: two distinct edge supports use at most
four cells, and item 2 applies.  Since the constant `c1_d` cancels on a
two-cell character, (5.2) gives

```text
int product_a p_(e_a)(x_a) deta_(d+1)
 =1_(e_0=e_1=...=e_(r-1)).                         (5.7)
```

Thus the physical pair tensor is

```text
C_diag=sum_(e in binom(W,2)) e^(tensor r).          (5.8)
```

Every flattening in (5.8) maps an orthonormal edge basis to an
orthonormal family, so

```text
epsilon(C_diag)=1.                                  (5.9)
```

On the diagonal-vertex subspace

```text
D=span{delta_(v,...,v):v in W},                     (5.10)
```

the adjacency realignment is the complete-graph adjacency matrix:

```text
Gamma_N(C_diag)|D=J_N-I_N,
||Gamma_N(C_diag)||>=N-1.                           (5.11)
```

Equations (0.2) and (5.11) prove that the optimal universal power is
`Theta_r(N)`.  More strongly, by (5.4) the full scalar-free Gram matrix of
the line monomials `(Z_v)` is `J_N`, of norm `N`.  No scalar direction is
being mistaken for a centered one.

### 5.2 Every fixed load `ell>=r`

Tensor the hierarchy with an independent iid fair-sign channel at every
persistent cell.  Fix `ell-r` cells `A` and use the iid sign payload on
them.  For every suffix `v` whose line `L_v` misses `A`, use the first
channel payload on `L_v`.  There are at least `N-(ell-r)` such suffixes,
and every resulting `ell`-cell monomial equals

```text
chi(c) product_(u in A)R_u.                         (5.12)
```

The common output is centered and has norm one.  The supports are distinct
and the selected payload variables form a pure cell-Hoeffding monomial.
The normalized sum of the corresponding orthonormal domain vectors gives

```text
||K^0_(ell,d+1)||^2>=N-(ell-r).                     (5.13)
```

This proves (0.3).  The payloads use only two fixed bounded characters; no
growing polarization or moving `L-infinity` bound is hidden.

The hierarchy is an exact abstract physical-hierarchy stress.  It is not
asserted to be the off-diagonal hierarchy of one mixing automorphism.

---

## 6. Exact address-normalization consequence

Suppose a pair-target Hilbert--Schmidt argument has one remote physical
role whose first unresolved Gram component is (2.13), while every other
role has the previously certified low-load bound.  The target pair space
has dimension `O(N_d^2)`.  Equation (2.13) therefore gives

```text
||B_(a,d)||_(S_2)^2<=C N_d^3,                       (6.1)
```

rather than `CN_d^2`.  If `L_n` is the raw recurrent one-digit alphabet,
the early-history squared exponent becomes

```text
(d-s)log L_n+v s log r-(n-3)d log r,                (6.2)
```

where `s` is the lower noninjective suffix length and `v<=n-1`.  Hence,
with

```text
delta_3=log(r^(n-3)/L_n)>0,                         (6.3)
```

the amplitude is bounded by

```text
P(d) exp{-1/2[delta_3 d-(delta_3+2log r)s]}.         (6.4)
```

Thus (0.2) genuinely improves the absolute-support bound: early sectors
decay whenever `s/d` stays below

```text
delta_3/(delta_3+2log r).                           (6.5)
```

### 6.1 The first numerical layer

At the first possible load `r`, namely `n=3r-2`, the raw nonterminal
alphabet consists of:

```text
A: every fibre has size at least two;
H: a surjection with at least one fibre of size at least r;
P: a proper two-image map with both fibres at least r;
C: a constant map.                                 (6.6)
```

A surjection outside `A union H` has a singleton and no heavy fibre and
is terminal by the small-fibre lemma.  A proper nonconstant image has at
most two fibres because `n<3r`.

Let `A(r,n),H_sum(r,n),P(r,n)` have the formulas of R-539, where `H_sum`
marks the heavy label.  At `n=3r-2` there are exactly two corrections:

```text
Q_r=r n!/[r! 2^(r-1)]
    counts A intersect H with profile (r,2,...,2);

R_r=binom(r,2)n!/(r!)^2
    counts profile (r,r,1,...,1), twice in H_sum.   (6.7)
```

Therefore the exact union count is

```text
L_r^*=A(r,n)+H_sum(r,n)+P(r,n)+r-Q_r-R_r.           (6.8)
```

Exact integer arithmetic gives

```text
L_r^*<r^(3r-5)  iff  r>=34,             r>=6.      (6.9)
```

For completeness, the finite bridge `6<=r<50` is direct integer
cross-multiplication.  For the infinite tail, with
`g=exp(2)-3<22/5`, coefficient positivity gives

```text
A(r,3r-2)/r^(3r-5)
 <=r^3(3r-2)!g^r/[2^(3r-2)r^(3r-2)]<1/2            (6.10)
```

at `r=50`.  The ratio of the right side at `r+1` to that at `r` is at
most

```text
(22/40)(3r-1)(3r)(3r+1)
 r^(3r-5)/(r+1)^(3r-2)<1                           (6.11)

```

for `r>=50`; logarithmic differentiation shows the last expression is
decreasing.  The heavy union, proper-two-image, and constant contributions
are respectively bounded by

```text
r^4(9/r)^r,
(r^5/2)(2/r)^(3r-2),
r^(4-(3r-2)),                                       (6.12)
```

and their sum with (6.10) is below one at `r=50` and decreases.  This
proves the tail in (6.9), while the script verifies the exact finite
bridge.

Equation (6.9) means that the new operator bound closes the **early** raw
entropy inequality for this layer at high arity.  It is not a moment
theorem.

### 6.2 Why the late half is still open

The R-539 late exact-kernel estimate supplies the amplitude factor

```text
r^(-(s-1)/2).                                       (6.13)
```

Using only (2.13) at the full depth costs `N_d^(1/2)=r^(d/2)`.  The
resulting bound is

```text
P(d)r^((d-s+1)/2),                                  (6.14)
```

which does not decay uniformly for `s<=d`.  The lower bound (5.13) shows
that the missing improvement cannot be derived from proper slabs,
low-cell productness, and the one-cell cochannel identities alone.

A successful continuation would need an additional chronological
off-diagonal identity which either localizes the `N^(1/2)` cost strictly
outside the common suffix or cancels the global-line-twist sector.  Merely
renaming (2.13) as a Haagerup norm does not provide that identity.

---

## 7. Quantifier and objection audit

1. **Scalar versus centered.**  In (5.4) the common output is `chi(c)`,
   not the scalar one.  It has mean zero.  Formula (2.8) performs the
   scalar subtraction exactly for a general hierarchy.
2. **Only sign payloads.**  The upper theorem is for an arbitrary fixed
   finite bounded polarization.  The lower theorem needs only two fixed
   signs, so it is already a polarized arbitrary-payload obstruction.
3. **Pairwise versus full properness.**  Section 5 proves product law for
   every proper newest-slab family and every family of at most `r` cells.
4. **Adjoint cochannel.**  Equation (5.5) conditions on the complete
   target slab and averages the actual uniform constant flip; it is not
   inferred formally from the forward identity.
5. **Dense support implies growth.**  False.  Equation (4.3) is dense and
   uniformly bounded.  Growth in (5.11) comes from a different diagonal
   tensor geometry.
6. **One-time-pad stress is already worst.**  False.  Its adjacency norm
   is exactly one by (4.5).
7. **The `O(N)` Gram estimate is polynomial in depth.**  False:
   `N=r^d`.  The sharp centered synthesis amplitude is at least
   `N^(1/2)` in the static class.
8. **The early threshold proves the layer.**  False.  Equation (6.14)
   records the unclosed late quantifier for arbitrary separated address
   histories.
9. **Growing payload spans.**  The explicit factor `q` in (2.4) must be
   retained.  In Gaussian moment applications the polarization span is
   fixed before `d` tends to infinity; no uniform estimate over a
   depth-growing span is asserted.
10. **Off-diagonal provenance.**  The hierarchy in Section 5 is a static
    probability hierarchy, not a claimed one-`T` off-diagonal limit.  It
    rules out only arguments using the certified static identities.

The exact finite checks are in
`verify_r548_pair_bundle_operator.py`.  They verify the complete-graph
compression in (5.11), enumerate the finite top-level global-twist law,
check the diagonal pair tensor (5.7), test the rank-one dense block, and
reproduce (6.9) by exact integer arithmetic through the finite bridge.

Status: completed exact operator theorem and sharp static counterstress;
no new unrestricted moment degree and no multiple-mixing conclusion.
