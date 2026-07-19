# R-535 — Uniform synthesis for every load below `r-1`

## 0. Scope

Fix an arity-`r` marked proper-product physical hierarchy, `r>=4`, and
write `W_d=[r]^d`.  For a fixed integer

```text
2<=ell<=r-2,                                           (0.1)
```

consider products supported on `ell` distinct persistent cells.  The
purpose of this note is to remove the physical synthesis norm as an
obstruction for every such load, not only for the four-cell cases treated
in R-528.

The proof uses exactly two cell-correlation facts.

1. A centered correlation on fewer than `r` distinct persistent cells is
   zero.
2. By R-478 and R-528, a centered correlation on `k<=2r-4` distinct cells
   can be nonzero only when `k=r` and the cells form one complete
   coordinate-axis line.

The second statement combines the subcritical product law, the exact
`r`-cell axis-line theorem, and R-528's rerooting gap
`r<k<=2r-3`.

## 1. Scalar synthesis

For each `F in binom(W_d,ell)` and `u in F`, choose a bounded centered
payload `h_(F,u)` with `||h_(F,u)||_2<=1`, and put

```text
Y_F=product_(u in F) J_u h_(F,u).                     (1.1)
```

Since `ell<r`, the cells in `F` have product law and `||Y_F||_2<=1`.
Let

```text
K_(ell,d) delta_F=Y_F.                                (1.2)
```

The payloads may depend on `F`; this makes the conclusion directly usable
after finite polarization.

### Theorem 1.1 (depth-uniform low-load synthesis)

For every `d`,

```text
||K_(ell,d)||^2 <= 1+D_(r,ell) <= 1+3^ell,            (1.3)
```

where

```text
D_(r,ell)
 =sum_(0<=j<ell, 0<=e_j<=j, 2<=a_j<=ell)
      binom(ell,a_j)binom(a_j,e_j),                   (1.4)

e_j=r-2ell+2j,              a_j=r-ell+j.              (1.5)
```

In particular the norm is independent of the hierarchy depth and of the
number `r^d` of cells.

#### Proof

Let `G!=F`, set `j=|F intersect G|`, and expand at every shared cell

```text
conjugate(h_(F,u))h_(G,u)=c_u+k_u,    int k_u=0.      (1.6)
```

For a term indexed by `E subset F intersect G`, the distinct cells carrying
centered payloads are

```text
S_E=(F triangle G) union E,
|S_E|=2(ell-j)+|E|.                                  (1.7)
```

This cardinality is at most `2ell<=2r-4`.  The two cell-correlation facts
from Section 0 show that the term is zero unless

```text
2(ell-j)+|E|=r                                      (1.8)
```

and `S_E` is a complete `r`-point coordinate-axis line `L`.  Hence a
nonzero Gram entry requires at least one pair `(E,L)` with

```text
e=|E|=r-2ell+2j,
a=|F intersect L|=(ell-j)+e=r-ell+j.                 (1.9)
```

Notice that `a>=r-ell>=2`.  Thus a proposed subset
`A=F intersect L` determines at most one axis line: two distinct words lie
on at most one coordinate-axis line.  Once `A` and `E subset A` are fixed,
`G` is forced:

```text
G=(F setminus L) union E union (L setminus F).        (1.10)
```

Indeed `|L setminus F|=r-a=ell-j`, and (1.9) gives
`|G|=ell` and `F intersect G=(F setminus L) union E` of size `j`.
Consequently, for fixed `F` and `j`, the number of possible off-diagonal
neighbors is at most

```text
binom(ell,a_j)binom(a_j,e_j),                         (1.11)
```

with inadmissible values omitted.  Summing gives (1.4).  Equivalently, a
candidate is encoded by a pair `E subset A subset F`, so the coarser bound
`D_(r,ell)<=3^ell` follows.

The Gram matrix has diagonal entries at most one, every entry has modulus
at most one by Cauchy--Schwarz, and every row has at most `D_(r,ell)`
off-diagonal nonzero entries.  The same statement holds for columns because
the Gram matrix is Hermitian.  The Schur test yields

```text
||K_(ell,d)||^2=||K_(ell,d)^*K_(ell,d)||
                <=1+D_(r,ell).                       (1.12)
```

This proves the theorem.  QED.

## 2. Checks at the known endpoints

For `(r,ell)=(7,4)`, the only admissible value is

```text
j=1, e=1, a=4.                                      (2.1)
```

The formula gives four possible choices of `E` on the unique line
containing `F`, hence `D_(7,4)=4` and

```text
||K_(4,d)||^2<=5,                                    (2.2)
```

exactly the R-528 bound.

For `(r,ell)=(6,4)`, the admissible types are

```text
(j,e,a)=(1,0,3), (2,2,4).                            (2.3)
```

The general count gives a safe depth-uniform bound.  The sharper geometric
observation in R-528 says that the first type is a matching component and
the second a degree-six line component, giving the optimal support-Schur
bound seven.  No sharpness is needed here.

At `ell=2` or `3`, (1.3) is consistent with the earlier pair/triple
synthesis statements; it is deliberately a universal bound rather than
their sharper isometry classification.

## 3. Polarized and block form

On the algebraic tensor product of bounded centered one-cell functions set

```text
V_F(tensor_(u in F)h_u)=product_(u in F)J_uh_u.       (3.1)
```

Subcritical productness makes `V_F` an isometry from
`tensor_(u in F)H_0` into `L2(eta_d)`.  Pure-tensor matrix coefficients of
the cross block `V_F^*V_G` have exactly the expansion (1.6).  Hence the
same geometric argument proves that the whole block is zero outside the
support counted in (1.4).  Every surviving block is a contraction because
it is the product of two isometries, `V_F^*V_G`.  The operator-valued Schur
test therefore gives

```text
||[V_F^*V_G]_(F,G)||<=1+D_(r,ell).                   (3.2)
```

The scalar operator in (1.2), every finite polarization, and every
coefficient-valued incidence operator are compressions of this block
Gram operator.  Finite polarization changes only the fixed payload
normalization, never the depth dependence.  Thus every occurrence of a
persistent physical role of load `ell<=r-2` contributes a fixed constant,
rather than a power of `N=r^d`, to an incidence/Hilbert--Schmidt estimate.

## 4. Exact scope and next combinatorial problem

The theorem eliminates the physical Gram/synthesis issue for all critical
profiles whose largest distinct-cell load is at most `r-2`.  It does not,
by itself, prove the address-history estimate for arbitrary excess.  That
estimate must still sum the complete recurrent profile alphabet and the
early/late exact-kernel masks, as R-525/R-526 do at excess two.

The restriction `ell<=r-2` is structural.  For `ell=r-1`, a Gram term can
contain `2r-2` centered cells, and R-528 gives an explicit nonzero
two-axis-line parity word of exactly that size.  The one-line neighbor
classification above then no longer exhausts the support.  No bound at
load `r-1` or higher is claimed.

Status: completed and independently accepted in R-538.  This is a uniform
local synthesis theorem and not an all-moments or multiple-mixing
conclusion.
