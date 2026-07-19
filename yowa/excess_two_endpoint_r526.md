# R-526: excess-two closed loads above the first arity

## 0. Scope and statement

Fix a marked proper-product physical row of arity

```text
r>=8,
```

its literal ordered complete-grid hierarchy `(eta_d)`, and bounded centered
payloads.  Put

```text
W_d=[r]^d,                 N_d=r^d,                 n=2r+2.       (0.1)
```

Assume the already certified polarized Gaussian moment theorem through total
degree `2r+1` (R-516, R-520, and the audited cumulant reduction R-523).  At
degree `n`, the only no-singleton role loads are

```text
A=(4,2,...,2),             B=(3,3,2,...,2).          (0.2)
```

This note proves that every marked complete-role Wick interaction of type
`A` or `B` tends to zero.  Consequently all polarized physical Gaussian
moments extend through total degree `2r+2` for every `r>=8`.  The same
argument closes type `B` alone at `r=7`; type `A` there has an additional
eight-cell Gram sector and is not claimed.

The proof is the excess-one argument of R-520 with four changes, all made
explicit below.

1.  The four-cell synthesis has depth-uniform norm at most `sqrt(2)` at
    `r=8`, and exactly one at `r>=9`.
2.  Repeated-source patterns use the canonical injection theorem only
    through degree `2r+1`, which is already available.
3.  There are eleven active nonterminal fiber profiles.  Counting *all*
    maps with one of those profiles, without using any splitting
    restriction, gives a base strictly below the pair-target HS threshold
    `r^(2r)` for every `r>=8` (in fact already for `r=7`).
4.  In the common-suffix argument, there are at least `r-2>=6` pair roles
    from which to choose a subcritical target.

No type-A conclusion for `r<=7` is asserted here.  At those arities two
four-cell monomials can have a union larger than `r`, beyond the licensed
`r`-cell axis-line dichotomy, so the synthesis estimate in Section 2 is
not available.  Type B uses only pair and triple syntheses and therefore
does close at `r=7`.

---

## 1. Wick-to-distinct-cell reduction

For a centered real payload `h`, write `sigma^2=||h||_2^2`, `X_u=J_uh`,
and `S_d=N_d^(-1/2)sum_uX_u`.  Use the Gaussian Wick polynomials

```text
H_(2,d)=S_d^2-sigma^2,
H_(3,d)=S_d^3-3sigma^2S_d-E(S_d^3),
H_(4,d)=S_d^4-6sigma^2S_d^2+3sigma^4.                (1.1)
```

Constants in the last display are immaterial inside the complete-role
interaction.  Their polarized versions are obtained by the usual sum over
covariance contractions.

Let `H_(k,d)^[k]` denote the part in which the `k` occurrences occupy `k`
distinct cells.  Explicitly, on the diagonal,

```text
H_(2,d)^[2]=(2/N_d)sum_(F in binom(W_d,2)) product_(u in F)X_u,
H_(3,d)^[3]=(6/N_d^(3/2))sum_(F in binom(W_d,3)) product_(u in F)X_u,
H_(4,d)^[4]=(24/N_d^2)sum_(F in binom(W_d,4)) product_(u in F)X_u. (1.2)
```

### Lemma 1.1 (subcritical cell remainders)

For fixed bounded polarized payloads,

```text
||H_(2,d)-H_(2,d)^[2]||_2=O(N_d^(-1/2)),
||H_(3,d)-H_(3,d)^[3]||_2=O(N_d^(-1/2)),
||H_(4,d)-H_(4,d)^[4]||_2=O(N_d^(-1/2)).             (1.3)
```

#### Proof

Group the literal address expansion by its equality partition.  The
one-cell quadratic term is `N_d^(-1)sum_uJ_u(h^2-sigma^2)`.  The cubic
calculation is R-520 (1.2)--(1.6).  After the Gaussian contractions in
`H_(4,d)` are removed, apply the exact Hoeffding projection separately in
each used cell.  Every term outside `H_(4,d)^[4]` becomes a finite sum of
fully cell-degenerate kernels on at most three distinct cells.  For
example, replace `h^2` by `h^2-sigma^2`; its scalar pieces cancel against
`-6sigma^2S_d^2` or enter a lower-cell projection.  The leading three-cell
normalization is `N_d^-2` and there are `O(N_d^3)` address choices; the
two-cell terms have smaller norm.  The one-cell projection must retain the
skew term.  Writing `mu_3=E(h^3)` and `mu_4=E(h^4)`, its exact diagonal
form at a cell variable `X_u` is

```text
N_d^-2[(X_u^4-mu_4)-6sigma^2(X_u^2-sigma^2)
       +4(N_d-1)mu_3X_u].                           (1.3a)
```

Summing (1.3a) over `u` has `L2` norm `O(N_d^-1/2)`; this is the same
order as the three-cell remainder, not a smaller one.

In a squared norm, two such terms use at most six cells.  Since `6<r`,
proper-product cell law makes an inner product zero whenever a cell occurs
on only one side.  Thus only `O(N_d^3)` incidence matchings remain and the
three-cell squared norm is `O(N_d^-1)`.  The two-cell Hoeffding component
is smaller, while (1.3a) directly bounds the one-cell component by
`O(N_d^-1/2)`.  The same argument, multilinearly, proves (1.3).  QED.

Rerooting the complete-role interaction at a remainder role and using that
the remote marginal is a product gives

```text
|Delta(R_d,Z_(d,1),...,Z_(d,r-1))|
 <=||R_d||_2 product_i||Z_(d,i)||_2.                 (1.4)
```

All norms on the right are uniformly bounded by the moment theorem through
degree `2r+1`.  Hence it suffices to treat the fully distinct-cell forms

```text
Delta(H_4^[4],H_2^[2],...,H_2^[2])                  (type A),
Delta(H_3^[3],H_3^[3],H_2^[2],...,H_2^[2])          (type B).     (1.5)
```

---

## 2. Pair-target synthesis bounds

For `k=2,3,4`, let

```text
K_(k,d)delta_F=product_(u in F)J_uh_u,
F in binom(W_d,k),                                  (2.1)
```

where the displayed payload tensor is normalized and polarization is
allowed.  The pair synthesis is an isometry.  Since the union of two
triples has at most six cells, the triple synthesis is an isometry for
`r>=7`.

### Lemma 2.1 (four-cell Gram bound)

Uniformly in `d` and in normalized polarized payloads,

```text
||K_(4,d)||<=g_(4,r),

g_(4,8)=sqrt(2),        g_(4,r)=1  (r>=9).           (2.2)
```

#### Proof

Let `F!=G` be four-subsets.  If `|F union G|<r`, a cell of the symmetric
difference carries a single centered factor and proper cell productness
makes the Gram entry zero.

For `r=8`, only disjoint four-subsets can have union of size `r`; the
eight-cell dichotomy again restricts the union to an axis line.  Each
four-subset then has its unique complement, so the Gram is a direct sum of
`2 by 2` contraction blocks and has norm at most two.  For `r>=9`, every
union has fewer than `r` cells and distinct monomials are orthogonal.
Taking square roots proves (2.2).  QED.

In either load of (1.5), choose a target role carrying a pair.  For type A
there are `r-1` choices and the remote synthesis norm is at most `g_(4,r)`.
For type B there are `r-2` choices and both remote triple syntheses are
isometries.  The compressed cochannel therefore has

```text
||B_d||<=g_(4,r)       (A),          ||B_d||<=1       (B),
||B_d||_(S_2)^2<=C_r |binom(W_d,2)|=O_r(N_d^2).       (2.3)
```

Passing to ordered occurrences costs only the fixed factors

```text
sqrt(4! (2!)^(r-1))       and       sqrt((3!)^2(2!)^(r-2)).     (2.4)
```

For type B the pair/triple construction is also valid at `r=7`.  Thus the
pair-target Hilbert--Schmidt support threshold is

```text
r^(n-2)=r^(2r).                                      (2.5)
```

---

## 3. Repeated-source sectors

The occurrence set has `n=2r+2` elements.  Within each physical role its
two, three, or four occurrences are distinct.  For a fixed completed
incidence pattern let `v<n` be the number of source vertices and `t` the
number incident with all `r` physical roles.

### Lemma 3.1 (canonical injections through `2r+1`)

For every `k<=2r+1`, normalized injective sums of `k` centered bounded
complete-grid payloads are bounded uniformly in depth.

#### Proof

This is R-520 Lemma 3.1 with `2r` replaced by `2r+1`: the latter polarized
moment theorem is now available, Banach--Steinhaus makes it uniform for
moving bounded line payloads, and the same partition-lattice inversion has
residual exponent `p-(k+s)/2<=0`.  QED.

### Proposition 3.2 (every non-disjoint incidence pattern decays)

After normalization `N_d^(-n/2)`, every fixed pattern with `v<n` tends to
zero.

#### Proof

Center every vertex payload.  Non-full vertex means vanish at the licensed
outer row limit.  If `q` of the `t` full vertices are replaced by scalar
means, Lemma 3.1 bounds the unnormalized injection by

```text
O(N_d^((v+q)/2)).                                   (3.1)
```

If `t=0`, then `v<=n-1`, giving exponent at most `-1/2`.  If `t=1`, the
full vertex consumes `r` incidences, so `v<=r+3`; the worst exponent is

```text
(v+1-n)/2<=(2-r)/2<0.                               (3.2)
```

If `t=2`, the two full vertices consume `2r` incidences, so `v<=4`; the
worst exponent is

```text
(v+2-n)/2<=2-r<0.                                   (3.3)
```

Three full vertices are impossible.  QED.

Only the fully disjoint occurrence sector remains.

---

## 4. A complete raw active-alphabet bound

Once an inner suffix separates all occurrences, the R-506 small-fiber
lemma applies verbatim.  A surjective nonterminal digit either has no
singleton or has a fiber of size at least `r`.  A proper-image nonterminal
digit has every positive fiber of size at least `r`.  At total size
`n=2r+2`, the complete list is

```text
A=(4,2,...,2),
B=(3,3,2,...,2),

(r+3,1,...,1),
(r+2,2,1,...,1),
(r+1,3,1,...,1),
(r+1,2,2,1,...,1),
(r,4,1,...,1),
(r,3,2,1,...,1),
(r,2,2,2,1,...,1),

(r+2,r),
(r+1,r+1).                                         (4.1)
```

Every all-small surjection with a singleton is terminal: after deleting
constant letters, its next nonconstant successor is forced to be constant,
exactly as in R-506/R-520.  We now ignore every splitting and axis-line
restriction and count all maps having a profile in (4.1).

For a positive profile `lambda=(lambda_1,...,lambda_l)`, let `m_j(lambda)`
be the multiplicity of the part size `j`.  The number of maps with that
unordered positive-fiber profile is

```text
C_r(lambda)
 =(r)_l/[product_j m_j(lambda)!]
   (2r+2)!/[product_i lambda_i!].                    (4.2)
```

Let `L_r` be the sum of (4.2) over the eleven profiles in (4.1), plus the
`r` constant letters.  At `r=7`, exact integer arithmetic gives

```text
C_7(A)                         95351256000
C_7(B)                        381405024000
sum seven heavy profiles      171067216320
sum two proper profiles              750750
constant letters                         7
L_7                            647824247077
7^(2r)                         678223072849.         (4.3)
```

### Lemma 4.1 (strict alphabet gap for every `r>=7`)

```text
L_r<r^(2r).                                          (4.4)
```

#### Proof

Each summand in `L_r/r^(2r)` decreases strictly from `r` to `r+1` for
`r>=7`.  For reproducibility, put

```text
z_r=(r/(r+1))^(2r).                                 (4.5)
```

The consecutive ratios for `A` and `B` are respectively

```text
[(r+2)(2r+3)/(r(r+1))]z_r,
[(r+2)(2r+3)/((r-1)(r+1))]z_r.                      (4.6)
```

For the seven heavy profiles in the order displayed in (4.1), they are

```text
[2(r+2)(2r+3)/(r(r+1)(r+4))]z_r,
[2(r+2)(2r+3)/((r-1)(r+1)(r+3))]z_r,
[2(2r+3)/((r-1)(r+1))]z_r,
[2(2r+3)/((r-2)(r+1))]z_r,
[2(r+2)(2r+3)/((r-1)(r+1)^2)]z_r,
[2(r+2)(2r+3)/((r-2)(r+1)^2)]z_r,
[2(r+2)(2r+3)/((r-3)(r+1)^2)]z_r.                  (4.7)
```

For the two proper profiles they are

```text
[2(r+2)(2r+3)/((r-1)(r+3)(r+1)^2)]z_r,
[2(2r+3)/((r-1)(r+2)(r+1))]z_r.                    (4.8)
```

The constant-letter ratio is

```text
(r+1)^(-2)(r/(r+1))^(2r-1).                         (4.9)
```

All rational prefactors in (4.6)--(4.8) are bounded above, for `r>=7`,
by the second prefactor in (4.6), whose value at seven is `51/16` and
which decreases.  Also

```text
z_r<exp(-2r/(r+1))<=exp(-7/4)<16/51.                (4.10)
```

(The last strict rational inequality follows from the first six positive
terms of the exponential series.)  Hence every ratio is below one.
Equation (4.3) proves the base case and therefore (4.4).  QED.

Put

```text
delta_r=log(r^(2r)/L_r)>0.                          (4.11)
```

For an outer prefix of length `D`, the number of nonzero histories outside
a fixed already injective suffix is `O_r((D+1)L_r^D)`: recurrent digits use
(4.1), constants are already included in `L_r`, and a terminal-light digit
can occur at only one position after constant letters are suppressed.

---

## 5. Early and late first-separation bounds

Let the innermost `ell-1` suffix have equality partition `pi`, with

```text
v=|pi|=n-q<n.                                       (5.1)
```

The suffix has at most `r^(v(ell-1))` assignments and the separating digit
at most `r^n` assignments.  Cauchy--Schwarz with the pair-target budget
(2.3) and the language bound from Section 4 gives

```text
|D_(d,ell,pi)|
 <=C_r sqrt(d+1)
 exp{-1/2[delta_r d-(delta_r+log r)ell]}.            (5.2)
```

Indeed the squared support/normalization exponent before constants is

```text
(d-ell)log L_r+v ell log r-(n-2)d log r,             (5.3)
```

and the worst value is `v=n-1`.

For the late estimate, choose a pair target.  There are `r-1` such roles
in type A and `r-2` in type B.  If `c_a(pi)` counts partition blocks
crossing its target/remote cut, then

```text
sum_(a in pair roles)c_a(pi)<=q+t<=2q,              (5.4)
```

where `t<=q` is the number of nonsingleton blocks.  Since there are at
least `r-2>=6` pair roles in the main range, some target has

```text
c_a(pi)<=floor(2q/(r-2))<=q-1.                      (5.5)
```

For the isolated type-B statement at `r=7`, there are five pair roles and
the same argument gives `c_a(pi)<=floor(2q/5)<=q-1`.

In this fixed cut the normalized equality digit has exact trace norm

```text
r^(-n/2)r^((v-c_a)/2)r^(c_a)
 =r^(-(q-c_a)/2)<=r^(-1/2).                         (5.6)
```

The unrestricted outer digit costs one, the separator costs at most `r`,
and exact-kernel Möbius inversion costs at most `v!`.  Pairing once against
the completed ordered cochannel yields

```text
|D_(d,ell,pi)|<=C_r r v! r^(-(ell-1)/2).             (5.7)
```

No target realignment occurs inside this pairing.

Split at `ell=theta d`, where

```text
theta=delta_r/(delta_r+2log r).                      (5.8)
```

Summing (5.2) over the early part and (5.7) over the late part gives

```text
|D_d^disj|<=C_r sqrt(d+1)exp(-kappa_r d)->0,
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.         (5.9)
```

Together with Proposition 3.2 and Lemma 1.1 this proves decay of every
marked polarized interaction of type A and B.

---

## 6. Cumulant closure at degree `2r+2`

### Proposition 6.1 (singleton profiles at the excess-two layer)

Assume polarized moments through degree `2r+1`.  Every complete-role term
of total degree `2r+2` whose positive role-load profile has a singleton
tends to zero.

#### Proof

If every load is at most `r-1`, use R-446 Lemma 3.3.  Otherwise the heavy
load is one of `r,r+1,r+2,r+3`.  Away from it the possible excess profiles
over singletons are, respectively,

```text
(4), (3,2), (2,2,2);     (3), (2,2);     (2);     empty.          (6.1)
```

Take the exact canonical cell-Hoeffding decomposition of each non-heavy
nonlinear Wick polynomial.  Reroot temporarily at any singleton role.  If such a
component uses `k>=2` distinct cells, then for every fixed cell `w` its
projection `J_w^*` is exactly zero: when `w` is absent, the tested union
has at most `k+1<=5<r` cells and contains singleton centered factors; when
`w` is present, at least one of the other `k-1` centered cells remains.
Proper cell productness therefore kills the projection.  Hence every term
containing a higher-cell component in a non-heavy role is zero.

The one-cell parts of quadratic, cubic, and quartic Wick polynomials have
`L2` sizes

```text
O(N_d^(-1/2)),       O(N_d^-1),       O(N_d^(-1/2)).              (6.2)
```

The quartic value includes the skew-linear term (1.3a).  In every profile
in (6.1), the extracted scalar is bounded and is in fact at most
`O(N_d^(-1/2))` whenever a nonlinear non-heavy role is present.
More explicitly, each one-cell component is a finite sum of terms

```text
gamma_d A_[d]q_d,
```

with `gamma_d=O(N_d^(-1/2))` (or `O(N_d^-1)` in the cubic case), while
the bounded payloads `q_d` lie in a fixed finite-dimensional span of the
original payload powers.  For the quartic skew term one may take

```text
q_d=N_d^-1[(h^4-mu_4)-6sigma^2(h^2-sigma^2)]
    +4(1-N_d^-1)mu_3h.
```

Thus their complete-grid moments are uniformly bounded by the already
proved polarized moment theorem.  After this extraction every non-heavy
role is linear.  Reroot the original interaction at the heavy role and
apply the exact R-442 adjoint identity.
It supplies the additional factor

```text
beta_d=N_d^((2-r)/2).                               (6.3)
```

The remaining scalar product has at most `r+4` fixed complete-grid factors.
The least even
Hölder exponent at least `r+4` is at most `2r+1` for `r>=8`, so the assumed
moment range bounds it uniformly.  The `r+3` case has only remote
singletons and is the direct heavy-role adjoint estimate.  Every displayed
term is therefore `O(beta_d)` even before any favorable one-cell factor,
and tends to zero.  QED.

In the one-row cumulant identity, constant label maps contribute

```text
r^(1-(2r+2)/2) kappa_(2r+2,d)=r^(-r)kappa_(2r+2,d),                (6.4)
```

and proper nonconstant maps are zero.  Partition terms containing a
smaller complete-role block tend to zero by the moment theorem through
degree `2r+1`.  Proposition 6.1 removes every surjective profile with a
singleton.  Subtracting two from every remaining positive load leaves
total excess two, hence only A and B in (0.2).  Sections 1--5 make their
marked polarized defects tend to zero.  Iteration of the contraction
`|r^-r|<1`, followed by the moment--cumulant formula, proves:

To connect the Wick forms used in Sections 1--5 with the raw within-role
products appearing here, expand each raw product in the triangular Wick
basis.  Its leading term is the Wick polynomial of the same role load;
every other term has strictly smaller total degree, or is constant in a
role.  The former complete-role defects tend to zero by the moment theorem
through degree `2r+1`, and the latter vanish by proper-product marginals.
Hence the only degree-`2r+2` top terms left by this triangular expansion
are exactly the type-A and type-B Wick interactions already treated.

### Theorem 6.2

For every marked proper-product physical hierarchy of arity `r>=8`, all
joint complete-grid Gaussian moments hold through total degree `2r+2`.

---

## 7. Quantifier and circularity audit

1. `r`, the marked hierarchy, and all bounded payloads are fixed before
   depth tends to infinity.
2. The proof uses moments only through `2r+1` in the repeated-source and
   singleton ledgers; the desired degree is never assumed.
3. The target is always a physical pair role and is chosen once for each
   fixed suffix partition.  Constants depend on `r` and the payloads, not
   on depth or on a moving time tuple.
4. The four-cell Gram proof uses only subcritical productness and the
   exact `r`-cell axis-line dichotomy.  It is deliberately not applied at
   `r<=7`; at `r=7` a disjoint pair of four-sets has an unclassified
   eight-cell union.
5. The early alphabet bound counts a superset of every nonzero support;
   no cancellation, spectral-radius assertion, or computational
   approximation is used.
6. The late mask is a chronological Kronecker mask paired once against a
   completed cochannel; no row limits are exchanged.
7. Every signed-time configuration has already been encoded in the marked
   physical row upstream.  Only invertibility and commutativity of powers
   are used there.
8. Theorem 6.2 is a fixed additional moment range, not an all-orders proof
   and not an origin-sensitive response theorem.

## 8. Registered conclusion

Completed and independently audited.  The two excess-two closed loads
`(4,2,...,2)` and `(3,3,2,...,2)` vanish for every marked physical arity
`r>=8`; hence joint Gaussian moments advance through degree `2r+2` in that
range.  The type-B form also vanishes at `r=7`.  The proof is quantitative
and handles arbitrary pairwise-separated times already represented by the
physical hierarchy, but it does not by
itself resolve the global multiple-mixing conjecture.
