# R-484: proper-face orthogonality of the one-cell posterior return

## 0. Outcome

Let `r=s+1>=3` and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y=(y_1,...,y_s),          (0.1)
```

be a proper-product off-diagonal cluster: every proper coordinate
marginal of `lambda` is product.  R-474 constructs, in one literal sum
grid, a row conditional-replica decoder and a transverse Banach--Saks
decoder at a distinct column anchor.  Their samples share one physical
cell.  This note computes exactly what that overlap can transmit.

For every bounded remote test `h`, its nonconstant response

```text
q(x)=int h(y)kappa_x(dy)-int h dmu^s                           (0.2)
```

is unchanged if `h-Eh` is replaced by its full product-space Hoeffding
projection

```text
f=Pi_top(h-Eh)=product_(j=1)^s(I-E_j)(h-Eh).                    (0.3)
```

Thus `E(f|y_J)=0` for every proper `J subsetneq[s]` and

```text
q(x)=int f(y)kappa_x(dy).                                      (0.4)
```

In a conditional star `Y^1,...,Y^N` over `x`, fix one block `b_0`, a
proper face `J subsetneq[s]`, and any bounded statistic
`Psi=Psi((Y_j^(b_0))_(j in J))`.  For every diagonal shift `v`, the row
empirical response

```text
R_(N,v)=N^(-1)sum_(b=1)^N
 f((T^vY_j^b)_(j=1)^s)                                        (0.5)
```

satisfies the exact identities

```text
E[q(T^vx)Psi]=0,
E[R_(N,v)Psi]=0,
E[(R_(N,v)-q(T^vx))Psi]=0.                                    (0.6)
```

Moreover

```text
||R_(N,v)-q(T^vx)||_2<=||f||_infinity/sqrt(N).                 (0.7)
```

Consequently, for every Lipschitz `Phi` and centered bounded `Psi`,

```text
|E[Phi(R_(N,v))Psi]|
 <=Lip(Phi)||Psi||_2||f||_infinity/sqrt(N).                    (0.8)
```

The transverse R-474 decoder at the column anchor `Y_j^(b_0)` is a
function of that single coordinate and its orbit.  It is therefore a
proper-face statistic in (0.6)--(0.8), even though one of its cells is
also used by the row decoder.  The shared cell has exactly zero linear
response, and every bounded continuous statistic of the hardened row
label becomes asymptotically independent of the whole column decoder.
The same statement holds for the sigma-algebra obtained by choosing an
arbitrary proper face in **every** replica block.  All roles may be present
globally; unless all `s` occur in one common block, the response remains
orthogonal.  Before full-top projection, the exact one-cell covariance is
`N^(-1)` times the singleton Hoeffding coefficient, which has zero kernel
response and is only lower-order noise.

There is also a distribution-free common-factor obstruction.  A row
empirical object is invariant under permuting replica blocks.  If it and a
statistic of one proper column face determine the same random variable,
swapping that block with an iid replica forces two iid copies of the column
variable to agree; hence the common variable is constant.  Approximate
`L2` agreement within `epsilon` forces variance at most `2epsilon^2`, with
an analogous finite-label collision bound.  This removes the continuity
hypothesis from the same-sample audit.

This is not a no-go for the theorem.  It identifies the exact threshold
of this circuit: a nonzero row return must use all `s` remote roles from
one conditional block.  That is the complete-face contraction isolated
in R-477.  A single cell, or indeed any proper face, cannot carry the
full-top response.  The result is an exact consequence of proper-product
privacy and needs no rectangular interchange, mixing rate, entropy, or
pointwise conditional-density representative.

## 1. Full-top reduction of every nonconstant kernel coordinate

For `J subset[s]`, let `E_J` denote conditional expectation onto the
coordinates in `J` under `mu^s`.  The product-space Hoeffding expansion is

```text
h-Eh=sum_(emptyset!=J subset[s])h_J,                            (1.1)
```

where `h_J` depends only on `y_J` and is centered in each of those roles.
The full component is `h_[s]=Pi_top(h-Eh)`.

### Proposition 1.1 (only the full remote face has a response)

For every proper nonempty `J subsetneq[s]`,

```text
int h_J(y_J)kappa_x(dy)=0                  for mu-a.e. x.       (1.2)
```

Consequently (0.4) holds with `f=h_[s]`.

#### Proof

The marginal of `lambda` on the coordinates `{0} union J` is
`mu tensor mu^J`, because it omits at least one of the `r=s+1` roles.
Hence for every bounded anchor test `a`,

```text
int a(x)h_J(y_J)dlambda
 =(int a dmu)(int h_J dmu^J)=0.                               (1.3)
```

Disintegrating (1.3) over `x` proves (1.2).  Sum the Hoeffding expansion.
QED.

The same argument proves the stronger privacy statement

```text
Law(x,(Y_j)_(j in J))=mu tensor mu^J,
J subsetneq[s].                                                 (1.4)
```

Thus every function of the anchor is independent, not merely orthogonal,
to every proper remote face.

## 2. Exact orthogonality inside one conditional star

Let the star law be

```text
mu(dx) product_(b=1)^N kappa_x(dy^b).                           (2.1)
```

Fix `b_0`, a proper `J subsetneq[s]`, and

```text
Psi=Psi((Y_j^(b_0))_(j in J)),        E Psi=0.                  (2.2)
```

The centering is only for notation; subtracting the mean handles the
general case.

### Theorem 2.1 (proper-face posterior orthogonality)

Equations (0.6)--(0.8) hold.  More generally, if (0.5) uses a different
diagonal shift `v_b` in every replica, the orthogonality identities still
hold term by term.  The variance statement must then be recentered at
`N^(-1)sum_bq(T^(v_b)x)`; it is not a bound around one common `q(T^vx)`.

#### Proof

First, (1.4) gives

```text
E[q(T^vx)Psi]=0.                                                (2.3)
```

For the summand `b=b_0`, integrate out `x`.  The complete remote marginal
of one block is `mu^s`.  The diagonal translate

```text
f_v(y)=f(T^vy_1,...,T^vy_s)                                    (2.4)
```

is still full-top: conditional expectation over any one translated role
is zero because `T` preserves `mu`.  Since `Psi` uses only the proper face
`J`,

```text
E[f_v(Y^(b_0))Psi]=0.                                          (2.5)
```

For `b!=b_0`, conditional independence of the star blocks over `x` gives

```text
E[f_v(Y^b)Psi]
 =E[q(T^vx) E(Psi|x)].                                         (2.6)
```

By (1.4), `E(Psi|x)=E Psi=0`.  Therefore every summand in (0.5) is
orthogonal to `Psi`, proving the middle equality in (0.6).  Combine it
with (2.3) to get the last equality.  Nothing in this proof requires the
shifts to agree across `b`.

Conditional on `x`, the summands in (0.5) are iid with conditional mean
`q(T^vx)`.  Their conditional variances are at most `||f||_infinity^2`,
which proves (0.7).  Finally write

```text
Phi(R_(N,v))=Phi(q(T^vx))
 +[Phi(R_(N,v))-Phi(q(T^vx))].                                  (2.7)
```

The first term is independent of the proper face by (1.4); Cauchy--Schwarz,
the Lipschitz bound, and (0.7) prove (0.8).  QED.

For bounded continuous `Phi`, approximate it uniformly on the compact
range of the bounded averages by Lipschitz functions.  Hence

```text
E[Phi(R_(N,v))Psi]->E Phi(q) E Psi.                             (2.8)
```

Finite-valued partitions of `q` follow by choosing threshold boundaries
with zero `q`-mass and approximating their indicators from above and
below.  Thus the conclusion is not confined to linear response tests.

The argument vectorizes without change.  For fixed full-top contractions
`f_1,...,f_L`, let `R_N=(R_N(f_t))_(t<=L)` and
`Theta(x)=(Qf_t(x))_(t<=L)`.  Then

```text
E||R_N-Theta(T^vx)||_2^2<=N^(-1)sum_t||f_t||_infinity^2,       (2.9)
```

`Theta(T^vx)` is independent of every proper face, and every Lipschitz
function of `R_N` satisfies the corresponding square-root bound.  Hence
the theorem applies directly to every finite coordinate approximation of
the directing-kernel label, not only to one scalar response.

### Theorem 2.2 (proper faces from arbitrarily many blocks)

For each `b<=N`, choose an arbitrary proper set `J_b subsetneq[s]` and put

```text
calF=vee_(b=1)^N sigma((Y_j^b)_(j in J_b)).                      (2.10)
```

Then `x` is independent of `calF`, and for every centered
`Psi in L2(calF)`,

```text
E[q(T^vx)Psi]=E[R_(N,v)Psi]=0.                                 (2.11)
```

Thus collecting all role labels across different replicas does not bypass
the theorem: a full set of `s` roles must occur inside at least one and the
same conditional block.

#### Proof

Conditional on `x`, the blocks are independent, while every selected
proper marginal of `kappa_x` is exactly `mu^(J_b)`, independently of `x`.
Therefore

```text
Law(x,((Y_j^b)_(j in J_b))_(b<=N))
 =mu tensor product_(b<=N)mu^(J_b),                              (2.12)
```

which gives the first identity in (2.11).  For the `b`th summand of
`R_(N,v)`, all selected faces from blocks `c!=b` factor off.  After `x` is
integrated, `Y^b` has law `mu^s`; its selected coordinates form the proper
face `J_b`, against which the full-top function `f_v` has conditional mean
zero.  Approximate `Psi` by finite products of bounded face tests and use
`L2` density.  This proves the second identity.  QED.

### Proposition 2.3 (the exact raw-test overlap term)

Let `h-Eh=sum_Jh_J` be the Hoeffding expansion before full-top
canonicalization.  Let `B=Y_(j_0)^(b_0)` and let `F(B)` be centered.  For
the raw empirical average

```text
R_N^h=N^(-1)sum_b h((T^vY_j^b)_(j<=s)),                         (2.13)
```

one has

```text
Cov(R_N^h,F(B))
 =N^(-1)<h_{ {j_0} } o T^v,F>_(L2(mu)).                        (2.14)
```

Indeed the blocks `b!=b_0` contribute zero because `B` is independent of
`x`; in block `b_0`, integration against the product remote marginal kills
every Hoeffding component except the singleton `{j_0}`.  Proposition 1.1
says that this singleton has zero nonconstant kernel response.  Therefore
the only raw shared-cell covariance is lower-order observation noise of
size `1/N`; (0.3) removes it exactly.

### Theorem 2.4 (replica symmetry forbids a common factor)

Assume `N>=2`, fix one proper face `J subsetneq[s]`, and put
`B_b=(Y_j^b)_(j in J)`.  Let

```text
R=F(Y^1,...,Y^N)                                                (2.15)
```

be invariant under every permutation of the replica blocks.  If a random
variable `Z` is measurable both as `Z=alpha(R)` and as `Z=g(B_1)`, then
`Z` is almost surely constant.

Quantitatively, if real square-integrable `U(R),g(B_1)` satisfy

```text
||U(R)-g(B_1)||_2<=epsilon,                                    (2.16)
```

then

```text
Var(g(B_1))<=2epsilon^2.                                       (2.17)
```

For finite-valued outputs, if

```text
P(U(R)!=g(B_1))<=epsilon,                                      (2.18)
```

and `p_z=P(g(B_1)=z)`, then

```text
1-sum_zp_z^2<=2epsilon,       max_zp_z>=1-2epsilon.             (2.19)
```

#### Proof

Swap blocks `1` and `2`.  The star law and `R` are invariant, so an exact
identity `alpha(R)=g(B_1)` also gives `alpha(R)=g(B_2)`.  But proper-face
privacy and conditional block independence give

```text
Law(B_1,B_2)=mu^J tensor mu^J.                                 (2.20)
```

Two iid copies of one variable can agree almost surely only when their law
is a point mass.

For (2.16), symmetry gives the same bound with `B_2`; hence
`||g(B_1)-g(B_2)||_2<=2epsilon`.  The square of the left side is
`2Var(g(B_1))`, proving (2.17).  In the finite case the union bound gives
`P(g(B_1)!=g(B_2))<=2epsilon`.  The left side equals
`1-sum_zp_z^2`, and `sum_zp_z^2<=max_zp_z`, which proves (2.19).  QED.

The empirical row decoder is block-symmetric.  Theorem 2.4 therefore
rules out not only Lipschitz correlations but every exact common factor,
including `N`-dependent discontinuous label decoders, between that row
object and a statistic of one intersecting column face.

## 3. Placement in the literal R-474 sum grid

Use the physical table

```text
t_(a,b;i,j)=p_i(m_a)+p_j(n_b).                                  (3.1)
```

Freeze the Banach--Saks `m` skeleton and take the ordered conditional
block star in the `n_b` direction.  Its abstract variables are

```text
x,
Y^b=(Y_1^b,...,Y_s^b),
T^(p_i(m_a))x,
T^(p_i(m_a))Y_j^b.                                              (3.2)
```

Fix a row anchor `A=T^(p_i(m_a))x` and a distinct column anchor
`B=Y_j^(b_0)`.  The row response sample at block `b` is

```text
f((T^(p_i(m_a))Y_l^b)_(l=1)^s),                                (3.3)
```

whereas the whole column decoder is

```text
C_(M,B)=M^(-1)sum_(a'=1)^M
 f((T^(p_k(m_(a')))B)_(k=1)^s).                                (3.4)
```

Equation (3.4) is a measurable function of the single proper-face
coordinate `B=Y_j^(b_0)`.  The samples (3.3) and (3.4) share exactly the
cell

```text
T^(p_i(m_a))Y_j^(b_0),                                         (3.5)
```

but Theorem 2.1 gives

```text
E[R_(N,p_i(m_a)) C_(M,B)]=0                                    (3.6)
```

when `C_(M,B)` is centered.  R-474 additionally gives

```text
R_(N,p_i(m_a)) ->q(A)             in L2 as N->infinity,
C_(M,B)          ->q(B)           in L2 along Banach--Saks M.   (3.7)
```

This is consistent with, and quantitatively explains,

```text
Law(A,B)=mu tensor mu.                                         (3.8)
```

The shared-cell presentation does not create an address channel between
the two labels.

In fact the failure of a same-sample identity is quantitative.  Take
`q` centered and nonzero, let `R_N` be (3.3) averaged over `b`, and retain
the column decoder `C_M` from (3.4).  Since (3.8) gives

```text
||q(A)-q(B)||_2=sqrt(2)||q||_2,                                (3.9)
```

the reverse triangle inequality and the two decoder bounds give

(Here `H_m(z)=f((T^(p_k(m))z)_(k=1)^s)`.)

```text
| ||R_N-C_M||_2-sqrt(2)||q||_2 |
 <=||f||_infinity/sqrt(N)
   +||M^(-1)sum_(a<=M)(H_(m_a)-q)||_2.                         (3.10)
```

Along the R-474 choices the right side tends to zero.  Thus the two
accurate empirical outputs remain a fixed positive `L2` distance apart;
their one common cell does not even make them asymptotically close.

If one collects column data from a set `J` of remote roles in the same
block, Theorem 2.1 continues to apply until `J=[s]`.  At `J=[s]`, equation
(1.4) is no longer available and the full block can carry the original
top interaction with the anchor.  Thus the exact threshold is

```text
proper remote face: exact privacy and zero return;
complete remote face: original r-coordinate obstruction may survive. (3.11)
```

This is the soft-response analogue of R-477's complete-face threshold for
hard common factors.

## 4. Hard/noisy parity audit

For signs with

```text
kappa_x(y)=2^(-s)[1+rho x product_(j=1)^s y_j],                 (4.1)
```

take

```text
f(y)=product_jy_j,          q(x)=rho x.                         (4.2)
```

For every proper `J`, the product of all roles is a fair centered sign
after conditioning on `y_J` under the remote product law.  Therefore
(0.6) holds term by term.  In particular a column decoder of `rho Y_j`
may use arbitrarily many orbit observations of the one share `Y_j`, but
it has zero covariance with the row parity sample in the one intersecting
block.  In the hard case `|rho|=1`, a complete remote block recovers `x`
exactly, while every proper face is independent of `x`.  Hence both the
soft and hard endpoints attain the threshold (3.11).

The symmetric finite parity grid of R-474 supplies the corresponding
shared-cell stress.  The calculation here uses the actual ordered star law
(2.1), so the zero-return conclusion is not merely an abstract static-code
objection.

### 4.1 A typed one-`T` algebraic stress

The following model separates the identities proved above from the one
missing provenance hypothesis.  Choose a prime `p` dividing `r=s+1` and
put

```text
X=Z_p times {0,1}^Z,
T(g,omega)=(g,shift(omega)).                                  (4.3)
```

Let the group coordinates under `lambda` be Haar on

```text
g_0+...+g_s=0 mod p,                                           (4.4)
```

and let all Bernoulli coordinates be independent.  Every proper marginal
of `lambda` is product and `lambda` is invariant under the diagonal `T`.
For the character `chi(g)=exp(2pi i g/p)`, set

```text
f(y_1,...,y_s)=product_(j=1)^s overline(chi(g_(y_j))),
q(x)=chi(g_x).                                                  (4.5)
```

Equation (4.4) gives `f(Y)=q(x)` in every conditional block.  On the other
hand, for arbitrary integer graph offsets `u_1,...,u_s`,

```text
f(T^(u_1)B,...,T^(u_s)B)
 =overline(chi(g_B))^s=chi(g_B)=q(B),                           (4.6)
```

because `s=-1 mod p`.  Thus both the row decoder and every transverse
one-generator graph decoder are exact; one may arrange their displayed
supports to share exactly one orbit cell, while `q(x)` and `q(B)` are iid
nonconstant characters.

This is not a counterexample and is not assigned off-diagonal origin from
the displayed `T`: the group coordinate is invariant, so `T` is not
mixing, and its graph rows do not converge to (4.4).  The model is a sharp
typed stress.  It satisfies positivity, proper-productness, diagonal
invariance, the ordered conditional block law, and the transverse
single-generator identities.  The missing datum is precisely common
off-diagonal origin from the same **mixing** generator.

## 5. Quantifier and strength audit

1. `h`, its finite Hoeffding approximation, `M`, and `N` are fixed before
   the physical graph rows are diagonalized.  No function changes inside
   a use of weak convergence.
2. The full-top projection is taken on the genuine remote marginal
   `mu^s`; Proposition 1.1 proves that it preserves the nonconstant kernel
   response.
3. Theorem 2.1 is an identity in the licensed ordered conditional-star
   law.  R-474 gives that law a literal separated one-`T` diagonal for
   every fixed finite circuit.
4. The column statistic may be any bounded measurable function of its
   one anchor share and all of that share's fixed orbit coordinates.  It
   is still a proper-face statistic in (2.2).
5. Passing from Lipschitz functions to a finite kernel-label partition
   uses fixed continuity thresholds.  It does not assert uniform recovery
   of an infinite sigma-algebra.
6. The remaining complete-face operation is a consequence of the desired
   multiple-mixing theorem but is not derived here.  R-477 shows in the
   hard case that physically duplicating a complete input face at two
   escaping outputs is already an order-descent-strength geometry.  Thus
   this branch has not reduced the target to a proved weaker lemma.
7. An independent audit verified the full-top reduction, common-shift
   identities, nonlinear `N^(-1/2)` bound, and literal R-474 placement.  It
   detected and corrected the different-shift wording, and supplied the
   multi-block strengthening (2.10)--(2.12) and raw covariance formula
   (2.14), the replica-symmetry common-factor theorem, and the typed
   one-generator stress (4.3)--(4.6).

Status: completed exact audit of the one-cell return in the positive
R-474 circuit.  Simultaneous distinct-anchor posterior accuracy is real,
but the only shared datum lies in a proper remote face and has exactly zero
full-top response.  A successful continuation must create a complete-face
return, or use structure beyond proper-face posterior information.
