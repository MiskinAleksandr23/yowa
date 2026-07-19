# R-469: the minimal cyclic diamond, hard-factor compression, and the forbidden split corner

## 0. Scope and exact outcome

Let `r=s+1>=3`, let `I={0,...,s}`, normalize `p_0(m)=0`, and suppose

```text
lambda_m
 =Law((T^(p_i(m))x)_(i in I)) ->lambda,              (0.1)

min_(i!=j)|p_i(m)-p_j(m)|->infinity,                 (0.2)
```

where every proper marginal of `lambda` is product.  Relabel the roles so
that role `0` is the output role.  Assume the hard common-factor relation

```text
d(X_0)=H((X_i)_(i!=0))                  lambda-a.s.  (0.3)
```

for a nontrivial standard factor `d:X->Z`.

R-465 proved that fresh positive replica/reroot trees cannot return this
factor to another physical cell.  This note analyzes only the first new
cyclic locus: use one complete bad-row scale at two anchors, thereby
forming a `2 by r` slab containing literal four-cell diamonds, and then
complete it to the full `r by r` sum square.

The exact conclusions are as follows.

1. For two anchor roles `a!=b`, after a common translation the literal
   `2 by r` time table is

   ```text
                    first anchor        second anchor
   role i           p_i(m)              p_i(m)+d_n,
   d_n=p_b(n)-p_a(n).                                  (0.4)
   ```

   Every pair of roles `i!=j` gives a commuting diamond.  Each of the two
   ordered limits has an ordinary diagonal realization by powers of the
   same `T`, with all `2r` cell times pairwise separated.
2. The two ordered limits are different objects.  If
   `S=T^(times r)` on `(X^r,lambda)` and

   ```text
   V=WOT-lim_n U_S^(d_n),                             (0.5)
   ```

   the order `m` first, then `n`, gives the self-joining represented by
   `V`.  The reverse order gives `lambda tensor lambda`.  Equating them is
   exactly

   ```text
   V=Theta_lambda,                                    (0.6)
   ```

   the two-complete-slab limit interchange isolated in R-437.  The finite
   commutativity of the diamond does not prove (0.6).
3. The hard factor is not carried by the unresolved part of `V`.  With

   ```text
   (J phi)(z)=phi(d(z_0))
             =phi(H(z_1,...,z_s))       in L2(lambda), (0.7)
   ```

   twofold mixing of the factor of `T` gives the exact compression

   ```text
   VJ=Theta_lambda J.                                 (0.8)
   ```

   In kernel form, the hard secret in the second complete column is
   independent of the entire first complete column.  Thus the minimal
   cyclic slab cannot force a hard-factor equality at two distinct cells.
4. The full ordered `r by r` grid does give the hard identity

   ```text
   H(column-completion vector)
      =H(row-completion vector)=d(the shared corner). (0.9)
   ```

   This is a full-arity relation at one physical corner, not a return
   between two cells.  Splitting the shared corner into two conditionally
   completed outputs is a positive abstract coupling, but it is not an
   ordinary separated off-diagonal construction.  If it were, (0.9) would
   contradict twofold mixing immediately.
5. On the synchronized diagonal `n=m`, the labeled table is not separated:

   ```text
   p_b(m)+p_a(m)=p_a(m)+p_b(m).                       (0.10)
   ```

   After identifying that common cell, further additive collisions remain
   uncontrolled by (0.2), and the common-scale law is not determined by
   the row limit.  Identifying it with either ordered law is another form
   of the forbidden interchange.
6. The XOR tensor grid realizes the audit sharply.  Every line is the hard
   parity joining and all path identities hold, yet two complete columns
   are independent and every two distinct cells are independent.  The two
   evaluations of the corner agree only because they are the same cell.
   Duplicating that corner creates an equality pair and thereby destroys
   separated one-`T` provenance.

Hence the first cycle is genuine one-orbit information, but it does not
close the hard sector.  The exact missing operation is a **separated split
of the common corner**, or equivalently a physical full-face conditional
replica.  Neither finite commutativity, the two ordered grids, nor the hard
decoder supplies that operation.

---

## 1. The literal two-anchor slab

Choose distinct outer roles `a,b in I` and put

```text
d_n=p_b(n)-p_a(n),             |d_n|->infinity.      (1.1)
```

Subtract the common time `p_a(n)`.  For `i in I`, define

```text
t_(i,0)(m,n)=p_i(m),
t_(i,1)(m,n)=p_i(m)+d_n.                             (1.2)
```

The complete table is

```text
             column 0                   column 1

role 0       0                          d_n
role 1       p_1(m)                     p_1(m)+d_n
  ...        ...                        ...
role s       p_s(m)                     p_s(m)+d_n.  (1.3)
```

For every `i!=j`, its four indicated cells obey

```text
t_(i,1)-t_(i,0)=d_n=t_(j,1)-t_(j,0),

t_(j,0)-t_(i,0)=p_j(m)-p_i(m)
                =t_(j,1)-t_(i,1).                   (1.4)
```

Thus the two paths around the rectangle have the same total time
increment.  No probability statement is used in (1.4); it is the literal
commutativity of powers of one `T`.

Let `S=T^(times r)` on `X^I`, and write

```text
G_mx=(T^(p_i(m))x)_(i in I).                         (1.5)
```

The law of the two complete columns is exactly

```text
Gamma_(m,n)
 =Law(G_mx,S^(d_n)G_mx)
 =(id,S^(d_n))_*lambda_m.                            (1.6)
```

Equation (1.6) is the complete provenance tag for the minimal cycle.

### Proposition 1.1 (ordinary separated diagonals for both orders)

Every cluster point of either iterated limit of `Gamma_(m,n)` has an
ordinary diagonal realization

```text
Gamma_(m_k,n_k)->Gamma,                              (1.7)
```

such that

```text
min_((i,c)!=(j,e))
 |t_(i,c)(m_k,n_k)-t_(j,e)(m_k,n_k)|->infinity.      (1.8)
```

#### Proof

Consider first the order `m->infinity` with `n` fixed, followed by
`n->infinity`.  Choose `n_k` far enough along the selected outer cluster
so that `|d_(n_k)|>k`.  With this `n_k` fixed, choose `m_k` late enough for
the first `k` determining rectangle tests and impose

```text
|p_i(m_k)-p_j(m_k)|>k,
|p_i(m_k)-p_j(m_k)+/-d_(n_k)|>k                     (1.9)
```

for all `i!=j`.  These finitely many inequalities are possible because
every row difference in (0.2) escapes after subtraction of the now fixed
integer `+/-d_(n_k)`.  Equations (1.1) and (1.9) give (1.8).

For the reverse order, first choose the outer `m_k` with all internal row
gaps greater than `k`, then choose `n_k` far enough for the inner mixing
limit and all cross differences.  The same finite diagonal argument on a
countable determining algebra proves (1.7).  No Cesaro or density
selection is used.  QED.

Thus the ordered cyclic law itself is not provenance-defective.  The
defect appears only if one declares the two orders equal.

---

## 2. Both ordered limits and the Markov operator equation

For bounded rectangle functions `F,G` on `X^I`, (1.6) gives

```text
int F(z)G(w)dGamma_(m,n)
 =int F(z)G(S^(d_n)z)dlambda_m(z).                   (2.1)
```

### Theorem 2.1 (exact two-order normal form)

After passing to an outer subsequence so that the indicated WOT limit
exists,

```text
lim_n lim_m Gamma_(m,n)=zeta_V,                      (2.2)

int F(z)G(w)dzeta_V=<F,VG>_(L2(lambda)),             (2.3)

V=WOT-lim_n U_S^(d_n).                               (2.4)
```

The reverse order is

```text
lim_m lim_n Gamma_(m,n)=lambda tensor lambda.        (2.5)
```

#### Proof

Fix `n`.  The power `S^(d_n)` is fixed.  Therefore (0.1) applied to the
fixed rectangle

```text
z |->F(z)G(S^(d_n)z)                                (2.6)
```

gives

```text
lim_m (2.1)=int F(z)G(S^(d_n)z)dlambda(z).           (2.7)
```

Weak compactness of the unit ball of operators gives a WOT cluster point
`V` of `U_S^(d_n)`, proving (2.2)--(2.4).

For the reverse order fix `m` and put

```text
f_m(x)=F(G_mx),             g_m(x)=G(G_mx).          (2.8)
```

These are now two fixed bounded observables of the original system.  Since
`|d_n|->infinity`, twofold mixing gives

```text
lim_n int f_m(x)g_m(T^(d_n)x)dmu
 =int f_m dmu int g_m dmu
 =lambda_m(F)lambda_m(G).                            (2.9)
```

Sending `m` to infinity proves (2.5).  Rectangle density completes both
measure identities.  QED.

The operator `V` is Markov: it is positive, `V1=V^*1=1`, is contractive on
`L2(lambda)`, and commutes with `U_S`.  Disintegrate its joining as

```text
zeta_V(dz,dw)=lambda(dz)M_z(dw).                     (2.10)
```

Then

```text
(VG)(z)=int G(w)M_z(dw).                             (2.11)
```

Let `Theta_lambda G=lambda(G)1`.  Equations (2.2)--(2.5) commute on all
rectangle tests if and only if

```text
V=Theta_lambda,

equivalently M_z=lambda for lambda-a.e. z.           (2.12)
```

This is precisely the `A={a,b}` complete-slab criterion of R-437: it is
mixing of the diagonal cluster system `(X^r,lambda,S)` along `d_n`.
Proper coordinate marginals of `lambda` do not prove it.  Grouping a
complete column as one observable only hides the moving `r`-cell test and
does not reduce its arity.

---

## 3. The hard factor is annihilated by the minimal cycle

Diagonal invariance of `lambda` and (0.3) give an invertible
measure-preserving factor `(Z,nu,R)` such that

```text
d(Tx)=R d(x),

H(Ty_1,...,Ty_s)=R H(y_1,...,y_s).                   (3.1)
```

The factor `R` is mixing because it is a factor of the mixing system `T`.
Define the isometry

```text
J:L2(nu)->L2(lambda),
(Jphi)(z)=phi(d(z_0)).                                (3.2)
```

The hard relation supplies the second representative

```text
(Jphi)(z)=phi(H(z_1,...,z_s))        lambda-a.s.     (3.3)
```

### Theorem 3.1 (exact hard-sector compression)

For every WOT limit `V` in (2.4),

```text
VJ=Theta_lambda J,
V^*J=Theta_lambda J.                                 (3.4)
```

Equivalently, for every `phi in L2(nu)`,

```text
int phi(d(w_0))M_z(dw)=int phi dnu       lambda-a.e. z. (3.5)
```

The same formula holds with `d(w_0)` replaced by
`H(w_1,...,w_s)`.

#### Proof

For every integer `k`, equivariance gives

```text
U_S^k J=J U_R^k.                                     (3.6)
```

As `|d_n|->infinity`, mixing of `R` gives

```text
U_R^(d_n)phi -> (int phi dnu)1        weakly in L2(nu). (3.7)
```

Apply the isometry `J` and take the WOT limit to obtain the first equation
in (3.4).  Apply the same argument to `-d_n` for the adjoints.  Formula
(3.5) is (3.4) written using (2.10)--(2.11), and (3.3) gives the decoder
version.  QED.

### Corollary 3.2 (no hard return across the two columns)

Let `b:Z->A` be a nonconstant finite quotient and write
`pi=b_*nu`.  Under `zeta_V`,

```text
Law(bd(z_0),bd(w_0))=pi tensor pi,

P(bd(z_0)=bd(w_0))=sum_(c in A)pi(c)^2<1.            (3.8)
```

More strongly, `bd(w_0)` is independent of the entire first complete
column `z`.  Hence it cannot equal any measurable function of `z` almost
surely unless it is constant.

#### Proof

Use (3.5) for the finitely many indicators of the atoms of `b`.  If
`bd(w_0)=Psi(z)` almost surely, then its conditional law given `z` is both
the fixed nondegenerate law `pi` and the point mass at `Psi(z)`, a
contradiction.  QED.

Thus any unresolved top-sector part `V-Theta_lambda` is orthogonal to the
one-cell hard factor and to its complete-arm decoder representative.  The
minimal cycle may retain a higher synergy of two complete columns, but it
does not transport the attained secret.

---

## 4. The full hard square and its two positive kernel compositions

The two-column slab is the first geometric cycle.  It contains no complete
transverse hard row: a horizontal line has only two cells.  To apply the
hard relation in both directions one needs the full square

```text
Z_(ij)^(m,n)=T^(p_i(m)+p_j(n))x,       i,j in I.     (4.1)
```

Let `J_0=I\{0}`.  Disintegrate `lambda` over its input block:

```text
lambda(dy_(J_0),dz)=mu^s(dy)K_y(dz).                 (4.2)
```

Hardness is exactly

```text
K_y{z:d(z)=H(y)}=1             for mu^s-a.e. y.     (4.3)
```

For a core matrix `A=(A_ij)_(i,j in J_0)`, define the two fresh positive
two-level kernels

```text
K_col^(2)(A,dz)
 =int [product_(j in J_0)K_(A_(*,j))(dC_j)] K_C(dz), (4.4)

K_row^(2)(A,dz)
 =int [product_(i in J_0)K_(A_(i,*))(dR_i)] K_R(dz). (4.5)
```

Every factor in (4.4)--(4.5) is a probability kernel; no signed map or
formal inverse is present.

### Proposition 4.1 (what the two ordered full grids really realize)

One ordered grid has the marginal law

```text
mu^(s^2)(dA)
 [product_j K_(A_(*,j))(dC_j)]K_C(dz),               (4.6)
```

and the reverse ordered grid has the transposed law

```text
mu^(s^2)(dA)
 [product_i K_(A_(i,*))(dR_i)]K_R(dz).               (4.7)
```

Both have ordinary one-`T` diagonals with all `r^2` cell times separated.
What is not proved is the fresh stochastic medial equation

```text
K_col^(2)(A,.)=K_row^(2)(A,.)
                  for mu^(s^2)-a.e. A.              (4.8)
```

#### Proof

Take the inner limit in the column-role index.  With the outer scale fixed,
the finite grid has the representation

```text
Z_ij=T^(p_i(m))Y_j,             (Y_j)_(j in I)~lambda. (4.9)
```

The input roles `(Y_j)_(j in J_0)` are iid with law `mu`.  Hence the
`s` complete columns indexed by `J_0` are independent.  In the outer limit
each has law `lambda`; disintegrating their role-`0` entries over the core
columns gives the product of kernels in (4.6).  In (4.9), the corner
`Y_0` has conditional law `K_(Y_(J_0))`, which is the final `K_C` in (4.6).
Finite rectangular approximation of the fixed kernel tests passes this
identity to the limit.  Transposing the order gives (4.7).

For an ordinary diagonal, first fix the outer row far enough and then take
the inner row so late that all differences

```text
[p_i(m)-p_k(m)]+[p_j(n)-p_l(n)]                     (4.10)
```

are large unless `(i,j)=(k,l)`.  If `j!=l`, the second bracket escapes the
now fixed first bracket; if `j=l`, outer row separation applies.  A
determining-class diagonal gives the ordered law.  The reverse order is
identical.

Equation (4.8) would follow from exchanging the two complete grid limits.
That exchange is not licensed.  Already the marginal on any two complete
columns is the R-437 operator problem (2.12).  Thus finite path
commutativity does not turn (4.6) into (4.7).  QED.

The hard pushforwards of (4.4)--(4.5) are explicit:

```text
(d_*K_col^(2))(A,B)
 =int product_j K_(A_(*,j))(dC_j) 1_B(H(C)),         (4.11)

(d_*K_row^(2))(A,B)
 =int product_i K_(A_(i,*))(dR_i) 1_B(H(R)).         (4.12)
```

They need not be point masses.  Although each intermediate factor value
is fixed,

```text
d(C_j)=H(A_(*,j)),
d(R_i)=H(A_(i,*)),                                   (4.13)
```

the outer decoder `H(C_1,...,C_s)` may depend on information in the full
states `C_j` which is not contained in their individual `d`-values.  Thus
hard recovery is not automatically closed under a second composition.

An additional factor-closure hypothesis

```text
H(y_1,...,y_s)=h(d(y_1),...,d(y_s))                  (4.14)
```

would make (4.11)--(4.12) deterministic and reduce the square to the
medial identity for `h`.  Nothing in an arbitrary hard common factor
supplies (4.14).

---

## 5. The one shared corner and the forbidden positive split

Let `eta` be either honest ordered full-grid law.  Denote its iid open core
by `A`, its role-`0` column completions by

```text
C_j=Z_(0,j),              j in J_0,                  (5.1)
```

its role-`0` row completions by

```text
R_i=Z_(i,0),              i in J_0,                  (5.2)
```

and its common corner by `Z=Z_(0,0)`.  Every row and every column has law
`lambda`.  Therefore, simultaneously,

```text
d(Z)=H(C_1,...,C_s)=H(R_1,...,R_s)       eta-a.s.   (5.3)
```

Equation (5.3) is genuine cyclic one-orbit information.  It is also an
identity at one physical time: both paths end at the cell `(0,0)`.

### Proposition 5.1 (positive corner splitting is abstract but not physical)

Let `beta` be the `(A,C,R)` marginal of `eta`.  Define a positive split law

```text
beta(dA,dC,dR) K_C(dZ_col) K_R(dZ_row).              (5.4)
```

Then

```text
d(Z_col)=d(Z_row)                         a.s.       (5.5)
```

Both output marginals are `mu`.  Nevertheless, if `d` is nontrivial,
(5.4) cannot be an ordinary off-diagonal limit in which the two output
labels are assigned integer times whose difference escapes.

#### Proof

By (4.3), the two factor values in (5.4) are respectively `H(C)` and
`H(R)`.  Their equality is (5.3), which remains true after the actual
corner is marginalized.  Each complete row input vector has marginal
`mu^s`, so integrating its kernel in (4.2) gives output marginal `mu`.

Choose a nonconstant finite quotient `b o d` with law `pi`.  Equation
(5.5) makes the two quotient values equal with probability one.  If their
time difference escaped in an ordinary one-`T` realization, twofold
mixing would instead make that probability tend to

```text
sum_c pi(c)^2<1.                                     (5.6)
```

This is impossible.  QED.

Thus (5.4) pinpoints, rather than solves, the desired return.  Physical
conditional replication is licensed over one old anchor cell and adds a
fresh complete arm.  Formula (5.4) instead holds `s=r-1` old input cells
fixed and adds a second output to them; geometrically the new hyperedge
meets the old complex in `r-1` vertices.  No fresh-row ordered limit has
that geometry.  At finite sum-grid stages the only licensed completion is
the already shared corner.

Equating the two grid orders, or claiming that (5.4) has separated
one-`T` origin, is exactly the new theorem-strength step.  The former
contains the R-437 interchange (2.12); the latter would directly contradict
mixing and therefore cannot be obtained without first disproving the
hypothetical hard cluster.

---

## 6. Synchronized common scale is not a separated repair

Set `n=m` in the original unshifted two-anchor table:

```text
u_(i,0)(m)=p_i(m)+p_a(m),
u_(i,1)(m)=p_i(m)+p_b(m).                            (6.1)
```

Two distinct labels collide identically:

```text
u_(b,0)(m)=p_b(m)+p_a(m)
           =p_a(m)+p_b(m)=u_(a,1)(m).                (6.2)
```

Thus the synchronized labeled cycle never satisfies pairwise separation.
After identifying the collision, (0.2) still gives no lower bound for

```text
|p_i(m)+p_c(m)-p_j(m)-p_e(m)|                       (6.3)
```

when both pairs vary; further additive resonances may occur.

Compactness can extract a law of the identified common-scale diagram, but
the row convergence (0.1) does not evaluate it.  Grouping its tests creates
observables which move with the same `m`.  It is neither the `m`-then-`n`
law nor the `n`-then-`m` law without a uniform rectangular theorem.

Consequently synchronized reuse offers exactly two alternatives:

1. retain both path labels, in which case they are one physical cell and
   no two-time return exists;
2. separate the labels into two cells, in which case the pointwise path
   equality is lost and Proposition 5.1 has no physical realization.

---

## 7. XOR tensor-grid stress

Let `X=F_2` with uniform measure and

```text
lambda=Haar W,
W={x in F_2^r:sum_(i in I)x_i=0}.                    (7.1)
```

Take `d` to be the identity and

```text
H((x_i)_(i!=0))=sum_(i!=0)x_i.                       (7.2)
```

This is a hard common factor in every orientation.  The output kernel in
(4.2) is the point mass

```text
K_y=delta_(sum_i y_i).                               (7.3)
```

Hence both positive composites are the same deterministic kernel:

```text
K_col^(2)(A,.)=K_row^(2)(A,.)
 =delta_(sum_(i,j)A_ij).                             (7.4)
```

Now put Haar measure on the tensor code

```text
W tensor W subset F_2^(I times I).                   (7.5)
```

It is exactly the space of arrays having even parity on every row and
every column.  Its `J_0 times J_0` core is iid and uniquely completes the
boundary.  All path and row/column identities, including (5.3), hold
pointwise.

### Proposition 7.1 (the cycle retains no pair return)

Under Haar `W tensor W`:

1. any two complete distinct columns are independent with law
   `lambda tensor lambda`;
2. every two distinct cells are iid fair;
3. replacing the one corner by two labels both equal to (7.4) creates a
   nonproduct equality pair and cannot have separated one-`T` origin.

#### Proof

Restriction of `W` to any two coordinates is onto because `r>=3`.
Tensoring the restriction in the column factor gives the surjection

```text
W tensor W -> W direct_sum W.                        (7.6)
```

Haar pushforward proves item 1.  More generally, the tensor-code point
interpolation argument gives an onto restriction to every set of fewer
than `r` cells; item 2 is its two-cell case.  In the split construction the
two new bits both equal the total core parity in (7.4), so they agree
almost surely.  Twofold mixing excludes such a pair at escaping times,
exactly as in Proposition 5.1.  QED.

The XOR model therefore passes even the strongest algebraic version of the
kernel equation (4.8).  What prevents a contradiction is not lack of
mediality: it is that the two evaluations occupy one corner.  The forbidden
operation is turning that one cell into two separated cells while keeping
its two evaluations equal.

---

## 8. Quantifier and provenance audit

1. **Literal times.**  Equations (1.2), (4.1), and (6.1) list every cell.
   All signs of the integers are allowed.
2. **Pairwise separation.**  Every ordered two-scale law has an ordinary
   separated diagonal.  The synchronized same-scale labeled law does not.
3. **Both limits.**  The chronological cycle is `zeta_V`; the reverse is
   product.  They are not silently equated.
4. **Exact operator gap.**  `V=Theta_lambda` is the R-437 complete-slab
   interchange, not a consequence of finite commutativity.
5. **Hard compression.**  `VJ=Theta J` is proved from ordinary twofold
   mixing of the factor and does not assume mixing of the diagonal cluster
   system.
6. **Kernel composition.**  The positive kernels (4.4)--(4.5) are the two
   ordered core-to-corner marginals.  Equality (4.8), fresh independence
   of all boundary noises, and a separated split corner are distinct extra
   assertions.
7. **No derived value is promoted to a cell.**  The general hard decoder
   need not factor through the individual `d`-values of its inputs.
8. **XOR provenance.**  The tensor grid is an exact finite stress, not a
   claimed counterexample for a mixing `Z`-automorphism.  Its split-corner
   extension is explicitly ruled out by twofold mixing.
9. **Full assertion not claimed.**  The minimal cyclic route is closed
   negatively: it supplies a shared full-arity corner relation but no
   equality at two escaping physical times.

**R-469 status.**  Completed literal time table, both ordered limits,
Markov/operator equation, hard-sector compression, full-square kernel
audit, synchronized-collision audit, and XOR stress.  No unrestricted
order descent is claimed.
