# R-521: Gaussian response measurability and the canonical rematching defect

## 0. Scope and verdict

Fix

```text
r=s+1>=5,             W_d=[r]^d,             N=r^d.             (0.1)
```

Let `(eta_d)` be the literal ordered same-row hierarchy of R-438/R-446,
and work on the product of its `s` remote-role copies.  For a bounded
Hoeffding-top payload `y`, write

```text
F_d=B_[d]y,                 G_d=D_[d]y.                        (0.2)
```

The first statistic keeps one common word in all remote roles; the second
rematches the word independently in the roles.  R-516, together with the
lower-incidence removal of R-478, closes the last degree-`2r` cumulant
coefficient `K_d`.  This report tests whether that new fact can make `F_d`
measurable from the individual remote-role Gaussian fields, or make the
canonical R-405 Hilbert rematcher positive or multiplicative on the
response algebra.

The answer is negative, for exact reasons stronger than a comparison of
fourth moments.

1. On the certified persistent-word sector, the depth-`d` R-405 rematcher
   is the norm-one partial isometry

   ```text
   V_[d]=sum_(w in W_d)M_wL_w^*,
   L_w=J_w^(tensor s),
   M_w=J_w tensor A_[d]^(tensor(s-1)).                         (0.3)
   ```

   It satisfies `V_[d]B_[d]=D_[d]` exactly.

2. Its action on a product of two common responses is also exact.  If
   `Pi_top` is the remote-role Hoeffding-top projection, then

   ```text
   V_[d]((B_[d]y)(B_[d]z))
       =N^(-1/2)D_[d]Pi_top(yz).                              (0.4)
   ```

   After adjoining constants by

   ```text
   Vhat_[d]g=(integral g)1+V_[d](g-integral g),                (0.5)
   ```

   the bilinear multiplication defect is

   ```text
   M_d(y,z)
    =<y,z>1+N^(-1/2)D_[d]Pi_top(yz)
       -(D_[d]y)(D_[d]z).                                    (0.6)
   ```

3. In particular, for `sigma^2=||y||_2^2`, the Kadison square defect is

   ```text
   J_d(y)=sigma^2 1+N^(-1/2)D_[d]Pi_top(y^2)
                   -(D_[d]y)^2.                              (0.7)
   ```

   It has integral zero, while the physical fourth law gives

   ```text
   ||J_d(y)||_2^2 -> E Z_y^4-sigma^4>0.                       (0.8)
   ```

   Thus `Vhat_[d]` is not asymptotically multiplicative.  For bounded
   finite-tensor payloads, the now-certified moments through `2r` give a
   uniform `L^r` bound on `J_d`; interpolation then forces

   ```text
   liminf_d||(J_d(y))_-||_2>0.                                (0.9)
   ```

   Consequently no state-preserving positive-unital comparison can
   approximate `Vhat_[d]` simultaneously on `F_d` and `F_d^2`.  This is a
   nonattenuating Jensen obstruction, not merely the old fourth-moment
   gap.

4. The square itself explains the scope of R-516.  Its two-word part has
   the exact norm

   ```text
   ||(2/N)sum_(u<v)(L_uy)(L_vy)||_2^2
       =2(1-N^(-1))sigma^4.                                  (0.10)
   ```

   The original R-405 rematcher annihilates that whole two-word sector.
   R-516 proves that one completed `r`-linear coefficient of the flat pair
   vector tends to zero; it does not say that the vector, its posterior
   energy, or its square-algebra fan-out tends to zero.

5. Combining R-446, R-478, and R-516 gives joint Gaussian moments through
   total degree `2r` for the common complete-grid averages.  Since a top
   payload is exactly orthogonal to every individual-role observable,
   `F_d` is asymptotically orthogonal to every fixed polynomial of degree
   at most `2r-1` in finitely many individual-role averages.  Finite-degree
   orthogonality does not imply conditional measurability or its failure:
   the required approximating degree may grow with `d`.

6. There is, however, a fully typed Cartesian stress which resolves the
   full sigma-field question exactly.  For `N` iid Cartesian copies of any
   proper-product joining and

   ```text
   S_N=sigma(all individual-role empirical averages),
   ```

   one has

   ```text
   E(B_Ny|S_N)=beta_ND_Ny,
   beta_N=N^((1-s)/2),                                       (0.11)

   dist(B_Ny,L2(S_N))
      =sqrt(1-beta_N^2)||y||_2 ->||y||_2.                    (0.12)
   ```

   If the starting joining is an off-diagonal cluster of one mixing
   transformation, every fixed Cartesian power retains that exact graph
   origin; all powers can be hosted by one countable Cartesian product.
   Thus graph origin stable under Cartesian copying does not turn the
   common response into an individual-field observable.

Hard parity realizes (0.7), (0.10)--(0.12), all joint Gaussian moments,
and the simultaneous endpoint formula

```text
K_N=2^(r-1)(N-1)N^(1-r)->0.                                  (0.13)
```

It is an exact proper-product probability/cochannel model, though no
off-diagonal one-`T` realization of hard parity is asserted.  The general
Cartesian construction supplies the conditional graph-origin audit; the
parity specialization supplies the completely explicit simultaneous
stress.  Neither is promoted to a counterexample to multiple mixing.

---

## 1. Persistent physical word sectors

Let

```text
H_0=L2_0(mu),
T_2=H_0 tensor_2 ... tensor_2 H_0       (s factors),            (1.1)
```

and let `T_4=T_2 intersect L4(mu^s)`.  Equivalently, if `E_j` integrates
the `j`th remote coordinate, then

```text
Pi_top=product_(j=1)^s(I-E_j),
T_2=Ran Pi_top in L2(mu^s).                                  (1.2)
```

For `w in W_d`, let

```text
J_w:L2(mu)->L2(eta_d)                                        (1.3)
```

be the persistent base-cell pullback.  The physical hierarchy certifies
that every family of fewer than `r` distinct persistent cells has product
law.  In particular, centered copies at distinct words are orthogonal and

```text
A_[d]=N^(-1/2)sum_wJ_w:H_0->L2_0(eta_d)                      (1.4)
```

is an isometry.

On the product of the `s` remote copies define

```text
L_w=J_w^(tensor s):T_2->L2((eta_d)^(tensor s)),

M_w=J_w tensor A_[d]^(tensor(s-1))
       :T_2->L2((eta_d)^(tensor s)).                          (1.5)
```

The first remote role in `M_w` is distinguished only to choose one
canonical orientation.  A different fixed role gives an equivalent
parastrophe.

### Lemma 1.1 (orthogonal initial and final blocks)

For all `u,v in W_d`,

```text
L_u^*L_v=1_(u=v)I,
M_u^*M_v=1_(u=v)I.                                          (1.6)
```

#### Proof

The first identity follows from productness of two distinct persistent
cells in every remote role and top centering.  For the second, the first
remote coordinate is `J_u` versus `J_v`; it is already orthogonal when
`u!=v`.  When the words agree, every factor in (1.5) is an isometry.  QED.

Therefore

```text
P_B=sum_wL_wL_w^*,
V_[d]=sum_wM_wL_w^*                                           (1.7)
```

are respectively an orthogonal projection and a norm-one partial
isometry.  The latter is extended by zero on `Ran(P_B)^perp`.

The two response embeddings are

```text
B_[d]y=N^(-1/2)sum_wL_wy,
D_[d]y=A_[d]^(tensor s)y.                                    (1.8)
```

Since

```text
N^(-1/2)sum_wM_w=A_[d]^(tensor s)=D_[d],                     (1.9)
```

one gets the exact rematching identity

```text
V_[d]B_[d]y=D_[d]y.                                         (1.10)
```

This is precisely the depth-`d` persistent-sector version of the R-405
resampling partial isometry.  No full newest-face orthogonality is being
asserted.  The formulas use only the word sectors on which R-405 is
physically certified.

---

## 2. Exact bilinear projection and multiplication defect

Take real `y,z in T_4`.  Fix `w in W_d` and expand

```text
(B_[d]y)(B_[d]z)
 =N^(-1)sum_(u,v in W_d)(L_uy)(L_vz).                        (2.1)
```

The adjoint `L_w^*` means: condition on the `s` coordinates at word `w`,
identify that cell with `mu^s`, and project to `T_2`.  At most three
distinct persistent words occur in a summand of (2.1), so their joint law
is product because `3<r`.

There are four cases.

```text
u=v=w:                    conditional payload yz;
u=v!=w:                   scalar <y,z>;
u=w!=v or v=w!=u:         zero by top centering;
u,v,w all distinct:       zero by productness and centering.  (2.2)
```

The top projection kills the scalar in the second case.  Hence

```text
L_w^*((B_[d]y)(B_[d]z))=N^(-1)Pi_top(yz),                    (2.3)

P_B((B_[d]y)(B_[d]z))
   =N^(-1)sum_wL_wPi_top(yz)
   =N^(-1/2)B_[d]Pi_top(yz).                                (2.4)
```

Applying (1.7) and (1.9) proves

```text
V_[d]((B_[d]y)(B_[d]z))
   =N^(-1/2)D_[d]Pi_top(yz).                                (2.5)
```

The product has mean

```text
integral(B_[d]y)(B_[d]z)=<y,z>.                              (2.6)
```

Define the unital Hilbert extension only as a linear map by

```text
Vhat_[d]g=(integral g)1+V_[d](g-(integral g)1).               (2.7)
```

This definition does not claim positivity.  Equations (2.5)--(2.6) give

```text
Vhat_[d]((B_[d]y)(B_[d]z))
 =<y,z>1+N^(-1/2)D_[d]Pi_top(yz).                            (2.8)
```

On the other hand,

```text
(Vhat_[d]B_[d]y)(Vhat_[d]B_[d]z)
 =(D_[d]y)(D_[d]z).                                         (2.9)
```

Subtracting proves the exact defect (0.6).

### 2.1 The square

Put `sigma^2=||y||_2^2`.  Then

```text
Vhat_[d](F_d^2)
 =sigma^2 1+N^(-1/2)D_[d]Pi_top(y^2),                       (2.10)

(Vhat_[d]F_d)^2=(D_[d]y)^2,                                (2.11)

J_d(y)=Vhat_[d](F_d^2)-(Vhat_[d]F_d)^2
 =sigma^2 1+N^(-1/2)D_[d]Pi_top(y^2)-(D_[d]y)^2.             (2.12)
```

Both `B_[d]` and `D_[d]` are `L2` isometries on the top sector, so

```text
integral J_d(y)=sigma^2-sigma^2=0.                           (2.13)
```

Also

```text
||N^(-1/2)D_[d]Pi_top(y^2)||_2
 <=N^(-1/2)||y^2||_2->0.                                   (2.14)
```

R-438's physical independent-word fourth law gives

```text
integral(D_[d]y)^4 ->E Z_y^4,                               (2.15)
```

where `Z_y` is the decoupled Gaussian chaos.  Consequently

```text
||J_d(y)||_2^2
 ->||sigma^2-Z_y^2||_2^2
 =E Z_y^4-sigma^4.                                          (2.16)
```

For `s>=2` and nonzero `y`, R-423/R-438 prove

```text
E Z_y^4>3sigma^4,                                           (2.17)
```

so the limit in (2.16) is even larger than `2sigma^4`.

---

## 3. Higher products on the certified range

The square is the first defect, but the same cell calculation gives an
exact finite product ledger.  This is useful because it shows that the
partial isometry is not secretly a homomorphism after a different
centering convention.

For `m<=r-1`, take bounded `y_1,...,y_m in T_2`.  Let `Part(m)` be the
set of partitions of `[m]`, and write

```text
(N-1)_k=(N-1)(N-2)...(N-k)                                  (3.1)
```

for the falling factorial.  Expanding the word labels and conditioning on
word `w` gives

```text
L_w^* product_(i=1)^m(B_[d]y_i)
 =N^(-m/2) R_(m,N)(y_1,...,y_m),                             (3.2)

R_(m,N)(y_1,...,y_m)
 =sum_(pi in Part(m)) sum_(I in pi)
    (N-1)_(|pi|-1)
    Pi_top(product_(i in I)y_i)
    product_(J in pi, J!=I)
       integral product_(j in J)y_j.                         (3.3)
```

Indeed, `I` is the unique equality block whose word is `w`; the other
blocks receive distinct words in `W_d minus {w}`.  A term with no block at
`w` is scalar after conditioning and is killed by `Pi_top`.  The product
law needed in (3.2) involves at most `m<r` distinct cells.

Summing over `w` yields

```text
V_[d] product_(i=1)^m(B_[d]y_i)
 =N^((1-m)/2)D_[d]R_(m,N)(y_1,...,y_m).                      (3.4)
```

The scalar moment is independently

```text
integral product_(i=1)^m(B_[d]y_i)
 =N^(-m/2)sum_(pi in Part(m))(N)_(|pi|)
       product_(I in pi) integral product_(i in I)y_i.       (3.5)
```

Equations (2.7), (3.4), and (3.5) are the full multiplication formula on
this certified degree range.  The defect from a multiplicative map is the
sum of (3.4)--(3.5) minus

```text
product_(i=1)^mD_[d]y_i.                                    (3.6)
```

For example, at degree three,

```text
V_[d] product_(i=1)^3(B_[d]y_i)
 =N^(-1)D_[d]Pi_top(y_1y_2y_3)

  +(1-N^(-1))D_[d](
       <y_2,y_3>y_1+<y_1,y_3>y_2+<y_1,y_2>y_3),             (3.7)

integral product_(i=1)^3(B_[d]y_i)
 =N^(-1/2)integral y_1y_2y_3.                               (3.8)
```

The nonattenuating linear Wick contraction in (3.7) coexists with the
attenuated top product.  Neither behavior resembles multiplication into
the independently rematched product (3.6).

---

## 4. A quantitative Kadison obstruction

A state-preserving positive unital operator between commutative
probability algebras is a Markov operator and obeys conditional Jensen:

```text
P(g^2)-(Pg)^2>=0                                             (4.1)
```

for real bounded `g`.

If a Markov operator `P_d` agreed with `Vhat_[d]` on `F_d` and `F_d^2`,
then (4.1) would say `J_d(y)>=0`.  But (2.13) says its integral is zero,
so it would have to vanish.  Equation (2.16) rules this out for every
sufficiently large `d`.

To exclude asymptotic agreement, one must prevent the negative part from
escaping into small spikes.  This is exactly where the newly closed
degree-`2r` range is useful.

### Proposition 4.1 (the negative part does not attenuate)

Let `y` be a nonzero bounded finite sum of centered pure tensors.  Then

```text
liminf_d||(J_d(y))_-||_2>0.                                 (4.2)
```

#### Proof

Combining the R-446 moment ledger with R-478/R-516 gives uniform moments
through degree `2r` for every fixed finite family of physical complete-grid
averages.  In a finite tensor expansion of `D_[d]y`, each remote role uses
one such finite family, and the roles are independent.  Hence

```text
sup_d||D_[d]y||_(2r)<infinity.                               (4.3)
```

The same statement at exponent `r` applies to
`D_[d]Pi_top(y^2)`.  From (2.12),

```text
sup_d||J_d(y)||_r<=M<infinity                               (4.4)
```

for a fixed `M`.

Let

```text
b_d=||(J_d)_-||_2,
theta=(r-2)/(2(r-1)) in (0,1).                              (4.5)
```

Since `integral J_d=0`,

```text
||(J_d)_+||_1=||(J_d)_-||_1<=b_d.                           (4.6)
```

Interpolation between `L1` and `L^r` gives

```text
||(J_d)_+||_2
 <=||(J_d)_+||_1^theta||(J_d)_+||_r^(1-theta)
 <=b_d^theta M^(1-theta).                                  (4.7)
```

By (2.16), `||J_d||_2>=c_y>0` for all large `d`.  Therefore

```text
c_y<=b_d+b_d^theta M^(1-theta).                             (4.8)
```

The right side tends to zero with `b_d`, proving a positive lower bound
depending only on `c_y,M,r`.  QED.

The finite-tensor restriction is only used to invoke the high-moment
bound without adding an unproved uniform `L^(2r)` density theorem for the
physical hierarchy.  Equations (2.12)--(2.16), and hence exact failure of
positivity and multiplication, hold for every `y in T_4`.

### Corollary 4.2 (no approximate positive realization)

There is no sequence of state-preserving positive-unital maps `P_d` such
that

```text
||P_dF_d-D_[d]y||_4->0,                                     (4.9)

||P_d(F_d^2)-{
 sigma^2 1+N^(-1/2)D_[d]Pi_top(y^2)}||_2->0.                (4.10)
```

#### Proof

Put

```text
K_d=P_d(F_d^2)-(P_dF_d)^2>=0.                               (4.11)
```

Markov `L4` contractivity and the physical fourth-moment bounds make
`||P_dF_d||_4+||D_[d]y||_4` uniformly bounded.  Thus (4.9)--(4.10) imply

```text
||K_d-J_d(y)||_2->0.                                       (4.12)
```

Since `K_d>=0`, (4.12) forces `||(J_d)_-||_2->0`, contradicting
Proposition 4.1.  QED.

This result concerns the original collapsed R-405 rematcher.  A larger
blockwise degree-two Hilbert completion may transport pair sectors as
well, but its multiplication defect is then the pair-sector fan-out
rather than (2.12).  Adding Hilbert blocks changes the location of the
defect, not the Jensen requirement.

---

## 5. Why `K_d->0` does not remove the square sector

Regard `L_wy` as one centered cell observable on the product remote base
system.  The exact cell-Hoeffding decomposition is

```text
F_d^2-sigma^2
 =N^(-1/2)B_[d](y^2-sigma^2)
   +(2/N)sum_(u<v)(L_uy)(L_vy).                              (5.1)
```

Call the second term `Q_d(y)`.  If `{u,v}!={u',v'}`, the product of the
two pair monomials involves at most four distinct persistent cells.  Since
`4<r`, proper-cell productness and centering give orthogonality of distinct
unordered pair blocks.  Hence

```text
||Q_d(y)||_2^2
 =(4/N^2)binom(N,2)sigma^4
 =2(1-N^(-1))sigma^4.                                      (5.2)
```

The one-cell and two-cell summands in (5.1) are also orthogonal.  The
initial projection of the R-405 map sees only the top part of the first:

```text
P_B(F_d^2)
 =N^(-1/2)B_[d]Pi_top(y^2),
P_BQ_d(y)=0.                                                (5.3)
```

R-457's `K_d` is different data.  It is the complete `r`-role coefficient

```text
K_d=<C_(a,d)q_d,q_d^(tensor s)>,
q_d=(A_[d]h)^2-||h||_2^2,                                  (5.4)
```

and R-516 proves that its flat disjoint pair-address aggregate tends to
zero after all lower-incidence sectors have been removed.  It is one
matrix coefficient of a completed pair cochannel.  Equations (5.2)--(5.3)
show why the following implications are invalid:

```text
K_d->0  does not imply  ||Q_d(y)||_2->0;
K_d->0  does not imply  P_B(F_d^2) is large;
K_d->0  does not imply  V_[d](F_d^2)=(D_[d]y)^2.             (5.5)
```

This is not a restatement of the common/independent fourth gap.  It is an
exact sector decomposition locating the order-one mass which the scalar
endpoint never measures.

---

## 6. What the degree-`2r` Gaussian moments say about measurability

Let

```text
Y=X^s,             nu=mu^s,             S=T^(times s).        (6.1)
```

The common response `F_d=B_[d]y` is exactly the physical complete-grid
average of the base observable `y` for `S`.  For a centered one-role test
`h`, put

```text
htilde_j(x_1,...,x_s)=h(x_j),
G_(j,d)(h)=A_[d]^S htilde_j.                                (6.2)
```

This is simply `A_[d]h` in remote role `j`, viewed on the product remote
space.

Top centering gives the exact covariance identity

```text
<y,htilde_j>=0,                                             (6.3)
```

and hence

```text
integral F_d G_(j,d)(h)=0                                  (6.4)
```

at every depth.

R-446 classified every joint cumulant through degree `2r-1`.  At degree
`2r`, R-457 isolated `(2,...,2)` as the only remaining profile, R-478
removed every repeated-address sector, and R-516 killed the complete
disjoint sector.  Polarization therefore gives:

### Proposition 6.1 (fixed low-degree individual fields)

For every fixed finite family `h_(j,k)` of bounded centered tests, the
joint moments of

```text
(F_d,(G_(j,d)(h_(j,k)))_(j,k))                              (6.5)
```

through total degree `2r` converge to those of the centered Gaussian
vector with the same covariance matrix.  In particular, for every fixed
polynomial `P` of degree at most `2r-1`,

```text
integral F_d P((G_(j,d)(h_(j,k)))_(j,k))->0.                 (6.6)
```

#### Proof

Apply the closed physical moment theorem to the finite family of base
observables consisting of `y` and the `htilde_(j,k)` on `(Y,nu,S)`.
Equation (6.3) makes the Gaussian coordinate corresponding to `y`
independent of the finite individual-role Gaussian vector.  Every moment
with one `F_d` and a polynomial of degree at most `2r-1` has total degree
at most `2r`, so its Gaussian value is zero.  QED.

Consequently the projection of `F_d` onto any fixed finite-dimensional
space of such polynomials tends to zero, after discarding Gaussian-null
linear dependencies.  Since

```text
||F_d||_2=||y||_2,                                         (6.7)
```

no fixed polynomial family of the certified degree range captures the
response.

This statement does **not** decide whether

```text
dist(F_d,L2(sigma(all individual-role averages)))->0.       (6.8)
```

The conditional expectation in (6.8) can use a number of tests and a
polynomial or measurable complexity growing with `d`.  Moments through one
fixed degree do not control such a projection.  Replacing (6.6) by an
all-moment joint Gaussian limit would point in the opposite direction:
a nonzero Gaussian variable orthogonal to the whole individual Gaussian
field is independent of its sigma-field, and therefore cannot be
measurable in it.

R-515's amplified-arity diagonal can make the certified moment degree tend
to infinity.  On any diagonal where the full joint law is thereby proved
Gaussian, the limiting common response is an extra independent Gaussian
direction, not an individual-field observable.  That diagonal changes
arity and payload and supplies no descent at a fixed original order.

---

## 7. Exact Cartesian empirical-sigma obstruction

The preceding finite-moment statement leaves (6.8) formally open in the
literal word hierarchy because its cell law is not separately exchangeable
under arbitrary word permutations.  Ordinary iid Cartesian replication
has exactly that symmetry and gives a fully typed stress.

Let `lambda` be any proper-product `r`-fold joining with target-to-remote
cochannel

```text
C:L2(mu)->L2(mu^s),                                         (7.1)
```

and choose a bounded centered `f` with

```text
y=Cf!=0.                                                    (7.2)
```

As usual, proper marginals imply `y` is Hoeffding-top.  Take `N` iid
copies of the joining.  On the remote marginal, write the independent
coordinates as

```text
X_(j,l),          1<=j<=s,          1<=l<=N.                 (7.3)
```

Define

```text
B_Ny=N^(-1/2)sum_(l=1)^N
       y(X_(1,l),...,X_(s,l)),                              (7.4)

D_Ny=N^(-s/2)sum_(l_1,...,l_s in [N])
       y(X_(1,l_1),...,X_(s,l_s)),                          (7.5)

G_(j,N)(h)=N^(-1/2)sum_(l=1)^Nh(X_(j,l)).                   (7.6)
```

Let

```text
S_N=sigma(G_(j,N)(h):1<=j<=s, h bounded measurable).         (7.7)
```

On a standard probability space a countable determining family of `h`
suffices.  The sigma-field `S_N` is exactly the separately symmetric
sigma-field: it records the empirical measure in each role and forgets
the copy ordering.

### Theorem 7.1 (full individual-field conditional expectation)

For every bounded top payload `y`,

```text
E(B_Ny|S_N)=beta_ND_Ny,
beta_N=N^((1-s)/2).                                        (7.8)
```

Consequently

```text
||E(B_Ny|S_N)||_2=beta_N||y||_2,                            (7.9)

dist(B_Ny,L2(S_N))^2=(1-beta_N^2)||y||_2^2.                (7.10)
```

#### Proof

Conditioning on `S_N` is Haar averaging over an independent permutation
of the `N` copy labels in every role.  A fixed matched tuple
`(l,...,l)` is thereby sent uniformly to `[N]^s`.  Hence

```text
E(B_Ny|S_N)
 =N^(-1/2)N N^(-s)
    sum_(l_1,...,l_s)y(X_(1,l_1),...,X_(s,l_s))

 =N^(1/2-s+s/2)D_Ny
 =beta_ND_Ny.                                             (7.11)
```

The independent-word map `D_N` is an `L2` isometry on the top sector, and
`D_Ny` is `S_N`-measurable.  Orthogonal projection then gives
(7.9)--(7.10).  QED.

Thus the common response becomes asymptotically **orthogonal**, not
measurable, to the sigma-field generated by all individual empirical
fields.

### 7.2 Exact cochannel and origin typing

Let `C_N=C^(tensor N)` be the cochannel of `lambda^(tensor N)`, and put

```text
A_Nf=N^(-1/2)sum_(l=1)^Nf(X_(0,l)).                         (7.12)
```

The product conditional kernel gives the literal response identity

```text
C_NA_Nf=B_NCf=B_Ny.                                        (7.13)
```

Suppose the original joining has graph origin

```text
lambda=lim_m(x,T^(p_1(m))x,...,T^(p_s(m))x)_*mu.            (7.14)
```

For every fixed `N`,

```text
lambda^(tensor N)
 =lim_m graph_(p_1(m),...,p_s(m))(T^(tensor N)).             (7.15)
```

Finite products preserve weak convergence, so no graph-origin tag is
lost.  All `N` can be placed inside the one fixed countable product
`T^(tensor Natural)`, which remains mixing and standard; the functions in
(7.12) use the first `N` coordinates.

Equations (7.8), (7.13), and (7.15) are therefore a conditional physical
stress: if a graph-origin PI defect exists, Cartesian replication preserves
that origin and still makes its common response asymptotically orthogonal
to the full individual empirical sigma-field.

This does not identify Cartesian copy labels with the ordered hierarchy's
word addresses.  It is not a counterexample to a theorem using an
additional origin property which fails under Cartesian copying.  It does
show that proper marginals, cochannel identities, Gaussianization, and the
usual graph-origin tag stable under products cannot by themselves imply
the desired measurability.

### 7.3 Joint Gaussian limit

For any fixed finite collection of one-role tests, the vector

```text
(B_Ny,(G_(j,N)(h_(j,k)))_(j,k))                            (7.16)
```

is the normalized iid sum over `l` of

```text
(y(X_(1,l),...,X_(s,l)),
  (h_(j,k)(X_(j,l)))_(j,k)).                                (7.17)
```

Topness makes the first coordinate orthogonal to all the others.  The
multivariate CLT therefore gives an ordinary Gaussian limit in which the
common response is independent of every individual-role Gaussian field.
The exact projection formula (7.8) is the finite-`N` sigma-field version
of that independence.

---

## 8. Hard-parity simultaneous stress

Let `R_1,...,R_s` be independent fair signs, let `B` be an independent
sign with `EB=rho`, and put

```text
X_0=B product_(j=1)^sR_j.                                  (8.1)
```

The joining of `(X_0,R_1,...,R_s)` has every proper marginal product.  For
the target sign observable,

```text
y(R_1,...,R_s)=rho product_jR_j.                            (8.2)
```

In `N` Cartesian copies set

```text
H_N=N^(-1/2)sum_l product_jR_(j,l),
G_(j,N)=N^(-1/2)sum_lR_(j,l).                               (8.3)
```

Then

```text
B_Ny=rho H_N,
D_Ny=rho product_jG_(j,N).                                 (8.4)
```

For signs, the entire individual empirical sigma-field is already
`sigma(G_(1,N),...,G_(s,N))`.  Theorem 7.1 becomes

```text
E(rho H_N|G_(1,N),...,G_(s,N))
 =rho N^((1-s)/2)product_jG_(j,N).                          (8.5)
```

At hard parity `rho=1`, `y^2=1` and `Pi_top(y^2)=0`.  The square formula
is especially transparent:

```text
Vhat_N((B_Ny)^2)=1,
J_N=1-(product_jG_(j,N))^2.                                (8.6)
```

Since a normalized Rademacher sum has fourth moment `3-2/N`,

```text
||J_N||_2^2=(3-2/N)^s-1 ->3^s-1.                           (8.7)
```

The physical pair-flat coefficient computed in R-457 is, for `N=r^d`,

```text
K_N=2^(r-1)(N-1)N^(1-r).                                  (8.8)
```

With noisy parity it is multiplied by `rho^2`.  Thus

```text
K_N->0,
dist(B_Ny,L2(S_N))->|rho|,
||J_N||_2->|rho|^2 sqrt(3^s-1).                            (8.9)
```

simultaneously.  Moreover, the iid vector

```text
(rho product_jR_j,R_1,...,R_s)                              (8.10)
```

has diagonal covariance, so all joint moments of `(B_Ny,G_(1,N),...,
G_(s,N))` converge to independent Gaussians.  The stress therefore
satisfies much more than the physical fixed-arity degree-`2r` information.

No off-diagonal cluster realization of the parity joining by powers of one
mixing transformation is known or asserted.  Its role is to show, inside
a completely typed positive probability/cochannel model, that endpoint
decay plus even all-moment Gaussianity is compatible with maximal failure
of both measurability and rematcher positivity.

---

## 9. Boundary and reopen criterion

The post-R-516 situation is now exact.

```text
quadratic endpoint K_d->0
   => physical joint Gaussian moments through degree 2r;

quadratic endpoint K_d->0
   !=> square-sector norm decay;

moments through degree 2r
   => orthogonality to fixed individual-field polynomials of degree <=2r-1;

moments through degree 2r
   !=> conditional measurability in the full individual-field sigma-field;

canonical V_[d]B_[d]=D_[d]
   but Vhat_[d] has the exact order-one Kadison defect (2.12).              (9.1)
```

A successful positive rematching continuation would need a genuinely new
origin-sensitive operation.  At minimum it must do one of the following.

```text
1. transport the order-one two-word square sector while remaining
   state-preserving and satisfying Kadison;

2. prove a uniform all-degree approximation of the common response by the
   individual-role field, strong enough to overcome (7.10) in every
   origin-preserving Cartesian replication;

3. identify an original-one-T property, not stable under Cartesian powers,
   which forces a nonvanishing positive comparison and is visible before
   the ordered row limits are taken.                                  (9.2)
```

Neither `K_d->0`, the degree-`2r` moment theorem, nor the centered Hilbert
partial isometry supplies such an operation.  No order descent or
unrestricted multiple-mixing conclusion is claimed.
