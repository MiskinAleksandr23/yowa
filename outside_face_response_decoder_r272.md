# R-272 — Outside-face response amplification and the fixed-power row-shape barrier

## 0. Outcome

Fix a least failed order `r=s+1>=3`, normalize one bad row by

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
```

and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s,
```

be its nonproduct proper-product cluster joining.  For a centered bounded
observable `G`, put

```text
psi(y)=product_(i=1)^s G(y_i),
q(x)=A_0(G^(tensor s))(x)=int psi(y)dkappa_x(y).
```

Assume `q!=0`.  This note gives a positive answer to the response-amplifier
part of the route, with one important face convention made explicit.

1. In the genuine same-sequence R-109 hierarchy, after adjoining `d` new
   axes, the `d` open arms through the old all-zero face are disjoint and
   conditionally iid over that face.  They all lie outside the
   **codimension-`d` old face**.  An unbiased full-rank noisy observation of
   each arm gives an outside-face decoder `D_d` satisfying

   ```text
   ||D_d-q||_2^2=(M^s-||q||_2^2)/d.                 (0.1)
   ```

   For a BSC of sign attenuation `alpha!=0`, `M=alpha^(-2)`, so the bound
   is at most `|alpha|^(-2s)/d`.  The same decoder has honest finite
   one-orbit realizations with all physical sites pairwise separated.
2. The R-218 Frobenius identities apply to the propagated responses
   `q_d=J_d...J_1q`.  They imply that the best observed predictor has
   constant norm down the whole zero-face chain.  Combining this with
   (0.1) forces

   ```text
   ||Q_0^*q||_2=||q||_2,
   q(X)=Q_0^*q(Y) almost surely.                     (0.2)
   ```

   Thus every nonzero base response is in the deterministic common factor
   of the source and every nondegenerate full-rank noisy output.  In fact,
   the physical R-235 decoder proves (0.2) directly.  This conclusion does
   not require threshold-minimality of a whole bad factor.
3. The outside observations in item 1 do **not** give `d` independent
   replicas in the complement of one fixed codimension-one newest zero
   slab.  Exactly one star arm is transverse to that slab; all other arms
   lie inside it.  Iterating zero faces gives a codimension-`d` face and an
   infinite bouquet, not one finite `s`-coordinate remote coalition.
4. Two conditional replicas do yield a nonproduct proper-product
   `s`-joining `zeta` of the role-pair system `(X^2,mu^2,T times T)`, with

   ```text
   int product_(i=1)^s [G(y_i^1)G(y_i^2)] dzeta
      =||q||_2^2.                                    (0.3)
   ```

   If `zeta` were a separated off-diagonal cluster of `T times T`, then
   minimality of `r` would give a contradiction.  R-235/R-237 do not give
   that provenance.  Their physical exponents in the two replicas are
   `p_i(m_1)` and `p_i(m_2)`, whereas a power of `T times T` requires one
   common exponent in both components.  The missing congruence is written
   explicitly in Section 6.
5. The hard factor in (0.2) is a mixing zero-entropy process factor and
   therefore supplies no fixed-power obstruction by itself.  Mixing
   singular-spectrum sources recovered from every BSC are exact
   one-fixed-transformation stresses.  The remaining missing step is not
   response amplification; it is a rolewise common-shift realization of
   the conditional-replica square, or another mechanism which turns the
   infinite bouquet hard factor into a fixed lower-order off-diagonal row.

All limits below are ordinary finite diagonalizations of the licensed
nested limits.  All integer times may be negative.

---

## 1. The response and its propagated copies

Let `eta_d` be the R-109 hierarchy, with `eta_0=mu`.  Write

```text
Omega_d=X^([r]^d),          S_d=T^(times [r]^d),
H_d=L^2_0(eta_d).
```

At level `d+1`, orient the innermost role `0` as target and let

```text
C_d:H_d -> H_d^(tensor s),       A_d=C_d^*.
```

Let `J_d:H_(d-1)->H_d` be pullback from the literal newest outer zero
face.  The same-row graph origin gives both R-151 identities

```text
C_dJ_d=J_d^(tensor s)C_(d-1),
A_dJ_d^(tensor s)=J_dA_(d-1).                         (1.1)
```

Define the all-zero-face embeddings and propagated observables by

```text
I_d=J_d...J_1,
G_d=I_dG,
q_d=I_dq.                                             (1.2)
```

The adjoint identity in (1.1) gives, without a closure argument,

```text
q_d=A_d(G_d^(tensor s)).                              (1.3)
```

Hence `q_d` belongs to the exact target-response range at every depth.
This is the input needed for the R-218 posterior no-leakage identity.

The same construction can start at any fixed level `k`.  Adjoining `d`
further axes gives a copy of the depth-`d` hierarchy for the diagonal
system `(Omega_k,eta_k,S_k)`.  Its central state is the codimension-`d`
face

```text
F_k={new outer word 0^d} isomorphic to Omega_k.       (1.4)
```

The response of the central state to one new remote coalition is
`q_k=I_kq` by (1.3).

---

## 2. Explicit placement of the outside-face replicas

First take `k=0`.  In `[r]^d`, let `c=0^d`.  For an axis
`a in {1,...,d}` and a remote role `i in {1,...,s}`, put

```text
u(a,i)=(0,...,0,i,0,...,0),                           (2.1)
```

where `i` occurs in the `a`-th position.  The `a`-th open arm is

```text
Y^a=(X_(u(a,1)),...,X_(u(a,s))).                      (2.2)
```

The sets of cells in (2.2) are pairwise disjoint as `a` varies, and every
one of them is outside the central codimension-`d` zero face `{c}`.
R-235's conditional-iid star theorem says exactly

```text
Law(X_c,Y^1,...,Y^d)
 =mu(dx) product_(a=1)^d kappa_x(dy^a).               (2.3)
```

This is independent of the chosen order of the nested scale limits.

For general `k`, replace each cell in (2.1) by a complete `Omega_k` slab.
The center is the old face `F_k` in (1.4), and the open arms are

```text
Y^(a,i)=new-axis word u(a,i), with an arbitrary
         inner address in [r]^k.                      (2.4)
```

As complete slabs, the `sd` objects in (2.4) are pairwise disjoint and
outside `F_k`.  Applying the repeated-graph lemma to the system
`(Omega_k,eta_k,S_k)` gives

```text
Law(Z,Y^1,...,Y^d)
 =eta_k(dz) product_(a=1)^d kappa_z^[k](dy^a),        (2.5)
```

where `kappa_z^[k]` is the conditional kernel of the level-`k` line
joining.  Testing in each remote slab only at its all-zero inner cell,
(1.3) gives

```text
int product_(i=1)^s G_k(y_i)d kappa_z^[k](y)
 =q_k(z).                                             (2.6)
```

Thus the replicas have been located as literal disjoint cells or slabs
outside the old codimension-`d` zero face.  No exchange of two weak limits
is used.

There is a sharp distinction from the newest codimension-one zero slab.
If that slab is `{first new index=0}`, only the arm in the first new axis
is outside it.  Every arm in an older axis has first index zero and lies
inside it.  Therefore (2.3) does not put arbitrarily many replicas in the
complement of one fixed codimension-one face.

---

## 3. Quantified noisy outside-face decoder

First pass to the stationary binary process factor

```text
mathcal G=sigma(G o T^n:n in Z).
```

This loses no response: the hidden physical averages in R-235 are
`mathcal G`-measurable and converge strongly to `q`, so `q` is
`mathcal G`-measurable; after pushing the joining hierarchy to this factor,
its conditional response to `G^(tensor s)` is still `q`.  Thus `G` is a
finite generator of the source process now under consideration.

Apply independently at every cube cell a stationary observation channel of
this process.  It is enough to state the calculation for the sign generator
`G` and a BSC:

```text
O=G(X)E,            E E=alpha!=0.                    (3.1)
```

Put `h(O)=O/alpha`.  Then

```text
E(h(O)|X)=G(X),      E|h(O)|^2=M=alpha^(-2).          (3.2)
```

For arm `a`, define the observed statistic

```text
Z_a=product_(i=1)^s h(O_(u(a,i))),
D_d=d^(-1)sum_(a=1)^d Z_a.                           (3.3)
```

Conditional on the hidden center, the hidden arms are iid by (2.3), and
the cell-channel noises in distinct arms are independent.  Therefore the
`Z_a` are conditionally iid and

```text
E(Z_a|X_c)=q(X_c),
E|Z_a|^2=M^s.                                         (3.4)
```

The barycenter of one hidden arm is `mu^s`, which justifies the second
identity without assuming independence conditional on an individual
hidden arm.  Conditional variance now gives the exact formula

```text
||D_d-q(X_c)||_2^2
 =d^(-1)[M^s-||q||_2^2]
 <=|alpha|^(-2s)/d.                                  (3.5)
```

For a general finite full-column-rank channel, take an output function
`h` satisfying `E(h(Y)|X)=G(X)` and put `M=||h||_2^2`; the same proof gives
(3.5).  Cylinder approximation handles any bounded `G` in the generated
source process, with an additional arbitrarily small error chosen before
`d`.

At level `k`, replace `G,q` by `G_k,q_k` and use (2.5)--(2.6).  The
decoder uses only observed cells in the complement of `F_k` and obeys the
same bound.

### 3.1 Honest physical realization

For fixed `d`, choose scale indices `m_1,...,m_d` in the licensed nested
order.  They can be chosen so that all sites

```text
0, p_i(m_a),          1<=i<=s, 1<=a<=d,              (3.6)
```

are pairwise separated by an arbitrarily prescribed gap.  This is the
finite diagonalization in R-235/R-237.  On the one noisy output path put

```text
D_d^phys
 =d^(-1)sum_(a=1)^d product_(i=1)^s
        h(S^(p_i(m_a))Y).                             (3.7)
```

The noise coordinates used by distinct summands are disjoint.  Conditional
on the source, their covariance is zero.  Choose the graph scales so that
the hidden empirical statistic differs in `L2` from `q` by at most
`epsilon_d`.  Then

```text
||D_d^phys-q(X)||_2^2
 <=M^s/d+epsilon_d.                                   (3.8)
```

Taking `epsilon_d->0` proves directly that `q(X)` is measurable from one
two-sided noisy output process.  Formula (3.8) uses fixed functions for
each `d`; no mixing estimate uniform in the moving rows is asserted.

---

## 4. Frobenius no-leakage forces the base multiplicative domain

Let

```text
Q_d:L^2(Y_d)->L^2(X_d)
```

be the conditional-expectation channel of R-218, and write `J_d^X,J_d^Y`
for the hidden and observed zero-face embeddings.  Its posterior defect is

```text
L_d=Q_d^*J_d^X-J_d^YQ_(d-1)^*.                       (4.1)
```

On the finite-alphabet `G`-process factor fixed in Section 3, full column
rank gives dense range of every `Q_d`: finite output cylinders invert every
finite hidden cylinder, and cylinders are dense.  Since `q_(d-1)` lies
in `Ran A_(d-1)` by (1.3), the Frobenius sector theorem gives

```text
L_d q_(d-1)=0.                                        (4.2)
```

Iterating (4.1)--(4.2),

```text
Q_d^*q_d=I_d^Y Q_0^*q,
||Q_d^*q_d||_2=||Q_0^*q||_2.                          (4.3)
```

The left side is the orthogonal projection of the hidden `q_d` onto the
whole observed depth-`d` cube.  Hence every observed decoder satisfies

```text
||q||_2^2-||Q_0^*q||_2^2
 =||q_d-Q_d^*q_d||_2^2
 <=||q_d-D_d||_2^2.                                  (4.4)
```

By (3.5), the right side tends to zero.  Thus

```text
||Q_0^*q||_2=||q||_2.                                 (4.5)
```

Equality in the conditional-expectation contraction is equivalent to

```text
q(X)=Q_0^*q(Y) almost surely.                         (4.6)
```

If `h=Q_0^*q`, then `h(Y)=q(X)` and the conditional-variance identity
shows that `h` belongs to the multiplicative domain of the output-to-source
Markov operator.  Thus (4.6) is a genuine deterministic common factor, not
only a nonzero correlation or pairwise singularity of fibers.

There are two equivalent ways to read the geometry.  In the inverse limit,
the infinite bouquet outside the base face determines `q` by the empirical
law, while (4.3) says that the whole bouquet improves nothing over the
zero-face observation.  In the physical realization, (3.7) already gives
the output decoder.  Both readings produce a process common factor; neither
produces a decoder from one finite remote coalition.

Because the construction works for every `alpha!=0`, it also places the
factor generated by the orbit of `q` in the Pinsker factor.  Here is a
rate-safe argument which does not assume that conclusion.  Let
`mathcal Q=sigma(q o T^n:n in Z)`.  For each `alpha`, `mathcal Q` is a
factor both of the binary source process and of its BSC output.  Approximate
any finite partition in `mathcal Q` simultaneously by a finite source
window and a finite output window.  The entropy rate of that partition is
then at most the mutual-information rate of the BSC, up to an error tending
to zero with the two window approximations.  The latter rate is bounded by
the one-letter channel capacity

```text
C(alpha)=log 2-H_b((1-alpha)/2).                      (4.7)
```

Since the same `mathcal Q` is recovered for every `alpha!=0` and
`C(alpha)->0` as `alpha->0`, every finite partition of `mathcal Q` has zero
entropy rate.  Thus `h(mathcal Q)=0`.  This recovers the expected
zero-entropy localization of a bad response, but it is not a contradiction
for a general mixing transformation.

---

## 5. The exact lower-order candidate from two replicas

The conditional square does contain a formally perfect order-drop object.
Define a probability on `s` role-pairs by

```text
zeta(d(y_i^1,y_i^2)_(i=1)^s)
 =int kappa_x(dy^1)kappa_x(dy^2)dmu(x).               (5.1)
```

For every proper `I subset {1,...,s}`, proper-product disintegration gives

```text
(pi_I)_*kappa_x=mu^I for almost every x.
```

Therefore

```text
(pi_I)_*zeta=(mu^2)^I.                                (5.2)
```

In particular each role-pair has marginal `mu^2`, and every proper family
of role-pairs is independent.  With

```text
Phi_i(y_i^1,y_i^2)=G(y_i^1)G(y_i^2),                  (5.3)
```

Fubini gives

```text
int product_(i=1)^s Phi_i dzeta
 =int [int product_(i=1)^sG(y_i)dkappa_x(y)]^2dmu(x)
 =||q||_2^2>0.                                        (5.4)
```

Since `G` is centered, every `Phi_i` is centered under `mu^2`.  Thus
`zeta` is a nonproduct proper-product `s`-joining of the system
`(X^2,mu^2,T times T)`.

If `zeta` were a separated off-diagonal cluster of `T times T`, then that
product transformation would fail mixing of order `s=r-1`.  Minimality of
`r` says that `T` is mixing of order `s`, and finite products preserve a
fixed order of mixing by checking rectangles and using density.  Hence
such provenance would be an immediate contradiction.

This isolates a precise, genuinely lower-order target.  It also shows why
stopping at the abstract statement “the posterior square is nonproduct” is
not enough: arbitrary invariant proper-product self-joinings of a mixing
system need not be off-diagonal limits.

---

## 6. Why the genuine replicas do not have product-power provenance

R-237 realizes the two replicas, together with their common anchor, at
the pairwise separated physical sites

```text
0,
p_i(m_1(k))       (1<=i<=s),
p_i(m_2(k))       (1<=i<=s).                          (6.1)
```

After deleting the anchor and grouping equal roles, the `i`-th role-pair
is

```text
(T^(p_i(m_1(k)))x,T^(p_i(m_2(k)))x).                 (6.2)
```

For these to be one off-diagonal row of `T times T`, after choosing a
reference role `i_*` there would have to be integers `n_i(k)` with

```text
p_i(m_1)-p_(i_*)(m_1)=n_i,
p_i(m_2)-p_(i_*)(m_2)=n_i                            (6.3)
```

for every role `i`.  Equivalently,

```text
p_i(m_2)-p_i(m_1)
 =p_(i_*)(m_2)-p_(i_*)(m_1)       for every i.        (6.4)
```

The arbitrary separated row has no such repeated affine shape.  For
example, normalized rows with `p_i(m)=i m^i` (after harmless choices for
small `m`) are separated and have no infinite family satisfying (6.4).
Finite conditional-replica diagonalization controls separation of the
sites, not affine congruence of two row shapes.

There is a second obstruction even if a special sequence happens to
satisfy (6.4).  Rebase (6.2) at role `i_*`.  Its source pair has graph law

```text
(id,T^(p_(i_*)(m_2)-p_(i_*)(m_1)))_*mu,              (6.5)
```

not `mu^2`.  This law converges weakly to `mu^2` when the gap escapes, but
the other powers `n_i(k)` in (6.3) move simultaneously.  Replacing (6.5)
by `mu^2` against those moving tests is a uniform mixing assertion, or an
exchange of the graph-stage and replica limits.  Ordinary twofold mixing
does not license it.

Starting instead from two independent source points gives the correct
base law `mu^2`, but removes the shared anchor.  The two replicas then
become independent and the coefficient in (5.4) becomes zero.  The common
anchor is exactly where `||q||_2^2` is stored.

The hard recovery (4.6) does not alter (6.3).  Its decoder consumes a
growing union of all `s` roles.  It supplies no rolewise map which turns
the exponent pair in (6.2) into a common exponent, and no uniform estimate
which replaces (6.5) by product measure for moving functions.

The same audit applies to more replicas.  Grouping `N` copies rolewise
produces a proper-product `s`-joining of `(X^N,mu^N,T^(times N))`, but
off-diagonal provenance would require

```text
p_i(m_a)=b_a+n_i          for every replica a and role i, (6.6)
```

an additive rank-one exponent table.  An arbitrary bad row need not
contain even two such columns.

---

## 7. Why the hard process factor has no fixed-power contradiction

Let `h(Y)=q(X)` be the output representative from (4.6).  Equivariance of
the decoder gives, for every integer `n`,

```text
<h,U_Y^n h>=<q,U_T^n q> ->0 as |n|->infinity.         (7.1)
```

Thus the recovered factor is itself mixing.  It is not invariant, rigid,
or compact merely because it is common to source and noisy output.

There are exact one-fixed-system stresses.  Take a mixing zero-entropy
binary process whose generating sign has singular spectral measure.  For
a BSC output

```text
Y_n=G_nE_n,          E E_n=alpha!=0,
```

the output spectral measure splits as

```text
sigma_Y=alpha^2 sigma_G+(1-alpha^2)m_Haar.
```

Spectral projection onto a Haar-null support of `sigma_G` recovers
`alpha G_0`, hence the entire source process, from `Y`.  Both the source
and output are mixing, and this works separately for every `alpha!=0`.
Consequently

```text
nontrivial noisy-channel multiplicative domain
  => fixed-power nonmixing
```

is false even for one fixed mixing transformation.  The example is not a
bad off-diagonal hierarchy; it is an exact stress on the proposed final
inference from (4.6).  Any completion must use the special exponent table
of the conditional replicas, and Section 6 identifies the missing table
property.

One may approximate `h` by finite output cylinders, but their radii and
inverse-channel norms can diverge as `alpha->0`.  In the explicit bouquet
decoder, estimating a bias of size `alpha^s` requires on the order of
`alpha^(-2s)` disjoint arms.  Hence no fixed finite remote coalition or
fixed-power witness survives the complete-noise limit.

---

## 8. Quantifier and circularity audit

1. The response decoder uses one fixed `q` and one fixed arm test.  Only
   the finite list of graph scales grows.
2. For each `d`, all physical times in (3.6) can be required pairwise
   separated by a gap tending to infinity.  Signed and interlaced rows are
   allowed.
3. The conditional-variance estimate is ordinary `L2` convergence, not
   Cesaro convergence of the original bad sequence.  The average is a
   finite estimator selected after fixing `d`.
4. The replicas are outside the old codimension-`d` face.  They are not
   falsely claimed to lie outside one newest codimension-one zero slab.
5. Frobenius no-leakage is applied only to `q_d in Ran A_d`, established
   exactly by (1.3).  Dense range of the observation channel is used only
   where R-218 requires it.
6. Equality of conditional-expectation norms in (4.5) is correctly
   upgraded to an almost-sure decoder.  Pairwise singularity of arbitrary
   fibers is not used.
7. The abstract lower-order joining (5.1) is not called an off-diagonal
   cluster.  Equations (6.3)--(6.6) state the missing provenance.
8. Weak convergence of the graph base pair in (6.5) is not used uniformly
   against moving role functions.
9. The conclusion proved for every finite `r` is response recovery and the
   candidate order-drop joining, not multiple mixing.  A complete proof
   would still need a new common-shift realization or a different
   fixed-lower-order descent.

## 9. Registry verdict

The strongest surviving lemma is the exact outside-bouquet decoder
(3.5), together with the Frobenius consequence (4.6): every nonzero base
response of a genuine same-sequence hierarchy is a deterministic factor of
every nondegenerate full-rank noisy output.  The conditional square (5.1)
then packages the defect as an `s=r-1` rolewise proper-product joining with
coefficient `||q||_2^2`.

The unresolved step is strictly origin-sensitive: realize that rolewise
conditional square as an ordinary off-diagonal cluster of `T times T`, or
otherwise convert it into a fixed lower-order power row.  The genuine
replica exponents form the two-column table (6.2), while product powers
require the affine rank-one table (6.3).  Neither pairwise separation,
hard recovery, nor the zero-face reductions provide that equality.  This
route should be reopened only with a mechanism that attacks this exponent
shape or supplies a different fixed-role descent.
