# R-436: All-moment attenuation of positive Cartesian-copy alignments

## 0. Statement and outcome

This note strengthens the scalar-alignment conclusion of R-434.  Let
`s>=2`, let `(X,mu)` be a standard probability space, and let

```text
y in L_infinity(mu^s)
```

be nonzero and top-sector centered:

```text
E_j y=0,                    1<=j<=s,                 (0.1)
```

where `E_j` integrates the `j`th coordinate.  On

```text
Omega_N=product_(j=1)^s X^N
```

with all coordinate variables `X_(j,l)` independent and distributed as
`mu`, define

```text
B_Ny=N^(-1/2)sum_(l=1)^N
          y(X_(1,l),...,X_(s,l)),                    (0.2)

D_Ny=N^(-s/2)sum_(l_1,...,l_s in [N])
          y(X_(1,l_1),...,X_(s,l_s)).                (0.3)
```

Thus `B_N` keeps a common Cartesian-copy label and `D_N` rematches the
label independently in every role.

### Main theorem

For every sequence of state-preserving positive unital maps

```text
P_N:L_infinity(Omega_N)->L_infinity(Omega_N)          (0.4)
```

and scalars `c_N` such that

```text
P_N(B_Ny)=c_ND_Ny,                                   (0.5)
```

one has

```text
c_N->0.                                              (0.6)
```

The result holds for real or complex `y` and scalars.  No finite tensor
rank is assumed.  More precisely, for every even `p>=2`,

```text
limsup_N |c_N|<=||G_y||_p/||Z_y||_p,                 (0.7)
```

where `G_y` is the ordinary Gaussian limit of the iid common-label sum and
`Z_y` is the order-`s` decoupled Gaussian chaos limit of the independently
rematched sum.  For every nonzero `y`,

```text
||G_y||_p=O_y(sqrt(p)),
||Z_y||_p>=a_y p^(s/2)       for all large even p,    (0.8)
```

with `a_y>0`.  Hence the right side of (0.7) tends to zero as
`p->infinity`.

The quantifiers in this argument are important: first choose one fixed
even moment `p`, then let `N->infinity`, and only afterwards choose `p`
large.  No moment estimate uniform in `p` and `N` is asserted or needed.

For the R-434 proper-product joining, `y=Cf` is bounded and satisfies
(0.1), so the theorem applies verbatim.  It proves that *every exact
positive Markov alignment*, not only a convex combination of coordinate
permutations, must be asymptotically attenuated.  It does not construct a
nonattenuating comparison and therefore does not imply an order descent.

---

## 1. Uniform even-moment bounds for empirical role averages

We begin with an elementary conditional moment lemma.  It is included to
avoid hiding a uniform-integrability assumption in the central-limit
passage.

### Lemma 1.1 (one-role bound)

Let `k>=1`, let `(U,nu)` be a probability space, and let
`z in L_(2k)(mu times nu)` satisfy

```text
integral_X z(x,u)dmu(x)=0             for nu-a.e. u. (1.1)
```

On `X^N times U` put

```text
S_Nz=N^(-1/2)sum_(l=1)^N z(x_l,u).                   (1.2)
```

There is a finite constant `K_k`, depending only on `k`, such that for all
`N`,

```text
||S_Nz||_(2k)<=K_k||z||_(2k).                        (1.3)
```

The same assertion holds for complex `z`.

#### Proof

Fix `u` for which (1.1) holds and abbreviate `z_l=z(x_l,u)`.  In the
complex case expand

```text
E_x |sum_l z_l|^(2k)
 =E_x (sum_l z_l)^k(sum_l conjugate(z_l))^k.         (1.4)
```

A term is indexed by `2k` labels in `[N]`.  If some label occurs exactly
once, independence and `Ez_l=E conjugate(z_l)=0` make that term zero.
Every surviving term therefore uses at most `k` distinct labels.  The
number of label patterns using at most `k` labels is at most

```text
sum_(q=1)^k N^q q^(2k)<=k^(2k+1)N^k.                (1.5)
```

For a surviving pattern whose distinct labels have multiplicities
`m_1,...,m_q`, independence and Holder give

```text
absolute value of the term
 <=product_(a=1)^q E|z(x,u)|^(m_a)
 <=E|z(x,u)|^(2k),                                  (1.6)
```

because `sum_a m_a=2k`.  Divide (1.4) by `N^k`, use (1.5), and integrate
in `u`.  One may take

```text
K_k=k^(1+1/(2k)).                                   (1.7)
```

The real case is the same expansion without conjugates.  QED.

For `1<=j<=s`, let `S_(j,N)` replace the `j`th coordinate of a function by
the normalized sum over its `N` independent copies.  These operators
commute with the integrations in all other roles.  Consequently, if
`E_jz=0` for all `j`, then every successive use of Lemma 1.1 has the
required conditional centering.

### Corollary 1.2 (uniform rematching bounds)

For every `z in L_(2k)(mu^s)` satisfying `E_jz=0` for all `j`,

```text
||D_Nz||_(2k)<=K_k^s||z||_(2k),                     (1.8)
```

uniformly in `N`.  Moreover, for every centered
`z in L_(2k)(mu^s)`,

```text
||B_Nz||_(2k)<=K_k||z||_(2k).                       (1.9)
```

#### Proof

The identity

```text
D_N=S_(1,N)...S_(s,N)                               (1.10)
```

and `E_jS_(i,N)=S_(i,N)E_j` for `i!=j` permit `s`
successive applications of Lemma 1.1.  Formula (1.9) is its unconditional
case applied to the iid variables
`z(X_(1,l),...,X_(s,l))`.  QED.

The top-sector condition also makes `D_N` an `L_2` isometry.  Indeed, two
summands in (0.3) with different multi-indices have zero inner product:
choose a role in which the indices differ and integrate the coordinate
which occurs in only one of the two factors.  Hence

```text
||D_Nz||_2=||z||_2.                                  (1.11)
```

In particular `D_Ny` is nonzero for every `N`.

---

## 2. Every fixed even moment has the Gaussian/chaos limit

Let

```text
H_j=L2_0(mu;R)
```

in the real case.  The top `L_2` sector is the Hilbert tensor product
`H_1 tensor_2 ... tensor_2 H_s`.  Let `W_1,...,W_s` be independent
isonormal Gaussian processes over these Hilbert spaces.  For an algebraic
tensor

```text
z=sum_alpha a_alpha h_(1,alpha) tensor ... tensor h_(s,alpha)
```

define its decoupled Gaussian chaos by

```text
Z_z=sum_alpha a_alpha product_(j=1)^s W_j(h_(j,alpha)). (2.1)
```

This extends uniquely to every Hilbert tensor.  Indeed, the isometry

```text
E|Z_z|^2=||z||_2^2                                  (2.2)
```

gives the `L_2` extension.  Gaussian hypercontractivity, first for
finite-dimensional homogeneous polynomials and then by `L_2` closure,
gives for `p>=2`

```text
||Z_z||_p<=(p-1)^(s/2)||z||_2.                      (2.3)
```

Let `G_z` be the centered Gaussian variable with variance `||z||_2^2`.

### Proposition 2.1 (all fixed even moments)

Let `z in L_infinity(mu^s)` satisfy `E_jz=0` for all `j`.  For every fixed
even integer `p>=2`,

```text
||B_Nz||_p ->||G_z||_p,
||D_Nz||_p ->||Z_z||_p.                              (2.4)
```

The conclusion remains true if boundedness is replaced, for this one
`p`, by membership in a sufficiently high finite `L_q`; boundedness is
kept here because it is exactly what the joining application supplies.

#### Proof: common-label statistic

The random variables

```text
z(X_(1,l),...,X_(s,l)),             1<=l<=N,
```

are iid, centered, and bounded.  The scalar central limit theorem gives
`B_Nz -> G_z` in distribution.  Apply (1.9) with exponent `2p` to obtain

```text
sup_N ||B_Nz||_(2p)<infinity.                         (2.5)
```

Thus `(|B_Nz|^p)_N` is uniformly integrable, and the first convergence in
(2.4) follows.

#### Proof: a bounded finite tensor sum

Suppose first that

```text
z=sum_(alpha=1)^m a_alpha product_(j=1)^s h_(j,alpha), (2.6)
```

where all `h_(j,alpha)` are bounded and centered.  Then

```text
D_Nz=sum_(alpha=1)^m a_alpha product_(j=1)^s
       [N^(-1/2)sum_(l=1)^N h_(j,alpha)(X_(j,l))].   (2.7)
```

For each role, the finite vector of normalized sums in brackets converges
by the multivariate central limit theorem to the corresponding Gaussian
vector; the limiting vectors for distinct roles are independent.
Therefore (2.7) converges in distribution to `Z_z`.  Corollary 1.2 with
exponent `2p` gives

```text
sup_N ||D_Nz||_(2p)<infinity.                         (2.8)
```

Uniform integrability proves convergence of the `p`th absolute moments.

#### Proof: arbitrary bounded top-sector `z`

Bounded finite sums of centered pure tensors are dense in the top sector
in every finite `L_p`.  To see this without a tensor-density assumption,
approximate by bounded rectangular simple functions and apply the bounded
projection

```text
Pi_top=product_(j=1)^s(I-E_j).                        (2.9)
```

On a pure rectangle, `Pi_top` is the product of the centered one-role
factors.  Since `||Pi_top||_(L_p->L_p)<=2^s`, this proves the claim.

Choose bounded finite tensor sums `z_q` with

```text
||z-z_q||_p->0.                                      (2.10)
```

Corollary 1.2 yields

```text
sup_N||D_N(z-z_q)||_p<=K_(p/2)^s||z-z_q||_p.         (2.11)
```

Also `||z-z_q||_2->0`, and (2.3) gives

```text
||Z_z-Z_(z_q)||_p<=(p-1)^(s/2)||z-z_q||_2.          (2.12)
```

Use (2.11)--(2.12), then the finite-tensor conclusion, in the triangle
inequality for `L_p` norms.  First let `N->infinity` and then `q->infinity`.
This proves the second convergence in (2.4).  QED.

### Complex-valued audit

For complex `z`, regard `L2_0(mu;C)` as a real Hilbert space and apply the
joint real two-dimensional central limit theorem to real and imaginary
parts.  The limit `G_z` is a possibly noncircular centered complex Gaussian,
and `Z_z` is a complex-valued homogeneous degree-`s` polynomial in `s`
independent real Gaussian blocks.  The expansion in Lemma 1.1 already
covers complex variables.  Finite real-coordinate tensor sums are dense,
and Gaussian hypercontractivity applied to real and imaginary parts gives
the analogue of (2.3), with an immaterial absolute factor.  The proof above
therefore gives (2.4) with absolute moments in the complex case as well.

---

## 3. Every nonzero decoupled chaos has genuinely heavier moment growth

The fourth-moment gap in R-434 only bounds an exact scalar alignment away
from one.  The following lower-tail lemma is the additional ingredient
which forces the scalar all the way to zero.  It is valid for an arbitrary
nonzero Hilbert tensor, including infinite tensor rank.

### Lemma 3.1 (large moments of a nonzero decoupled chaos)

Let `s>=2`, let `H_1,...,H_s` be separable real Hilbert spaces, and let

```text
0!=z in H_1 tensor_2 ... tensor_2 H_s.
```

For the decoupled Gaussian chaos `Z_z` there are constants `a_z>0` and
`p_z<infinity` such that

```text
||Z_z||_p>=a_z p^(s/2)                               (3.1)
```

for every even integer `p>=p_z`.

#### Proof

Pure tensors have dense linear span, so choose unit vectors `h_j in H_j`
such that

```text
a=<z,h_1 tensor ... tensor h_s>!=0.                  (3.2)
```

Write

```text
W_j=g_j h_j+W'_j,                                    (3.3)
```

where `g_1,...,g_s` are independent standard normal variables and the
orthogonal Gaussian processes `W'_j` are jointly independent of all the
`g_j`.  Expanding the tensor according to the orthogonal decomposition
`H_j=R h_j direct_sum h_j^perp` gives, in `L_2` and hence after choosing
versions almost surely,

```text
Z_z=a product_(j=1)^s g_j
    +sum_(I proper subset [s])
       (product_(j in I)g_j) Z_I.                   (3.4)
```

Here each `Z_I` is a lower-order decoupled chaos in the orthogonal
processes `W'_j`; the finitely many `Z_I` are jointly independent of the
`g_j` and finite almost surely.  Choose `M<infinity` for which

```text
delta:=P(max_(I proper subset [s])|Z_I|<=M)>0.        (3.5)
```

On the event in (3.5) and on `t<=g_j<=2t` for every `j`, with `t>=1`, the
sum of the lower-order terms has absolute value at most

```text
M(2^s-1)(2t)^(s-1)<=M 2^(2s-1)t^(s-1).              (3.6)
```

Consequently, for

```text
t>=T_z:=max(1,2^(2s)M/|a|),                          (3.7)
```

equations (3.4)--(3.6) imply

```text
|Z_z|>=(|a|/2)t^s.                                  (3.8)
```

If `g` is standard normal and `t>=1`, then

```text
P(t<=g<=2t)
 >=(1/t)(2pi)^(-1/2)exp(-(t+1/t)^2/2)
 >=b t^(-1)exp(-t^2/2),                             (3.9)
```

where `b=(2pi)^(-1/2)exp(-3/2)>0`.  Independence in (3.3) and (3.5)
therefore gives

```text
P(|Z_z|>=(|a|/2)t^s)
 >=delta [b t^(-1)exp(-t^2/2)]^s.                  (3.10)
```

For an even integer `p>=T_z^2`, insert `t=sqrt(p)` into (3.10):

```text
||Z_z||_p
 >=(|a|/2)p^(s/2)
   delta^(1/p)b^(s/p)p^(-s/(2p))exp(-s/2).          (3.11)
```

The factor after `p^(s/2)` is bounded below by a positive constant for all
sufficiently large `p`.  This proves (3.1).  QED.

The proof only selects one nonzero pure-tensor coefficient of `z`; it does
not truncate `z`, assume finite rank, or require a largest singular value.
All remaining infinitely many tensor directions are absorbed into the
finite family of random coefficients `Z_I` in (3.4).

### Lemma 3.2 (comparison with the ordinary Gaussian limit)

For every nonzero real `z`,

```text
||G_z||_p<=||z||_2 sqrt(p),                           (3.12)
```

and hence, when `s>=2`,

```text
inf_(p even, p>=2) ||G_z||_p/||Z_z||_p=0.            (3.13)
```

#### Proof

Write `G_z=||z||_2 g` with `g` standard normal and use the standard
Gaussian moment estimate `||g||_p<=sqrt(p)`.  Combine this with Lemma 3.1:

```text
||G_z||_p/||Z_z||_p
 <=(||z||_2/a_z)p^((1-s)/2)->0.                      (3.14)
```

QED.

For complex `z`, `G_z` is a two-dimensional real Gaussian and satisfies
`||G_z||_p<=C||z||_2 sqrt(p)` for an absolute `C`.  The chaos `Z_z` is a
nonzero complex-valued real-multilinear Gaussian polynomial.  Choose real
unit directions in the `s` Gaussian blocks on which one of its complex
multilinear coefficients is nonzero.  The decomposition (3.4), the
triangle estimate (3.6), and the absolute-value tail bound (3.10) are
unchanged.  Thus (3.13) holds in the complex case.

---

## 4. Positive maps and proof of attenuation

We record explicitly the only property of positivity used below.

### Lemma 4.1 (Markov `L_p` contraction)

Let `P:L_infinity(Omega,pi)->L_infinity(Omega',pi')` be positive and
unital, and assume it preserves the state:

```text
integral_(Omega') Pg dpi'=integral_Omega g dpi       (4.1)
```

for bounded `g`.  Then, for every finite `p>=1` and bounded real or complex
`g`,

```text
||Pg||_p<=||g||_p.                                   (4.2)
```

#### Proof

Because the algebras are commutative, a positive unital map satisfies

```text
|Pg|<=P|g|.                                          (4.3)
```

Scalar Jensen for the convex function `t mapsto t^p` gives

```text
(P|g|)^p<=P(|g|^p).                                  (4.4)
```

Both inequalities can be checked after applying an arbitrary character of
the commutative codomain: its composition with `P` is a state, and the
ordinary scalar triangle and Jensen inequalities apply.  Thus they hold in
the C-star order; no normality or kernel representation is required.  Now
integrate (4.3)--(4.4) and use (4.1).  QED.

### Theorem 4.2 (all-moment attenuation)

Under (0.1)--(0.5), one has `c_N->0`.

#### Proof

Fix an even integer `p>=2`.  By Lemma 4.1 and (0.5),

```text
|c_N| ||D_Ny||_p
 =||P_N(B_Ny)||_p
 <=||B_Ny||_p.                                      (4.5)
```

The denominator is nonzero by (1.11).  Proposition 2.1 now yields

```text
limsup_(N->infinity)|c_N|
 <=||G_y||_p/||Z_y||_p.                              (4.6)
```

This is true for every fixed even `p`.  By Lemma 3.2 the infimum of the
right side over even `p` is zero.  Therefore

```text
limsup_N |c_N|=0,                                    (4.7)
```

which is (0.6).  QED.

Equivalently, given `epsilon>0`, first choose one even `p` for which the
Gaussian/chaos norm ratio is below `epsilon/2`.  With this `p` fixed,
Proposition 2.1 supplies an `N_0(p,y)` such that the finite-`N` ratio in
(4.5) is below `epsilon` for every `N>=N_0`.  This makes explicit that no
interchange of a moving moment order with the Cartesian-copy limit occurs.

---

## 5. Application to R-434 and provenance audit

Let `lambda` be a nonproduct proper-product joining of arity `r=s+1>=3`,
let `C` be its target-to-remote cochannel, and choose bounded centered real
`f` with

```text
y=Cf!=0.                                             (5.1)
```

Properness of all marginals containing the target and fewer than all
remote roles gives

```text
E_jy=0,                         1<=j<=s.             (5.2)
```

The product cochannel identity of R-434 is

```text
C^(tensor N)A_Nf=B_Ny.                              (5.3)
```

Consequently, if any state-preserving positive unital maps satisfy

```text
P_N C^(tensor N)A_Nf=c_ND_NCf,                      (5.4)
```

then Theorem 4.2 gives `c_N->0`.  This strictly improves the fourth-moment
bound

```text
limsup |c_N|<1                                       (5.5)
```

from R-434.

The canonical physical coordinate-permutation expectation from R-434 has

```text
H_NB_Ny=N^((1-s)/2)D_Ny,                            (5.6)
```

which is fully consistent with the theorem and exhibits one possible
vanishing scale.  The present argument does not prove that every Markov
alignment has the precise Hellinger coefficient in (5.6); it proves only
the sharp qualitative conclusion that no exact alignment can retain a
coefficient bounded away from zero.

If `lambda` is an off-diagonal cluster for a mixing transformation `T`,
then, as proved in R-434, `lambda^(tensor N)` is the same-row off-diagonal
cluster for `T^(tensor N)`.  All finite `N` may be embedded in the fixed
countable product `T^(tensor Natural)`.  The current proof changes none of
those time coordinates and introduces no new graph-limit assertion.
It is a distributional obstruction on the remote product marginal, valid
for arbitrary positive Markov maps; a fortiori it applies to maps with
physical centralizer provenance.

There is nevertheless no contradiction with a failed multiple-mixing row.
Neither twofold mixing nor the off-diagonal construction supplies maps
`P_N` with `|c_N|` bounded below.  Theorem 4.2 says that such a family could
not exist.  Therefore this all-moment theorem closes the scalar-alignment
question inside the Cartesian-copy mechanism but leaves the global order-
descent problem unresolved.

---

## 6. Adversarial audit

1. **Infinite rank.**  Proposition 2.1 uses `L_p` approximation with
   constants uniform in `N`.  Lemma 3.1 does not replace `y` by a finite-
   rank tensor; it selects one nonzero coefficient and retains all other
   directions in the random variables `Z_I`.
2. **Uniform integrability.**  The moment convergence at order `p` uses the
   uniform `2p` bounds (1.8)--(1.9).  Boundedness of `y` supplies every
   finite moment required.
3. **Signs and complex scalars.**  Equation (4.5) uses absolute norms, so
   no positivity of `c_N` is assumed.  The complex-valued audit after
   Proposition 2.1 and Lemma 3.2 covers nonreal `y` and `c_N`.
4. **Map domains.**  Only bounded variables are passed through `P_N`.
   Lemma 4.1 proves the needed `L_p` estimate directly on `L_infinity`; no
   unproved extension of a nonnormal map is invoked.
5. **Limit order.**  The argument never chooses `p=p(N)`.  Inequality
   (4.6) is obtained separately for every fixed `p`, and its deterministic
   infimum is then taken.
6. **Arity.**  The heavy-growth exponent is `s/2`; comparison with the
   Gaussian exponent `1/2` is strict exactly when `s>=2`, i.e. joining
   arity `r>=3`.  No arity-five hierarchy is used.
7. **Fixed system and graph origin.**  Cartesian products preserve the
   given off-diagonal row, but `D_Ny` is not claimed to be a new orbit
   response.  No coordinate permutation is identified with a power of
   `T`.
8. **Exact scope.**  The theorem addresses exact scalar alignments.  It
   does not by itself give a quantitative conclusion for approximate
   alignments unless their `L_p` errors are controlled at the fixed high
   moment selected in the proof.

### Concrete stresses

- If `y=rho product_(j=1)^s chi_j`, where the `chi_j` are centered signs,
  then

  ```text
  Z_y=rho product_(j=1)^s g_j,
  ||G_y||_p/||Z_y||_p=||g||_p^(1-s)->0.              (6.1)
  ```

  This is the hard/noisy parity response and makes the exponent separation
  exact.
- Infinite tensor rank does not soften the conclusion.  On two Bernoulli
  sequence spaces let `(r_k)` and `(q_k)` be their Rademacher coordinates
  and choose an `l_1` sequence `(a_k)` with infinitely many nonzero terms.
  Then

  ```text
  y(x,u)=sum_k a_k r_k(x)q_k(u)                      (6.2)
  ```

  is bounded, top-sector centered, and has infinite Hilbert rank, while
  its chaos is `sum_k a_k g_k h_k`.  Lemma 3.1 may select any nonzero
  `a_k`; all other infinitely many summands remain in the orthogonal random
  coefficient and cannot restore Gaussian `sqrt(p)` growth.

**Status.**  The proposed strengthening is true.  Every exact state-
preserving positive-unital common-to-independent Cartesian alignment has
coefficient tending to zero.  The proof is valid for arbitrary nonzero
bounded top-sector tensors, including infinite rank, and for every arity
`r>=3`.
