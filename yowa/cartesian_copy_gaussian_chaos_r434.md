# R-434: Cartesian-copy Gaussianization, decoupled chaos, and the coordinate-permutation boundary

## 0. Scope and conclusion

Let `r=s+1>=3` and let `lambda` be a nonproduct `r`-fold joining of
`(X,mu,T)` such that every proper role marginal is the corresponding product
measure.  Distinguish role zero and let

```text
C:L2(mu)->L2(mu^s)
```

be its target-to-remote cochannel.  Choose a bounded centered real `f` for
which

```text
y=Cf!=0.
```

For the `N`-fold Cartesian power of the joining, average `f` over the `N`
target coordinates.  The product cochannel sends this source average
*exactly* to the matched-copy average of `y`:

```text
C^(tensor N) A_Nf=B_Ny.                                (0.1)
```

There is a second statistic, obtained by rematching the Cartesian copy
index independently in each of the `s` remote roles:

```text
D_Ny=(A_N^(tensor s))y.                               (0.2)
```

The main conclusions are these.

1. For every nonzero bounded top-sector response, with no finite-rank
   assumption,

   ```text
   E(B_Ny)^4 ->3||y||_2^4,
   E(D_Ny)^4 ->E Z_y^4>3||y||_2^4.                    (0.3)
   ```

   Here `Z_y` is the decoupled Gaussian chaos associated with the Hilbert
   tensor `y`.  Unlike R-418/R-423, this uses ordinary independent Cartesian
   copies, so it holds for every `r>=3`; no recursive proper-face hierarchy
   and no `r>=5` hypothesis are needed.
2. Consequently no state-preserving positive unital map can send `B_Ny`
   to `D_Ny` for all sufficiently large `N`.  In fact the `L4` alignment
   error has a fixed positive lower bound.
3. The Cartesian power has a large physical centralizer.  Independently
   average coordinate permutations in all remote roles.  The resulting
   state-preserving Markov conditional expectation `H_N` satisfies exactly

   ```text
   H_NB_Ny=beta_ND_Ny,
   beta_N=N^((1-s)/2).                                 (0.4)
   ```

   This is the Hellinger affinity between the uniform diagonal copy-index
   law and the uniform product copy-index law.  It is sharp inside the
   convex hull of coordinate permutations: if such a convex combination
   maps `B_Ny` to `cD_Ny`, then `c=beta_N`.
4. If `lambda` is an off-diagonal cluster of powers of one mixing `T`, then
   `lambda^(tensor N)` is the off-diagonal cluster of the same time row for
   `T^(tensor N)`.  All `N` can even be placed in the one fixed countable
   Cartesian power `T^(tensor Natural)`, which is mixing and standard.
   Nevertheless `beta_N->0`, while no norm-one positive rematching exists.

Thus Cartesian-copy Gaussianization removes both the arity-five and
infinite-rank limitations of the fourth-law calculation.  It does not
produce the missing nonattenuating positive bridge: the strongest canonical
coordinate-centralizer comparison is exactly the vanishing Hellinger
coefficient (0.4).

---

## 1. The response of a proper-product joining

Disintegrate `lambda` with role zero as target.  Its cochannel is

```text
Cf(x_1,...,x_s)
 =E_lambda(f(X_0)|X_1=x_1,...,X_s=x_s).               (1.1)
```

Because `lambda` is nonproduct, some bounded centered real `f` has
`Cf!=0`.  Indeed, if `Cf=0` for every bounded centered `f`, then `X_0` is
independent of the full remote coalition.  The remote marginal is already
`mu^s`, so `lambda=mu^r`.

Put `y=Cf`.  Conditional Jensen gives

```text
||y||_infinity<=||f||_infinity.                       (1.2)
```

For every proper set `J subsetneq {1,...,s}`,

```text
E(y|X_j,j in J)
 =E_lambda(f(X_0)|X_j,j in J)=0,                      (1.3)
```

because the marginal on `{0} union J` is product.  Hence

```text
y in T_4:=intersection_(j=1)^s ker E_j subset L4(mu^s), (1.4)
```

where `E_j` integrates the `j`th remote role.  In particular `y` is a
genuine Hilbert tensor in

```text
H_1 tensor_2 ... tensor_2 H_s,
H_j=L2_0(mu).                                         (1.5)
```

---

## 2. Cartesian powers and the exact cochannel identity

For `N>=1`, let

```text
X_N=X^N,          mu_N=mu^N,          T_N=T^(tensor N),
lambda_N=lambda^(tensor N).                           (2.1)
```

The `ell`th independent copy of `lambda` has coordinates
`(X_(0,ell),...,X_(s,ell))`.  Grouping equal roles over `ell` makes
`lambda_N` an `r`-fold joining of `(X_N,mu_N,T_N)`.  Every proper role
marginal is product, and `lambda_N` is nonproduct.

The conditional law of the target vector given all remote role vectors is
the product of the `N` one-copy conditional laws.  Therefore its cochannel
is

```text
C_N=C^(tensor N):L2(mu^N)->L2((mu^N)^s).              (2.2)
```

This equality first holds on bounded simple tensors and extends by density
and contractivity.

Let

```text
j_ell h(x_1,...,x_N)=h(x_ell),
L_ell z((x_(i,k))_(i,k))=z(x_(1,ell),...,x_(s,ell)).  (2.3)
```

Then the product conditional kernel gives the exact coordinate identity

```text
C_N j_ell h=L_ell Ch.                                 (2.4)
```

Define the normalized source and matched response averages

```text
A_Nh=N^(-1/2)sum_(ell=1)^N j_ell h,                   (2.5)
B_Nz=N^(-1/2)sum_(ell=1)^N L_ell z.                   (2.6)
```

Summing (2.4) proves

```text
C_NA_Nf=B_NCf=B_Ny.                                   (2.7)
```

This is a literal Markov cochannel identity, not a Hilbert-space model.

For independently chosen copy indices

```text
v=(v_1,...,v_s) in [N]^s,
M_vz=z(x_(1,v_1),...,x_(s,v_s)),                      (2.8)
```

put

```text
D_Nz=N^(-s/2)sum_(v in [N]^s)M_vz
    =(A_N^(tensor s))z.                               (2.9)
```

Both `B_N` and `D_N` are isometries on the Hilbert top sector.  Their
overlap is

```text
B_N^*D_N=beta_NI,
beta_N=N^((1-s)/2),                                   (2.10)
```

because only the `N` constant tuples `v=(ell,...,ell)` survive.

### 2.1 Preservation of off-diagonal origin

Suppose, after a common time normalization, that

```text
lambda_m=(x,T^(p_1(m))x,...,T^(p_s(m))x)_*mu
   ->lambda.                                          (2.11)
```

The corresponding off-diagonal joining of `T_N` is exactly

```text
(lambda_m)^(tensor N),                                (2.12)
```

because the `N` source coordinates are independent.  Finite products
preserve weak convergence on standard probability spaces, so

```text
(lambda_m)^(tensor N)->lambda^(tensor N).             (2.13)
```

Thus no graph-origin tag is lost at any fixed Cartesian power.

---

## 3. Full `L4` Gaussian/chaos theorem

Put

```text
sigma^2=||y||_2^2,             m_4=||y||_4^4.
```

The variables `(L_ell y)_(ell<=N)` are iid centered under the remote
product marginal.  Direct fourth-moment expansion gives

```text
E(B_Ny)^4
 =3(1-1/N)sigma^4+(1/N)m_4
 =3sigma^4+(m_4-3sigma^4)/N.                          (3.1)
```

In particular,

```text
||B_Ny||_4<=3^(1/4)||y||_4.                           (3.2)
```

We next treat the independently rematched statistic without assuming that
`y` has finite tensor rank.

### Lemma 3.1 (one-role conditional bound)

Let `z in L4(mu times nu)` satisfy

```text
integral z(x,u)dmu(x)=0       for nu-a.e. u.           (3.3)
```

On `X^N times U`, define

```text
S_Nz=N^(-1/2)sum_(ell<=N)z(x_ell,u).
```

Then

```text
||S_Nz||_4<=3^(1/4)||z||_4.                           (3.4)
```

#### Proof

For fixed `u`, the summands are iid centered.  Therefore

```text
E_x(S_Nz)^4
 =(1/N)E_xz^4+3(1-1/N)(E_xz^2)^2
 <=3E_xz^4.                                           (3.5)
```

Integrate in `u`.  QED.

### Proposition 3.2 (uniform independent-rematching bound)

For every `z in T_4`,

```text
||D_Nz||_4<=3^(s/4)||z||_4.                           (3.6)
```

#### Proof

Replace the role coordinates by their `N`-copy averages one role at a
time.  Top-sector centering in every untouched role is preserved, and
centering in the role currently averaged is exactly (3.3).  Apply Lemma
3.1 at each of the `s` steps.  QED.

Let `gamma_j` be independent isonormal Gaussian processes over
`H_j=L2_0(mu)`.  For a finite tensor sum define

```text
Z_z=<z,gamma_1 tensor ... tensor gamma_s>.            (3.7)
```

Successive Gaussian fourth-moment estimates give

```text
E Z_z^4<=3^s||z||_2^4,                                (3.8)
```

so (3.7) extends continuously from the Hilbert tensor product to `L4`.

### Lemma 3.3 (strict fourth chaos gap)

If `s>=2` and `z!=0`, then

```text
E Z_z^4>3||z||_2^4.                                  (3.9)
```

#### Proof

Condition on the first `s-1` Gaussian blocks.  The last block is linear, so
`Z_z` is conditionally centered Gaussian with random conditional variance
`V>=0`.  Hence

```text
E Z_z^4=3EV^2,             EV=||z||_2^2.             (3.10)
```

Flatten `z` in its first role as the nonzero Hilbert--Schmidt operator

```text
L:H_1->H_2 tensor_2 ... tensor_2 H_s.                 (3.11)
```

Conditioning on `gamma_1` and averaging the intermediate Gaussian blocks
gives

```text
E(V|gamma_1)=||L gamma_1||^2.                         (3.12)
```

The Hilbert-valued Gaussian `L gamma_1` is well defined because `L` is
Hilbert--Schmidt, and

```text
Var(||L gamma_1||^2)=2||L^*L||_(HS)^2>0.             (3.13)
```

Thus `Var(V)>0`; strict Jensen in (3.10) proves (3.9).  QED.

### Theorem 3.4 (Cartesian Gaussian/chaos limit)

For every nonzero `z in T_4`,

```text
E(B_Nz)^4 ->3||z||_2^4,
E(D_Nz)^4 ->E Z_z^4>3||z||_2^4.                      (3.14)
```

#### Proof

The first convergence is (3.1).  Bounded finite sums of centered pure
tensors are dense in `T_4` in `L4`: approximate by bounded rectangles and
apply

```text
Pi_top=product_(j=1)^s(I-E_j).                        (3.15)
```

For such a finite tensor sum `z_q`, the multivariate iid central limit
theorem in each role, with independence between roles, gives

```text
D_Nz_q -> Z_(z_q)             in distribution.       (3.16)
```

The factors in `z_q` are bounded, so the normalized coordinate sums have
uniform moments of every fixed finite order.  Hence the fourth powers in
(3.16) are uniformly integrable and

```text
E(D_Nz_q)^4 ->E Z_(z_q)^4.                            (3.17)
```

Proposition 3.2 controls `D_N(z-z_q)` in `L4`, uniformly in `N`, and (3.8)
controls `Z_z-Z_(z_q)` in `L4`.  First choose `q` and then let `N` tend to
infinity in (3.17).  This proves the second convergence.  Strictness is
Lemma 3.3.  QED.

The proof uses ordinary iid copies.  The arity-five restriction in the
proper-face recursion is absent because every collection of distinct copy
indices is genuinely independent, not merely a proper family among `r`
parallel faces.

---

## 4. Stable positive-alignment obstruction

For the actual response `y=Cf`, define

```text
delta_y=E Z_y^4-3||y||_2^4>0,
M_y=3^(s/4)||y||_4.                                   (4.1)
```

### Theorem 4.1

Let `P_N` be any state-preserving positive unital map between the ambient
remote probability algebras.  Then

```text
liminf_(N->infinity)||P_NB_Ny-D_Ny||_4
 >=delta_y/(4M_y^3)>0.                                (4.2)
```

In particular, for all sufficiently large `N`, no such map satisfies

```text
P_NB_Ny=D_Ny.                                         (4.3)
```

#### Proof

Conditional Jensen gives

```text
(P_NB_Ny)^4<=P_N((B_Ny)^4),
||P_NB_Ny||_4<=||B_Ny||_4<=M_y.                       (4.4)
```

For real `g,h`,

```text
|Eg^4-Eh^4|
 <=||g-h||_4 (||g||_4+||h||_4)
                  (||g||_4^2+||h||_4^2).             (4.5)
```

Therefore

```text
E(D_Ny)^4-E(B_Ny)^4
 <=4M_y^3||P_NB_Ny-D_Ny||_4.                         (4.6)
```

Let `N` tend to infinity and use Theorem 3.4.  QED.

This excludes arbitrary state-preserving Markov maps, not only maps made
from coordinate permutations.  The orientation is essential: fourth
moments do not exclude a positive map in the reverse direction.

If an exact scalar alignment

```text
P_NB_Ny=c_ND_Ny                                      (4.7)
```

does hold, the same Jensen calculation gives

```text
|c_N|<= {E(B_Ny)^4/E(D_Ny)^4}^(1/4),                 (4.8)

limsup_N |c_N|
 <=q_y:={3||y||_2^4/E Z_y^4}^(1/4)<1.               (4.9)
```

Thus arbitrary Markov comparisons have a fixed asymptotic gap from
coefficient one.  Formula (4.9) alone does not force their coefficients to
vanish; the vanishing and its sharp value for physical coordinate
permutation averages are proved next.

**Subsequent strengthening (R-436).**  Applying the same Jensen argument
at every fixed even moment, rather than only at the fourth moment, does
force `c_N->0` for arbitrary exact state-preserving positive-unital
alignments.  The needed facts are that `B_Ny` converges in every fixed
moment to an ordinary Gaussian, `D_Ny` converges in every fixed moment to
the decoupled chaos, and every nonzero order-`s>=2` decoupled chaos has
`L_p` growth at least of order `p^(s/2)`.  The infinite-rank and uniform-
integrability proof is in `all_moment_markov_attenuation_r436.md`.

---

## 5. Coordinate permutations: an exact physical comparison with Hellinger loss

The Cartesian product system has a physical copy-index symmetry.  Let

```text
G_N=(S_N)^s
```

act on the remote product by independently permuting the `N` coordinates
inside each remote role.  Every group element is a measure-preserving
automorphism commuting with `(T_N)^(tensor s)`.  Let `U_g` be its pullback
and put

```text
H_N=|G_N|^(-1)sum_(g in G_N)U_g.                      (5.1)
```

Then `H_N` is a positive unital state-preserving idempotent: the conditional
expectation onto the separately permutation-invariant algebra.

### Proposition 5.1 (exact centralizer attenuation)

For every `z in T_4`,

```text
H_NB_Nz=beta_ND_Nz,
beta_N=N^((1-s)/2).                                   (5.2)
```

#### Proof

For a fixed matched coordinate `ell`, independent uniform permutations send
`ell` to a uniform tuple `v in [N]^s`.  Hence

```text
H_NL_ell z=N^(-s)sum_(v in [N]^s)M_vz.               (5.3)
```

Sum (5.3) over the `N` values of `ell`, multiply by `N^(-1/2)`, and compare
with the normalization `N^(-s/2)` in `D_N`.  The coefficient is
`N^(1/2-s+s/2)=N^((1-s)/2)`.  QED.

The two copy-index laws are

```text
q_N(v)=N^(-1)1_(v_1=...=v_s),
p_N(v)=N^(-s).                                        (5.4)
```

Their Hellinger affinity is

```text
sum_v sqrt(q_N(v)p_N(v))=N^((1-s)/2)=beta_N,          (5.5)
```

exactly (5.2).

For the physical response this combines with (2.7) to give the exact
positive centralizer identity

```text
H_NC_NA_Nf=beta_ND_NCf.                              (5.5a)
```

Thus Cartesian coordinate symmetry really does construct a
common-to-independent Markov comparison; what it does not construct is a
coefficient bounded away from zero.

### Proposition 5.2 (rigidity in the permutation convex hull)

Let

```text
P=sum_(g in G_N)rho(g)U_g,
rho(g)>=0,       sum_g rho(g)=1.                      (5.6)
```

If, for nonzero `z`,

```text
PB_Nz=cD_Nz,                                          (5.7)
```

then

```text
c=beta_N.                                             (5.8)
```

#### Proof

Haar averaging gives `H_NU_g=H_N`, hence `H_NP=H_N`.  The statistic
`D_Nz` is invariant under `G_N`.  Apply `H_N` to (5.7) and use (5.2):

```text
cD_Nz=H_NPB_Nz=H_NB_Nz=beta_ND_Nz.                   (5.9)
```

Since `D_N` is an isometry and `z!=0`, (5.8) follows.  QED.

A single tuple of permutations sends the matched average to another
perfect-matching average.  Its `N` summands remain iid and its fourth moment
is still (3.1); it cannot equal the independently rematched chaos for large
`N`.  Averaging all matchings produces the latter only after the coefficient
`beta_N` is paid.

The coefficient in (5.2) is larger by a factor `N` than the
`N^(-(s+1)/2)` selector-free face channel of R-409.  There is no
normalization conflict.  The permutation operator transports all `N`
matched summands before averaging, whereas the R-409 channel conditionally
selects one common input face for each product label and then forgets that
selection.  The Cartesian symmetry attains the diagonal/product Hellinger
scale, but that scale still tends to zero for every `s>=2`.

Theorem 4.1 also shows that no more elaborate data-dependent
state-preserving Markov use of the Cartesian centralizer can improve (5.2)
to coefficient one for all large `N`.

---

## 6. One fixed countable Cartesian power

The limit `N->infinity` need not be interpreted as changing the ambient
transformation at every step.  Put

```text
X_infty=X^Natural,
mu_infty=mu^Natural,
T_infty=T^(tensor Natural),
lambda_infty=lambda^(tensor Natural).                 (6.1)
```

Countable products of standard probability spaces are standard.  If `T`
is mixing, then `T_infty` is mixing: verify the correlation limit first for
cylinder sets, where it reduces to mixing of a fixed finite Cartesian
power, and extend to all measurable sets by uniform symmetric-difference
approximation.

If (2.11) holds, then on every finite cylinder

```text
(lambda_m)^(tensor Natural)->lambda^(tensor Natural), (6.2)
```

so (6.2) holds weakly on the countable product.  Thus `lambda_infty` is the
off-diagonal cluster of the same separated time row for the one fixed
mixing transformation `T_infty`.

For every `N`, define `A_N,B_N,D_N,H_N` using the first `N` Cartesian
coordinates and let all permutations fix the remaining coordinates.  Then
all identities and moment limits above coexist inside this single standard
mixing system.  What fails uniformly is exactly

```text
H_NB_Ny=beta_ND_Ny,             beta_N->0.            (6.3)
```

The source observables `A_Nf`, the matched responses `B_Ny`, and the
coordinate-permutation algebras all move with `N`.  Ordinary twofold mixing
has no uniformity over this moving family.

---

## 7. Adversarial checks and exact frontier

1. **Hard Latin/parity response.**  If `Cf` is a pure tensor, then `B_Ny`
   converges to a scalar Gaussian while `D_Ny` converges to a product of
   independent Gaussians.  The strict fourth gap and the coefficient
   `beta_N` are explicit.  Thus deterministic one-copy response does not
   make Cartesian rematching positive at norm one.
2. **Soft noisy parity.**  Multiplying the pure tensor response by any
   `0<|rho|<1` scales both statistics and preserves strictness.  No
   multiplicative-domain endpoint is being assumed.
3. **Infinite tensor rank.**  Finite tensors occur only as an `L4`-dense
   proof class.  Bounds (3.2), (3.6), and (3.8) are uniform in `N`, so no
   approximation error depends on the moving copy number.
4. **Off-diagonal provenance.**  Equations (2.11)--(2.13) and (6.2) preserve
   the exact graph-cluster origin.  No arbitrary invariant joining is
   substituted for the given cluster.
5. **Configuration quantifiers.**  Cartesian rematching changes copy-track
   indices, not the integer time tuple.  `D_Ny` is not furnished as a
   separated-time response of the original `T`; it is a function on the
   remote Cartesian product marginal.  Treating a coordinate permutation as
   a power of `T_infty` would be false.
6. **No hidden order descent.**  The identity
   `C_NA_Nf=B_Ny` retains the common copy index.  Formula (5.2) is the only
   canonical positive passage to independent copy indices, and its
   coefficient vanishes.  Rescaling by `beta_N^(-1)` destroys Markov
   contractivity and Jensen's inequality.

**Status.**  Completed exact Cartesian-copy cochannel identity,
infinite-rank Gaussian/chaos theorem for every arity `r>=3`, fixed-system
origin audit, and coordinate-centralizer classification.  The construction
does not yield a nonattenuating positive common-to-independent comparison
and therefore does not prove unrestricted multiple mixing.
