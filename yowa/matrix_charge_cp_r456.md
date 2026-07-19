# R-456: matrix-amplified charge packing and the GHZ/product fidelity cost

## 0. Scope and verdict

R-443 packages the `N^(s-1)` Fourier-charge rematchings of a Cartesian
copy channel into one exact Plancherel isometry.  R-449 shows that all of
those rematchings, rather than one aligned statistic, are needed to recover
the independently rematched chaos.  This note asks whether matrix-valued
observables and complete positivity can retain the whole frame without the
scalar coefficient

```text
beta_N=N^((1-s)/2),                 s=r-1>=2.          (0.1)
```

They cannot.  The charge formula is exactly the Fourier transform of the
diagonal-copy isometry

```text
V_s e_u=e_u^(tensor s).                              (0.2)
```

The common/GHZ unit vector and the independent product unit vector have
inner product `beta_N`.  Matrix amplification tensors (0.2) with an
identity and leaves this angle unchanged.  A state-preserving completely
positive map is an `L2` contraction at every matrix level; if it retains
the common vector with norm one, its coefficient on the independent vector
is therefore exactly `beta_N`.  Postselection can normalize that
coefficient to one only on an event of mass `beta_N^2`; summing the
`beta_N^(-2)=N^(s-1)` charge sectors merely restores total mass one.

Thus nonzero Fourier charges can be stored as off-diagonal corners of a
positive matrix, but they cannot be extracted as positive scalar channels
for free.  The result closes a matrix/CP loophole in the rematching route;
it does not use, or prove, the missing one-`T` origin theorem.

## 1. Diagonal copying and its Fourier resolution

Let `K=C^N` with orthonormal basis `(e_u)_(u in Z/NZ)`, and let

```text
V=V_s:K->K^(tensor s),
Ve_u=e_u^(tensor s).                                  (1.1)
```

This is an isometry.  Put

```text
Omega=N^(-1/2)sum_u e_u,
G=VOmega=N^(-1/2)sum_u e_u^(tensor s),
P=Omega^(tensor s).                                   (1.2)
```

The letters `G` and `P` stand for the aligned GHZ/common vector and the
independently rematched product vector.  Direct counting gives

```text
<G,P>=N * N^(-1/2)N^(-s/2)=beta_N.                   (1.3)
```

Let `omega=exp(2 pi i/N)` and use the Fourier basis

```text
e_hat_q=N^(-1/2)sum_u omega^(-qu)e_u.                 (1.4)
```

### Proposition 1.1 (complete charge frame)

For every `q in Z/NZ`,

```text
V e_hat_q
 =beta_N sum_(q_1+...+q_s=q)
        e_hat_(q_1) tensor ... tensor e_hat_(q_s).    (1.5)
```

There are exactly `N^(s-1)=beta_N^(-2)` mutually orthogonal summands on
the right, so (1.5) has norm one.

#### Proof

Insert the inverse Fourier expansion of every `e_u` into (1.1).  The
coefficient of `e_hat_(q_1) tensor ... tensor e_hat_(q_s)` is

```text
N^(-(s+1)/2) sum_u omega^(u(q_1+...+q_s-q)).          (1.6)
```

The character sum is `N` when the displayed charge vanishes and zero
otherwise.  Its nonzero value is `N^((1-s)/2)=beta_N`.  Orthogonality and
the count of solutions of one linear equation over `Z/NZ` complete the
proof.  QED.

Formula (1.5) is precisely the R-443 product-cochannel formula after the
base response vector is suppressed.  It shows why charge multiplicity is
an isometry rather than an amplification.

## 2. Complete amplification does not change the angle

Let `E` be an arbitrary Hilbert space.  The amplified copy map

```text
V tensor I_E:K tensor E->K^(tensor s) tensor E       (2.1)
```

is again an isometry.  For every unit `xi in E`,

```text
<(G tensor xi),(P tensor xi)>=beta_N.                 (2.2)
```

Thus no matrix size or ancillary system changes the common/product
fidelity.

The following elementary contraction lemma is the exact equality case
needed below.

### Lemma 2.1 (retained common vector fixes the product coefficient)

Let `L:H->Z` be a contraction, let `g,p in H` be unit vectors, and suppose
`||Lg||=1`.  Then

```text
L^*Lg=g,
<Lg,Lp>=<g,p>.                                        (2.3)
```

In particular, if `Lg=z` is unit and the component of `Lp` along `z` is
`c z`, then `c=<g,p>`.

#### Proof

The positive contraction `I-L^*L` satisfies

```text
<(I-L^*L)g,g>=1-||Lg||^2=0.
```

Its positive square root therefore kills `g`, so `L^*Lg=g`.  Pairing this
identity with `p` gives (2.3).  QED.

Apply the lemma with `g=G tensor xi` and `p=P tensor xi`.  At every
amplification level, any contraction which retains the common vector
isometrically has independent-vector coefficient exactly `beta_N`.

There is also a stable version.  If `alpha=||Lg||>0` and
`z=Lg/alpha`, put `delta=1-alpha^2`.  Positivity of `I-L^*L` and
Cauchy--Schwarz for its quadratic form give

```text
|<z,Lp>-<g,p>/alpha|<=sqrt(delta)/alpha.              (2.4)
```

Hence near-isometric retention cannot produce a coefficient bounded away
from `beta_N` without paying a nonvanishing norm defect.

## 3. Why state-preserving CP maps fall under the lemma

Let `(M,phi)` and `(N,psi)` be finite or commutative probability von
Neumann algebras, and let

```text
E:M->N
```

be unital, completely positive, and state preserving:
`psi(Ea)=phi(a)`.  Kadison--Schwarz gives

```text
E(a)^*E(a)<=E(a^*a),
||E(a)||_(L2(psi))<=||a||_(L2(phi)).                  (3.1)
```

The same statement holds for every matrix amplification with the product
of the state and normalized matrix trace.  Thus `E` induces precisely the
complete family of Hilbert contractions covered by Lemma 2.1.

Classical conditional expectations and Markov kernels are special cases.
Passing from scalar functions to `M_k`-valued functions therefore cannot
improve the coefficient in (1.3) while the common response remains an
equality case of (3.1).

The copy isometry itself has the completely positive Schrödinger map

```text
Gamma(A)=VAV^*,                                       (3.2)
```

and the unital compression in the opposite (Heisenberg) direction

```text
Gamma^*(B)=V^*BV.                                     (3.3)
```

They saturate the calculation:

```text
V^*G=Omega,
V^*P=beta_N Omega.                                    (3.4)
```

There is no hidden CP loss beyond the geometric common/product angle, but
there is also no CP gain.

## 4. Positive matrix packing versus signed charge extraction

Fourier modes can indeed be stored inside a positive matrix.  If
`x_u>=0` are scalar functions, let `F` be the unitary Fourier matrix and
put

```text
CalC(x)=F^* diag(x_0,...,x_(N-1))F.                   (4.1)
```

Then `CalC(x)>=0`, and its `(j,k)` entry is the `(j-k)` Fourier charge of
the list `(x_u)`.  Applying a classical Markov operator entrywise preserves
positivity by complete positivity.

For `q!=0`, however, taking only the `q`th off-diagonal is not a positive
scalar operation.  Every positive `2 by 2` corner obeys

```text
|phi(a_(jk))|^2<=phi(a_(jj))phi(a_(kk))               (4.2)
```

for every positive scalar functional `phi`.  Summing (4.2) over the
`N^(s-1)` charge corners is exactly the Bessel/Plancherel normalization in
Proposition 1.1.  Giving each corner coefficient one would require total
diagonal mass at least `N^(s-1)`; state normalization divides its amplitude
by the square root and restores `beta_N`.

Equivalently, projecting `P` onto the diagonal-copy range has

```text
||VV^*P||^2=||V^*P||^2=beta_N^2.                     (4.3)
```

One may postselect this range and renormalize the surviving vector to
`G`, but the success probability is `beta_N^2`.  There are
`beta_N^(-2)` orthogonal translated charge sectors, so accepting all of
them has probability one while forgetting which sector occurred.  This is
the matrix version of the scalar selector/attenuation ledger.

## 5. Relation to the physical hierarchy and stress test

On the persistent Cartesian word sector, the physical forward cochannel
plays the role of `V`: one source word is copied to the same word in every
remote role.  The independently rematched statistic plays the role of
`P`.  R-442's exact adjoint identity is (3.4) with the base cochannel
payload restored.  R-443's cyclic Fourier formula is (1.5), and R-449's
complete rematching count is `beta_N^(-2)`.

Hard parity realizes the diagonal-copy geometry exactly.  Its conditional
expectation is a classical positive Markov map, hence all its matrix
amplifications are CP and saturate (1.3)--(4.3).  Although this static
secret-sharing law is not asserted to be a one-`T` off-diagonal cluster,
it is an exact adversarial model for every claim based only on matrix
positivity, complete boundedness, charge packing, or Stinespring dilation.

Therefore a noncommutative amplification does not supply the missing
common-to-independent physical bridge.  A successful route must use an
additional identity peculiar to powers of the one mixing transformation;
it cannot obtain a dimension-free coefficient merely by storing signed
Fourier modes in positive matrix corners.  No unrestricted order descent
is claimed.
