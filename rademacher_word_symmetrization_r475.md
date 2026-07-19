# R-475: Rademacher word symmetrization and separable sketches

## 0. Scope and outcome

Fix a physical complete-grid hierarchy of arity `r=s+1>=5`.  Let

```text
W_d=[r]^d,                 N=|W_d|,
A_dh=N^(-1/2)sum_(u in W_d)J_uh.                    (0.1)
```

This note adds external flat Rademacher coefficients to the persistent
word cells.  The random coefficients give a full central limit theorem
using only pairwise cell independence; they bypass every higher incidence
sector of R-446.  They also give an exact separable-sketch representation
of the common-word statistic.  The normalization of that representation
is, however, precisely the familiar Hellinger factor
`N^((1-s)/2)`.  Repetition can statistically reconstruct the common
statistic, but it does not give a state-preserving scalar channel or lower
the number of physical roles.

The coefficient randomness is an auxiliary proof device.  Treating it as
a common dynamical label would add a common factor to proper marginals;
treating it rolewise gives independent labels and the attenuation below.

## 1. A universal signed complete-grid CLT

Let `(epsilon_u)_(u in W_d)` be iid fair signs, independent of `eta_d`, and
put

```text
A_d^epsilon h=N^(-1/2)sum_u epsilon_u J_uh.          (1.1)
```

### Proposition 1.1 (joint conditional Rademacher CLT)

For every fixed finite family of bounded real functions
`h_1,...,h_k`, the vector

```text
(A_d^epsilon h_1,...,A_d^epsilon h_k)                (1.2)
```

converges under `eta_d tensor P_epsilon` to the centered Gaussian vector
with covariance `int h_i h_j dmu`.

#### Proof

For `a=(a_1,...,a_k)` put `h=sum_i a_i h_i`.  Conditional on the cell
array,

```text
E_epsilon exp(it A_d^epsilon h)
 =product_u cos(t h(x_u)/sqrt(N)).                   (1.3)
```

Uniformly for bounded `h`,

```text
log product_u cos(t h(x_u)/sqrt(N))
 =-t^2(2N)^(-1)sum_u h(x_u)^2+O_(t,h)(N^(-1)).      (1.4)
```

Distinct persistent cells have product law.  Hence

```text
Var_eta[N^(-1)sum_u h(x_u)^2]
 =N^(-1)Var_mu(h^2),                                (1.5)
```

and the empirical second moment converges in `L2` to `int h^2dmu`.
Equations (1.3)--(1.5), followed by Cramer--Wold, prove the claim.  No
moment above two and no outer-face product assertion is used.

The same proof applies to the common-word array on `s` product roles.  If
`y in L-infinity(mu^s)` and

```text
B_d^epsilon y=N^(-1/2)sum_u epsilon_u
                    J_u^(tensor s)y,                (1.6)
```

then the word variables at two distinct addresses have product law, and

```text
B_d^epsilon y => Normal(0,||y||_2^2).               (1.7)
```

Polarization gives the joint isonormal statement for finitely many `y`.

The conclusion is deliberately for the coefficient-averaged law.  From
convergence of the averaged characteristic function alone one may not
select a deterministic sign vector: the complex errors can cancel in the
coefficient average, and controlling their variance would reintroduce
higher cell incidences.  Thus Proposition 1.1 is not silently converted
into a deterministic signed-Koopman CLT.

## 2. The independently signed role statistic

Let `(epsilon_(j,u))`, `1<=j<=s`, be independent sign families and define

```text
D_d^epsilon y
 =(A_d^(epsilon_1) tensor ... tensor A_d^(epsilon_s))y. (2.1)
```

For a finite top tensor

```text
y=sum_a c_a product_j h_(a,j),                       (2.2)
```

Proposition 1.1 in each independent role gives

```text
D_d^epsilon y => Z_y,                               (2.3)
```

where `Z_y` is the decoupled Gaussian `s`-chaos.  Iterated Khintchine and
conditional Jensen give, for bounded top `y`, a depth-uniform fourth bound

```text
E|D_d^epsilon y|^4<=3^s||y||_4^4.                   (2.4)
```

Finite top tensors are dense after applying the product Hoeffding
projection, so (2.3) extends in `L4`.  For nonzero `y` and `s>=2`,

```text
E Z_y^4>3||y||_2^4,                                 (2.5)
```

by the usual random-variance argument.  Thus the randomized common and
independent statistics retain the same Gaussian/chaos separation as
R-438, now without a finite moment boundary.

For every deterministic coefficient vector `c=(c_u)` the physical
cochannel identity remains linear and exact:

```text
C_d[N^(-1/2)sum_u c_uJ_uf]
 =N^(-1/2)sum_u c_uJ_u^(tensor s)(C_0f).             (2.6)
```

Randomization has not changed the address alignment in (2.6).

## 3. Exact phase sketches of the aligned diagonal

Let `q_1,...,q_s` be nonzero integers such that

```text
sum_j q_j=0,
sum_(j in I)q_j!=0 for every nonempty proper I.      (3.1)
```

For example, take `q_j=2^(j-1)` for `j<s` and
`q_s=-(2^(s-1)-1)`.  Let `(zeta_u)` be iid Haar phases.  For a pure tensor
`y=product_jh_j`, put

```text
R_zeta(y)=product_(j=1)^s
 [N^(-1/2)sum_u zeta_u^(q_j)J_uh_j].                 (3.2)
```

### Proposition 3.1 (separable sketch identity)

```text
E_zeta R_zeta(y)
 =N^((1-s)/2) B_dy.                                 (3.3)
```

The identity extends linearly and in `L2` to every top payload `y`.

#### Proof

After expanding (3.2), Haar integration kills a word tuple
`(u_1,...,u_s)` unless at every address the sum of the charges of the roles
using that address is zero.  Condition (3.1) says this happens exactly
when all `u_j` are one common address.  The surviving normalized diagonal
is

```text
N^(-s/2)sum_uJ_u^(tensor s)y
 =N^((1-s)/2)B_dy.                                  (3.4)
```

Density gives the extension.

Thus common alignment is estimable from independent rolewise sketches,
but one sketch has signal

```text
beta_N=N^((1-s)/2).                                 (3.5)
```

With `M` independent sketches, their empirical average has standard error
`O(M^(-1/2))`; a constant signal-to-noise estimate of `B_dy` needs
`M` of order `beta_N^(-2)=N^(s-1)`.  This is the complete rematching-frame
cardinality.

### Proposition 3.2 (no scalar Markov amplification)

In the full-support hard-sign model (in particular the hard-parity tensor
stress, whose support contains the all-plus configuration), let

```text
D_dy=product_(j=1)^s[N^(-1/2)sum_uJ_uh_j]
```

be the complete separable statistic.  Suppose `P` is a positive unital
state-preserving map and that

```text
P B_dy=c D_dy.                                      (3.6)
```

on the hard sign payload for which both sup norms are attained.  Then

```text
|c|<=beta_N.                                        (3.7)
```

#### Proof

For this hard sign tensor, `||D_dy||_infinity=N^(s/2)`, while
`||B_dy||_infinity=sqrt(N)`.  A unital positive map is an `L-infinity`
contraction, so (3.6) gives

```text
|c|N^(s/2)<=sqrt(N),
```

which is (3.7).  The same bound is the finite diagonal-copy/GHZ fidelity
of R-456.

The orientation must be tracked.  Formula (3.3) is an auxiliary positive
coefficient average from separable sketches to `beta_N B_dy`; dividing by
`beta_N` is not Markov.  In the desired reverse direction, from aligned to
the complete separable statistic, (3.7) gives the same attenuation.

## 4. Dynamical legality and status

An iid coefficient family common to all `r` physical roles would be a
shared label and would make proper role marginals nonproduct.  Putting a
Bernoulli coefficient process in a fixed mixing product extension gives
independent signs at the separated role times; it realizes the rolewise
sketches, not the common coefficient in (1.6).  A deterministic sign
selection from Corollary 1.2 is a legal signed Koopman polynomial, but it
does not define a positive state-preserving operation on the word array.

Accordingly, external Rademacher symmetrization proves a full auxiliary
coefficient-averaged Gaussianization theorem for complete-grid sums and an exact
separable-sketch representation of aligned response.  It does not lower
the role arity or create the missing positive common-to-independent
rematching.  Statistical reconstruction uses `N^(s-1)` sketches and is a
vector-valued observation procedure; coherent scalar recombination
requires the forbidden factor `beta_N^(-1)`.
