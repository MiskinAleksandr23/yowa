# R-836: hostile audit of the fixed-payload projective interpolation attack

## 0. Verdict

**ACCEPTED UNCHANGED / ALL ADVERTISED FINITE FIREWALLS ARE CORRECTLY
TYPED / THE ONE-TRANSFORMATION GATE REMAINS OPEN.**

The frozen R-832 claim is narrower than a solution of the response-minimal
gate.  It proves an exact finite quotient formula, a sufficient normalized
Wiener lift, and two finite periodic obstructions to dimension-free soft
Banach arguments.  It does not derive a Hadamard block from the R-788
payload, place either obstruction in a separated mixing scalar-power graph
cluster, or compactify bounded approximate interpolants.  The report states
all three limitations explicitly.

The hostile checks below found no required primary repair.  In particular:

```text
finite quotient duality is Banach projective duality, not Hilbert duality;
p(1)=1 is forced by the endpoint constants;
bounded ell^1 approximation is not exact ell^1 realization;
the Markov kernel is positive and has exactly the advertised support;
the Dirichlet lower bound is an L-infinity restriction lower bound;
the Hadamard error normalization gives (1-epsilon)sqrt(N), with no lost N;
both negative models are explicitly periodic/non-graph.
```

The surviving gate is therefore still the special one-T assertion:

### `G_fixed-payload-leafwise-minimal-interpolation`

One must exploit the actual fixed payload and its separated scalar-power
endpoint set to obtain a target-order bounded lift (or to prove that no such
lift is needed).  R-832/R-836 supply no such origin-specific estimate.

---

## 1. Frozen provenance

The audited bundle is frozen by
`fixed_payload_projective_interpolation_r832.sha256`:

```text
791a3e9ed16fdade287e501e724378ec8b439cd096907f5eb1ed8b848fcda5fd
  r832_fixed_payload_projective_interpolation_attack.md

dd37aa9df1efb7198fb75205d91faae5ea9cfe56b579cbea2b040ff6c0818405
  verify_r832_fixed_payload_projective_interpolation_attack.py
```

The manifest itself has SHA-256

```text
f7cc6fcee1e947317068f9a3866d9ea11c715fb183cc511ed9c9835146112d7a.
```

The primary pins the hostile-audited R-826 bundle.  R-836 did not edit any
R-832 or R-826 primary artifact.

---

## 2. Endpoint quotient and dual typing

Let `X=ell_infinity^N`.  In the finite cyclic model every payload matrix is
an element of `X tensor_pi X`, and the coordinate restriction

```text
R_F Z=(Z_(x,x+n))_(x,n in F)                           (2.1)
```

is a linear map.  Its affine interpolation cost is exactly the quotient
norm of the coset modulo `ker R_F`:

```text
inf{||Z||_pi:R_FZ=g}.                                  (2.2)
```

There are two distinct uses of the word nuclear which must not be mixed.
In finite dimension the canonical tensor-to-operator map identifies

```text
X tensor_pi X  with nuclear operators X^*=ell_1^N -> X, (2.3)
```

with the Banach nuclear norm.  This is not the Hilbert trace norm of the
same numerical matrix.  R-832 uses (2.3) in Section 1 and invokes the
Hilbert trace norm only as an auxiliary lower-bound comparison in Section
5; that separation is correct.

The dual of `X tensor_pi X` is the space of bounded bilinear forms on
`X times X`, with norm

```text
||A||_bil=sup_(||s||_infinity,||t||_infinity<=1)
                 |sum_(x,y) A_(x,y)s_x t_y|.           (2.4)
```

The annihilator of `ker R_F` consists exactly of coefficient matrices
supported on the union `Gamma_F` of the selected cyclic diagonals.  Finite
dimensional quotient duality therefore gives R-832 (1.6), with no closure,
attainment, or reflexivity assumption.  The use of an unnormalised sum in
the dual pairing is also consistent: the `L_infinity` projective norm is
measure-normalisation independent.

If `F=-F`, then

```text
B_n^(Z^T)=U_R^n B_(-n)^Z.                              (2.5)
```

Thus transpose preserves compatible constraints and is an isometry of the
projective tensor norm.  Averaging `Z` and `Z^T` costs no factor two.  For
the full cyclic catalogue, the selected diagonals partition all entries,
so the Hadamard interpolant is genuinely unique.

This argument is finite-dimensional.  It does not assert that restriction
to a singular graph is continuous on an arbitrary `L2(R times R)` class;
the endpoint map is licensed on the projective tensor presentation.  R-832
does not make that forbidden extension.

---

## 3. Normalized Laurent lift and the exact/approximate boundary

Put `V=U_R tensor U_R`.  Directly on a simple tensor,

```text
B_n^(V^t(f tensor g))
 =(U_R^t f)U_R^n(U_R^t g)
 =U_R^t(fU_R^n g)
 =U_R^tB_n^(f tensor g).                               (3.1)
```

Linearity and projective-norm continuity give the same identity on the
bounded completed projective space.  Hence for a Laurent polynomial
`p(z)=sum_t c_tz^t`,

```text
B_n^(L_pxi)=p(U_R)B_n^xi,
||L_pxi||_pi<=||c||_1||xi||_pi.                        (3.2)
```

The diagonal action preserves every Hoeffding sector, so `P_top` commutes
with `p(U_R)`.  Also

```text
int p(U_R)h=p(1)int h.                                 (3.3)
```

The R-826 target is the original endpoint constant plus the projected top
part.  Therefore `p(1)=sum_t c_t=1` is not cosmetic: it is precisely what
preserves every endpoint constant.  A polynomial which agrees with `P_0`
only on centered vectors but has a different value at one does not solve
the stated payload problem.

There are three correctly separated conclusions.

1. One normalized finite Laurent polynomial which has the required action
   gives one exact algebraic lift.
2. Uniformly Wiener-bounded normalized polynomials which converge uniformly
   on the prescribed endpoint vectors give uniformly bounded algebraic
   **approximate** lifts.
3. One normalized `ell^1` coefficient sequence with the exact multiplier
   action gives a norm-convergent **completed-projective** exact lift.

A bounded set in `ell^1(Z)` is not norm precompact: the normalized unit
masses `delta_j` already escape to infinity.  The corresponding diagonal
payload translates need not have a projective-norm convergent subsequence.
Weak Hilbert compactness does not repair this, because graph restriction is
not continuous on arbitrary `L2(R times R)` representatives.  Uniform tail
tightness or actual `ell^1` convergence is a genuine additional input.
Finally, a completed-projective exact lift is not automatically an
algebraic bounded finite-projective payload.  R-832 records both gaps.

The conditional-expectation subcase is also correctly conditional: the
module identity lifts a tensor term contractively only when at least one
leg is factor measurable.  For two general legs the conditional covariance
term remains.  Markovness of the projection alone does not remove it.

---

## 4. Markov/Dirichlet firewall

Choose odd `N>2m` and on `Z/NZ` set

```text
D_m(x)=sum_(k=-m)^m exp(2 pi i kx/N),
K_m=D_m-1,
epsilon_m=1/(4m),
q_m(x)=N^(-1)(1+epsilon_m K_m(x)).                     (4.1)
```

Because `K_m` is the sum of the `2m` nonzero characters,

```text
K_m is real, sum_x K_m(x)=0, and |K_m(x)|<=2m.         (4.2)
```

Consequently `q_m(x)>=1/(2N)` and `sum_xq_m(x)=1`.
Convolution by `q_m` is therefore positive, unital, bistochastic, and
commutes with the cyclic Koopman action.  Its Fourier multiplier equals

```text
1 at frequency 0,
epsilon_m at frequencies +/-1,...,+/-m,
0 elsewhere.                                           (4.3)
```

It follows that the support projection of `Q_m^*Q_m` is exactly the Fourier
interval projection `P_(S_m)`.  The cyclic Koopman action has simple
spectrum; no claim that `Q_m` itself has distinct eigenvalues is needed.

Let `s_m(x)` be a sign of the reversed `K_m` and
`f_m=(s_m-int s_m)/2`.  Then `int f_m=0` and
`||f_m||_infinity<=1`.  Since the constant part of `D_m` pairs to zero with
`f_m`, the sign choice gives at one point

```text
|P_(S_m)f_m|
 =(2N)^(-1)sum_x|K_m(x)|.                              (4.4)
```

For each `m`, `N` may be chosen sufficiently large that the discrete
average approximates the continuous Dirichlet-kernel integral.  The latter
has logarithmic growth; subtracting the constant changes its `L1` norm by
at most one.  After decreasing one absolute constant to cover small `m`,

```text
N^(-1)sum_x|K_m(x)|>=c_D log(m+1).                     (4.5)
```

The symmetric payload

```text
xi_m=(f_m tensor 1+1 tensor f_m)/2                    (4.6)
```

has projective norm at most one and `B_0^(xi_m)=f_m`.
Endpoint restriction is contractive, so every exact payload with
`B_0^zeta=P_(S_m)f_m` has norm at least the right side of (4.4).  This is a
literal logarithmic projective lower bound, not merely an operator-norm
heuristic.

The separate three-atom matrix in R-832 is also correct: it is symmetric
doubly stochastic, has kernel spanned by `(1,1,-2)`, and its support
projection contains entries `-1/6`.  Thus positivity of `Q` does not imply
positivity or `L_infinity` contractivity of its support projection.

---

## 5. Hadamard exact and approximate constants

For `N=2^d`, a simultaneous row/column indexing of the Sylvester matrix
keeps

```text
H_N^T=H_N,
H_N^TH_N=NI,
|(H_N)_(x,y)|=1.                                      (5.1)
```

The full cyclic diagonals partition the entries, so the restriction target
has the unique exact interpolant `H_N`.  For `||s||_infinity,
||t||_infinity<=1`,

```text
|s^TH_Nt|
 <=||s||_2||H_Nt||_2
 <=sqrt(N) sqrt(N)||t||_2
 <=N^(3/2).                                            (5.2)
```

Thus `H_N/N^(3/2)` is a legal bilinear-dual witness.  Its pairing with
`H_N` is `sqrt(N)`, proving the advertised exact lower bound.

The approximate normalization has no missing factor.  With uniform measure
on each cyclic diagonal,

```text
N^(-1)sum_n ||B_n^Z-g_n||_L2^2
 =N^(-2)||Z-H_N||_F^2.                                (5.3)
```

Therefore error at most `epsilon^2` means
`||Z-H_N||_F<=epsilon N`.  Since `||H_N||_F=N`,

```text
Re <H_N,Z>_F
 >=N^2-N||Z-H_N||_F
 >=(1-epsilon)N^2.                                    (5.4)
```

Pairing with the same dual witness yields

```text
||Z||_pi>=(1-epsilon)sqrt(N).                          (5.5)
```

This applies to every projective decomposition of `Z`; it is not a rank
count.  The primary correctly notes that taking `xi=H_N` makes the source
payload norm grow, so this example alone does not refute a bound in terms
of the norm of one fixed source payload.  The Markov construction supplies
the separate uniformly bounded-source obstruction.

---

## 6. Scope audit

Both negative models are finite periodic systems.  Their power graphs
repeat, they are not mixing, and their target catalogues are not produced
from one fixed R-788 payload along a separated Cantor difference set.  The
Markov channel is not realized as the conditional top channel of the
required pairwise-independent scalar-power graph cluster.  The report says
all of this in its verdict, Sections 6--8, and executable scope guard.

Accordingly the accepted implications are only

```text
abstract diagonal equivariance + Markov Q + simple spectrum
  does not control the support projection in projective L-infinity;

bounded compatible finite targets
  do not give dimension-free projective compactness;

normalized uniform Wiener control
  would suffice for bounded approximate fixed-payload interpolation.
```

The following remain unproved and are not smuggled into the primary:

```text
uniform Wiener control for the actual one-T endpoint family;
one exact ell^1 multiplier or algebraic infinite interpolant;
Hadamard geometry inside the actual fixed payload;
response-cyclic strict-channel elimination;
multiple mixing;
a graph-origin counterexample.
```

R-832 is therefore accepted unchanged as a sharp boundary result, not as a
closure of the theorem.

