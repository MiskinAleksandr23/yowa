# Independent hostile audit of R-716

Frozen primary artifacts:

```text
matrix_coalgebra_bridge_r716.md
SHA-256 52e3dfdd4e54fcbce2e0279ffbd45fa280fee8903bb069b79723a0be4981b994

verify_r716_matrix_coalgebra_bridge.py
SHA-256 58b981414a18bb3460e251988d83dfb67e4f28461fbe102550c2aea0e1e0ceaf
```

The primary manifest passed before the final audit was frozen.

## Verdict: ACCEPT in the corrected algebraic/conditional scope

The exact Peter--Weyl square spectrum, the coherent physical-square
estimate, and the diffuse abelian obstruction are correct.  In particular:

```text
K|_(pi block)=d_pi^(-2) I,

delta_square(f)^2
 =2 sum_pi (1-d_pi^(-2))||P_pi f||_2^2;             (0.1)

||Phi_row-Phi_col||_(L2,F)<=2r epsilon;             (0.2)

||calC f_N||_epsilon=N^(-1/2),
||calC f_N||_pi=N^(1/2)                              (0.3)
```

for every fixed tensor arity `s=r-1>=2`.  At `d=2,r=3`, the normalized
coefficient defect is `3/2`, the full `Q=sqrt(2)rho` matrix defect is `6`,
and Proposition 3.1 forces `epsilon>=1/sqrt(6)`.

Two scope errors were found during hostile review and repaired before this
freeze.

1. A dominant one-dimensional Peter--Weyl character may be complex and
   non-real, so it does not automatically feed the real quadratic terminal
   R-708/R-709.  The frozen report now proves the sharp conjugate-pair
   firewall `M>1/sqrt(2)` for a centered real factor and separately leaves
   physical quadratic/support inheritance open.
2. The static finite-group models do not carry one-`T` off-diagonal origin
   provenance.  The frozen opening now states that they refute derivability
   from the displayed joining/operator identities, not the still-open
   dynamical assertion.

No remaining falsification was found within that corrected scope.  The
report does not expose a coherent matrix coalgebra from R-710, does not
derive a projective concentration bound, and does not claim a dynamical
counterexample.

---

## 1. Exact complex/unitary Peter--Weyl calculation

Let `pi` be an irreducible complex unitary representation of dimension
`d`, and write

```text
q_ab(g)=sqrt(d) pi(g)_ab.                            (1.1)
```

The cross operator

```text
<f,Kh>=E f(ABCD) overline(h(ACBD))                  (1.2)
```

commutes with both left and right translations.  The Peter--Weyl
coefficient space of `pi` is one irreducible, multiplicity-one
`G times G` block, so `K` is scalar on it.  It remains to compute one
diagonal coefficient.

Put `X=pi(B)`, `Y=pi(C)`, `U=pi(A)`, and `V=pi(D)`.  Averaging `U` in

```text
d(UXYV)_ab overline((UYXV)_ab)                      (1.3)
```

uses the unitary Schur relation and cancels the leading normalization
`d`.  The result is

```text
[V^*X^*Y^*XYV]_bb.                                  (1.4)
```

Averaging `V` twirls the middle matrix to its normalized trace, giving

```text
d^(-1) chi_pi(B^(-1)C^(-1)BC).                     (1.5)
```

The word in (1.5) is conjugate to `BCB^(-1)C^(-1)`; conjugation by `BC`
changes the former into the latter.  For fixed `C`, a second Schur twirl
gives

```text
E_B chi_pi(BCB^(-1)C^(-1))
 =d^(-1)|chi_pi(C)|^2.                              (1.6)
```

Character orthogonality says `E_C|chi_pi(C)|^2=1`.  Combining (1.5)--(1.6)
therefore yields

```text
E q_ab(ABCD) overline(q_ab(ACBD))=d^(-2).           (1.7)
```

This derivation is valid for non-real and quaternionic complex irreducible
representations as well as real ones; the complex conjugation in (1.2) and
(1.3) is mandatory.  The independent checker realizes the complex
two-dimensional irrep of `Q8` by exact Gaussian-integer unitary matrices
and verifies the whole block matrix

```text
E q_ab(R) overline(q_cd(S))
 =d^(-2) delta_ac delta_bd                          (1.8)
```

and the intermediate fixed-`B,C` identity (1.5), not merely the final
character average.

Both `R=ABCD` and `S=ACBD` are Haar.  Since the eigenvalue in (1.7) is real,
expanding `E|f(R)-f(S)|^2` block by block proves exactly

```text
delta_square(f)^2
 =2 sum_pi(1-d_pi^(-2))||P_pi f||_2^2.             (1.9)
```

Every `d=1` complex character has zero defect, while every `d>=2` block
has coefficient at least `3/2`.  This also explains why a real planar
rotation block of complex type is not assigned its real dimension: after
complexification it consists of one-dimensional character sectors, each
with zero square defect.

---

## 2. Proposition 3.1 and the R-717 normalization

For matrices with operator norm at most `sqrt(d)`, put

```text
m(U,V)=d^(-1/2)UV.                                   (2.1)
```

Then

```text
||m(U,V)-m(U',V')||_F
 <=d^(-1/2)[||U-U'||_F||V||_op
             +||U'||_op||V-V'||_F]
 <=||U-U'||_F+||V-V'||_F.                           (2.2)
```

Also `||m(U,V)||_op<=sqrt(d)`, so the same estimate can be iterated.  In a
literal `3 by 3` grid, two inner row errors and the outer right-column
error compare `Phi_row` with the one common state `Q(B)` at cost
`3 epsilon`.  The two column errors and bottom-row error give the same
cost for `Phi_col`.  No independence between these errors is used;
Minkowski and the common `B` give the constant `6`.

For general `s`,

```text
m_s(U_1,...,U_s)=d^(-(s-1)/2)U_1...U_s              (2.3)
```

is one-Lipschitz in each slot because the other `s-1` operator norms
cancel the normalization.  Its output again has operator norm at most
`sqrt(d)`.  Each route has `s` inner completions and one outer completion,
so the exact ledger is `2(s+1)=2r`, with no hidden dimension factor.

For the standard `D8` field `Q=sqrt(2)rho`, exact enumeration gives

```text
E|Q_ab(ABCD)-Q_ab(ACBD)|^2=3/2
for all four entries,

E||Q(ABCD)-Q(ACBD)||_F^2=6.                         (2.4)
```

Thus `sqrt(6)<=6 epsilon_Q`, or

```text
epsilon_Q^2>=1/6.                                   (2.5)
```

This is exactly consistent with R-717, despite the different-looking
number `1/48`.  If `e` is R-717's normalized full-block score defect on
one line, then

```text
E||rho(target)-rho(product)||_F^2=2d e,

epsilon_Q^2
 =E||sqrt(d)rho(target)-sqrt(d)rho(product)||_F^2
 =2d^2 e.                                           (2.6)
```

At `d=2`, (2.6) is `epsilon_Q^2=8e`; hence (2.5) is precisely

```text
e>=1/48.                                             (2.7)
```

Dividing `epsilon_Q^2` by the four matrix entries gives squared RMS
per-coefficient floor `1/24`, or RMS floor `1/sqrt(24)`.  More generally,
for the D8 block at fixed `s`, the full `Q` square defect is

```text
8[1-2^(-s(s-1))].                                   (2.8)
```

Dividing its Proposition 3.1 floor by `2d^2=8` recovers exactly R-717's
score floor

```text
[1-2^(-s(s-1))]/[4r^2].                             (2.9)
```

The two reports therefore use the same obstruction in two normalizations.

---

## 3. Diffuse abelian branch in every fixed arity

On `G_N=C_2^(2N)`, let `q_k=u_kv_k` and

```text
f_N=N^(-1/2)sum_(k=1)^N q_k.                        (3.1)
```

The `q_k` are distinct centered orthonormal order-two characters.  For the
group graph with `s` iid remotes,

```text
g_0=g_1...g_s,                                      (3.2)
```

the product of all `s+1` roles is the identity.  Hence every role is the
product of the other roles with the same operation, every maximal proper
role marginal is Haar product, and

```text
calC f_N=N^(-1/2)sum_k q_k^(tensor s).              (3.3)
```

The summands in (3.3) are orthonormal, so the Hilbert norm is one.  For
unit role functions `h_j`, write

```text
a_(j,k)=<q_k,h_j>.
```

Bessel and generalized Holder give, for every `s>=2`,

```text
sum_k product_j |a_(j,k)|
 <=product_j(sum_k|a_(j,k)|^s)^(1/s)
 <=product_j(sum_k|a_(j,k)|^2)^(1/2)
 <=1.                                                (3.4)
```

Choosing every `h_j=q_k` attains equality.  Thus the injective norm is
exactly `N^(-1/2)`.  The displayed `N`-term expansion has projective cost
`sqrt(N)`.  Conversely, duality with the unit tensor (3.3) gives

```text
||calC f_N||_pi
 >=||calC f_N||_2^2/||calC f_N||_epsilon=sqrt(N),   (3.5)
```

so both norms in (0.3) are exact for every fixed arity, not only for the
checked example `N=2,s=2`.

The medial grid is equally literal.  Start with `s^2` iid open cells,
complete each row and column by XOR, and set the common last corner to the
XOR of all open cells.  The XOR of the row completions and the XOR of the
column completions both equal that common corner.  Every literal row and
column therefore has the graph law.

For an R-654 matched projection, retain the root and one open leaf in each
branch.  The `s+1` output masks have full rank over `F_2`: the selected
leaf masks are independent and, because `s^2-s>0`, the root mask contains
an unselected coordinate.  Hence the retained variables are exactly Haar
product.  The audit checker verifies all matchings through `s=6` and
representative matchings through `s=9`; the rank proof covers every
`s>=2` and every `N` coordinatewise.

This construction is an exact joining/operator countermodel but not an
off-diagonal cluster of a fixed scalar one-`T` system.  Its role is to
prove that the displayed algebraic identities and near-isometry alone do
not select a line.

---

## 4. Growing nonabelian and mixed ranks

At `r=3`, one D8 coefficient product has two orthogonal matrix paths with
coefficient `1/sqrt(2)`.  For

```text
h_N=N^(-1/2)sum_(j=1)^N Q_11^(j),                   (4.1)
```

the remote tensor therefore has `2N` orthogonal paths of common coefficient
`1/sqrt(2N)`.  Its injective norm is that coefficient: the local
coefficient spaces of distinct group factors are orthogonal, and a
product test is bounded by Holder across the factor index.  A compatible
matrix-unit path attains the bound.  Duality then gives

```text
||calC h_N||_epsilon=(2N)^(-1/2),
||calC h_N||_pi=(2N)^(1/2).                          (4.2)
```

The same proof at general fixed `s` replaces `2` by `2^(s-1)`.  Thus the
exact squared norms are

```text
||calC h_N||_epsilon^2=1/[N 2^(s-1)],
||calC h_N||_pi^2=N 2^(s-1).                        (4.3)
```

At `s=2`, Peter--Weyl orthogonality between the `N` inequivalent factor
blocks leaves the square defect equal to `3/2`; growing matrix rank alone
does not dilute it.

For the mixed vector on a direct product,

```text
F_N=sqrt(1-1/N)f_N+sqrt(1/N)h_N,                    (4.4)
```

the abelian and D8 local coefficient sectors are orthogonal in every role.
If a unit role test has projection norms `x_j,y_j` onto these sectors,
then `x_j^2+y_j^2<=1` and

```text
product_j x_j+product_j y_j<=1                      (4.5)
```

by generalized Holder.  Consequently the injective norm of (4.4) is the
larger of the two weighted block norms; either block attains its value.  At
`s=2` this gives exactly

```text
||calC F_N||_epsilon^2
 =max{(N-1)/N^2,1/(2N^2)}
 =(N-1)/N^2,                                        (4.6)

delta_square(F_N)^2=(1/N)(3/2)=3/(2N).              (4.7)
```

Thus both quantities tend to zero for the stated reason: the nonabelian
Peter--Weyl mass is only `1/N`, while the remaining unit mass is spread
over the abelian characters.  The independent checker also verifies the
fixed-`s` extension with the second entry in (4.6) replaced by
`1/[N^2 2^(s-1)]`.

---

## 5. Complex characters and the real terminal firewall

For the one-dimensional part of a unit centered vector, write

```text
w=sum_chi|c_chi|^2,
L=sum_chi|c_chi|,
M=max_chi|c_chi|.                                   (5.1)
```

Then `w<=ML`.  The Peter--Weyl defect formula gives

```text
w>=1-(2/3)delta_square(f)^2,                         (5.2)
```

so an additional bound `L<=1+zeta` yields the frozen estimate

```text
M>=[1-(2/3)delta_square(f)^2]/(1+zeta).              (5.3)
```

For an arbitrary complex `f`, this selects only a possibly non-real
complex character.  If `f` is real, Fourier coefficients obey

```text
c_(bar chi)=overline(c_chi).                         (5.4)
```

A non-self-conjugate maximizer therefore has a distinct conjugate mate of
the same modulus, forcing `2M^2<=1`.  The strict threshold
`M>1/sqrt(2)` selects a self-conjugate unitary character.  Such a character
takes values in `{+1,-1}`; centering removes the trivial character, leaving
a nontrivial order-two sign.  Its coefficient is real, and choosing its
sign gives

```text
||f-sign(c_chi)chi||_2^2
 <=2[zeta+(2/3)delta_square(f)^2]/(1+zeta).          (5.5)
```

The threshold is sharp: for a non-real character,
`(chi+bar chi)/sqrt(2)` is a centered real unit vector with zero square
defect, `L=sqrt(2)`, and `M=1/sqrt(2)`, but has no selected real sign line.

Even a selected order-two character is only an abstract group factor.
R-708/R-709 additionally require an honestly normalized real homogeneous
quadratic on the original fair occurrence cube, complete-injective support,
and literal ordered-face provenance.  The frozen report correctly leaves
this inheritance arrow open.

---

## 6. Licensed grid versus static models

R-099/R-500 license, in one ordered physical grid:

```text
* an iid open s by s corner;
* every literal row and column with the same oriented line law;
* one common last state B;
* independent conditional completions on one axis; and
* a synchronized same-source boundary coupling on the other axis.      (6.1)
```

They do not replace the synchronized coupling by the product of its
one-line kernels.  R-654 similarly gives two oppositely ordered Markov
trees and a separate matched product projection; it does not identify the
trees or a synchronized diagonal with either one.

Proposition 3.1 stays inside this firewall.  It uses only the line
marginals, the iid open corner, and the literal common `B`.  The two route
errors may be arbitrarily dependent.  No conditional completion is
resampled, and no equality of the two Markov trees is assumed.

Its coherent multiplication premise is nevertheless an additional input:

```text
calC Q approximately d^(-(s-1)/2)Q...Q.             (6.2)
```

Near-isometry controls conditional variance, not the basis, multiplication
wiring, support, or rerooted parastrophes in (6.2).  R-099/R-500/R-654 do
not supply this matrix-coalgebra exposure from R-710's moving scalar
responses.

Conversely, the abelian Haar graph and growing-rank constructions are
static models satisfying the displayed algebraic grids.  They have no
certified origin as separated off-diagonal clusters of powers of one
mixing transformation.  They refute an inference from those identities
alone, not the stronger origin-sensitive dynamical claim.  The final
primary wording makes this distinction explicit and does not mislabel a
static joining as a physical one-`T` model.

---

## 7. Final scope

R-716 closes the following conditional finite endpoint:

```text
coherent finite matrix-coalgebra block
+ one literal physical R-099 grid
=> every d>=2 Peter--Weyl block has a fixed square obstruction;

small square defect
+ projective concentration
+ centered real factor above the sharp conjugate-pair threshold
=> one nearby abstract order-two character.          (7.1)
```

It also proves that the algebraic identities alone allow an exact diffuse
abelian branch.  Still open are coherent coalgebra exposure, physical
quadratic/support inheritance, projective concentration, and the one-`T`
origin-sensitive implication.  Subject to these explicit boundaries, the
frozen R-716 report is accepted.
