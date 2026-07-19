# R-143: adversarial audit of the homogeneous cyclic-root reduction (R-141)

## 0. Verdict

The reduction in `homogeneous_cyclic_root_reduction.md` is correct.  I found
no counterexample to its principal claim.  The proof does not solve the
homogeneous soft-coefficient problem, but it does rigorously remove the
role-typing loophole: a least-order typed defect produces a least-order
defect for one fixed balanced sign on another mixing automorphism.

The original draft compressed three points which matter in an adversarial
audit: the signed coordinate formula for the cyclic root, inheritance of
the already known lower mixing orders, and the final return from a sign
correlation to the measurable-set definition.  I expanded all three in
R-141.  I also made the homogeneous rescaling argument explicit.  None of
these changes alters the construction.

Throughout this audit I use

```text
U_S^n f=f o S^n.
```

This is the convention matching
`1_A o T^n=1_(T^(-n)A)` in the statement of mixing.

## 1. From a set failure to a full centered term

Assume that `r` is the least failed order and choose set witnesses
`A_0,...,A_(r-1)` and a separated tuple sequence `n_i(m)`.  Put

```text
a_i=mu(A_i),                 u_i=1_(A_i)-a_i.
```

The exact indicator expansion is

```text
mu(intersection_i T^(-n_i(m))A_i)-product_i a_i
 =sum_(empty !=J subset {0,...,r-1})
    (product_(i notin J)a_i)
    integral product_(i in J) U_T^(n_i(m))u_i dmu.    (1.1)
```

For `1<=|J|<r`, the subtuple indexed by `J` is still pairwise separated.
For `|J|=1` its integral is exactly zero; for `2<=|J|<r` it tends to the
product of the centered means, hence to zero, by the minimality of `r`.
Consequently the set defect differs by `o(1)` from the sole full centered
term.  If the defect does not tend to zero, a subsequence has modulus
bounded below, and a further compactness subsequence converges to a real
`c!=0`.  Thus R-141's (1.1) follows without assuming convergence of the
original failed sequence.

The witnesses are already real and bounded by one.  More generally,
rescaling nonzero bounded centered witnesses multiplies `c` by a fixed
nonzero scalar, so that step cannot erase the defect.

## 2. Exact cyclic-root calculation, including negative powers

Let

```text
C(x_0,...,x_(L-1))=(T x_(L-1),x_0,...,x_(L-2)).
```

It is invertible, with

```text
C^(-1)(y_0,...,y_(L-1))=(y_1,...,y_(L-1),T^(-1)y_0),
```

and it preserves `mu^L`.  Every track crosses the wrap exactly once in `L`
steps, so

```text
C^L=T times ... times T.                              (2.1)
```

For every integer `n`, not merely `n>=0`, and `0<=a,s<L`, commutation of
`C^s` with `(C^L)^n` gives the exact formula

```text
(C^(Ln+s)x)_a
 =T^(n+1_[a<s]) x_(a-s mod L).                        (2.2)
```

For example, with `L=7`, `n=-1`, and `s=2`, the two wrapped output tracks
`a=0,1` have exponent zero and source tracks `5,6`, while the other five
tracks have exponent `-1` and source tracks `0,...,4`.  Directly applying
`C^(-5)` gives exactly this list.  Thus the apparent `0/1` wrap correction
does not change to `0/-1` at negative times.

For the selected factor `u_(pi(i))` in slot `i`, take `a=s_(pi(i))` and
`s=s_i` in (2.2).  Its source track and its `T`-time are exactly

```text
k_i=s_(pi(i))-s_i mod L,
t_i(m)=n_i(m)+1_[s_(pi(i))<s_i].                      (2.3)
```

This verifies both the sign and the wrap convention in R-141.

## 3. Mixing of the root in both directions

First, `T^(times L)` is mixing.  For rectangles
`A=product_l A_l`, `B=product_l B_l`,

```text
mu^L(A intersection (T^(times L))^(-q)B)
 =product_l mu(A_l intersection T^(-q)B_l)
 ->product_l mu(A_l)mu(B_l)
 =mu^L(A)mu^L(B)                                      (3.1)
```

as `|q|->infinity`; finite-union approximation extends this to all sets.
Now write `p=Lq+a`, `0<=a<L`.  On any fixed residue class,

```text
integral f (g o C^p) dnu_0
 =integral f ((g o C^a) o (C^L)^q) dnu_0
 ->integral f dnu_0 integral g dnu_0.                 (3.2)
```

If `|p|->infinity`, then `|q|->infinity`, including for negative `p`.
There are finitely many residues, so convergence on each residue class is
the full convergence.  This proves twofold mixing of `C`.

The stronger phrase "exact failed order" is also justified.  If `T` mixes
at order `k`, rectangle correlations show that `T^(times L)` mixes at order
`k`.  Given a separated `k`-tuple for `C`, pass within any hypothetical bad
subsequence to fixed coordinatewise residues modulo `L`.  The quotient
times remain pairwise separated, and order-`k` mixing of `C^L` applies to
the fixed residue-shifted observables.  Hence `C` mixes at every order below
`r`.  Products preserve each fixed mixing order by the same rectangle
argument, and the Bernoulli factor mixes at all orders; therefore the final
`R=C times B` also mixes below `r`.

## 4. Pairwise separation after encoding the roles

For `N_i(m)=L n_i(m)+s_i`,

```text
N_i(m)-N_j(m)=L(n_i(m)-n_j(m))+(s_i-s_j).             (4.1)
```

The last summand is fixed, so every absolute difference tends to infinity.
Moreover, the `N_i(m)` are distinct even at early stages: equality would
say that the nonzero integer `s_i-s_j`, whose modulus is below `L`, is
divisible by `L`.  Thus the later Bernoulli independence is exact at every
`m`, not merely eventually exact.

## 5. Coefficient and track factorization audit

Expand

```text
P_m(z)=integral product_i
             sum_j z_j U_C^(N_i(m))[u_j(x_(s_j))] dmu^L.  (5.1)
```

To obtain `z_0...z_(r-1)`, each type must be selected exactly once.  Hence
the coefficient is the sum of precisely `r!` terms indexed by permutations
`pi`, with neither missing multiplicities nor extra factorials.

For a fixed `pi`, (2.3) writes its integrand as

```text
product_i u_(pi(i))(T^(t_i(m))x_(k_i)).               (5.2)
```

Since `mu^L` makes distinct source tracks independent, this integral is
exactly

```text
product_(k in image(k_.))
 [ integral_X product_(i:k_i=k)
       u_(pi(i)) o T^(t_i(m)) dmu ].                  (5.3)
```

This is the only factorization used; no independence inside a track is
assumed.  Within one block, the correction in (2.3) is fixed, so

```text
|t_i(m)-t_j(m)|
 >=|n_i(m)-n_j(m)|-1 ->infinity.                      (5.4)
```

If there is more than one block, every block has cardinality below `r`.
A singleton factor in (5.3) is exactly a centered mean zero.  A block of
size `2,...,r-1` tends, by its already proved mixing order, to the product
of centered means and therefore to zero.  Every factor is bounded, so the
whole product tends to zero.  This explicitly verifies that R-141 never
uses order `r` to dispose of a nonidentity term.

If all `k_i=k`, then the permutation gives a bijection

```text
S -> S,             s_i |-> s_i+k,
```

and hence `S+k=S`.  Represent `k` by the signed integer with
`|k|<=L/2`.  If `0<|k|<r`, one endpoint of the interval
`S={0,...,r-1}` leaves `S`; if `r<=|k|<=L/2`, the translate of `0` lies
outside `S`.  The assumption `L>2r` makes these statements unambiguous
modulo `L`.  Therefore `k=0`, and distinct residues force `pi=id`.  For the
identity, every correction in (2.3) is zero and (5.3) is exactly the
original correlation, not its conjugate or a shifted variant.

### Explicit `r=3` calculation

Take `L=7` and `S={0,1,2}`.  Write a permutation as the word
`pi(0)pi(1)pi(2)`.  Its track vector `k` and wrap vector `epsilon` are:

```text
pi       k                 epsilon       block sizes
012      (0,0,0)           (0,0,0)       3
021      (0,1,6)           (0,0,1)       1+1+1
102      (1,6,0)           (0,1,0)       1+1+1
210      (2,0,5)           (0,0,1)       1+1+1
120      (1,1,5)           (0,0,1)       2+1
201      (2,6,6)           (0,1,1)       1+2.
```

The first row is the desired three-point correlation.  Each of the next
three rows contains three exact centered singleton factors.  Each of the
last two rows contains an exact centered singleton factor (and its
two-point factor would in any event vanish by mixing).  Thus the coefficient
calculation is correct in the smallest nontrivial order.

### Adversarial boundary models

The proof fails exactly where it should if one deletes a stated ingredient:

* With `L=6` and the periodic residue set `S={0,2,4}`, translation by two
  cyclically permutes `S`.  A nonidentity permutation then has one constant
  source track and can carry another full order-`r` correlation.  This
  confirms that trivial translation stabilizer, rather than mere
  distinctness of residues, is essential.
* If the ambient law on the tracks is a nonproduct joining instead of
  `mu^L`, (5.3) can fail.  The actual construction uses the literal product
  measure, so this abstract countermodel does not apply.
* At order six, if one assumed only twofold mixing, the permutation
  `pi=(3,4,5,0,1,2)` splits the interval residues into two source-track
  blocks of size three (differences `+3,+3,+3,-3,-3,-3`).  Neither factor
  is controlled by twofold mixing.  The least-failed-order hypothesis
  supplies the required lower orders and is used essentially.  (For small
  `r`, a singleton or two-block can make less than the full stated
  hypothesis sufficient; the proof does not rely on such accidents.)
* If a nonidentity term could remain on one track (as in the periodic
  residue example), pairwise separation alone would not kill it because it
  has order `r`.  R-141 does not circularly invoke order-`r` mixing; the
  stabilizer argument excludes precisely this case.

None of these stress models satisfies all the hypotheses of R-141, and no
model satisfying them violates (5.3) or the identity isolation.

## 6. Finite coefficient compactness and one fixed parameter

Every `P_m` is a real homogeneous polynomial of degree `r` in `r` variables.
It has finitely many coefficients, each uniformly bounded by a constant
depending only on `r` because `||u_i||_infinity<=1`.  A finite diagonal
subsequence makes all coefficients converge.  The coefficient of
`z_0...z_(r-1)` converges to `c!=0`, so the limiting polynomial `P` is not
zero.  A nonzero real polynomial has a real point `z` with `P(z)!=0`.

The rescaling step is safe because `P(alpha z)=alpha^rP(z)`.  Choosing one
fixed `alpha>0` small enough that

```text
||F_(alpha z)||_infinity
 <=alpha sum_j |z_j| ||u_j||_infinity <=1             (6.1)
```

preserves nonvanishing.  After this choice the observable is fixed for the
entire retained subsequence.  Thus there is no exchange of a moving choice
of `z_m` with the limit and no uniform mixing claim hidden here.

## 7. Bernoulli lift, invertibility, and exact equality

Let `B` be the bilateral shift of the iid coordinates `omega_t`.  It is an
invertible mixing probability automorphism.  The product `R=C times B` is
invertible and mixing by factorization on measurable rectangles followed by
approximation.

For

```text
G(x,omega)=2 1_[omega_0<=(1+F(x))/2]-1,
```

uniformity of `omega_0` gives `E(G|x)=F(x)`.  Since `F` is centered,
`E G=0`; hence this is genuinely a balanced sign.  In the product

```text
product_i G(R^(N_i(m))(x,omega)),
```

the noise variables are `omega_(+N_i(m))` or `omega_(-N_i(m))`, depending
only on the harmless convention chosen for the bilateral shift.  In either
case their indices are pairwise distinct by Section 4.  Conditional on `x`
they are independent, so iterated conditional expectation gives, for every
single `m`,

```text
E_omega product_i G(R^(N_i(m))(x,omega))
 =product_i F(C^(N_i(m))x).                           (7.1)
```

Integrating `x` proves R-141's (4.3) exactly.  There is no limiting
randomized-rounding error.

## 8. Final rewrite in measurable-set language

Let `D={G=1}`.  Then `nu(D)=1/2` and, exactly,

```text
1_D-1/2=G/2.
```

Therefore

```text
integral product_i
 (1_D o R^(N_i(m))-1/2) dnu
 =2^(-r) integral product_i G o R^(N_i(m)) dnu,       (8.1)
```

whose retained limit is nonzero.  Expanding the left side, every proper
intersection term has its product limit because `R` mixes at every order
below `r`.  Hence

```text
nu(intersection_i R^(-N_i(m))D)-2^(-r)
```

has the same nonzero limiting obstruction up to terms tending to zero.
Thus the single measurable set `D` witnesses failure of mixing of order
`r` in exactly the definition from the task.  Conversely, Section 1 shows
how the original measurable-set witness entered the construction.  No
functional-analytic weakening remains.

## 9. Corrections made to R-141

1. Added the exact signed formula (2.3a) for every integer power of `C` and
   the explicit wrap indicator used in the track calculation.
2. Expanded the proof that `C` is mixing for sequences escaping through
   either sign, rather than only saying to pass to a residue.
3. Proved that all lower mixing orders are inherited by the Cartesian
   power, cyclic root, and Bernoulli product, substantiating the phrase
   "exact failed order."
4. Made homogeneity explicit when rescaling the fixed parameter vector, so
   nonvanishing of the limiting polynomial is visibly preserved.
5. Added the exact return from the balanced sign to a measurable-set
   witness.

These were proof-expansion repairs, not repairs of a false intermediate
claim.  After them, R-141 survives the line, quantifier, signed-time,
coefficient, circularity, abstract-model, and indicator-language audits.
