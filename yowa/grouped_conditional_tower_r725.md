# R-725: an exact grouped all-depth conditional-square tower

## 0. Verdict

The finite R-723 stress can be iterated through every R-510 arity without
losing positivity or the literal common-anchor conditional-square law.

Fix `n_0>=3` and `rho_0 in [-1,1]`, and put

```text
n_(k+1)=2(n_k-1),             rho_(k+1)=rho_k^2.       (0.1)
```

There is one probability space carrying sign grids

```text
X^k=(X^k_ij)_(0<=i,j<n_k),             k>=0,           (0.2)
```

such that, at every level `k`:

1. `X^k` has the R-723 all-anchor law `G_(n_k,rho_k)`;
2. its first row has the pure-top law `L_(n_k,rho_k)`;
3. at the anchor `(0,0)`, the deleted row and column arms are conditionally
   independent over `X^k_00` with the exact pure-parity kernel;
4. the ordered deleted cross at `(0,0)` is literally equal to the first row
   of `X^(k+1)`.

Consequently the selected cross has the full pure-top law

```text
L_(2(n_k-1),rho_k^2)=L_(n_(k+1),rho_(k+1)),           (0.3)
```

not merely the indicated top moment.  Thus every finite prefix, and one
common countable grouped tower, realizes all iterated scalar conditional
squares with

```text
rho_k=rho_0^(2^k).                                    (0.4)
```

This does **not** realize the physical R-519 hierarchy of an amplified row.
The tower completes one old object and then takes two grouped conditional
copies.  The one-`T` hierarchy instead interleaves the two replica choices
level by level.  Already at hierarchy depth two, the grouped history uses
only replica strings `00,11`, whereas the physical hierarchy also contains
`01,10`.  At depth `d`, the grouped histories occupy only `2` of the `2^d`
replica strings, a fraction `2^(1-d)`.

R-725 therefore closes an abstract escape route, not B0: even an infinite
positive tower of grouped R-099/R-510 scalar laws is consistent.  Any proof
must use the missing levelwise one-source interleaving, a moving-test limit
theorem, or another origin-sensitive input.  No mixing counterexample and
no exchange of ordinary limits is claimed.

---

## 1. The one-level grid law

Write `G_(n,rho)` for the explicit R-723 law.  Let

```text
t=|rho|,                 s=1 if rho>=0 and -1 otherwise,
H_(n,s)={u in {+-1}^n: product_i u_i=s^n},            (1.1)
```

and sample independent row and column syndrome vectors with law

```text
nu_(n,rho)
 =t delta_((s,...,s))+(1-t)Unif(H_(n,s)).             (1.2)
```

Their coordinates have mean `rho`, their total products agree, and the two
vectors are independent.  Complete an iid fair `(n-1) by (n-1)` open corner
to the full grid with the prescribed row and column syndromes.  R-723 proves
that every line has law

```text
L_(n,rho)(x)=2^(-n)[1+rho product_i x_i],             (1.3)
```

and every deleted anchor cross has law `L_(2(n-1),rho^2)`.

The law `G_(n,rho)` is positive, but it need not have full support: its
global cell parity is the fixed value `s^n`.  Full support is neither used
nor asserted in the tower construction.

## 2. The selected star is the full relative square

Use the interior anchor `(0,0)`.  Write `x=X_00`.  In the explicit open
corner construction, the two remote arms are

```text
Y=(X_0j)_(j!=0),                Z=(X_i0)_(i!=0).      (2.1)
```

Conditional on `x`, the row arm uses only the remaining open signs in row
zero and the syndrome `r_0`; the column arm uses only the remaining open
signs in column zero and the independent syndrome `c_0`.  These sources are
disjoint.  Hence `Y` and `Z` are conditionally independent given `x`.

Each arm has kernel

```text
kappa_(rho,x)(y)
 =2^(-(n-1))[1+rho x product_j y_j].                 (2.2)
```

Indeed its `n-1` open coordinates are fair, and its full product equals
`x r_0` (or `x c_0`).  Therefore the complete selected star has density

```text
2^(-1) kappa_(rho,x)(y) kappa_(rho,x)(z),            (2.3)
```

and after deleting `x` the cross density is

```text
2^(-2(n-1))[1+rho^2(product y)(product z)].          (2.4)
```

Formula (2.3) is the literal same-anchor R-510 relative square for the
pure-top line law (1.3).  This assertion is made only for the selected
interior anchor; R-723 does not turn every mixed anchor into the same full
kernel.

## 3. Coupling consecutive grids

Let

```text
pi_k:G_(n_k,rho_k)->{+-1}^(n_(k+1))                 (3.1)
```

list first the deleted row arm and then the deleted column arm at `(0,0)`.
Let

```text
ell_(k+1):G_(n_(k+1),rho_(k+1))
            ->{+-1}^(n_(k+1))                       (3.2)
```

be the first-row projection.  By (1.3) and (2.4),

```text
(pi_k)_*G_(n_k,rho_k)
 =L_(n_(k+1),rho_(k+1))
 =(ell_(k+1))_*G_(n_(k+1),rho_(k+1)).               (3.3)
```

All spaces are finite.  Disintegrate the next grid law over its first row,
and define a transition kernel from `X^k` by sampling `X^(k+1)` from the
conditional law

```text
G_(n_(k+1),rho_(k+1))(. | ell_(k+1)=pi_k(X^k)).      (3.4)
```

For overlap values outside the support in (3.3), define the kernel
arbitrarily; they are never visited.  Equation (3.3) shows inductively that
every `X^(k+1)` has its prescribed grid marginal and that

```text
ell_(k+1)(X^(k+1))=pi_k(X^k)                         (3.5)
```

almost surely.  Ionescu--Tulcea, or elementary consistency of these finite
Markov kernels, gives the countable tower.  The construction works without
change at `rho=0,+-1`; at a hard endpoint one simply disintegrates on the
smaller common support.

This coupling is stronger than constructing each finite level separately:
all selected crosses and next rows are the same literal random variables.
It remains a grouped probability tower, not a stationary orbit process.

## 4. Exact grouped/interleaved mismatch

An R-510 lift labels the two conditional replicas by `epsilon in {0,1}`.
At old hierarchy depth `d`, a completed cell has an old address word

```text
(i_1,...,i_d).                                       (4.1)
```

Squaring the completed old hierarchy makes one global replica choice.  Its
two copies carry only the constant replica strings

```text
(0,...,0),                 (1,...,1).                (4.2)
```

The literal hierarchy of the amplified row instead has at every address
level a digit `(epsilon_q,i_q)`.  It therefore contains every string

```text
(epsilon_1,...,epsilon_d) in {0,1}^d.                (4.3)
```

At `d=2`, (4.2) is `{00,11}` while (4.3) is
`{00,01,10,11}`.  Passing from one ordering to the other swaps the inner
limit for replica one at level one past the moving limit for replica zero
at level two.  Weak convergence on fixed tests supplies no such exchange.
At general depth the exact coherent-history fraction is

```text
2/2^d=2^(1-d).                                       (4.4)
```

This is the R-519 chronology obstruction in the present tower language.
The overlap coupling (3.5) never adds the missing mixed strings; it merely
identifies a completed grouped cross with the next base row.

## 5. Scope

The proved implication is

```text
R-723 positive grid at each arity
+ one selected literal same-anchor relative square
+ relative-independent overlap couplings
 -> one countable grouped tower of exact scalar laws.             (5.1)
```

It does not imply

```text
grouped tower
 -> levelwise interleaved hierarchy of one mixing transformation. (5.2)
```

The grids at different levels are sampled with finite conditional kernels,
not as powers of one common invertible `T`; their overlaps encode no signed
time sums, off-diagonal-origin tag, or ordinary-limit order beyond the
grouped construction.  A weak limit of finite Markov compilers is not being
called mixing.  Thus R-725 is neither a counterexample to multiple mixing
nor a proof that the physical interleaved route fails.

The exact remaining question is whether the one-`T` origin controls the
mixed histories in (4.3) strongly enough to prevent the grouped escape.
That is a moving-test/limit-exchange theorem, not another scalar positivity
or finite-projective-consistency question.

## 6. Reproducibility

The checker `verify_r725_grouped_conditional_tower.py` uses exact rational
arithmetic at `n=3`.  It enumerates the R-723 grid, verifies the selected
full-star factorization for signed soft probes and the hard endpoints,
checks equality of the cross and next-line Walsh tables, and verifies the
recurrences (0.1)--(0.4).  It also enumerates grouped and interleaved
replica histories through depth eight and checks the exact fraction
`2^(1-d)`.
