# Hostile audit of R-763 graph-release spraying attack

## 0. Verdict: ACCEPT WITH SCOPE QUALIFICATIONS

The frozen primary is mathematically correct in its stated negative and
conditional scope.  Its Blum--Hanson estimate has the right quantifiers and
constant, the moving-vector calculation has the exact limit `2/3`, and the
`lambda/kappa` firewalls agree with the frozen R-755/R-758/R-762 ledgers.
No registered general R-519 theorem supplies the scalar convex translate
decomposition used by the spraying lemma.

Two qualifications are binding when the report is cited later.

1. The moving Bernoulli vector in Section 5.2 is an `L2` quantifier stress,
   not an R-733 bounded-payload stress.  It satisfies

   ```text
   ||f_J||_2=1,              ||f_J||_infinity=sqrt(J). (0.1)
   ```

   Thus it proves that diffuse scalar weights do not control an arbitrary
   completed-depth-moving unit vector.  It does not satisfy the uniform
   one-cell `L_infinity` hypothesis of R-733 and is not an actual nonproduct
   R-519 compiler.
2. The rank-one formula in primary (3.1) is a faithful schematic summary of
   the Kalikow spraying mechanism, not a theorem identifying the present
   R-519 endpoint with those tower columns.  Ryzhikov's cited preprint does
   explicitly state a Blum--Hanson lemma, a small-return maximum-weight
   lemma, and a spraying argument for pairwise-independent joinings of a
   mixing rank-one transformation.  The primary correctly packages their
   desired analogue as the additional axiom `G_spray-R519` and does not
   claim it for a general transformation.

The phrase that `G_spray-R519` is “stronger than `G_row-release`” should be
read as “a more structured alternative sufficient closure.”  The two gates
do not have a proved logical implication between them: spraying kills the
protected response before release, whereas `G_row-release` transports a
positive response to the Cartesian endpoint.

Subject to those readings, no revision of the frozen primary is required.
It proves neither the Rokhlin multiple-mixing conjecture nor a
counterexample.

---

## 1. Diagonal release and pair-split algebra

At diagonal stage `k`, the old trace

```text
A_k=sum_(e_1,...,e_k,e)
       ||h_(e_1,...,e_k,e,...,e)||^2                 (1.1)
```

is exactly the slice `e_(k+1)=e` inside `A_(k+1)`.  Therefore, whenever
`A_k>0`,

```text
A_(k+1)=A_k+B_k,       B_k>=0,
lambda_k=A_(k+1)/A_k=1+B_k/A_k>=1.                 (1.2)
```

There is no inner product between two different address vectors in (1.2).
Consequently a small normalized factor `lambda_k/sqrt(M)` does not by
itself select any pair correlation.  The positivity of the entrance makes
the denominators in the operative release chain nonzero; outside that
chain `lambda_k` would simply be undefined when `A_k=0`.

For a pair split, direct expansion gives

```text
A=sum_(alpha,e)||z_(alpha,e)||^2,
C=sum_alpha||sum_e z_(alpha,e)||^2,

C-A=sum_alpha sum_(e!=f)Re<z_(alpha,e),z_(alpha,f)>,
kappa=C/A.                                          (1.3)
```

An orthogonal family has `C=A`, `kappa=1`, and every displayed off-diagonal
pairing zero.  This exactly disproves the proposed formal implication

```text
kappa/sqrt(M)->0  =>  a nonzero distinct-pair witness. (1.4)
```

For the coloured Walsh identity Gram on `E^t`, `|E|=M`, the counts are

```text
A_k=M^(k+1),       lambda_k=M,
A_j^split=C_j^split=M^t,       kappa_j=1.           (1.5)
```

For the all-equal lock on `L` orthogonal surviving directions, every
diagonal trace equals `L`, hence every `lambda_k=1`.  The fixed marked
conditional-source stress of R-762 has both `lambda_k=1` and `kappa_j=1`.
The primary preserves the essential scope distinctions: the first two are
same-`T` finite-stage stresses with a moving completed-table reader, while
R-762 has a fixed mark but deliberately lacks off-diagonal graph
provenance.

There are `2t-1` normalized factors.  If their nonnegative product tends to
zero, their minimum tends to zero; a finite pigeonhole extraction fixes one
factor index.  Equations (1.2)--(1.5) show why even that fixed bad factor
need not contain a nonzero pair witness.

---

## 2. Blum--Hanson estimate and its quantifiers

Let `f in L2_0` be fixed and

```text
S_n f=sum_z a_(n,z)U^z f,
a_(n,z)>=0,       sum_z a_(n,z)=1,
delta_n=max_z a_(n,z)->0.                           (2.1)
```

For fixed `K`, the mass of near pairs is

```text
N_(n,K)
 =sum_w a_(n,w)sum_(|z-w|<=K)a_(n,z)
 <=(2K+1)delta_n.                                   (2.2)
```

Mixing of `U` on the centered space says that, for every `eta>0`, one can
first choose `K` so that

```text
|<U^qf,f>|<=eta             for |q|>K.              (2.3)
```

The order of these choices is important: `f` and `eta` are fixed, then
`K=K(f,eta)` is selected, and only then is `n` sent to infinity.  Splitting
the exact norm square into near and far pairs yields

```text
||S_nf||_2^2
 <=(2K+1)delta_n||f||_2^2+eta.                      (2.4)
```

This proves `||S_nf||_2->0`.  A remainder `r_n->0` in `L2` is harmless by
the triangle inequality.  For a fixed reader `y in L2` and fixed bounded
mark `m`,

```text
|<y,S_nf+r_n>|<=||y||_2||S_nf+r_n||_2,
|int m|S_nf+r_n|^2|
 <=||m||_infinity||S_nf+r_n||_2^2.                 (2.5)
```

So both conclusions in primary (2.4) follow.  The result extends to a
fixed finite catalogue only when the catalogue size and the outer linear
coefficient bound stay fixed and the spraying condition holds for each
member.  It is not uniform over the whole unit ball of `L2_0`.

Nonnegativity is also typed correctly.  The argument controls a scalar
convex combination of powers.  A signed or operator-valued expansion is
not covered merely because its total variation or operator norm is
bounded.

---

## 3. Exact moving-vector firewall

On the Bernoulli coordinate subspace let `Ue_j=e_(j+1)` and

```text
f_J=J^(-1/2)sum_(k=1)^J e_(-k),
A_J=J^(-1)sum_(z=1)^J U^z.                          (3.1)
```

The coefficient of `e_d`, `-(J-1)<=d<=J-1`, in `A_Jf_J` is

```text
(J-|d|)/J^(3/2).                                    (3.2)
```

Orthogonality therefore gives

```text
||A_Jf_J||_2^2
 =[J^2+2sum_(q=1)^(J-1)q^2]/J^3
 =2/3+1/(3J^2).                                     (3.3)
```

This proves the stated limit `2/3`, with no asymptotic ambiguity.  Every
fixed coordinate coefficient in (3.2) tends to zero, and the norms are
bounded, so `A_Jf_J` is weakly null in the coordinate Hilbert space.  The
moving normalized reader `A_Jf_J/||A_Jf_J||` detects its nonvanishing norm.
The fixed mark `m=1` detects the same norm square.

For comparison, `||A_Je_0||_2^2=1/J`.  The sole difference is the forbidden
quantifier exchange: the base vector `f_J` is chosen after the diffuse
weight row is known.  As recorded in (0.1), its `L_infinity` norm diverges,
so this example is not promoted to an R-733 or actual graph-origin stress.

---

## 4. Markov operators versus convex powers

The finite examples in the primary prove exactly the claimed soft
nonimplications.

On the three-point cycle, conditional expectation onto
`{{0},{1,2}}` is a positive unital self-adjoint projection, but it does not
commute with the cycle.  Every convex polynomial in the Koopman cycle does
commute, so that projection is not orbit-convex.  This example addresses
arbitrary conditional expectations, not the stronger stationary R-519
origin.

The second example addresses commutation.  For `S=T times T`, coordinate
swap commutes with `S` and is a Markov unitary.  Applied to a nonconstant
first-coordinate function it produces a second-coordinate function, while
every convex combination of powers of `S` preserves the first-coordinate
subspace.  Thus even the Markov centralizer can be strictly larger than the
convex power closure.

The actual R-519 operator has additional conditional-square and graph
provenance.  The examples do not prove that this origin can never yield a
convex translate decomposition; they prove that positivity, unitality and
commutation alone cannot yield one.  The primary's formulation “no
registered theorem gives (3.1)” is therefore correct.  It must not be
upgraded to a no-go theorem for every actual R-519 compiler.

---

## 5. Rank-one literature scope

The cited recent source exists: V. V. Ryzhikov,
[*Around Kalikow's theorem on multiple mixing*](https://arxiv.org/abs/2607.11852),
submitted 13 July 2026.  Its Section 2 explicitly states a Blum--Hanson
lemma for diffuse nonnegative power weights and a small-return lemma for
mixing rank-one tower bases.  Section 3 uses light tower columns to spray a
pairwise-independent three-fold joining.  This directly supports the
three pieces invoked by the primary.

The classical theorem that mixing rank-one transformations and flows mix
of every multiplicity is also correctly documented in
[Ryzhikov's 1993 paper](https://www.mathnet.ru/eng/sm1042).  Neither source
says that an arbitrary mixing transformation, or the present protected
R-519 Gram field, has a rank-one column-offset representation.

Accordingly primary (3.1)--(3.2) should be read inside the rank-one tower
route: fixed tower-approximable tests, nonnegative column masses, a
vanishing tower error, and a small-return/diffuse-column selection.  The
new axiom `G_spray-R519` explicitly asks for all of that on the same actual
JOINT-marked rows.  This is a valid analogy and conditional target, not a
literature citation purporting to close the general case.

---

## 6. Final ledger

```text
diagonal lambda slice identity;                              PASS
pair-split kappa/off-diagonal identity;                       PASS
bad release factor -> fixed nonzero pair witness;             FALSE
fixed-f scalar convex spraying -> L2 zero;                    PASS
fixed-reader and fixed bounded-mark consequences;             PASS
moving f_J norm square ->2/3;                                 PASS EXACT
moving f_J satisfies uniform R-733 L-infinity scope;           NO
arbitrary Markov or commuting Markov -> convex powers;         FALSE
rank-one BH/small-return/spraying literature analogy;          PASS SCOPED
general actual R-519 -> scalar convex translate package;       OPEN
G_spray-R519 or G_row-release;                                 OPEN
```

The frozen R-763 report is accepted with the two scope qualifications in
Section 0.  It is an exact boundary audit, not a proof or disproof of
multiple mixing.
