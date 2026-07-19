# Independent R-756 audit: invariant diluted spread

## 0. Verdict

**ACCEPT after one material typing correction.**  The frozen R-756
construction is a valid completed stationary Hilbert/PSD implication stress.
Its bilateral gap channels are orthogonal, its cyclic projection has the
claimed exact action, and the unrestricted R-755 release masses satisfy

```text
A_all=A_pair=1,        lambda_k=1,
Q_pair/Q_all=M^(-(t-1)/2).
```

The original draft did not distinguish this collision-permitting tuple
ledger from the genuine R-519 arm sector.  That omission was material: every
tuple surviving the projection has `e_1=...=e_t`, while R-519 requires all
`2t` endpoints to be distinct.  The corrected snapshot now states and checks

```text
A_pair^disj=0.
```

Thus the construction does not provide a positive protected graph
coefficient.  It remains a legitimate, and in the disjoint sector even
stronger, negative test for any attempted derivation from stationarity,
Hilbert positivity, the diluted all-equal trace, and literal same-shift input
syntax alone.

The bounded moving mark and fourth-moment estimate are correct.  The
constant-adjoined projection is not Markov: with Walsh degree measured in
the iid top signs `F_n`, its range has degrees zero and two, whereas `x^2`
has a nonzero degree-four part.  Jensen therefore gives an immediate
contradiction if positivity preservation is assumed.

All physical firewalls are now explicit: the operator is not Markov, it and
the mark depend on the finite address catalogue, its surviving tuples are
collision-only, and the underlying Bernoulli shift mixes of all orders.  No
multiple-mixing proof or counterexample follows.  The orbit-algebra
multiplicity statement is correctly left open.

Audited snapshots:

```text
bf108e04dbad860cf0494c66e209419d4aa6dd1aae6687ba8d75daccbde82660  r756_inv_dilute_spread.md
40d8ab05d65828dae5a523a80695d70346b6f1cec479580a12f72743279a9f5e  verify_r756_inv_dilute_spread.py
```

---

## 1. Sidon gaps and the bilateral cyclic space

For `s_w=L2^w` and an oriented edge `e={u,v}`, `u<v`, the positive gap is

```text
g_e=L2^u(2^(v-u)-1).
```

The odd factor shows that the two-adic valuation determines `u`, after which
the quotient determines `v-u`.  Hence positive gaps are pairwise distinct;
the negative gaps are their distinct negatives and cannot coincide with a
positive one.  No zero gap occurs.

The top signs

```text
F_n=product_(i=1)^t epsilon_(i,n)
```

are iid Rademacher signs.  Consequently

```text
q_(g,n)=F_nF_(n+g)
```

is the Walsh character of the two-point top support `{n,n+g}`.  For positive
`g,h`, equality of two such supports forces equality of their minima and
maxima, hence `(g,n)=(h,m)`.  Distinct gap channels and common translation
then give

```text
<U^a x,U^b x>=1_(a=b).
```

Because every integer translate is included, the closed cyclic space is
invariant under both `U` and `U^*`; its orthogonal projection `P` therefore
commutes with the bilateral Koopman unitary.  No finite-window limit is being
silently substituted here.

---

## 2. Exact projection and the collision firewall

For a coloured tuple `bold e=(e_1,...,e_t)`, its Walsh support on colour
track `i` is the two-point set belonging to `e_i`.  A summand of `U^n x`
uses one common translated two-point set on every colour track.  A nonzero
inner product therefore first forces

```text
e_1=...=e_t=e.
```

Matching the remaining common support to the summand from `e'` forces
`g_e=g_(e')`, hence `e=e'` by the unique-gap lemma, and then forces `n=0`.
Since `(U^n x)_n` is orthonormal,

```text
P H_(e_1,...,e_t)
 =M^(-1/2)x  if e_1=...=e_t,
 =0          otherwise.
```

There are exactly `M` surviving tuples, each of squared norm `1/M`.  The
same count applies at every partial R-755 diagonal release, proving
`A_k=1` and `lambda_k=1`.  The unit-address normalization loses one factor
`sqrt(M)` at each of the `t-1` releases, so the displayed normalized ratio
is exact.

This count is deliberately unrestricted.  If the `2t` word endpoints are
required to be mutually distinct, then no all-equal tuple is admissible for
`t>=2`; hence the legal R-519 diagonal mass is zero.  The correction prevents
the stationary spectral stress from being mis-typed as an actual positive
protected pair coefficient.  It also prevents “distinct edge gaps” from
being confused with pairwise separation of the projected role tuple.

---

## 3. Trace rigidity and normalization

For an orthonormal edge family `(Y_e)`, let

```text
x=M^(-1/2)sum_e Y_e,
h_e=G^(1/2)Y_e,
```

where `0<=G<=I` and `Gx=x`.  Functional calculus gives
`G^(1/2)x=x`, so `sum_e h_e=sqrt(M)x`.  Vector Cauchy--Schwarz yields

```text
1<=sum_e||h_e||^2=A_all.
```

If equality holds, equality in Cauchy--Schwarz forces all `h_e` to be equal,
and their sum gives `h_e=x/sqrt(M)`.  Applying `G^(1/2)` once more gives
`GY_e=x/sqrt(M)`.  The primary uses no order-positivity in this argument;
`G>=0` is only Hilbert/operator positivity.

For the constructed orthogonal projection, `P^(1/2)=P`; hence each
all-equal vector has norm squared `1/M`, their raw sum is one, and their
average diagonal is exactly `1/M`.  There is no missing factor of `M` in
the transition to the R-755 `lambda` ledger.

---

## 4. Bounded mark and fourth moment

Writing `R_N=sum_w F_(s_w)` and `M=N(N-1)/2`, one has

```text
x=M^(-1/2)sum_(u<v)F_(s_u)F_(s_v)
 =(R_N^2-N)/sqrt(2N(N-1)).
```

The standard Rademacher moments are

```text
E R_N^4=3N^2-2N,
E R_N^6=15N^3-30N^2+16N,
E R_N^8=105N^4-420N^3+588N^2-272N.
```

Expanding `(R_N^2-N)^4` gives exactly

```text
E x^4
 =[60N^4-312N^3+524N^2-272N]/[4N^2(N-1)^2].
```

The difference between `15` and this fraction is positive for `N>=2`,
because its numerator over the common denominator is
`16N(N-1)(12N-17)`.  Also `E x^2=1`.  The `L1-L2-L4` interpolation inequality
therefore gives `E|x|>=1/sqrt(15)`.

For

```text
psi=sgn(x)-E sgn(x),       sgn(0)=0,
```

one has `E psi=0`, `||psi||_infinity<=2`, and, since `Ex=0`,

```text
<psi,Px>=<psi,x>=E|x|>=1/sqrt(15).
```

This is a uniformly bounded response at each fixed catalogue, but the
primary correctly labels `psi` as moving/self-generated rather than as the
one inherited all-depth DER mark.

---

## 5. Why the projection is not Markov

Walsh degree in this argument is degree in the iid top coordinates `F_n`.
Equivalently, degree two and four below mean elementary coloured degrees
`2t` and `4t`; the chaos separation is unchanged.  The nonconstant range of
`P` lies in the closed degree-two top chaos.

There is also a useful exact expansion.  For the complete edge catalogue on
`W`, products of equal edges give the constant term, ordered edge pairs
sharing one vertex give each two-point character `2(N-2)` times, and ordered
disjoint edge pairs give each four-point character six times.  Thus

```text
x^2
 =1+[2(N-2)/sqrt(M)]x
   +(6/M)sum_(S subset W, |S|=4) product_(w in S)F_(s_w).       (5.1)
```

The last term is nonzero for `N>=4` and orthogonal to constants and the
whole cyclic space `K`.  Therefore `x^2` is not in
`Ran(Q)`, where `Q=P_constants direct-sum P`.

If this unital self-adjoint projection were positivity-preserving, the
commutative Jensen/Kadison inequality would give

```text
Q(x^2)>=(Qx)^2=x^2.
```

Both sides have the same integral because `Q1=1` and `Q=Q^*`, so the
nonnegative difference would vanish.  This would put `x^2` in the range,
contradicting (5.1).  Hence the construction supplies an invariant Hilbert
projection, not a Markov operator, conditional expectation, or
factor-relative conditional square.

---

## 6. Scope of the surviving lemma

The stress proves only that no combination of the four isolated numerical
properties can force diagonal spread.  It does not test their simultaneous
occurrence inside one completed off-diagonal probability graph hierarchy.
The remaining proposed lemma must use, on the same compiler and chronology,

```text
order-positive/Markov multiplication structure,
the inherited fixed DER mark,
all-depth projective graph provenance,
and the legal internally-disjoint R-519 sector.
```

The primary states the orbit-algebra multiplicity bound as an open
hypothesis, keeps `G_PSD-identification` separate, and does not claim that
this lemma would also prove R-754's later `kappa` coherence gate.  This scope
is correct.
