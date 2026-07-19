# Independent R-755 audit: marked pair entry and coherence

## 0. Verdict

**ACCEPT.**  The corrected R-755 snapshot cleanly separates the two types
that had previously been joined only informally:

```text
R-753: a positive physical bilinear scalar at pi_all,
R-519: a protected positive-semidefinite Gram field at pi_pair.
```

No polarization identity supplies the missing positive, same-chronology map
between them.  The report therefore correctly keeps
`G_PSD-identification` open.

Conditional on having one protected Gram field, the exact full-chain ledger
is

```text
Q_pair/Q_all
 =product_(k<t-1) lambda_k/sqrt(M),

Q_disc/Q_pair
 =product_(j<t) kappa_j/sqrt(M).
```

The first product measures positive diagonal anti-concentration; the second
measures off-diagonal coherence.  Together they account for all
`(t-1)+t=2t-1` adjacent releases.  Positivity alone supplies neither the
required `sqrt(M)` scale nor a compiler connecting the R-753 scalar to this
ledger.

The response-weighted reader inequality is an exact Cauchy--Schwarz
consequence.  Both Bernoulli examples are valid literal same-row finite-stage
stresses.  Their firewalls are essential and correctly stated: the static
conditional expectation is not invariant; its invariant orbit closure loses
the diluted diagonal, while the second stress uses a moving mark and no
completed bad-cluster provenance.

No multiple-mixing proof or counterexample follows.

Audited snapshots:

```text
7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6  r755_marked_pair_entry_coherence.md
8904056dc9ba3df0096b2a76bacee7b7eb00e4a0232fa35a9ed78ea262d0317a  verify_r755_marked_pair_entry_coherence.py
```

---

## 1. P0 typing and the full normalization ledger

R-753 constructs

```text
Q_all^DER=M^(-1/2)sum_(u<v)gamma_(u,v),
```

where the `gamma` are real symmetrized bilinear coefficients.  Their sum may
be positive although individual entries have either sign.  This does not
produce vectors `h_bold e` satisfying

```text
G(bold e,bold f)=<h_bold e,h_bold f>.
```

In particular, finite polarization gives a signed combination of quadratic
forms, not a positive protected term with a common arm cut and chronology.
The primary's `G_PSD-identification` firewall is therefore necessary.

Inside a granted protected Gram field, define

```text
A_k=sum_(e_1,...,e_k,e)
       ||h_(e_1,...,e_k,e,...,e)||^2.
```

The set summed by `A_k` occurs as the slice where the newly released label
equals the common tail label inside `A_(k+1)`.  Nonnegativity gives
`A_(k+1)>=A_k`.  If `A_k>0`, put
`lambda_k=A_(k+1)/A_k`.  Since the new partition has one additional unit
address block,

```text
Q_(k+1)/Q_k=lambda_k/sqrt(M).
```

Iteration from `k=0` through `t-2` gives the first product.  R-754's already
audited same-row double count gives the second product with `kappa_j` through
the `t` ket/bra releases.  The report correctly treats a positive liminf of
the corresponding cumulative products as sufficient hypotheses, not proved
consequences of positivity.

Internal endpoint-collision removal is not hidden in this finite algebra.  A
lower bound surviving that removal is part of the physical origin gate.

---

## 2. Response-weighted reader inequality

In the Hilbert direct sum over tails, let

```text
Z=(Z_alpha)_alpha,
y=(y_alpha)_alpha,
C=||Z||^2,
Y=||y||^2,
R_y=Re<y,Z>.
```

Cauchy--Schwarz gives `R_y^2<=YC`.  Since `kappa=C/A`, division by
`A sqrt(M)` yields exactly

```text
kappa/sqrt(M)>=R_y^2/[sqrt(M) A Y].
```

Thus the condition

```text
R_(y,j)^2>=c_j sqrt(M) A_j Y_j
```

implies `Q_(j+1)/Q_j>=c_j`; multiplication proves the stated fixed-chain
lower bound.  Choosing `y=Z` shows that the abstract inequality itself is
tautologically sharp.  Its unproved content is entirely in producing a
reader from the inherited mark before the relevant release, with the needed
energy budget and proper-face provenance.

The square-root trace special case is also normalized correctly.  If `Y=1`,
`|R_y|>=rho sqrt(M)`, and `A<=C_0 sqrt(M)`, then the last display gives
`kappa/sqrt(M)>=rho^2/C_0`.  The weaker condition `A=o(M)` does not reach this
threshold.

The weighted Paley--Zygmund paragraph is valid: under
`p_alpha=A_alpha/A`, the random variable `kappa_alpha` has mean `kappa`, and
the asserted second-moment hypothesis gives the stated positive-mass tail.
That second moment is explicitly assumed rather than inferred from proper
faces.

---

## 3. Static conditional-expectation stress

For each word `w`, put

```text
F_w=product_(i=1)^t xi_(i,w).
```

The `F_w` are independent Rademacher signs.  Conditional on the full vector
`(F_w)_w`, a nonempty proper product of the colour signs in any word column
has mean zero.  Hence the coloured edge product `H_(a_1,...,a_t)` survives
only when every colour uses the same unordered edge `a={u,v}`; in that case
it becomes `F_uF_v`.

Given `S=sum_w F_w`, exchangeability and

```text
S^2=N+2sum_(u<v)F_uF_v
```

give

```text
P H_(a,...,a)=(S^2-N)/[N(N-1)].
```

Using `E S^4=3N^2-2N`, its squared norm is

```text
E(S^2-N)^2/[N^2(N-1)^2]
 =2N(N-1)/[N^2(N-1)^2]
 =1/M.
```

At every partial diagonal release exactly `M` all-equal tuples survive, so
`A_k=1` and `lambda_k=1`.  At the internally endpoint-disjoint protected
pair node none survives for `t>=2`, because an all-equal tuple has only two,
not `2t`, distinct endpoints.

This is a genuine finite-stage probability conditional expectation built
from fixed rolewise pair payloads evaluated at powers of one Bernoulli shift.
It is not invariant.  The primary's invariant-closure calculation is also
correct: if

```text
S_n=sum_w F_(n+s_w),
p(z)=sum_w z^(s_w),
```

then `p` is a nonzero Laurent polynomial and hence nonzero almost everywhere
on the circle.  The bilateral translates of `p` are dense in the Lebesgue
cyclic space, so every `F_n` is measurable with respect to
`sigma(S_n:n in Z)`.  Conditioning on that orbit factor retains the diagonal
lock but changes each surviving norm from `1/M` to `1`.  Thus invariant
completion and effective-diagonal dilution are not simultaneously supplied
by this stress.

---

## 4. Coloured Walsh full-chain stress and moving mark

Without the projection, different coloured edge tuples are distinct Walsh
characters, so

```text
<H_bold a,H_bold b>=1_(bold a=bold b).
```

Therefore `A_k=M^(k+1)` and `lambda_k=M`.  At pair split `j`, every
`z_(alpha,e)` is a sum of `M^j` orthonormal tuple characters and different
`(alpha,e)` index disjoint character sets.  There are `M^(t-j)` such vectors,
so

```text
A_j=C_j=M^t,
kappa_j=1.
```

The resulting ratios are exactly

```text
Q_pair/Q_all=M^((t-1)/2),
Q_disc/Q_pair=M^(-t/2),
Q_disc/Q_all=M^(-1/2).
```

For one colour,

```text
Z_i=(R_N^2-N)/sqrt(2N(N-1)),
R_N=sum_w xi_(i,w).
```

The standard Rademacher moments through order eight give

```text
E Z_i^4
 =[60N^4-312N^3+524N^2-272N]/[4N^2(N-1)^2]
 <=15.
```

Since `E Z_i^2=1`, interpolation yields
`E|Z_i|>=1/sqrt(E Z_i^4)>=1/sqrt(15)`.  With

```text
psi_i=sgn(Z_i)-E sgn(Z_i),
Psi=product_i psi_i,
```

one has `||Psi||_infinity<=2^t` and, by colour independence,

```text
E[Psi product_i Z_i]
 =product_i E|Z_i|
 >=15^(-t/2).
```

The mark is centred pure top across the complete colour tracks.  It is also
table-dependent and moving.  Moreover, the edge characters have triangle
relations even though their Gram matrix is the identity.  Product convergence
belongs to the underlying fixed-arity Bernoulli vertex row.  These facts
prevent the stress from being promoted to a completed inherited nonproduct
graph compiler.

---

## 5. Scope verdict

The report has established an exact conditional reduction and two sharp soft
implication obstructions.  The full remaining origin statement is still:

```text
G_PSD-identification
+ G_diagonal-spread
+ G_pair-coherence
```

on one completed chronology and compiler.  The first two comprise R-738 Gate
P0 / `G_pair-entry`; the last is Gate P1 / `G_split`.  None is proved here.

`verify_audit_r755_marked_pair_entry_coherence.py` independently checks the
frozen hashes, exact release normalizations, both finite Bernoulli laws, the
fourth-moment and marked-response bounds, reader Cauchy, and the scope guards.
It does not certify any completed-provenance gate.
