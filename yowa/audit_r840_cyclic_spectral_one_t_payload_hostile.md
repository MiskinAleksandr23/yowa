# R-843: hostile audit of the cyclic spectral one-T payload attack

## 0. Verdict

**ACCEPTED UNCHANGED / DIRECT-INTEGRAL CRITERION, LOCAL RESPONSE, INFINITE
TENSOR AMPLIFICATION, AND ENDPOINT/SOURCE SCOPE ALL PASS.**

R-840 proves a precise scalar-multiplier criterion and constructs a mixing
same-system fixed-payload endpoint firewall.  The construction does not
realize its nonproduct joining as a cluster of separated powers of the
Bernoulli source.  The hostile audit found no required primary repair.

The accepted boundary is:

```text
fiberwise scalarity on all endpoint fibers
  is necessary and sufficient for a scalar von Neumann lift;

a normalized Wiener representative
  is an additional requirement for an ell^1 payload lift;

one fixed literal same-T endpoint payload
  need not have bounded response-minimal targets;

the common separated source-graph certificate
  is not present in the firewall and remains the open input.
```

Thus the residual remains

### `G_source-graph-forces-Wiener-payload-tightness`.

R-840/R-843 do not solve the fixed-payload gate, the zero-entropy case, or
multiple mixing, and construct no separated graph-origin counterexample.

---

## 1. Frozen provenance

The audited primary bundle is frozen by
`cyclic_spectral_one_t_payload_r840.sha256`:

```text
da69480002647b926fe050b1c269998d2c226c849ae182fe7f053ca0bb1695a6
  r840_cyclic_spectral_one_t_payload_attack.md

a987fbb93abfb0e9c94d2dee02235066a649f69994be066639a02f4210f0fd0e
  verify_r840_cyclic_spectral_one_t_payload_attack.py
```

The manifest itself has SHA-256

```text
5480e9926e8468d3a8998cc70bf235c1f230055df0eccd7513ec964040af65b7.
```

The primary pins the repaired/audited R-826/R-832 bundles and the R-788
source gate.  R-843 did not edit any R-840 primary artifact.

---

## 2. Direct-integral criterion and measurability

Let

```text
K=closure span{U^t h_n,U^tPh_n:t in Z,n in C}.            (2.1)
```

Because `P` commutes with `U`, it sends either displayed generator back
into the same span.  Since `P=P^*`, invariance makes `K` reducing for `P`;
the two-sided powers make it reducing for `U`.  In a maximal spectral
representation of `U|K`, every operator in the commutant, and in particular
`P`, is a measurable decomposable field `P(zeta)`.

For the countable endpoint family put

```text
E_xi(zeta)=closure span{h_n(zeta):n in C}.                (2.2)
```

A scalar Borel functional-calculus operator acts as
`phi(zeta)I` on every multiplicity fiber.  Hence

```text
phi(U)h_n=Ph_n for all n
```

is equivalent almost everywhere to

```text
P(zeta)|E_xi(zeta)=phi(zeta)I.                            (2.3)
```

If the endpoint fiber is nonzero, idempotence of `P(zeta)` forces
`phi(zeta)^2=phi(zeta)`, so `phi` is zero or one and the whole endpoint
fiber lies in the kernel or the range.  This is exactly R-840 Theorem 1.1.

The converse indicator is measurable.  With a countable enumeration,
define

```text
A_1=union_n{||h_n||>0}
    intersect intersection_n{||P h_n-h_n||=0},

A_0=union_n{||h_n||>0}
    intersect intersection_n{||P h_n||=0}.               (2.4)
```

All norms in (2.4) are measurable fiber functions.  Under the range/kernel
hypothesis, `A_0,A_1` are disjoint and cover the nonzero endpoint fibers;
`phi=1_(A_1)` works, with any value on the zero fibers.  Thus no measurable
selection gap is hidden in the theorem.

Multiplicity is the real obstruction.  A vector can be cyclic for its own
scalar `U`-module while `Ph` has a transverse fiber component; adjoining
`Ph` then raises the reducing multiplicity.  The endpoint formula
`h_n=P_top sum f_lU^ng_l` does not make the decomposable projection central.

Even a measurable scalar indicator gives only a von Neumann multiplier.
An `ell^1(Z)` convolution has a continuous Wiener Fourier transform.  To
produce the R-832 lift it must agree with the indicator on every endpoint
spectral measure and satisfy

```text
hat c(1)=sum_t c_t=1                                    (2.5)
```

to preserve endpoint constants.  Conversely any lift specifically of the
diagonal convolution form has these properties.  R-840 correctly does not
infer Wiener regularity from measurability or simple spectrum.

---

## 3. Local three-state response and its support projection

On the uniform three-point space, R-840 uses

```text
r=(-1,0,1),

e=[-3 -1  4;  1 -3  2;  2  4 -6],
h=[-1  0  1;  1 -1  0;  0  1 -1].                       (3.1)
```

Both matrices have zero row and column sums, and exact normalized inner
products give

```text
<h,e>=7/3,                ||e||_2^2=32/3,
P_eh=(7/32)e=p.                                           (3.2)
```

The density

```text
D(x,y,z)=1+r(x)e(y,z)/12                                 (3.3)
```

lies in `[1/2,3/2]`.  Summing over `x` uses `sum r=0`; summing over `y` or
`z` uses the row/column centering of `e`.  Therefore all three pair
marginals are exactly uniform product, while the nonconstant density makes
the threefold law nonproduct.

For the conditional channel,

```text
Q_site F(x)=int F +(r(x)/12)<F,e>.                       (3.4)
```

Its adjoint maps a source function to a linear combination of `1` and `e`.
Both directions occur, so

```text
closure Ran Q_site^*=span{1,e}.                           (3.5)
```

The support projection of `Q_site^*Q_site` is consequently
`P_1+P_e`, independently of the nonzero singular-value normalization.

Set

```text
a=(2-h)/3,                    b=(P_1+P_e)a=(2-p)/3.       (3.6)
```

Then

```text
1/3<=a<=1,
3/8<=b<=53/48,                  b(2,2)=53/48.             (3.7)
```

Thus the local support projection is positivity-preserving on this
particular input but not `L^infinity` contractive.  R-840 does not claim it
is a positive/Markov projection on every input.

---

## 4. Infinite tensor support and the unbounded target

Take iid copies of (3.3) over ordinary time.  The three coordinate
processes are the same three-symbol Bernoulli shift, every process pair is
independent, and the threefold self-joining is invariant and nonproduct.
Its conditional operator is the infinite tensor product of the local
channels.

On a finite cylinder, a tensor basis vector survives the support of `Q^*Q`
exactly when each active local remote factor lies in `span{1,e}`.  Hence on
the increasing cylinder spaces the support projections are the tensor
products of `P_1+P_e`.  Their compatible strong limit is the global support
projection.  Every nonconstant surviving cylinder is row- and
column-centered as a function of the two complete remote processes, so
globally

```text
P_bar=P_1+P_0                                             (4.1)
```

on `C1 direct-sum H_Y tensor H_Z`, with `P_0` the actual full-top response
support projection.

Let disjoint blocks `F_k` have size `k`, put `lambda=53/48`, and use

```text
A_k=product_(t in F_k)a_t,
C=sum_(k>=1) k lambda^(-k),
f=C^(-1)sum_(k>=1)k lambda^(-k)A_k.                      (4.2)
```

Since `0<=A_k<=1` and the coefficient series converges, (4.2) converges
uniformly and `0<=f<=1`.  Expanding `a=2/3-h/3`, every nonconstant term
contains at least one row/column-centered local matrix `h_t`; after
integrating over either complete remote role it vanishes.  Thus

```text
f in C1 direct-sum H_Y tensor H_Z.                        (4.3)
```

Let `f_N` be the partial sums.  Tensorization gives

```text
P_bar f_N=C^(-1)sum_(k<=N)k lambda^(-k)
                       product_(t in F_k)b_t.             (4.4)
```

Uniform convergence of `f_N` implies `L2` convergence, and the projection
is an `L2` contraction.  Therefore the right sides of (4.4) are `L2`
Cauchy.  They are also pointwise increasing and nonnegative.  Their
pointwise limit consequently agrees almost everywhere with

```text
G=P_bar f in L2.                                         (4.5)
```

This justifies both the series identity and positivity of `G`; no
`L^infinity` convergence of the projected series is asserted.

On the positive-probability cylinder where every coordinate in `F_k`
equals `(2,2)`, the `k`-th product in (4.4) is `lambda^k`.  After its
coefficient is applied, that one summand equals `k/C`.  All other summands
are nonnegative, so `ess sup G>=k/C` for every `k`.  Hence

```text
G in L2 but G notin L-infinity.                           (4.6)
```

The disjointness of the blocks is compatible with the construction and
also makes the amplification events transparent; no independence estimate
is needed for essential unboundedness.

---

## 5. Payload, top-sector, and uniform-tail typing

The remote system for the response channel is

```text
R=Y times Z,                  U_R=U tensor U.              (5.1)
```

The one fixed payload on `R times R` is

```text
xi=(f tensor 1+1 tensor f)/2.                             (5.2)
```

It is symmetric, algebraic with two terms, bounded, and has projective norm
at most one.  The graph restriction map is licensed by this algebraic
presentation and gives for every integer `n`

```text
B_n^xi=(f+U_R^nf)/2.                                     (5.3)
```

Because `f` belongs to constants plus the full top and `P_bar=P_1+P_0` on
that sector,

```text
int B_n^xi+P_0P_topB_n^xi
 =P_barB_n^xi
 =(G+U_R^nG)/2=:g_n.                                    (5.4)
```

The support projection commutes with `U_R` by invariance of the joining.
Since `G>=0`, every target satisfies `g_n>=G/2` and is unbounded.

For an arbitrary bounded projective payload `zeta`, endpoint restriction
is contractive:

```text
||B_n^zeta||_infinity<=||zeta||_(pi,infinity).           (5.5)
```

On two remote roles,

```text
Pi=P_1+P_top,
Pi H=H-E(H|Y)-E(H|Z)+2EH,                                (5.6)
```

so `||Pi H||_infinity<=5||H||_infinity`.  If the payload norm is at most
`M`, then `||Pi B_n^zeta||_infinity<=5M`.  On `{G>20M}`,

```text
|Pi B_n^zeta-g_n|>=G/2-5M>=G/4.                          (5.7)
```

Therefore

```text
||Pi B_n^zeta-g_n||_2^2
 >=(1/16)int_(G>20M)G^2>0                               (5.8)
```

uniformly in `n`.  Essential unboundedness makes the tail set positive for
every finite `M`.  The `Pi` error is exactly the orthogonal combination of
the endpoint constant error and full-top error, so (5.8) is the relevant
R-826 approximation obstruction.  It proves that any target-order family
with vanishing error must have projective norms escaping to infinity.

---

## 6. Endpoint graph versus source graph

The construction uses one Bernoulli transformation `T` in all three roles,
one invariant same-system pairwise-independent joining, its genuine
conditional Markov channel, and one fixed payload.  Every `B_n` is the
literal restriction of that payload to the diagonal scalar-power graph of
`T_R`.  Thus it is stronger than a freely chosen finite endpoint catalogue.

It does **not** produce the joining as a limit

```text
(Id,T^(a_j),T^(b_j))_*mu ->lambda
```

along separated powers of the same source transformation.  A Bernoulli
shift mixes of all orders, so every such separated limit is product and
cannot equal the local nonproduct law (3.3).  Nor does the firewall have
zero entropy.

Accordingly R-840 refutes only the inference

```text
same-system invariant Markov channel
 + one fixed same-T endpoint graph payload
 => bounded-projective/Wiener tightness.                  (6.1)
```

It does not refute a theorem using the common separated **source** graph
which simultaneously produced `Q` and the payload.  Adding that tag to the
negative example would already construct a nonproduct multiple graph
cluster and cross the main open boundary.

---

## 7. Final audit ledger

```text
reducing endpoint module and decomposable support projection;       PASS

fiberwise scalar criterion and measurable 0/1 indicator;           PASS

normalized Wiener condition distinct from von Neumann scalarity;    PASS

local density positivity and all pair marginals product;            PASS

Ran Q_site^*=span{1,e} and support P_1+P_e;                         PASS

local values 1/3<=a<=1 and 3/8<=b<=53/48;                          PASS

global support projection on cylinders and full-top typing;         PASS

f_N->f uniformly, P_bar f_N->G in L2;                              PASS

positive projected series and G notin L-infinity;                   PASS

two-term symmetric payload and literal B_n formula;                 PASS

Pi L-infinity bound and uniform positive tail error;                PASS

endpoint same-T graph origin;                                       PASS

separated source-power cluster origin;                              FALSE

zero-entropy firewall;                                              FALSE

source-graph Wiener/payload tightness;                              OPEN

R-826 fixed-payload gate;                                           OPEN

multiple mixing theorem;                                            OPEN

graph-origin counterexample;                                        NONE.
```

R-840 is accepted unchanged.  Its spectral theorem is measurable and
properly typed, its unbounded target is a legitimate `L2` support-projection
image of one bounded fixed payload, and its missing source-origin tag is
stated rather than assumed.

