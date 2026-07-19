# R671 — physical cyclic quotients of repeated-shape line codes

Status: frozen completed branch, awaiting only registry-side disposition.
This branch deliberately does not use martingale profiles,
spectral polymeasures, real stability, joining-tree gluing, Stein kernels,
rematching norms, inducing/replication, toric minors, or regeneration.

## 1. Proposed operation and type audit

Start at a least failed order `r>=3`, pass to one fixed finite partition `P`,
and normalize a bad row to integer shapes

    S_m={a_0(m)=0,a_1(m),...,a_{r-1}(m)}.

After a subsequence, the `P`-name laws on `S_m` converge to a non-product
law `lambda` all of whose proper marginals are product.  The operation here
is to add several shapes and inspect the *same physical name* at every
sum.  Addition supplies exact commuting grids which arbitrary
pairwise-independent joinings do not possess.

There is an essential type distinction.  For original readers `f_i`, an
axis line uses `f_i` at its `i`th cell.  Multiplying two overlapping line
characters gives factors `f_i f_j`, not squares, when the roles differ.
Thus the one-variable Laurent cancellations below are **not** legal for a
general typed witness merely because all readers are measurable with
respect to one partition.

For the scalar part of this branch I use the exact homogeneous-sign
reduction already proved independently in R-141 (and audited again in
R-143): from a least-order typed defect it constructs a mixing cyclic root
of a finite Cartesian power, and then an independent Bernoulli sign lift,
with one fixed centered sign `G` and a separated signed row such that

    c_m = E product_i G o R^{a_i(m)} -> rho != 0.                (1.1)

The new `R` retains every already known order below `r`.  This is precisely
what licenses cancellation of two occurrences at one physical scalar site.
Without this reduction, the typed axis code described in Section 7 is the
correct adversarial object and the Laurent argument does not apply.

## 2. Quantified mixed-radix sum-grid lemma

Let `g(S)=min_{i!=j}|a_i-a_j|` and
`D(S)=max_i a_i-min_i a_i`.  For every fixed `d` one can select, for each
outer index `q`, shapes `S_{m_1(q)},...,S_{m_d(q)}` such that every index
tends to infinity and

    g(S_{m_k(q)}) > 2 sum_{h<k} D(S_{m_h(q)}) + q.                 (2.1)

For `u=(u_1,...,u_d) in [r]^d` put

    b_u(q)=sum_k a_{u_k}(m_k(q)).

Then

    min_{u!=v}|b_u(q)-b_v(q)| -> infinity.                       (2.2)

Indeed, at the largest coordinate `k` where `u_k!=v_k`, the contribution
of that coordinate has modulus at least `g(S_{m_k(q)})`, while all lower
coordinates together have modulus at most `sum_{h<k}D(S_{m_h(q)})`.

Consequently, compactness gives a limiting law `Lambda_d` of

    ( P(T^{b_u(q)}x) : u in [r]^d )

such that:

1. every coordinate-axis line has law `lambda`;
2. every set of at most `r-1` cells has product law (least-order
   minimality plus (2.2));
3. the construction uses the same fixed system, fixed partition, ordinary
   limits, and arbitrary signed original rows.

For completeness, the limits can be made projectively consistent.  For
each `N`, choose an `N`-shape hierarchy satisfying (2.1), with every shape
index at least `N`, and take all its zero-role restrictions of depths
`d<=N`.  Compactness and one diagonal subsequence give limits at every
fixed `d`; because `a_0=0`, the depth-`d` law is literally the zero slice
of the depth-`d+1` law before taking limits.  Every used shape index tends
to infinity and (2.2) holds with lower bound `N`, so the three properties
above pass to this one projective family.

## 3. Exact abstract stress: tensor parity-check catalogues

The preceding constraint alone is not sufficient.  For fair signs and
`rho in [-1,1]`, set

    lambda_rho(x_1,...,x_r)=2^{-r}(1+rho product_i x_i).          (3.1)

Let `V={v in F_2^r: sum_i v_i=0}`.  On the `d`-grid, the homogeneous code

    C_d = V tensor ... tensor V   (d factors)                    (3.2)

is exactly the binary array space having even parity on every coordinate
line.  An affine translate gives either prescribed common line parity when
the affine system is soluble.  Uniform measure on that affine code has:

* the uniform hard-parity law on every line;
* uniform product marginals on every set of fewer than `r` cells, because
  the dual distance of `C_d` is `r`;
* projectively compatible zero-coordinate slices, after choosing compatible
  affine origins.

Here the affine qualification is harmless also for negative `rho`.  In
additive bit notation, the all-odd-line system is consistent: if `r` is
odd, the all-one array is a solution; if `r` is even, take
`x_(u_1,...,u_d)=sum_k g(u_k)` with `sum_i g(i)=1`.  A zero slice of any
solution is again a solution in one lower dimension.  The homogeneous
restriction `V^{tensor d}->V^{tensor(d-1)}` is onto (evaluation at the zero
coordinate is a nonzero functional on `V`), so compatible affine origins
and uniform projective marginals can be chosen recursively.

Mixing this hard-code law with weight `|rho|` and the iid law with weight
`1-|rho|` gives (3.1) on every line and retains every proper product
marginal.  Thus arbitrarily high commuting sum-grid extendibility, even
with projective consistency, does not kill the pure top defect.

The checker independently builds the line-incidence code for small `(r,d)`,
verifies its rank, minimum dual support, line projections, and the soft
mixture formula.

## 4. Formal repeated-shape symmetric powers do not descend

The mixed-radix construction intentionally removes scalar collisions.  A
stronger one-`Z` identity comes from repeating one shape:

    Y_{i_1,...,i_d}=P(T^{a_{i_1}(m)+...+a_{i_d}(m)}x),            (4.1)

so `Y` is exactly invariant under all permutations of its indices.  Every
axis line still has the actual row law at stage `m`.

In the *formal* symmetric tensor, let `L=z_0+...+z_(r-1)` over `F_2`.
The span of depth-`d` line checks is the degree-`d` part of the principal
ideal `(L)`.  Every nonzero multiple `LH` has at least `r` monomials:
`Newt(LH)=Newt(L)+Newt(H)`, and adding the full `(r-1)`-simplex
`Newt(L)` produces a polytope with at least `r` vertices, each a surviving
monomial.  Equality is attained by a monomial multiple of `L`.  Hence the
formal symmetric line-code dual distance is exactly `r` at every depth.
Multiplication by `L` is injective, so arbitrary line-parity syndromes are
soluble; the negative-parity affine origin causes no exception.  The cheap
formal symmetric-power descent therefore fails at all depths.

## 5. Exact physical cyclic-quotient theorem

The existence of a binomial multiple of every normalized shape polynomial
is the registered R-564 certificate theorem.  The incremental points checked
here are the least-order bounds, the gcd refinement, and its literal
repeated-shape semigroup placement.

Now retain the integer values of one normalized shape

    S={0=a_0<a_1<...<a_(r-1)=D},
    P_S(u)=sum_(a in S) u^a in F_2[u].                           (5.1)

Since `P_S(0)=1`, the residue class of `u` is a unit in the finite ring
`A=F_2[u]/(P_S)`.  It therefore has a finite order `M`, with

    D <= M <= 2^D-1,
    Q_S(u) P_S(u) = 1+u^M                                      (5.2)

for the exact polynomial quotient `Q_S=(1+u^M)/P_S`.  Thus the dual of
the **physical translated-line code**, the ideal `(P_S)`, has Hamming
distance exactly two: it has no monomial (weight-one) word because `P_S`
is nonconstant with constant term one, and (5.2) supplies a binomial.

This relation really occurs in a finite repeated-shape sum grid, not only
in the full translation module.  Let `g=gcd(S)` and let `H` be the numerical
semigroup generated by `S`.  We may choose `M` divisible by `g`, and every
exponent of `Q_S` is a multiple of `g`.  Beyond the conductor, every
nonnegative multiple of `g` lies in `H`; hence some common translate `K`
has `K+supp(Q_S) subset H`.  Express those finitely many roots as sums of
elements of `S` and pad by `a_0=0` to a common depth.  Multiplying precisely
those physical axis-line checks leaves only the two cells `K,K+M`.

The divisibility assertion has no hidden number-theoretic hypothesis, even
for the least order `M`.  Write `g=2^e h` with `h` odd.  Since
`P_S(u)=P_0(u^g)`, every root of `P_S` has multiplicity at least `2^e`.
But if `M=2^v m` with `m` odd, every root of
`1+u^M=(1+u^m)^(2^v)` has multiplicity exactly `2^v`; hence `e<=v`.
For the odd part, take a nonzero root `alpha` of `P_S` and a primitive
`h`th root `zeta`.  Both `alpha` and `zeta alpha` are roots of `P_S`, so
divisibility by `1+u^M` gives `zeta^M=1`, hence `h|M`.  Thus `g|M`.
Writing `v=u^g` and using uniqueness of polynomial division now gives
`Q_S(u)=Q_0(u^g)`.  Equivalently, one may take an order `M_0` modulo
`P_0` and set `M=gM_0`; this still obeys the displayed bound because
`g(2^(D/g)-1)<=2^D-1`.  The standard conductor theorem is applied only
after dividing all generators by their gcd.

For the moving separated shapes in (1.1), `D_m->infinity`, hence every
certificate period `M_m>=D_m` also tends to infinity.  Put

    L_m = |supp Q_m|,
    Y_(m,t)=product_(a in S_m) G o R^{t+a}.

Stationarity gives `E Y_(m,t)=c_m`, and (5.2) gives the pointwise identity

    product_(t in supp Q_m) Y_(m,t)
      = (G o R^0)(G o R^{M_m}).                                 (5.3)

Let `s_m=sign(c_m)`.  The pointwise union bound

    1-product_j y_j <= sum_j(1-y_j),  y_j in {+1,-1},

applied to `s_m Y_(m,t)` yields the fully quantitative necessary condition

    L_m(1-|c_m|)
      >= 1-| E[(G o R^0)(G o R^{M_m})] |.                       (5.4)

Twofold mixing and `M_m->infinity` therefore force

    liminf_m L_m(1-|c_m|) >= 1.                                 (5.5)

In particular, an exact hard constraint, or a near-hard defect with
`L_m(1-|c_m|)->0`, is impossible.  Notice the quantifier: mere convergence
`|c_m|->1` is not enough if the certificate weights grow too fast.

## 6. Literal all-orders-mixing finite-shape stress

The primitive recurrence with iid check innovations is the registered R-144
stress.  It is repeated here only to audit the exact R671 certificate and
both signs of its coefficient.

The soft wall in (5.5) is real.  Fix one `P_S` and `c in (-1,1)`.  There is
a primitive `D`-step binary Markov chain with transition

    Pr(X_(n+D)=x | X_n,...,X_(n+D-1))
      = [1+c x product_(a in S\{D}) X_(n+a)]/2.                 (6.1)

The uniform law on `D` consecutive signs is stationary: summing over the
dropped sign `X_n` cancels the `c` term.  Both next signs have positive
probability and the de Bruijn graph is irreducible with a self-loop, so the
chain is primitive and hence mixing of all orders.  Its innovations

    Z_n=product_(a in S)X_(n+a)

are iid signs of mean `c`.  Consequently

    Law((X_a)_(a in S))=2^{-r}(1+c product_(a in S)x_a),
    E[X_0 X_M]=c^{|supp Q_S|}.                                  (6.2)

Thus every single physical shape, its full translate catalogue, its
binomial collision, both signs of `c`, all proper product marginals, and
even an all-orders-mixing one-`Z` origin are mutually compatible.  Along a
moving family the compiler changes with `S_m`; putting all compilers in a
product leaves only moving coordinate readers.  This pinpoints the needed
persistent datum: one fixed system and one fixed sign across the whole row.

At the hard endpoints `c=+/-1`, (6.1) is a bijection of the `2^D` de
Bruijn states (the dropped sign is recovered using the constant term of
`P_S`).  Uniform measure is then an explicit finite union of periodic
towers carrying the exact affine hard constraint.  This is the literal
tower stress; precisely as (5.3) predicts, it is not mixing.

## 7. Typed adversarial audit

Before homogeneous reduction, the correct cell variables are
`z_(u,i)`, one role coordinate `i` at each grid cell `u`.  An axis-`k`
line has check

    sum_(i<r) e_(u with u_k=i, i),                               (7.1)

not the untyped sum of the cell bits.  The all-negative affine syndrome is
always consistent (set `z_(u,i)=1_[i=0]`).  The checker constructs this
typed incidence matrix.  In every exhaustible case its nonzero dual words
have weight at least `r`; at `(r,d)=(3,4)` a 24-check dependency appears,
showing that formal row independence itself already fails, but it has even
cardinality and does not obstruct the affine syndrome.  No typed
weight-two scalar cancellation was found or is claimed.  The physical
binomial theorem is used only after the independently proved homogeneous
reduction.

## 8. Exact first gap and strength

Inequality (5.5) is the R-584 certificate consequence in the present
moving-row normalization; it is not a new order-descent lemma.  For a fixed soft defect
`0<|rho|<1`, certificate weights may diverge, and neither (5.3) nor mixing
permits replacing the expectation of a product of `L_m` moving checks by
the product of their expectations.  The primitive recurrence (6.1) shows
that such multiplication is not a finite-catalogue identity.  A theorem
forcing bounded/tight certificate weight, or a uniform-integrability or
entropy estimate strong enough to improve (5.4) for one fixed reader,
would give an order descent in cases not already covered, but no such
estimate is proved here.  In unrestricted form that missing assertion is
theorem-strength.  Therefore R671 is a quantified necessary condition and
an exact stress, not a complete proof.

## 9. Comparison with the registered frontiers

The exact provenance ledger is as follows.

* Sections 2--4 are the R-137/R-140 all-depth sum-grid, projective parity
  code, and formal symmetric-distance mechanisms.
* The homogeneous sign input is R-141, independently audited in R-143.
* The binomial divisibility `P|1+u^M` is R-564.
* The union-bound certificate inequality and its bounded-weight
  arithmetic-progression threshold are R-584.
* The primitive recurrence, iid check innovations, and endpoint formula are R-144.

The only incremental R671 content is: choosing the least certificate order
and recording `D<=M<=2^D-1`; the direct proof that `gcd(S)|M` and hence
`Q in F_2[u^g]`; embedding the finite certificate after one conductor
translate into an actual repeated-shape numerical-semigroup grid; and the
type-correct incidence audit plus its reproducible checker.  None of these
incremental facts closes the soft moving-reader gap.

There is no conflict with R-667's Laurent-domain injectivity: `Q_mP_m` is
not zero, so a finite translate family still has a boundary; R671 identifies
that boundary exactly as two scalar endpoints and quantifies the cost of
making it mix away.  For arithmetic-progression shapes the quotient has
bounded weight (for `P=1+u^N+u^{2N}`, `Q=1+u^N` and `M=3N`), recovering the
R-584 bounded soft threshold; R-606 later packages related dilation
catalogues.  For general shapes `L_m` is unbounded, and R-389's zero-entropy
block pressure supplies no uniform comparison at this moving certificate
scale.  Thus this branch audits and refines the naive repeated-collision
route; it does not claim the already registered certificate, threshold, or
recurrence mechanisms as new.
