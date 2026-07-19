# R-502: a trace-norm loss for one fully transverse `HA` layer, equality-partition stabilization, and the rematching boundary

## 0. Scope and conclusions

Fix

```text
r>=5,                    s=r-1,
O=[r] times {0,1}.
```

This note studies the positive-density exceptional sector left by R-499.
R-494 proves that, after an inner all-fiber-two letter has paired the
occurrences by a perfect matching `P` of `O`, a nonconstant outer letter can
survive only if it separates the endpoints of every edge of `P`.  There are
three exact conclusions.

1. For one fixed matching `P`, one fixed injective tail assignment, and all
   other chronological data frozen, the normalized sum over all outer
   letters which are fully transverse to `P` but are not all-fiber-two has a
   uniform strict trace-norm loss.  More precisely,

   ```text
   |r^(-r) sum_(theta in H_P) c(theta)|
      <=nu_r<37/40,                                  (0.1)
   ```

   for every coefficient field `c(theta)` obtained as entries of one
   physical pair-cochannel contraction.  The exact constant is given in
   (2.12).  In particular,

   ```text
   nu_5=0.7939226029... .                            (0.2)
   ```

   No positivity beyond contractivity is used, and no two ordered row limits
   are exchanged.

2. If one is given a **common matricization** by the same occurrence
   matching `P` on a prescribed set `S` of address axes, the unrestricted
   ordered-pair mask tensorizes and its normalized trace norm is
   `nu_r^|S|`.  This is an exact conditional iteration theorem.  The
   physical hierarchy licenses this matricization for one exposed `HA`
   layer, but not simultaneously across arbitrary separated layers whose
   intervening letters rematch the roles.  Nor does the tensorized mask by
   itself bound the globally injective physical submask: Schur restriction
   to pairwise-disjoint complete addresses need not decrease trace norm.

3. The tail equality partition can strictly refine at most `2r-1` times,
   but this finite-state fact gives no asymptotic contraction.  Once the
   partition is discrete, every new letter preserves it.  Moreover a
   positive, proper-product Markov graph channel with mixing marginal system
   can have a fully transverse proper-image coefficient exactly equal to
   one while the equality partition is discrete.  The example is not an
   off-diagonal power limit of its marginal shift.  It proves that equality
   stabilization, positivity, Markovity, mixing equivariance, and the hard
   equality case do not replace the genuine one-`T` origin condition.

The remaining obstruction is exact.  Consecutive all-two letters rematch
the `2r` occurrences.  The trace norm in (0.1) is taken after grouping the
occurrences into the edges of the current matching.  A later matching can
cross the target/remote cut and acts by tensor realignment, under which
trace norm can increase by the Hilbert-space dimension.  The finite
same-source identity for powers of one transformation holds before taking
limits, but using it to keep a common matricization after the limits is the
R-495 filtered axis-interchange problem.  Thus (0.1) is a new strict local
loss, not yet an iteration through arbitrary positive-density `HA`
histories.

---

## 1. The coefficient matrix for a fixed matching

Let `P` be a perfect matching of `O`; enumerate its edges as

```text
P={e_0,...,e_(r-1)},       e_j={x_(j,0),x_(j,1)}.   (1.1)
```

Choose one edge as target, say `e_0`.  Fix all older and newer address
digits except the single outer digit under consideration.  Also fix a tail
assignment

```text
psi:O->[r]^(d-1)                                   (1.2)
```

which is injective on `O`.  This is the disjoint tail sector left after the
R-478 collision reduction.  Normalize the scalar pair payloads to have norm
one.

Put

```text
D={(a,b) in [r]^2:a!=b}.                            (1.3)
```

For `(a,b) in D`, the target vector obtained by putting outer labels `a,b`
on the two fixed suffix cells of `e_0` is a unit vector in a quadratic
two-cell Hoeffding block.  Distinct ordered pairs give distinct complete
unordered edges, because the two suffix addresses are distinct.  Therefore
these vectors are orthonormal.  The same statement holds in each remote
role; after taking the exterior tensor product over the remote roles, the
vectors indexed by `D^s` are orthonormal.

Compress the physical cochannel to these two orthonormal families.  The
result is one matrix

```text
K:ell2(D)->ell2(D^s),              ||K||<=1.         (1.4)
```

If `theta:O->[r]` is transverse to `P`, write

```text
theta_j=(theta(x_(j,0)),theta(x_(j,1))) in D.       (1.5)
```

Then its scalar chronological coefficient is exactly the matrix entry

```text
c(theta)=<K delta_(theta_0),
                   delta_(theta_1,...,theta_(r-1))>. (1.6)
```

All ordered limits are already part of the physical cochannel in (1.4).
Equation (1.6) merely selects a finite submatrix at the fixed depth.  It
does not move the tested axis or replace a synchronized graph coupling by a
relative product.

Define

```text
H_P={theta: theta separates every P-edge and
                 (|theta^(-1){a}|)_(a<r)!=(2,...,2)}. (1.7)
```

Constants are automatically absent from `H_P`.  Thus `H_P` is precisely
the fully transverse exceptional alphabet in the R-494 `HA` corner.

Let `M_H` be the `D by D^s` zero-one matrix of (1.7).  Hilbert-space trace
duality gives the exact reduction

```text
|sum_(theta in H_P)c(theta)|
 =|Tr(K^*M_H)|
 <=||K|| ||M_H||_1
 <=||M_H||_1.                                      (1.8)
```

Here `||.||_1` is the nuclear norm.  It remains to diagonalize the small
row Gram matrix `M_HM_H^*`.

---

## 2. Exact singular values of the transverse exceptional mask

Write

```text
m=binom(r,2),
V=[r(r-1)]^(r-1).                                  (2.1)
```

Thus `V` is the number of arbitrary transverse assignments on the `s`
remote `P`-edges.

Fix a target ordered pair `(a,b) in D`.  Let `A_r` be the number of remote
transverse assignments for which every label in `[r]` occurs exactly twice
after `(a,b)` is included.  The labels `a,b` must each occur once more and
the other `r-2` labels must each occur twice.  Inclusion--exclusion over a
remote edge whose two labels agree gives

```text
A_r=sum_(j=0)^(r-2)(-1)^j binom(r-2,j)(r-1)_j
          (2r-2-2j)!/2^(r-2-j),                    (2.2)

(r-1)_j=(r-1)!/(r-1-j)!.
```

This formula counts labeled, ordered remote edges.  The two labels of
target multiplicity one cannot create a forbidden equal-label edge, so
only the `r-2` double labels enter the inclusion--exclusion.

For `x,y in D`, the balanced completion sets for `x` and `y` coincide if
`x,y` have the same underlying unordered pair, and are disjoint otherwise.
Consequently

```text
<row_x(M_H),row_y(M_H)>
 =V-A_r       if {x_0,x_1}={y_0,y_1},
 =V-2A_r      otherwise.                            (2.3)
```

Index the `2m` ordered pairs by the `m` unordered pairs, with two
orientations in every block.  If `J_(2m)` is the all-one matrix and `B` is
the block diagonal matrix with `m` copies of `J_2`, then

```text
M_HM_H^*=(V-2A_r)J_(2m)+A_r B.                      (2.4)
```

The three invariant subspaces are the global constants, the block-constant
vectors whose total sum is zero, and the antisymmetric vector inside every
two-orientation block.  The eigenvalues are therefore

```text
lambda_0=2mV-(4m-2)A_r,               multiplicity 1,
lambda_1=2A_r,                         multiplicity m-1,
lambda_2=0,                            multiplicity m.            (2.5)
```

It follows that

```text
||M_H||_1=sqrt(2mV-(4m-2)A_r)+(m-1)sqrt(2A_r),       (2.6)

nu_r=||M_H||_1/r^r.                                 (2.7)
```

Combining (1.8) and (2.7) proves the first inequality in (0.1).

### Proposition 2.1 (uniform numerical gap)

For every `r>=5`,

```text
nu_r<37/40.                                         (2.8)
```

#### Proof

Dropping the remote transversality restriction in the balanced-completion
count gives

```text
A_r<=U_r=(2r-2)!/2^(r-2).                           (2.9)
```

Equations (2.6)--(2.9) imply

```text
nu_r
 <=[(r(r-1))^(r/2)]/r^r
   +(m-1)sqrt(2U_r)/r^r
 =((r-1)/r)^(r/2)+c_r,                              (2.10)

c_r^2={(r-2)^2(r+1)^2(2r-2)!}/{2^(r-1)r^(2r)}.     (2.11)
```

The first term in (2.10) is below `exp(-1/2)<5/8`.  For the second term,

```text
c_(r+1)^2/c_r^2
 ={r(2r-1)}/{(r+1)^2}
   [r/(r+1)]^(2r)
   [{(r-1)(r+2)}/{(r-2)(r+1)}]^2.                  (2.12)
```

For `r>=5`, the first factor is below `2`, the last factor is at most
`(14/9)^2`, and the middle factor is below `exp(-5/3)`.  Moreover

```text
exp(5/3)>1+5/3+(5/3)^2/2+(5/3)^3/6+(5/3)^4/24
        =10009/1944>392/81.                         (2.13)
```

Thus the ratio in (2.12) is strictly below one.  Direct substitution at
`r=5` gives

```text
c_5^2=816480/9765625<9/100.                         (2.14)
```

Hence `c_r<3/10` for every `r>=5`.  Equations (2.10), (2.13), and (2.14)
give

```text
nu_r<5/8+3/10=37/40.                                (2.15)
```

Finally, substituting `r=5`, `m=10`, `V=160000`, and `A_5=3264` into
(2.6)--(2.7) gives (0.2).  QED.

The bound `37/40` is intentionally rational and nonoptimal.  The exact
constant (2.7) is the useful object.

---

## 3. Conditional tensorization when one occurrence matching is fixed

The local mask has an exact multi-axis norm identity if all selected axes
are represented in one common target/remote matricization.  Fix one
matching `P` and a set of axes `S subset [d]`.  On every axis in `S` use
the local mask `M_H`; on every other axis use the unrestricted all-one
matrix

```text
J:ell2([r]^2)->ell2([r]^(2s)).                      (3.1)
```

After grouping the `2r` occurrence words by the same edges of `P`, the
full ordered-word mask is the Kronecker product

```text
M_(d,S,P)=tensor_(a=1)^d M_a,
M_a=M_H if a in S,       M_a=J otherwise.           (3.2)
```

Since

```text
||J||_1=r^r,
||M_H||_1=r^r nu_r,                                  (3.3)
```

nuclear norm multiplicativity gives

```text
r^(-rd)||M_(d,S,P)||_1=nu_r^|S|.                    (3.4)
```

If, in addition, all these axes are entries of one contractive coefficient
matrix in that same grouping, then passing temporarily from unordered pair
blocks to ordered endpoints costs at most `sqrt(2)` in each role.  The
resulting ordered coefficient matrix has norm at most `2^(r/2)`, and (3.4)
gives the conditional bound

```text
|D~_(d,S,P)|<=2^(r/2)nu_r^|S|.                      (3.5)
```

The constant does not depend on `d` or `S`.

Two qualifications are essential.

First, even under its common-matricization hypothesis, (3.5) is an
unrestricted ordered-pair coefficient-array statement:
diagonal pairs are assigned coefficient zero.  The physical endpoint of
R-478 is further Schur-filtered by global injectivity of all `2r` complete
addresses.  That filter couples the target row and remote column indices.
Nuclear norm is not monotone under an arbitrary zero-one Schur filter, so
(3.5) cannot simply be restricted to the injective mask.  R-478 controls
the unfiltered collision ledger at one licensed transfer; no estimate
uniform over a positive-density family of such filters is inserted here.

Second, the actual chronological hierarchy does not automatically provide
the common matrix assumed above.  An exposed inner all-two letter regroups
the occurrence factors into its own matching before the outer `H` row is
taken.  If the inner matchings vary with the address axis, formula (3.2)
does not describe entries of one already certified physical cochannel.
This is not cosmetic: tensor realignment is not trace-norm contractive.

### Lemma 3.1 (dimension loss under realignment)

Let `H=C^n`, let

```text
Omega=n^(-1/2)sum_(i=1)^n e_i tensor e_i,
R=|Omega><Omega|.                                   (3.6)
```

As an operator on `H tensor H`, `R` has nuclear norm one.  Regroup its four
indices by sending the two row indices to the input and the two column
indices to the output.  The realigned matrix is `n^(-1)I_(n^2)` and has
nuclear norm `n`.  Conversely the inverse realignment decreases the norm by
the same factor.

#### Proof

The first assertion follows because `R` is a rank-one orthogonal
projection.  Its coefficients are

```text
R_(i,j;k,l)=n^(-1)1_(i=j)1_(k=l).                   (3.7)
```

Under the stated regrouping, the nonzero coefficients form the diagonal of
an `n^2 by n^2` matrix, every diagonal entry being `1/n`.  Its `n^2`
singular values are all `1/n`, so their sum is `n`.  QED.

A perfect matching of occurrence factors which crosses the current
target/remote cut performs exactly this kind of regrouping, embedded in the
`2r`-factor tensor.  Therefore multiplying the constants in (0.1) through
successive changing matchings would require an additional physical identity,
not a generic property of trace norm.

---

## 4. The finite equality-partition route

Let `psi:O->[r]^k` be the already processed suffix address and put

```text
Pi=ker psi.                                         (4.1)
```

After adjoining a new address digit `theta:O->[r]`, the new equality
partition is

```text
Pi'=Pi meet ker theta.                              (4.2)
```

Thus `Pi'` refines `Pi`.  Every strict refinement increases the number of
blocks, so along any history there are at most `2r-1` strict refinements.
This is the complete finite leakage ledger.

If `Pi'=Pi`, then `theta` is constant on every block of `Pi`.  This can be
a useful restriction while `Pi` has nonsingleton blocks.  At the R-478
endpoint, however,

```text
Pi=0_O                                               (4.3)
```

is the discrete partition.  Then (4.2) equals (4.3) for **every** `theta`.
The disjoint state is absorbing, just as R-485's matching-intersection
matrix records.  Consequently positive density of partition-preserving
letters gives no positive density of a restricted label alphabet.

The next proposition shows that Markov positivity does not repair this
loss at the coefficientwise level.

### Proposition 4.1 (a positive Markov transverse norm-one state)

For every `r>=3`, there is a finite compact probability group `X`, a
proper-product `r`-fold graph joining `lambda` of copies of `X`, a perfect
matching `P` of `O`, an inner all-two letter `alpha`, and a fully transverse
proper-image outer letter `theta` such that:

```text
the complete two-digit occurrence addresses are all distinct,
Pi is discrete,
|c(theta,alpha)|=1.                                 (4.4)
```

The cochannel is positive, unital, multiplicative, and isometric on the
displayed pair character.

#### Proof

Let

```text
V=[r] times {0,1},          X=F_2^V                 (4.5)
```

with Haar probability.  Put

```text
e_j={(j,0),(j,1)},             0<=j<r.              (4.6)
```

For every remote role `1<=j<r`, choose a permutation `pi_j` of `V` with
`pi_j(e_0)=e_j`.  Let `Y_1,...,Y_(r-1)` be iid Haar on `X` and define

```text
Y_0(v)=sum_(j=1)^(r-1) Y_j(pi_j v)       in F_2.    (4.7)
```

The law `lambda` of `(Y_0,...,Y_(r-1))` has product Haar law on every
proper role family.  This is immediate if the target is omitted.  If a
remote role `j` is omitted, equation (4.7), with the other roles fixed, is
a bijective affine map from `Y_j` to `Y_0`; hence the retained roles are
again independent Haar.  Marginalization gives the assertion for every
smaller role family.

For `A subset V`, write

```text
chi_A(y)=(-1)^(sum_(v in A)y(v)).                    (4.8)
```

The target cochannel of the graph joining satisfies

```text
C chi_A=tensor_(j=1)^(r-1) chi_(pi_j A).            (4.9)
```

In particular,

```text
C chi_(e_0)=tensor_(j=1)^(r-1)chi_(e_j).            (4.10)
```

Every `chi_(e_j)` is the product of two centered one-cell characters at
distinct cells and is a unit quadratic pair vector.  Therefore the matrix
coefficient in (4.10) is one.

Now let `P` pair the two occurrences in every role.  Give its `j`-th edge
inner label `j`; this is an all-fiber-two letter `alpha`.  Give the first
endpoint of every edge outer label `0` and the second endpoint outer label
`1`.  The resulting `theta` uses only two labels, so it is a proper-image,
non-all-two letter, and it separates every edge of `P`.  The complete
addresses are exactly `(j,0),(j,1)`, up to the order of the two displayed
digits, and are all distinct.  This proves (4.4).  QED.

To add a mixing marginal system, take iid temporal copies `X^Z` and the
Bernoulli shift, and apply (4.7) at every time coordinate.  The graph joining
is invariant and mixing under the diagonal shift and (4.10) remains exact
at time zero.  Nevertheless separated powers of the marginal Bernoulli
shift converge to the product joining, not to this graph joining.  Thus the
example is a positive Markov and mixing-equivariant counterstate, but not a
one-`T` off-diagonal-origin counterexample.

---

## 5. Equality cases and the precise one-`T` boundary

Let `lambda` be any `r`-fold joining with product proper marginals and
orient role zero as target.  For `f in L2_0` put

```text
Cf=E_lambda(f(X_0)|X_1,...,X_(r-1)).                 (5.1)
```

Because every proper role marginal is product, `Cf` is orthogonal to every
remote tensor which omits at least one remote role.  Hence

```text
C:L2_0->L2_0^(tensor(r-1))                           (5.2)
```

is exactly the pure-top cochannel, not merely its projection.

### Lemma 5.1 (Markov equality case)

For a unit vector `f`,

```text
||Cf||_2=1
 iff f(X_0)=Cf(X_1,...,X_(r-1))       lambda-a.s.    (5.3)
```

If `V` is a finite-dimensional target subspace and no nonzero element of
`V` is measurable with respect to the remote roles, then there is a
number `delta(V,lambda)>0` such that

```text
||Cf||_2<=(1-delta(V,lambda))||f||_2,
                                      f in V.        (5.4)
```

#### Proof

Conditional expectation is the orthogonal projection from the common
`L2(lambda)` space onto the remote sigma-field.  Equality of the norm of a
vector and its orthogonal projection holds exactly when the vector already
belongs to the range, proving (5.3).  On the unit sphere of a finite-
dimensional `V`, the continuous function `f |->||Cf||_2` attains its
maximum.  If that maximum were one, (5.3) would produce a forbidden
nonzero remote-measurable element.  Its strict deficit gives (5.4).  QED.

There is no lower bound on `delta(V,lambda)` depending only on `r`; the
graph model in Proposition 4.1 has `delta=0` on its displayed pair line.
For a genuine off-diagonal cluster of powers of one mixing transformation,
an equality in (5.3) is a hard perfect-secret factor of the limiting
joining.  Applying a second copy of the same finite row gives the literal
same-source identity

```text
Gamma_m^(times r)Gamma_l
   =tau Gamma_l^(times r)Gamma_m.                    (5.5)
```

As audited in R-500, passing from (5.5) to an iid interchange law requires
replacing a synchronized boundary coupling by conditionally independent
resampling.  Ordinary weak convergence and Markov positivity do not make
that replacement continuous.  The special pair vectors used here do not
alter that conditional-kernel issue.

At finite row stages, (5.5) does permit literal axis transposition, but the
proper-slab orthogonality used to construct (1.4) is only exact after the
ordered limit.  Moving the trace-norm filter through (5.5) before the limit
therefore creates moving tests; moving it after the limit identifies two
ordered limits.  These are respectively the uniformity and R-495 failures.

---

## 6. Registered status and quantifier audit

The strict statement proved here is exactly (0.1): one exposed adjacent
`HA` layer, one fixed inner matching, one fixed injective tail, arbitrary
legitimate fixed unit payloads and frozen row parameters, and the normalized
sum over **all** fully transverse exceptional outer labels.  It is uniform
in the physical contraction and therefore in the chosen mixing
transformation and selected row subsequence.  Passing this estimate through
an already certified scalar outer limit is harmless; promoting it to a new
coefficient matrix on which another `HA` loss can act is the unproved
iteration.

It is not any of the following stronger assertions:

```text
every individual transverse coefficient has modulus <1;
successive losses multiply when the inner matchings change;
the injective Schur submask has no larger nuclear norm;
positive density of arbitrary exceptional letters gives positive density
  in one prescribed fixed-matching filter;
the equality-case hard factor obeys iid mediality;
finite same-source axis commutativity identifies ordered limit laws.
```

Proposition 4.1 disproves the first assertion under positive Markov and
mixing-equivariant hypotheses without off-diagonal origin.  Lemma 3.1
disproves dimension-free trace-norm stability under the regrouping needed
for the second assertion.  Equation (4.2) shows why finite equality-state
leakage does not imply the fourth assertion once the state is discrete.

The strongest surviving mechanism is therefore:

```text
R-499: o(d) exceptional letters decay;
R-494: a licensed HA survivor is fully transverse;
R-502: for one exposed fixed rematching, the whole transverse H aggregate
       loses the explicit factor nu_r<37/40; a common-matricization
       hypothesis would tensorize this loss;
remaining: control changing rematchings and the global injectivity filter
           using genuine one-T origin, without exchanging filtered limits.
```

All bounds use ordinary finite-dimensional operator inequalities after the
physical ordered limits have been taken.  Negative time parameters and the
normalization of one time to zero never enter this local coefficient audit.
No convergence along a density-one set, subsequence of address axes, or
Cesaro family is substituted for the original correlation limit.
