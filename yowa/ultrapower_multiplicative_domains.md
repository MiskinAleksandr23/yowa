# R-103: operator-algebraic ultrapowers and multiplicative domains

## 1. Scope and quantifiers

This note tests whether the fact that all the moving copies are powers of one
automorphism gives an operator-algebraic rigidity theorem stronger than the
usual pairwise-independent-joining reduction.  The tests include tracial
ultrapowers, conditional expectations, multiplicative domains, matrix
amplifications, crossed-product mixing inclusions, relative commutants, and
central sequences.

Suppose, for contradiction, that `r >= 3` is the least failed order.  After a
common translation of every time and passage to a subsequence, take

```
n_0^(m)=0,
min_{i<j}|n_i^(m)-n_j^(m)| -> infinity,
```

and centered bounded functions `f_i` such that

```
int product_{i=0}^{r-1} alpha^(n_i^(m))(f_i) dmu -> rho != 0.       (1.1)
```

Here `alpha` denotes either Koopman convention for `T`; replacing every
exponent by its negative changes none of the arguments.  Centering is
legitimate: expanding `f_i=tau(f_i)1+f_i^0`, every term on a proper set of
roles tends to zero by minimality of `r`.  Thus the note uses the induction
hypothesis at every order below `r`, not an unjustified implication from
twofold mixing directly to all proper faces.

Fix a free ultrafilter `omega`.  An ordinary bad sequence supplies (1.1) in
every ultrafilter after the displayed subsequence has been chosen.  Conversely,
an ultrapower identity proves ordinary convergence only if it excludes a bad
element for every subsequence and every free ultrafilter.  No Cesaro or
density-one replacement is made below.

## 2. The exact ultrapower object

Put `A=L^infinity(X,mu)`, with trace `tau`, and let `A^omega` be its tracial
von Neumann ultrapower.  Write `D` for the constant copy of `A` in `A^omega`
and `beta=alpha^omega` for the coordinatewise automorphism.  If
`h=[k_m] in *Z`, define the internal power

```
theta_h((a_m)_omega)=(alpha^(k_m)(a_m))_omega.                      (2.1)
```

These are trace-preserving automorphisms and
`theta_h theta_l=theta_(h+l)`.  They commute with `beta`.  Let
`h_i=[n_i^(m)]` and

```
pi_i:D -> A^omega,       pi_i(a)=theta_(h_i)(a).                   (2.2)
```

The complete finite-word provenance ledger is as follows.  The marked
hyperintegers generate an abelian subgroup

```
G=<h_1,...,h_(r-1)> subset *Z,
```

and `h -> theta_h` is an honest action of `G` on the whole ultrapower.  For
every integer vector `c`, all occurrences of the affine combination use the
same automorphism `theta_(sum_i c_i h_i)`; in particular
`theta_(h_i-h_j)pi_j=pi_i`.  Standard integers act on `D` by the original
powers of `alpha`, and every internal power commutes with that standard
action.  These are exact identities, not limiting identities.

Pairwise separation says that `h_i-h_j` and `h_i` are infinite.  It says
nothing about a general affine combination: for example `h_2=2h_1` is
compatible with pairwise separation.  Hence twofold mixing may be applied
to the marked differences, but not silently to every nonzero word in the
abstract free abelian group.  After quotienting by the exact integer
relations among the `h_i`, the finite-word ledger is an abelian group action
together with its named constant subalgebra `D`.  The stretched-axis theorem
in Section 6 realizes the relation-free case, already enough to test any
purported universal promotion from the internal group laws.  For an actual
tuple, every additional affine relation must remain explicitly recorded and
cannot be declared mixing.  Thus a useful extra identity must involve how
`D` is represented by constant sequences, not merely the group law of the
internal powers.

For every proper `I subsetneq {0,...,r-1}`, multiplication gives a normal
trace-preserving embedding

```
Pi_I: bar_tensor_{i in I} A -> A^omega,
Pi_I(tensor_i a_i)=product_i pi_i(a_i).                            (2.3)
```

Indeed the trace identity first holds on bounded elementary tensors by
mixing of order `|I|`, and hence on their finite sums.  Faithfulness of the
product trace makes the resulting `L^2` map injective and it extends normally
to the spatial von Neumann tensor product.  For the full set of roles,
multiplication is still a unital star homomorphism on the algebraic (or
commutative C-star) tensor product, but its trace is the limiting joining,
not necessarily the product trace.  This distinction is the singular
diagonal restriction in operator-algebraic language.

Let `E_D:A^omega -> D` be the trace-preserving conditional expectation.  It
is characterized by

```
tau(b^* E_D((x_m)_omega))=lim_omega tau(b^*x_m),   b in A.         (2.4)
```

On the remote roles `R={1,...,r-1}`, (2.3) is available, and the exact
anchor channel is

```
Q=E_D Pi_R : bar_tensor_{i=1}^{r-1} A -> A.                        (2.5)
```

It has all of the following properties.

**Ultrapower channel lemma.**  The map `Q` is normal, unital, positive,
trace preserving, and therefore completely positive because its domain and
range are commutative.  It intertwines the diagonal actions:

```
Q alpha^(tensor(r-1))=alpha Q.                                    (2.6)
```

For every proper set `J subsetneq R`,

```
Q(a_J)=tau_J(a_J)1,  a_J in bar_tensor_{j in J}A.                  (2.7)
```

Finally, (1.1) says exactly

```
<f_0,Q(f_1 tensor ... tensor f_(r-1))>=rho,                        (2.8)
```

so the restriction of `Q` to the full Hoeffding sector
`L^2_0(A)^(tensor(r-1))` is nonzero.

The proof is just (2.3)--(2.5).  To verify (2.7), pair against an arbitrary
`b in A`; the resulting correlation has the roles `{0} union J`, a proper
subset of all `r` roles.  This also shows that (2.7) is an `A`-valued, not
merely scalar-trace, identity.

At finite stage the formula

```
M_m(tensor_i a_i)=product_{i=1}^{r-1} alpha^(n_i^(m))(a_i)         (2.9)
```

is multiplicative on the algebraic/commutative C-star tensor product.  It is
usually not normal on the spatial von Neumann tensor product: it restricts a
function to a graph, which is singular for product measure.  The map `Q` is
the point-ultraweak limit of (2.9), tested against constant elements of `A`.
Weak limits preserve complete positivity, but do not preserve products.
This is the precise place where an appeal to the multiplicative origin can
silently exchange a weak limit and multiplication.

## 3. What the multiplicative domain actually gives

For a unital CP map `Phi`, its multiplicative domain is

```
MD(Phi)={z: Phi(z^*z)=Phi(z)^*Phi(z),
             Phi(zz^*)=Phi(z)Phi(z)^*}.
```

The following consequence of the proper-face identities is exact.

**Proper-face multiplicative-domain lemma.**  For every proper
`J subsetneq R`,

```
MD(Q) intersect bar_tensor_{j in J} A = C1.                        (3.1)
```

In fact, if `z` belongs to that intersection, (2.7) and the Schwarz equality
give

```
tau_J(|z|^2)=|tau_J(z)|^2,
```

so `z` is constant.  Thus pairwise or proper-face independence does not put
the coordinate algebras in the multiplicative domain.  It excludes them.
A multiplicative-domain proof would have to manufacture a nonconstant
element depending simultaneously on every remote role and then prove that
this element lies in `MD(Q)`.  Such an element is deterministic common data,
which is much stronger than a nonzero coefficient such as (2.8).

There is one useful sufficient criterion, but no implication to it from
ordinary mixing.

**Compact-channel criterion.**  If the centered part

```
Q_0:L^2_0(A)^(tensor(r-1)) -> L^2_0(A)
```

is compact, then `Q_0=0`.

Indeed `Q_0` intertwines `U^(tensor(r-1))` and `U`.  A nonzero compact
intertwiner makes `Q_0^*Q_0` a nonzero compact operator commuting with the
product Koopman representation.  A nonzero eigenspace is finite dimensional
and invariant.  The finite product of a mixing transformation is mixing,
hence has no nonconstant finite-dimensional invariant subspace.  This is a
valid special criterion.  However, a nonzero obstruction automatically
gives a noncompact intertwiner; proving compactness for all channels (2.5)
would already prove the missing order.

## 4. Full-support noisy parity defeats CP and MD amplification

Fix `0<|delta|<1`.  On `{+-1}^r` put

```
lambda_delta(x_0,...,x_(r-1))
 =2^(-r)(1+delta product_i x_i).                                  (4.1)
```

Every proper marginal is uniform product, while
`E product_i x_i=delta`.  Take the independent product of this law over
`t in Z`; the diagonal time shift is a Bernoulli automorphism, and every
coordinate process is the same binary Bernoulli shift.  This is therefore a
mixing, diagonally invariant, proper-face-product self-joining.

Let `Q_delta` be its anchor conditional-expectation channel from the other
`r-1` complete processes to the zeroth process.  For a finite set
`S subset Z`, write `chi_S(x)=product_{t in S}x(t)`.  The Walsh calculation is

```
Q_delta(product_{i=1}^{r-1} chi_(S_i)(x_i))
 = delta^|S| chi_S(x_0),  if S_1=...=S_(r-1)=S,
 = 0,                     otherwise,                              (4.2)
```

apart from the constant case.  Consequently

```
||Q_delta:L^2_0(remote)->L^2_0(anchor)||=|delta|<1.                (4.3)
```

It follows immediately that `MD(Q_delta)=C1`: equality in the CP Schwarz
inequality would preserve the `L^2` norm, while (4.3) strictly contracts
every centered vector.  Nevertheless the one-time full Hoeffding
coefficient is exactly `delta`.

For `delta=1`, the remote parity process is mapped isometrically onto the
anchor process and is in the multiplicative domain.  Thus the MD test
detects a perfect deterministic secret, not a soft top-order dependence.
Nothing in a nonzero correlation forces the full-support channel to become
the deterministic endpoint.

The same example audits the common amplification proposals.

* Every positive map between commutative C-star algebras is completely
  positive, so (4.1) satisfies every matrix-positivity inequality at every
  level.
* On `L^2` matrix amplifications, the centered contraction is
  `Q_delta tensor Id_(HS_k)` and still has norm `|delta|`.
* Independent tensor powers have centered maximal correlation
  `|delta|` (a function may use one copy); on the sector using all `k`
  copies the coefficient is `|delta|^k`.  Neither operation approaches a
  multiplicative-domain isometry.
* A Stinespring dilation of `Q_delta` is simply another presentation of the
  joining (4.1); it does not lower the number of roles.

Thus complete positivity, Choi matrices, direct sums, tensor powers, polar
decomposition of `Q`, and noninteractive repetition cannot by themselves
turn a top Hoeffding coefficient into a forbidden two-point coefficient.
Any successful amplification must use a property not present in this
stationary full-support parity joining.

## 5. Weak limits of graph homomorphisms are still too broad

The phrase "weak limit of star homomorphisms" is not yet the one-generator
power tag.  The following standard partition argument makes the distinction
precise.

**Graph purification lemma.**  Let `(X,mu)` be a standard atomless
probability space and let `lambda` be any `r`-fold self-joining.  There are
measure-preserving automorphisms `S_(i,m)` of `X`, `1<=i<r`, such that

```
(Id,S_(1,m),...,S_(r-1,m))_*mu -> lambda                           (5.1)
```

on every measurable rectangle.

For a proof, choose increasing finite equal-atom partitions generating the
sigma algebra.  Approximate the table of `lambda` on the corresponding
`r`-fold cells by a rational table with the exact one-coordinate marginals.
Split every source atom into pieces with those table masses.  For each role
`i`, split each target atom into pieces with the same masses and map the
source pieces bijectively and measure preservingly onto the target pieces.
This constructs a measure-preserving bijection `S_(i,m)` for every role and
matches the rational cell table.  Diagonalize over the generating
partitions.  Approximation of arbitrary rectangles follows from the uniform
symmetric-difference bound.

It follows that the channel of every joining, including (4.1), is a
point-ultraweak limit of multiplicative graph maps.  The maps in (5.1) need
not commute and need not be powers of one fixed transformation.  Therefore
"graph origin", point-weak multiplicativity, and purification do not prove
the required rigidity.  The missing tag is specifically
`S_(i,m)=T^(n_i^(m))` for one fixed `T`, together with fixed (constant-copy)
input observables.

The elementary one-variable version already shows why multiplicative
domains are not weakly closed.  If `r_m` are weakly null Rademacher
functions, the homomorphisms from `C^2` sending its sign generator to `r_m`
converge point weakly to the trace map.  The sign is in the MD of every
finite map and outside the MD of the limit.

## 6. A stretched-axis tower embedding for one fixed mixing generator

There is a stronger adversarial test: internal powers of one fixed mixing
automorphism can realize parity in its ultrapower once the copy of the
source algebra is allowed to move.  This shows that internal cyclic power
identities, separability, and mixing of the copied system still do not
identify the constant diagonal.

**Stretched-axis embedding lemma.**  Let `T` be any nontrivial aperiodic
probability-preserving automorphism on a standard atomless space, and let
`S_0,...,S_d` be commuting probability-preserving automorphisms of a
standard probability space `(Y,nu)`.  There are integers
`h_(1,m),...,h_(d,m)` satisfying

```
min({|h_(j,m)|}_j union {|h_(i,m)-h_(j,m)|}_{i<j}) -> infinity,    (6.1)
```

and a trace-preserving embedding

```
iota:L^infinity(Y)->L^infinity(X)^omega                           (6.2)
```

such that, with `beta=alpha^omega`,

```
beta iota=iota S_0,
theta_[h_(j,m)] iota=iota S_j,       1<=j<=d.                     (6.3)
```

Here the same symbols `S_j` denote their pullback actions on functions.

Proof.  Choose side lengths `L_(0,m),...,L_(d,m)` all tending to infinity,
put

```
q_(0,m)=1,
q_(j,m)=product_{s<j}L_(s,m),
H_m=product_{s=0}^d L_(s,m),
h_(j,m)=q_(j,m).
```

Then (6.1) holds after making the side lengths increase, since every later
stride dominates every earlier one.  Take a Rokhlin tower of height `H_m`
whose union has measure `1-epsilon_m`, with `epsilon_m->0`.  Its base is
nonatomic.  Choose a measurable map from the normalized base to `Y` with
law `nu`.  Decode a tower level uniquely as

```
ell=sum_{s=0}^d g_s q_(s,m),       0<=g_s<L_(s,m),
```

and on that level define

```
psi_m(T^ell b)=S_0^(g_0)...S_d^(g_d)y_m(b).                        (6.4)
```

Define `psi_m` arbitrarily off the tower.  Every individual level in (6.4)
has pushforward law `nu`, so `(psi_m)_*mu->nu`.  Adding `q_(j,m)` increments
the `j`th digit except on a proportion at most
`1/L_(j,m)+O(epsilon_m)` of points.  The same assertion for `j=0` uses the
ordinary shift by one.  Hence for every bounded `a in L^infinity(Y)`,

```
||alpha^(q_(j,m))(a o psi_m)-(S_j a)o psi_m||_2 -> 0.              (6.5)
```

Now set `iota(a)=(a o psi_m)_omega`.  Multiplication is exact at each stage,
the trace is preserved in the limit, and (6.5) proves (6.3).  Approximation
extends the construction from bounded functions to the whole probability
algebra.  More explicitly, if two bounded representatives agree
`nu`-almost everywhere, their pullbacks agree on every tower level almost
everywhere and can differ only on the `epsilon_m` remainder; their `L^2`
difference therefore vanishes in the ultrapower.  Thus (6.2) is well defined
on measure classes despite the arbitrary definition off the tower.  This
proves the lemma.

The lemma uses no average over the marked rows.  Its errors tend to zero
along the displayed ordinary sequence and all marked gaps satisfy (6.1).
The only moving objects are the representatives `a o psi_m` of the embedded
copy.

## 7. XOR/noisy parity realized by separated powers of a Bernoulli shift

The stretched-axis lemma answers the realizability test more sharply than an
abstract XOR joining does.

Let `d=r-1`.  Over `F_2`, consider the compact subgroup

```
K_d={y in F_2^(Z^d):
     y_g+y_(g+e_1)+...+y_(g+e_d)=0 for every g}.                   (7.1)
```

With Haar measure, the coordinates at
`{0,e_1,...,e_d}` are uniform subject only to their one parity equation.
One way to see surjectivity onto this hyperplane is to regard (7.1) as the
natural extension, in the `e_d` direction, of the surjective linear cellular
map with polynomial `1+u_1+...+u_(d-1)`.  Surjectivity follows dually from
injectivity of multiplication by this nonzero polynomial in the Laurent
polynomial domain.  Thus the first `d` fundamental coordinates are free and
the last is their parity.

Multiply this Haar field by an independent iid sign field whose one-site
mean is `eta`, where `0<eta<1`, and take independent copies of the whole
spatial field at every time `t in Z`.  Write the resulting signs as
`x_(t,g)`.  Spatial translations are `S_1,...,S_d` and the time shift is
`S_0`.  At the fundamental spatial sites,

```
E product_{j=0}^d x_(t,e_j)=eta^r=:delta,
```

where `e_0=0`, while every nonempty proper Fourier coefficient is zero.
Consequently their one-time law is exactly (4.1), and the complete processes
at every proper set of those sites are independent Bernoulli processes.

Apply the stretched-axis lemma with the ambient `T` equal to the binary
Bernoulli shift.  Let

```
B_0=sigma(x_(t,0):t in Z),
B=iota(B_0),
f=iota(x_(0,0)).
```

The standard action `beta` on `B` is the binary Bernoulli shift, so `B` is
abstractly equivariantly isomorphic to the constant diagonal `D` of the
ambient Bernoulli system.  Nevertheless, for separated internal powers
`H_j=[h_(j,m)]`,

```
theta_(H_j)(B)=iota(sigma(x_(t,e_j):t in Z)),
tau(f product_{j=1}^d theta_(H_j)(f))=delta != 0,                  (7.2)
```

and every proper family of these role algebras is product independent.
Thus noisy XOR does arise from separated powers of one fixed mixing
`Z`-automorphism in its ultrapower, on one common separable
`beta`-invariant copy isomorphic to the original system.

This is not a counterexample to multiple mixing.  The element `f` is
represented by a moving sequence `f_m=x_(0,0)o psi_m`; it is not a constant
element of `D`.  For the actual constant diagonal of a Bernoulli shift,
fixed cylinder functions become independent once their shifted coordinate
supports are disjoint, and `L^2` approximation gives all orders.  Hence the
external distinction

```
constant representatives in D   versus   a moving embedded copy B         (7.3)
```

is essential and is not characterized by separability, standard-action
mixing, abstract equivariant isomorphism to `D`, pairwise orthogonality, or
the internal group laws of the hyperpowers.

In particular, the example rules out any proposed theorem which refers only
to the abstract marked structure `(A^omega,beta,B,{theta_(H_j)})` and treats
`B` merely as a separable mixing copy.  A viable ultrapower theorem must use
the named constant diagonal in a way which is not invariant under replacing
it by `B`.

## 8. Crossed products, Popa mixing, and relative commutants

Let `P=A crossed_product_alpha Z`, let `u` implement `alpha`, and let
`C=W^*(u)`.  Twofold mixing of `T` makes `C subset P` a mixing inclusion:
for a weakly null bounded sequence `c_m in C` and fixed
`x,y in P minus C`, the appropriate `C`-valued coefficients tend to zero.
The hyperpower copies satisfy in `P^omega`

```
pi_i(a)=v_i a v_i^*,       v_i=(u^(n_i^(m)))_omega in C^omega.     (8.1)
```

This still does not iterate the mixing-inclusion estimate.  After the first
grouping of a higher word, one of the outer coefficients is a product
depending on the remaining gaps and hence moves with `m`.  Mixing inclusions
control fixed outer coefficients, not the unit ball uniformly.  The failure
of such uniformity is visible even in a Bernoulli crossed product: for a
centered sign unitary `a in A` and `k_m->infinity`, put

```
x_m=a u^(-k_m),       c_m=u^(k_m).
```

Then the moving coefficient cancels the remote unitary and
`x_m c_m a=a^2=1`.  Matrix amplification leaves this quantifier mismatch
unchanged.

Inside the commutative ultrapower, all relative-commutant statements are
vacuous:

```
D' intersect A^omega=A^omega,
B' intersect W^*(B,theta_(H_1)B,...)=W^*(B,theta_(H_1)B,...).
```

In the crossed product, the remote product giving (2.8) need not commute
with `u`; its commutator is the difference between it and its standard
`beta`-translate.  Averaging the standard translates can create an
approximately central sequence, but this is a Cesaro operation.  Pairing
that average with the fixed anchor reduces to a Cesaro average of
`<alpha^(-k)f_0,E_Dx>`, which tends to zero by ergodicity for centered
`f_0`.  Thus centralization discards the ordinary top coefficient.  Moreover
free ergodic `Z`-actions have Rokhlin asymptotically invariant sequences, so
the mere presence of central sequences is not contradictory.

Popa-style asymptotic orthogonality properties, when available for special
masas, concern elements in a specified relative commutant.  The element in
(2.8) is not in that relative commutant, and forcing it there by averaging
loses the coefficient.  No AOP for the present general mixing masa has been
derived from ordinary twofold mixing, and an assertion that directly gives
orthogonality of the unaveraged separated word is the desired multiple
mixing estimate itself.

## 9. Exact equivalence left at the constant diagonal

For separated hyperintegers `H_1,...,H_(r-1)`, define

```
R_H(a_1,...,a_(r-1))
 =E_D(product_{i=1}^{r-1}theta_(H_i)(a_i)).                        (9.1)
```

The following conditional-expectation assertion is exactly, not merely
morally, the order-`r` statement:

```
R_H(a_1,...,a_(r-1))=product_i tau(a_i)1
for every separated H and every a_i in the constant D.            (9.2)
```

Indeed pairing (9.2) with an arbitrary `a_0 in D` gives the required
`r`-fold correlation limit.  Conversely, order-`r` mixing gives (9.2) by
testing against every `a_0`.  Failure of ordinary convergence yields a
subsequence and an ultrafilter violating (9.2).  This equivalence handles
negative times and arbitrary pairwise-separated tuples after the harmless
common normalization.

The operator-algebraic route has therefore produced genuine structural
facts -- (2.7), the proper-face MD exclusion (3.1), the compact-channel
criterion, graph purification, and the stretched-axis internal-power
adversary -- but no noncircular promotion to (9.2).  Specifically:

* complete positivity allows the full-support channel (4.1);
* a point-weak limit of homomorphisms allows every joining by Section 5;
* internal powers of one fixed mixing generator allow (7.2) on a moving
  mixing copy;
* mixing inclusions are nonuniform in the moving outer coefficients;
* relative commutants and centralization either are vacuous or require an
  averaging that erases the witness;
* a nontrivial multiplicative domain would be a deterministic-secret
  conclusion not implied by a soft defect.

The exact unresolved assertion is a **constant-diagonal rigidity theorem**:
derive from the fact that all inputs in (9.1) have constant representatives,
plus the internal cyclic origin of the `theta_(H_i)`, either compactness of
`Q_0`, a nonconstant lower-face MD element, or directly (9.2).  Directly
asserting (9.2) is equivalent to mixing of order `r`; compactness or MD
creation would imply it and is false after replacing `D` by the moving copy
`B`.  No standard ultrapower, CP, Popa-mixing, AOP, or matrix-amplification
theorem supplies this constant-representative rigidity under the stated
hypotheses.

## 10. Adversarial audit ledger

1. **Arbitrary separated tuples.**  Sections 1--3 use only pairwise escape,
   and (9.2) quantifies over every such hyperinteger tuple.  No arithmetic
   progression is inserted.  The tower adversary uses a particular
   separated tuple only to falsify universal operator lemmas, not to replace
   the target quantifier.
2. **Negative times.**  Internal powers are defined for all `*Z`; common
   normalization and sign reversal are legitimate for an invertible map.
3. **Ordinary versus Cesaro.**  The reductions use subsequences only in the
   standard contradiction criterion.  The tower errors tend to zero along
   the full constructed sequence.  Cesaro averaging appears only in Section
   8 as a diagnosed loss of the witness.
4. **Fixed versus moving observables.**  The original reduction always uses
   `a_i in D`.  The internal XOR construction is explicitly marked as using
   `f_m`; it is not advertised as a counterexample to the conjecture.
5. **Pairwise versus joint independence.**  Proper-face independence is
   retained in (2.3) and in the parity examples; it is never promoted to
   product without proof.
6. **Matrix positivity.**  The noisy parity density is positive for
   `|delta|<=1`, so all CP matrix tests really are satisfied.
7. **Induction.**  The top-only channel uses a least failed order and hence
   all lower orders.  Nothing proves order four from order three alone.
8. **Strength of the gap.**  Constant-diagonal vanishing (9.2) is equivalent
   to the fixed order under audit.  The moving-copy adversary shows why the
   superficially stronger-looking abstract ultrapower formulations are
   actually too weak.
