# R-813: the product-stable finite-color ergodicity gate is exactly weak mixing of literal clusters

## 0. Verdict

**STRUCTURAL REDUCTION / OPEN.**  The fixed-color off-diagonal cluster
ergodicity gate is not proved.  Exact graph origin, finite palettes,
ergodic decomposition, independent replicas, synchronized relative
replicas, finite cycles, self-convolution, and Blum--Hanson averaging do not
give a contradiction from the frozen hypotheses.

There is one genuinely stronger exact conclusion beyond the one-cluster
criterion of R-461/R-808.

Let `C_r^pf(T)` be the class of ordinary cofinal pairwise-separated
`r`-role graph clusters of a mixing `T` whose every strict role face is
product.  Consider the universal assertion

```text
E_r: every lambda in C_r^pf(T), for every mixing T,
     is ergodic under the diagonal action.                    (0.1)
```

Because this class is closed under Cartesian products with the **same graph
times**, (0.1) is equivalent to

```text
WM_r: every lambda in C_r^pf(T), for every mixing T,
      is weakly mixing under the diagonal action.             (0.2)
```

Indeed, after role-by-role regrouping,

```text
lambda tensor lambda in C_r^pf(T times T).                    (0.3)
```

Applying `E_r` to (0.3) says that `lambda tensor lambda` is ergodic, which
is the standard characterization of weak mixing of `lambda`.  The reverse
implication is immediate.  Thus the product-stable form of
`G_finite-color-off-diagonal-cluster-ergodicity` is exactly a universal
**weak-mixing theorem for literal graph clusters**, not merely exclusion of
finite torsion.  R-809 is its scalar point-spectrum shadow.

This does not prove productness.  An ergodic, even Bernoulli, nonproduct
joining can have every strict role face product; iid noisy parity is an
exact example in the ambient joining category.  It is not known to be a
literal off-diagonal cluster of a mixing `Z`-transformation.  Consequently

```text
universal multiple mixing
 -> every qualifying graph cluster is product
 -> WM_r equivalent E_r,                                    (0.4)
```

but no reverse arrow is proved.  The ergodic nonproduct residual remains
outside this gate.

For the fixed-color witness itself there is an exact minimax identity.  If

```text
lambda_j=(Gamma_j)_*mu ->lambda,
h is one fixed bounded finite rectangle,
H_j=(h-lambda_j(h)) o Gamma_j,
beta=||P_inv^lambda(h-lambda(h))||_2^2>0,             (0.5)
```

and `nu` ranges over finitely supported probability weights on `Z`, then

```text
inf_nu lim_j ||nu(U_T)H_j||_2^2=beta,
liminf_j inf_nu ||nu(U_T)H_j||_2^2=0.                (0.6)
```

The first equality is the invariant projection in the cluster; the second
uses ordinary mean ergodicity of each fixed source row.  Therefore every
uniform Blum--Hanson or common-translation exchange which would make the
two sides agree is literally the desired ergodicity gate.  Finite colors
make every fixed `nu` passage legal, but they do not make the infimum
uniform in the moving row.

The R-809 two-copy operation also preserves rather than removes the
obstruction.  If the source spectral measures satisfy

```text
sigma_j ->sigma,                 sigma({1})=beta,              (0.7)
```

then the centered conjugate tensors have spectral measures

```text
tau_j=sigma_j * check(sigma_j) ->sigma * check(sigma),
(sigma*check(sigma))({1})=sum_z sigma({z})^2>=beta^2.          (0.8)
```

Every `sigma_j` and `tau_j` is Rajchman because `T` and `T times T` are
mixing, yet their weak limits acquire the displayed atom.  Self-convolution
does not smooth spectral mass whose scale moves with the row.

The exact remaining input is still

### `G_finite-color-off-diagonal-cluster-ergodicity`

or, universally over finite product sources, the equivalent statement
`WM_r`.  Proving it would eliminate the compact/nonergodic branch used by
R-803/R-808.  It would not by itself settle an ergodic nonproduct cluster,
the physical-diagonal transfer of R-790/R-810/R-812, or the packet
continuation chronology.  No proof of multiple mixing and no graph-origin
counterexample is claimed.

---

## 1. Fixed colors are an exact component-response witness

Write

```text
Gamma_j(x)=(T^(n_(1,j))x,...,T^(n_(r,j))x),
lambda_j=(Gamma_j)_*mu ->lambda,                            (1.1)
```

with all pairwise differences escaping.  Let `W` be the diagonal Koopman
operator on `L2(lambda)` and `I_lambda` its invariant sigma-algebra.  Assume
every strict role marginal of `lambda` is product.

Let

```text
lambda=integral lambda_omega theta(domega)                  (1.2)
```

be the diagonal ergodic decomposition.  R-461 proves that, on one conull
set, every `lambda_omega` has every strict role marginal product.  Hence
the component parameter is independent of every strict role coalition.

For one bounded finite rectangle `h`, put

```text
c_j=lambda_j(h),             c=lambda(h),
f=h-c,
v=P_inv^lambda f.                                           (1.3)
```

Conditional expectation onto the component sigma-algebra gives the exact
formula

```text
v(omega)=lambda_omega(h)-lambda(h),
||v||_2^2=Var_theta(lambda_omega(h)).                         (1.4)
```

Thus a fixed finite color sees the invariant secret exactly when its mean
response varies between ergodic components.  If the invariant algebra is
nontrivial, density of finite rectangles and the strict-face product
property let one choose `h` in the pure full-top finite algebra.  Conversely
such an `h` makes the cluster nonergodic.  This is the R-461/R-123 fixed
rectangle criterion, retained here as a frozen input rather than
rederived as a new theorem.

The pure-top typing is exact.  For a strict face `J`,
`E_lambda(v|J)` is invariant on the product system `(X^J,mu^J)` and is
centered.  That product action is mixing and hence ergodic, so

```text
E_lambda(v|J)=0.                                            (1.5)
```

The invariant factor is therefore common information available only to
the complete coalition; it is not a source eigenfunction or a variable of
one role.

### Lemma 1.1 (finite-weight minimax wall)

Let

```text
H_j=(h-c_j) o Gamma_j.                                      (1.6)
```

For a finitely supported probability `nu` on `Z`, write

```text
A_nu^T=sum_k nu(k)U_T^k,
A_nu^W=sum_k nu(k)W^k.                                     (1.7)
```

Then

```text
lim_j ||A_nu^T H_j||_2^2=||A_nu^W f||_2^2.                  (1.8)
```

**Proof.**  Expand both squared norms.  The right and left sides are the
same finite sum of correlations of the fixed rectangle `h` and its fixed
diagonal translates, integrated under `lambda` and `lambda_j`
respectively.  Graph convergence applies because `nu` is frozen before
`j` moves.  Also `c_j->c`.  `QED`

For any unitary action and vector `a`, the closed convex hull of its orbit
has the invariant projection as its unique least-norm point.  Equivalently,

```text
inf_(nu finite probability)||A_nu a||_2^2=||P_inv a||_2^2.  (1.9)
```

Consecutive Cesaro weights already prove the upper bound; the invariant
component, unchanged by every probability average, proves the lower bound.
Applying (1.9) to (1.8) gives

```text
inf_nu lim_j ||A_nu^T H_j||_2^2=||v||_2^2=beta.              (1.10)
```

For each fixed `j`, `H_j` is centered in the one ergodic mixing source, so
the same formula gives

```text
inf_nu ||A_nu^T H_j||_2^2=0.                                (1.11)
```

Equations (1.10)--(1.11) prove (0.6).  They include the R-461 two-Cesaro
orders and show that arbitrary positive Blum--Hanson weights do not open a
third route.  Any successful uniform estimate must use a new fact about
the whole same-sequence graph catalogue.

---

## 2. Product-stable gate equals weak mixing of every cluster

For a mixing system `T`, let `C_r^pf(T)` contain the limits (1.1) with
product strict faces.  The superscript records a condition on the **limit**;
no lower-order theorem is silently invoked in the definition.

### Proposition 2.1 (literal Cartesian closure)

If `lambda in C_r^pf(T)`, then, after regrouping the two replicas role by
role,

```text
Lambda=R_*(lambda tensor lambda) in C_r^pf(S),
S=T times T.                                                (2.1)
```

The realizing graph maps are

```text
widetilde Gamma_j(x,y)
 =(S^(n_(1,j))(x,y),...,S^(n_(r,j))(x,y))
 =R(Gamma_j(x),Gamma_j(y)).                                 (2.2)
```

Thus

```text
(widetilde Gamma_j)_*(mu tensor mu)
 =R_*(lambda_j tensor lambda_j)->Lambda.                    (2.3)
```

The same integer row is used in both copies.  If `J` is a strict role
face, then

```text
Lambda_J=R_*((lambda_J) tensor (lambda_J))
          =(mu tensor mu)^(tensor |J|).                      (2.4)
```

Finite products of mixing transformations are mixing, so every tag in the
definition is retained.

### Theorem 2.2 (universal ergodicity/weak-mixing equivalence)

The following assertions are equivalent.

1. For every mixing `T`, every member of `C_r^pf(T)` is diagonally
   ergodic.
2. For every mixing `T`, every member of `C_r^pf(T)` is diagonally weakly
   mixing.

**Proof.**  Assertion 2 implies assertion 1.  Conversely take
`lambda in C_r^pf(T)`.  Proposition 2.1 puts its Cartesian square in
`C_r^pf(T times T)`.  Assertion 1 makes that square ergodic.  A probability
`Z`-system is weakly mixing exactly when its Cartesian square is ergodic.
Therefore `lambda` is weakly mixing.  `QED`

This quantifier over all mixing systems, or at least closure of the claimed
gate under `T -> T times T`, is essential.  A statement proved for one
isolated source cannot apply itself to a different product source.

The fixed-color obstruction is preserved explicitly.  With `h,v,beta` as
in (1.3), define on the regrouped product cluster

```text
widetilde h((x_1,y_1),...,(x_r,y_r))=h(x_1,...,x_r).         (2.5)
```

It is one fixed rectangle catalogue and

```text
P_inv^Lambda(widetilde h-c)=v tensor 1,
||P_inv^Lambda(widetilde h-c)||_2^2=beta.                    (2.6)
```

Thus independent replicas do not dilute an existing invariant secret.  If
`lambda` is ergodic but has a scalar eigenfunction `F` with eigenvalue
`zeta`, R-809 instead uses

```text
F tensor conjugate(F),                                      (2.7)
```

which is a nonconstant invariant pure full top of `Lambda`.  Finite
rectangle approximation supplies a fixed-color witness.  Formula (2.7)
is precisely the point-spectrum part of Theorem 2.2; the theorem also
explains why removing all finite roots alone is insufficient.

---

## 3. Conjugate self-convolution retains the escaping atom

Let `sigma_j` be the source spectral measure of `H_j` and `sigma` the
`W`-spectral measure of `f=h-c`.  For every fixed Fourier index, graph
convergence gives

```text
sigma_j ->sigma weakly,
sigma({1})=||P_inv^lambda f||_2^2=beta.                      (3.1)
```

Every `sigma_j` is Rajchman: `H_j` is one fixed centered vector once `j`
is frozen, and the source is mixing.  The atom in (3.1) is created only by
the moving-row weak limit.

On the product source put

```text
K_j=H_j tensor conjugate(H_j).                              (3.2)
```

This is the pullback along (2.2) of one finite tensor catalogue, with the
harmless scalar centering coefficients `c_j->c`.  If
`check(sigma_j)` is the image of `sigma_j` under `z ->conjugate(z)`, then
the spectral measure of `K_j` is

```text
tau_j=sigma_j*check(sigma_j),
hat(tau_j)(k)=|hat(sigma_j)(k)|^2.                           (3.3)
```

Weak convergence of measures is preserved by convolution on the circle,
so

```text
tau_j ->tau=sigma*check(sigma).                              (3.4)
```

For every finite positive measure on the circle,

```text
tau({1})=sum_(z an atom of sigma) sigma({z})^2>=beta^2.      (3.5)
```

Meanwhile (3.3) and the Rajchman property show that every `tau_j` is again
Rajchman and has no atom.  Hence tensoring creates the same continuous-to-
atomic escape one level later.  The elementary analytic model in which
`sigma_j` is normalized Lebesgue measure on an arc shrinking to `1`
already has all these properties.  Self-convolution widens the shrinking
arc by a constant factor; it cannot provide a row-uniform gap.

Repeated finite tensor powers only replace `beta` by a positive finite
power.  Infinite tensor or replica tails change the target arity and
decoder, as audited in R-111/R-323; they do not supply a finite unweighted
row descent.

---

## 4. Independent replicas are licensed; synchronized components are not

The ergodic decomposition (1.2) has two different replica operations.

The independent product

```text
lambda tensor lambda
 =integral lambda_omega tensor lambda_(omega')
       theta(domega)theta(domega')                              (4.1)
```

is licensed by Proposition 2.1.  Its component labels are iid.  It retains
the invariant variables of each copy but does not select or synchronize a
particular component.

The synchronized relative product

```text
eta=integral lambda_omega tensor lambda_omega theta(domega)   (4.2)
```

has a stronger common label.  After role regrouping, every strict face of
`eta` is still product because every component face is the same `mu^J`:

```text
eta_J=integral mu^J tensor mu^J dtheta
     =(mu tensor mu)^(tensor |J|).                            (4.3)
```

It also retains the component variance in (1.4).  But (4.2) is a relative
square over the limiting invariant algebra, and no literal graph-cluster
closure theorem produces it.

The double-limit ledger makes the loss exact.  Define the paired complete
row law

```text
rho_(j,d)=(Gamma_j,Gamma_j o T^d)_*mu.                       (4.4)
```

For fixed `d`, graph convergence gives, with `T^[r]` denoting the diagonal
map on `X^r`,

```text
rho_(j,d)->(Id,(T^[r])^d)_*lambda.                           (4.5)
```

Cesaro averaging (4.5) in `d` converges to (4.2).  In the opposite order,
for fixed `j`, the graph system `lambda_j` is isomorphic to the mixing
source, so

```text
rho_(j,d)->lambda_j tensor lambda_j       as d->infinity,    (4.6)
```

and then `j->infinity` gives (4.1).  Thus

```text
Cesaro_d [lim_j rho_(j,d)]=eta,
lim_j [lim_d rho_(j,d)]=lambda tensor lambda.                 (4.7)
```

R-461 Proposition 6.1 legitimately chooses slow `d_j` and obtains an
ordinary unweighted `2r`-time covariance from the first order.  Treated as
`2r` separate roles, either complete `r`-row is already a nonproduct proper
face.  Treated as `r` paired roles, declaring (4.4) to be a graph row of
`T times T` would require replacing the moving base law
`(Id,T^(d_j))_*mu` by `mu tensor mu` against the whole moving row.  That is
exactly the forbidden exchange (4.7).

Conditional expectation onto the invariant algebra generates (4.2).
Analogous Markov relative squares `Q^*Q`, `QQ^*`, and conditional replica
cycles synchronize a limiting middle variable instead of taking the
independent product (4.1); they need not equal (4.2), but they have the same
typing obstruction.  Their fixed middle law exists only after the graph
limit; at finite rows the middle law is a moving singular graph measure.
This is the R-111 varying-domain boundary, and finite colors do not make
disintegration continuous.

---

## 5. Reroots, finite cycles, and the directional square

Fixed role permutations, fixed rolewise translations, and reroots preserve
literal origin.  They transport `lambda` to another member of the same
cluster class and transport an invariant pure top `v` to an invariant pure
top of the same norm.  A common diagonal translation fixes `v` exactly.
No such operation deletes an original role.

Convexly averaging the transported cluster measures can symmetrize a
component label, but convex mixtures are not selected by an ordinary
subsequence of graph rows.  Averaging the functions inside one symmetric
joining can cancel a particular representation type, but the unaveraged
transported witness remains invariant with its original norm.  No frozen
hypothesis forces the invariant algebra into the trivial representation of
the finite permutation group.  A finite cycle therefore changes
representation bookkeeping, not the existence of the invariant algebra.

There is an exact one-generator semigroup operation which deserves a
separate audit.  If `P` is a directional Ellis lift of a least-order bad
row, R-111 proves

```text
P Delta=lambda,
P^2 Delta=mu^r.                                             (5.1)
```

The second value even has an ordinary separated sum-row realization.  It
does not contradict `beta>0`.  By Lemma 1.1,

```text
beta_lambda(h)
 =inf_nu ||A_nu^W(h-lambda(h))||_2^2,                        (5.2)
```

an infimum of fixed finite-catalogue quantities.  Directional composition
uses an ordered outer/inner row limit, whereas (5.2) takes an unbounded
orbit average after the first graph limit.  Joint continuity needed to
exchange those operations is exactly (0.6).  Fixed colors make every
finite term in (5.2) continuous; they do not make the infinite infimum
continuous.  Hence the directional square erases the defect instead of
forcing the first cluster to be ergodic.

---

## 6. Exact firewalls and theorem strength

Three firewalls separate the valid conclusion from a theorem claim.

1. **Weak limits of mixing graph systems need not be ergodic without power
   origin.**  R-121 constructs commuting Bernoulli centralizer graphs, each
   isomorphic to one fixed mixing source, whose limit is a nontrivial
   invariant mixture seen by one fixed binary color.  The maps are not
   powers of the generator.  This rules out generic graph, extremality, and
   finite-alphabet arguments.
2. **Proper faces do not kill a static invariant secret.**  The dynamic
   parity joining has fixed finite colors, every strict process marginal
   product, and a centered invariant pure full top.  It is not a separated
   power-graph cluster.
3. **Ergodicity and weak mixing do not imply productness.**  The stationary
   iid noisy-parity joining is Bernoulli, has every strict role process
   marginal product, and is nonproduct.  It survives ergodic/Choquet
   extremality, tensorization, and every argument using only the ambient
   proper-face joining axioms.  Again it is not claimed to have literal
   power-graph origin.

An actual power-graph realization of firewall 2 would violate `E_r`; an
actual realization of firewall 3 would be an ergodic failure of multiple
mixing not touched by `E_r`.  Constructing either would settle a genuine
part of the Rokhlin problem negatively, so neither is inserted as a
counterexample.

The exact hierarchy is

```text
all separated graph clusters product
 -> all separated graph clusters weakly mixing
 <=> product-stable G_finite-color-off-diagonal-cluster-ergodicity
 -> exclusion of nontrivial scalar finite-root modes.          (6.1)
```

The first reverse implication is false in the ambient invariant joining
category and open under literal power origin.  The last reverse implication
is false even abstractly: excluding only nontrivial torsion does not exclude
a nonergodic invariant algebra already present at eigenvalue `1`, while
R-809 shows how scalar eigenmodes feed that algebra after a product lift.

For the specific R-803 route, proving the middle gate would remove the
fixed-color compact branch.  R-799/R-801 would then address the crossed
residual already assigned to them, and packet/current chronology would
still require its own release.  It is therefore a real missing lemma, but
not a disguised completed proof of the whole theorem.

---

## 7. Final ledger

```text
nonergodic qualifying cluster
 -> fixed finite full-top rectangle with beta>0;              PROVED R-461/R-123

that fixed rectangle
 -> component-response variance beta;                         PROVED

fixed finite probability average nu
 -> legal passage through graph convergence;                  PROVED

infimum over all nu before/after graph limit
 -> beta versus 0 minimax gap;                                PROVED

ordinary qualitative Blum--Hanson / mean ergodicity
 -> interchange of those infimum and graph limits;            FALSE

lambda in C_r^pf(T)
 -> role-regrouped lambda tensor lambda
    in C_r^pf(T times T) with same graph times;                PROVED

universal cluster ergodicity over product-closed mixing class
 <-> universal weak mixing of every qualifying cluster;       PROVED

conjugate self-convolution of the moving source spectra
 -> disappearance of the limiting atom;                       FALSE
                                      atom at 1 at least beta^2

independent replicas
 -> selection of one ergodic component;                        FALSE

synchronized relative replicas / Q^*Q
 -> literal unweighted product-source graph cluster;           NOT LICENSED

slow paired complete rows
 -> unweighted 2r-time covariance;                             PROVED R-461
 -> deleted role or lower failed order;                        FALSE

fixed reroots, cycles, permutations
 -> transport of invariant full top;                           PROVED
 -> deletion of the invariant algebra;                         FALSE

directional Ellis square
 -> product on an ordered sum row;                             PROVED R-111
 -> beta(lambda)=0 by continuity;                              FALSE

G_finite-color-off-diagonal-cluster-ergodicity;                OPEN

same gate universally over finite product sources
 -> WM_r, all qualifying clusters weakly mixing;               EQUIVALENT

WM_r
 -> every qualifying cluster product / multiple mixing;       NOT PROVED

graph-origin counterexample;                                   NONE CLAIMED.
```

## Frozen inputs

```text
ergodic_component_origin_r461.md
ergodic_component_recovery.md
slow_selector_spectrum.md
extremal_cluster_semigroup.md
graph_cluster_choquet_extremal_r323.md
r808_finite_color_entropy_spraying_attack.md
r809_finite_root_graph_origin_spectral_attack.md
```
