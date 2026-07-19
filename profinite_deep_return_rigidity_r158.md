# R-158: profinite deep-return rigidity for mixing cocycles

## 0. Main theorem and role in the skew search

Let `B` be a mixing automorphism and let `c` be an arbitrary measurable
`Z^s`-valued cocycle generator.  R-153 showed that persistent
Frobenius-simplex alignment in the R-140 skew forces, along any one
successive gap `d_m`,

```text
liminf_m P(Q_(d_m) in 2^L Z^s)>=rho>0                (0.1)
```

for every fixed `L`, with the same `rho`.

This note proves that (0.1) is already rigid.

### Theorem 0.1 (profinite deep-return rigidity)

Let `(Omega,P,B)` be a standard mixing probability automorphism, let

```text
c:Omega -> Gamma=Z^s
```

be measurable, and let `Q_n` be its bilateral cocycle sums.  Suppose that
there are `d_m->+infinity` and `rho>0` such that (0.1) holds for every
integer `L>=1`.  Then there are a fixed `g in Z^s` and a measurable
`b:Omega->Z^s` such that

```text
c=g+b o B-b.                                          (0.2)
```

No integrability, tightness, independence, Markov, entropy, or rate
hypothesis is used.

Combining Theorem 0.1 with Proposition 4.2 of R-153 closes the entire
correlated-cocycle realization of the R-140 simplex defect.  If `g ne 0`,
a rank-one drift plus a tight endpoint transfer cannot trace a full
`s`-dimensional Frobenius simplex along pairwise-separated times.  If
`g=0`, the original skew is conjugate to `B times Id` on the nontrivial
fiber and is not mixing.

The theorem is a result about the skew-construction family, not yet a
construction of a cocycle or compact factor from an arbitrary bad
off-diagonal joining of the original Rokhlin problem.

---

## 1. The one imported lifting theorem

We use the following theorem with `k=2`.

### Rudolph's isometric lifting theorem

If a finite-measure-preserving transformation `R` is mixing of order `k`
and `R_tilde` is a weakly mixing isometric extension of `R` on a compact
metric homogeneous fiber with its invariant probability measure, then
`R_tilde` is mixing of order `k`.

The exact reference is D. J. Rudolph, *k-fold mixing lifts to weakly mixing
isometric extensions*, Ergodic Theory Dynam. Systems **5** (1985),
445--447, Theorem 1, DOI `10.1017/S0143385700003060`.  Its hypotheses are
an arbitrary finite-measure-preserving `k`-fold mixing base and a weakly
mixing isometric extension.  It does not assume a Bernoulli or K base,
finite entropy, a Lie fiber, or a mixing rate.  A finite cyclic group
extension is an isometric extension covered by the theorem.

If the standard mixing base in Theorem 0.1 has an atom, it is the one-point
system and the conclusion is immediate.  Otherwise it is nonatomic and is
within Rudolph's standard Lebesgue-space formulation.

---

## 2. A pointwise finite-character dichotomy

Let `q>=2`, let `zeta:Omega->mu_q` be a finite-root-valued cocycle
generator, and define the weighted unitary

```text
(V_zeta f)(omega)=zeta(omega)f(B omega).              (2.1)
```

Call `zeta` a quasi-coboundary if there are `lambda in unit circle` and a
measurable unit-modulus `a` such that

```text
zeta=lambda a/(a o B).                                (2.2)
```

### Lemma 2.1 (quasi-coboundary or pointwise mixing)

If `B` is mixing, then exactly one of the following holds:

1. `zeta` is a quasi-coboundary;
2. `V_zeta` is mixing as a unitary operator:

   ```text
   <f,V_zeta^n h> ->0             as |n|->infinity   (2.3)
   ```

   for all `f,h in L^2(Omega)`.

In particular, in the second case,

```text
integral zeta^(n)dP=<1,V_zeta^n1> ->0                (2.4)
```

in the ordinary pointwise sense, not merely in Cesaro mean.

#### Proof

Put

```text
J={j in Z/qZ:zeta^j is a quasi-coboundary}.           (2.5)
```

Products and inverses of equations (2.2) show that `J` is a subgroup.
If `1 in J`, alternative 1 holds.  Assume `1 notin J`.

Let `t` be the least positive representative in `J`, with `t=q` if
`J={0}`.  Since `J` is a subgroup, `t` divides `q`.  If `t<q`, write

```text
zeta^t=lambda a/(a o B).                              (2.6)
```

Raising (2.6) to the power `q/t` shows that `a^(q/t)` is a base
eigenfunction with eigenvalue `lambda^(q/t)`.  Mixing of `B` gives

```text
lambda^(q/t)=1,
a^(q/t)=constant.                                    (2.7)
```

After a scalar normalization, `a` is `mu_(q/t)`-valued.  Choose measurable
`gamma:Omega->mu_q` and `alpha in mu_q` with

```text
gamma^t=a,                 alpha^t=lambda,            (2.8)
```

and put

```text
eta=alpha^(-1) zeta (gamma o B)/gamma.                (2.9)
```

Then `eta^t=1`, so `eta` is `mu_t`-valued, and multiplication by `gamma`
conjugates `V_zeta` to `alpha V_eta`.  Minimality of `t` says that no
nontrivial power `eta^j`, `1<=j<t`, is a quasi-coboundary.  The same
conclusion holds with `eta=zeta` when `t=q`.

Consider the finite cyclic isometric extension

```text
C_eta(omega,z)=(B omega,eta(omega)z),     z in mu_t. (2.10)
```

An eigenfunction decomposes into the finitely many fiber-character
subspaces.  A nonzero component in character `j` is an eigenfunction
exactly when `eta^j` is a quasi-coboundary; the trivial character gives
only base eigenfunctions.  By the preceding paragraph and weak mixing of
the mixing base, `C_eta` is weakly mixing.  Rudolph's theorem makes it
mixing.  Its restriction to the first fiber-character subspace is
`V_eta`, so `V_eta`, and hence `V_zeta`, satisfies (2.3).  QED.

The alternatives are disjoint because (2.2) gives
`V_zeta^n a=lambda^n a`, a nondecaying matrix coefficient.

---

## 3. Deep return forces every dyadic character to be a quasi-coboundary

Embed `Gamma=Z^s` in its pro-2 completion

```text
K=Z_2^s.                                              (3.1)
```

For `L>=1`, put

```text
H_L=Gamma/2^L Gamma,
D_L=dual(H_L),
|D_L|=|H_L|=2^(Ls).                                   (3.2)
```

The groups `D_L` are nested, and

```text
D=union_L D_L=(C_(2^infinity))^s                     (3.3)
```

is the full character group of `K`.

Define

```text
Sigma={chi in D: chi o c is a quasi-coboundary}.      (3.4)
```

### Lemma 3.1

`Sigma` is a subgroup of `D`.

#### Proof

If

```text
chi(c)=lambda a/(a o B),
psi(c)=mu b/(b o B),                                  (3.5)
```

then `(chi psi)(c)=lambda mu ab/(ab o B)`, and inversion treats
`chi^(-1)`.  QED.

### Proposition 3.2 (bounded index at every finite level)

Under (0.1),

```text
[D_L:Sigma intersect D_L] <=1/rho                    (3.6)
```

for every fixed `L`.

#### Proof

Finite Fourier inversion gives

```text
P(Q_(d_m)=0 mod 2^L Gamma)
 =|D_L|^(-1) sum_(chi in D_L)
     integral chi(Q_(d_m))dP.                         (3.7)
```

For `chi notin Sigma`, Lemma 2.1 gives ordinary convergence of its
summand to zero as `d_m->infinity`.  There are only finitely many
characters at the fixed level `L`.  The remaining summands have modulus at
most one, regardless of whether their phases converge.  Hence

```text
limsup_m P(Q_(d_m)=0 mod 2^L Gamma)
 <=|Sigma intersect D_L|/|D_L|.                      (3.8)
```

Combine (3.8) with the common lower bound (0.1).  QED.

### Proposition 3.3 (all dyadic characters are quasi-coboundaries)

```text
Sigma=D.                                              (3.9)
```

#### Proof

The image of `D_L` in `D/Sigma` has cardinality the left side of (3.6).
These images are nested finite subgroups and their sizes are uniformly
bounded by `1/rho`; they therefore stabilize.  Their union is all of
`D/Sigma`, so `D/Sigma` is finite.

The Prüfer group `D=(C_(2^infinity))^s` is divisible, and every quotient of
a divisible abelian group is divisible.  A finite divisible group is
trivial.  Thus `D/Sigma={0}`.  QED.

No diagonal subsequence in `L` occurs here.  For each fixed `L`, the full
sequence `d_m` is used in the finite sum (3.7); the algebraic conclusion
(3.9) is then independent of all time subsequences.

---

## 4. Simultaneous finite-level transfer functions

We record explicitly why characterwise quasi-coboundaries assemble into a
group-valued transfer, with no projective or `H^2` gap.

### Lemma 4.1 (finite simultaneous transfer)

Let `H` be a finite abelian group, let `c_H:Omega->H`, and assume `B` is
mixing.  If `chi o c_H` is a quasi-coboundary for every `chi in dual(H)`,
then there are `g_H in H` and a measurable `Phi_H:Omega->H` such that

```text
c_H=g_H+Phi_H-Phi_H o B.                              (4.1)
```

#### Proof

Choose a decomposition

```text
dual(H)=direct-sum_(i=1)^a <chi_i>,
order(chi_i)=q_i.                                     (4.2)
```

For every generator choose

```text
chi_i(c_H)=lambda_i b_i/(b_i o B),     |b_i|=1.       (4.3)
```

Raising to `q_i` gives

```text
b_i^(q_i) o B=lambda_i^(q_i)b_i^(q_i).               (4.4)
```

The mixing base has no nonconstant eigenfunctions and no nontrivial
eigenvalues.  Therefore

```text
lambda_i^(q_i)=1,
b_i^(q_i)=constant.                                  (4.5)
```

Normalize the scalar of `b_i` so that `b_i^(q_i)=1`.

For almost every `omega`, the assignments

```text
chi_i |-> lambda_i,
chi_i |-> b_i(omega)                                 (4.6)
```

respect exactly the defining orders in (4.2), and hence extend to
characters of `dual(H)`.  By finite Pontryagin duality there are unique
`g_H,Phi_H(omega) in H` satisfying

```text
chi_i(g_H)=lambda_i,
chi_i(Phi_H(omega))=b_i(omega).                       (4.7)
```

The map `Phi_H` is measurable because `H` is finite.  Equations (4.3) for
the generators, hence for every character, are exactly the Fourier form of
(4.1).  Characters separate points of `H`, proving (4.1).  QED.

This generator construction bypasses any choice of a projective family of
the original characterwise transfer functions; there is no hidden
2-cocycle to split.

---

## 5. Compatible inverse-limit transfer

Apply Lemma 4.1 to `c_L=c mod 2^L Gamma`.  Proposition 3.3 gives

```text
c_L=g_L+Phi_L-Phi_L o B,        Phi_L:Omega->H_L.     (5.1)
```

### Lemma 5.1 (compatibility)

The constants and transfers can be chosen so that, for every `L`,

```text
pi_L(g_(L+1))=g_L,
pi_L o Phi_(L+1)=Phi_L,                               (5.2)
```

where `pi_L:H_(L+1)->H_L` is reduction.

#### Proof

Compare (5.1) at level `L` with the projection of an arbitrary equation at
level `L+1`.  Put

```text
Delta=Phi_L-pi_L o Phi_(L+1),
a=g_L-pi_L(g_(L+1)).                                  (5.3)
```

Subtraction gives

```text
a+Delta-Delta o B=0.                                 (5.4)
```

If `a ne 0`, choose a character `theta of H_L` with `theta(a) ne 1`.
Equation (5.4) makes `theta o Delta` a base eigenfunction with nontrivial
eigenvalue, impossible for mixing `B`.  Hence `a=0`.  Then `Delta` is
`B`-invariant and therefore a constant `h_L in H_L`.

After levels through `L` have been fixed, add to `Phi_(L+1)` any constant
lift of `h_L`.  Its coboundary is unchanged and its projection becomes
`Phi_L`.  Induction gives (5.2) simultaneously at every level.  QED.

The compatible coordinates define measurable

```text
Phi:Omega->K=Z_2^s,
g=(g_L)_L in K.                                       (5.5)
```

Since equality in `K` is equality in every finite quotient, (5.1)--(5.2)
give

```text
c=g+Phi-Phi o B                 in K.                 (5.6)
```

Consequently, for every signed integer `n`,

```text
Q_n=ng+Phi-Phi o B^n            in K.                 (5.7)
```

---

## 6. Deep return forces an atom in the transfer law

Let `nu` be the law of `Phi` on `K`, and let `nu_L` be its law on `H_L`.
For fixed `L`, (5.7) gives

```text
P(Q_(d_m)=0 mod 2^L Gamma)
 =P(Phi o B^(d_m)=Phi+d_m g_L).                       (6.1)
```

Because `H_L` is finite and `B` is twofold mixing, uniformly over
`a in H_L`,

```text
P(Phi o B^(d_m)=Phi+a)
 -sum_(x in H_L)nu_L(x)nu_L(x+a) ->0.                (6.2)
```

Indeed (6.2) is a finite sum of ordinary two-set mixing limits, and the
maximum is over a fixed finite group.  Hence (0.1) implies

```text
max_(a in H_L) sum_x nu_L(x)nu_L(x+a)>=rho            (6.3)
```

for every `L`.

Let

```text
eta=check(nu)*nu                                      (6.4)
```

be the difference law of two independent `nu`-variables.  The quantities
in (6.3) are exactly the masses which `eta` assigns to cosets of
`2^L K`.  At every level there is a coset of mass at least `rho`; every
ancestor of such a coset has at least the same mass.  The resulting
finitely branching tree has an infinite nested path.  Its cosets shrink to
one point `a in K`, and continuity from above gives

```text
eta({a})>=rho.                                        (6.5)
```

If `nu` were nonatomic, the difference of two independent `nu`-variables
would have no atom:

```text
eta({a})=integral nu({x+a})dnu(x)=0.                  (6.6)
```

Thus `nu` has an atom.  Fix `x in K` with

```text
p:=P(Phi=x)>0.                                        (6.7)
```

Only twofold mixing of the base was used in this section.

---

## 7. The 2-adic drift and transfer are actually integral

Let

```text
A={omega:Phi(omega)=x}.                               (7.1)
```

Mixing gives

```text
P(A intersect B^(-n)A)->p^2.                         (7.2)
```

For every sufficiently large positive `n`, this intersection therefore
has positive measure.  On it, (5.7) says

```text
Q_n=ng                         in K.                  (7.3)
```

The left side belongs to the embedded lattice `Gamma`.  Hence

```text
ng in Gamma                  for every large n.       (7.4)
```

Taking two consecutive large integers in (7.4) gives

```text
g in Gamma.                                             (7.5)
```

Ergodicity of the mixing base says that

```text
union_(n in Z) B^(-n)A
```

has full measure.  If `B^n omega in A`, equation (5.7) rearranges to

```text
Phi(omega)=x+Q_n(omega)-ng in x+Gamma.                (7.6)
```

Thus

```text
b:=x-Phi                                               (7.7)
```

is a measurable `Gamma`-valued function.  Substituting (7.7) in (5.6)
gives exactly

```text
c=g+b o B-b.                                          (7.8)
```

This proves Theorem 0.1.

---

## 8. Application to the R-140 correlated skew

Assume the skew

```text
A(omega,y)=(B omega,S^(c(omega))y)                   (8.1)
```

through the R-140 soft simplex field is mixing, and suppose a fixed
positive Frobenius-simplex alignment mass survives along pairwise-separated
times.  The base `B` is a factor of `A`, hence is mixing.  Order the time
tuple.  Every successive gap tends to infinity.  Lemma 1.1 and Theorem 3.1
of R-153 show, for any fixed one of those gap indices and the full
resulting sequence, that (0.1) holds with the alignment lower bound.
Theorem 0.1 gives (0.2).

If `g ne 0`, Proposition 4.2 of R-153 makes the simplex-alignment
probability tend to zero, a contradiction.  If `g=0`, the coordinate
change

```text
(omega,y) |-> (omega,S^(-b(omega))y)                 (8.2)
```

conjugates `A` to `B times Id_Y`, contradicting mixing because the R-140
fiber is nontrivial.  Therefore no arbitrary stationary correlated cocycle,
including infinite-memory and non-Markov cocycles, can realize the fixed
R-140 simplex defect inside one mixing `Z`-skew.

---

## 9. Quantifier and circularity audit

1. **One fixed gap sequence.**  After ordering each tuple, pairwise
   separation makes every successive gap diverge.  Choose one fixed gap
   index.  R-153 gives (0.1) for that same sequence and every fixed `L`.
2. **No `L=m` interchange.**  Proposition 3.2 first fixes `L`, uses a
   finite Fourier sum, and only then lets `m` tend to infinity.  The passage
   to all `L` is algebraic through the nested groups `D_L`.
3. **Oscillating quasi-coboundaries.**  Their Fourier coefficients need not
   converge; (3.8) uses only their modulus-one bound.  Every character
   outside `Sigma` converges pointwise to zero by Lemma 2.1 and Rudolph's
   ordinary mixing theorem.
4. **No projective transfer gap.**  At each finite level, transfers are
   rebuilt from a fixed cyclic decomposition of the whole character group.
   Their orders are normalized in (4.5), so they define one actual
   `H_L`-valued map.  Lemma 5.1 then enforces inverse-limit compatibility.
5. **Only twofold mixing imported.**  Rudolph is used with `k=2`; (6.2)
   and (7.2) are two-set mixing.  No higher-order limit of the base is
   assumed.
6. **Ordinary, signed cocycles.**  The rigidity theorem uses positive
   `d_m`; the resulting cohomology identity is bilateral by the cocycle
   law.  The original arbitrary signed time tuple is handled by ordering
   and common translation in R-153.
7. **Scope.**  The proof closes the cocycle realization of the already
   constructed free-abelian simplex field.  It does not assert that an
   arbitrary bad off-diagonal joining of a general mixing transformation
   canonically supplies such a `Z^s`-valued cocycle; that separate factor
   construction remains to be proved before this mechanism can address the
   full conjecture.
