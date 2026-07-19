# R-411: role-local positive deconditioning and the physical-label boundary

## 0. Scope and verdict

R-405 separates the common-word face limit from the independent-word tensor
limit.  This note asks whether positivity can identify them.  There are two
different answers which must not be conflated.

* A convex combination of **role-local** bistochastic channels cannot turn
  the normalized common-label vector into the product-label vector.  At
  depth `d` its matrix coefficient is forced to be

  ```text
  r^(-d(s-1)/2),       s=r-1,                         (0.1)
  ```

  and its distance from the desired product vector is at least one minus
  this number.  Shared classical randomness does not improve the bound.
* Positivity and multiplicativity by themselves do not imply this no-go.
  On the external group of labels `G=Z/rZ`, the joint Latin map

  ```text
  phi(b_1,...,b_s)=-sum_j b_j                         (0.2)
  ```

  preserves Haar measure and obeys `phi(a,...,a)=a`.  Coordinatewise at all
  depths it gives a positive multiplicative isometry from the common-label
  algebra to the product-label algebra, with no norm loss.

Thus a valid completion cannot be based on an unrestricted assertion that
positive maps attenuate the response.  It has to prove something specific
about the *physical* face algebras of one transformation: either their
comparison is role-local after the labels are forgotten, or the joint Latin
label can be implemented by measurable physical selectors without losing
the centered payload.  Neither alternative follows from the abstract face
identities.

## 1. A common output of independent local decoders

The elementary probability statement below isolates the exact role of
shared randomness.

### Lemma 1.1 (exact local common-factor lemma)

Let `S,Z_1,...,Z_s` be random variables such that, conditionally on `S`, the
variables `Z_1,...,Z_s` are independent.  Let

```text
U_j=F_j(S,Z_j)
```

take values in a standard Borel space.  If

```text
U_1=...=U_s almost surely,                           (1.1)
```

then there is an `S`-measurable random variable `U` for which

```text
U_j=U almost surely for every j.                     (1.2)
```

In particular, without a shared variable `S`, the common output is almost
surely constant.

#### Proof

Take regular conditional laws `nu_(j,S)` of `U_j` given `S`.  Their joint
conditional law is the product `tensor_j nu_(j,S)`.  By (1.1), this product
is supported on the diagonal for almost every value of `S`.  A product of
two or more probability measures is supported on the diagonal only if all
its factors are the same Dirac mass.  Indeed, for every Borel set `A`,

```text
nu_(1,S)(A)nu_(2,S)(A^c)=0,
nu_(1,S)(A^c)nu_(2,S)(A)=0.                          (1.3)
```

A countable separating class for the standard Borel target shows that the
common conditional measure is Dirac.  Its atom is a measurable function of
`S`, which proves (1.2).  QED.

For a finite target `[N]`, the exact conditional agreement probability is

```text
P(U_1=...=U_s | S)
  =sum_(a<N) product_(j<=s) nu_(j,S)(a).              (1.4)
```

Consequently, if all conditional output laws are uniform, this probability
is exactly `N^(1-s)`.  If they have a common conditional law `nu_S`, then

```text
P(U_1=...=U_s | S)
 =sum_a nu_S(a)^s
 <=max_a nu_S(a)^(s-1).                              (1.5)
```

Thus agreement tending to one forces the local output law to concentrate
at a shared-seed atom.  A uniform common word can be generated locally only
by putting that whole word into the shared seed; private role data do not
generate it.

## 2. A sharp Hilbert no-go for role-local bistochastic channels

Let `E_N=l2([N])` with orthonormal basis `(e_a)_(a<N)`, and put

```text
u=N^(-1/2)sum_a e_a,
q=N^(-1/2)sum_a e_a^(tensor s),
p=u^(tensor s).                                      (2.1)
```

Both `q` and `p` are unit vectors.  They are respectively the square-root
vectors of the uniform diagonal law and the uniform product law.  Their
overlap is

```text
<p,q>=N^((1-s)/2)=:alpha_N.                          (2.2)
```

Call an operator `R` role-local bistochastic if it has a representation

```text
R=int_Z R_(1,z) tensor ... tensor R_(s,z) dtheta(z), (2.3)
```

where every `R_(j,z)` is an `L2` contraction and

```text
R_(j,z)^*u=u.                                        (2.4)
```

The integration includes arbitrary shared classical randomness.  Markov
operators preserving the uniform law satisfy (2.4).

### Proposition 2.1 (role-local coefficient rigidity)

Every operator (2.3)--(2.4) satisfies

```text
<p,Rq>=alpha_N,                                      (2.5)
||Rq-p||>=1-alpha_N.                                 (2.6)
```

In particular, no such contraction maps `q` to `p` when `N>1` and `s>1`.

#### Proof

For every `z`, (2.4) gives

```text
(tensor_j R_(j,z))^*p=p.
```

Hence (2.5) follows from (2.2), first for every integrand and then after
integration.  Decompose `Rq=alpha_N p+y` with `y` orthogonal to `p`.  Then

```text
||Rq-p||^2=(1-alpha_N)^2+||y||^2,                    (2.7)
```

which proves (2.6).  QED.

At depth `d` of the `r`-ary face hierarchy, `N=r^d`; therefore (2.5) is
exactly the Hellinger angle in R-405:

```text
alpha_N=r^(-d(s-1)/2).                               (2.8)
```

The proposition is stronger than a calculation for one canonical average:
no mixture of rolewise uniform-preserving channels improves this number.
It is also deliberately narrower than a statement about arbitrary positive
maps.

## 3. The same obstruction with a centered payload

Let `H_1,...,H_s` be Hilbert spaces and identify the orthogonal sum of `N`
face copies in role `j` with

```text
E_N tensor H_j.
```

Write

```text
A_j xi=u tensor xi.                                  (3.1)
```

For `h in tensor_j H_j`, define the common-face and product-face embeddings

```text
B h=N^(-1/2)sum_a
       (e_a tensor ... tensor e_a) tensor h,
D h=(u tensor ... tensor u) tensor h,                (3.2)
```

where the tensor factors are rearranged in the natural role order.  Then

```text
B^*D=D^*B=alpha_N I.                                 (3.3)
```

Suppose

```text
R=int_Z tensor_j R_(j,z) dtheta(z)                   (3.4)
```

is a contraction and every local factor fixes the averaged payload copy in
the adjoint sense:

```text
R_(j,z)^* A_j=A_j.                                   (3.5)
```

Then for every `h`,

```text
<Dh,RBh>=alpha_N||h||^2,
<Dh,RBh>=<Dh,Bh>,                                    (3.6)
```

and for unit `h`,

```text
||RBh-Dh||>=1-alpha_N.                               (3.7)
```

The proof is identical to Proposition 2.1 because (3.5) implies `R^*D=D`.
Condition (3.5) is the exact mathematical content of a payload-blind,
role-local deconditioning.  Therefore an unattenuated comparison has to do
at least one of the following:

1. use a genuinely joint operation across the remote roles;
2. move the averaged physical payload subspace rather than merely resample
   labels;
3. access centered data in a face different from the input face.

The third possibility is the **off-path access** issue.  It cannot be
discarded for a one-`T` system: before taking limits, different face copies
are related by large powers of the same Koopman operator.  Twofold mixing
makes fixed centered matrix coefficients tend to zero, but does not give a
uniform estimate for the moving vectors created by the hierarchy.

## 4. A joint Latin comparison: sharpness of the role-local hypothesis

Now set `N=r`, `s=r-1`, and take `G=Z/rZ`.  Define

```text
phi:G^s->G,       phi(b_1,...,b_s)=-sum_j b_j.        (4.1)
```

Every fiber has `r^(s-1)` points, so `phi` sends product Haar measure to
Haar measure.  Moreover,

```text
phi(a,...,a)=-(r-1)a=a.                              (4.2)
```

Let `E_diag` be the span of `(e_a^(tensor s))_(a in G)`.  The formula

```text
V_phi e_a^(tensor s)
 =r^(-(s-1)/2)sum_(phi(b)=a)
    e_(b_1) tensor ... tensor e_(b_s)                (4.3)
```

defines a positive lattice isometry from `E_diag` into `E_r^(tensor s)`.
Equations (4.1)--(4.2) give

```text
V_phi q=p.                                           (4.4)
```

Equivalently, the Koopman pullback `f |-> f o phi` is a unital positive
multiplicative isometry from `L2(G)` to `L2(G^s)`.  For a character `chi`,

```text
chi(phi(b))=product_j conjugate(chi(b_j)),            (4.5)
```

so a nonconstant common-label character becomes a pure top tensor.  Apply
`phi` coordinatewise on `G^d`; this construction is prefix-coherent at all
depths and retains norm exactly.

This is an explicit counterexample to any proposed theorem saying that
positivity, unitality, multiplicativity, prefix coherence, or agreement on
the label diagonal alone forces the factor (2.8).  The decisive distinction
is that `phi` reads all `s` labels jointly and that these labels are genuine
external random variables.

## 5. Forgetting the labels reintroduces attenuation

The preceding external construction does not by itself transport the
physical centered face data.  The canonical label-forgetting lift makes the
loss explicit.

Let `J_a:H->K` be isometries with mutually orthogonal centered ranges, put

```text
L_a=J_a^(tensor s),
M_b=J_(b_1) tensor ... tensor J_(b_s),                (5.1)
B=r^(-1/2)sum_a L_a,
D=r^(-s/2)sum_(b in G^s)M_b.                         (5.2)
```

On the ambient uncentered probability spaces, every

```text
M_b L_(phi(b))^*                                     (5.3)
```

is the composition of a conditional expectation and a pullback, hence is
positive and unital.  The symmetric Markov average

```text
W=r^(-s)sum_(b in G^s) M_b L_(phi(b))^*              (5.4)
```

satisfies, on the pure centered tensor sector,

```text
W B=r^(-(s+1)/2)D.                                   (5.5)
```

Indeed, orthogonality gives

```text
L_(phi(b))^*L_a=1_(a=phi(b))I,                       (5.6)
```

and substitution into (5.2)--(5.4) proves (5.5).
Multiplying (5.4) by the inverse factor in (5.5) destroys unitality and gives
operator norm growing exponentially under iteration.

Formula (5.5) is a statement about the canonical symmetric lift, not a
classification of every positive physical comparison.  Avoiding it requires
positive measurable selectors which retain the external label and jointly
transport the payload from face `phi(b)` to the physical tuple of faces
`b`.  Orthogonality of centered face spaces supplies Hilbert projections,
but those projections are not measurable partition selectors.  Conversely,
adjoining an independent label supplies the selectors but is not an identity
inside the original off-diagonal joining.

## 6. Exact surviving frontier

The following implications are now rigorous.

```text
role-local, uniform-preserving comparison
    => coefficient exactly r^(-d(s-1)/2)             (6.1)

external joint Latin label
    => positive multiplicative norm-one comparison   (6.2)

forget external label through the symmetric physical lift
    => coefficient r^(-d(s+1)/2).                    (6.3)
```

Accordingly, the unresolved one-`T` statement is not merely “construct a
positive comparison.”  It is the more precise dichotomy:

* prove that every comparison canonically forced by one off-diagonal row is
  role-local/payload-blind after passage to the face limit, so that (6.1)
  applies; or
* construct within the original probability algebra the joint Latin
  selectors of (6.2), with coherent transport of the centered physical
  payload, and then use their one-`T` provenance to descend the arity.

The abstract hard tensor fields allow external selectors, while the
role-local model forbids them.  Hence neither side of this dichotomy follows
from the finite face, Latin-division, forward/adjoint, standardness, or
Hilbert direct-limit identities alone.
