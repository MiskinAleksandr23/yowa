# Independent hostile audit of R-764G growing-`p`/Orlicz factorization

## 0. Verdict

**ACCEPT, WITH THREE NON-MATERIAL SCOPE QUALIFICATIONS.**

The growing-`p` calculation is correct.  With

```text
p_N=max(2,log N),
```

the graph-restriction norm is at most `e`, and the `N` by `N` half-graph
has the exact row/coordinate factorization through
`ell^(p_N)_N` with product bound at most `e`.  Thus the R-764 nuclear lower
bound is genuinely Hilbert-specific; it cannot be used to rule out these
varying Banach factorizations.

The common-block calculation is also correct and important.  The space

```text
E=(direct_sum_(N>=2) ell^(p_N)_N)_(ell2)
```

is one reflexive space containing all of the finite factorizations with a
uniform bound.  Nevertheless the factor maps escape to a fresh block with
`N`.  Each side is weakly null, while its pairing with the simultaneously
moving other side can stay one.  These maps therefore do not define one
separated factorization of the infinite half-graph table.  A common ambient
space and a uniform finite-rectangle constant are not substitutes for
projective coherence.

The Orlicz ledger is correct.  With the usual generalized inverse and the
Luxemburg normalization used in the primary,

```text
||1_A||_(L^Phi)=1/Phi^(-1)(1/P(A)).
```

The permutation graph has product mass `1/N` and restricts to the constant
one, so `||D_N||>=Phi^(-1)(N)`.  In the subgaussian case this is
`sqrt(log(1+N))`.  Product-law boundedness or a subgaussian envelope before
restriction therefore gives no uniform graph-restriction bound.  A literal
separated subgaussian representation **after** restriction does give
uniform `L2` factors and conditionally closes the swap.

Most importantly, the revised scope is correct.  None of the finite
half-graph, growing-`p`, modulus, fresh-block, or Orlicz calculations refutes
the qualitative lemma needed separately at one frozen depth.  At that
depth it is enough to factor the entire cofinal response table through one
reflexive `E_d` with one finite bound `C_d`; both may depend arbitrarily on
`d`.  No depth-uniform space, modulus, exponent, or constant enters the
Grothendieck double-limit argument.

The three qualifications are these.

1. The indicator identity is literally exact with the standard continuous
   or generalized-inverse convention for a finite-valued Young function;
   other endpoint conventions give the same lower bound with harmless
   one-sided inverses.
2. The statement that the exponential Orlicz space is nonreflexive concerns
   one fixed infinite non-atomic probability space.  Every individual
   finite `Omega_N` Orlicz space is finite dimensional and reflexive.  This
   only reinforces the primary's coherence distinction.
3. Degeneration of the displayed native `ell^p` modulus is diagnostic, not
   the logical obstruction.  The primary explicitly makes coherence of the
   whole table, rather than a slogan about uniform convexity, decisive.

No material defect remains.  The audited ledger is

```text
p_N~log N
 -> bounded graph restriction and finite half-graph
    Banach factorization;                                      PROVED

those finite factorizations in one reflexive block sum
 -> one coherent factorization of the infinite table;          FALSE

fixed finite-valued Orlicz space
 -> uniformly bounded graph restriction;                       FALSE

fixed product-space subgaussian envelope
 -> uniformly bounded graph restriction;                       FALSE

separated post-restriction subgaussian factors
 -> Hilbert factorization and first legal swap;                 PROVED
                                                        conditionally

finite-rectangle stresses
 -> failure of the genuine per-depth whole-table WAP lemma;     NO

actual R749/R733 origin
 -> G_first-stage-WAP or G_first-p;                             OPEN.
```

No result here proves or disproves mixing of all orders.

---

## 1. Exact graph-restriction norm and growing `p`

Let `Omega_N` have the uniform probability measure and let `S` be a
permutation.  For

```text
D_NF(x)=F(x,Sx),
z_x=F(x,Sx),
```

one has, for `2<=p<infinity`,

```text
||D_NF||_2=N^(-1/2)||z||_(ell2),
||F||_p>=N^(-2/p)||z||_(ellp),
||z||_(ell2)<=N^(1/2-1/p)||z||_(ellp).             (1.1)
```

Multiplication gives

```text
||D_N||<=N^(1/p).                                  (1.2)
```

Equality holds for the graph indicator: its product probability is `1/N`,
its `L^p` norm is `N^(-1/p)`, and its restriction has `L2` norm one.
At `p=infinity` the same indicator and pointwise restriction give norm one.

For `p_N=max(2,log N)`,

```text
N^(1/p_N)=sqrt(N)<=e,       2<=N<=e^2,
N^(1/p_N)=e,                N>=e^2.                (1.3)
```

Thus the bound is genuinely uniform.  No limiting or interpolation
approximation is hidden in this claim.

---

## 2. The finite half-graph factorization

For

```text
T_N(i,j)=1_(i<=j),
```

take

```text
x_i^(N)=(T_N(i,1),...,T_N(i,N)) in ell^(p_N)_N,
y_j^(N)=e_j in ell^(q_N)_N,
q_N=p_N/(p_N-1).                                   (2.1)
```

Coordinate duality gives

```text
<x_i^(N),y_j^(N)>=T_N(i,j).                        (2.2)
```

Since row `i` has `N-i+1` ones,

```text
||x_i^(N)||_(p_N)=(N-i+1)^(1/p_N)<=e,
||y_j^(N)||_(q_N)=1.                               (2.3)
```

Every finite half-graph therefore has a Banach factorization constant at
most `e` in the varying reflexive spaces.  This is perfectly compatible
with the R-764 Hilbert lower bound

```text
gamma_2(T_N)>=||T_N||_*/N asymp log N,              (2.4)
```

because (2.4) constrains Hilbert factorizations, not arbitrary dual Banach
pairings.

The infinite table is different.  It has

```text
lim_i lim_j T_N-like(i,j)=1,
lim_j lim_i T_N-like(i,j)=0.                        (2.5)
```

Hence it cannot have bounded separated maps into one reflexive space.
The finite factorizations do not contradict (2.5), because their maps
change with the rectangle.

---

## 3. Why the common reflexive block sum does not close the table

For finite-dimensional `E_N=ell^(p_N)_N`, put

```text
E=(direct_sum_N E_N)_(ell2).
```

Its dual is `(direct_sum_N E_N^*)_(ell2)`, and

```text
E**=(direct_sum_N E_N**)_(ell2)=E.                 (3.1)
```

Thus `E` is reflexive even though the exponents vary and `q_N->1`.

Embed the maps (2.1) in block `N`.  Their norms and pairings remain (2.2)--
(2.3).  Now choose any bounded sequence `u_N` supported in block `N` and
any fixed `phi=(phi_N) in E*`.  Then

```text
|phi(u_N)|<=sup_N||u_N|| ||phi_N||,
||phi_N||->0,                                       (3.2)
```

because the block norms of `phi` form an `ell2` sequence.  Thus every such
`u_N` is weakly null.  The identical argument applies to a block-supported
bounded sequence in `E*`.

Nevertheless, if `i<=j<=N`,

```text
<x_i^(N),y_j^(N)>=1.                               (3.3)
```

There is no contradiction: the dual pairing is separately weakly
continuous, not jointly weak/weak continuous when both entries move.
Fresh-block escape makes the individual weak limits useless for (3.3).

Equivalently, the finite maps are not restrictions of fixed maps
`i -> x_i`, `j -> y_j`.  A compactness construction would at best place
them in an ultrapower; without superreflexivity that ultrapower need not be
reflexive.  The primary does not invoke such an invalid passage.  It asks
instead for a literal whole-table factorization or projectively compatible
finite maps whose limit remains weakly compact.

---

## 4. The modulus calculation and its proper role

For `p>=2` and `0<epsilon<2`, define

```text
u=(a,epsilon/2),       v=(a,-epsilon/2),
a=[1-(epsilon/2)^p]^(1/p).                          (4.1)
```

Then both vectors have norm one, their distance is `epsilon`, and their
midpoint has norm `a`.  Therefore

```text
delta_(ell^p)(epsilon)
 <=1-[1-(epsilon/2)^p]^(1/p).                      (4.2)
```

For fixed `epsilon<2`, the right side tends to zero as `p->infinity`.
With `p_N=c log N` and `epsilon=1`, its small term is
`N^(-c log 2)`, exactly as stated in the primary.  Also

```text
q_N-1=1/(p_N-1)->0.                                (4.3)
```

These are correct geometric diagnostics.  They are not used to infer that
no reflexive common ambient exists; Section 3 supplies such an ambient.
The logical obstruction is the absence of coherent whole-table factor
maps.

---

## 5. Exact Orlicz indicator lower bound

Let `Phi` be a finite-valued Young function and use

```text
||f||_Phi=inf{lambda>0:E Phi(|f|/lambda)<=1}.       (5.1)
```

For an event `A` of mass `t`, the defining inequality becomes

```text
t Phi(1/lambda)<=1.                                (5.2)
```

With the usual generalized inverse this gives

```text
||1_A||_Phi=1/Phi^(-1)(1/t).                       (5.3)
```

For the graph event `t=1/N`, while `D_N1_graph=1`, so

```text
||D_N||_(L^Phi->L2)>=Phi^(-1)(N).                  (5.4)
```

Every fixed finite-valued Young function tends to infinity and hence has
`Phi^(-1)(N)->infinity`.  In particular (5.4) reproduces `N^(1/p)` for
`Phi(t)=t^p`.

For

```text
Phi_2(t)=exp(t^2)-1,
```

one has

```text
Phi_2^(-1)(N)=sqrt(log(1+N)),
||1_graph||_(Phi_2)=1/sqrt(log(1+N)).               (5.5)
```

The ratio

```text
Phi_2(2t)/Phi_2(t)->infinity                       (5.6)
```

proves failure of `Delta_2` at infinity.  On the fixed non-atomic setting
relevant to a common function-space proposal, the full exponential Orlicz
space is not reflexive.  At finite `N` it is finite dimensional and
reflexive, but those changing finite spaces have exactly the coherence
problem of Section 3.

---

## 6. What a subgaussian hypothesis would actually prove

The graph indicator is bounded by one and has the vanishing product-space
norm in (5.5), yet its graph restriction is the constant one.  Therefore a
uniform product-law subgaussian bound before graph pullback does not control
the restriction.

Conversely,

```text
exp(t^2)-1>=t^2.                                   (6.1)
```

If `||F||_(Phi_2)<=C`, the Luxemburg definition and (6.1) give

```text
||F||_2<=C.                                        (6.2)
```

Thus a literal post-restriction separated representation

```text
H(a,b)=int F_a conjugate(G_b)dmu,
sup_a||F_a||_(Phi_2)+sup_b||G_b||_(Phi_2)<infinity (6.3)
```

is already a bounded Hilbert factorization in `L2`.  It closes the
conditional first swap.  The retained product-space mark and payload bounds
do not presently supply (6.3); inserting them before the singular graph
pullback changes the statement.

---

## 7. The revised stagewise quantifier

Freeze one depth `d`, all earlier physical choices, and the finite response
catalogue.  The first-swap argument needs one of the following for the
**entire** remaining cofinal `(a_2,b_1)` table:

```text
one bounded separated factorization through a reflexive E_d;
the Grothendieck double-limit property directly;
or a projectively coherent finite approximation yielding either one.
                                                               (7.1)
```

Only finiteness of the factor bound after this freezing is used.  The
space `E_d`, exponent `p_d`, catalogue direct sum, and bound
`C_d<infinity` may all change arbitrarily at the next depth.  They are not
multiplied into the later error ledger.

The growing-`p` construction answers a different question.  It controls
the norm and factors each finite rectangle after choosing a new exponent
or a new block for that rectangle.  It supplies no fixed maps for (7.1).
Similarly, the infinite half-graph excludes (7.1) only if that order table
is actually embedded in one genuine fixed-depth R-749 response.  The
finite stress and block construction do not prove such provenance.

Consequently the primary correctly leaves

```text
G_first-stage-WAP;                                 OPEN
G_first-p;                                         OPEN
later multi-swap fusion and release gates;         OPEN.
```

The result is a sharp firewall against three tempting soft arguments:
fixed-`p` interpolation, a common but incoherent block ambient, and a
product-space Orlicz envelope.  It is not a negative theorem about the
genuine per-stage WAP lemma.
