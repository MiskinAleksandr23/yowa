# R-929: bounded cofactor cycles do not release linear block information

## 0. Verdict

**THE EXACT `s+1`-ROW COFACTOR CYCLE ON `N` CONSECUTIVE ANCHORS HAS A
UNIFORM `O_s(H(P_[0,N)))=o(N)` READER-NAME BUDGET / ITS ONLY UNIVERSAL
SHANNON CONSEQUENCE IS SUBLINEAR MULTI-INFORMATION, NOT A LINEAR
INNOVATION OR PAIRWISE-MI LOWER BOUND / EVERY RAW COFACTOR COMPONENT HAS
THE COMMON TEMPORAL FACTOR `1+z` WHEN THE CYCLE RANK IS AT LEAST TWO, SO
THE BOUNDED-SPARSE CYCLE ANNIHILATES CONSTANT WORDS / A STATIONARY FINITE
STRICT-SCHUR PARITY LAW SATISFIES ALL CONTROLLED LOWER FACES AND EVERY RAW
COFACTOR CYCLE WHILE ITS SCHUR BLOCK MI IS `O(1)` / EVEN FAIR,
MAXIMALLY NONDEGENERATE CYCLE OUTPUTS WITH ALL PROPER ONE-SITE FACES
INDEPENDENT CAN LIVE ON A MIXING ZERO-ENTROPY SYSTEM AND HAVE ONLY `o(N)`
BLOCK INFORMATION / DIVIDING OUT `1+z` RECOVERS A PRIMITIVE CYCLE BUT
DESTROYS THE ROW-UNIFORM `O_s` WINDOW BUDGET ALREADY FOR THE `s=2`
HEXAGON / POSITIVE-DENSITY THINNING CANNOT SIMULTANEOUSLY CREATE ESCAPING
ANCHOR GAPS AND RETAIN THE DENSE-INTERVAL ENTROPY BOUND / THE MISSING
LEMMA IS A GRAPH-ORIGIN MOVING-COFACTOR NONDEGENERACY PLUS TEMPORAL
ANTI-SCREENING STATEMENT (OR THE STRONGER ORIGINAL-SYSTEM REPLICA
CLOSURE OF R-924) / NO `G_s`, INDUCTION STEP, OR MULTIPLE-MIXING THEOREM
IS PROVED.**

Fix one finite `s>=2`.  R-914/R-916 supplies fair-sign packet rows

```text
H_j(t)=product_(a=1)^s F_a(n_(a,j)+t)                     (0.1)
```

on one zero-entropy system and the uniform interval-name estimates.
R-924/R-927 supplies, on any `s+1` rows, a Laurent kernel vector

```text
A=(A_1,...,A_m),        m<=s+1,
M A=0,                  M_(a,j)=z^(n_(a,j)),              (0.2)
```

with at most `(s+1)s!` shifted packet factors.  Put

```text
Q_j(u)=[A_j]H_j(u)=product_(v in supp A_j) H_j(u+v).      (0.3)
```

Then, pointwise at every anchor,

```text
product_j Q_j(u)=1.                                      (0.4)
```

The question attacked here is whether (0.4), repeated for `0<=u<N`,
forces the linear block information which R-914 needs.  It does not by
Shannon, Shearer, submodularity, or linear-code rank alone.  Sections
2--6 give exact firewalls and isolate the additional statement that would
be sufficient.

---

## 1. The moving cofactor still has a uniform sublinear name budget

Let

```text
K=sum_j |supp A_j|.                                      (1.1)
```

For the full-rank cofactor, `K<=(s+1)s!`; for the rank-`r` construction
of R-924, `K<=(r+1)r!`.  For one monomial `v in supp A_j`, the block

```text
(H_j(u+v))_(0<=u<N)                                      (1.2)
```

reads exactly `s` translates of length-`N` names of the fixed reader
partition

```text
P=join_(a=1)^s sigma(F_a).                               (1.3)
```

Entropy subadditivity and stationarity therefore give, uniformly in all
row centres, all cofactor exponents, and every legal rows-after-`N`
selection,

```text
H((Q_j(u))_(j,0<=u<N))
 <=s K H(P_[0,N))
 <=s(s+1)s! H(P_[0,N))=o(N).                            (1.4)
```

No separation of these intervals is used in (1.4).  Exact cancellations
can only reduce the left side.  Thus the cofactor diagram does preserve
the valuable uniform dense-interval bound, but that bound points in the
opposite direction from a linear innovation estimate.

The `N` translated formal equations are linearly independent in the free
Laurent module.  Indeed, if

```text
sum_(u<N) c_u z^u A=0,                                  (1.5)
```

choose a nonzero component `A_j`.  The Laurent domain has no zero
divisors, so `(sum c_u z^u)A_j=0` forces every `c_u=0`.  This formal
codimension `N` does not imply that the random law supplies `N` fresh
bits.  The law in (1.4) is already supported on a temporally redundant
`o(N)`-entropy set.

---

## 2. What the exact parity cycle actually gives in entropy

Write `Q_j^N=(Q_j(0),...,Q_j(N-1))` and define the cross-row
multi-information

```text
J_N=sum_j H(Q_j^N)-H(Q_1^N,...,Q_m^N).                   (2.1)
```

Since (0.4) recovers any one complete block from all the others,

```text
H(Q_1^N,...,Q_m^N)=H((Q_j^N)_(j!=k))                    (2.2)
```

for every `k`.  Consequently

```text
J_N>=max_k H(Q_k^N).                                    (2.3)
```

This is a genuine lower bound, but (1.4) makes both sides `o(N)`.  The
cycle is an `m`-way constraint.  For `m>=3` it need not create any
pairwise mutual information at all.

The temporal-screening identity is exactly the all-row analogue of
R-914.  Put

```text
TC_N(Z)=N H(Z_0)-H(Z_[0,N)),
Delta_N=sum_j TC_N(Q_j)-TC_N((Q_1,...,Q_m)).              (2.4)
```

Direct expansion gives

```text
J_N=N J_1-Delta_N.                                      (2.5)
```

Even if the one-site law is the uniform parity code, so that every proper
face is independent and `J_1=log 2`, (2.5) permits

```text
Delta_N=N log 2-o(N),          J_N=o(N).                 (2.6)
```

Shearer's inequality and submodularity do not bound `Delta_N` away from
this endpoint.  They compare block entropies which are already `o(N)`.

There is also no data-processing arrow back to the R-914 Schur pair.
Each `Q_j` is a deterministic temporal filter of one packet row, so it
may erase the strict same-anchor dependence.  Data processing supplies
upper bounds after this filtering, not the required reverse lower bound.
Section 3 makes that erasure exact.

---

## 3. The raw cofactor is blind to constant temporal phases

Assume first that the selected minor rank is `r>=2`; the full `s`-row
cofactor has `r=s`.  Every component is an `r x r` monomial determinant.
Evaluation at `z=1` replaces that minor by the all-ones matrix, whose
rank is one.  Hence

```text
A_j(1)=0,                                                (3.1)
```

including when `A_j=0`.  Over `F_2`, (3.1) says both that every nonzero
support has even cardinality and that

```text
1+z divides A_j              for every j.               (3.2)
```

Therefore arbitrary constant packet words

```text
H_j(t)=C_j in {+1,-1}                                  (3.3)
```

obey

```text
Q_j(u)=C_j^|supp A_j|=1                                 (3.4)
```

separately for every component, every anchor, and every raw cofactor.
Thus all `N` formally independent equations can restrict the constant-word
subspace by rank zero.

### 3.1 A strict-Schur, controlled-face stationary firewall

This observation can be combined with the exact R-914 parity law.  Let
`S` be a fair sign, let `B_j` be iid signs with `E B_j=rho`, where
`0<rho<1`, and let `A_(a,j)` for `a<s` be independent fair masks.  Set

```text
Z_(a,j)=A_(a,j)                                  (a<s),
Z_(s,j)=S B_j product_(a<s) A_(a,j),
H_j(t)=product_a Z_(a,j)=S B_j                  (all t). (3.5)
```

Every global selection of at most `s` variables from the root and all
row roles is fair and independent.  For distinct rows,

```text
E H_j=0,        E H_j^2=1,
E(H_i H_j)=rho^2=:theta in (0,1).                        (3.6)
```

For three rows put `X=H_i` and `Y=H_k-theta H_j`.  Then

```text
Cov(X,Y)=theta(1-theta)>0,
I(X;Y)=:gamma>0.                                        (3.7)
```

All words are constant, so

```text
I(X_[0,N);Y_[0,N))=gamma=O(1),
Omega_N=(N-1)gamma.                                     (3.8)
```

At the same time (3.4) makes every rank-at-least-two bounded raw cofactor
output identically one.  This is one stationary finite-alphabet law with
the exact controlled faces, strict Gram/Schur ledger, all rank-at-least-two
raw cofactor identities on all anchors, and complete temporal screening.

It is not a literal family of translates of the fixed readers on one
mixing system: its role labels are row-indexed and its invariant hidden
variables make it nonmixing.  It is therefore not a graph counterexample.
Its precise force is entropic: the lower faces, strict one-site Schur
dependence, stationarity, bounded cofactor identities, and all Shannon
inequalities do not transfer any positive information into the cofactor
outputs.

The rank-one Laurent branch has monomial cofactors rather than (3.1) and
is not modeled by (3.4).  That special row-shape branch does not rescue
the proposed all-arity entropy deduction: the generic/full-rank branch
already invalidates a universal Shannon implication, and rank one needs a
separate graph-origin argument.

---

## 4. Nondegenerate parity outputs still have zero information rate

One might try to repair Section 3 by proving separately that every
`Q_j(0)` is fair.  Even the strongest possible one-site repair does not
tensorize.

### 4.1 Exact finite algebraic process firewall

Fix `m>=3` and a period `L>=1`.  Choose independent uniform words

```text
x_1,...,x_(m-1) in F_2^L                               (4.1)
```

and extend them periodically to `Z`.  In sign notation put

```text
Q_j(t)=(-1)^(x_j(t))                         (j<m),
Q_m(t)=product_(j<m) Q_j(t).                            (4.2)
```

Uniform word measure is invariant under the cyclic shift, so this is a
stationary finite algebraic process.  Pointwise,

```text
product_(j=1)^m Q_j(t)=1.                               (4.3)
```

Every proper collection of the **complete row processes** is independent:
on each residue class, deleting any coordinate from the even-parity code
leaves a uniform vector, and the residue classes are independent.  With

```text
d_N=min(N,L)                                             (4.4)
```

one has exactly, in bits,

```text
H((Q_j^N)_(j in J))=|J| d_N              (|J|<m),
H(Q_1^N,...,Q_m^N)=(m-1)d_N,
J_N=d_N,
Delta_N=N-d_N.                                          (4.5)
```

Thus every pair of row blocks is independent, the full parity constraint
is exact at every anchor, and nevertheless `J_N/N->0`.  The `N` cycle
equations reuse only `L` independent parity checks.  This is a literal
finite linear-code obstruction to Shearer, submodularity, and formal-rank
counting.

### 4.2 The same obstruction inside a mixing zero-entropy system

The finite periodic phase is not essential for the entropy conclusion.
Let `(Omega,mu,T)` be any nontrivial nonatomic invertible mixing
zero-entropy system.  At time zero choose `m-1` statically independent
fair signs `q_1,...,q_(m-1)`; nonatomicity permits a uniform partition
into `2^(m-1)` cells.  Put

```text
q_m=product_(j<m)q_j,             Q_j(t)=q_j o T^t.      (4.6)
```

Then `T` is still the original mixing zero-entropy transformation, every
`Q_j` is a mixing finite factor, every proper one-site face is the fair
product law, and (4.3) holds for all `t`.  If

```text
P_q=join_(j<m) sigma(q_j),                               (4.7)
```

then

```text
H(Q_1^N,...,Q_m^N)<=H((P_q)_[0,N))=o(N),
J_N=o(N).                                                (4.8)
```

So even ambient mixing, centered fair cycle outputs, maximal proper-face
one-site independence, and an exact parity at every anchor do not yield a
linear rate.  This construction is deliberately only a cycle-output
firewall.  It does not assert that the `q_j` are moving cofactor filters of
the strict graph rows.  That missing graph-origin transfer is exactly one
of the extra arrows identified in Section 7.

---

## 5. Primitive normalization loses the uniform window budget

Because of (3.2), write the raw rank-`r>=2` cofactor vector as

```text
A=(1+z)B.                                                (5.1)
```

The Laurent ring is a domain, so `MA=0` implies `MB=0`; division really
does give another exact formal cycle.  It can detect temporal phases which
the raw derivative cycle misses.  But its support is no longer bounded in
terms of `s`.

For the `s=2` hexagon, write a row as `(a_j,b_j)` and its normalized gap
as `d_j=b_j-a_j`.  The component belonging to row `j`, with the other
rows `p,q`, is

```text
A_j=z^(a_p+b_q)+z^(a_q+b_p)
   =z^c(1+z^|d_q-d_p|).                                 (5.2)
```

If `D=|d_q-d_p|>0`, then

```text
A_j/(1+z)=z^c(1+z+...+z^(D-1)).                         (5.3)
```

The two-monomial raw hexagon component has become a `D`-term temporal
filter.  On `N` anchors it reads a dense interval of length `N+D`, so the
available estimate is of the form

```text
H(P_[0,N+D)),                                           (5.4)
```

not a row-uniform constant times `H(P_[0,N))`.  In the mandatory
`N`-first/rows-late order, the gap difference `D` may be arbitrarily
larger than `N`; zero entropy gives no `o(N)` control on (5.4).

This is not merely an artefact of stopping before the full common gcd is
removed.  For example, take

```text
(d_1,d_2,d_3)=(L,3L,5L+1).                              (5.5)
```

Up to Laurent monomial units, the three raw components are

```text
1+z^(2L+1),       1+z^(4L+1),       1+z^(2L).           (5.6)
```

Over `F_2[z]`, `gcd(1+z^p,1+z^q)=1+z^gcd(p,q)`.  Since
`gcd(2L+1,4L+1,2L)=1`, their full common gcd is exactly `1+z`.
The divided vector is therefore primitive and its three component supports
have respectively `2L+1`, `4L+1`, and `2L` terms.  Because the Laurent
ring is a PID and a full-rank `2 x 3` kernel has rank one, every other
polynomial kernel vector is a scalar multiple of this primitive vector.
Multiplication cannot shorten a component's endpoint span: the two extreme
product coefficients are unique.  Thus this family has no bounded-span
primitive replacement.

For a general sparse even polynomial, division by `1+z` takes cumulative
parities of its coefficients.  The quotient support is a union of
intervals whose endpoints are the original monomial exponents.  The
number of intervals stays bounded by the sparse support, but their lengths
are moving row-dependent quantities.  The family (5.5)--(5.6) shows that
full primitive gcd division need not remove this quantifier cost.

Thus there is a sharp tradeoff:

```text
bounded raw cofactor support
 ->uniform O_s H(P_[0,N))
 ->blind to constant temporal phase;

primitive phase-sensitive cycle
 ->row-gap-sized temporal support
 ->no known uniform o(N) budget.                         (5.7)
```

R-924 proves no uniformly sparse primitive replacement, and none may be
inserted without a separate proof.

---

## 6. Temporal thinning cannot supply both independence and compression

Let `E_N` be any set of anchors inside `[0,N)`.  Since restriction cannot
increase entropy,

```text
H((Q_j(u))_(j,u in E_N))
 <=H((Q_j(u))_(j,0<=u<N))=o(N).                         (6.1)
```

Thus positive-density thinning inside the same dense interval does not
release innovations in either firewall.

To make ordinary mixing applicable one would instead like the anchors to
have minimum spacing `r_N->infinity`.  In an interval of diameter at most
`C N`, elementary packing gives

```text
|E_N|<=1+C N/r_N=o(N).                                  (6.2)
```

Hence only a sublinear number of mutually escaping anchors remains.  If
one insists on `cN` such anchors, their span is at least order `N r_N`.
The reader catalogue is then no longer covered by a fixed number of
length-`N` intervals: using its hull gives entropy on length `N r_N`, and
using singleton neighborhoods gives `O(N)` intervals.  Zero entropy
provides neither as `o(N)`.

Consecutive anchors have the opposite property.  They retain the fixed
interval cover in (1.4), but all `N` translated cycles reuse the same
temporally redundant reader names.  Qualitative mixing at remote physical
row centres says nothing about innovation from one anchor to the next.

Thinning the row sequence also does not remove the raw factor `1+z`:
(3.1) is an algebraic identity for every rank-at-least-two monomial minor.
Superlacunarity may make the primitive spans in Section 5 still larger.

---

## 7. The exact additional lemma which would be sufficient

For a moving cycle `C`, write `J_(C,N)` and `Delta_(C,N)` for (2.1) and
(2.4).  The direct entropy gate is:

### `G_R929-moving-cofactor-anti-screening(s)`

> There are constants `epsilon_s,c_s>0`, horizons `N_l->infinity`, and
> legal rank-at-least-two cofactor diagrams `C_l` chosen on sufficiently
> late fully separated graph rows after `N_l`, such that
>
> ```text
> J_(C_l,1)>=epsilon_s,
> Delta_(C_l,N_l)
>   <=N_l J_(C_l,1)-c_s N_l.                             (7.1)
> ```

By (2.5), (7.1) gives

```text
J_(C_l,N_l)>=c_s N_l,                                   (7.2)
```

contradicting (1.4).  Equivalently, one may state the missing lemma
directly as (7.2).

The two clauses of (7.1) are genuinely separate:

1. **Graph-origin transfer/nondegeneracy.**  The strict Schur covariance
   of the original packet rows must survive in at least one bounded
   moving cofactor output.  Section 3 shows that Gram geometry and lower
   faces alone do not imply this.
2. **Temporal anti-screening.**  The resulting positive one-site
   `m`-way information must have a linear innovation on consecutive
   anchors.  Section 4 shows that even mixing zero entropy and the maximal
   parity one-site law do not imply this.

A stronger sufficient substitute is the
`G_all-determinantal-moving-cycle-closure` of R-924/R-927: retain the
moving cycle under conditional-product extraction and realize the replica
ratio on the original weakly mixing system.  That route collapses the
replica noise without asking Shannon entropy to tensorize.  It remains
open for exactly the moving-coordinate reason audited there.

If one instead uses a primitive divided cycle, a third clause is required:
prove a row-uniform `o(N)` reader-name budget despite its gap-sized support.
Section 5 shows why the audited bounded-cofactor estimate does not provide
that clause.

---

## 8. Ledger

```text
bounded cofactor on N anchors has O_s H(P_[0,N)) entropy      PROVED
N translated formal cycle equations are Laurent-independent  PROVED
exact parity gives J_N>=max_j H(Q_j^N)                        PROVED
all-row temporal-screening identity J_N=N J_1-Delta_N         PROVED
raw rank>=2 cofactors all contain the factor 1+z              PROVED
strict-Schur controlled-face constant-word firewall           PROVED
finite periodic parity process: all proper process faces
  independent, exact cycle, J_N=min(N,L)                      PROVED
mixing zero-entropy fair-parity output firewall                PROVED
s=2 primitive division creates |d_p-d_q| temporal factors      PROVED
positive-density escaping-anchor thinning in O(N) span         FALSE

strict packet Gram -> nondegenerate bounded cofactor output     OPEN
moving cofactor one-site information -> linear innovation       OPEN
uniform o(N) budget for primitive moving cycles                 OPEN
original-system moving-cycle replica closure                    OPEN
every strict gate G_s                                           OPEN
universal multiple mixing                                       OPEN
same-one-T mixing graph counterexample                           NONE.
```

The entropy attack therefore does not close even the `s=2` hexagon gate.
What it adds is a precise dichotomy: the cycle which keeps the uniform
entropy budget is temporally derivative and can be information-free; the
cycle normalized enough to see the hidden phase no longer has a uniform
short-window budget.
