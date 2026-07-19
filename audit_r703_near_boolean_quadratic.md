# Independent hostile audit of R-703 — near-Boolean homogeneous quadratics

## 0. Verdict

**ACCEPT in the exact unbiased homogeneous-quadratic scope stated by the
frozen primary.**

The exact classification is self-contained and complete: a norm-one
homogeneous quadratic which is a sign everywhere is either a signed
monomial or a frustrated signed four-cycle.  The four-variable reduction,
the parity-quotient argument, the counts, and the separation of the exact
class are all correct.  The normalization of `eta`, the use of the unbiased
Kindler--Safra theorem, every factor in the `0/1` to `+-1` conversion, the
projection estimate `2 eta`, and the finite off-level cutoff also check.

The Keller--Klein citation supports the separately labelled asymptotic
improvement, and the two-edge family proves that its leading constant one
cannot be reduced.  The positive proper-face construction is an exact
stress, but only for the abstract three-role program described in the
primary.  Its firewall from R-701 is explicit and necessary.

No mathematical repair to the frozen theorem is required.  The following
scope clauses are mandatory in every downstream use; the primary already
states all of them:

1. the Keller--Klein improvement is an `eta -> 0` assertion, not an extra
   bound on the entire explicit interval `eta<eta_0`;
2. the constant `c` in `eta_0=min(4c^2,1/128)` is existential;
3. the stress functional has norm one relative to laws with the fixed fair
   `XY` marginal, not as an R-701 crossed functional or an unspecified
   Hilbert-space operator;
4. the stress is not an honest R-701 address law and proves no R-701
   counterexample;
5. R-700 receives only the monomial branch.  A frustrated `C4` is not a
   fixed-pair Walsh line and needs a new physical face argument.

The frozen inputs are

```text
0a6fd6a512e69e495e4022a04cd9d30e70193af7f67c8e3af0cce9ef22c69cea
    near_boolean_quadratic_r703.md
09bb846d300867f06e101429f278efd53a74f40c1a7a2939fa5d6cb3eb429533
    verify_r703_near_boolean_quadratic.py
```

Both the frozen checker and its manifest pass.  The independent checker is
`verify_audit_r703_near_boolean_quadratic.py`; it imports no primary code.

---

## 1. Exact classification

### 1.1 The degree-two junta bound is proved, not assumed

For a Boolean degree-at-most-two function `F`,

```text
D_i F=[F(x_i=1)-F(x_i=-1)]/2
```

is affine and takes values in `{0,+-1}`.  If it is nonzero, pairing cube
points across any nonzero nonconstant coefficient shows that its support
has measure at least one half; a nonzero constant has full support.  Thus a
relevant coordinate has

```text
Inf_i(F)=E(D_iF)^2 >= 1/2.                                  (1.1)
```

Parseval gives

```text
sum_i Inf_i(F)=sum_S |S| hat F(S)^2 <=2.                    (1.2)
```

There are therefore at most four relevant coordinates.  This argument is
dimension-free and covers functions with fewer relevant variables by
padding.  It does not rely on the general Nisan--Szegedy theorem.

### 1.2 The parity quotient exhausts every possibility

After choosing a base variable `x_0`, set `y_i=x_0x_i`, `i=1,2,3`.  Every
quadratic character becomes either `y_i` or `y_i y_j`; hence the descended
Boolean function `q` has no constant or cubic coefficient.  If

```text
A={y:q(y)=1},       p=y_1y_2y_3,
```

then the missing constant says `|A|=4`, while the missing cubic says that
`A` contains two points in each parity class `p=+-1`.

Two distinct points in a fixed parity class agree in exactly one
coordinate.  Consequently every two-point subset of that class is
uniquely of the form `{p=r,y_k=s}`.  The two parity halves of `A` therefore
give, for unique choices within each half,

```text
A={p=1,y_k=s} union {p=-1,y_l=t},

q=(1/2)[s y_k+t y_l+s p y_k-t p y_l].                       (1.3)
```

If `k=l`, the two linear terms or the two complementary quadratic terms
cancel, leaving one character.  Under the inverse substitution this is a
signed quadratic monomial.  If `k!=l`, the four surviving characters map
to

```text
{0,k}, {0,l}, {l,m}, {k,m},                                (1.4)
```

where `m` is the third quotient index.  These are a simple four-cycle, and
the coefficient signs `s,t,s,-t` have product `-1`.  There is no third
case.

My checker reconstructs (1.3) by independently choosing two points from
each four-point parity class.  The resulting 36 distinct truth tables are
exactly 12 monomials and 24 frustrated cycles.

### 1.3 Sufficiency, counts, and separation

Vertex switching preserves the product of edge signs around a cycle and
reduces every frustrated pattern to

```text
(1/2)(x_1x_2+x_2x_3+x_3x_4-x_4x_1).                        (1.5)
```

Factoring (1.5) into the two complementary brackets used in the primary
shows pointwise that exactly one bracket is nonzero and equals `+-2`.
Thus all and only the listed patterns are Boolean.

A four-set has three unoriented cycle supports and eight sign patterns of
edge-product `-1`, giving 24 cycles.  It also contains six possible edges
with two signs, giving the stated 12 signed monomials when the ambient cube
is that fixed four-set.  Globally the monomials are counted once, so the
exact class has size

```text
2 binom(n,2)+24 binom(n,4).                                 (1.6)
```

The separation proof also survives all overlap cases.  A monomial and a
cycle correlate by at most `1/2`.  Distinct cycle supports share at most
two edges, so they also correlate by at most `1/2`.  On one support, two
admissible sign patterns differ on a positive even number of edges, giving
correlation at most zero.  Since every object has norm one,

```text
||H-H'||_2^2>=1                                             (1.7)
```

for distinct exact objects.  Equality occurs when a cycle contains the
monomial edge with the same sign.  Independent enumeration on six
variables gives 390 objects and minimum squared separation exactly one.

---

## 2. Defect normalization and the stability theorem

### 2.1 The `eta` identities include zeros correctly

Walsh normalization gives `E Q^2=1`, and hence

```text
eta=E(|Q|-1)^2=2(1-E|Q|).                                  (2.1)
```

For any choice of `f=sgn Q` at a zero,

```text
(f-Q)^2=(1-|Q|)^2,       ||f-Q||_2^2=eta.                   (2.2)
```

At `Q=0` both sides of the pointwise identity are one, so no zero-set
exception is hidden.  Since `Q` is pure level two, orthogonal projection
gives the exact split

```text
eta=epsilon+||P_<=2 f-Q||_2^2,
epsilon=||f^>2||_2^2.                                      (2.3)
```

The independent checker verifies (2.1)--(2.3) with exact rational
arithmetic on a unit quadratic supported on three disjoint edges whose
sign has a genuine degree-six component.

### 2.2 Source and normalization audit of Kindler--Safra

The frozen citation is bibliographically accurate for the version it
names.  In [Dinur--Filmus--Harsha, ECCC TR17-180, revision 2](https://eccc.weizmann.ac.il/report/2017/180/revision/2/download),
closeness is defined as squared `L2` error, equivalently the high-degree
Fourier mass for closeness to degree `d`.  Theorem 2.2 in that revision
states that there is a universal `c>0` such that, if the high-degree mass
is below `c^d`, a Boolean function is `2 epsilon`-close to a Boolean
degree-`d` function.  Some later publication numbering is different; that
does not invalidate the explicitly versioned Theorem 2.2 citation.

For `h=(f+1)/2`, the high-degree mass is `delta=epsilon/4`.  The theorem at
`d=2` returns a Boolean `k` with disagreement at most `2delta`.  With
`g=2k-1`,

```text
||f-g||_2^2=4 Pr[h!=k]
             <=8delta
             =2epsilon.                                   (2.4)
```

There is no missing factor four.  Because `g` has degree at most two, its
high-degree part is zero, so orthogonality sharpens (2.4) to

```text
||P_<=2 f-g||_2^2=||f-g||_2^2-epsilon<=epsilon.              (2.5)
```

The source condition is available whenever

```text
epsilon/4<c^2.
```

Since `epsilon<=eta`, the primary's strict hypothesis `eta<4c^2` is
sufficient.

### 2.3 Projection, truncation, and the homogeneous cutoff

Equations (2.3) and (2.5) give

```text
||Q-g||_2<=sqrt(eta-epsilon)+sqrt(epsilon).                  (2.6)
```

The elementary inequality `2sqrt(ab)<=a+b`, with
`a=eta-epsilon` and `b=epsilon`, yields

```text
||Q-g||_2^2<=2eta.                                         (2.7)
```

Thus the stated constant two is a squared-distance constant.  It is not a
bound on the unsquared norm.

It remains legitimate to turn `g` into an exact homogeneous quadratic.
The derivative proof makes `g` a junta on at most four variables.  On an
`m`-cube, `m<=4`, a nonzero Boolean Fourier coefficient is an even integer
sum divided by `2^m`; its nonzero magnitude is at least `2^(1-m)>=1/8`
(with the constant case larger).  Therefore any constant or linear coefficient
contributes at least `1/64` of off-level energy.  Since `Q` is pure level
two,

```text
g^!=2 !=0  =>  ||Q-g||_2^2>=1/64.                           (2.8)
```

Under `eta<1/128`, (2.7) is strictly below `1/64`, so (2.8) is impossible.
The exact classifier applies.  The primary checker's stronger enumerated
off-level gap `1/4` is consistent but not needed in the proof.

### 2.4 Scope of the optimal asymptotic citation

[Keller--Klein, Theorem 1.7](https://arxiv.org/pdf/1901.08839) is indeed a
cube Kindler--Safra refinement inside a paper whose main title concerns
the slice.  It gives, for degree `k` and sufficiently small high-degree
mass `delta` (specifically `delta<=2^(-Ck)`), disagreement bounded by

```text
delta + delta^2 (2 ln(1/delta))^k/k!.                       (2.9)
```

For fixed `k=2`, translating (2.9) back to `+-1` gives

```text
||f-g||_2^2<=epsilon+tilde O(epsilon^2).                    (2.10)
```

After subtracting the fixed high tail, the low-degree error is
`tilde O(epsilon^2)`.  Combining this with (2.3) gives

```text
||Q-g||_2^2<=eta+tilde O(eta^(3/2))=eta+o(eta).              (2.11)
```

The finite off-level gap again makes `g` exact for sufficiently small
`eta`.  This proves the primary's asymptotic statement.  The additional
smallness condition in (2.9) is why (2.11) must not be advertised as
holding throughout the explicit core interval without another threshold.
The primary already calls it an asymptotic refinement and does not make
that overclaim.

---

## 3. Sharpness against the whole exact class

For disjoint quadratic characters `u,v` and `0<t<1`, put

```text
Q_t=(u+tv)/sqrt(1+t^2).
```

Direct averaging of the four values of `(u,v)` gives `E|u+tv|=1`.  Thus
both the defect and the squared distance to `u` are

```text
2-2/sqrt(1+t^2).                                           (3.1)
```

It is important that `u` is nearest not merely among monomials but among
the complete exact class.  Another monomial has unnormalized correlation
at most `t`.  A four-cycle can contain both disjoint edges only as opposite
edges and then has unnormalized correlation at most `(1+t)/2<1`; a cycle
containing only one is smaller.  After the common normalization,
`correlation(Q_t,u)` is strictly maximal.

The independent checker compares against every exact object on four
variables at `t=1/7,1/3,3/4`; in each case `u` is the unique nearest
correlation maximizer and the runner-up correlation numerator is exactly
`(1+t)/2`.  Letting `t` tend to zero proves that no asymptotic leading
constant below one can replace (2.11).

---

## 4. Positive proper-face stress and the R-701 firewall

For odd `m`, the density

```text
p_m(X,Y,Z)=1+Z sign(sum_i X_iY_i)                            (4.1)
```

takes only the values zero and two and has mean one.  Averaging out `Z`
kills its interaction immediately.  For fixed `Y`, the involution
`X -> -X` reverses the majority sign and shows that averaging out the
whole `X` role also kills it; the symmetric argument handles deletion of
`Y`.  Hence all three two-role marginals, and therefore every smaller
proper role marginal, are fair product.

For

```text
Q_m=m^(-1/2) sum_i X_iY_i,
a_m=E_beta|Q_m|,
Lambda_m(lambda)=E_lambda[ZQ_m]/a_m,
```

the fixed fair `XY` marginal lets one write `h(X,Y)=E[Z|X,Y]`, with
`|h|<=1`.  Therefore

```text
|E_lambda ZQ_m|<=E_beta|Q_m|.                               (4.2)
```

Under (4.1), `Z` equals the majority sign conditionally, so equality holds.
This is the exact meaning of norm one here.

The binomial calculation can also be written, for odd `m`, as

```text
E|sum_i X_iY_i|
 =m binom(m-1,(m-1)/2)/2^(m-1).                             (4.3)
```

Stirling's formula gives `a_m -> sqrt(2/pi)`, and at `m=3` one gets
`a_3=sqrt(3)/2` and `eta=2-sqrt(3)`.  The support of `Q_m` is a matching.
A monomial meets it in at most one edge, while a cycle meets it in at most
two opposite edges with coefficient magnitude `1/2`.  Hence the maximum
exact-class correlation is in fact exactly `1/sqrt(m)` (a matching
monomial attains it), and

```text
dist_2(Q_m, exact)^2=2-2/sqrt(m).                            (4.4)
```

The primary states the valid weaker lower bound.  My checker exhausts all
role marginals and the exposed equality for `m=3,5`, and compares the
matching with every exact monomial and cycle on `2m` variables.

This stress cannot be imported into R-701.  It has three abstract roles,
uses an `L1` support calibration tailored to `Q_m`, and has none of the
crossed history catalogue, address typing, face equations, or one-source
physical provenance of the honest R-701 program.  Conversely, the known
R-701 Parseval estimate can exceed one at the densities still open, so
`L=1` there is not presently an equality case forcing a quadratic
exposure.  The missing implication remains precisely the physical
quadratic exposure lemma identified in the primary.

Even if that lemma is later supplied, the classifier has two endpoints.
The monomial endpoint is compatible with the fixed-pair R-700 sandwich.
The frustrated cycle is a multiplexer and has no single fixed pair; R-700
does not eliminate it.

---

## 5. Independent reproducibility ledger

Run from `math/rokhlin`:

```text
python3 verify_r703_near_boolean_quadratic.py
python3 verify_audit_r703_near_boolean_quadratic.py
sha256sum -c near_boolean_quadratic_r703.sha256
sha256sum -c audit_r703_near_boolean_quadratic.sha256
```

The independent checker uses exact integer and `Fraction` arithmetic.  It
does not import or execute the primary checker.  It verifies:

1. the frozen hashes before doing mathematics;
2. the pair structure of both quotient parity classes and all 36 quotient
   truth tables;
3. the 12/24 monomial/cycle split and the frustrated sign product;
4. all 65,536 four-cube Boolean truth tables via an independent fast Walsh
   transform, including the 222 degree-at-most-two functions and the full
   off-level distribution;
5. the influence and Fourier-lattice bounds used by the junta and
   homogeneity arguments;
6. the global count and exact minimum separation on six variables;
7. the `eta` identities and orthogonal split on a rational unit quadratic
   with nonzero high-degree sign tail;
8. every factor in the Kindler--Safra normalization and the radical-free
   inequality behind `2eta`;
9. nearest-class sharpness for three rational values of `t`; and
10. positivity, proper marginals, functional saturation, binomial moments,
    and exact-class correlations for the `m=3,5` stresses.

No floating-point tolerance, optimizer, or web-derived answer is used in
the finite certificate.
