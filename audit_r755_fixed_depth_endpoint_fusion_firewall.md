# Independent R-755 audit: fixed-depth endpoint rectangles and fusion

## 0. Verdict

**ACCEPT the corrected snapshot.**  Once the finite R-749 catalogue and its
cylinder representatives are frozen, the grouped and levelwise descriptions
at one finite parameter tuple are the same scalar evaluated at the same
powers of the same transformation.  Pairing the two old indices at each
level is then a bijective reindexing of a finite rectangular sum, not a swap
of roles or limits.

An ordered iterated limit does supply arbitrarily late finite rectangles of
prescribed finite sizes, simultaneously for any fixed finite test family.
This is only a fixed-depth statement.  It does not make the separately
rebuilt rectangles projectively compatible, and it does not supply the
one-sequence signed-gap recursion of R-730.

The projective limsup proposition is correct.  Honest compatible probability
marginals and a uniformly positive mean at infinitely many depths select a
positive-measure set of natural branches with positive endpoint response
infinitely often.  The abstract array

```text
H_d(m_1,...,m_d)=1_(m_1>=d)
```

shows why rebuilt late boxes or a free invariant mean cannot replace
countably additive prefix tightness.

The Bernoulli majority realization has the exact normalization

```text
e_N(j,k)=c_N^2(1-1/N)1_(j=k),
```

and realizes the same first-prefix escape at the moving-reader level.  Its
label rule is not derived from the R-425 endpoint, so it remains an
implication stress rather than a graph-origin counterexample.

The corrected memo scopes projective fusion as a sufficient target for the
rectangle-to-one-branch route.  It is not asserted to be logically necessary:
a different direct triangular DER argument could bypass it.  Neither route
is proved.

No multiple-mixing theorem or counterexample follows.

Audited snapshots:

```text
261916486cdb2b765941b22a87bee37ea56031c5244ef0f57bb168b2387261ea  r755_fixed_depth_endpoint_fusion_firewall.md
e543fe988c8efa4b02bf05f1cc686cc6b435bf59f803478328b3930dd127da0a  verify_r755_fixed_depth_endpoint_fusion_firewall.py
```

---

## 1. Finite same-`T` identity

For fixed depth, every ordinary index and every marked test is frozen before
evaluation.  The physical history times are

```text
s_(epsilon,w)
 =sum_j p_(w_j)(a_j if epsilon_j=0 else b_j).
```

In particular, the constant histories are precisely the two old grids
formed from the `a` and `b` indices.  The definitions of `F_d(a;b)` and
`K_d((a_1,b_1),...,(a_d,b_d))` use the same finite polarized catalogue at
these same integer times.  Thus their pointwise equality is valid before
any limit is taken.

For finite sets `I_j=A_j times B_j`, the map

```text
((a_1,b_1),...,(a_d,b_d))
 ->(a_1,...,a_d;b_1,...,b_d)
```

is a bijection.  Since
`product_j |I_j|=product_j |A_j||B_j|`, the two normalized sums agree
exactly.  This statement does not compare the two completed ordered laws;
it only says that their finite scalar arrays have a common underlying set
of entries.

The physical point on the paired side still has exactly `d` coupled ordinary
parameters.  Writing `2d` coordinates on the right is finite bookkeeping and
does not introduce independently moving replica roles.

---

## 2. Rectangular approximation and its quantifiers

For

```text
L=lim_(x_1) lim_(x_2)...lim_(x_q)F(x_1,...,x_q),
```

choose the outer set `S_1` sufficiently late that every selected `x_1` has
inner iterated limit within half the tolerance of `L`.  There are only
finitely many resulting inner arrays.  The induction hypothesis therefore
chooses common late sets `S_2,...,S_q` of the prescribed sizes that work for
all of them.  This proves the rectangle estimate after averaging over
`S_1`.

The same proof carries a fixed finite family of original arrays: at each
stage only finitely many selected prefixes and finitely many tests have to
be synchronized.  Tail thresholds and prescribed finite cardinalities are
preserved.  No uniformity for a catalogue selected after a currently active
index moves is obtained.

Ordinary fixed-depth graph separation is another finite family of eventual
requirements in the already registered R-425 defining order, so it may be
included when the rectangle is selected.  This is categorically weaker than
R-730's all-depth conclusion.  R-730 chooses one recursively constrained
sequence of scales and controls signed-gap multiplicities relative to every
frozen prefix.  Separate finite rectangles may restart their early levels
and do not inherit that recursion.

The block-rich diagonal paragraph is consistent with these quantifiers.  A
finite block can contain all pairs in the current rectangles after the
current finite determining catalogue is fixed; later blocks satisfy longer
initial determining catalogues.  It supplies one ordinary diagonal with all
separately requested finite blocks, but no compatible choice of one prefix
through the growing-depth rectangles.

---

## 3. Projective limsup selection

Embed a consistent family `nu_d` on countable prefix spaces in the natural
product space.  Kolmogorov extension gives a countably additive law `nu` on
the inverse-limit branches, and each `K_d` is a depth-`d` cylinder function.

Let `X_d=Re K_d`, so `X_d<=B`, and assume `E X_d>=c`.  For
`E_d={X_d>=c/2}`,

```text
c<=B nu(E_d)+(c/2)(1-nu(E_d)),
```

which gives

```text
nu(E_d)>=c/(2B-c)=alpha>0.
```

Along the selected infinite set of depths, every tail union has probability
at least `alpha`.  Continuity from above yields
`nu(limsup E_d)>=alpha`, proving the proposition.  No independence of the
events and no interchange of limits is used.

This is a sufficient fusion mechanism.  The memo now correctly leaves a
different direct triangular DER construction as an alternative rather than
declaring projective fusion necessary.

---

## 4. Noncompact first-prefix stress

For arbitrary prescribed finite sizes, choose the first coordinate set
strictly above `max(R,d)` and choose every later coordinate set wholly above
the preceding set.  Every point of the product box is a strictly increasing
legal prefix and has `H_d=1`.

On an actual infinite natural branch, `m_1` is one fixed finite integer, so
`H_d=0` for all `d>m_1`.  A free mean assigns mass one to the cofinite set
`{m_1>=d}` separately at every depth, but this value occurs at infinity in
the first coordinate.  Under any countably additive law on natural branches,
the same events decrease to the empty set, and hence

```text
E H_d=P(m_1>=d)->0.
```

The stress therefore targets exactly the missing tightness.  It is not
itself claimed to be an R-425 coefficient array.

---

## 5. Majority realization and provenance firewall

For odd `N`, permutation symmetry gives

```text
P_j X_(w,j)=beta_N L_j,
beta_N=E|S_j|/N,
P_j v_j=c_N L_j,
c_N=E|S_j|/sqrt(N).
```

If `j!=k`, the two coordinate blocks are independent and all corresponding
conditional means vanish.  Therefore

```text
||P_jv_k||_2^2
 -N^(-1)sum_w||P_jX_(w,k)||_2^2
 =c_N^2(1-1/N)1_(j=k).
```

Choosing the two labels equal exactly on `{m_1>=d}` multiplies this positive
constant by `H_d`.  All coordinate blocks can be allocated at distinct
integer coordinates of one Bernoulli shift, so the construction is literally
same-`T`; `L_j` is binary, self-generated, and balanced because `N` is odd.

The rule choosing `j(d,m_1),k(d,m_1)` is moving and externally prescribed.
It has not been extracted from the constant histories or completed marked
provenance of R-425.  The Bernoulli shift mixes of all orders.  Consequently
the construction rules out only a soft implication from same-`T` locality,
stationarity, finite labels, rebuilt boxes, or invariant means to projective
fusion.

---

## 6. Independent checker coverage

`verify_audit_r755_fixed_depth_endpoint_fusion_firewall.py` checks:

1. the frozen primary hashes and corrected scope markers;
2. nonlinear frozen-time scalar arrays under the exact paired/unpaired
   finite bijection;
3. simultaneous late rectangles of prescribed sizes for finite families of
   exact iterated-limit arrays;
4. exact projective event bounds and limsup selection in finite models;
5. non-singleton all-legal boxes for `H_d`, branchwise eventual death, and
   countably additive first-coordinate tails;
6. the majority conditional kernel by exhaustive finite enumeration;
7. guards against promoting projective fusion to a necessary condition or
   the majority stress to an R-425/multiple-mixing counterexample.

The checker cannot certify the open origin-sensitive fusion or direct DER
mechanisms.
