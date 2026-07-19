# Independent hostile audit of R-710

Frozen primary artifacts:

```text
moving_response_coercivity_r710.md
SHA-256 b5fd321823a77bebabf0e8a8db1298009d4b98841618887c4facc5ff3db4cb1c

verify_r710_moving_response_coercivity.py
SHA-256 c49a5424b036e186428092604c486761e6a86f8427c4ae60654d8ebe31a4880d
```

## Verdict: ACCEPT after the mandatory even-arity repair

The moving-response theorem is correct in its stated pair-compression
scope.  If

```text
D_d=N_d^(-r)<B_d,A_(N_d)>_HS,       |D_d|>=epsilon,
```

then a singular pair of the very same physical injective mask gives unit
vectors `q_d,g_d` with

```text
|<B_d q_d,g_d>|
 >=epsilon N_d^r/||A_(N_d)||_1
 =epsilon/(kappa_r+o(1)).                             (0.1)
```

The factor `2^r`, the target-to-remote orientation, all three Johnson
eigenvalues and multiplicities, the trace, and the nuclear asymptotic are
correct.  Absolute values are retained until after the signed singular
sum, so neither positivity nor a fixed phase is being assumed.  The
selected target quadratic is a genuine coefficient-norm-one linear
combination of the fixed physical pair payload, but it may move with `d`.
The remote vector is correctly left as an arbitrary unit vector in the
joint remote tensor space; it is **not** claimed to factor by roles.

The majority stress and its firewalls are also correct in the final frozen
version.  During the hostile audit I found a genuine defect in its first
version: with `k=floor(r/2)` and even `r`, an actual row or column history
could have multiplicity `(2,...,2)` while splitting both `P` and `Q`.  The
final version repairs this by taking

```text
k=floor((r-1)/2),             2k<r.                  (0.2)
```

Thus every actual cross-history row and column word omits a label and is
nonbalanced.  The response limit changes only through this displayed `k`
and remains strictly positive.  Both the primary and independent checkers
contain the `r=6` regression which catches the old error.

R-710 does not prove R-708 or R-709.  In particular, (0.1) supplies neither
a role tensor on the remote side, nor response tending to one, nor a fair
cube, nor near-Boolean modulus.  Its Bernoulli compiler is a stationary
mixing joining, not an off-diagonal cluster of one transformation, and its
track factors are not the full literal address-face hierarchy.  The frozen
primary preserves all of these scope restrictions.

---

## 1. Orientation and the exact `2^r` lift

Write `E=binom([N],2)`.  In the physical orientation,

```text
B:ell_2(E)->ell_2(E)^(tensor(r-1)).                   (1.1)
```

Accordingly `A_N` has target edges as columns and ordered remote edge
tuples as rows.  The frozen report now states this consistently.  A tuple
of `r` pairwise vertex-disjoint unordered edges has exactly two endpoint
orientations in each role, hence exactly `2^r` oriented occurrence lifts.
Therefore its mask entry is `2^r`, and

```text
N^(-r)<B,A_N>_HS
 =N^(-r) sum_(oriented injective occurrences) c(e_0,...,e_(r-1)). (1.2)
```

There is no extra `2^(r/2)` here.  That different factor appears only when
one explicitly embeds normalized unordered edge vectors into the ordered
pair space.  R-710 stays in the unordered physical pair compression, so
the mask weight `2^r` is the correct normalization.

The independent checker constructs the full mask at `r=3,N=8`, enumerates
all remote tuples, and compares every Gram entry.  It also directly
enumerates the `2^r` orientations of one disjoint edge tuple.

---

## 2. Johnson Gram matrix and nuclear constant

Put `p=2r-2`.  For fixed target edges `e,f`, the remote tuple must avoid
respectively two, three, or four vertices.  The number of ordered tuples
of `r-1` disjoint unordered edges available from `m` vertices is

```text
(m)_p/2^(r-1).                                        (2.1)
```

Squaring the mask weight gives exactly

```text
a=4^r(N-2)_p/2^(r-1),
b=4^r(N-3)_p/2^(r-1),
c=4^r(N-4)_p/2^(r-1).                                (2.2)
```

Thus, on target edges,

```text
A_N^*A_N=(a-c)I+(b-c)K_N+cJ.                         (2.3)
```

The Johnson adjacency eigenvalues are

```text
2(N-2),            N-4,             -2,             (2.4)
```

with multiplicities

```text
1,                 N-1,             N(N-3)/2.       (2.5)
```

Substitution and the two falling-factorial differences give

```text
lambda_0=2^r (N-2)_p (N-p)(N-p-1),

lambda_1=2^(r+1)p(N-3)(N-p-1)(N-4)_(p-2),

lambda_2=2^(r+1)p(p-1)(N-4)_(p-2).                  (2.6)
```

These formulas remain positive at the boundary `N=2r`.  The independent
checker tests explicit vectors in all three modules: the constant vector,
a difference of two vertex stars, and a four-edge zero-star-sum cycle.  A
separate numerical diagonalization returns exactly the multiplicities in
(2.5).

The trace ledger is

```text
lambda_0+(N-1)lambda_1+[N(N-3)/2]lambda_2
 =binom(N,2)a
 =2^r(N)_(2r).                                       (2.7)
```

Consequently

```text
||A_N||_1
 =sqrt(lambda_0)+(N-1)sqrt(lambda_1)
   +[N(N-3)/2]sqrt(lambda_2),                        (2.8)
```

and the three terms divided by `N^r` tend respectively to

```text
2^(r/2),
sqrt(2^(r+1)(2r-2)),
(1/2)sqrt(2^(r+1)(2r-2)(2r-3)).                     (2.9)
```

Their sum is the stated `kappa_r`; independently,
`kappa_5=58.21753034165343...`.

---

## 3. Signed SVD exposure and its exact strength

Choose the SVD in the orientation (1.1):

```text
A_N=sum_j sigma_j |g_j><q_j|.                       (3.1)
```

Then, up to the harmless convention of which inner-product slot is
complex-linear,

```text
N^rD_d=sum_j sigma_j <B_dq_j,g_j>.                  (3.2)
```

Taking absolute values only now gives

```text
N^r|D_d|
 <=(sum_j sigma_j) max_j |<B_dq_j,g_j>|.            (3.3)
```

This proves (0.1) with no cancellation error.  It also explains why an
unweighted operator-norm maximizing pair would not suffice: the averaging
weights must be the singular values of the response-defining mask.

The conclusion is pointwise along the infinite set `J`.  The maximizing
index, vectors, and phase may all depend on `d`; no fixed address is
extracted or needed.  If the original response is only known by a positive
limsup, one first chooses `epsilon` and such an infinite `J`.  A finite
cut-state decomposition costs at most `|S|` and then only a finite
pigeonhole subsequence.  It still does not freeze an address.

The target vector `q_d` belongs to the physical unordered-pair coefficient
space, so it is a homogeneous quadratic assembled from the one fixed
normalized cell-pair payload.  By contrast,

```text
g_d in ell_2(E)^(tensor(r-1))                        (3.4)
```

is merely a unit vector.  It can be entangled across all remote roles.
R-710 explicitly declines to replace it by `tensor_i g_(d,i)`.  Nor does a
positive constant in (0.1) imply response approaching one or a small
Boolean defect.  The polar partial isometry shows that this limitation is
sharp under the sole assumption `||B_d||<=1`.

---

## 4. Positive proper-product majority law

Let `U_d,V_d` be disjoint cell sets of common odd cardinality `L`, and put

```text
A=M_U M_V,
M_U=sign(sum_U X_u),
M_V=sign(sum_V X_v).                                  (4.1)
```

The two majorities are independent centered signs.  Hence

```text
d lambda/d(mu^r)=1+product_i A(x_i)                 (4.2)
```

is a nonnegative density taking only values zero and two.  Its integral is
one.  Integrating any omitted role kills the top term, so every proper role
marginal is exactly product.  On the support of (4.2),

```text
A(x_0)=product_(i>0)A(x_i).                          (4.3)
```

The independent checker exhausts the finite `L=1,r=5` law, all strict role
subsets, and the hard relation.  Thus positivity and proper-product scope
are not inferred from moments alone.

Taking the product of these laws over all depth tracks and time sites gives
one countable-alphabet Bernoulli joining.  It is stationary and mixing for
the diagonal shift, and both conditional-channel directions tensorize
when a payload track is dropped.  This construction is legitimate as a
joining stress, but Section 8 below records why it is not a one-`T`
off-diagonal cluster.

---

## 5. Literal selected row/column faces and adjoints

The repaired construction uses

```text
k=floor((r-1)/2),
U_d subset R_U times C_U times [r]^(d-2),
V_d subset R_V times C_V times [r]^(d-2),            (5.1)
```

where the two row projections are disjoint and the two column projections
are disjoint.  A selected row slice can meet at most one majority block.
Conditioning leaves the other independent centered majority unobserved,
so

```text
E[A|F_(row,a)]=0.                                    (5.2)
```

The identical argument proves `E[A|F_(column,b)]=0`.

The one-track forward cochannel is exactly

```text
C f=E f+<f,A> product_(i>0)A(x_i).                  (5.3)
```

Thus every target reader measurable on one selected row or column face is
sent to its product-channel constant.  For the adjoint direction, the
proper remote marginal is product, and conditioning
`product_(i>0)A(x_i)` on the product of the corresponding remote face
fields gives a product of zero conditional expectations.  Hence its inner
product with every such remote `g` is zero and `C^*g` is also constant.
This proves the literal forward **and** adjoint claims, including readers
which couple the remote roles inside the product face algebra.

The independent checker exhausts all cell signs in a finite pair of
disjoint `3`-cell rectangles and verifies every selected row and column
conditional table.

---

## 6. Actual `P/Q` transversality and the repaired even-arity ledger

Order the `2r` occurrences alternately:

```text
w_x in U_d for even x,
w_x in V_d for odd x.                                (6.1)
```

Both standard matchings `P` and `Q` join one even and one odd occurrence.
The **actual** first-coordinate word therefore has opposite projection
sets on every `P`- or `Q`-edge, as does the actual second-coordinate word.
Both words split both matchings.

The strict repair `2k<r` supplies the additional nonbalanced conclusion:
the row word uses only labels in `R_U union R_V`, and the column word only
labels in `C_U union C_V`.  Each union has `2k<r` elements.  Thus each
actual word omits at least one label and cannot have multiplicity vector
`(2,...,2)`.

This strict inequality is necessary for the proof as written.  With the
old even-arity choice `r=6,k=3`, take six `U` occurrences whose labels are

```text
0,1,2,0,1,2
```

and six `V` occurrences whose labels are

```text
3,4,5,3,4,5.                                        (6.2)
```

Interleaving these words splits every edge of both `P` and `Q`, but every
one of the six labels occurs twice.  The original coarse parity word did
not prove a statement about these actual physical coordinates.  The
frozen report no longer uses that argument.  Both checkers include (6.2)
as a mandatory regression and exhaust the repaired multiplicity ledger.

This establishes only the two displayed transverse axes.  It does not
construct the complete ordered rematching hierarchy, exactly as the
primary warns.

---

## 7. Majority constants, response, and noncalibration

For odd `L`, direct conditioning on one bit gives

```text
a_L=E[M_U X_u]
   =2^(-(L-1))binom(L-1,(L-1)/2),
b_L=L a_L^2 ->2/pi.                                  (7.1)
```

For one cross edge,

```text
E[A X_uX_v]=a_L^2.                                   (7.2)
```

The flat cross quadratic

```text
v=L^(-1)(sum_U X_u)(sum_V X_v)                      (7.3)
```

satisfies exactly

```text
Ev=0,       Ev^2=1,       E|v|=b_L,
E[Av]=b_L,  E[Av^2]=0.                               (7.4)
```

The independent checker exhausts the `L=3,5` cubes and verifies all five
identities in rational arithmetic.  Under (4.2), role factorization of the
base and top terms gives

```text
E_lambda product_i v(x_i)=b_L^r.                    (7.5)
```

For the complete-injective aggregate, choose distinct `U` endpoints and
distinct `V` endpoints for the `r` labeled roles.  There are `(L)_r^2`
unordered cross tuples and `2^r` endpoint orientations.  Every coefficient
is `a_L^(2r)`, so

```text
D_d=N_d^(-r)2^r(L_d)_r^2a_(L_d)^(2r)
   ->[4k^2/(pi r^2)]^r>0.                            (7.6)
```

For finitely many initial depths one may have `L_d<r`; the report now
correctly starts the injective nondecay at the first eligible depth.

Finally, (7.4) gives the exact defects

```text
E(|v|-1)^2=2-2b_L ->2-4/pi,

E_lambda(product_i v(x_i)-1)^2
 =2-2b_L^r ->2-2(2/pi)^r.                           (7.7)
```

The first equality uses `Ev^2=1`; the second also uses
`E_lambda(product_i v_i)^2=1`, because every perturbation factor
`E[Av^2]` vanishes.  Hence even an explicit role-product response and two
transverse selected face axes do not provide the near-Boolean or
near-product calibration required by R-709.

---

## 8. Leakage, projectivity, and Bernoulli origin firewalls

The selected-face invisibility is deliberately not promoted to all faces.
For a cross pair `u in U,v in V`, one-bit conditioning gives

```text
E[A|X_u,X_v]=a_L^2X_uX_v !=0.                       (8.1)
```

Thus a joint or tail algebra containing such a pair sees the interaction.
The independent conditional-table check verifies (8.1) exactly.

Nor can the disjoint-projection mechanism be repeated at positive density
through all `d` address coordinates.  If the two projection sizes at
coordinate `q` are `a_q,b_q`, then

```text
a_q+b_q<=r,
min(|U|,|V|)/r^d
 <=[sqrt(floor(r^2/4))/r]^d ->0.                    (8.2)
```

This is a no-go only for the displayed rectangle-separation mechanism, not
for every possible recursive completion.

The fixed compiler's projective map drops an independent payload track.
It does not delete one literal address coordinate and therefore does not
establish the physical maps required by R-708.  Equation (8.1) is an
explicit obstruction to pretending otherwise.

Finally, for a Bernoulli marginal, fixed cylinder windows shifted by an
arbitrary signed pairwise-separated row are eventually disjoint.  The
corresponding graph joinings therefore converge to product on cylinders
and hence weakly on all bounded readers.  The compiler joining instead has

```text
E_Lambda product_i A_d(x_i)=1,                      (8.3)
```

while product gives zero.  It is consequently one stationary mixing
joining of a Bernoulli source, but not an off-diagonal cluster generated by
separated powers of that source.  This is the decisive one-`T` firewall.

---

## 9. Exact frontier retained by the audit

R-710 legitimately replaces fixed-address compactness by a moving
response selected with the physical mask's singular weights.  It does not
advance from

```text
|<B_dq_d,g_d>|>=constant>0                           (9.1)
```

to role-factorized fair-cube quadratics with response tending to one and
vanishing modulus defect.  The majority stress proves that positivity,
proper-product role marginals, one-channel contraction, two literal
transverse selected-face axes, and a positive complete-injective response
do not force that upgrade.  The remaining bridge must use the full
origin-generated address hierarchy, including the faces which the stress
fails and the off-diagonal one-`T` provenance which it does not possess.

No stronger conclusion should be registered.

---

## 10. Independent reproducibility

The companion hostile checker is

```text
verify_audit_r710_moving_response_coercivity.py
```

It independently:

* constructs the small mask and its Gram matrix rather than importing the
  primary formulas;
* tests explicit vectors in all three Johnson modules, numerical
  multiplicities, the trace, and the nuclear limit;
* verifies the physical SVD orientation on a random contraction;
* exhausts majority coefficients, flat moments, every strict role marginal,
  selected row/column faces, and the exact cross-pair leakage;
* counts oriented injective cross histories;
* exhibits the old `r=6` all-two counterexample and tests the repaired
  actual-word argument; and
* checks the all-coordinate rectangle decay bound.

All tests pass.
