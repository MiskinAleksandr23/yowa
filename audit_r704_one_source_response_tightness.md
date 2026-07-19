# Independent hostile audit of R-704

Frozen primary artifacts:

```text
one_source_response_tightness_r704.md
SHA-256 bc8a2248d905016f87965eb19ddc94023a0a266aea131fd8170c52f8e93c53cc

verify_r704_one_source_response_tightness.py
SHA-256 a28c5a897892d74e9e58b21ab23fe8f56de4df58c147a88b78b84382eb498342
```

The frozen manifest also pins `fixed_response_spine_r699.md`, its checker,
and `zero_face_channel_layers_r151.md`; all five hashes pass.

## Verdict: ACCEPT as a frontier/no-shortcut result

The response normalization, constant-letter loss, fixed-source majority
tower, factor channels, pair-response calculation, payload escape, face
leakage, and Bernoulli origin firewall are correct.  R-704 really constructs
one standard Bernoulli source and one infinite stationary mixing
proper-product joining in which every stage track coexists.  It does not
construct an off-diagonal graph cluster of that source, and it does not
claim to do so.

Two wording restrictions are mandatory when registering the result.

1. Formula `||Theta_d||_TV=O(N_d)` is the best bound supplied by the
   one-matrix Hilbert--Schmidt estimate.  It does **not** prove that the
   actual physical response charges of a one-`T` hierarchy have divergent
   variation.  The valid conclusion is that no uniform variation bound is
   presently derived from that estimate; such a bound remains a possible
   origin-sensitive theorem.
2. No single stress in R-704 satisfies simultaneously the full literal
   address-face/one-row graph origin and a nonzero escaping complete
   injective mask.  The majority tower has the mask but only track-factor
   projectivity; R-151 has the literal hierarchy and escaping channel
   vectors but not the complete mask.  Thus “the current axioms do not
   imply tightness” may not be read as a model-theoretic counterexample to
   the full physical axioms.  The primary's Sections 6--8 correctly retain
   this firewall.

Likewise, the scalar cell payload `h(x)=x` is fixed throughout.  What
escapes is its addressed track and the collective majority/flat direction.
R-704 refutes automatic localization to a fixed **finite addressed-payload
algebra**, not the existence of a fixed scalar formula.

With those readings, the primary verdict is exact and should be accepted.

---

## 1. Response charge and normalization

Let `N=N_d`, `M=binom(N,2)`, and let

```text
c(e_0,...,e_(r-1))
```

be the entries of the pair compression.  An injective oriented history has
`2r` distinct vertices and determines an ordered tuple of unordered role
edges.  Conversely, every vertex-disjoint ordered edge tuple has exactly
`2^r` occurrence orientations.  Therefore the signed atom assignment

```text
Theta_d({phi})=N^(-r)c(e(phi))                              (1.1)
```

has total

```text
Theta_d(total)=N^(-r)sum_(phi injective)c(e(phi))=D_d.       (1.2)
```

No factor `2^r`, `r!`, or second power of `N^r` is missing: the orientation
factor is already in the history sum.  The independent checker enumerates
all `(7)_6` histories for `r=3`, verifies eight lifts per disjoint edge
tuple, and reproduces both signed total and total variation exactly.

If a finite state decomposition splits `c` into finitely many summands,
adding the state to the atom preserves (1.2).  A uniform history law or an
energy law is not the same signed charge and does not preserve (1.2)
without a separate inequality.

### 1.1 What the Hilbert--Schmidt estimate does and does not prove

For a contraction from an `M`-dimensional domain,

```text
sum_(e_0,...,e_(r-1))|c(e_0,...,e_(r-1))|^2<=M.              (1.3)
```

There are at most `N^(2r)` histories, and each edge tuple has at most
`2^r` oriented lifts.  Hence

```text
||Theta_d||_TV
 <=N^(-r) sqrt(N^(2r))
             sqrt(2^r sum_e |c(e)|^2)
 <=sqrt(2^r M)
 <=2^((r-1)/2)N.                                           (1.4)
```

The constants in the primary are correct.  But (1.4) is a diverging upper
bound, not a lower bound on the variation of the physical charge.  It shows
that Hilbert--Schmidt control alone fails to furnish the uniform bound
needed for signed-measure compactness.  It does not exclude an additional
positive, all-cut, or graph-origin estimate which improves (1.4) on the
actual coefficient tables.

The majority example has only order-one selected squared energy against an
available order-`N^2` budget.  Normalizing by that budget loses the response.
Normalizing instead by the actual selected energy makes a probability but
still discards the signed linear pairing.  Either way, a squared-coefficient
law cannot replace (1.1) formally.

---

## 2. Exact constant-letter descent and nonprojectivity

Let `psi:O->W_d` be injective.  For each new letter `a in [r]`, the
constant extension

```text
phi_a(o)=(a,psi(o))                                         (2.1)
```

is injective.  A literal common face has the lower-depth law, so the
corresponding fixed pair-character moment satisfies

```text
c_(d+1)(e(phi_a))=c_d(e(psi)).                              (2.2)
```

Since `N_(d+1)=rN_d`, summing the `r` constant extensions gives

```text
r(rN_d)^(-r)c_d(e(psi))
 =r^(1-r)N_d^(-r)c_d(e(psi)).                               (2.3)
```

Thus `r^(1-r)` is exact.  It is the mass of the constant-new-letter sector,
not conservation of the whole charge.

Deleting a nonconstant new letter can identify occurrence words.  For
example, the distinct words `(0,w)` and `(1,w)` both become `w`.  The
independent checker embeds this collision in a complete injective six-word
history.  If truncation happens to remain injective, the original moment
still joins several distinct newest faces; single-face projectivity does
not identify it with one lower-depth cochannel entry.  Consequently the
primary correctly says that no projective pushforward of the response
charge is currently available.  It does not claim that a future
origin-specific charge map is impossible.

---

## 3. One standard source and one infinite joining

For each track `d`, `A_d={+-1}^{W_d}` is finite.  Therefore

```text
mathcal A=product_(d>=d_0)A_d                              (3.1)
```

is a countable product of finite standard Borel probability spaces and is
itself standard.  So is

```text
X=mathcal A^Z.                                             (3.2)
```

With product measure and the time shift, `(X,mu,S)` is one Bernoulli,
hence mixing, system.

At track `d` and one time, put

```text
d lambda_d/d mu_d^r=1+product_(i<r)A_i^(d).                (3.3)
```

Each `A_i^(d)` is a centered sign, so the density is zero or two and has
mean one.  Integrating any omitted role kills the interaction; every proper
role marginal is the fair product.  On the support,

```text
A_0^(d)=product_(i>0)A_i^(d).                              (3.4)
```

Now take the countable product of these one-time track laws over all tracks
and all times.  Countable product existence gives one law `Lambda` on
`X^r`.  Each role marginal is exactly `mu`, and every proper family of roles
has law `mu` to the corresponding tensor power.  The time slices are iid
with one-slice law `product_d lambda_d`, so the diagonal shift on
`(X^r,Lambda)` is Bernoulli and mixing.  Countable intersection also makes
(3.4) hold simultaneously on every track and time.

Thus “one source” and “one joining” are literal here, not shorthand for a
stagewise sequence or a nonstandard inverse limit.

---

## 4. Exact factor projectivity and both channel identities

Retain tracks `d_0,...,k`.  Independence across tracks gives

```text
Lambda_<=k=Lambda_<k tensor lambda_k^(tensor Z),             (4.1)
```

under the natural track regrouping.  Dropping track `k` is equivariant and
pushes (4.1) exactly to `Lambda_<k`.

The target conditional kernel factors into its old- and new-track kernels.
For an old-track target function `f`, summing the new target conditional
law gives one, hence

```text
C_k J_k f=J_k^(tensor(r-1))C_(k-1)f.                        (4.2)
```

For an old-track remote function, summing the new remote conditional law
given the target also gives one, hence

```text
C_k^*J_k^(tensor(r-1))g=J_kC_(k-1)^*g.                      (4.3)
```

The second identity is not being inferred merely by compressing the first;
it follows from the actual product kernel.  The independent checker builds
the exact `r=3`, one-bit-per-block law, forms both forward and reverse
conditional tables, takes their two-track product, and verifies (4.2)--(4.3)
pointwise for every target and remote state.

These are exact payload-track factor identities.  They are not the literal
coordinate-face identities of the ordered grids `[r]^d`.

---

## 5. Hard line, pair budget, and injective response

For odd `L`, the first majority coefficient is

```text
a_L=2^(-(L-1))binom(L-1,(L-1)/2),
b_L=L a_L^2<=1,
b_L->2/pi.                                                (5.1)
```

For disjoint majority blocks `U,V` and
`A=M_U M_V`, independence gives

```text
E[A X_uX_v]=a_L^2                     (u in U,v in V),       (5.2)
```

and every other pair coefficient vanishes.  Under (3.3), the `r`-role
cross-edge coefficient is `a_L^(2r)`.  The target-pair by remote-pair-tuple
matrix is constant on dimensions

```text
L^2 by (L^2)^(r-1),                                      (5.3)
```

so it is rank one with sole nonzero singular value

```text
a_L^(2r)sqrt((L^2)^r)=(L a_L^2)^r=b_L^r<=1.               (5.4)
```

The density is symmetric in the original roles, so the same calculation
holds when any one original role is selected as target.  This is not a
claim about arbitrary occurrence rematricizations.

For `U,V subset W_d`, each of size `L_d`, a complete injective history on
cross edges requires separately distinct `U` endpoints and separately
distinct `V` endpoints.  There are

```text
2^r(L_d)_r^2                                             (5.5)
```

oriented histories.  Hence

```text
D_d
 =N_d^(-r)2^r(L_d)_r^2a_(L_d)^(2r)
 =(2L_d/N_d)^r b_(L_d)^r[(L_d)_r/L_d^r]^2
 ->(2/pi)^r.                                             (5.6)
```

The rewrite, the eventual lower bound `2^(-(2r+2))`, and positivity of all
contributing terms are correct.  The independent checker rederives the
majority coefficient and exact rewrite for `r=3,...,7`.

---

## 6. What payload escapes

At time zero on track `d`, define

```text
v_d=L_d^(-1)sum_(u in U_d,v in V_d)X_(d,u)X_(d,v).           (6.1)
```

There are `L_d^2` orthonormal pair characters, so `||v_d||_2=1`.  Both
`A^(d)` and `v_d` are centered.  Distinct tracks are independent, hence
each of the sequences

```text
(A^(d))_d,       (v_d)_d                                  (6.2)
```

is orthonormal in the one common marginal Hilbert space.  The corresponding
remote hard products are orthonormal as well.

Conditional expectation to any fixed finite set of tracks kills every
later centered direction exactly.  Every fixed finite-rank projection also
kills the sequence asymptotically by compactness/Bessel.  Normalized
response atoms all carry the current track tag, so their mass on any fixed
finite track exhaustion is eventually zero.  The finitely additive escape
description is therefore correct.

The scalar one-cell observable is nevertheless always the same fair sign
`h(x)=x`.  R-704 has not shown that every fixed infinite addressed algebra
misses the response, nor that the abstract scalar payload formula changes.
It shows escape from every fixed finite addressed-track algebra and from
every fixed finite-rank payload compression.  Section 5 of the primary
states exactly this qualification, and it must accompany any use of the
phrase “fixed payload.”

The physical target cut does not move: role zero may be fixed for all `d`.

---

## 7. Majority face leakage

For `u in U`, `v in V`, symmetry and the majority coefficient give

```text
E[M_U|X_u]=a_LX_u,
E[M_V|X_v]=a_LX_v,
E[A|X_u,X_v]=a_L^2X_uX_v.                              (7.1)
```

Thus any retained face containing such a cross edge in each role has the
nonzero Fourier coefficient

```text
a_L^(2r)product_(i<r)X_(i,u_i)X_(i,v_i).                  (7.2)
```

The independent checker verifies (7.1) exactly for `L=1,3,5`.  The blocks
in the compiler are freely chosen and can plainly be chosen so that an
internal coordinate face contains one word of each color.  More basically,
(7.1) says that whenever a retained physical face contains a cross edge,
the interaction leaks to that face; it is not a face-invisible layer.

Therefore dropping an independent payload track cannot be relabeled as a
literal address-coordinate face of an ordered hierarchy.  The primary
correctly says that a recursive completion of all leaked coefficients is
not constructed; it does not claim such a completion is impossible.

---

## 8. Invariant joining versus separated graph cluster

Let bounded cylinder readers depend on a fixed temporal window.  If

```text
min_(i!=j)|p_i(m)-p_j(m)|->infinity,                         (8.1)
```

then, after a harmless common translation, their shifted windows are
pairwise disjoint for all large `m`.  Bernoulli temporal coordinates are
independent even for negative or interlaced shifts.  Hence the off-diagonal
graph joining of the marginal Bernoulli source converges to `mu^r` on
cylinders, and then on all bounded tests by density.

Under `Lambda`, however,

```text
E_Lambda product_(i<r)A_i^(d)=1,                            (8.2)
```

while under `mu^r` it is zero.  Thus `Lambda` cannot be a separated-powers
cluster of `S`.  Being an invariant mixing joining **of** a mixing system is
strictly weaker than being generated **from** one row of powers of that
system.  This firewall is exact and handles arbitrary signed rows.

---

## 9. R-151 and the “current axioms” boundary

R-151 does work in the genuine one-row ordered hierarchy.  Its literal
forward/adjoint face identities are exact, and it constructs orthonormal
new martingale-layer vectors `e_d` and moving remote witnesses `v_d` with

```text
<C_infty e_d,v_d>=rho!=0,
<C_infty e_d,v_k>=0             for d!=k.                    (9.1)
```

This proves noncompactness of the full channel and shows that graph origin
plus face reduction do not make every channel vector tight.  It does not
show that the particular complete injective response (5.6) escapes; R-151's
vectors are single-cell layer witnesses.

Conversely, the majority tower has the complete response and exact factor
channels, but lacks literal address-face projectivity and graph-cluster
origin.  The two examples cannot be spliced into one countermodel without
proving precisely the recursive completion/origin step which is missing.

Accordingly, the valid conclusion is:

```text
generic separability, mixing, factor projectivity, positivity, and
one-matrix boundedness do not constitute a compactness proof; the full
one-row complete-mask localization remains open.                            (9.2)
```

The stronger assertion that all registered physical axioms jointly admit
a counterexample to localization is not proved and must not be attributed
to R-704.  The primary's final frontier statement and origin firewall are
consistent with this restriction; the phrase “current axioms” should be
read only in the limited sense (9.2).

---

## 10. Final classification

**ACCEPT** the following R-704 package:

```text
* exact response charge and r^(1-r) constant-sector descent;
* no projective response charge from face laws alone;
* no uniform TV estimate from the registered HS budget alone;
* one standard Bernoulli source and one stationary mixing infinite joining;
* exact finite-track factor projectivity and both conditional channels;
* hard majority lines, rank-one pair budgets, and complete response
  tending to (2/pi)^r;
* escape from every fixed finite addressed-track algebra at one fixed cut;
* nonzero majority face leakage;
* failure of the joining to be a separated graph cluster;
* R-151 noncompactness only at its stated general-channel scope.           (10.1)
```

Do **not** register:

```text
the actual one-T response charges are proved to have divergent TV;
one model refutes tightness under all full physical axioms;
track-factor projectivity is literal address-face projectivity;
Lambda is an off-diagonal cluster of the Bernoulli source;
the scalar payload h(x)=x moves;
R-151 already treats the complete injective mask.                           (10.2)
```

The algebraic compiler is valid for `r>=3`; its intended registered
physical pair/rematching application remains in the previously established
range `r>=5`.
