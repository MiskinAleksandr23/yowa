# Independent hostile audit of R-759D graph-homomorphism firewalls

## 0. Verdict

**ACCEPT.**  The representative-level star-homomorphism identity, the
lost-strong-norm formula, exact Bernoulli finite-algebra factorization, the
derived-mark parity firewall, and the fixed-mark moving-decoder firewall are
all correct.  They establish a sharp failure of the soft implication

```text
all fixed graph-algebra identities
 -> uniform response transfer for a test selected from the active row.
```

They do not establish failure for one inherited previsible mark together
with one stable protected payload catalogue on the actual recursive row.
That simultaneous fixed-mark/stable-payload case remains exactly the OPEN
handoff stated in the primary.

Two typing qualifications are important and are already respected by the
primary:

1. before completion, a singular multi-role graph pullback acts on declared
   bounded representatives, not on the whole product-measure `L-infinity`
   quotient; and
2. the proper-subfamily assertion in Firewall I concerns the displayed
   parity sign table.  It is not an assertion about every observable of the
   full arm configurations.

There is one harmless distinction worth recording.  The protected paragraph
in Section 4 proves an unmarked cross coefficient equal to one when both
moving arm decoders pull back to the same fixed parity.  The preceding
single-arm identity is the stated fixed-mark response.  If a genuinely
marked two-arm version is wanted, split one fixed anchor parity into two
disjoint parities and let the two moving decoders pull those factors back;
the marked coefficient is then exactly one.  In either version the payloads
move with the row, so neither reaches `G_match-plane`.

Audited frozen inputs:

```text
0fa9240cd203e425cfad44836f2d71949f056745e50b27d0e65770de02030e53  r759_graph_homomorphism_firewall.md
8c4a60d0abfa7d536530910c06e820f22fa3aa53a1150c0d24d50e41ccc34d15  verify_r759_graph_homomorphism_firewall.py
```

No proof or counterexample for the Rokhlin multiple-mixing problem is
certified by this audit.

---

## 1. Representative typing and Proposition 1.1

For a non-atomic system, the image of

```text
x -> (T^(p_1)x,...,T^(p_r)x),             r>=2,
```

is singular relative to product measure.  Consequently two bounded product
representatives which agree product-almost everywhere can disagree on the
graph.  The indicator of the graph is the extreme example: it is zero in the
product `L-infinity` quotient but pulls back to one.  Thus the primary is
right to state multiplicativity only on chosen representative algebras such
as Bernoulli cylinders.  After a graph joining is completed, disintegration
does define its Markov operator on the appropriate `L2` quotient.

Proposition 1.1 is exact with its stated common-target typing.  If
`U_n:L2(nu)->L2(mu)` is state preserving and isometric and
`U_nF` converges weakly to `KF`, then

```text
||U_nF-KF||_2^2
 =||F||_2^2+||KF||_2^2-2 Re <U_nF,KF>
 ->||F||_2^2-||KF||_2^2.
```

State preservation gives

```text
int [K(|F|^2)-|KF|^2]dmu
 =||F||_2^2-||KF||_2^2.
```

No multiplication of weak limits was used.  In the Bernoulli example,
`U_nf=f circ T^n`, `Kf=0`, and `f^2=1`, so both the limiting squared strong
distance and the integrated Jensen defect are exactly one.

A multi-role pullback from the product-measure space need not be an `L2`
isometry before completion.  The primary does not apply Proposition 1.1
there.  Instead, on a fixed Bernoulli cylinder algebra whose translated
blocks are disjoint, the graph law restricted to that algebra equals the
product law exactly, which supplies the needed finite-algebra norm identity.

---

## 2. Fixed replicas and exact finite-algebra factorization

For a fixed test, separated protected replicas and a same-map diagonal have
different legitimate limits:

```text
separated replicas:  <A_aF,A_bG> -> <KF,KG>;
same map:             conjugate(A_aF)A_aG
                       =A_a(conjugate(F)G)
                       ->K(conjugate(F)G).
```

Their difference is the Jensen covariance.  The Schwarz estimate controls
that covariance only after the two defects are known; it cannot make either
defect small.

For the literal Bernoulli rows, a cylinder supported in `[-R,R]` at graph
time `jn` uses the coordinate interval `[jn-R,jn+R]`.  If `n>2R`, the
anchor interval and all intervals at times `n,...,2tn` are pairwise
disjoint.  Independence of Bernoulli coordinates therefore gives exact
factorization for every bounded function in the declared finite algebras.
Checking all Walsh characters suffices, since they linearly span those
algebras.  The strict inequality is sharp at this level: when `n=2R`,
adjacent blocks share an endpoint coordinate.

Pointwise product and conjugation identities require no separation at all;
separation is used only to identify the restricted graph state with the
product state.  Hence a finite catalogue can pass every star-polynomial and
moment audit with zero error while a later row-dependent decoder lies
outside that catalogue.

---

## 3. Firewall I and the proper-subfamily claim

Let the `2t` separated role signs be independent fair signs
`S_1,...,S_(2t)` and put

```text
m=product_j S_j,
X=product_(j<=t)S_j,
Y=product_(j>t)S_j.
```

Then `m=XY` and therefore

```text
E[mXY]=1.
```

Over `F_2`, the character vectors of
`(m,S_1,...,S_(2t))` have exactly one nonzero linear relation: the sum of
all `2t+1` vectors is zero.  Every proper subset is linearly independent,
so every proper subfamily of this displayed sign table is jointly uniform
and hence has product law.  The primary's checker verifies the equivalent
character statement, and the independent checker enumerates all proper
marginals directly.

Although `m` is one fixed formula on the two completed output arms, its
source pullback uses the newly selected graph coordinates.  It was not held
fixed before the arms were replicated, so Proposition R-757.2.2 does not
make it a previsible marked source.

The uniqueness statement for the unmarked product source is also correct.
If

```text
mu^t tensor mu^t=int theta tensor theta dPi(theta),
```

then for every member `h` of a countable determining algebra,

```text
E_Pi theta(h)=mu^t(h),
E_Pi |theta(h)|^2=|mu^t(h)|^2.
```

Thus `theta(h)=mu^t(h)` almost surely for every such `h`, and
`theta=mu^t` almost surely.  The directing sigma-field `sigma(theta)` is
therefore trivial.  A larger conditional-iid source may itself contain
nonconstant variables, but the arms then have the constant conditional law
`mu^t tensor mu^t` and are independent of those variables.  This is the
precise sense in which every source mark has zero response.  It does not
say that the original anchor sigma-field is literally trivial.

---

## 4. Firewall II and the moving decoder

With distinct fixed coordinates `c_i`, the anchor parity

```text
r=product_i f circ T^(c_i)
```

is fixed, centered, bounded, and previsible.  At row `n`, the role decoder

```text
g_(n,i)=f circ T^(c_i-in)
```

satisfies

```text
g_(n,i)(T^(in)x)=f(T^(c_i)x),
B_nF_n=r,
E[r B_nF_n]=1.
```

Every role factor is centered under the product arm law, so `KF_n=0`.
There is no conflict with fixed-test weak convergence because the target
coordinate `c_i-in` escapes every fixed cylinder window.

As written in the primary's protected addendum, both arm decoders pull back
to `r`, giving the exact unmarked cross coefficient `E[r^2]=1`; it does not
claim that `E[r^3]` is one.  A direct marked two-arm variant is obtained by
choosing two disjoint fixed coordinate sets, writing `r=r_0r_1`, and making
arm zero pull back `r_0` and arm one pull back `r_1`.  Then

```text
E[r (B_n^0F_n^0)(B_n^1F_n^1)]
 =E[(r_0r_1)^2]=1,
```

while both canonical source images vanish.  This variant still chooses
both decoders after the row and therefore supplies no stable protected
payload.

---

## 5. Scope of the surviving OPEN gate

The two firewalls place the moving dependence on opposite sides:

```text
fixed payload + post-arm derived mark;
fixed previsible mark + row-dependent payload/decoder.
```

They prove that exact graph multiplicativity and arbitrarily many fixed
finite-algebra audits do not by themselves provide a uniform moving-test
estimate.  The Cauchy--Schwarz handoff

```text
|<y_d,B_dU_d>-<y_d,K_dU_d>|
 <=||y_d||_2 ||B_dU_d-K_dU_d||_2
```

is valid, but controlling its right-hand side on the actual selected
catalogue is new information.  Proposition 1.1 identifies a fixed-test
defect; it gives no uniform estimate for `U_d` moving with `d`.

Nothing in either firewall treats the simultaneous case in which the mark
is inherited before replication and the relevant polarization stays in a
single declared R-733 protected catalogue throughout the real R-425/R-749
chronology.  The primary therefore correctly ends with

```text
actual inherited previsible mark + stable protected payload
 -> quantitative same-row reader / G_match-plane; OPEN.
```

The Bernoulli rows have product off-diagonal limits and mix of all orders.
They are implication firewalls, not nonproduct graph clusters and not a
dynamical counterexample.
