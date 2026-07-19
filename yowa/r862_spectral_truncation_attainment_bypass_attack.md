# R-862: bounded channel polynomials bypass the kernel and approximate-null spectrum without preserving phase at the norm-one edge

## 0. Verdict

**UNIFORM LOW-OUTPUT REMOVAL / FIXED-PHASE BOUNDED POLYNOMIAL
REGULARIZATION / EXACT HIGH-POWER SATURATION / STRICT-SCALAR PHASE-ESCAPE
FIREWALL / VISIBLE-STRICT GRAPH RELEASE OPEN.**

Starting only from the bounded pure-top leaf family supplied by C1, use
the independently algebraic Gram/path mechanism of R-859
Sections 3--4; in particular, no Moore--Penrose continuity or simultaneous-
span formula from its Section 5 is imported.  On the remote pure-top
Hilbert space put

```text
S=Q^*Q,                 0<=S<=I,
h_(d,x)=the original bounded pure-top leaf,             (0.1)

K_d=sum_xw_(d,x)|h_(d,x)><h_(d,x)|,
Tr K_d=sum_xw_(d,x)||h_(d,x)||_2^2<=M.                 (0.2)
```

The actual leaf is `c_(d,x)+h_(d,x)`, with `|c_(d,x)|<=C_0`, and the
fixed bounded centered mark `m` sees the linear/quadratic response

```text
Y(c,h)=2Re(conjugate(c)Qh)+Center(|Qh|^2).             (0.3)
```

After one phase choice assume

```text
sum_xw_(d,x) Re<m,Y(c_(d,x),h_(d,x))> >=delta>0.      (0.4)
```

No response-minimality, kernel projection or fixed-payload interpolation
is assumed.  R-862 obtains a real, but incomplete, bypass of C2 and of the
approximate-kernel part of C3 on the marked route.

1. For the hard spectral split

   ```text
   h=h^low+h^high,
   h^low=1_([0,eta))(S)h,     h^high=1_[eta,1](S)h,   (0.5)
   ```

   the average low output energy is at most `eta M`.  Replacing every
   leaf by `c+h^high` changes the marked barycenter by

   ```text
   O_(C_0,m,M)(sqrt(eta)+eta).                         (0.6)
   ```

   Hence one fixed sufficiently small `eta` preserves at least half of
   the marked phase.  This proves that the exact kernel and approximate-
   null **outputs** cannot be the sole carrier of (0.4).
2. The hard projection in (0.5) need not preserve `L-infinity`.  There is
   an exact bounded replacement.  For fixed `N>=1`, put

   ```text
   p_N(t)=1-(1-t)^N,
   r_(N,d,x)=p_N(S)h_(d,x).                            (0.7)
   ```

   Since `S` is Markov and preserves the pure top,

   ```text
   ||r_(N,d,x)||_infinity<=(2^N-1)||h_(d,x)||_infinity. (0.8)
   ```

   Uniformly in depth,

   ```text
   sum_xw_x||Q(h_x-r_(N,x))||_2^2
    =int t(1-t)^(2N)dtilde(nu)_d(t)
    <=M/(2N+1).                                        (0.9)
   ```

   Therefore the marked response of the bounded pure-top leaves
   `c+r_N` differs from (0.4) by `O(N^(-1/2))`.  One fixed large `N`
   preserves a nonzero phase at every later depth.
3. The filtered average defect is

   ```text
   Delta_(N,d)
    =int(1-t)p_N(t)^2dtilde(nu)_d(t).                  (0.10)
   ```

   Its approximate-null part obeys

   ```text
   int_[0,eta)(1-t)p_N(t)^2dtilde(nu)_d(t)
    <=N^2 eta^2M.                                      (0.11)
   ```

   Its near-one part is at most `epsilon M`.  Thus any positive residual
   after the phase-preserving fixed filter lies on a visible strict band
   `eta<=t<=1-epsilon`.  Since `p_N(0)=0`, R-862 genuinely removes both the
   exact-kernel and near-kernel alternatives from the analytic marked
   branch.
4. The retained modes do **not** automatically satisfy R-817 saturation.
   A visible strict band may keep (0.10) bounded away from zero.  High
   powers provide the complementary exact fact:

   ```text
   g_(k,d,x)=S^k h_(d,x),

   sum_xw_x <g_(k,x),(I-S)g_(k,x)>
     =int(1-t)t^(2k)dtilde(nu)_d(t)<=M/(2k+1).         (0.12)
   ```

   The `g_k` remain uniformly bounded and pure top.  Consequently, if a
   fixed marked linear or quadratic phase survived along any
   `k_d->infinity`, R-817 would give a nonzero attained equality.  The
   original phase gives no such survival.
5. The scalar strict channel `S=rho^2I`, `0<rho<1`, is exact.  The filters

   ```text
   p_N(S)h=[1-(1-rho^2)^N]h                            (0.13)
   ```

   preserve the marked phase as `N->infinity` but preserve a positive
   norm defect.  The saturating high powers `S^kh=rho^(2k)h` make both the
   absolute defect and every fixed marked response tend to zero.  Thus no
   interpolation between (0.7) and (0.12) forces a marked approximate
   equality from persistence at `k=0`.

The filtered modes are fully legal for the **abstract** R-817 theorem:
they are bounded, pure top and have fixed output marks.  They do not have
to be literal graph pullbacks for that implication.  The negative branch
also does not require such a pullback, but one distinction is essential.
The global spectral measure used here is

```text
tilde(nu)_d(B)=Tr[K_d 1_B(S)].                        (0.14)
```

It is not the finite-compression measure of R-859 on
`S_d=P_(E_d)S|_(E_d)`.  The latter has the same first moment but generally
different higher moments.  Therefore paths on the unexpanded empirical
leaf space do not by themselves recover (0.9)--(0.12).

There is a legal repair which does **not** construct a graph representative
of `p_N(S)h`.  Enlarge `E_d=ran K_d` by a finite bounded finite-projective
top catalogue `F_(d,R)` from a fixed dense algebra and let

```text
S_(d,R)=P_(F_(d,R))S|_(F_(d,R)).                     (0.15)
```

As `R->infinity`, after `d` and the polynomial are frozen,
`S_(d,R)^j ->S^j` strongly for every fixed `j`.  Thus every fixed-degree
moment against `K_d`, including the polynomial defect in (0.10), is the
limit of finite-compression path moments.  Freeze a required approximation
accuracy and `R` next, and only then choose all graph rows.  The added
functions are auxiliary probes; the bad leaf payload, its mark and its
endpoints are unchanged.  No product-`L2` representative is ever evaluated
on a singular diagonal.

Consequently the alleged polynomial-payload gate is not intrinsic to this
dichotomy.  Literal pointwise graph multiplicativity for `p_N(S)h` would
indeed require a new domain theorem, but neither the R-817 positive branch
nor continuous-polynomial detection of the negative branch uses it.

The sharpened residual is therefore

### `G_visible-strict-graph-decoherence-release`

For one fixed large `N`, use the finite-degree multirow words on the legal
expanded catalogues above to show that the visible-band contribution to
(0.10) vanishes, while keeping the phase preserved by (0.9).  Equivalently,
transfer a fixed nonzero phase from `p_N(S)h` to a sequence `S^(k_d)h`
with `k_d->infinity`.  The scalar strict firewall proves that marks and
Markov structure alone cannot do this; the missing
input is a graph-origin **decoherence/cancellation** statement for the
visible strict path sector, not a polynomial-domain lift.

R-862 therefore bypasses C2 kernel removal and approximate-null escape on
the marked route, conditional only on the C1 bounded leaf family, but not
the visible diffuse strict sector.  It proves neither C3, attainment, a
graph counterexample, nor the universal multiple-mixing theorem.

---

## 1. Hard low-spectrum removal preserves the marked phase

For one leaf abbreviate

```text
l=1_([0,eta))(S)h,       g=1_[eta,1](S)h,
e=Ql,                    r=Qg.                          (1.1)
```

The two input pieces are orthogonal.  Their outputs are orthogonal as
well, because

```text
<Ql,Qg>=<l,Sg>=0.                                      (1.2)
```

Let the global empirical spectral measure be

```text
tilde(nu)_d(B)=Tr[K_d1_B(S)].                          (1.3)
```

Then

```text
sum_xw_x||e_x||_2^2
 =int_[0,eta)t dtilde(nu)_d(t)<=eta M,                (1.4)

sum_xw_x||r_x||_2^2<=M.                              (1.5)
```

Against the centered mark, the change in (0.3) is

```text
2Re(conjugate(c)e)
+Center(2Re(conjugate(r)e)+|e|^2).                    (1.6)
```

Centering disappears when paired with `m`.  Cauchy--Schwarz first inside
each leaf and then over the leaf weights gives

```text
|sum_xw_x <m,Y(c_x,h_x)-Y(c_x,g_x)>|

 <=2C_0||m||_2 sqrt(eta M)
   +2||m||_infinity M sqrt(eta)
   +||m||_infinity eta M.                             (1.7)
```

This proves (0.6).  Choose `eta` once so that the right side is below
`delta/2`; no limit exchange with depth is involved.

The atom at `t=0` costs exactly zero in (1.4): it may have arbitrary input
mass, but it has no output and hence cannot carry the marked response.
Thus this step does not require first replacing `h` by
`1_(0,1](S)h`.

The high modes obey

```text
||Qg||_2^2>=eta||g||_2^2.                             (1.8)
```

Thus they have a uniform response inverse.  But their defect is only

```text
<g,(I-S)g>=int_[eta,1](1-t)dtilde(nu)_h(t),          (1.9)
```

which need not tend to zero.  Also an orthogonal spectral projection on
`L2` need not be bounded on `L-infinity`; the hard cutoff is not yet an
R-817 quadratic-lift catalogue.

---

## 2. A bounded phase-preserving regularizer

Both `Q` and `Q^*` are Markov operators for the invariant joining.  Hence
`S=Q^*Q` is a positive unital contraction on every `L^p`, including
`L-infinity`, and it preserves the pure-top space.  The latter follows
also directly: `Q` kills every centered proper remote sector, so `Q^*` of
a centered source function is orthogonal to all proper sectors.

Expand

```text
p_N(S)=I-(I-S)^N
      =sum_(j=1)^N (-1)^(j+1)binom(N,j)S^j.           (2.1)
```

The sum of the absolute coefficients is `2^N-1`, proving (0.8).  For fixed
`N` this is one uniform bound over all depths and leaves.

Since `1-p_N(t)=(1-t)^N`,

```text
sum_xw_x||Q(h_x-p_N(S)h_x)||_2^2
 =Tr[K_d S(I-S)^(2N)]
 =int t(1-t)^(2N)dtilde(nu)_d(t).                     (2.2)
```

The maximum of `t(1-t)^(2N)` occurs at `t=1/(2N+1)` and equals

```text
(1/(2N+1))(2N/(2N+1))^(2N)<=1/(2N+1).               (2.3)
```

Equations (2.2)--(2.3) prove (0.9).

Let `a_N=M/(2N+1)`.  Repeat the calculation of Section 1 with the output
error

```text
e_(N,x)=Q[h_x-p_N(S)h_x].                             (2.4)
```

The retained output has average squared norm at most `M`.  Therefore

```text
|sum_xw_x<m,Y(c_x,h_x)-Y(c_x,p_N(S)h_x)>|

 <=2C_0||m||_2 sqrt(a_N)
   +2||m||_infinity sqrt(Ma_N)
   +||m||_infinity a_N.                               (2.5)
```

This tends to zero uniformly in `d`.  Choose one finite `N` so that (2.5)
is below `delta/2`.  The filtered family is now bounded, pure top and
phase persistent.

---

## 3. The regularizer eliminates the kernel and approximate-null defect

Because `p_N(S)` commutes with `S`, its average defect is exactly

```text
Delta_(N,d)
 =Tr[K_dp_N(S)(I-S)p_N(S)]
 =int(1-t)p_N(t)^2dtilde(nu)_d(t).                     (3.1)
```

Bernoulli's inequality gives

```text
0<=p_N(t)=1-(1-t)^N<=Nt.                              (3.2)
```

Hence

```text
int_[0,eta)(1-t)p_N(t)^2dtilde(nu)_d(t)
 <=N^2eta^2tilde(nu)_d((0,eta))
 <=N^2eta^2M.                                         (3.3)
```

Also `0<=p_N<=1`, so

```text
int_(1-epsilon,1](1-t)p_N(t)^2dtilde(nu)_d(t)
 <=epsilon M.                                         (3.4)
```

Suppose along a depth subsequence `Delta_(N,d)>=gamma>0`.  First choose
`eta` with `N^2eta^2M<gamma/4`, then `epsilon` with
`epsilon M<gamma/4`.  Equations (3.3)--(3.4) give

```text
int_[eta,1-epsilon](1-t)p_N(t)^2dtilde(nu)_d(t)
 >=gamma/2.                                            (3.5)
```

Because `p_N(0)=0`, the exact kernel contributes zero before any
response-minimal projection is chosen.  Thus every failure of saturation
after the fixed phase-preserving filter
has a uniformly visible strict-band certificate.  This is the exact gain
over the unfiltered C2/C3 split.

It is not R-817 saturation.  On `[eta,1-epsilon]`, the integrand in (3.5)
is bounded away from zero rather than becoming small.

---

## 4. High powers saturate but can lose every fixed mark

For

```text
g_(k,x)=S^kh_x,                                        (4.1)
```

Markov contractivity and top invariance give

```text
||g_(k,x)||_infinity<=||h_x||_infinity.               (4.2)
```

Their average defect is

```text
Delta^power_(k,d)
 =Tr[K_dS^(2k)(I-S)]
 =int(1-t)t^(2k)dtilde(nu)_d(t).                       (4.3)
```

The maximum occurs at `t=2k/(2k+1)`, so

```text
Delta^power_(k,d)
 <=M/(2k+1)(2k/(2k+1))^(2k)
 <=M/(2k+1).                                           (4.4)
```

Choose any `k_d->infinity`.  Then (4.4), uniformly bounded pure-top modes,
and a fixed marked phase on their linear outputs would satisfy R-817
Lemma 1.1.  If the phase lies in the quadratic term, R-817's square-to-top
lift applies because (4.2) supplies the required `L-infinity` bound.  Thus

### Proposition 4.1 (high-power marked bypass)

If some `k_d->infinity` retains a nonzero fixed marked linear or quadratic
response on the averaged `S^(k_d)h_(d,x)` leaves, then `Q` has a nonzero
attained pure-top equality vector.

The premise is new.  A phase at power zero need not survive any unbounded
power sequence.

The two filters have opposite purposes:

```text
p_N(t) ->1 for every t>0:     preserves all output-visible phase,
                              but retains strict defect;

t^k ->0 for every t<1:        gives absolute saturation,
                              but may erase the phase.          (4.5)
```

No positivity or averaging identity transfers a mark between these two
limits.

---

## 5. Exact scalar-strict phase-escape firewall

Take one response-minimal direction with

```text
Sh=rho^2h,                 0<rho<1.                  (5.1)
```

The finite proper-independent parity law

```text
P(X=x,A_1=a_1,...,A_s=a_s)
 =2^(-(s+1))[1+rho x product_i a_i]                  (5.2)
```

realizes this direction with `H=product_iA_i`, `QH=rho X`.  The bounded
leaf `1+H` has fixed marked centered-square response `2rho X` and defect
`1-rho^2`.

For the phase-preserving regularizer,

```text
p_N(S)H=[1-(1-rho^2)^N]H.                            (5.3)
```

Its marked response tends to `2rho X`, while its defect tends to
`1-rho^2`.  For the saturating powers,

```text
S^kH=rho^(2k)H,                                      (5.4)
```

the defect is `(1-rho^2)rho^(4k)` but the marked linear response is
`2rho^(2k+1)X`; both vanish.  Normalizing (5.4) restores the phase and
restores the original relative defect.

The iid-time lift of (5.2) is a positive-entropy mixing same-marginal
proper-independent joining, not a zero-entropy scalar-power graph cluster.
It is nevertheless an exact firewall to every inference in Sections 1--4
which uses only the channel, mark and spectral filters.

---

## 6. Exact graph and catalogue legality audit

### 6.1 The positive branch needs no graph representative

R-817 is a Hilbert/conditional-expectation theorem.  Its input modes need
only be uniformly bounded pure-top functions.  Equations (0.8) and (4.2)
provide exactly that.  Therefore neither `p_N(S)h` nor `S^kh` needs to be a
literal finite graph pullback once its marked response and vanishing
average defect have been proved.  In particular,

```text
Delta_(N,d)->0
 + the phase retained in (2.5)
 ->a nonzero attained pure-top equality by R-817.     (6.1)
```

This branch is legal for the original C1 leaves and never invokes a kernel
projection.

### 6.2 The unexpanded compression is not the global operator

Let `E_d=ran K_d`.  Paths using only this leaf space converge to powers of

```text
S_d=P_(E_d)S|_(E_d),                                  (6.2)
```

not to powers of the global `S`.  Although
`Tr(K_dS_d)=Tr(K_dS)`, higher moments can differ.  Hence one must not claim
that the unexpanded R-859 catalogue already computes
`Tr[K_dq(S)]` for an arbitrary polynomial `q`.  This is exactly where the
global measure `tilde(nu)_d` differs from the compression measure.

### 6.3 Finite bounded-projective exhaustion recovers every fixed moment

Fix a dense sequence in the pure-top space consisting of bounded
finite-projective functions on which graph substitution is literal.  For
fixed `d`, let `F_(d,R)` contain `E_d` and the first `R` such probes, let
`P_(d,R)` be its orthogonal projection, and put

```text
S_(d,R)=P_(d,R)S|_(F_(d,R)).                          (6.3)
```

The spaces exhaust the pure-top Hilbert space, so `P_(d,R)->I` strongly.
Because `S` preserves that space and all operators are contractions,

```text
S_(d,R)^j h ->S^jh       for h in E_d                (6.4)
```

for every fixed `j`; induction on `j` proves the assertion.  Since `K_d`
has finite rank, for every fixed polynomial `q`,

```text
Tr[K_dq(S_(d,R))] ->Tr[K_dq(S)].                     (6.5)
```

After `F_(d,R)` is frozen, the all-range/mixed-range projection paths of
R-859 Sections 3--4 compute every power of its finite compression.  Thus
(6.5) realizes all polynomials in (2.2), (3.1) and (4.3) as limits of legal
finite multirow paths.  This argument uses only the Gram/path algebra; it
does not use the Moore--Penrose/simultaneous-span formulas of R-859
Section 5.

A continuous visible-band detector is equally legal.  Choose a continuous
bump `b` which is one on `[eta,1-epsilon]` and vanishes near `0` and `1`.
Then `b(t)=t a(t)` for a continuous `a`, and Weierstrass approximation of
`a` uniformly turns `b` into polynomials with zero constant term.  Their
moments are finite linear combinations of the path powers.  Alternatively,
the filtered defect itself uses the exact polynomial

```text
q_N(t)=(1-t)[1-(1-t)^N]^2.                           (6.6)
```

### 6.4 Quantifier order and the actual remaining gate

The legal order is:

```text
fix N and a visible-band accuracy;
fix a completed depth d;
choose a finite R making (6.5) accurate;
freeze the bounded finite-projective catalogue F_(d,R);
only then choose its finitely many graph rows triangularly. (6.7)
```

The `L-infinity` bounds of auxiliary probes may depend on `(d,R)` because
the graph rows are chosen afterward.  They do not alter the bad leaves,
their mark, or their endpoints.  At no point is the product-`L2`
equivalence class `p_N(S)h` evaluated on a singular graph diagonal.

Literal pointwise multiplicativity for that class is still unavailable,
but it is not required by either side of the spectral dichotomy.  What is
still missing is a graph-origin theorem forcing the legal visible-band
path certificate to decohere or cancel.  The catalogue exhaustion detects
that certificate; it does not make it vanish.

---

## 7. Final ledger

```text
hard low spectral cutoff
 ->marked response loss O(sqrt(eta));                         PROVED

exact kernel component
 ->zero output cost and removal by p_N(0)=0;                  PROVED

hard high mode
 ->uniform L-infinity / fixed-payload graph leaf;             NOT PROVED

p_N(S)=I-(I-S)^N
 ->bounded pure-top fixed-phase family;                        PROVED

p_N filtered defect near t=0
 ->at most N^2 eta^2 M;                                       PROVED

failure of filtered saturation
 ->positive visible strict-band certificate;                  PROVED

S^k filtered family, k->infinity
 ->uniformly bounded absolute saturation;                      PROVED

original fixed phase
 ->phase on some S^(k_d) family with k_d->infinity;            FALSE
                                                        scalar firewall

R-817 applied once high-power phase is supplied
 ->nonzero attained equality;                                  PROVED

global fixed-degree spectral moments
 ->expanded bounded-projective compression + paths;            PROVED

literal graph multiplicativity for p_N(S)h
 ->not available, but not needed for the dichotomy;             BYPASSED

C2 kernel removal / fixed-payload interpolation on marked route; BYPASSED
visible-strict graph decoherence/cancellation release;          OPEN
C3 saturation / attained equality from current premises;       OPEN
same-one-T graph counterexample;                                NONE
universal multiple mixing theorem;                             OPEN.
```

The exact gain is that neither the exact kernel nor approximate-null escape
is an essential marked obstruction: a bounded fixed polynomial removes
both at arbitrarily small phase cost.  Thus C2 is bypassed on this route
once C1 supplies the bounded marked leaves.  The irreducible obstruction is
now the visible diffuse strict sector, where phase preservation and
spectral saturation point in opposite directions.
