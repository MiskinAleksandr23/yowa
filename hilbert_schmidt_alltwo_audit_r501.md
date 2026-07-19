# R-501: independent audit of the all-two Hilbert--Schmidt bound and the `HA` support entropy

## 0. Verdict

Fix the R-478 endpoint at

```text
r>=5,                 s=r-1,
W_d=[r]^d,            N_d=r^d,
E_d=binom(W_d,2),     M_d=binom(N_d,2).              (0.1)
```

The Hilbert--Schmidt argument of R-499 is valid.  More precisely:

1. after one unit quadratic payload is inserted in every persistent pair
   block, all scalar coefficients at depth `d` are entries of one
   contraction with `M_d`-dimensional domain, not coefficients selected
   from different chronological limits;
2. the squared-entry budget is therefore at most `M_d`;
3. forgetting the endpoint orientations has exact multiplicity `2^r`;
4. the unrestricted all-two word alphabet has exact size

   ```text
   n_r=(2r)!/2^r,
   ```

   so its depth-`d` word count is `n_r^d`, while the injective subset used
   physically has cardinality only **at most** `n_r^d`;
5. a constant coordinate deletes at any chronological position with exact
   multiplier `a_r=r^(1-r)`; and
6. `beta_r=sqrt(n_r)/r^(r-1)` and `a_r+beta_r` are below one for every
   `r>=5`.

There is one harmless normalization omission in R-499: with
`xi=(h tensor h)/||h||_2^2`, the literal physical sum in its (2.6) has the
fixed factor `||h||_2^(2r)`.  The displayed decay remains correct after
putting this factor into `C_r`, or verbatim when `||h||_2=1`.

The R-485/R-490 diffuse counterfield fails exactly at the one-cochannel
Hilbert--Schmidt budget.  Its normalized Walsh energy can decay while its
**unnormalized matrix-entry mass** exceeds `M_d` exponentially; these are
different ledgers.

Finally, combining R-494's exact monochromatic-`HA` zero with a finite-state
support count does not close the positive-density frontier.  The local
zero reduces transitions immediately outside an all-two letter, but an
exceptional-to-exceptional self-loop still has multiplicity

```text
q_r=r^(2r)-n_r-r>r^(2r-2).                          (0.2)
```

There are injective locally allowed words with an all-two innermost suffix
and `q_r^(d-O(1))` exceptional prefixes.  This is only a support statement:
it does not assert that their physical coefficients are nonzero.  It shows
that R-494 plus support entropy alone cannot improve R-499 to all positive
exceptional densities.

---

## 1. One coefficient array, one contraction

Put

```text
sigma^2=||h||_2^2>0,
xi=(h tensor h)/sigma^2,             ||xi||_2=1.    (1.1)
```

For an unordered persistent edge `e`, R-457 gives the isometry

```text
K_e:H_0 tensor H_0 -> H_d.                           (1.2)
```

The ranges belonging to different unordered edges are orthogonal.  Hence

```text
I_d:ell_2(E_d)->H_d,             I_d delta_e=K_e xi (1.3)
```

is an isometry.  In one fixed target orientation, let

```text
C_d:H_d->H_d^(tensor s)                              (1.4)
```

be the physical cochannel.  It is a conditional-expectation contraction.
The scalar pair compression is the single map

```text
B_d=(I_d^*)^(tensor s) C_d I_d:
       ell_2(E_d)->ell_2(E_d)^(tensor s).             (1.5)
```

Both outer maps in (1.5) have norm one, so `||B_d||<=1`.  Its entries are

```text
c_d(e_0,...,e_s)
 =<C_d K_(e_0)xi,
       K_(e_1)xi tensor ... tensor K_(e_s)xi>.       (1.6)
```

These are the chronological coefficients of the actual depth-`d`
joining.  No row order is changed in (1.5), and no history-dependent
payload is inserted: every history changes only the edge addresses in the
same matrix.

Since the domain in (1.5) has dimension `M_d`, summing the squared column
norms gives the exact audit identity

```text
sum_(e_0,...,e_s)|c_d(e_0,...,e_s)|^2
 =||B_d||_HS^2
 =sum_(e_0)||B_d delta_(e_0)||_2^2
 <=M_d.                                              (1.7)
```

This is stronger than the entrywise bound and uses no compactness in `d`.
It is also the additional physical condition absent from the free-history
counterfield.

The unnormalized payload is `h tensor h=sigma^2 xi`.  Multilinearity in
the `r` roles therefore gives

```text
Gamma_d(e_0,...,e_s)=sigma^(2r)c_d(e_0,...,e_s).     (1.8)
```

Thus the literal physical versions of R-499 (2.6)--(2.8) carry the fixed
factor `sigma^(2r)`.  This changes no exponential base.

---

## 2. Exact all-two and orientation ledgers

Let

```text
O=[r] times {0,1}.                                   (2.1)
```

An all-fiber-two letter `theta:O->[r]` is obtained by ordering the `2r`
occurrences and then forgetting the order inside each of the `r` labeled
fibers.  Hence the exact number of letters is

```text
n_r=(2r)!/(2!)^r=(2r)!/2^r.                         (2.2)
```

A length-`d` letter word determines one map `phi:O->W_d`, coordinate by
coordinate.  Consequently there are exactly `n_r^d` all-two maps before
complete-word injectivity is imposed.  The physical set

```text
A_d={phi:O hookrightarrow W_d: every coordinate is all-two}  (2.3)
```

satisfies

```text
|A_d|<=n_r^d.                                        (2.4)
```

Equality is neither asserted nor needed.  For example `A_1` is empty,
because `2r` occurrences cannot inject into `[r]`, although the one-letter
alphabet still has size `n_r`.

For each role, forgetting which of its two occurrences is the first
endpoint of the unordered edge has two choices.  The `r` choices are
independent.  Endpoint flips preserve complete-word injectivity and every
fiber cardinality.  Thus every unordered disjoint edge tuple in the
all-two class has exactly

```text
2^r                                                     (2.5)
```

oriented lifts.  There is no division by `r!`: the labels of the matching
edges are actual address digits.

With the exact oriented normalization `N_d^(-r)`, Cauchy--Schwarz and
(1.7) now give

```text
|D_d^A|
 <=sigma^(2r)N_d^(-r)|A_d|^(1/2)
       [sum_(phi in A_d)|c_d(e(phi))|^2]^(1/2)
 <=sigma^(2r)N_d^(-r)n_r^(d/2)(2^rM_d)^(1/2)
 <=2^((r-1)/2)sigma^(2r)
       [sqrt(n_r)/r^(r-1)]^d.                       (2.6)
```

The factor `2^r` in the middle line is precisely (2.5), and
`M_d<=N_d^2/2` gives the last line.  This is a signed aggregate estimate;
it assumes neither positivity nor cancellation among individual histories.

---

## 3. Constant coordinates really delete in arbitrary positions

At the finite row stage the monomial attached to a word of address letters
has the form

```text
product_(x in O) h o T^[p_(iota(x))(m_0)
                 +sum_(a=1)^d p_(theta_a(x))(m_a)]. (3.1)
```

If `theta_a` is constant with value `j`, then the summand
`p_j(m_a)` in (3.1) is common to all `2r` factors.  Diagonal
`T`-invariance removes that common translate at the finite stage, before
any of the chronological limits is taken.  This works for every position
`a`; it is not an interchange of two filtered limits.

Deleting a constant coordinate also preserves injectivity in both
directions, because all occurrences had the same deleted digit.  There are
`r` choices for its common label, while its oriented row normalization is
`r^(-r)`.  Its exact multiplier is therefore

```text
a_r=r*r^(-r)=r^(1-r).                                (3.2)
```

If `k` specified positions are all-two and the other `d-k` are constant,
deletion identifies the sum with a depth-`k` all-two sum multiplied by
`a_r^(d-k)`.  Applying (2.6), then the triangle inequality over the
`binom(d,k)` possible positions, yields

```text
|D_d^(C/A)|
 <=2^((r-1)/2)sigma^(2r)
   sum_(k=0)^d binom(d,k)a_r^(d-k)beta_r^k
 =2^((r-1)/2)sigma^(2r)(a_r+beta_r)^d,              (3.3)

beta_r=sqrt(n_r)/r^(r-1).                           (3.4)
```

The depth-zero term is bounded separately if the chosen convention does
not define its pair cochannel.  It changes only the fixed leading constant.

---

## 4. The exponential base is strictly below one

At the least order,

```text
n_5=113400,
beta_5=sqrt(113400)/625<0.539,
a_5=1/625<0.002.                                    (4.1)
```

Direct cancellation of factorials gives

```text
beta_(r+1)/beta_r
 =sqrt((2r+1)/(r+1)) (r/(r+1))^(r-1).               (4.2)
```

For `r>=5` the first factor is below `sqrt(2)` and the second is at most
`(5/6)^4`; hence the ratio is below one.  Also `a_r` decreases.  Therefore

```text
beta_r<1,
a_r+beta_r<=a_5+beta_5<0.541<1.                     (4.3)
```

In particular

```text
n_r<r^(2r-2),
n_r+r<r^(2r-2)                                      (4.4)
```

for every `r>=5`; the second inequality follows already at `r=5` with a
large margin and persists under the same ratio estimate (or directly from
`beta_r^2+r^(3-2r)<1`).

---

## 5. Where the diffuse R-485/R-490 field fails physically

On the invariant all-two occurrence subtree, R-485/R-490 assign the common
depth-`d` value

```text
u_d=(r^r/n_r)^d.                                    (5.1)
```

A fixed separating suffix, such as the two R-490 matchings `Q_1,Q_2`,
makes all endpoint words distinct; every further all-two prefix preserves
that injectivity.  Hence, up to constants depending only on the fixed
suffix and the `2^r` orientations, realizing (5.1) as entries of one
cochannel would require squared entry mass

```text
n_r^d u_d^2
 =(r^(2r)/n_r)^d.                                   (5.2)
```

The physical matrix (1.5), however, permits only

```text
||B_d||_HS^2<=M_d<=r^(2d)/2.                        (5.3)
```

The ratio of the exponential bases in (5.2) and (5.3) is

```text
r^(2r-2)/n_r=beta_r^(-2)>1.                         (5.4)
```

Thus the field eventually violates (5.3).  This pinpoints the rejecting
physical constraint: the values must be entries of one rectangular
conditional-expectation contraction with only `M_d` input columns.

R-490's normalized Walsh energy does not contradict this conclusion.  It
includes the square of the physical factor `r^(-rd)` and equals
`n_r^(-d)` for the diffuse assignment.  The Hilbert--Schmidt ledger is the
raw matrix-entry mass before that flat-sum normalization.  A free-tree
positive Gram field can satisfy the former while failing the latter.

---

## 6. Positive-density extension in R-499

Let

```text
L_0=n_r+r,
L_1=r^(2r)-L_0.                                     (6.1)
```

These are respectively the numbers of constant/all-two letters and of
exceptional letters.  For injective oriented words having at most
`epsilon d` exceptional coordinates,

```text
|S_(d,epsilon)|
 <=sum_(0<=k<=epsilon d)binom(d,k)L_0^(d-k)L_1^k.   (6.2)
```

Complete-word injectivity can only reduce the right side.  The usual type
bound has exponential rate at most

```text
sup_(0<=x<=epsilon)
 [H(x)+(1-x)log L_0+x log L_1].                     (6.3)
```

At `epsilon=0` this is `log L_0`, which is strictly below
`(2r-2)log r` by (4.4).  Continuity supplies `epsilon_r,delta_r>0` for
which (6.3) is at most `(2r-2)log r-2delta_r`.  Repeating (2.6) gives

```text
|D_d^(<=epsilon_r d exceptional)|
 <=C_(r,h)exp(-delta_r d+o(d))->0.                  (6.4)
```

The class condition is invariant under endpoint orientation flips, so the
same exact factor `2^r` is available here.  The conclusion is about the
aggregate over the indicated histories, not a separate estimate for each
individual coefficient.  A nonvanishing endpoint must therefore be carried
by histories with at least one fixed positive exceptional-letter density.

---

## 7. Finite-state audit of the R-494 monochromatic zero

Partition the one-letter alphabet into

```text
C: constant,             |C|=r,
A: all-fiber-two,        |A|=n_r,
H: exceptional,          |H|=q_r=r^(2r)-n_r-r.      (7.1)
```

Fix an inner all-two matching `alpha`.  R-494 says that a nonconstant
outer letter `theta` is zero if one `alpha`-edge is monochromatic.  Thus a
locally surviving nonconstant `theta` must color the two endpoints of each
of the `r` disjoint `alpha`-edges differently.  The number of such maps is

```text
T_r=[r(r-1)]^r.                                     (7.2)
```

Among them, the number which are themselves all-two is

```text
t_(AA)=r! sum_(j=0)^r (-1)^j binom(r,j)
                    (2(r-j)-1)!!,                   (7.3)
```

where `(-1)!!=1`.  This is inclusion--exclusion over the `r` forbidden
edges of `alpha`, followed by the `r!` labels of the outer matching.  Hence

```text
t_(HA)=T_r-t_(AA)                                   (7.4)
```

exceptional letters survive immediately outside `alpha`.

Keeping only this local R-494 rule gives the equitable three-state support
matrix

```text
                 inner C    inner H    inner A
outer C             r          r          r
outer H            q_r        q_r       t_(HA)
outer A            n_r        n_r       t_(AA).     (7.5)
```

If one uses only the `HA` part of R-494 and declines to apply the same
proposition to an outer `A`, replace the last entry by `n_r`; the conclusion
below is unchanged.  The spectral radius of (7.5) is at least its
exceptional self-loop `q_r`.  From (4.4),

```text
q_r=r^(2r)-(n_r+r)
    >r^(2r)-r^(2r-2)
    =(r^2-1)r^(2r-2)
    >r^(2r-2).                                      (7.6)
```

For the first relevant order this ledger is concrete:

```text
r=5,                 n_5=113400,
q_5=9652220,          5^8=390625,
T_5=3200000,          t_(AA)=65280,
t_(HA)=3134720.                                      (7.6a)
```

Thus this finite-state support entropy is above, not below, the
Hilbert--Schmidt critical support base `r^(2r-2)`.

This remains true after imposing the licensed innermost reduction and
complete-word injectivity.  Use the R-490 perfect matchings `Q_1,Q_2`,
which share no edge and whose two coordinate labels separate all `2r`
occurrences.  Put `Q_2` innermost and `Q_1` immediately outside it.  Choose
one exceptional letter `theta_0` transverse to every `Q_1` edge; for
example, color the two endpoints of every `Q_1` edge by `0` and `1`.
Then every word

```text
theta_1 ... theta_(d-3) theta_0 Q_1 Q_2,            (7.7)
```

with arbitrary `theta_j in H`, passes the local monochromatic-zero test.
The fixed suffix `Q_1,Q_2` already makes the complete word map injective,
so all prefixes preserve injectivity.  The family (7.7) has exact size

```text
q_r^(d-3)                                           (7.8)
```

and exceptional density tending to one.

Equations (7.6)--(7.8) do **not** produce a physical nondecay example.
Further chronological identities or signed cancellations may kill these
coefficients.  They prove only the requested negative entropy verdict:
R-494's exact `HA` support zero, by itself, does not force all allowed
positive-density exceptional histories below `r^((2r-2)d)`.

---

## 8. Audited status

R-499's contraction typing, Hilbert--Schmidt budget, exact orientation
multiplicity, all-two upper count, constant-axis deletion, numerical base,
and small-exceptional-density extension all survive audit.  Its physical
form should retain the fixed factor `||h||_2^(2r)`, absorbed in `C_r`.

The R-485/R-490 diffuse field is rejected by the raw squared-entry budget
of one physical cochannel, not by its normalized Walsh energy.  R-494
removes many `HA` support transitions but leaves an exceptional self-loop
whose support entropy is already supercritical.  The remaining frontier is
still a signed physical estimate on positive-density, nonconstant,
non-all-two chronological histories; no nondecay or closure is claimed.
