# R-524. Independent audit of the marked triple--pair endpoint

## Triple Gram typing, moving-payload uniformity, exact transition entropy, and complete address coverage

### 0. Verdict

The main R-520 theorem is correct:

\[
 M_{a,d}
  =\Delta_{\eta_{d+1}}
       \bigl(P_d^{[3]}\text{ at the marked role},
             (Q_d^{[2]})_{i\ne a}\bigr)
       \longrightarrow0
\]

for every fixed polarized payload and every \(r\ge6\). Consequently the
R-523 recursion advances the physical joint Gaussian moment theorem
through degree \(2r+1\).

The six requested pressure points have the following outcomes.

1. **The exceptional \(r=6\) triple Gram estimate is valid.** Its Gram
   operator is a direct sum of singleton blocks and complementary-triple
   \(2\times2\) operator blocks. The scalar synthesis norm is at most
   \(\sqrt2\), and the same estimate is valid after polarization.
2. **The Banach--Steinhaus step is valid.** The already proved polarized
   degree-\(2r\) moment theorem makes the continuous multilinear forms
   pointwise bounded on the Banach space \(L^\infty_0(\mu)\).
   Multilinear uniform boundedness therefore controls line payloads which
   move with the current outer row parameter. The resulting constant is
   for the fixed physical hierarchy; notation which writes it only as
   \(C_{r,k}\) suppresses that harmless dependence.
3. **The transition counts are correct.** An independent finite dynamic
   program at \(r=6\) gives exactly

   \[
     114307200,\qquad 32313600,\qquad 2880,
   \]

   for the small, heavy, and proper active successors, and hence
   \(T_6=146623680\).
4. **The early normalization is \(n-2\), not \(n-3\) or \(n-1\).**
   The physical normalization contributes \(N^{-n/2}\), while the
   pair-target Hilbert--Schmidt budget contributes \(N\). Squaring leaves
   \(N^{-(n-2)}\).
5. **The late target choice and nuclear mask are valid.** Averaging only
   over the \(r-1\) pair roles still supplies a target with
   \(c_a(\pi)\le q-1\). Each equality digit costs at most \(r^{-1/2}\);
   the separator costs at most \(r\); and exact-kernel Möbius inversion
   has Schur norm at most \(v!\).
6. **Every noninjective complete occurrence address is covered.**
   Grouping equal complete words gives one triple hyperedge and \(r-1\)
   pair edges on \(v<n=2r+1\) source vertices. The full-degree-vertex
   ledger exhausts all such incidence patterns, and Lemma 3.1 is needed
   only through order \(v\le2r\).

There is one minor omitted justification in the proof of R-520 (4.19).
The displayed five-term bound controls \(T_r\), but

\[
       L_r=\max\{T_r,r^{r+3}\}.
\]

One must also say why the second entry of this maximum is below the same
bound. The repair is short:

\[
 Q_7=23837814000>7^{10},
\]

and

\[
 \frac{Q_{r+1}/(r+1)^{r+4}}{Q_r/r^{r+3}}
  =(2r+3)\left(\frac r{r+1}\right)^{r+2}>1
  \qquad(r\ge7).
\]

Thus \(Q_r>r^{r+3}\) for every \(r\ge7\), while at \(r=6\) one has
\(T_6>6^9\). Hence \(L_r=T_r\) under the bounds actually used, and the
added constant-letter term completes \(b_r<r^{2r-1}\).

During this audit an intermediate revision of R-520 contained a real
internal contradiction: Section 0 asserted a subcritical weighted
profile radius at degree \(2r+2\), while the then-current Section 8 called
the same two row counts the first exact entropy failure. The current
revised report resolves that contradiction by displaying the full
\(11\times11\) domination matrix, an integer Perron certificate, and a
rewritten boundary section. I independently verified that new material.
The weighted spectral claim is true; the old Section 8 text was stale.

No correction to the principal degree-\(2r+1\) theorem is required.

---

## 1. Audit of the cell-Hoeffding reduction

Put \(N=r^d\), \(X_u=J_uh\), and \(\sigma^2=\|h\|_2^2\). The quadratic
identity is

\[
 Q_d
   =\frac2N\sum_{\{u,v\}}X_uX_v
      +\frac1N\sum_uJ_u(h^2-\sigma^2).                \tag{1.1}
\]

The second term has squared norm

\[
       N^{-1}\|h^2-\sigma^2\|_2^2,                    \tag{1.2}
\]

so it is \(O(N^{-1/2})\) in \(L^2\).

For the cubic polynomial, expansion of \(S_d^3\) splits the address
tuples into three distinct cells, two distinct cells, and one cell. The
three-cell term is

\[
 P_d^{[3]}
   =6N^{-3/2}\sum_{F\in\binom{W_d}{3}}
        \prod_{u\in F}X_u.                            \tag{1.3}
\]

The two-cell terms are fixed linear combinations of

\[
 N^{-3/2}\sum_{u\ne v}J_uf\,J_vg,
 \qquad \mathbb Ef=\mathbb Eg=0.                     \tag{1.4}
\]

Two such monomials have a nonzero inner product only along the ordinary
ordered-pair diagonal or its flip. There are \(O(N^2)\) such matches, so
(1.4) has squared norm \(O(N^{-1})\).

The one-cell terms are fixed linear combinations of

\[
       N^{-3/2}\sum_uJ_uk,\qquad\mathbb Ek=0,         \tag{1.5}
\]

and hence have squared norm \(O(N^{-2})\). The subtraction
\(3\sigma^2S_d\) is exactly what cancels the apparent order-one-cell
coefficient \(N^{-1/2}S_d\). Subtracting \(\mathbb E(S_d^3)\) removes the
constant.

Every inner product used above involves at most four persistent cells.
For \(r\ge6\), those cells have product law. Thus no unknown
degree-\(2r+1\) moment is used in the reduction.

If any role carries one of these remainders, reroot the complete-role
defect at that role. The cochannel contraction gives

\[
 |\Delta(R_d,Z_1,\ldots,Z_{r-1})|
   \le\|R_d\|_2\prod_i\|Z_i\|_2.                     \tag{1.6}
\]

The other quadratic and cubic factors have uniformly bounded \(L^2\)
norms by the already certified moment range through \(2r\). Therefore
all remainder terms tend to zero, leaving precisely the
three-cell-versus-pair endpoint.

Verdict: Section 1 is correct and noncircular.

---

## 2. The \(r=6\) triple Gram operator

For a triple \(F\subset W_d\), let

\[
       Y_F=\sigma^{-3}\prod_{u\in F}X_u.
\]

The diagonal Gram entry is one. If two distinct triples meet, their union
has four or five cells and contains a cell appearing only once. Product
law makes their inner product zero.

If the triples are disjoint, their union has six cells.

* For \(r>6\), six cells are subcritical, so the entry is zero.
* For \(r=6\), R-478 Lemma 2.1 makes the entry zero unless the six cells
  form a complete coordinate-axis line.

Three distinct points determine at most one coordinate-axis line.
Consequently a triple has at most one possible nonorthogonal partner:
its complementary triple on that line. The scalar Gram matrix is thus a
direct sum of

\[
       [1]
 \quad\text{and}\quad
       \begin{pmatrix}1&\rho\\\overline\rho&1\end{pmatrix},
       \qquad |\rho|\le1.                            \tag{2.1}
\]

Every block in (2.1) has norm at most two, giving

\[
       \|K_{3,d}\|^2\le2,\qquad \|K_{3,d}\|\le\sqrt2. \tag{2.2}
\]

There is no hidden line-count factor: one six-point line contributes ten
complementary-triple blocks, but a triple index occurs in only one of
them.

### 2.1 Polarized synthesis

Choose an orientation for each unordered triple and define

\[
 K_F:H_0^{\otimes3}\longrightarrow L^2(\eta_d)
\]

by placing the three tensor factors in its three cells. Each \(K_F\) is an
isometry. For complementary triples \(F,F^c\) on an axis line, set

\[
       R_F=K_F^*K_{F^c}.
\]

Then \(\|R_F\|\le1\), and the universal polarized Gram operator is a
direct sum of

\[
       I
 \quad\text{and}\quad
       \begin{pmatrix}I&R_F\\R_F^*&I\end{pmatrix}.           \tag{2.3}
\]

The latter has norm at most two. Symmetrizing a fixed polarized payload
over its six orders changes only a fixed payload norm, not the address
Gram bound. The pair roles are handled in the same way using a
symmetrized vector in \(H_0^{\otimes2}\); their address synthesis remains
an isometry.

Thus the composed pair-target cochannel satisfies

\[
 \|B_{a,d}\|\le g_r,\qquad
 \|B_{a,d}\|_{S_2}^2\le g_r^2\binom N2,
 \qquad
 g_6=\sqrt2,\quad g_r=1\ (r>6).                    \tag{2.4}
\]

The ordered occurrence lift contributes exactly
\(\sqrt{6\,2^{r-1}}\), a constant independent of depth. The physical
normalization on \(n=2r+1\) occurrences is \(N^{-n/2}\).

Verdict: the scalar and polarized triple synthesis claims are correct.

---

## 3. Banach--Steinhaus and moving line payloads

For \(1\le k\le2r\), define

\[
 L_d(f_1,\ldots,f_k)
   =\int_{\eta_d}\prod_{j=1}^kA_df_j.                \tag{3.1}
\]

The relevant Banach space is

\[
       X=L^\infty_0(\mu),
\]

which is closed in \(L^\infty(\mu)\). For each fixed \(d\), (3.1) is a
continuous \(k\)-linear form on \(X^k\); a crude finite-depth bound is
enough for continuity.

R-511/R-516/R-517 and finite polarization give convergence of (3.1) for
every fixed tuple when \(k\le2r\). Hence

\[
       \sup_d|L_d(f_1,\ldots,f_k)|<\infty
\]

pointwise on \(X^k\). The multilinear uniform-boundedness theorem yields

\[
       \sup_d\|L_d\|_{\mathcal L^k(X;\mathbb R)}<\infty.
                                                               \tag{3.2}
\]

This is exactly the uniformity needed later. At a source vertex \(z\),
the finite-row line payload is

\[
 F_{z,m}
   =\prod_{i\in I_z}U^{p_i(m)}f_{z,i}.               \tag{3.3}
\]

After subtracting its scalar mean, \(F_{z,m}^\circ\) belongs to \(X\) and
has a uniform \(L^\infty\) bound. It may move arbitrarily with \(m\);
(3.2) is uniform over the whole bounded set. Thus no moving-test version
of twofold mixing is being invoked.

The canonical injection formula follows from partition-lattice
inversion:

\[
 \begin{aligned}
 &N^{-k/2}\sum_{\psi:[k]\hookrightarrow W_d}
   \int\prod_jJ_{\psi(j)}f_j\\
 &\quad=\sum_{\pi\in\operatorname{Part}([k])}
  \mu(\widehat0,\pi)N^{(|\pi|-k)/2}
  \int\prod_{B\in\pi}A_dg_B,
 \qquad g_B=\prod_{j\in B}f_j.                      \tag{3.4}
 \end{aligned}
\]

If \(\pi\) has \(p\) blocks and \(s\) singleton blocks, and \(q\) blocks
contribute centered rather than scalar parts, then \(q\ge s\) and

\[
       k\ge2p-s.
\]

The residual power is

\[
       p-\frac{k+q}{2}
          \le p-\frac{k+s}{2}\le0.                  \tag{3.5}
\]

The remaining centered moment has order \(q\le k\le2r\), so (3.2)
controls it. This proves the uniform injection bound for exactly the
range used in R-520.

Verdict: Lemma 3.1 is valid. Its constant is uniform in \(d\) and in the
moving payloads for the fixed hierarchy, not asserted to be universal
over all systems.

---

## 4. Exhaustion of the repeated-source sectors

The occurrence set consists of one triple role and \(r-1\) pair roles, so

\[
       n=3+2(r-1)=2r+1.                              \tag{4.1}
\]

Within each role the chosen cell addresses are distinct. Group equal
complete words across roles. This produces:

* a vertex set \(V\) of size \(v\);
* one three-element role hyperedge;
* \(r-1\) two-element role edges; and
* an injective map \(V\hookrightarrow W_d\).

No physical role occurs twice at one vertex. Thus every vertex degree is
at most \(r\), and the degree sum is \(n\). Conversely, every globally
noninjective complete occurrence tuple produces exactly such a pattern
with \(v<n\). There is no additional collision geometry outside this
classification.

Let \(t\) be the number of full-degree vertices. After finite-row
centering, only full-degree vertices may contribute scalar line means.
If \(q\) of those \(t\) vertices are scalarized, the remaining
\(v-q\) centered vertices cost \(O(N^{(v-q)/2})\) by the injection lemma,
and extending their injection to the scalar vertices costs \(O(N^q)\).
The unnormalized bound is therefore

\[
       O\!\left(N^{(v+q)/2}\right).                  \tag{4.2}
\]

There are exactly three cases.

* If \(t=0\), then \(v\le2r\), and after \(N^{-n/2}\) the exponent is at
  most \(-1/2\).
* If \(t=1\), the full vertex consumes \(r\) incidences, so
  \(v-1\le r+1\), or \(v\le r+2\). The largest exponent is

  \[
       \frac{v+1-n}{2}\le\frac{2-r}{2}<0.            \tag{4.3}
  \]

* If \(t=2\), the two full vertices consume \(2r\) incidences. The final
  triple-role incidence forces one additional vertex, so in fact
  \(v=3\) (R-520 only needs \(v\le3\)). The largest exponent is

  \[
       \frac{v+2-n}{2}=2-r<0.                        \tag{4.4}
  \]

Three full vertices are impossible. Since the number of incidence
patterns depends only on \(r\), every sector with \(v<n\) tends to zero.
The remaining \(v=n\) sector has every degree equal to one and is exactly
the globally injective occurrence sector.

Verdict: repeated-source coverage is complete.

---

## 5. Independent enumeration of the \(r=6\) automaton

For an inner block of size \(p\), first enumerate every vector

\[
       a=(a_1,\ldots,a_r),\qquad
       \sum_ja_j=p,\qquad \max_ja_j<p,
\]

with weight

\[
       \frac{p!}{a_1!\cdots a_r!}.                  \tag{5.1}
\]

Starting with the zero outer-load vector, convolve (5.1) over the inner
profile

\[
       (3,2,2,2,2,2).                               \tag{5.2}
\]

This is an implementation independent of the closed formulas (4.11)--(4.13);
it is simply exhaustive enumeration compressed by load vector. Classify
the resulting vector \(q\) as active when:

1. all six entries are positive and either every entry is at least two or
   one entry is at least six; or
2. exactly two entries are positive and both are at least six.

The exact result is

| successor class | independent count |
|---|---:|
| small \(Q=(3,2,2,2,2,2)\) | \(114307200\) |
| heavy | \(32313600\) |
| proper two-image | \(2880\) |
| total \(T_6\) | \(146623680\) |

This matches R-520 (4.14) entry for entry. The threshold is

\[
       6^{11}=362797056,
\]

and

\[
       b_6=T_6+6=146623686<6^{11}.                  \tag{5.3}
\]

The independent enumeration also reproduces the displayed excess-two
row counts:

| inner profile | small | heavy | proper | total |
|---|---:|---:|---:|---:|
| \((4,2,2,2,2,2)\) | \(1636848000\) | \(641664000\) | \(6720\) | \(2278518720\) |
| \((3,3,2,2,2,2)\) | \(1814866560\) | \(736387200\) | \(8640\) | \(2551262400\) |

It likewise reproduces the excess-three small-profile matrix

\[
 \begin{pmatrix}
 910972806&8787744000&8337600000\\
 1044610560&9911687046&9318205440\\
 1172931840&11067114240&10358072646
 \end{pmatrix}.                                      \tag{5.4}
\]

The minimum row sum in (5.4) is

\[
       18036316806>6^{13}=13060694016.
\]

Thus the reported multiplicity-five address-entropy boundary is
numerically and combinatorially correct.

### 5.1 State classification and outdegree bounds

For total load \(2r+1\), an all-small surjection without a singleton must
be \(Q=(3,2,\ldots,2)\). A light all-small state with a singleton can have
no later nonconstant successor: the singleton is automatically
monochromatic, and the R-506 small-fiber theorem forces every small fiber
to have the same color.

A heavy surjection has one of the four profiles listed in R-520. Every
occurrence outside the unique heavy block has one common outer color,
while the heavy block is free. The largest heavy block has size \(r+2\),
so the number of nonconstant successors is at most

\[
       r\cdot r^{r+2}=r^{r+3}.                      \tag{5.5}
\]

For the proper state \((r+1,r)\), the \(r\)-block must be a physical axis
line and must remain outer-monochromatic. The other \(r+1\) occurrences
are free, giving at most \(r^{r+2}\) successors.

Constant letters preserve the current licensed state and contribute the
\(r\) self-loops. A terminal light state can occur only at the last
nonconstant letter; its position gives the factor \(d+1\). These are
exactly the ingredients of Proposition 4.2.

Verdict: the state list, transition polynomial, and support-growth bound
are correct.

---

## 6. The all-\(r\) inequality for \(b_r\)

Let

\[
 S_r=Q_r+H_{2,r}+H_{3,r}+H_{4,r}+P_r.
\]

R-520 correctly verifies

\[
       S_7=33145920864<7^{13}
\]

and lists the five consecutive ratios of the normalized summands. Each is
less than one for \(r\ge7\). The normalized constant contribution

\[
       \frac r{r^{2r-1}}=r^{2-2r}
\]

also decreases. Thus \(S_r+r<r^{2r-1}\) follows from the \(r=7\) base
case.

The only missing written link is \(L_r\le S_r\). It follows from

\[
       T_r\le S_r,\qquad r^{r+3}\le Q_r\le S_r,      \tag{6.1}
\]

where the second inequality was proved in the verdict above. Hence

\[
       b_r=r+\max(T_r,r^{r+3})
           \le r+S_r<r^{2r-1}                       \tag{6.2}
\]

for \(r\ge7\), while (5.3) handles \(r=6\).

Verdict: (4.19) is true, with the one-line repair (6.1).

---

## 7. Early normalization and exponent

Let \(\mathcal F\) be a family of oriented histories. The lifted
cochannel has

\[
       \|B_{a,d}\|_{S_2}
          \le g_r\sqrt{\binom N2}=O_r(N).            \tag{7.1}
\]

The normalized support mask has Hilbert--Schmidt norm

\[
       \|W_{\mathcal F}\|_{S_2}
          =N^{-n/2}\sqrt{|\mathcal F|}.              \tag{7.2}
\]

Cauchy--Schwarz therefore gives

\[
       |D_{\mathcal F}|
          \le C_{r,h}N^{1-n/2}\sqrt{|\mathcal F|}.   \tag{7.3}
\]

After squaring, the normalization is \(N^{-(n-2)}\). This proves the
pair-target threshold

\[
       r^{n-2}=r^{2r-1}.                             \tag{7.4}
\]

For first-separation length \(\ell\) and lower suffix partition with
\(v\) blocks, the support has, up to constants depending only on \(r\),

\[
       (d+1)b_r^{d-\ell}r^{v\ell}                   \tag{7.5}
\]

histories. Combining (7.3)--(7.5), the squared exponent is

\[
 (d-\ell)\log b_r+v\ell\log r-(n-2)d\log r.         \tag{7.6}
\]

The worst case is \(v=n-1\). With

\[
       \delta_r=\log\frac{r^{n-2}}{b_r},
\]

(7.6) becomes

\[
       -\delta_rd+(\delta_r+\log r)\ell.             \tag{7.7}
\]

Taking the square root gives exactly R-520 (5.2). Balancing (7.7) with
the late decay yields

\[
 \theta_r=\frac{\delta_r}{\delta_r+2\log r},
 \qquad
 \kappa_r=
 \frac{\delta_r\log r}{2(\delta_r+2\log r)}.         \tag{7.8}
\]

At \(r=6\), the numerical values in R-520 (7.3) agree to every displayed
digit.

Verdict: the exponent \(n-2\), the worst partition, and the early/late
balance are correct.

---

## 8. Late pair-target nuclear mask

Let \(\pi\) have \(v=n-q\) blocks. For a pair target role \(a\), let
\(c_a(\pi)\) count the partition blocks which cross its two-occurrence
target cut.

If \(t\) is the number of nonsingleton blocks, then

\[
 \sum_{a=1}^{r-1}c_a(\pi)
  \le\sum_{B:\,|B|\ge2}|B|
  =q+t\le2q.                                        \tag{8.1}
\]

The first inequality is safe even when a block contains both occurrences
of one pair role: that block contributes at most once to that role and is
overcounted by its size. Hence some pair role satisfies

\[
       c_a(\pi)
          \le\left\lfloor\frac{2q}{r-1}\right\rfloor
          \le q-1                                   \tag{8.2}
\]

for \(r\ge6\).

For one equality digit, each noncrossing block contributes a row- or
column-vector norm \(\sqrt r\), while each crossing block contributes the
trace norm \(r\). After the physical factor \(r^{-n/2}\), the exact trace
norm is

\[
       r^{-n/2}r^{(v-c_a)/2}r^{c_a}
        =r^{-(q-c_a)/2}\le r^{-1/2}.                 \tag{8.3}
\]

The unrestricted outer digit is a normalized all-one matrix from \(r^2\)
target assignments to \(r^{n-2}\) remote assignments and has trace norm
one.

The separating digit has normalized Hilbert--Schmidt norm at most one and
rank at most \(r^2\). Therefore

\[
       \|S_{\pi}\|_{S_1}\le r.                       \tag{8.4}
\]

Finally, on the base equality support, requiring the lower suffix kernel
to be exactly \(\pi\) is injectivity on its \(v\) quotient blocks.
Partition-lattice inversion gives Schur cost

\[
 \sum_{\rho\in\operatorname{Part}([v])}
      |\mu(\widehat0,\rho)|=v!.                     \tag{8.5}
\]

Every quotient equality selector crossing the cut is a disjoint union of
common-label rectangles, so its Schur norm is one on both operator and
trace class. This is exactly the typed R-516/R-517 argument.

Multiplying (8.3)--(8.5) over the chronological digit tensor gives

\[
       \|W_{d,\ell,\pi}\|_{S_1}
          \le r\,v!\,r^{-(\ell-1)/2}.                \tag{8.6}
\]

The fixed orientation and triple Gram factors are then supplied once by
the completed physical cochannel. No row limit is exchanged.

Verdict: the late target choice, exponent, separator rank, and exact-kernel
Schur norm are correct.

---

## 9. First separation is an exhaustive disjoint decomposition

Take a globally injective complete address map on the \(n\) occurrences.
Reading its word digits from the innermost end, there is a unique smallest
\(\ell\) for which the length-\(\ell\) suffix is injective. The
length-\(\ell-1\) suffix has a unique nontrivial equality partition
\(\pi\), and the next digit separates every block of \(\pi\).

Conversely, an exact lower kernel \(\pi\) followed by a separating digit
produces an injective length-\(\ell\) suffix. Therefore the
\((\ell,\pi)\) chambers are disjoint and cover every globally injective
history.

Combining this statement with Section 4 gives a complete dichotomy:

\[
 \{\text{all complete address maps}\}
  =\{v<n\text{ source-incidence sectors}\}
     \,\dot\cup\,
    \bigcup_{\ell,\pi}
       \{\text{injective first-separation chamber }(\ell,\pi)\}.
                                                               \tag{9.1}
\]

There is no residual partially repeated sector. The early estimate
controls \(\ell\le\theta_rd\), and the nuclear estimate controls the
complement. Their geometric sums yield the exponential bound claimed in
R-520 (7.2).

Verdict: the repeated-source theorem and first-separation chambers cover
the entire address sum.

---

## 10. Audit of the revised higher-layer boundary

The current R-520 Section 8 orders eleven recurrent profiles at
\(r=6,n=14\) and displays a nonnegative integer domination matrix
\(M_{14}\).

I reconstructed its rows independently.

* The \(A\) and \(B\) rows come from the exact split-block recurrence.
* For a heavy row, all occurrences outside the heavy block have one common
  color and the heavy block is free.
* The \((8,6)\) row uses the same rule because the six-block must remain
  monochromatic.
* The \((7,7)\) row is unrestricted by the available axis theorem, so all
  maps into each active profile are counted.
* Six constant letters are added as diagonal self-loops.

Every entry matches R-520 (8.5). In particular, the last two entries of
the unrestricted \((7,7)\) row are

\[
       90090,\qquad51486,
\]

where the second includes six constant self-loops.

For the displayed vector \(w\), exact integer multiplication gives

\[
       1902000000\,w-M_{14}w\ge0
\]

coordinatewise. The minimum slack is

\[
       18057500982>0.                                \tag{10.1}
\]

Thus

\[
       \rho(M_{14})\le1902000000
           <2176782336=6^{12}.                       \tag{10.2}
\]

Power iteration gives \(1776162308.42\ldots\), agreeing with the report,
but (10.1)--(10.2) are the rigorous certificate.

The revised distinction is therefore correct:

* excess layer two remains subcritical in a weighted profile norm;
* nevertheless profile \(A\) requires a four-cell synthesis \(K_{4,d}\);
* no depth-uniform bound for \(\|K_{4,d}\|\) follows from subcritical
  productness or the six-cell axis theorem; and
* excess layer three has a small-profile principal matrix whose minimum
  row sum already exceeds \(6^{13}\).

Hence the first **typed cochannel** boundary is multiplicity four, while
the first **address entropy** boundary is multiplicity five.

This revised section is ancillary to the degree-\(2r+1\) theorem, but its
current claims are now internally consistent and independently verified.

---

## 11. Final audit statement

R-520 survives the requested adversarial audit.

The main marked triple--pair decay theorem, its polarized form, and the
degree-\(2r+1\) moment consequence are certified. The \(r=6\) Gram loss is
a fixed \(\sqrt2\), Banach--Steinhaus legally handles moving line
payloads, the exact \(r=6\) transition enumeration agrees, the early
threshold is \(r^{2r-1}\), the late mask loses \(r^{-1/2}\) per equality
digit, and every noninjective complete address lies in the repeated-source
ledger.

The only correction needed in the main proof is to insert the elementary
domination \(r^{r+3}\le Q_r\) for \(r\ge7\) when passing from the
five-term transition bound to \(L_r=\max(T_r,r^{r+3})\). This is a minor
proof-completeness repair and does not alter any constant or conclusion.

The transient Section 0/Section 8 contradiction observed during the audit
has been repaired in the current R-520 text by the explicit weighted
matrix and Perron certificate, both of which check exactly.

Status: completed independent audit; principal theorem accepted with the
one-line correction above.

