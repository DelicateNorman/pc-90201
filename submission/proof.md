# Gluing random covers across classical edges

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90201, 17 December 2026

We address the positive definite problem [1], from Huang and Vontobel [2, Conjecture 28, (15)]. The graph is finite, loopless, with labeled edges, possibly parallel. The matrices $G_v$ on the incident legs are complex Hermitian positive definite. The independent uniform edge matchings on $n$ sheets are the same on ket and bra. Write $Z_n$ for the mean Bell contraction, with unnormalized Bell vectors $\sum_i |i,i\rangle$. We use the incoming trace-one messages $m_{v,e}$ of [1]; the output is the transpose of the contraction against all other inputs, normalized to trace one. Put
$$
 Z_v=\operatorname{Tr}\left(G_v\bigotimes_{e\ni v}m_{v,e}\right),\quad
 Z_e=\operatorname{Tr}(m_{u,e}^{\mathsf T}m_{v,e}),\quad
 b=\prod_v Z_v\big/\prod_e Z_e .
$$

**Main result.** Choose a set $C$ of edges. Each has **at least one end** where the matrix is block diagonal in the leg symbol, in paired bases. If deleting $C$ leaves at most one cycle per component, then
$$
 Z_n\ \ge\ c\,(\max_{\rm BP} b)^n \quad(n\ge1),\qquad
 \lim_{n\to\infty} Z_n^{1/n}=\max_{\rm BP} b .                    \tag{1}
$$
Here $c>0$ may depend on the input. Two parallel edges count as a cycle. The uncut legs need no commutation, smallness or spectral assumptions beyond strict positivity of the vertex matrices. The number of nonuniform edges and the number of cycles before cutting are unrestricted.

There is also a version for **arbitrary residual graphs** with a fixed-point condition only at the fields of one maximizing assignment (Section 2). Section 4 restores some coherences on both sides of the cuts. Section 5 exhibits different stationary values and separates the result from [3,4]. The general conjecture remains open.

## 1. Cutting and an exact identity

Dephase both ends of every edge in $C$ in the given bases. This preserves every matched contraction: the end already diagonal forces equality of the two symbol indices at the other end. It preserves positive definiteness. At BP, the already diagonal end sends a diagonal matrix. It sees only the diagonal of its incoming message in all its other updates. The opposite end receives a diagonal message, so dephasing its own output leg affects only its outgoing message along that edge, by diagonal projection. Thus projecting the messages gives a fixed point of the dephased system. Conversely compute the original outgoing messages from any dephased fixed point once; these give a fixed point, as their changed parts are invisible to the receiving updates. This works simultaneously on all cuts, preserving the vertex and edge factors. We now use the dephased version.

Fix a BP assignment. For the tuple $x$ of cut symbols at $v$ let $H_v(x)>0$ be the principal block on the remaining legs. Write $m_{v,e}(a)$ for a cut input probability, always strictly positive. Open the graph by deleting the cut edges, keeping every vertex, and using
$$
 T_v(x)=H_v(x)\prod_{e\in C:\,e\ni v}m_{v,e}(x_e),\qquad
 T_v=\sum_x T_v(x).
$$
The retained messages solve BP on this open graph, with vertex factors unchanged and Bethe value $b_o=b\prod_{e\in C}Z_e$. At either end of $e=uv\in C$ the normalized BP symbol law is
$$
 q_e(a)=m_{u,e}(a)m_{v,e}(a)/Z_e .
$$
Indeed contracting $T_v(x)$ with the retained inputs, dividing by $Z_v$ and taking this marginal leaves the input times the unnormalized output, normalized to sum one.

Let $W_n$ be the open average with matrices $T_v$. Its expansion into $T_v(x)$ defines a probability law $\mathbb P_n$ on the labels of all vertex copies, after division by $W_n$. Each term is positive: average a positive definite product against nonzero positive Bell operators. This law includes correlations from the residual graph. Write $K_{v,e}$ for the vector of counts of symbols at a cut incidence, and $M_{n,q}(k)=\binom n{k}\prod_a q(a)^{k(a)}$ for the multinomial probability. Then
$$
 \frac{Z_n}{b^n}=\frac{W_n}{b_o^n}\,
 \mathbb E_n\prod_{e=uv\in C}
 \frac{{\bf1}\{K_{u,e}=K_{v,e}\}}{M_{n,q_e}(K_{u,e})}.           \tag{2}
$$
Conditional on the labels, a uniform bijection respects them with probability zero for unequal counts, and $1/\binom n{k}$ otherwise. Undoing the fields on a matched pair of lists divides by $Z_e^n\prod_a q_e(a)^{k(a)}$. This proves (2), with no independence requirement on the counts.

## 2. A gluing criterion for any residual graph

Take a maximizing assignment. Suppose every open BP point has value $b_o$ and induces the same **one-incidence** laws $q_e$ at both ends, using $T_v(x)$ and the open point's inputs as above. In particular, uniqueness for this one open problem suffices, even when the original graph has multiple values. Then the limit in (1) holds.

We recall the input from [1, switch.md, upper.md and selection.md]. For any positive definite network, the root converges to some BP value. On any subsequence one can further extract a common mixture of BP points describing every fixed finite set of distinct marked copies. Concretely, replacing the matrix at a mark by a test matrix and dividing the resulting contraction by the original average gives in the limit a mixture of products of BP evaluations of the tests divided by the corresponding vertex factors. These results apply also to isolated vertices (scalar factors).

For clarity, the mechanism is as follows. Sandwiching the mean Bell operator at one proposed pair by its Bell operator forces the match with multiplier $1+(D_e^2-1)/n$, by reconnecting the two previous partners. For marked copies, conjugation by the local positive square roots gives normalized separately exchangeable states, whose limiting marginals are mixtures of products. Undoing the conjugations, the switching identity with extra marks makes each factor invariant on each leg under the corresponding partner contraction. Positivity improvement forces the positive fixed ray to be unique on that leg; applying arbitrary positive tests on the other legs gives product messages and then BP. Forcing and deleting a layer yields the mean inverse BP value as subsequential limit of $Z_{n-1}/Z_n$. Two deletions yield its second moment for $Z_{n-2}/Z_n$. Thus upward steps of these successive inverse ratios tend to zero, and at an arbitrarily late upward crossing of a level the limiting variance must vanish. The BP values form a finite set (stationarity, Sard and semialgebraicity), so crossings between distinct accumulation values are impossible. We use the full arguments of [1]; in particular we do not assume selection of the maximum there.

Consequently $W_n^{1/n}\to b_o$. Apply the marked statement at one and two distinct copies of $v$, using as test the sum of $T_v(x)$ with $x_e=a$. Its BP evaluation after normalization is always $q_e(a)$. The first and second moments of $K_{v,e}(a)/n$ therefore tend to $q_e(a)$ and $q_e(a)^2$ (coincident copies cost $O(1/n)$). Thus all counts divided by $n$ converge jointly in probability to their stated laws.

### Smoothing the counts

Write $d=\sum_{e\in C}(D_e-1)$, dropping the last count per incidence. For each $v$ let $r_v$ be the product of its cut laws $q_e$. Strict positivity and finiteness give a common $0<\eta<1$ such that
$$
 T_v(x)=\eta\,r_v(x) T_v+(1-\eta) L_v(x),\qquad
 L_v(x)\succeq0,\qquad\sum_x L_v(x)=T_v .
$$
Expand independently at all copies. After summing labels both alternatives insert $T_v$, hence the choices are independent Bernoulli marks of probability $\eta$ for the first alternative. Given the marks and all second-alternative labels, the first-alternative copies draw from independent $r_v$. In particular their counts are independent multinomials **across incidences** with parameters $N_v,q_e$, where $N_v$ counts first-alternative copies.

With probability tending to one each $N_v\ge\eta n/2$. The conditional count means divided by $n$ also converge in probability to the target, by boundedness and conditional Jensen. On events of probability tending to one the means thus differ from the targets $nq_e$ by at most $\epsilon_n n$ with some $\epsilon_n\to0$. Prescribe a common integer count vector at the ends of each edge by rounding $nq_e$ with bounded error and correct sum. The required counts in the independent part differ from $N_v q_e$ by $o(n)$ uniformly there. They are feasible since every $q_e$ is interior. By Stirling, their joint probability is $\exp(-o(n))$: the negative log cost per incidence is $N_v$ times the relative entropy of the required proportions against $q_e$, plus $O(\log(n+1))$. The denominator probabilities in (2) are at most one. This proves the lower root bound and hence equality by [1]. Empty products cause no change.

If instead the deviations of the original counts from $nq_e$ are tight on scale $\sqrt n$, the same holds for the conditional means: conditionally, the random deviations from those means have total second moment $O(n)$. With probability at least $1/2$ all conditional means are within $A\sqrt n$ of target for some fixed $A$, and all $N_v\ge\eta n/2$, for large $n$. For **every** common prescription within $\sqrt n$ in each retained coordinate the joint probability is now at least $c_1 n^{-d}$ by the same Stirling estimate with prefactors: relative entropies are $O(1/n)$ by Taylor expansion, and the $2d$ free coordinates each cost a square root. Each denominator product in (2) is at most $c_2 n^{-d/2}$. There are at least $c_3 n^{d/2}$ such distinct prescriptions, all feasible for large $n$. Summing gives
$$
 Z_n/b^n\ \ge\ c_4 W_n/b_o^n .                                    \tag{3}
$$
Constants here and below are positive and independent of $n$. This argument gives a bound on the average, not on each cover.

## 3. Arbitrary quantum matrices on a residual pseudoforest

We verify the stronger hypotheses needed for (3) directly. Put real fields $t_{v,e,a}$ on the retained count coordinates of the **cut** incidences, setting omitted fields to zero. Replace $T_v$ by
$$
 T_v(t)=\sum_x T_v(x)\exp\left(\sum_{e\in C:\,e\ni v}t_{v,e,x_e}\right).
$$
Denote the resulting open average by $W_n(t)$; $W_n(t)/W_n(0)$ is exactly the moment generating function. Near zero the open BP point is unique, smooth and has value $b_o(t)$. We claim, uniformly there,
$$
 c_5\le W_n(t)/b_o(t)^n\le c_6.                                   \tag{4}
$$

Peel trees by inserting the unnormalized transposed leaf matrix at its neighbor. This preserves positive definiteness of the new matrix and the exact contraction on every lift, since each neighbor copy has one such leaf. It also preserves BP and its quotient: use the raw outgoing leaf message (scales cancel), so the leaf vertex factor cancels the edge factor. The reverse message is determined by the reduced solution through the original update. This proves the claim for trees, ending in a scalar, and leaves pure cycles otherwise.

Orient a cycle. At each vertex with two-leg matrix $H$ the forward map on matrices is
$$
 X\longmapsto C(X)^{\mathsf T},\qquad
 \operatorname{Tr}(C(X)Y)=\operatorname{Tr}(H(X\otimes Y)).
$$
Its array from index pair $ij$ to $kl$ is $H_{jl,ik}$: with $X=E_{ij}$, the entry $C(X)^{\mathsf T}_{kl}$ is $\operatorname{Tr}(H(E_{ij}\otimes E_{kl}))$. Thus a circuit with $j$ turns contributes $\operatorname{Tr}(P^j)$, with $P$ the product for one turn acting on the matrix space at the starting leg. This sums the two string indices around the circuit, with their names interchanged throughout. No adjoint is inserted in this trace. Every map sends nonzero PSD input to positive definite output, since $C(X)\succeq\lambda_{\min}(H)\operatorname{Tr}(X)I$ for such inputs.

Here are details of the spectral facts used. Normalizing the return map by the trace gives a positive definite eigenmatrix $R$ by Brouwer, with eigenvalue $\lambda>0$ for $P$. Conjugate inputs by $R^{1/2}$ and outputs by $R^{-1/2}$, and divide by $\lambda$. The resulting unital map contracts spectral range on Hermitian matrices modulo the identity by a factor strictly below one. Indeed normalize a nonscalar input to minimum zero and maximum one; this compact set and its complements are mapped uniformly into the strict order interval $(0,I)$. In dimension one the quotient is zero. Complexification then gives a simple leading eigenvalue and a strict gap for $P$. No other positive ray can be fixed projectively: after the conjugation, comparison with scalar upper and strictly positive lower bounds forces any positive definite eigenmatrix to have eigenvalue one, hence be scalar. The reverse circuit satisfies the same argument. The two rays determine both directions uniquely. The simple eigenvalues and normalized rays vary smoothly near zero by the implicit function theorem. Multiplying forward output scales around the cycle gives $\lambda$; each scale is its vertex factor divided by the downstream edge factor by pairing with the opposite incoming message. Thus the cycle BP value is $\lambda$.

The sheet permutation around a cycle is uniform, including for a two-edge cycle. Put $a_j=\operatorname{Tr}(P^j)/\lambda^j>0$. By the spectral gap, uniformly in a small closed field neighborhood $a_j=1+O(\theta^j)$ for some $\theta<1$, since trace counts eigenvalues with multiplicity. Counting permutations with $m_j$ cycles of length $j$ gives the normalized mean as
$$
 [z^n]\exp\left(\sum_{j\ge1}a_j z^j/j\right)
 =[z^n]\frac{1}{1-z}\exp\left(\sum_{j\ge1}(a_j-1)z^j/j\right).
$$
Indeed each census of total size $n$ has probability $\prod_j(j^{m_j}m_j!)^{-1}$. The last exponential is uniformly bounded on a disk of radius greater than one. Its partial coefficient sums converge uniformly to its positive value at one, bounded away from zero. Compactness and positivity handle the finitely many earlier sizes. Components multiply, proving (4).

Finally $\nabla\log b_o(0)$ equals the vector of retained coordinates of the $q_e$ at the respective incidences. The message derivatives drop out since the BP quotient is stationary in each message (the opposite input is proportional to the transposed cavity matrix); the explicit field derivative is exactly the local law. For a single count $K$ with parameter $q$, use $t=\pm1/\sqrt n$ in its coordinate. Equation (4) and the second-order Taylor bound for $\log b_o$ give a uniform bound on both
$\mathbb E_n\exp(\pm(K-nq)/\sqrt n)$.
This proves the required tightness. Now (3) and (4) give (1) for large $n$; shrink $c$ for smaller $n$ by positivity.

### A consequence without diagonal legs

At each vertex partition the legs into groups. Suppose $G_v$ is a finite sum of tensor products of PSD matrices across those groups. No common eigenbasis is required, including among different terms on a single leg. Split each vertex into one piece per group, with the original edges attached to the corresponding pieces. If this split graph has at most one cycle per component, the **root** conclusion holds. For example, on a bipartite graph just one side need have fully separable matrices, the other side being arbitrary. Isolated scalar vertices can always be factored out.

First suppose the product summands use positive definite factors. Suppress the vertex subscript and write $G=\sum_j\bigotimes_i A_{ij}$, $i$ indexing groups. It has a representation
$$
 G=\sum_{x_1,\ldots,x_r} w(x_1,\ldots,x_r)\bigotimes_i B_{i,x_i}
$$
with **all** $w(x)>0$ and $B_{i,x_i}>0$. Indeed take a strictly positive stochastic matrix $P$ on the term labels sufficiently close to the identity. Solve $A_{ij}=\sum_k P_{jk}B_{ik}$ by inversion; all the $B$ remain positive definite by continuity. Take $w(x)=\sum_j\prod_i P_{j x_i}$.

Realize this by a central vertex with diagonal table $w$, connected by classical edges to the group pieces with blocks $B_{i,x_i}$. This replaces each vertex by a tree. Every new local matrix is positive definite. The cover average is unchanged: relabel copies within each tree to make its internal matchings identities; conditional on these matchings the remaining original permutations are still independent uniform. Contracting each tree recovers the original matrix. BP assignments extend uniquely over these trees with the same external updates and quotient. Indeed with prescribed external inputs the internal messages in either direction are subtree contractions with the receiving branch omitted. Sending out through an external leg then contracts the whole tree except that input. With all external inputs inserted, leaf peeling as above identifies the product of tree vertex factors divided by internal edge factors with the single original vertex factor. Cutting the new classical edges now proves (1), including the prefactor in this definite-factor case.

For possibly singular summands, mere approximation might lose a maximizing BP point. Instead fix such a point and use $D=\bigotimes_{e\ni v}m_{v,e}^{1/2}$ at each vertex. Then $\rho=DG_vD/Z_v$ is a full-rank separable state across its groups. On each group $i$, with marginal $\rho_i$, apply the linear map
$$
 X\longmapsto(1-t)X+t\operatorname{Tr}(X)\rho_i,\qquad 0<t<1 .
$$
The product of these maps takes each nonzero product term to a product of positive definite factors. The new state $\rho(t)$ has unchanged group marginals, hence unchanged single-leg marginals. Transform back by $G_v(t)=Z_v D^{-1}\rho(t)D^{-1}$. Both the vertex factors and the outgoing contractions at the chosen messages are unchanged: each original single-leg marginal equals $m_{v,e}^{1/2}C_{v,e}m_{v,e}^{1/2}/Z_v$ with $C_{v,e}$ the untransposed output. Thus the chosen value still occurs. Apply the definite-factor conclusion and pass to $t\downarrow0$ by continuity of the limiting root (proved just below), then apply the upper bound [1]. No uniform prefactor through this approximation is claimed.

## 4. Restoring coherence on both sides

A useful extension of the **root** conclusion does not require classical cuts in the original matrices. Here we adapt Qian's diagonal BP argument [4, Sections 5 and 7] to strings of just the cut symbols, retaining full operator blocks on every other leg. At vertex $v$ suppose $G_v$ is a sum of PSD matrices supported on sets $S$ of cut strings tensored with the **whole** uncut space. On each $S$ each cut coordinate is constant or injective. Each nonsingleton $S$ has at least three injective coordinates. Two suffice if all these nonsingleton summands are positive definite on their specified spaces. Singleton summands need only be PSD. The total remains positive definite. We impose this condition at every vertex, allowing $S$ to vary and overlap.

Let $G_v(s)$ interpolate linearly from its cut-dephased version to $G_v$, $0\le s\le1$. It has the same kind of decomposition by interpolating the summands. At any fixed point let $r$ be the maximum, over cut messages and distinct symbols $a,b$, of
$$
 |m[a,b]|/\sqrt{m[a,a]m[b,b]},
$$
or zero if empty. Strict positivity gives $r<1$. In computing a cut output, contracting any summand against uncut inputs gives a scalar PSD matrix indexed by its cut strings, positive definite on the support when required. If the output coordinate is constant on this support it contributes only to one diagonal, nonnegatively. Otherwise each of $a,b$ picks at most one string. Their off-diagonal contribution has modulus at most
$\gamma r^{k-1}$ times the geometric mean of their two diagonal contributions, for $k$ injective coordinates: every other injective coordinate differs, and the scalar matrix contributes a normalized entry $\gamma\le1$, strictly below one for definite summands. Absent symbols contribute zero. Cauchy–Schwarz sums the bounds over the summands. If $r>0$ every such factor is strictly below $r$, impossible at a maximizing entry of the messages. Thus all cut messages are diagonal.

With diagonal cut inputs the new terms affect no update, since at least two cut symbols differ. Thus exactly the same fixed points and values occur along the entire path. The limiting root is continuous: nearby vertex matrices sandwich one another within multiplicative factors $e^{\pm\epsilon}$ in positive order, whence the per-sheet logarithms differ by at most $|V|\epsilon$. By [1] the root takes values in the same **finite** set throughout, so is constant. Hence either root theorem above applied at $s=0$ proves selection also at $s=1$. This step need not transport a constant prefactor. For empty uncut graphs [4] already gives the corresponding selection results; the new feature here is the remaining quantum network.


## 5. Five parallel binary edges

Here is an explicit separation **in the displayed presentation**. Use identical matrices at two vertices, with three cut bits $x$ and two quantum bits. We take the diagonal table and classical calculation from Qian's three-edge example [4, example.md], adding a conditional quantum cycle. Set
$$
 g(000)=g(111)=11/2,\quad g(x)=1\ \text{otherwise},\qquad
 m=\operatorname{diag}(1,2)/3,\quad z=\operatorname{Tr}m^2=5/9,\quad
 \sigma=m^2/z .
$$
On the two quantum bits use
$$
 \tau_x=\frac1{200}
 \begin{pmatrix}
 36 & 1 & 1 & i h_x\\
 1 & 4 & 0 & -1\\
 1 & 0 & 4 & -1\\
 -i h_x & -1 & -1 & 156
 \end{pmatrix},
 \qquad h_x=20+|x|
$$
with Hamming weight $|x|$. The block at $x$ is
$H(x)=g(x)L\tau_x L$ with $L=m^{-1/2}\otimes m^{-1/2}$.
First use just these diagonal blocks. Strict diagonal dominance gives $\tau_x>0$; the trace is one and both marginals are $\sigma$. Partial transposition moves the large imaginary entry to a principal block with diagonals $4/200$, which is indefinite. In particular the quantum part is entangled even conditionally on $x$.

With any positive cut input probabilities the two-edge problem has fixed messages $m$ on all quantum legs. Indeed after inserting $m$ on the other quantum leg each conditional contraction is $g(x)m/z$. The open cycle has a unique fixed point by Section 3. Thus the cut updates reduce exactly to the scalar table $g$.

For completeness fix the third cut input and compare outputs on the other two legs. By symmetry their odds are the same map of the opposite input odds, $(a t+b)/(c t+d)$ with all coefficients positive. Its log derivative in log odds is the difference of two numbers in $(0,1)$, so each nonzero log-odds difference strictly shrinks. This cannot occur in both directions at a fixed point. The common probability in a direction updates by the increasing function
$$
 p\longmapsto(1+9p^2/2)/(2+9(p^2+(1-p)^2)/2).
$$
There is no nontrivial two-cycle. Its fixed equation is $(1-2p)(1-9p(1-p)/2)=0$. The three assignments have
$$
 b(p)=\frac{(1+9(p^3+(1-p)^3)/2)^2}{(p^2+(1-p)^2)^3 z^2},\quad
 b(1/2)=23409/200,\qquad b(1/3)=b(2/3)=59049/500 .
$$
Hence (1) gives a constant times $(59049/500)^n$ as lower bound. Also try adding at **each** vertex the $000,111$ block $iL^2/1000$ and its adjoint. After undoing $L$ the same diagonal dominance check on that two-string summand gives positivity. Section 4 applies with three injective cut coordinates, so the growth rate remains $59049/500$. We do not assert the same prefactor in this variant.


### Comparison with earlier tests

At a maximizer, order the cut bits so the favored symbol is one. All five filtered one-leg states have simple spectrum $(1,4)/5$ in this order (on quantum legs keep the given order). Thus paired Schmidt choices only permute or rephase symbols. The full-string support condition of [4] fails: an entry of $H(x)$ changes just one bit, impossible in any sum of the specified blocks.

For [3] the filtered state is the congruence of $G$ by the product of incoming square roots divided by $Z_v$. Its diagonal cut blocks are $w_x\tau_x$ (reindex $x$ if needed), with relative weights
$$
 w_x\ \propto\ 11/2,\ 2,\ 4,\ 44
$$
**per string** of weight $0,1,2,3$ respectively. Put $A$ equal to the sum of the two quantum filter exponents at a vertex. Test 2 in [3] cannot hold for $A\ge1$: in the two-quantum marginal, the growing $00,11$ coherence changes by at least $(2^A-1)/10$. Partial trace commutes with the indicated similarity on the retained factors, and the trace norm of the full change dominates this entry by duality. The test multiplies the norm by $40$ and requires a result below $32\lambda_{\min}(\rho)\le1$.

In test 1 a subset $J$ containing both quantum legs forces $A=0$, since commutation with the filter would descend to the quantum marginal and its nonzero $00,11$ coherence. If $J$ omits a quantum leg, $A\le1$. Thus each certified vector, and every convex combination, has $A\le1$. Both ends together must supply two. Hence both ends must use only test-1 vectors with $A=1$, involving just one quantum leg.

We show each such vector supplies at most one unit on the three cut legs combined. With at most one cut leg in $J$ this is immediate. Otherwise the marginal on $J$ is the cut marginal of $w$ times $\sigma$, except possibly when all three cut legs are present in the coherent variant. In that exceptional case partial trace onto the three cut bits retains a nonzero $000,111$ coherence, so commutation already forces every cut exponent to vanish.

In the product case fix one quantum symbol. Test 1 requires a common weak ordering of the eigenvalues after multiplication of the marginal by the filter squared and by its inverse square. A pair of diagonal entries in ratio $R\ge1$ cannot have filter-squared ratio or reciprocal above $R$ (this would invert their order strictly). With two cut legs present, the ratio of $00$ to either one-bit change is $(11/2+2)/(2+4)=5/4$. Hence each cut exponent $a$ obeys $4^a\le5/4<2$. With three present compare $000$ with each two-bit change. Each pair sum $a_i+a_j$ obeys $4^{a_i+a_j}\le 11/8<2$. In either case the total is below one. This bound survives convexification. Both ends can supply at most two units, but three are needed. This excludes the sufficient tests in [3], not every possible integral estimate or change of representation.

## Sources

1. X. Zhang and Z. Cui, [proposal #2129](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129), [pinned statement and results](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift), especially switch.md, upper.md and selection.md.
2. Y. Huang and P. O. Vontobel, [Graph-Cover-based Characterization of the Bethe Partition Function of Double-Edge Factor Graphs](https://arxiv.org/abs/2506.16250v3), Conjecture 28, Theorem 46 and Section VIII.
3. Q. Qian, [#2232](https://github.com/OpenRSI-Foundation/physics-commons/issues/2232), [local tests and fractional allocations](https://github.com/QingyunQian/OpenProblemHunter/tree/f506ddc89b797ec6f26b35a57f609eae10961def/problems/PC-090201-bethe-selection), proof.md and fractional.md.
4. Q. Qian, [#2268](https://github.com/OpenRSI-Foundation/physics-commons/issues/2268), [coherent blocks and three-edge example](https://github.com/QingyunQian/OpenProblemHunter/tree/d7feeee44368bd0b8ecc5fbf3ff94f82baaa1495/problems/PC-090201-cover-comparison), proof.md and example.md.
