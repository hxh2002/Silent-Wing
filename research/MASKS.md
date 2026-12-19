# What survives when each view omits several slots?

[简体中文](MASKS.zh-CN.md) · [Base model](PROOFS.md) · [API](../examples/README.md) · [Numerical results](results/multislot.json)

## 1. Why a local evaluation can reverse a decision

In the [sensor example](../README.md), the observer hears the entire sequence and decides once whether the sensor transmitted. The evaluator wants to know how often even the best observer would make a mistake.

If all parts of a recording have a common trial ID, we can reconstruct which changes happened together. If different parts come from different trials, even unlimited data may leave that question open.

Suppose we know exactly how often every combination of readings occurs within each recording pattern. We call this its **joint distribution**. The full score is **identifiable** if every background model consistent with these distributions gives the same score. Otherwise, how far apart can those scores be?

### Six slots, opposite verdicts

Group the slots into pairs (1,2), (3,4), (5,6). Each pair starts with an independent draw of background power. Write 1 if the second slot keeps that value and 0 if it draws a fresh value. For instance, 100 means only the first pair is steady. The flags may be related even though power draws are independent.

| Law | Distribution of the three bits | Probability of all redraws |
|---|---|---:|
| A | 000 with probability 2/3, 111 with probability 1/3 | 2/3 |
| B | 100, 010 and 001 with probability 1/3 each | 0 |

The views omit {1,6}, {2,3} and {4,5}. Each sees exactly one intact pair, which shares with probability 1/3 under either law. The remaining two endpoints have independent backgrounds with the same distribution. This proves equality of the **entire observation law** in every view under each signal hypothesis. Any rule based solely on these marginals must give the same answer for both models.

**What can we learn by keeping the first four slots together?** The recorded energies do not tell us directly which pairs are steady. Subtract the mean background power from each reading, multiply the four differences and average that product over repeated silent trials. Its conditional mean vanishes if either pair draws fresh power internally. It is positive if both pairs are steady.

To see why, let $E_t$ be the mean energy in slot $t$ during silence. Let $u$ and $v$ denote the mean and variance of background power. Given the flags, the product of two centered readings within a pair has expectation $v$ for a steady pair and zero otherwise. The pairs are conditionally independent, so

$$
\mathbb E\!\left[\prod_{t=1}^{4}(E_t-u)\right]
=v^2\,\Pr(\text{both of the first two pairs are steady}).
$$

This gives $v^2/3$ in A and zero in B. It distinguishes these two candidates. Section 2 addresses the broader question of what can be determined across all possible models.

The first row below uses A and B directly. The second mixes each with the same point mass at 000, giving the original law 1% weight. This preserves marginal equality while moving both scores close to 0.99.

| Alternating increments | Samples per slot | Target | A, finite bounds | B, finite bounds |
|---|---:|---:|---:|---:|
| 0.001, 0.055 | 50,000 | 0.50 | [0.52472, 0.66465] | [0, 0.13992] |
| 0.0001, 0.001 | 500,000,000 | 0.99 | [0.99192, 0.99401] | [0.98529, 0.98737] |

Under the stated model, A passes and B fails in both cases. A sound evaluator using only these marginal distributions must allow an inconclusive result. These are outward-rounded [analytical bounds](PROOFS.md). The second example is a large-sample stress test. Both are synthetic. [Reproduction](multislot.py)

## 2. Arbitrary masks

Let $M_j$ denote the slots missing from view $j$, for $j=1,\ldots,p$. Masks may overlap, be scattered or have different sizes. Each view provides a separate population law on $[T]\setminus M_j$. The hidden flag $X_i=1$ means that slots $i,i+1$ share background power. Flags may be arbitrarily dependent.

Assume the fixed signal has unequal adjacent increments. Write $G>0$ for the limiting score under independent redraws at every slot. The full limiting score is $G\Pr(X=0)$. In this note, $W=D_\infty/G$ is the normalized worst gap. If $G=0$, all limiting scores vanish and the ratio is undefined.

For edge set $A$, let $\partial A$ comprise the slot endpoints of its maximal runs. By the [endpoint theorem](PROOFS.md), the monomial $x_A=\prod_{i\in A} x_i$ is observable exactly when some mask avoids $\partial A$. Let $V$ be the span of those monomials. Inclusion-exclusion over even endpoint sets gives its rank

$$
R=\sum_{\emptyset\ne J\subseteq[p]}(-1)^{|J|+1}
2^{\max(0,T-|\bigcup_{j\in J} M_j|-1)} .
$$

Any common permutation of slot labels preserves this number. It can change adjacency along the path.

**Exact characterization.** For $f(x)=\mathbf1\{x=0\}$, finite-dimensional linear programming duality gives

$$
W=2\min_{v\in V}\|f-v\|_\infty
=\max\{\langle f,z\rangle:z\perp V,\ \|z\|_1\le2\}.
$$

Constants belong to $V$, so the positive and negative parts of $z$ have equal mass at most one. Add the same remaining mass to both to obtain compatible probability laws. Conversely, any compatible difference is feasible. The minimax absolute error of estimating the limiting score from exact local laws is **$D_\infty/2$**. The two extremes force the lower bound, and taking the midpoint of each feasible score range attains it.

### Product theorem

Let $H_j$ be all path edges incident to $M_j$. Connect two masks if their incident edge sets intersect. In each connected component $a$, compute $W_a$ on the edges used by that component. Then

$$
\boxed{W=2\prod_a(W_a/2)}.
$$

**Proof.** Each component uses disjoint edge coordinates. A monomial is visible exactly when at least one local factor is visible to a mask in its component. Edges in other components cannot change endpoint parity at any slot of that mask.

Write $f_a$ for the all-redraw indicator in component $a$ and $v_a$ for its best visible approximation. Every term in $\prod_a f_a-\prod_a(f_a-v_a)$ contains a visible factor. Multiply by the all-redraw indicator on unused edges. This gives a visible approximation with error at most $\prod_a(W_a/2)$. For equality take the tensor product of optimal signed differences divided by two, fix unused edges to redraw, and multiply the product by two. It annihilates all visible monomials and has absolute mass at most two. This argument places no independence assumption on the actual components.

## 3. Missing intervals of arbitrary length

Suppose each mask is an interval $[a_j,b_j]$ of at least two slots. Lengths may vary and the intervals may overlap. The associated edge interval is

$$
H_j=[\max(1,a_j-1),\min(T-1,b_j)] .
$$

Let $c$ be the maximum number of pairwise disjoint edge intervals. Then

$$
\boxed{W=2^{1-c}}.
$$

**Upper bound.** Use these $c$ intervals as groups and distribute leftover edges among them. Omission of each corresponding slot interval leaves all other groups intact. The indicators of any sharing within each group have matching proper marginals. The difference between the two binary probability tables alternates sign with each bit flip. Positive mass is at most one, so the all-zero gap is at most $2^{1-c}$.

**Attainment.** Scan by increasing right endpoint. Take the right endpoint of each interval still unhit. These $c$ edges form a minimum hitting set $B$ by the classical [interval packing theorem](https://arxiv.org/abs/1605.01942). An extra step is essential here. Sharing across a hidden slot might still be visible through the endpoints.

Suppose $\partial B$ avoids $M_j$. Every slot in that interval has even selected degree. Since $B$ hits $H_j$, the whole edge interval must be selected. This is impossible at a path endpoint. In the interior it forces at least three consecutive selected edges. The middle edge could be removed without losing a hit, since every edge interval has length at least two. This contradicts minimality.

Allow only edges in $B$ to share, and take uniform even versus odd parity on their flags. The only differing monomial on these flags is the full product, which is invisible. This attains the upper bound. For singleton masks see the [one-slot result](PROOFS.md), including the odd-length exception.

**Equal-rank comparison.** Take $T=p(h+1)$ and $p$ disjoint missing intervals of $h$ slots each. Place them back to back, or leave one retained slot after each. Every union of $j$ masks has size $jh$ in either design. Thus the ranks agree, while $c$ equals $\lceil p/2\rceil$ and $p$ respectively. The ratio is $2^{\lfloor p/2\rfloor}$, exponential in $T$ for any fixed $h\ge2$.

| 24 slots, 8 views, 2 omissions per view | Rank | $W$ | $D_\infty$ | Bounds on $D_m$ |
|---|---:|---:|---:|---:|
| [Adjacent](results/blocks.report.json) | 7,548,800 | 1/8 | 0.113649 | [0.11038, 0.13081] |
| [Spaced](results/spaced.report.json) | 7,548,800 | 1/128 | 0.007103 | [0.00057, 0.02426] |

Increments alternate between 0.0005 and 0.005. The limiting ratio is 16. At $m=10^8$ the finite bounds already separate.

## 4. Matching the coverage of every slot

Label each slot by the view that omits it. Each letter occurs $h\ge2$ times and every slot is omitted once.

| Design | $h=2$ | General pattern | $W$ |
|---|---|---|---:|
| Chain | AABBCC | $A^h B^h C^h$ | 1/2 |
| Triangle | ABBCCA | $A^{h-1}B^h C^h A$ | 2/3 |

![Equal slot coverage with different worst gaps](results/masks.png)

The chain follows from Section 3. In the triangle each edge touches at most two letters, so one view sees both endpoints. Assign each edge to such a view. The expected number $J$ of groups containing any shared edges is known. Since $J/3\le\mathbf1\{J>0\}\le J$, the gap at zero for a fixed mean is at most 2/3.

The three interfaces AB, BC and CA give nonadjacent edges. Allow sharing there only and use the two three-bit laws of Section 1. Each view sees one complete interface, attaining 2/3. The incident-edge packing number is one, so applying the interval formula to this scattered design would incorrectly give one.

Repeat the pattern $q$ times with three new views per copy and a universally retained slot after each copy. Each view omits only its own $h$ slots in one copy. The designs match in per-slot coverage, all mask intersection sizes, rank and view count. By the product theorem,

$$
T=q(3h+1),\quad p=3q,\qquad
W_{\rm chain}=2/4^q,\quad W_{\rm triangle}=2/3^q.
$$

The ratio is $(4/3)^q$. Both absolute widths shrink. With $h=2,q=2$ both ranks are 6,734 and the normalized gaps are [1/8](results/chain.report.json) and [2/9](results/triangle.report.json).

### How much memory does ambiguity require?

Suppose the conditional law of each sharing flag $X_i$ depends only on the previous $r$ flags. Transitions can vary over time. Order zero means independent flags. The memory bound concerns **sharing flags**. Observed energies can have longer memory.

Let $E$ range over even-cardinality sets of slots meeting every mask $M_j$. Define

$$
r_*=\min_E(\max E-\min E-1),\qquad \min\varnothing=+\infty .
$$

**Sharp threshold.** Among laws of order at most $r$, exact local distributions identify the full flag law for every member of the class if and only if $r<r_*$. With unequal adjacent increments and $G>0$, the same criterion holds for the limiting score.

**Proof.** If $r<r_*$, every monomial on any $r+1$ consecutive edges is visible. Otherwise its endpoints would give an even hitting set of span at most $r+1$. Thus every joint law of $r+1$ consecutive flags is known. Conditioning recovers the chain successively on all histories of positive probability. For a shorter path we recover the entire law directly.

Conversely, take a minimizing $E$. Pair its slots in order and let $B$ contain the edges between each pair. Fix all other flags to zero and compare the uniform even and odd parity laws on $B$. Their only differing monomial is $x_B$, hidden because $\partial B=E$. All random flags lie within $r_*+1$ consecutive edges, so both laws have order at most $r_*$. The limiting scores differ by $G\,2^{1-|B|}$.

`memory_threshold(T, omissions)` scans the slots and mask entries in linear time. An interval must hit every mask. An even-length interval then works as is. An odd one must also contain a slot that is no mask's only hit in the interval. Removing that slot suffices. Feasibility persists under enlargement, so a sliding window finds the shortest interval. The function returns `None` if none exists.

**Example with 14 slots.** Both designs have rank 6,734. The shortest feasible intervals are $[2,12]$ for the chain and $[3,11]$ for the triangle. Each has a removable slot, giving thresholds 9 and 7. At order at most 7, the chain identifies the score for any $m$. In the triangle choose $B=\{3,6,7,10\}$. Each mask hits exactly one of the endpoints $\{3,4,6,8,10,11\}$. The scores differ by $G/8$ in the limit and by [at least 0.11498](results/multislot.json) with $10^8$ samples per slot. At order at most one, both designs identify the full law.

In general let $q\ge2$ and $a=(q-1)(3h+1)$. The shortest hitting interval starts at slot $h$ of the first unit and ends at slot $2h+1$ of the last unit for the chain. For the triangle the corresponding positions are $2h-1$ and $2h$. A shorter interval misses a letter in the first or last unit. If the length is odd, remove a shared separator. Thus $r_*^{\rm chain}=a+h$ and $r_*^{\rm triangle}=a$. **For any fixed memory bound, both designs eventually identify the full law.** The exponential ratio quantifies risk when long-range dependence is allowed.

## 5. A fixed missing fraction requires a different budget

**Necessity.** Every mask omits at least $h\ge2$ slots of any shape. Among $n=\lfloor T/2\rfloor$ disjoint odd edges, each mask touches at least $b=\lfloor h/2\rfloor$ pairs. Selecting $r$ pairs uniformly hits every mask with positive probability if

$$
p\,\binom{n-b}{r}/\binom nr<1 .
$$

This follows by a union bound. Disjointness prevents endpoint cancellation. The parity witness gives $W\ge2^{1-r}$. Taking $r=\min(n,\lfloor(n/b)\log p\rfloor+1)$ suffices, with natural logarithms.

If $h/T$ stays bounded away from zero, then $r=O(1+\log p)$. Any two such designs have ratio at most $2^{r-1}$. Thus **an exponential ratio in $T$ requires exponentially many distinct views**. Sampling an existing mask more often does not increase $p$.

**Achievability.** Let $T=4k$, mark $2k$ slots and take all ways to omit $h$ marked slots. In each quartet mark the first two slots or the first and third. Both designs have $\binom{2k}{h}$ views and rank $2^{2k-1}\sum_{j=0}^{2k-h}\binom{2k}j$, since a visible even endpoint set contains at most $2k-h$ marked slots.

Let $C(n,d)$ be twice the best degree-$d$ uniform approximation error to the zero-count indicator on $0,\ldots,n$. Then

$$
W_{\rm paired}=C(k,k-\lceil h/2\rceil),\qquad
W_{\rm separated}=C(2k,2k-h).
$$

**Proof.** Group the marks into runs of size $s=1$ or 2 separated by unmarked slots. Assign each group's incident edges to it and distribute unused edges arbitrarily. There are $n=2k/s$ groups. Any $d=n-\lceil h/s\rceil$ groups remain intact for some mask, fixing the first $d$ moments of the count of groups with any sharing. Conversely select one edge per group, internal for pairs and incident for singletons. Fix all other edges to redraw. Each mask hides at least $\lceil h/s\rceil$ representative bits. Edges meeting at an unmarked neighbor cannot cancel at a marked singleton. Use the [discrete moment certificate](PROOFS.md) and choose a uniform subset given the count. This attains the bound.

**Rate.** For $d<n$ put

$$
B(n,d)=\frac{(n!)^2}{(n-d-1)!(n+d+1)!},\qquad
2\sqrt{B/(n+1)}\le C(n,d)\le2\sqrt B .
$$

Take $P_j(x)=\Delta^j[\binom{x}{j}\binom{x-n-1}{j}]$ with forward differences. The bracket vanishes at $0,\ldots,j-1$ and $n+1,\ldots,n+j$. Summing by parts $j$ times gives orthogonality to lower degrees. We have $P_j(0)=(-1)^j\binom nj$. Summing by parts against $P_j$ and applying binomial convolution gives $\sum_{x=0}^n P_j(x)^2=\binom{2j}j\binom{n+j+1}{2j+1}$, the uniform [Hahn polynomial](https://dlmf.nist.gov/18.19) case. The squared projection residual $1-\sum_{j=0}^d P_j(0)^2/\|P_j\|_2^2$ telescopes to $B$. Comparing norms gives the inequalities.

Fix $0<\delta<1$ and $h=\lfloor2k(1-\delta)\rfloor$. Stirling's formula gives

$$
\log\frac{W_{\rm paired}}{W_{\rm separated}}
=\frac{k}{2}\big[(1-\delta)\log(1-\delta)+(1+\delta)\log(1+\delta)\big]+O(\log k).
$$

The bracket is positive. At 128 slots with one quarter missing, the ratio is about 86.41, at a cost of approximately $1.83\times10^{18}$ views. `complete_masks` computes the [exact fractions](results/multislot.json) without enumerating the views.

## 6. Computation and scope

The [solver](../src/silentwing/masks.py) splits the design into components and compares packing and endpoint-cover bounds. When each view has a private representative edge visible only to it and these edges are nonadjacent, the three-group proof generalizes to $p$ views, giving $1-1/p$. For unresolved components with at most nine incident edges, linear programming proposes solutions. Rational arithmetic then removes visible moments from the signed witness, normalizes it and checks the range of the approximation residual at every point. Equality of the resulting bounds certifies sharpness. Larger unresolved components retain bounds.

For measured rows, `partial` uses equal-size masks. If different masks neither overlap nor touch, the grouped estimator applies. Positions within a mask can be scattered. Assign every slot and edge condition to the group of the nearest missing position, breaking ties to the left. Only one group is lost per row, so [Theorem 4](PROOFS.md) applies with unchanged weights and confidence bounds. No imputation is needed.

**Overlapping or adjacent masks.** Let $A_j$ mean that all conditions visible in view $j$ pass. Use an exact binomial interval $[l_j,u_j]$ for $P_0(A_j)$ at significance $\alpha/p$ per view. A union bound gives simultaneous coverage. If every condition is visible somewhere, the full event equals $\cap_j A_j$, so

$$
\max(0,1-\sum_j(1-l_j))\le P_0(A)\le\min_j u_j .
$$

If any condition is never observed, keep the upper bound and set the lower bound to zero. This conservative mode can yield an uninformative interval. Both modes require independent tasks from the same population with masks and group sizes fixed in advance.

[Independent checks](multislot.py) match actual projected partition distributions. The 2,863 small cases include every equal-size multi-slot family at lengths 3–5, every equal-length interval family at lengths 6–8, seeded mixed examples and complete families. They check rank, limiting width and the first window whose all-redraw probability is undetermined. The latter event contains every monomial on that window with a nonzero coefficient, providing a separate check of the memory threshold.

## 7. Relation to prior work

* [Feng et al.](https://www.mdpi.com/2079-9292/15/20/4852) calibrate a divergence budget using idle samples. [Berrett and Samworth](https://arxiv.org/abs/2205.08627) study compatibility of incomplete observations. Here even perfectly compatible local laws can leave the full detection score undetermined.
* [Approximate inclusion-exclusion](https://research.ibm.com/publications/approximate-inclusion-exclusion) and [symmetric indistinguishability](https://arxiv.org/abs/2605.13771) provide precedents for polynomial approximation and Hahn expansions. [Gao and Gao](https://arxiv.org/abs/2612.23797) count adaptive intersection queries. Here one view supplies all moments visible through its retained slots. The cost counts distinct views.
* [Population recovery](https://proceedings.mlr.press/v65/polyanskiy17a.html) studies distribution estimation with random observation errors. Here the design specifies omissions. Their arrangement determines the worst score gap and the first Markov order allowing ambiguity.

The new results proposed here concern the path constraints, matched-coverage separations, memory threshold and view budget. They are model-based, with no independent peer review or validation on radio hardware.
