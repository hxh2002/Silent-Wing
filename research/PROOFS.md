# Identifiability from local observations

[简体中文](PROOFS.zh-CN.md) · [Experiments](README.md) · [Reference](../examples/README.md) · [Multiple omissions](MASKS.md)

In the [opening example](../README.md), the observer hears all six slots, but the evaluator can keep only four at a time. Which recording plans determine the full score? When they fall short, how far apart can the possible scores be?

Picture one dot per slot in a row. Join neighboring dots if they share the same background power. A connected run of dots forms a block. We observe the energy at each dot. The links are hidden. Section 2 shows why the two ends of a run are especially informative.

Knowing a marginal means knowing the exact joint distribution on the retained slots. Similar measurements in two samples cannot establish this equality. Section 3 asks what remains unknown with unlimited recordings. Sections 4 and 5 address finite numbers of samples per slot and finite numbers of recordings.

## 1. Model and score

A hidden binary vector $X$ with arbitrary law $\mu$ partitions $T$ slots. Edge $i$ joins slots $i,i+1$ when $X_i=1$. At a cut, the next block draws an independent variance $U$ with $\log U$ uniform on $[\log L,\log H]$. Write $W=\log(H/L)$.

For fixed nonnegative increments $s_t$, the samples under hypothesis $h\in\{0,1\}$ are conditionally independent circular complex Gaussians with variance $U_t+hs_t$. The partition law and background distribution are common to both hypotheses. The mean energies $E_t=(U_t+hs_t)Z_t$ are sufficient, with independent Gamma factors $Z_t$ of shape and rate $m$.

The minimum sum of false alarm and miss probabilities is $\xi_m(\mu)=1-\mathrm{TV}(P_{0,m}^\mu,P_{1,m}^\mu)$. Write $\mu\sim_{\mathcal F}\nu$ when the background observation laws agree on every slot set in $\mathcal F$ separately. The observer can use the full task. Only the calibration information is local. Define the worst gap

$$
D_m(\mathcal F)=\sup_{\mu\sim_{\mathcal F}\nu}|\xi_m(\mu)-\xi_m(\nu)|.
$$

The supremum ranges over all compatible pairs. Fixing particular marginal values may give a smaller gap.

### Limiting score

Let $g_t=[1-\log(1+s_t/L)/W]_+$ and $d_i=\mathbf1\{s_i=s_{i+1}\}$. Then

$$
\xi_\infty(\mu)=\mathbb E_\mu f(X),\qquad
f(x)=g_1\prod_{i=1}^{T-1}\left[g_{i+1}+(d_i-g_{i+1})x_i\right].
$$

**Proof.** Infinite observations recover the variance vector almost surely, and that vector can generate the observations. Their total variations agree. Finite-prefix densities under the equal mixture of the two laws are bounded martingales converging in $L^1$, giving the stated limit.

Different partitions are mutually singular in variance space. On an edge shared in just one partition, the variance difference is deterministic in one component and diffuse in the other. For the same partition, any shared edge with different increments also separates the hypotheses. A constant-increment block with increment $s$ contributes overlap on $[L+s,H]$. There the null density $1/(vW)$ is the smaller density. Its mass is $g(s)$. The density ordering agrees across blocks, so their overlaps multiply.

## 2. Which moments are observable?

For an edge set $A$, let $M_A=\prod_{i\in A}X_i$. Each maximal run of edges $[a,b]$ has slot endpoints $a,b+1$. Write $\partial A$ for all endpoints and $b(A)$ for the number of runs.

**Theorem 1.** For every $m\ge1$, compatibility is equivalent to equality of the moments $\mathbb E M_A$ for which some observed set contains $\partial A$.

**Proof.** Two consecutive sampled slots share a block exactly when every intervening edge is shared. Products of these indicators are observable monomials. Inclusion-exclusion therefore recovers the induced partition law and the sampled observation laws under both hypotheses.

Conversely, put $\omega=2\pi/W$, $\rho_m=|\Gamma(m+i\omega)/\Gamma(m)|^2$ and order the endpoints $t_1,\ldots,t_{2b}$. Under the null,

$$
\mathbb E\left[\rho_m^{-b}\cos\left(\omega\sum_{j=1}^{2b}(-1)^{j+1}\log E_{t_j}\right)\mid X\right]=M_A(X).
$$

The Gamma factors contribute $\rho_m^b$ by pairing conjugate moments. In each block alternating signs cancel for an even number of endpoints. An odd number gives a zero characteristic function at $\pm\omega$. All counts are even exactly when the required endpoint pairs share blocks. The [estimator](../src/silentwing/finite.py) is bounded in absolute value by $\rho_m^{-b}$. For $J$ prespecified moments and $N$ independent tasks, Hoeffding's inequality gives simultaneous error bounds $\rho_m^{-b}\sqrt{2\log(2J/\alpha)/N}$ at confidence $1-\alpha$.

### Rank and identification

- All $r$-subsets expose the monomials with at most $\lfloor r/2\rfloor$ runs. Each even endpoint set determines a unique monomial, so rank including the constant is $\sum_{j=0}^{\lfloor r/2\rfloor}\binom{T}{2j}$.
- Contiguous windows expose edge sets fitting in $w=r-1$ consecutive edges. Counting by last edge gives rank $(T+1-w)2^{w-1}$ for $w>0$ and 1 otherwise.

If any $g_t=0$, the limit is zero. Otherwise let $B=\{i:d_i\ne g_{i+1}\}$. The expansion of $f$ contains exactly the monomials indexed by subsets of $B$. All must be observable. If any are missing, perturb the uniform law in opposite directions by a small multiple of the projection of $f$ onto the orthogonal complement of the observable span. This preserves every observed moment but changes the score.

The minimum subset order is twice the maximum matching size in $B$. A matching gives separated runs, and choosing one edge per run gives a matching. The minimum window length is $\max B-\min B+2$. A constant score requires order zero.

## 3. Exact limiting gaps

Suppose adjacent increments always differ. Then $f(X)=G\mathbf1\{X=0\}$, where $G=\prod_tg_t$. Define

$$
C(k,d)=2\min_{\deg p\le d}\max_{j=0,\ldots,k}|\mathbf1\{j=0\}-p(j)|.
$$

**Theorem 2.** For $2\le r\le T$,

$$
D_\infty(\mathrm{subsets})=G C(\lfloor T/2\rfloor,\lfloor r/2\rfloor),\qquad
D_\infty(\mathrm{windows})=G(1-1/q),\quad q=\lceil(T-1)/(r-1)\rceil.
$$

For $r=1<T$ both gaps are $G$. For $T=1$ they vanish.

**Subsets.** The number of runs of shared edges is $J=\sum_i X_i-\sum_i X_iX_{i+1}$, with the second sum over consecutive edge pairs. Its maximum is $k=\lfloor T/2\rfloor$. Every term of $J^j$ uses at most $j$ runs. Hence the first $d=\lfloor r/2\rfloor$ moments agree. Subtracting any degree-$d$ polynomial from the zero-count indicator gives the upper bound. For equality, allow only odd edges to share. Given $J$, choose that many of the $k$ odd edges uniformly. A specified set of $l$ shares has probability $\mathbb E\binom Jl/\binom kl$. The count laws below therefore agree on all observable monomials.

**Windows.** Divide the edges into $q$ consecutive groups of at most $w$ edges. The mean number of groups with any shares is observable. The polynomial $(q+1-2j)/(2q)$ gives gap at most $1-1/q$. For equality, only edges $1,1+w,\ldots$ can share. Each window sees at most one. One law shares all selected edges with probability $1/q$ and otherwise none. The other shares one uniformly chosen edge.

**Discrete certificate.** When $d\ge k$, interpolation gives zero gap. Otherwise select $d+1$ increasing nodes in $1,\ldots,k$ with Lagrange basis $L_i$, indexed from zero. Let $P=\sum_i(-1)^iL_i$ and require $|P|\le1$ at all positive grid points. Then $P(0)=\sum_i|L_i(0)|$. With $c=2/(1+P(0))$, the polynomial $cP/2$ gives error at most $c/2$. The signed law $c(\delta_0-\sum_iL_i(0)\delta_{z_i})$ annihilates all matched moments and has absolute mass two. Its positive and negative parts attain the gap $c$. The [standalone checker](check_proof.py) uses binomial moments and divided differences.

**Mixed profiles.** For $F=\max f>0$, group consecutive edges in pairs for subsets, or in groups of at most $w$ for windows. Normalize each group factor by its maximum and use it as a conditional success probability for independent auxiliary trials. Their all-success probability is $f/F$. The failure count matches through degree $d$ for subsets and degree one for windows. This gives the corresponding upper bound with $G$ replaced by $F$. Restricting variation to separated changing edges gives a lower bound. The two bounds can differ.

### One omitted slot per distribution

For each $v\in S$, observe the marginal omitting just $v$. Let $c$ be the largest number of pairwise nonadjacent positions in $S$. Each run of $\ell$ marked slots contributes $\lceil\ell/2\rceil$ to $c$. Then

$$
D_\infty=G\,2^{1-c}.
$$

The exception is odd $T$ with every omission included. Here the entire partition law is identifiable and $D_m=0$ for all $m$.

**Rank.** The hidden monomials have endpoint sets containing $S$. For $p=|S|<T$ there are $2^{T-p-1}$ such even sets, giving rank $2^{T-1}-2^{T-p-1}$. When $p=T$, one is hidden for even $T$ and none for odd $T$.

**Upper bound.** Choose $c$ nonadjacent marked vertices. Give each a group containing its incident edges, assigning leftover edges arbitrarily. Omitting that vertex leaves the other groups intact. Thus the binary indicators of any sharing in each group agree in every proper marginal. The difference of their two probability tables must alternate in sign along each coordinate. Its positive mass is at most one, so the difference at zero is at most $2^{1-c}$.

**Attainment.** Pair consecutive marked vertices in each run. Extend each odd run by one unmarked neighbor before pairing. Two extensions can meet at an unmarked vertex. This gives $c$ selected edges, with exactly one incident to each marked vertex. Fix all other edges to be cuts. Use uniform even and odd parity on the selected flags. Omitting any marked vertex hides one flag because an adjacent fixed cut prevents an indirect connection. The observed laws agree and the gap at zero is $2^{1-c}$.

For $p<T$, clustering and spreading attain the extremes $\lceil p/2\rceil$ and $\min(p,\lceil T/2\rceil)$ respectively. For $T=4k$, $p=2k$ and $G>0$, the ratio is $2^k$.

### Other background distributions

For any common atomless block distribution $Q$ on positive values, the log-Gamma error has a nonvanishing characteristic function. Deconvolution identifies the latent joint law. Equal background values then recover the induced partition almost surely. With adjacent increments different, the same singularity argument leaves only the all-cut component. The three gap formulas hold with $G=1-\mathrm{TV}(Q^{\otimes T},\bigotimes_t Q_{+s_t})$, where each factor is shifted by $s_t$. The software and finite-sample bounds below use the log-uniform model.

## 4. Finite samples per slot

Let $I$ index changing edges, $e=(2\pi m)^{-1/2}$ and $b(x)=\Pr(\log F_{2m,2m}>x)$. Set

$$
\Delta_i=\left|\log\frac{H+s_i}{H+s_{i+1}}\right|,\qquad
a_i=\min\{\Delta_i/2,\sqrt{8\log(1+m)/m}\}.
$$

Event $A$ requires $E_t\ge L+s_t$ at every slot and $|\log E_i-\log E_{i+1}|>a_i$ on every changing edge. For zero signal the event is always true and the score equals one. Put $p_0=P_0(A)$ and cap each remainder at one, with empty maximum zero.

$$
\epsilon_0=\max\{Te/W,\max_{i\in I}2b(a_i)\},
$$

$$
\epsilon_1=\sum_t(1+s_t/L)(e+1/m)/W+
\sum_{i\in I}\max\{b(\Delta_i-a_i),2a_i(1+\min(s_i,s_{i+1})/L)/W\}.
$$

**Theorem 3.** Uniformly over partition laws,

$$
p_0-\epsilon_0\le\xi_\infty\le\xi_m\le p_0+\epsilon_1.
$$

**Proof.** Under the null a shared changing edge bounds the event probability by $2b(a_i)$. Otherwise the latent block thresholds hold with probability $f(X)$. Taking one representative per block, a latent shortfall can be masked over a log interval of width at most $(\log Z)_+$. Integration by parts and Stirling's bound give $\mathbb E(\log Z)_+\le\mathbb E(Z-1)_+=m^m e^{-m}/\Gamma(m+1)\le e$. A union bound gives the first inequality. Observing finite samples is a common randomization of the exact variances, giving the second.

Under the alternative the density of $\log(U+s)$ is bounded by $(1+s/L)/W$. The expected negative log-noise part is at most $e+1/m$ since $\log m-\psi(m)\le1/m$. On a shared changing edge the true log contrast is at least $\Delta_i$. On a cut edge condition on the opposite endpoint and apply the smaller-increment density bound over width $2a_i$. A union bound gives $P_1(A^c)\le\epsilon_1$. Testing with $A$ proves the upper bound.

**Gap and calibration.** Every correction $\xi_m-\xi_\infty$ lies in $[0,\epsilon_0+\epsilon_1]$, so $|D_m-D_\infty|\le\epsilon_0+\epsilon_1$. For gaps the code minimizes this deterministic bound over fractions $8/40,\ldots,32/40$ in place of $1/2$. Calibration keeps the fixed half contrast. An exact binomial interval $[l,u]$ from independent complete background tasks yields $[l-\epsilon_0,u+\epsilon_1]$ intersected with $[0,1]$. Keep the template and event fixed before collecting counts.

**Additional bounds.** Conditional Gaussian affinity and convexity of TV give $\xi_m\ge1-\sqrt{1-B}$ with $B=\prod_t[1-(s_t/(2L+s_t))^2]^m$. To strengthen gap lower bounds, test only the witness edges. The low law always shares at least one. Bound false alarms by the largest shared-edge two-sided tail and misses by the sum of the edge terms weighted by the witness sharing probability. Subtract this upper bound from the high law's limiting score.

## 5. Calibration from incomplete rows

Preselect $c\ge2$ nonadjacent omitted positions. Each of the $N_j>0$ independent rows in stratum $j$ omits position $j$ in this list. Fix stratum sizes in advance and sample all tasks from the same law.

Assign every condition in $A$ to the nearest marked position, breaking ties to the left. Each condition involving a marked position belongs to its group. A row therefore reveals all but one group. Let $K_{ji}$ count failed visible groups. Set

$$
a_k=\frac{(-1)^k}{2^c\binom{c-1}{k}}\sum_{r=k+1}^c\binom cr,\qquad
\widehat p=\frac1c\sum_{j=1}^c\frac1{N_j}\sum_i a_{K_{ji}}.
$$

**Theorem 4.** With $R=\max_k a_k-\min_k a_k$, the following holds with probability at least $1-\alpha$.

$$
|\widehat p-p_0|\le2^{-c}+\frac R c
\sqrt{\frac{\log(2/\alpha)}2\sum_j\frac1{N_j}}.
$$

**Proof.** With $l$ failed groups, averaging over the omitted group gives $((c-l)a_l+l a_{l-1})/c=\mathbf1\{l=0\}-2^{-c}(-1)^l$ by cancellation of adjacent binomial tails. Drop terms with zero coefficients at the endpoints. Thus absolute bias is at most $2^{-c}$. Uniform even and odd parity laws agree on every observed binary marginal and differ at zero by $2^{1-c}$. This proves minimax absolute bias for binary group information. Weighted Hoeffding gives the sampling term. Apply Theorem 3 to the resulting event interval.

**Independence matters.** If eight groups always pass or fail together with equal probability, eight balanced strata totaling 10,000 independent observations give 99.89% coverage for the nominal 95% event interval. Reusing 1,250 tasks eight times gives only 81.74% by the [binomial calculation](results/experiment.json).

## Related work

- [Divide-and-color operators](https://doi.org/10.1007/s10959-020-01001-4) and [bounds on contingency tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC17264/) address partition rank and marginal constraints.
- [Approximate inclusion-exclusion](https://research.ibm.com/publications/approximate-inclusion-exclusion) and [approximate degree duality](https://doi.org/10.4230/LIPIcs.APPROX-RANDOM.2019.71) address count approximation.
- [Population recovery](https://proceedings.mlr.press/v65/polyanskiy17a.html) and [Mellin deconvolution](https://arxiv.org/abs/2308.08423) address incomplete and multiplicatively noisy data.
- [Goeckel et al.](https://doi.org/10.1109/LCOMM.2015.2507594) and [Ding et al.](https://doi.org/10.1109/TWC.2025.3576095) study observation across slots in covert communication.
