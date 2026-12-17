# The cost of allowing backward steps is quadratic

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

**Theorem (PC-90248).** There exist $C<\infty$ and $q_0>0$ such that
$$
 0\le D(q)=\lim_{m\to\infty}\frac{\mathbb E(U_m-M_m)}{2m}
 \le C q^2\qquad(0<q<q_0).
$$
With the [lower bound in the proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lower.md) this gives $D(q)=\Theta(q^2)$. We prove the upper bound independently of the lower bound. No value of the leading coefficient is asserted.

Use [the square formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454) of Zhang's question [1, §6.3, item 1]. In the nearest-neighbor grid on $\{0,\ldots,m\}^2$ each undirected edge is independently marked with probability $q$. A walk from $(0,0)$ to $(m,m)$ scores one for each east or north traversal of a marked edge, zero for other east or north steps, and $-1$ for each west or south step. $U_m$ is the maximum over all walks; $M_m$ restricts to east and north. Loops have nonpositive score. The two normalized expected scores have limits by superadditivity and the upper bound $2m$; write $\gamma$ for the limit for $U_m$.

Set
$$
 h=\sqrt q,\qquad p=2q-q^2,\qquad \lambda=\sqrt p,\qquad a=1/100 .
$$
The limit in $m$ is always taken at fixed $h$. Constants are absolute unless otherwise stated. We take $h$ sufficiently small throughout. We can extend the marks independently to the plane for local estimates.

The steps and signs here agree with [1, Proposition 2.3] after reflecting the vertical axis and dropping the two compulsory corner edges, as explained in [3]. Each of the two removed scores is the same for both optima. The argument below works directly on the stated square.

### Organization of the proof

1. Any gain can be charged to disjoint time intervals, each with **four consecutive forward marks** confined in one coordinate. Counting backward steps instead would be insufficient.
2. On scales $n=R/h$ from a large constant in scaled units to $R\asymp h^{-12}$ we prove high-probability shape estimates with error $O(R^{1-a})$. These imply approximate bisection of locally optimal paths. The initial direction at the largest scale is controlled in mean by the exact (unknown) constant $\gamma$ and concentration over endpoint lists.
3. For a charged group, use the last regular segment before a local estimate fails, or the bottom scale. Within that segment delete the four marks and insert five in an empty gap, forcing every new optimum to visit the insertion box. The three constrained coordinates save $h^3$ in counting the original patterns. The number of boxes visited at the bottom scale is $O(mh)$. Above that scale a nearby failure stays rare even allowing nine edits, giving a summable bound. This step accounts for the adaptive selection of the path.

## 1. Charging the gain to quadruples

Fix endpoints in any rectangular grid, and take a shortest walk among the score maximizers. It is simple by loop deletion. Write its list of marked forward traversals as $e_1,\dots,e_k$ with tails $s_i$ and heads $t_i$, and use the gaps $g_i=s_{i+1}-t_i$ for $1\le i<k$. A connector without a forward mark must use exactly the minimum possible number of backward steps, the sum of the coordinate deficits. Otherwise replacing it improves the score. This includes the two end connectors. This observation is the list reduction of [the proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lists.md).

Consider one coordinate and a consecutive interval of $l$ internal gaps. Let $B$ be the sum of negative parts in that coordinate, and $P$ the sum of positive parts **plus** the advances of the $l-1$ intervening marks in that coordinate. For $l\ge2$,
$$
 \min(P,B)< l-1 . \tag{1}
$$
Indeed deleting the intervening marks and reconnecting the two retained ends saves $\min(P,B)$ backward steps in this coordinate and a nonnegative number in the other. The total saving must be strictly less than the marks deleted: a tie would shorten the walk (length equals signed coordinate sum plus twice the backward count). Extra marks on the reconnection only help. The same argument applies to subwalks, as competing walks are not required to be simple.

Call four consecutive list entries a cluster if the sum of the three absolute successive **tail** increments in at least one coordinate is at most 64. Suppose the score is nonnegative. We show that one can select $J$ clusters with disjoint mark-index intervals and discard at most
$$
 12+C J \tag{2}
$$
list entries to leave a monotone list: each retained head is coordinatewise at most the next retained tail. This conclusion concerns just the list, not the end connectors.

For one coordinate call $(i,j)$ an inversion if $i<j$ and the head of $i$ exceeds the tail of $j$. The gaps $i,\ldots,j-1$ then have $P<B$. Consider all inclusion-maximal gap intervals with $l\ge3$ satisfying
$$
 P<B\quad\text{or}\quad B\ge l-1 .
$$
Apart from the first and last three marks, inversion endpoints are covered by the associated intervals of $l+1$ marks. Indeed for an inversion with just one or two gaps choose a negative gap within it. If that gap has both neighbors, (1) on either adjacent pair forces both neighboring gaps nonpositive in this coordinate and both adjacent marks perpendicular to it. The triple thus has $P=0<B$ and covers the inversion. If the negative gap is first or last only the exempt endpoints are involved.

On each maximal interval $B\le l-1$ by extending it by a single gap, unless it is the full gap list, in which case $B\le k=l+1$ by nonnegative score. Also $P\le l+1$ by (1) and the defining alternatives. Thus the total absolute tail variation in the constrained coordinate is at most $4(l+1)$, including the possible initial mark advance. Pool the mark intervals for both coordinates and greedily retain disjoint ones, longest first. The union of all intervals has size at most three times the sum of retained sizes, since each rejected interval meets one of at least its size. In a retained interval of size $u\ge4$, split off $\lfloor u/4\rfloor\ge u/7$ disjoint consecutive fours. At most $u/16$ have variation greater than 64. This gives (2) by discarding the union and the exempt marks. Fix deterministic choices in all selections.

For the original square this gives $U_m-M_m\le12+CJ$, since a monotone path can collect every retained mark. For local use, if the endpoints are $A,B'$ and the number of backward steps is $b$, the entire list lies in the rectangle between the coordinatewise minimum and maximum of the endpoints, expanded by $b$ on every side. Thus a monotone path in that expanded rectangle can collect at least the score minus (2).

## 2. Local estimates

Write $R=nh$ for an integer step scale $n$, and assume
$$
 R_{\min}\le R\le 2h^{-12}
$$
where the absolute $R_{\min}$ is sufficiently large. In particular $h\le 2^{1/12}R^{-1/12}$. A rare probability in this section means at most $C\exp(-cR^\xi)$ for some absolute $c,C,\xi>0$. Constants can change finitely many times. All estimates are uniform in the location of the patch. Use an axis-aligned square of side $10n$ with integer corners as a patch; use only its internal edges. Call a displacement of a segment of $n$ steps balanced if both coordinates are at least $n/4$.

Here are the three properties required of a **good patch**, for suitable fixed constants $C_1,C_2$ and small $\delta>0$:

* For all endpoints $u,v$ in the patch, the best score confined to the patch is at most
$$
 2\lambda\sqrt{(v_1-u_1)_+(v_2-u_2)_+}+C_1 R^{1-a}. \tag{3}
$$
  If both differences are at least $n/4$, their monotone maximum is at least the same leading term minus $C_1 R^{1-a}$.
* Any simple path of length at most $n$ collects at most $C_2 R$ forward marks.
* In every list of $k\ge R/3$ distinct marked edges whose successive tails have total $\ell^1$ travel at most $n$, at least a third of the $k-1$ gaps have **both** absolute tail increments at least $\delta/h$.

The event that the patch can be made not good by changing **at most nine** internal marks has rare probability. We prove this assertion next.

### 2.1. Counting sparse lists without assuming a direction

In a fixed square of side $O(n)$, lists of $k$ distinct marked edges with travel of their tails at most $C_3 n$ have expected count bounded by
$$
 C R^2 e^{s C_3 n}\left(C h^2/s^2\right)^{k-1},\qquad 0<s<1. \tag{4}
$$
Start with $O(n^2)$ choices and use probability $q^k$ for distinct edges. After factoring out that probability relax distinctness when summing. Weight a displacement $v$ by $e^{-s|v|_1}$, sum on the integer plane, and include two orientations. Undoing the weights costs the exponential displayed. Taking $s=A h$ with $A$ sufficiently large gives an exponential tail in $k$ for $k\ge C_4 R$ with $C_4$ large enough depending on $C_3$ and the square size. In particular the expected maximum number of forward marks over simple paths of length at most $C_3 n$ is $O(R)$.

For lists with at least half of their transitions short in some coordinate (absolute increment below $\delta/h$), take $s=h$. At such a transition replace the parenthesis by $C h^2(\delta/h+1)/h\le C'\delta$, for $h\le\delta$. Allow $2^{k-1}$ designations of short transitions. With $C_3=1$ and sufficiently small fixed $\delta$, summation for $k\ge R/4$ gives a rare probability. If a list violates the third property after nine edits, deleting the at most nine introduced marks shortens total travel or leaves it unchanged, and destroys at most eighteen originally short transitions in this violating list. For large $R_{\min}$ the original configuration would thus have a list of at least $R/4$ entries with at least half its transitions short. Similarly the second property is robust by allowing nine units of slack.

Now count $j$ disjoint clusters in order on a simple path of length at most $100n$. Keep only these $4j$ marked edges. For each cluster the first tail has two free coordinates and the next three transitions each have only one unbounded coordinate. Weight travel starting from a fixed patch corner (increasing the allowance to $120n$). Summing as in (4), the probability of existence is at most
$$
 e^{120 n s}\left(C h^8 s^{-5}\right)^j .
$$
The two possible constrained coordinates and the bounded increments are included in $C$. With $s=h R^{-a}$ the parenthesis is at most $C h^3 R^{5a}$, uniformly small. Hence except on a rare event **every** such path has at most $C_5 R^{1-a}$ disjoint clusters. This estimate will be used before edits; optimal scores themselves are Lipschitz under edits.

### 2.2. Rectangular monotone estimates

For an integer rectangle of widths $u,v\le 10n$, write $M(u,v)$ for the monotone maximum between corners. We prove for a fixed such rectangle
$$
 M(u,v)\le 2\lambda\sqrt{uv}+C R^{1-a}, \tag{5}
$$
and the reverse inequality with negative error when $u,v\ge n/8$, except on rare events. We detail the two stationary comparisons (cf. [1, §5 and Appendix A], [2, Theorem 3.1]) because here the errors must decay in **scaled** size.

At each vertex mark the head if either entering edge from the west or south is marked. Interior heads are independent Bernoulli of parameter $p$ and boundary heads are independent with no larger parameter. An upper model counts all heads visited, including boundary sites. A lower model takes a longest list of marked interior heads with **strictly increasing** coordinates in both directions, using the sites with coordinates $1,\ldots,u$ and $1,\ldots,v$ relative to the lower corner. Each selected head can be entered via a marked edge since the previous head is coordinatewise at most its tail. The two comparisons do not require equality of the models.

For the upper model dominate each site by an independent geometric variable with parameter $p$, where $\Pr(G=k)=(1-p)p^k$ for $k\ge0$. Use the recurrence for weak up-right paths: the value is the maximum of the two predecessor values plus the site variable. On the extra bottom and left axes preceding the $(u+1)$ by $(v+1)$ sites, start from zero with independent increments geometric of parameters $b_1,b_2$, where $b_1 b_2=p$. This dominates zero boundary data. For incoming increments $X,Y$ on the bottom and left of one cell the outgoing increments on top and right are
$$
 ((X-Y)_++G,\ (Y-X)_++G).
$$
Their independent input laws are preserved: $\min(X,Y)$ is geometric of parameter $p$ independent of $X-Y$ by the geometric probabilities, and is replaced by $G$. For the strict model the recurrence takes the maximum of the two predecessors and the diagonal predecessor plus the Bernoulli head. Use independent Bernoulli increments with **odds** $b_1,b_2$ on the axes. The update is
$$
 (Z-Y,Z-X),\quad Z=\max(X,Y,\omega)
$$
with $\omega$ Bernoulli of parameter $p$. This preserves the product law as the states $10,01$ stay unchanged and the mass moving from $00$ to $11$ is $p\Pr(00)=\Pr(11)$. Here $b_1 b_2=p$ again. Zero boundary data give the strict model.

In both models the top increments are mutually independent, as are the right increments. Indeed sweep cells in predecessor order, replacing an independent frontier pair by the independent outputs at each step, using fresh bulk data. The far value is the sum of the bottom and right increments; the two sums need not be independent. For either individual sum, with parameters at most $1/2$ and parameter sum at most $C R$, a deviation $t>0$ has probability at most $2\exp(-c\min(t^2/R,t))$. This follows from Chernoff's inequality: the log moment generating functions are $\log((1-b)/(1-b e^s))$ and $\log((1+b e^s)/(1+b))$ respectively, with second derivatives $O(b)$ for $|s|\le1/4$. Use a union bound for the far value.

For the upper estimate choose $r_0=\lceil n R^{-2a}\rceil$, $U=u+1+r_0,\ V=v+1+r_0$ and $b_1=\lambda\sqrt{V/U},\ b_2=\lambda\sqrt{U/V}$. Both are at most $C h R^a$. The expected far value is bounded by
$$
 \frac{U b_1+V b_2}{1-\max b_i}
 \le 2\lambda\sqrt{uv}+C R^{1-a},
$$
using $\sqrt{UV}-\sqrt{uv}\le C n R^{-a}$ and $hR^{2a}\le C$. The deviation estimate proves (5).

For the strict model with $u,v\ge n/8$ take $b_1=\lambda\sqrt{v/u}$ and $b_2=\lambda\sqrt{u/v}$. The expected far value is $2\lambda\sqrt{uv}+O(h R)$ and both odds are comparable to $h$. To remove the boundary contribution, couple another stationary model by replacing the odds by
$$
 ((1+\epsilon)b_1,b_2/(1+\epsilon)),\qquad \epsilon=R^{-a},
$$
using the same uniforms on the axes and identical bulk. The far means differ by at most $C R\epsilon^2$ since $u b_1=v b_2$ and $h\le C\epsilon^2$. Except on a rare event both far values are within $R\epsilon^2$ of their means. For a large fixed $A$, among the first $\lceil A n\epsilon\rceil$ bottom steps the increased boundary has at least $c A R\epsilon^2$ extra successes except on a rare event, by binomial concentration (each increase has probability at least $c h\epsilon$). Take $R_{\min}$ large enough that this prefix fits. An optimal path using that prefix would gain at least this amount in the coupled model, since it uses no left boundary increments. This contradicts the far comparison when $A$ is large. Interchange axes to treat left exits. The strict recurrence uses paths with diagonal steps carrying $\omega$ and horizontal or vertical interior steps of value zero, so these comparisons apply to every optimum. The successes on both original prefixes are $O(R\epsilon)$ outside a rare event. Removing the boundary weights now gives the desired lower estimate.

To make (5) and the lower estimate simultaneous, use a grid of spacing $r_0$ including the patch sides. There are only polynomially many grid rectangles in $R$. Expand arbitrary rectangles outwards for upper bounds and shrink inwards for lower bounds, using monotonicity under containment. The resulting costs in the leading term are at most $C R^{1-a}$ by the square-root bound above. For the lower bound starting at widths at least $n/4$, both shrunk widths are at least $n/8$.

### 2.3. Completing the patch estimates

Outside the exceptional events above, a shortest optimal walk of nonnegative score inside the patch has length at most $100n$. Otherwise splitting it every $n$ steps and using the second property bounds the total forward marks by $C_2 R$ per piece, while at least $(\text{length}-20n)/2$ backward steps would be needed. This is impossible for small $h$. Thus it has $O(R)$ backward steps. By Section 1 and the cluster count its score is at most the monotone maximum on the expanded endpoint rectangle (clipped to the patch) plus $O(R^{1-a})$. For comparable endpoints this proves (3) since the $O(R)$ expansion costs $O(R\sqrt h)=O(R^{1-a})$ in the leading term.

For the original nonnegative-score shortest optimum each negative displacement has magnitude at most $O(R)$ by the backward count. Hence each expanded width is at most the positive part of its displacement plus $O(R)$, proving (3) directly also in this case. For negative score (3) is automatic. Nine edits can change either optimum by at most nine, by testing the previous simple optimizer in the new environment and vice versa. Enlarging $C_1$ proves the robust assertion of Section 2. Denote the event of possible failure after at most nine edits by $\mathcal B$.

## 3. Controlling the top direction

We give the large scale argument separately; a union bound over all endpoint positions in the whole $m$-square would not suffice. Fix the dyadic scales
$$
 n_0=\lceil R_{\min}/h\rceil,\qquad n_j=2^j n_0,\quad R_j=h n_j,
 \quad J=\min\{j:R_j\ge h^{-12}\}.
$$
The top scale has $h^{-12}\le R_J<2h^{-12}$ for small $h$. We use $J$ from now on for the top index, not a cluster count.

By (4) on the full square, except with probability $O(e^{-c m h})$ the chosen shortest optimal walk has length at most $4m$ and at most $K=\lceil C m h\rceil$ forward marks. In detail, outside this exceptional event every simple path of length at most $4m$ has at most $K$ such marks. A longer simple optimum would have at least $(\text{length}-2m)/2$ backward steps, too many for a nonnegative score by splitting every $4m$ steps. Here (4) itself has no upper scale restriction; assume $mh$ sufficiently large. Thus $\gamma\le C h$. Also $\gamma\ge\lambda-O(h R_J^{-a})$ by applying the lower monotone estimate on a square of side $n_J$ and superadditivity; its rare failure costs at most a vanishing relative error at this accuracy.

Put $n=n_J$, $R=R_J$ in this section. A full block of $n$ consecutive steps is called skew if either displacement coordinate is less than $3n/8$. Let $V$ denote the best score among simple paths of exactly $n$ steps between two prescribed feasible endpoints, allowed on the plane. This uses only a finite patch. For displacement $(x,y)$ put $s=x+y$ and $b=(n-s)/2$. We claim, for an absolute $c_1>0$,
$$
 \mathbb E V\le\gamma s-c_1 R\,\mathbf1_{\rm skew}. \tag{6}
$$
For $s>0$ the inequality without the deduction follows by concatenating this optimization with one for displacement $(y,x)$, repeating the pair $k$ times on translates, and using monotone end padding. Each pair advances by $(s,s)$. Padding of $3n$ in each coordinate at each end suffices to keep all walks inside a square of side $ks+6n$. Independence is not needed: the translated optima have the same expectation, and repeated edges are allowed in a walk. Send $k$ to infinity.

If $b\ge n/200$, (4) gives $\mathbb E V\le C R-b$ since the expected maximum number of forward marks is $O(R)$. As $|s|\le n$ and $\gamma\le C h$, this proves (6) including nonpositive $s$. In the remaining skew case $s>.99 n$ and $2\sqrt{x_+y_+}\le \sqrt{15}\,n/4$ (maximize with $x+y\le n$). By (3) and the rare-event estimate,
$$
 \mathbb E V\le\lambda\sqrt{15}\,n/4+C R^{1-a}
                 +C n\exp(-cR^\xi).
$$
Use $V\le n$ on failure and $1/h\le R^{1/12}$ at this top scale. Since $\sqrt{15}/4<.99$, the lower estimate on $\gamma$ gives (6).

### Endpoint lists and concentration

A skeleton specifies a total length $N\le4m$, starting point $(0,0)$, endpoint $(m,m)$ and the successive positions after each full $n$-step block. Ignore unrealizable lists for simple paths. The number $\mathcal N$ of lists satisfies
$$
 \log\mathcal N\le\log(4m+1)+(4m/n)\log((2n+1)^2).
$$
For each skeleton $\pi$ let $F_\pi$ be the maximum over its simple paths of the total number of marked forward steps **capped at $K$**, minus the backward count. Let $J_\pi$ count the skew full blocks. By summing (6), and bounding the last incomplete block by $n$,
$$
 \mathbb E F_\pi+c_1 R J_\pi\le2m\gamma+2n.
$$
This is an inequality for means of fixed optimizations, not a conditional estimate given the maximizing skeleton.

For every $t>0$,
$$
 \log\mathbb E\exp(t(F_\pi-\mathbb E F_\pi))\le Kt^2/2 . \tag{7}
$$
Here is a proof. For each edge set it to unmarked to obtain $F_i$ from $F=F_\pi$. Then $0\le F-F_i\le1$ and $\sum_i(F-F_i)^2\le K$: fix one optimizer, whose forward edges are distinct. If its count exceeds $K$, no single deletion lowers the capped score. Otherwise only its at most $K$ marked forward edges matter. These statements use that the backward count on the skeleton is fixed.

For $Z=e^{t F}$ use $\operatorname{Ent}(Z)=\mathbb E[Z\log Z]-\mathbb E[Z]\log\mathbb E[Z]$. On a product space this is at most the sum of expected one-coordinate entropies. Indeed split off one variable by the conditional entropy identity and use convexity of entropy as a functional of the positive function (by the log-sum inequality), then induct. For coordinate $i$, upper bound its entropy by
$\mathbb E_i[Z\log(Z/z)-Z+z]$ with $z=e^{t F_i}$, since the minimizing constant is the conditional mean. Use $u-1+e^{-u}\le u^2/2$ for $u=t(F-F_i)\ge0$. Thus $\operatorname{Ent}(Z)\le Kt^2\mathbb E Z/2$. Integrate the derivative of $t^{-1}\log\mathbb E Z$ from zero to prove (7).

Let $J_{\rm skew}$ count skew full blocks of the chosen optimum on the high-probability event above, zero otherwise. The expected maximum of $F_\pi+c_1 R J_\pi$ is at most
$2m\gamma+2n+\sqrt{2K\log\mathcal N}$ by (7) and the exponential sum bound. On the high-probability event this maximum dominates $U_m+c_1 R J_{\rm skew}$. Off that event the error in this comparison is at most $2m$ since a monotone skeleton is available. Consequently
$$
 \limsup_{m\to\infty}\frac{n}{m}\mathbb E J_{\rm skew}
 \le C\sqrt{\frac{\log(2n+1)}R}\le C h^4 . \tag{8}
$$
Here $\mathbb E U_m/m\to2\gamma$ at fixed $h$, and $R\asymp h^{-12}$. Thus even charging one unit per step of every skew block is affordable.

For clarity, before taking the limsup the comparison is
$$
 c_1 R\,\mathbb E J_{\rm skew}
 \le 2m\gamma-\mathbb E U_m + 2n + \sqrt{2K\log\mathcal N}+O(m e^{-c m h}).
$$
The square root divided by $m$ has limsup at most $C\sqrt{h\log(2n+1)/n}$. Multiplication by $n/R=1/h$ gives the first bound in (8); $h^6\sqrt{\log(1/h)}=O(h^4)$ gives the second.

## 4. Descending in scale and locating space for a replacement

At each scale $n=n_j$ use the grid of half-open $n$-squares on the plane, indexed by $\mathbb Z^2$. The patch for a grid square is the closed square from its lower corner minus $(4n,4n)$ to that corner plus $(6n,6n)$. Associate a path segment of $n$ steps with the patch for its starting vertex. The entire segment lies in that patch. Being a subwalk of the chosen optimum, it is optimal between its endpoints in the original grid. Thus (3) bounds it above if its patch is good; the lower monotone comparison also applies for balanced segments since the endpoint rectangle lies in the original grid as well.

Bisect a nonskew top block in step time down to scale $n_0$. We will use good segments along a branch only as long as all the ancestors used, starting with the top, have good patches. Every such segment is balanced and scores at least $R_j/3$.

To prove this, consider a balanced segment with a good patch. Put $R=hn$, $t=(x-y)/n$ for its displacement $(x,y)$ and $f(t)=\sqrt{1-t^2}$ on $[-1,1]$. By (3) it scores at least $\lambda n/2-C_1 R^{1-a}\ge R/3$, so its backward count is at most $C_2 R$. Moreover its score is at least
$$
 \lambda n f(t)-C R^{1-a},
$$
since $(x+y)/n=1-O(h)$, $|t|\le1/2$ and $h=O(R^{-a})$. For a child with a good patch the score is bounded above by
$\lambda(n/2) f(t_i)+C R^{1-a}$, with $t_i$ defined at child scale. This upper form holds for any displacement, using $x_+ y_+\le(n^2-(x-y)^2)/4$ at scale $n$. To use both child upper bounds we do not need either child patch to be good: the **parent** patch contains both subwalks and supplies the same upper bounds with the parent error.

Since $t=(t_1+t_2)/2$ and $f''\le-1$ in the interior, with continuity to the endpoints, comparison gives
$$
 |t_i-t|\le C R^{-a/2}. \tag{9}
$$
The top block starts with $|t|\le1/4$. The sum of the errors down a branch is bounded by $C R_0^{-a/2}/(1-2^{-a/2})$, taken below $1/12$ by fixing $R_{\min}$ sufficiently large. Each child's backward count is at most its parent's, so its coordinate sum divided by its length is at least $1-4C_2 h$. With $|t_i|\le1/3$ this ensures balance for small $h$. Induction proves the assertion.

### An empty box

Use a fixed grid of disjoint vertex boxes of side $l=\lfloor\delta/(10h)\rfloor$ vertices inside the original square, with consecutive groups starting at zero and any short final group dropped. A box owns all edges with both endpoints in it. For small $h$, every good balanced segment as above admits a rerouting of a score-zero gap through the lower and upper corners of an **empty** box.

Indeed the segment has at least $R/3$ forward marks. Among successive mark tails at least a third of the increments have both absolute coordinates at least $\delta/h$. Those with a large negative coordinate require at least $\delta/h$ backward steps apiece in disjoint time intervals, so there are at most $C_2 Rh/\delta$ of them. Thus a pair exists with both increments positive and at least $\delta/h$. The gap from the first head to the second tail spans at least $\delta/h-1$ in both coordinates. No backward step can occur in that connector with no forward mark, by optimality. Also no mark occurs inside its endpoint rectangle, since a monotone connection could collect it. The rectangle includes a full grid box, even near the boundary. Its corner traversal is feasible and the box is empty.

### Assigning a scale to each cluster

On the high-probability event of Section 3, select the disjoint clusters of Section 1 on the full walk. A cluster spans the step indices of its first through last marks, inclusive. Spans are disjoint because the four marks are consecutive. Ignore for now clusters that cross top cuts, lie in the final incomplete block or a skew block, or lie in a full block whose top patch is not good. For each remaining cluster consider the step at its span midpoint, rounding down. Descend in the block tree along that step. Stop at the last good segment on this branch before a child patch fails, or at scale $n_0$ if all succeed. Here failure means the particular child **on the branch** is not good.

At the stopping scale $n=n_j$ the cluster's span has length at most $2n+2$: otherwise the whole segment would fit between its first and last marks and contain at most four forward marks, contradicting the score bound for large $R_0$. Consequently all four marks are within $O(n)$ of the empty box found on the stopping segment. For $j>0$ there is a child square with a failing patch within $O(n)$ of the box, using distance between lower corners. We do not require the cluster to fit inside the stopping segment or the empty gap to lie inside the cluster.

## 5. Paying for the exceptional patches

At a scale $n$ let $Y_n$ be the number of distinct grid squares whose event $\mathcal B$ occurs and whose lower corner is within $A n$ of a walk of length at most $4m$ from the origin. Take the maximum of this count over such walks. Here $A$ is any fixed sufficiently large constant and distances can be taken in $\ell^1$. Then
$$
 \mathbb E Y_n\le C\left(1+\frac{m}{n}e^{-c R^\xi}\right) . \tag{10}
$$
Color the grid by residues of both indices modulo 12. Within a color the patches are disjoint, hence their events are independent. For one color, order $k$ distinct such squares by encounter along a witnessing walk. In grid units the indices, starting at the origin, have total travel at most $4m/n+2Ak$. Each ordered tuple has probability at most $\theta^k$ for its bad events, where $\theta=C e^{-c R^\xi}$ bounds a single event. Weight the increments as in (4). For $s=\theta^{1/4}$ the union bound is
$$
 e^{4sm/n}\left(C\theta s^{-2}e^{2As}\right)^k\le e^{4sm/n}2^{-k}
$$
after increasing $R_{\min}$. Sum tails starting at a constant times $1+sm/n$ and sum over colors to get (10), changing constants in the exponential. The estimate also holds if the maximizing walk is chosen after seeing all the marks.

We now bound the ignored clusters. Top cuts cost at most $4m/n_J+1$ clusters since spans are disjoint. The incomplete block costs at most $n_J$ and skew blocks at most $n_J J_{\rm skew}$. For full blocks whose patches fail at the top, even repeated visits to a single grid square account for at most $C n_J^2$ clusters: all their marked edges lie in its patch and the full path is simple. Hence this cost is bounded by $C n_J^2 Y_{n_J}$. By (8) and (10), the limsup of the expected total of ignored clusters divided by $m$ is $O(h^4)$. In fact $1/n_J\le h^{13}$ and $n_J e^{-c R_J^\xi}=O(h^4)$. The complementary low-probability event in Section 3 can be discarded throughout for the gain itself by $0\le U_m-M_m\le2m$.

## 6. Surgery and counting preimages

Fix a scale $n=n_j$ and let $X_j$ count the clusters assigned to this scale (zero off the event of Section 3). Use deterministic tie breaking for the optimum, the clusters and the empty boxes. Work on the finite product of edge marks, including any extension needed by the patches. Given a counted cluster, perform the following operation.

* Erase its four marked edges.
* In its empty box insert five marked edges forming a monotone chain. There are at least $c l^{10}$ distinct choices: take five small disjoint diagonal subboxes, ordered strictly in both coordinates, and one internal east edge in each.

The erased edges are not internal to the empty box. The original walk, rerouted in the gap, scores at least $U_m-4+5$ in the resulting configuration. No cancellation or independence of gains from different surgeries is assumed: we perform only **one** surgery at a time. Every new optimum must traverse at least one inserted edge forward, since without such a traversal its score could not exceed the old optimum. In particular the deterministically chosen new optimum visits the box. Also for $j>0$ a child patch near the box has event $\mathcal B$ in the **new** configuration, by undoing the at most nine edits there.

Let $Z_j$ count boxes visited by the chosen optimum which, if $j>0$, are within $O(n_j)$ of a grid square at scale $n_{j-1}$ having event $\mathcal B$. Use the fixed distance allowance from Section 4. Count each box once. Given a resulting configuration and such a box, the five inserted marks are determined: these are all its internal marks. For the four erased edges there are at most $C n^5$ possibilities, since the first tail has two free coordinates in a region of side $O(n)$, and each subsequent tail has only one free coordinate, with bounded choices in the common constrained coordinate. Orders, orientations and the choice of axis cost at most constant factors. These data determine the original configuration, hence the original path and selections; the ordered four distinct marked edges identify the counted cluster uniquely.

Each operation increases the number of marks by one, so the original probability divided by the resulting probability is $(1-q)/q$. Counting all operations with the original probabilities gives
$$
 c l^{10}\mathbb E X_j\le C n^5\frac{1-q}q\mathbb E Z_j,
 \qquad
 \mathbb E X_j\le C R_j^5 h^3\mathbb E Z_j . \tag{11}
$$
Here $n=R_j/h$, $l\ge\delta/(20h)$, so $n^5 q^{-1}l^{-10}\le C R_j^5 h^3$. This accounts for the probability of the input pattern without treating a path-dependent event as independent of the path. In particular, the expectation on the right is with respect to the ordinary product measure, **not** a conditional law given occurrence of a surgery.

A walk of length at most $4m$ visits $O(1+m/l)$ boxes by splitting every $l$ steps. For $j>0$ each exceptional child square has at most $C(n_j/l)^2\le C R_j^2$ boxes within the allowance. Apply (10) to the new walk at child scale. The contribution of walks longer than $4m$ is negligible after division by $m$ at fixed $h$, using the exponential estimate of Section 3 and the total number of boxes. Thus
$$
 \limsup_{m\to\infty}\mathbb E Z_0/m\le C h,\qquad
 \limsup_{m\to\infty}\mathbb E Z_j/m\le C h R_j e^{-c R_j^\xi}\quad(j>0).
$$
Here the bottom scaled size $R_0=h n_0$ lies between $R_{\min}$ and $R_{\min}+h$.

There are only finitely many scales at fixed $h$. Inserting these bounds in (11) gives
$$
 \limsup_{m\to\infty}\frac1m\sum_{j=0}^J\mathbb E X_j
 \le C h^4\left(R_0^5+\sum_{j\ge1} R_j^6 e^{-c R_j^\xi}\right)\le C' h^4,
$$
where for this sum extend the dyadic sequence indefinitely. Its bound is uniform for small $h$. Add the ignored clusters of Section 5 and apply (2). Since $h^4=q^2$ this proves the theorem.

## References and scope

1. Jianrui Zhang, [High-Density Oriented Percolation Flows and the Discrete Hammersley Process](https://arxiv.org/abs/2612.20385v1), Proposition 2.3, §§4–6 and Appendix A. We address §6.3, item 1. The coarse path count, two stationary rules and slab approach are related to those in this reference. We do not require a convergence rate for the volume limit.
2. A.-L. Basdevant, N. Enriquez, L. Gerin and J.-B. Gouéré, [Discrete Hammersley's lines with sources and sinks](https://doi.org/10.30757/ALEA.v13-02), Theorem 3.1, Model 1.
3. X. Zhang and Z. Cui, [Physics Commons proposal 2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454), [grid conventions](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/README.md), [marked lists](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lists.md), [switching lower bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lower.md).

The upper proof uses neither simulations nor the previous lower calculation. The bounds are asymptotic, not intended to give useful numerical constants.
