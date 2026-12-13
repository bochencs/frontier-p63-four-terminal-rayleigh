# A four-terminal Rayleigh certificate for independent arbitrary stars

**Theorem.** Let e=12 and f=34 be two edges of a finite graph. Suppose
deleting their four endpoints leaves an independent set. In the unrooted
forest measure with arbitrary nonnegative activities their covariance is
nonpositive. It is strictly negative for positive marked weights if two
outside vertices each have all four spokes positive. No bound is imposed
on their number or the cycle rank. In particular all disjoint pairs of
core edges of the join of K4 with an independent set are covered. This
is a **marked-pair** theorem, not a claim about every pair of spokes.

Write Z for the sum of activity products over acyclic subsets. For positive
marked activities, the sign of covariance is opposite to that of
$\Delta=Z_eZ_f-Z Z_{ef}$, subscripts denoting derivatives, since covariance is
$-x_e x_f\Delta/Z^2$ (for zero marked activity the covariance vanishes).
Multiaffinity makes the difference independent of the two marked weights,
which may be set to zero after differentiation. Parallel activities simply
add; even extra copies of 12 or 34 therefore do not matter. Loops are inert.

## Exact elimination

An outside vertex has spoke weights $x_1,\ldots,x_4$. Put $s=\sum x_i$,
$D=1+s$, $P=\prod x_i$. Divide Z by the product of D over all stars and
call the result F. For each star record the following increments:

$$y_{ij}=x_i x_j/D,\qquad g_i=\prod_{j\ne i}x_j/D^2,\qquad k=2P/D^3.$$

Sum these over stars, adding direct core edge weights to the y entries.
Use capitals Y,G,K for the totals. If $Z_4$ is the ordinary forest
polynomial on the core alone, then

$$F=Z_4(Y)+\sum_i G_i(1+\sum_{j\ne i}Y_{ij})+K.\tag{1}$$

Here is a derivation keeping track even of the scalar correction. Use
formal basis elements indexed by partitions of the four terminals. Rank
is four minus the number of blocks. Multiply by joining the partitions
if ranks add, otherwise give zero. This is associative: a rank deficit
cannot be recovered by further joins. This multiplication counts forests
under gluing because a connection among r terminals uses r−1 independent
merges and any redundant merge creates a cycle. Sum all coordinates at
the end. Denote pair, triple missing i, and full joins by $E_{ij},T_i,U$.
Write $B=\sum y_{ij} E_{ij}$. The normalized star has rank-zero term 1
(zero or one spoke), rank one B, each triple coefficient $\prod_{j\ne i}x_j/D$,
and rank three $P/D$. Compare it to

$$\exp(B+\sum_i g_iT_i) + (P/D^2) W + P(1-s)U/D^3,$$

where W is the sum of four triples minus the sum of three two-pair
partitions. The exponential terminates at rank three. In $B^2/2$ a triple
has coefficient $\prod_{j\ne i}x_j(s-x_i)/D^2$ and a two-pair partition
has coefficient $P/D^2$. In $B^3/6$ the full coefficient is $Ps^2/D^3$
by the four-vertex tree expansion (stars and paths), and the cross term
$B\sum g_iT_i$ gives $3Ps/D^3$. Thus the displayed expression agrees
rank by rank. W annihilates every positive rank: each pair completes two
triples and two two-pair partitions. Its coordinate sum is one. U likewise
annihilates positive ranks. Hence the corrections simply add, contributing
$P/D^2+P(1-s)/D^3=k$. Direct edges have factor $1+wE=\exp(wE)$.
Multiplication now gives (1).

## The difference

Arrange the cross weights as $X=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$
with rows 1,2 and columns 3,4. Let $r=(a+b,c+d,a+c,b+d)$ be the four
incident sums, $M=a+b+c+d$. Since (1) is multiaffine in the two effective
variables $Y_{12},Y_{34}$, its Rayleigh difference is independent of both,
even of their star contributions. Evaluating at both effective values zero gives
$F_e=1+M+r_3r_4+G_1+G_2$, $F_f=1+M+r_1r_2+G_3+G_4$ and
$F_{ef}=1+M$. The unmarked core polynomial is one plus all squarefree
monomials of degrees one through three in a,b,c,d (a four-cycle). Thus

$$\begin{aligned}
\Delta_F={}&(ad-bc)^2+ad+bc+ad(a+d)+bc(b+c)\\
&-\sum_i G_i(r_i+r_i^2)+(G_1+G_2)(G_3+G_4)-(1+M)K.
\end{aligned}\tag{2}$$

## Rank-one budgets

Index stars by h. Write $L=x_1+x_2,R=x_3+x_4$ for a star and set

$$m=LR/D,\quad p=x_1/L,\quad q=x_3/R,\quad
\lambda=L/D,\quad\mu=R/D,\quad\epsilon=1/D.$$

Zero L or R contributes no cross weight and no G or K term (at most an
increment to $Y_{12}$ or $Y_{34}$, which drop out of $\Delta_F$), and may
therefore be dropped from $\Delta_F$.
Put $v(z)=z(1-z)$, $u=v(p), w=v(q)$. The cross matrix for this star is
$X_h=m(p,1-p)^t(q,1-q)$; denote its entries by $a_h,b_h,c_h,d_h$.
The contributions to $(G_1,G_2)$ are $m\mu w(1-p,p)$ and to $(G_3,G_4)$
are $m\lambda u(1-q,q)$. Also $k=2m^2\epsilon uw$,
$\lambda+\mu+\epsilon=1$, $\lambda\mu=m\epsilon$.
Direct cross edges can be treated as separate terms with point-mass p,q,
mass equal to their weight, and $(\lambda,\mu,\epsilon)=(0,0,1)$.
The last product identity is then only needed multiplied by uw, which is zero.

Split the G-product in (2) into same-index and different-index terms.

**Quadratic part.** In $ad+bc-\sum G_i r_i-K$ the single-index terms
cancel: $2m^2uw(1-\mu-\lambda-\epsilon)=0$. For two distinct indices
h,j put $A=p_h+p_j-2p_hp_j$, $B=q_h+q_j-2q_hq_j$. Their combined
contribution including the different-index G-product, divided by $m_hm_j$, is

$$AB-A(\mu_hw_h+\mu_jw_j)-B(\lambda_hu_h+\lambda_ju_j)
+\mu_hw_h\lambda_ju_j+\mu_jw_j\lambda_hu_h.$$

It is affine separately in each budget simplex. At the two lambda corners
it is $B(p_h-p_j)^2$; at the two mu corners it is $A(q_h-q_j)^2$.
At one lambda and one mu it is $(A-u_{\lambda})(B-w_{\mu})$, subscripts
selecting the corresponding indices. Replacing either by an epsilon corner
just drops its subtraction in this factored expression; two epsilons give
AB. All are nonnegative since $A=u_h+u_j+(p_h-p_j)^2$ and likewise for B.
The general result is their convex combination with product budget weights.

**Cubic part.** Distribute $ad(a+d)+bc(b+c)$ as a sum of
$H_h=a^2d_h+b^2c_h+c^2b_h+d^2a_h$. For each h the mu share of H minus
the two row penalties $g_1r_1^2+g_2r_2^2$ equals

$$m\mu[(1-p)((1-q)a-qb)^2+p((1-q)c-qd)^2].$$

The lambda share minus the column penalties is its transpose (exchange
p,q and b,c and replace mu by lambda). The remaining epsilon share pays
for $Mk$ using the same-index G-product:

$$\epsilon H_h-Mk+m^2\mu\lambda uw
=\epsilon[(a-a_h)^2d_h+(b-b_h)^2c_h+(c-c_h)^2b_h+(d-d_h)^2a_h].$$

Indeed $a_hd_h=b_hc_h=m^2uw$, and the four entries sum to m. This proves
the weighted square decomposition. Two fully positive stars make the last
display strictly positive. Finally $\Delta=(\prod D)^2\Delta_F$, proving
the assertion. All identities are rational; the nonnegative weights in the
decomposition need not themselves be polynomial squares.

Nonpositive covariance also persists under deleting or contracting unmarked
edges by taking the corresponding zero or infinite activity limit of the law
(strictness need not persist in such limits).
For example split a shared marked endpoint into two copies joined by an
unmarked edge and then contract it to obtain the incident version when the
three endpoints cover all edges. The argument is for all activities, not
only the leading homogeneous terms or equal weights within a star.
