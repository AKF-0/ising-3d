# Reconstructing the zero-field series from three directions

[AKF-0](../README.md) · [Verification script](../scripts/verify.py)

The [manuscript](../paper/cubic-reconstruction.pdf) gives the derivation and examples. To rebuild it from [source](../paper/cubic-reconstruction.tex), run `latexmk -pdf cubic-reconstruction.tex` in `paper/`.

## Count intervals along lattice lines

Use a plus background. A finite set of down spins meets each line parallel to a coordinate axis in disjoint intervals. Each interval breaks two bonds along that axis. If the total interval counts are $i,j,k$ and $X,Y,Z$ are the three values of $e^{-4K_\mu}$, the weight relative to the background is $X^iY^jZ^k$. Write $\Phi$ for the logarithm per site after removing the background term. In the isotropic model,
$$
p=-\beta f=3K+\Phi(y,y,y),\qquad y=e^{-4K},\qquad
a_b=b[y^b]\Phi(y,y,y).
$$
All identities below concern formal low-temperature coefficients. A single down spin gives $a_3=3$. Two adjacent spins give three orientations and $a_5=15$. At order six the log subtraction matters. Per site the excluded pairs consist of three nearest-neighbour pairs and half a coincident pair, giving $a_6=-21$.

The [scalar table](../data/zero_b32.csv) lists $b$, $a_b$ in column bA, $4a_b$ in energy, and the Euler product exponent $w_b$ in primitive. In these conventions the exchange energy per site in units of $J$ is $-3+\sum_b4a_by^b$. Logarithmic differentiation of $e^{\Phi(y,y,y)}=\prod_{d\ge1}(1-y^d)^{-w_d}$ gives $a_b=\sum_{d\mid b}d w_d$. Checking this relation through order 32 tests table consistency. It cannot independently validate the high orders.

## Why seven directional orders suffice through 23

Put $F_{kij}=[Z^kX^iY^j]\Phi$. The [directional table](../data/oriented_k7.csv) stores $h_{kij}=kF_{kij}$ at $m=i+j\le22$ and $1\le k\le7$, omitting zeros. Only $F$ is symmetric in all three indices. Sorting the indices gives
$$
 a_b=b\sum_{\substack{1\le k\le i\le j\\ k+i+j=b}}
 \#\operatorname{Orb}(k,i,j)\,\frac{h_{kij}}{k}.
$$
The orbit contains 1, 3 or 6 distinct permutations. The smallest index is at most $\lfloor b/3\rfloor$. At $b=24$ the triple $(8,8,8)$ first falls outside this coverage.

## Summing heights and testing poles

The [rational functions](../data/rational_k8.json) represent $H_k(v)=k[Z^k]\Phi(v,v,Z)$ for $1\le k\le8$. Polynomial arrays run from constant term upward. For example, a straight column of arbitrary positive height gives $H_1(v)=v^2/(1-v^2)$. Every entry in poles maps a root order $n$ to the multiplicity of the cyclotomic factor $\Phi_n(v)$ in its denominator.

For each supplied function the script reconstructs the denominator from these factors and checks that the numerator does not cancel any of them. It also checks the coefficients against the directional sums wherever supplied. The largest root order is $k+1$ and the corresponding pole is simple. This supports the proposed first appearance of primitive $n$th roots at $k=n-1$ for $n\ge2$. The finite tables do not prove the general claim. These poles concern a directional expansion with independent couplings. Setting all three variables equal can combine contributions from different orders.

## Inverting interval projections

The [projection table](../data/residues.csv) records the sums obtained by grouping down spins into vertical intervals. Overlap on adjacent columns alters the horizontal boundary. On the same column, intersecting or touching intervals cannot represent distinct maximal intervals. The connected expansion groups terms by the graph of their interactions. The columns from series_parallel through K5 are signed contributions, including corrections for the graph classes with four and five labels. Their sum is scale times $(R-c)$ with scale $=(k-1)!$.

Here is an algebraic check of these data that avoids enumerating the graphs. At fixed $k$, write $r=2k-1$, $w_d=(-1)^d\binom rd$ on $0\le d\le r$ and zero elsewhere, and $c=-\mathbf1_{i=j}w_{r-i}$. With nonpositive indices understood to give zero, the projection is
$$
 R_{kij}=c+\sum_{d=0}^r w_d
 \left(h_{k,i-d,j-d}-h_{k,r-j-d,r-i-d}\right).
$$
The first sum extracts a coefficient after multiplication by $(1-XY)^r$. Reflection preserves $i-j$ and replaces $i+j$ by $2r-i-j$. On the triangular region $k\le i\le j$, the term with $d=0$ in the first sum has coefficient one. Every other term has smaller total degree since $i+j\ge2k>r$. Sort the smaller triples, read their already recovered $F$ and multiply by the original $k$. This gives a triangular inverse.

The script compares all 252 projections with the directional data. It then passes only 147 triangular values to the inverse. They recover the coefficients through order 17, including $a_{17}=11334750$. This release supplies the tables and their reconstruction checks. It does not regenerate the input graphs or establish a polynomial-time algorithm for the full free energy.
