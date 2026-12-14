# Rational Gram proof

Let $G=\operatorname{per}(A)-\sum_{\sigma\in H}\chi(\sigma)\prod_i A_{i,\sigma(i)}$. We prove $G\ge c\prod_i A_{ii}$ for the following cases. The character is extended by zero. Inverse permutations give the same product, so only the real part matters.

|Case|Order|Group and character|Certified c|Gram rank|
|---|---:|---|---:|---:|
|A4|4|Even permutations; real part 1 on the Klein four group and −1/2 on 3-cycles|3/2|3|
|C5|5|Translations, trivial|6|16|
|D5+|5|Slopes 1 and 4, trivial|5|16|
|D5-|5|Slopes 1 and 4, values 1 and −1 respectively|7|16|
|F20_0|5|All slopes, trivial|6|16|
|F20_2|5|All slopes, values 1 on 1 and 4, −1 on 2 and 3|4|16|

At order five the maps are $j\mapsto aj+b$ over the field of five elements, with all translations $b$ and the listed nonzero slopes $a$.

## Reduction

Write the real PSD matrix as a Gram matrix of planar vectors, padding with zeros when necessary. A zero vector makes every term vanish. Otherwise rotate the first vector onto the horizontal axis. When the horizontal coordinates $h_i$ are all nonzero, divide each vector by its own $h_i$ to obtain $(1,0),(1,x_1),\ldots,(1,x_{n-1})$. Each original permutation product equals its normalized counterpart times $\prod_i h_i^2$, since each index occurs once at either end of an edge. This also holds for the diagonal product. The omitted configurations follow by continuity in the planar vectors.

## Exact coefficient identities

Put $x_0=0$ and let $z$ list $x^u$ for binary vectors of length $n-1$ in lexicographic order. For each permutation, expand $\prod_i(1+x_ix_{\sigma(i)})$ by choosing a subset of edges. Its indicator $s$ must have $s_0=s_{\sigma^{-1}(0)}=0$ for a nonvanishing term. The exponent at $j>0$ is $s_j+s_{\sigma^{-1}(j)}$. Sum the weights $1-\Re\chi(\sigma)$ for each resulting exponent and subtract $c$ once for each exponent $2u$. Denote the resulting coefficients by $b_e$.

For the full symmetric matrices in `submission/proof.json`, `verify.py` checks over the rationals, including zero coefficients,

$$\sum_{u+v=e} Q_{uv}=b_e\qquad(e\in\{0,1,2\}^{n-1}).$$

These are 27 or 81 equalities per case, using ordered pairs. Thus the normalized difference after subtracting the claimed margin is exactly $z^TQz$.

## Positivity

For a positive leading pivot $d$ and remaining column $w$, completing a square gives $d(z_1+w^Tz_{\rm rest}/d)^2$ and residual matrix $B-ww^T/d$, where $B$ is the trailing block. A zero pivot is removed only if its remaining row vanishes. Exact rational elimination gives the positive pivot counts in the table and no negative pivots. This proves nonnegativity without any tolerance. For A4 the same identity can be read directly as

$$18+\tfrac12(3+x_1x_2+x_1x_3+x_2x_3)^2+\tfrac92(x_1+x_2+x_3+x_1x_2x_3)^2.$$

The five larger matrices are positive definite; the constants are lower bounds, not claims of optimality.
