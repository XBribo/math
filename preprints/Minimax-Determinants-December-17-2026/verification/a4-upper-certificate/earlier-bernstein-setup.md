# MO-82721 order four: reduced seven-mask proof of the large-width branch
December 16, 2026. Verifier: mo82721-a4-v090-direct.js. This is a separate simplification of the .09 certificate, not a change to the independently verified fallback version. Keep the v5 Hadamard setup, the four-run lemmas and the first range of mo82721-a4-small-nine-dec16.md only. Drop the second range (cross-product refinement), since the present proof begins at \(m=31/500\).

\paragraph{Widths \(m\ge31/500\).}
Reflect the labels about zero if necessary so that a minimum-width packet lies in position \(k=1\) or 2. Apply the restricted orientation in all four rows; the centered shapes and their first-column corrections thus lie in the five-vertex hull described above. Write \(D\) for this arrangement's determinant in the transformed model. For \(j=1,2,3\), let \(E_j\) be the determinant obtained by negating both the first coordinate and the \(j\)-th centered coordinate of row \(k\). This is realizable up to an overall sign: negate the model row and use an allowed permutation flipping the other two centered signs.

Suppose all four absolute determinants exceed \(v=9/100\). Choose \(\sigma_j=\pm1\) so that \(\sigma_jE_j\) has the sign of \(D\). If all signs are negative, the quantity
\[
 A=(D-E_1-E_2-E_3)/4
\]
has magnitude greater than \(v\). But by linearity this is exactly the first-column term in row \(k\)'s expansion. The normalized centered triple determinant is at most \(1/6\), so
\[
 |A|\le\frac{2}{6}\left(\frac{2-m}{3}\right)^3
 =\frac{(2-m)^3}{81}<v.
\]
For the other seven sign patterns the certificate finds nonnegative integer weights \(b=(b_1,b_2,b_3)\) in
\[
 \{(0,0,0),(0,0,4),(2,0,2),(0,2,2),(2,2,2),(1,0,1)\}
\]
satisfying
\[
 \left|\left(1-\frac{\sum_j b_j}{8}\right)D+
            \frac18\sum_{j=1}^3 b_j\sigma_j E_j\right|\le v .
\]
This is impossible for our choice of signs. The weights may depend on the width simplex and the sign pattern.

\paragraph{Verification of the seven masks.}
The checker enlarges the width domain to \(0\le w_k\le w_i,\ \sum_iw_i\le2\). Its vertices are the origin, the all-\(1/2\) vector and \(2e_i\) for \(i\ne k\), as one sees by writing the independent nonnegative variables \(w_k\) and \(w_i-w_k\). For fixed widths the tested linear combination is separately affine in every augmented shape and in the five gaps between packets and at the interval ends, whose sum is \(2-\sum_iw_i\). Thus we check the \(5^4\) shape tuples and the five positions of the entire gap.

Write \(V_i=6\) times the centered row shape, \(z_i=6\zeta_i\). For \(D\) take \(s_i=1\); for a toggle use \(s_k=-1\) and the appropriately flipped \(V_k\), leaving \(z_k\) unchanged. In one-based indexing put
\[
 c_i=(-1)^{i+1}s_i\det(V_\ell)_{\ell\ne i}.
\]
The coefficient vector of this determinant in the five quantities
\(2\widetilde u_i\prod_{\ell\ne i}w_\ell\) and \(\prod_\ell w_\ell\)
is
\[
 (6c_1,6c_2,6c_3,6c_4,-\sum_i z_i c_i)/6^4.
\]
The verifier forms the indicated weighted coefficient vectors with denominator \(8\cdot6^4\), replacing their entries by absolute values to allow every midpoint sign.

For each gap position, the five width expressions are products of four affine factors. Their degree-four mixed Bernstein coefficients on a simplex are given by summing over all 24 assignments of four vertex arguments to those factors, then dividing by \(24\). The script enumerates all 70 multisets of four arguments from the five simplex vertices. Taking absolute values of these width coefficients, it checks each dot product with the nonnegative weighted shape vectors. The Bernstein convex-hull property extends the bound throughout the simplex. Uncertified simplices are bisected along a longest edge, measured in the four widths and total gap.

At mesh denominator \(Q=16\), all dot-product denominators are \(8\cdot6^4\cdot24 Q^4\). The script uses only exact integers: each shape numerator is bounded by \(8\cdot4\cdot6^4\), each mixed width numerator by \(24(2Q)^4\), and
\[
 100\cdot5\cdot(8\cdot4\cdot6^4)\cdot24(2Q)^4<2^{53}.
\]
All pre-comparison intermediate integers also lie below this threshold. A nonintegral midpoint is an explicit failure. The two initial simplices pass with 7 nodes, 4 leaves, maximal depth 2, and 9 nodes, 5 leaves, maximal depth 4, respectively. This proves the large-width branch.
