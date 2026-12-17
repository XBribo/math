# A4 high-width .08: signed Bernstein and asymmetric cofactor transport

Private author proof, see corrected midpoint-sign note for ordinary masks. Set tau=.08. This proves all inputs whose smallest width m among the four consecutive sorted quartets satisfies m>=.060. This does not assert any remaining low/middle width range. The exact replay combines three parts.

## 1. Seven ordinary toggle masks

Use exactly the restricted augmented shape hull, two width simplices, convex weights, and reflected choice of minimum row from the vetted .08499 proof. The essential strengthened inequality is to take the absolute value of the SIGNED Bernstein dot product, not to add absolute magnitudes coordinate by coordinate. For a fixed width simplex and weights we evaluate the same affine linear combination in all four shape vertices jointly and at each of the five positions of all gap mass. For every degree-four Bernstein coefficient, the exact dot product of its five signed width expressions against the five signed shape coefficients must have absolute value <=.08. Convexity of Bernstein interpolation and separate affinity then proves the bound jointly; no termwise triangle inequality is needed. The arithmetic is exact Q=64. Signed numerator comparisons use Number integer products under the explicit per-table max-absolute guard, and the rational threshold is floored by BigInt. Two exact runs: k=0 129 nodes, 65 leaves; k=1 33 nodes, 17 leaves; both depth 9, all seven masks covered.

## 2. Exceptional selected mean: center cofactor radius <=.137

In the exceptional orientation signs the selected T-mean term exceeds tau. As before write a,b,c for the other widths, in physical packet order, and v_i for their original six-scaled-down normalized contrast shapes in the five-vertex augmented hull. Then
   |det(v_1,v_2,v_3)| > H=tau/(2abc),  abc>.24.
This uses |h_T|<=2 and the vertex determinant bound 1/6. Also .4<a,b,c<.93, .060<=m<.136 (use a+b+c<=1.94, monotonic product AM-GM bound and (2-.136)^3/81<tau).

For ANY reorientation of those three rows, let g be the centered cofactor vector for T and K=m||g||. Instead of bounding cross-product lengths by products of lengths, use max cross-product length L(v,w) over signed coordinate permutations of one argument. This is separately convex and bounds EVERY physical orientation. Retain the physical ordered midpoint centers: write u_i for their three midpoints, widths w_i and augmented skew correction zeta_i>=0. Then
   K <= U=m sum_i (2|u_i|+w_i zeta_i) w_j w_k L(v_j,v_k).
This expression is separately convex in each augmented shape (that row contributes either its affine correction or a separately convex cross term). Since original selected normalized determinant has sign eps and magnitude >H, add the positive penalty .3(eps det(v)-H). The resulting separately convex expression can be bounded by vertex triples. At each vertex use absolute determinant for the penalty and an exact rational ceiling of the maximum pair cross norm, verified against all permutations/sign choices.

For fixed widths the absolute midpoint terms make this expression convex in the four gaps of the remaining three physical interval packets, including the omitted width-m packet in the gap budget. The whole gap mass can thus be placed at one of four boundary positions g. At that vertex, twice the midpoint of packet i is -2+2(sum prior widths)+w_i before the gap, and 2-2(sum later widths)-w_i after it. These narrow signed bounds substantially beat independent extreme midpoint caps. On 0.005 width boxes record outward midpoint intervals for all four positions, upper-bound m by min(.136,2-minus-sum-lower-widths), and lower-bound H from the upper width product. Exact integer replay tests 78,783 boxes, proves K<=.137<sqrt(3)tau, and keeps a strictly positive least scaled integer margin 766991242304. All sums and denominator floors are exact. Note this bounds K for ANY NEW orientation after observing large mean for the OLD restricted orientation.

## 3. Improved T rounding when the optimized mean is <=tau

Optimize the orientation of the three other rows. If its absolute T-mean term A is <=tau, leave that orientation and vary T. Take A>=0 by global determinant sign. Let x be T's normalized outside-gap ratio; its normalized contrast magnitudes are (1-x,x,v), 0<=v<=x<=1/2. If x>=1/6 then its norm is <=sqrt(3)/2, since (1-x)^2+2x^2<=3/4. Hence usual cofactor radius R<=sqrt(3)K/2<=3tau/2, and the prior uniform-permutation covariance/negative-residual rule proves the bound.

If x<=1/6, assign T's largest contrast to the smallest absolute coordinate a of g and let b,c be the other magnitudes. Put L=(1-x)a and let U,V be magnitudes of the remaining dot-product terms, U+V<=x(b+c). Relative physical contrast signs comprise either the even or the odd parity class after accounting for signs of g and global orientation. In the even-negatives case choose -L+|U-V| if nonpositive (its modulus <=L), and otherwise choose L-U-V<0, of magnitude <=U+V. In the odd-negatives case choose -L+U+V if nonpositive (modulus <=L), otherwise all negative has magnitude less than 2(U+V). All these chosen negative magnitudes are <=||g||/sqrt(3), since a<=||g||/sqrt(3), 2x(b+c)<=sqrt(2)||g||/3 and x<=1/6. Cases of zero coordinates cause no problem (use either parity or continuity). After multiplying by m, a legal r in [-K/sqrt(3),0] combines with 0<=A<=tau to give |A+r|<=tau. This lemma applies in any width range where K<=sqrt(3)tau, not only this exceptional branch.

## 4. Optimized mean still >tau: new aligned-mean regroup

Set a,b,c to the widths now ordered by the respective normalized outside-gap ratios x<=y<=z, not physical positions, and call the packets X,Y,Z. The standard contrast orientation lemma implies
   H=tau/(2abc)<F(x,z), H<1/6, y<z-H/(1-x),
where F=z(1-x)(z-x)/(1+z-2x). Again the widths are between .4,.93 and m<.136. On this domain H>.1479, so x<.068, z>.465 by monotonicity of F. A useful simultaneous bound is
   x+1-2z <= 4(1/6-H).
Indeed put d=x+1-2z; then F=((1-d)^2-x^2)(1-x)/(2(3-d-3x)). Subtract its numerator from 2(3-d-3x)(1/6-d/4); the resulting polynomial is d/6-d^2/2-dx/2+d^2x+x^2-x^3 >=0, since d+x<1/3. This retains joint x/z information rather than treating their extremes as simultaneous.

Use the prior nonconsecutive physical pair cover: top couples take both outside X pairs, a shortest adjacent T pair, and the Z middle pair; bottom couples take the two remaining T labels, the two remaining Z labels, and the two Y outer pairs. Replacing each row couple by its mean row and signed difference row preserves determinant modulus. Let
   P=2ax, q=c(1-2z), t=m/3, Y=2by, S=m+Y.
The first two are total X top gap and Z top gap, t bounds T top gap, Y is total Y bottom gap. Let d1>=d2>=d3>=d4 be actual top gaps. Align the largest top gap with the bottom Z gap (exactly c). For the cofactor corresponding to d2 choose this bottom Z sign to oppose the other terms; C1 is unaffected since that determinant excludes this column. Thus |C2|<=2 max(c,S), and |C3|,|C4|<=2(c+S). Finally top signs are independent, so some determinant modulus is at most the largest individual d_i |C_i|. Useful exact bounds:
   d2 <= max(P/2,q,min(P,t)),
   d3 <= max(min(P/2,t), min(P/2,q), min(P,q,t)).
These follow by considering the pair/triple generating the respective order statistic; the smaller of two X gaps is <=P/2. Bound min(P/2,q) and min(P,q) by the harmonic quantities L/(1/a+1/c) and L/(1/(2a)+1/c) respectively, where L=4(1/6-H).

### First cofactor with an aligned T and sorted Y assignment

If the largest top gap lies in T or Z, generically |C1|<=2m+(2-m)Y (as in the prior middle alternate: bottom means obey |mean_j|<=1-gap_j/2). Then d1 is bounded by max(q,t).

If instead it lies in X, leave the leftover Z bottom pair aligned with it. ALSO put the bottom T pair in the same column as the top T pair. Match the two Y bottom means in sorted order to the remaining X top mean and Z top mean. Each Y mean differs from its assigned top mean by at most 2-k, k=min(a,c,b/2). To verify: on opposite sides of Y, match each with nearest Y outside pair, whose mean is at least b/2 away from the other Y endpoint. On the same side of Y, the farther top mean is paired with that near Y outside mean; the nearer top mean is at least the width of the other X/Z packet inwards from its extremal cube endpoint because X and Z are disjoint ordered intervals. Reflection gives the corresponding statement on the other side. The aligned T top/bottom means differ by at most m. For a 2x2 mean minor on T and one other column j this implies modulus <= m+|Y_mean_j-top_mean_j| <= 2+m-k. For the minor on the two non-T columns their bottom means are both Y outside means: the sum of their moduli <=2-b/2 (if same sign use the Y actual extrema; if opposite use gap<=b<=.93<4/3). Therefore
   d1|C1| <= P[(2-b/2)m+(2+m-k)Y].
This is the new spatially aligned cofactor transport, not generic 2 times a gap sum.

### Exact small adaptive grid

The replay starts with 0.01 boxes over [.4,.93]^3, and splits all coordinates of a failed box by halves, depth at most two. In a width box, cap abc by its EXACT maximizer under sum<=1.94 and the three box intervals: positive product rises to maximal sum, then the maximizing widths are the three copies of one common level clipped to their intervals (equalize any two unsaturated widths). Check the six endpoint intervals to solve the linear level equation, and round this product up in raw 1/4000 units. From its bound rationally round H down to 10^-6, and bound x above and z below by 10^-4 outward root bisection from F(x,.5) and F(0,z). The largest-gap X term can use the improved Y upper 2b(.5-H/(1-x)); the whole term as a function of x is increasing up to .068 (differentiate x times the bracket; 1-2H/(1-x)^2>0). For the other terms the simpler Y<=2b(.5-H) suffices. Bound other factors by appropriate box endpoints and m by min(.136,2-minus-sum-lower-widths). The generic first term 2m+(2-m)Y increases in m within these domains. Every calculation is exact rational/guarded integer arithmetic. Calls 150757, accepted 14333, infeasible 136189, depth 2. Largest three accepted upper bounds are approximately .0799993243721, .068175, .079951968, all strictly below tau. The exact below-target comparisons check every accepted leaf; no floating output controls the algorithm.

This completes all high widths: seven ordinary masks and the exceptional large mean, whether optimized mean is small or remains large. The low widths must be supplied separately.

Combined replay: mo82721-a4-v080-high-width-dec17-audit.js.
