# Unconditional order-four upper improvement to 8987/100000=.08987

This is the REAL global A4 upper, not a bound on a fixed portfolio or positive-volume chart. Every sorted 16-entry input in the unit cube is included. Gains come from tightening the legal four-run reduction, retaining the exact squared cofactor spectral maximum (rather than its rounding to 2), and a fresh exact large-width verification. The earlier .09 should be retained externally until the audit returns.

Use
  B=8987/100000,  d=B/4,  m0=31/500,  L=427/500.
Let m be the smallest width among the four consecutive sorted quartets. The three ranges m≤d, d<m<m0, and m≥m0 are covered below, with no missing equality case. All numerical comparisons referenced below are checked in exact rationals in the standalone replay mo82721-a4-v08987-global-audit.js. The only retained earlier structural ingredient is the augmented five-vertex Hadamard hull and the high-width sign-toggle framework from the .09 proof; its verifier is rerun at a smaller exact cutoff .089 for all seven non-exceptional masks.

## 1. Exact four-run branch with the changed constants

It suffices that some four labels have all three successive gaps ≤d; in particular this holds when m≤d. First suppose there is also a disjoint pair of gap ≤d. Reserve these four labels A and that pair B'. Among the remaining ten take the smallest adjacent gap g and its pair. In the remaining eight choose two disjoint adjacent pairs with least possible maximal gap K. At most two gaps of the seven are <K (any three edges of a path include two disjoint edges), hence at least five are ≥K and at most one of these was created by deleting the g-pair. Thus 4K+5g≤2. The remaining labels are g-separated, so any chosen pair's mean has modulus ≤1−g/2; of the four labels not yet placed in their K pairs at least two have modulus ≤1−g.

Fill top rows [A,A,B',x] and [A,A,B',y] with y−x=g and average over the A and B' positions. By row-exchange symmetry the top 2×2 minors not meeting the last column have zero mean, and the others are exactly g times the corresponding column means a,a,b. Thus the mean determinant up to sign is g times the 3×3 determinant with first row (a,a,b) and bottom two rows using the two K-pairs in their first two columns; put the two labels of modulus ≤1−g in their third columns. Reorient each K-pair independently. Subtracting their two columns decomposes that 3×3 determinant into two independently signed terms of absolute value at most K(2−3g/2), since |a|,|b|≤1. The min signed sum is at most the larger term. Therefore the absolute mean determinant is at most
   g(2−5g)(2−3g/2)/4.
For g≤17/125=.136 this is ≤g(2−5g)/2 ≤.08976, since g↦g(2−5g) increases up to .2. For g≥17/125, its universal maximum g(2−5g)≤1/5 gives ≤.0898. Both are <B. The averaging orbit is connected by swapping neighboring ranks within the four A labels or B' pair. Each exchange costs at most 8d in determinant (two speeds ≤d and all 3×3 cofactors ≤4 on the unit cube). If no arrangement scored ≤B, whose double is 8d, no orbit edge changes sign; all scores would then share the sign with magnitude >B, contradicting the mean bound.

If there is no disjoint d-pair, all remaining twelve pairwise adjacent gaps are >d. Group them into three consecutive packets of sizes four. Their widths sum ≤2−2d. Reserve the original four close labels as the first row, and average its permutations to a constant row of mean |a|≤1. Its determinant under the orthogonal Hadamard transform is bounded by
    2[(2−2d)/3]^3 · max(1/8,F(d/2,1/2−d/4)) < B,           (1)
where F(x,z)=z(1−x)(z−x)/(1+z−2x). To justify (1), for each normalized packet (0,l,1−r,1) write normalized contrast magnitudes (1−x,x,v), where x=(l+r)/2, v=|l−r|/2≤x. Since the width is at most 2 and all the gaps are >d, each x is at least d/2 and at most 1/2−d/4 (in fact the upper bound is deliberately loose). Reindex ratios x≤y≤z. The all-positive contrast determinant is (z−y)v_1−(z−x)v_2+(y−x)v_3, of absolute value ≤y(z−x). In the alternative put 1−x in the last contrast coordinate of the first row, with x then v in the first two. Its three expansion terms have magnitudes ≤(1−x)(z−y), xyz and xz(1−y); choose their signs to bound by the largest term. The last two are ≤1/8. Contrast-coordinate permutations and any signs up to an irrelevant overall row negation are induced by physical quartet permutations, since permutations act as S3 on the pairings and the double transpositions give all even sign flips. The two orientations together give the max of 1/8 and min{y(z−x),(1−x)(z−y)}, which is at most max(1/8,F(x,z)) by balancing those two linear functions of y. F increases in z and decreases in x. This proves (1) (using AM–GM for the product of widths) and the same averaging sign walk closes the four-run.

## 2. Intermediate widths: exact squared-cofactor spectral gain

Let T be the width-m quartet (d<m<m0), and a,b,c the other widths. Write S=a+b+c≤2−m. For fixed orientations of the other rows after the Hadamard transform, the determinant expanding along T is A+r, where A is its mean-coordinate term and r a centered dot product. Under all T permutations, E r=0, |r|≤R and E r²=R²/3, with R the product of its centered norm and its centered cofactor norm. The variance formula follows by the exchangeable covariance in the three-dimensional centered subspace. Each centered packet has norm at most its width by the elementary variance bound for numbers in an interval; the mean coordinate of a width-w packet has modulus at most 2(1−w/4) because it uses an actual minimum and maximum. Expanding the cofactor vector and taking its norm yields
  R≤2m(ab+bc+ca−3abc/4)≤2m(S²/3−S³/36).
For the last bound, if some width≥4/3 the coefficient of the product of the other two is nonpositive and the sum is at most S²/4; the same holds on a zero-width boundary. Otherwise any unequal widths can be averaged keeping their sum to increase the expression, since their product has coefficient 1−3 times the third width/4>0. Thus maximum occurs at equality or a boundary. The displayed upper increases in S≤2, so set S=2−m. It then increases for m≤m0: q(S)=S²/3−S³/36≥S²/4, q'(S)≤2S/3 give q(S)−m q'(S)>0 throughout. Replay bounds the endpoint R by <3B/2.

If some orientation gives |A|≤B, this R suffices: orient overall sign so A≥0. When A≥R−B, take r≤0 and A+r lies in [−B,B]. Otherwise E(A+r)²≤(R−B)²+R²/3≤B², since B<R≤3B/2. Thus suppose the mean-term orientation bound itself exceeds B. The same two-orientation contrast lemma as in §1 gives
  |A|≤2abc max(1/8,F(x,z))≤2abc max(1/8,1/6−5x/18),
with x the smallest of the normalized contrast ratios of the three other packets. The last bound follows by setting z=1/2; subtracting the resulting rational F from 1/6−5x/18 leaves 2x²/[18(3−4x)]≥0. The 1/8 branch is ≤2/27<B. Thus abc>3B and every width among a,b,c is <L=.854: if w≥L, then abc≤w(2−d−w)²/4≤L(2−d−L)²/4<3B (monotonic decreasing after (2−d)/3). AM–GM and the tangent lower bound to (2−m)^(−3) at m=d also give
   x < α−β(m−d),
   α=(18/5)[1/6−(27B/2)/(2−d)^3],
   β=(18/5)·3(27B/2)/(2−d)^4.
The tangent right side is positive on this interval, as replayed.

Use a DIFFERENT physical pairing. From T take the two outside adjacent pairs, and do the same from the packet with ratio x and width w. These four pairs fill the first two rows, with one pair per column; use independent uniform their four orientation signs. Their gaps δ_j obey
   ∑δ_j²≤m²+(2wx)²≤m²+[2L(α−β(m−d))]².
The last convex function is maximized at one endpoint d or m0. Put the other two packets of widths ≤L independently uniformly into the bottom rows. Using the mean and difference of the first two rows has determinant modulus one. Conditional mean row form M is fixed by the pair placements, and sign independence gives
   E det² = ∑ δ_j² E C_j²,
where each C_j is det(M',U,V) on the other three columns.

Here we retain the exact spectral maximum for this application. Each bottom packet can be extended to an interval of length L in the cube. By separate convexity of squared determinant in every bottom label, the expectation upper occurs at endpoint assignments. For an endpoint assignment with j upper endpoints, let μ be the quartet mean; the three selected entries of its uniformly permuted row have moment matrix α'I+ρ'J, with
   α'=j(4−j)L²/12,   ρ'=μ²−α'/4.
Coordinatewise it is bounded by one of (0,1), (L²/4,1−L/2), (L²/3,1−L+L²/6): for j=1,3 use |μ|≤1−L/4; for j=2 use |μ|≤1−L/2; j=0,4 immediate. For independent U,V and corresponding pairs (α',ρ'),(α'',ρ''), exterior-square contraction gives
   E det(M',U,V)²=2α'α'' ||M'||²+(α'ρ''+ρ'α'')||M'×1||².
Indeed the two isotropic factors contribute 2||M'||²; one all-ones factor contributes the squared cross norm; two all-ones factors give zero. Since M'∈[-1,1]³ the two squared norms are ≤3 and ≤8. Replacing ρ by its upper positive table entries bounds the result by the larger exact spectral table value 8L²/3, checked across all six unordered choices for THIS L. The strict rational replay verifies
   max_{m∈{d,m0}} [m²+[2L(α−β(m−d))]²]·(8L²/3) < B².
Thus the different packet pairing proves the intermediate branch for an arbitrary input with that minimum width.

## 3. Large widths, two complementary sign cases and exact integer checker

For m≥m0 retain the reduced seven-mask Hadamard proof with its five-vertex augmented hull and width simplex (documented in earlier-bernstein-setup.md). By reflection take a minimum-width packet at position 1 or 2. Let D be the oriented determinant and E_j the physical relative toggle negating both the mean coordinate and the j-th contrast coordinate of that packet (an allowable permutation up to irrelevant row sign). Suppose all four absolute values exceed B. Orient the E_j by signs making them agree with D. If all three signs are negative, their signed convex average with D is the first-column term
     A=(D−E_1−E_2−E_3)/4,
so |A|>B. But the normalized triple determinant bound 1/6 in the same hull gives |A|≤(2−m)^3/81≤(2−m0)^3/81<B. No new approximation in this exceptional sign mask.

For each of the other seven sign masks the EXACT checker recomputes the existing Bernstein argument with cutoff .089<B, taking one of the six allowed convex weights on each width subsimplex. As described in the prior proof, 625 augmented shape vertex tuples and five total-gap positions bound the separate affine variables; each width factor product is bounded by its multiset degree-four Bernstein coefficients. The integer checker changes the comparison multiplier from 100 to 1000 and target from 9 to 89, retains Q=16, and verifies the two complete width simplices. Counts: k=0 has 15 nodes, 8 leaves, max depth 4; k=1 has 9 nodes, 5 leaves, max depth 4. The safe exact integer bound is now verified with multiplier 1000 (still <2^53), and all low-branch inequalities are BigInt rational comparisons. The selected convex combination would have absolute value ≤.089, contradicting same-oriented magnitudes all >B.

Thus the entire cube satisfies a_4≤.08987. This is modest but unconditional and based on a tightened quantitative spectral step, not reclassification of one particular shape. The much smaller conjectural seven-cap lower remains far away.
