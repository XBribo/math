# Four-run limb at exact .08, including no disjoint close pair

Let d=1/50=.02. Any 16 labels in [-1,1] with four labels whose three successive own sorted gaps are ≤d admit |det|≤2/25=.08. This includes every minimum consecutive quartet width m≤.02.

With a disjoint pair of gap≤d, use the previously independently audited paired mean branch in paired-physical-lemmas.md: its absolute mean ≤2/(15√3)<.08 and its connected physical orbit's determinant jump ≤8d=.16. If all layouts in that orbit had |det|>.08 they could not change sign, contradicting the absolute mean bound.

Without a disjoint close pair, all adjacent gaps among the other twelve labels are >d. Divide those into three consecutive quartets; their widths total ≤S=2−2d=49/25 due to the two omitted (>d) seams. Let L be the largest width and δ=d/L. In each normalized centered Hadamard row, magnitudes (1−x,x,u) satisfy x≥δ, x≤1/2−δ/2, and u≤x−δ: indeed x is half the sum of the outside gaps divided by width, and x−u is their minimum divided by width. Order the three second magnitudes x≤y≤z and write the row third magnitudes u,v,w accordingly. The signed permutation group on centered triples gives arbitrary signs up to a harmless overall sign of the centered row. Thus the all-positive orientation is admissible in the mean determinant's absolute value.

The all-positive contrast determinant, up to sign, is
  (z−y)u − (z−x)v +(y−x)w.
Its positive part is at most (z−y)(x−δ)+(y−x)(z−δ)=(y−δ)(z−x); its negative magnitude is also at most (z−x)(y−δ). The existing second orientation from earlier-contrast-and-width-lemmas.md sets the smallest-ratio row as (x,u,1−x) and yields ≤max{1/8,(1−x)(z−y)} by its three free relative signs. Consequently the better mean orientation has absolute normalized contrast determinant at most
  max{1/8,G(x,z,δ)},  G=(z−δ)(1−x)(z−x)/(1+z−2x),
by balancing the two affine functions of y. The unshifted F=z(1−x)(z−x)/(1+z−2x) decreases in x and increases in z on this region (also direct derivative); G=F(1−δ/z) has the same monotonicities for z≥x≥δ. Using x≥δ and z≤(1−δ)/2 gives G≤(1−δ)(1−3δ)^2/[2(3−5δ)]. The bound weakens as δ decreases, directly from the separate inequalities or constituent factors. Actual packet widths exceed 3d.

Reserve the four close labels as one row, average over its physical permutations, and apply this best orientation to the other three rows. The absolute mean determinant is at most 2·product(widths)·max{1/8,G}. Its 1/8 branch is at most (S/3)^3/4<.08. For L≤S/3, cap the product by (S/3)^3 and use δ≥d/(S/3). For L≥S/3, bound that product by L(S−L)^2/4. Thus for the G branch it suffices to treat L∈[S/3,S], including the boundary case L=S/3.

Put t=50L. The desired strict inequality is
  (98−t)^2(t−1)(t−3)^2/[500000·t(3t−5)] < 2/25.
After clearing the positive denominator, this is P(t)>0 with ordinary ascending coefficients (86436,−345824,190177,−10991,203,−1). Here are the degree-five Bernstein coefficients TIMES 10 over two exact intervals covering t∈[98/3,98]:
  [32,48]: (29147240,10775656,6379880,35428200,123025000,289425000);
  [48,98]: (289425000,809425000,2098987500,4776237500,8996800000,11328800000).
Direct expansion checks the lists: if P(a+(b−a)v)=∑q_j v^j, Bernstein coeff k is ∑_{j≤k} q_j binom(k,j)/binom(5,j), and 10 clears every denominator. Every coefficient is positive. The averaged row's orbit is connected by swapping close neighboring ranks of its four reserved labels; each swap changes det by at most 8d=.16. Thus if all |det|>.08 the sign would be uniform, contrary to this strict bound on the absolute mean. No disjoint-pair and disjoint-pair branches together prove the complete low four-run limb.

This is a scalar gain from retaining the actual outside-gap defects u≤x−δ, not a new orientation heuristic or a floating scan. Intermediate m in (.02,.06) is separate.
