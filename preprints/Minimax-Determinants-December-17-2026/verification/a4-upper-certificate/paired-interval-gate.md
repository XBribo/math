# Deterministic signed paired-row classification and exact magnitude-box gate (A4)

This route is distinct from RMS or moment bounds: the signs are eliminated EXACTLY and the certified upper can exploit large-term cancellation of complementary Plücker coordinates. It supplies a finite portfolio checker on any shape domain, including potential universal interval/Bernstein covers.

Choose any partition of the 16 real inputs into two sets of four unordered pairs and match their pairs by any bijection. Put one pair from each set in each physical column. Let ℓ_i,h_i be pair means in the two sets, a_i,b_i≥0 their gaps (maximum minus minimum). Averaging/differencing respective row pairs has determinant modulus one; choosing signs σ,τ independently realizes
  |det[ℓ; h; σ⊙a; τ⊙b]|.
Put P=a∧b, Q=ℓ∧h, in ordered two-index coordinates. For relative sign r_i=τ_iσ_i, define
  A_ij(r)=(-1)^(7+i+j) Q_kl (a_i r_j b_j−a_j r_i b_i), i<j, k<l complementary,
with indices 1,…,4. Expanding along the two signed rows gives D=Σ_{i<j} A_ij(r) σ_i σ_j. Relative masks r and −r give opposite determinant only, so eight r representatives suffice.

## Exact parity contraction (not an RMS estimate)

With p=σ₁σ₂σ₃σ₄, the complementary edge signs satisfy σ₃σ₄=pσ₁σ₂, σ₂σ₄=pσ₁σ₃, σ₂σ₃=pσ₁σ₄. Thus let
  B_1=A₁₂+pA₃₄, B_2=A₁₃+pA₂₄, B_3=A₁₄+pA₂₃.
Then D=B_1 x+B_2 y+B_3 z where x,y,z are signs of product p, and every such triple occurs. Overall negating x,y,z exchanges the product class and preserves |D|; minimization over either parity gives the ordinary exact three-term sign residue
  f(B)= |2 max_i |B_i| − Σ_i |B_i||.
For sorted nonnegative magnitudes a≤b≤c, the smallest of all signed sums in modulus is |c−(a+b)|, since the other choices add a nonnegative difference instead of subtracting from c−b. Therefore the exact minimum over ALL matching-orientation layouts of this fixed initial pairing/bijection is min_{r modulo −r,p=±1} f(B), evaluated from 16 explicit triples. Additional physical pairings and bijections simply offer additional options. Unlike a single selected arrangement, a fixed r,p criterion can certify a continuum of inputs while the final three signs adapt residue-by-residue. It never needs a hypothesis on the sign of the determinant in a box.

**Exact independent-magnitude-box wrapper.** If rigorous intervals give |B_i|∈[L_i,U_i], the maximum of f(B) over this independent magnitude box is EXACTLY
  max { max_i(U_i−Σ_{j≠i} L_j),
        U_(1)+U_(2)−max(U_(2), max_i L_i) },
where U_(1)≤U_(2)≤U_(3) are the three upper endpoints sorted. Proof: f(v)=|2max v−sum v|. The largest value of 2max v−sum v is the first displayed branch. For the opposite branch fix t=max v; it is feasible precisely max L≤t≤max U, and setting every v_i=min(t,U_i) maximizes sum v at this t. The resulting sum min(t,U_i)−2t increases up to U_(1), is constant through U_(2), then decreases; hence the second branch. Both arguments are valid with degeneracies and overlapping intervals. A bound on f from this wrapper is sufficient for the actual arrangement minimum on the input region; correlation between the three magnitude intervals can only help.

The tight box rule matters when ALL THREE |B_i| are large: e.g. intervals [u−ε,u+ε],[v−ε,v+ε],[u+v−ε,u+v+ε] (u,v>3ε) give f≤3ε, independently of the sizes u,v. This is costly to represent by independent RMS of six raw cofactors but automatic in this signed reduction. The resulting exact checker strategy is: on a rational shape box, compute signed intervals on each B_i by interval or Bernstein methods, convert to magnitude intervals, apply the wrapper, and try allowed pairings/bijections and r,p until one proves the requested upper. No global completion of that search is asserted.

## Complementary Plücker alignment is a distinct cancellation mechanism

Take relative signs all +1 and parity p=−1. Then the three B magnitudes are precisely the complementary two-coordinate determinants
  |P_ij Q_kl−P_kl Q_ij|
for the three complementary edge-pairings. Thus approximate complementary Plücker proportionality alone gives an upper bound by the maximum of these three defects (and potentially much stronger by the exact triangle-residue expression). It does NOT require proportional physical rows, proportional gap rows, proportional midpoint rows, or joint physical-label scaling. The full difference wedge coordinates remain available.

For example start with unscaled a=(1,1,1,1), b=(1,2,3,4), ℓ=(1,0,−5/11,−14/11), h=(0,11/7,2,15/7). Their six P coordinates are (1,2,3,1,2,1) in (12,13,14,23,24,34) order; Q/P over the three complementary pairs is respectively 11/7, 1, 5/7. All pairs' defect B_i (parity minus) vanish, while the unflipped determinant is nonzero (magnitude 4/7 before scales). To realize normalized distinct inputs, multiply a,b,ℓ,h by 1/5,1/10,3/10,3/10 respectively and use $ell_i±a_i/2,h_i±b_i/2$. All 16 values are distinct in (-1,1); the unflipped determinant magnitude is 9/8750≈.00102857, with all six raw complementary terms individually much larger than the known A4 lower level, yet the selected parity family gives a singular layout. Thus this verifier does not merely rename small input gaps or pointwise weak RMS. The same defect upper holds on every nearby perturbation, with allowable size dictated by the explicitly stated inequalities rather than a claimed special radius.

The sign formula and wrapper are universally valid for every A4 multiset and every physical pairing, but their strongest numerical output depends on finding/covering suitable pairings. They are a distinct candidate route for an unconditional improvement over .08987, NOT by themselves a new unconditional numerical upper.
