# A4 middle-width .08: stronger contrast ceiling and simultaneous cofactor regroup

This covers every input whose least width m among its four consecutive sorted quartets satisfies .02<m≤.06. Combine with low-four-run.md for m≤.02 and upper's mo82721-a4-v080-high-width-dec17.md for m≥.06. Independent audit requested; no publication action.

Let τ=2/25. Write T for a least-width quartet of width m. For any fixed choices of permutations of the other three rows, expanding along T after the orthogonal Hadamard column transform yields A+r, its mean part and centered dot product. The old ordered-width estimate in earlier-contrast-and-width-lemmas.md gives K=m||centered cofactor vector||≤2m[(2−m)²/3−(2−m)³/36]≤.126207<√3τ for m≤.06, increasing on the range as proved there. Therefore if ANY orientation gives |A|≤τ, use detn_upper's improved T rounding lemma (§3 of his .08 high-width note, valid at every width when K≤√3τ). It remains to analyze failure of all mean orientations.

## 1. Stronger exact normalized mean-failure ceiling

Let W be the smallest normalized outside-gap ratio packet among the three non-T packets, width w and normalized contrast magnitudes (1−x,x,u), 0≤u≤x≤.5. Name the others B,C provisionally with widths b,c and normalized triples (1−y,y,v),(1−z,z,t). Their centered signs and coordinate permutations can be arbitrary up to overall row signs in the centered determinant, since physical permutations induce all even sign flips and arbitrary coordinate permutations in dimension three. Let μ=1−m/4, so T's first Hadamard coordinate has modulus ≤2μ. If all physical mean orientations fail, all normalized centered determinants have absolute value strictly greater than
`s0=τ/(2μ wbc)`.
The standard two-orientation lemma yields s0<max(1/8,F(x,.5)), with F(x,.5)=(1−x)(.5−x)/(3−4x) decreasing. The AM-GM bound on widths gives s0≥τ/[2(.66)³]>.139, whereas F(.1,.5)<.139. Thus x<.1<s0 and s0<1/6. All normalized magnitudes' two largest entries sum to 1, so any minor on two rows and two signed/permuted coordinates has magnitude ≤1 (bound by the product of the two selected absolute-coordinate sums).

Put λ=s0/(1−x)>1/8. Every positive-coordinate 2×2 minor between B and C, with any distinct pair of coordinates chosen in each and either assignment, has magnitude >λ: place that minor opposite W's largest coordinate. Its two other terms have magnitudes ≤x<s0, and the three independent relative signs can make the absolute sum at most the largest term. A leading coefficient ≤s0 would contradict failure. In fact a stronger property will be used: for any such choice, including signed B,C, leading amplitude L=(1−x)|minor| must strictly exceed s0 plus both tail amplitudes. Indeed L>s0, and its opposite-signed subtraction of the other two amplitudes is a legal relative sign choice. If this subtraction were nonpositive, its modulus would be at most the smaller tail (since L exceeds each tail), which is <s0. Otherwise failure says the positive subtraction exceeds s0.

Swap B,C roles if necessary so y t−v z>λ. The minor (1−y)t−y z must be >λ, since the alternative ≤−λ would imply y z≥(1−y)t+λ≥y t+λ>2λ>1/4, impossible. Adding the two positive inequalities gives t>3λ because the sum is t−v z−y z and y z≥y t>λ. The minor |z−y|=|(1−y)z−y(1−z)| exceeds λ, so z>y+λ (the opposite would give y>z+λ≥t+λ>4λ>.5).

Now choose C's first coordinate with negative sign and its other two with positive sign, leaving B all positive. The chosen minor y t−v z is unchanged. Of the complementary cross coefficients, one has magnitude z+y−2yz≥z≥t. Assign x to that coefficient and put 1−x opposite the chosen minor. The stronger sign property gives
`(1−x)(yt−vz)>s0+x(z+y−2yz)≥s0+xt`.
Discarding −(1−x)vz and using t≤.5 yields (1−x)y−x>2s0. But y<.5−λ, so
`2s0<.5−1.5x−(1−x)λ=.5−1.5x−s0`.
This proves the strict shape ceiling s0<1/6−x/2.

A second new consequence is C's short triple. We have z+t>1/3+4λ: if y≥1/3 use z>y+λ and t>3λ; otherwise use z+t>λ+y+λ/y≥λ+1/3+3λ because y+λ/y decreases up to y=1/3 when λ>1/8. The largest outside gap of C is c(z+t). Hence the other three consecutive C labels have width
`s<c(2/3−4λ) ≤ (2/3)c−2τ/(μ wb)`.

## 2. Scalar guards and existing pivot exits

As before wbc>3τ=.24, w+b+c≤2−m≤1.98. Thus .35<w,b,c<1.01 via q(1.98−q)²/4, increasing up to .66 and decreasing afterwards, with endpoint values <.24 at .35 and 1.01. The W outside gap sum Δ=2wx satisfies
`Δ<(2/3)w−2τ/(μ bc)≤(2/3)(2−m)−(24τ)^(1/3)<.08`.
For the middle inequality use bc≤(2−m−w)²/4, μ≤1, and optimize the one-variable (2/3)(2−m−q)−8τ/q² for q>0; maximum at q³=24τ. The strict last inequality uses (31/25)³<24τ and m>.02.

Let h=max(b,c), H=4h−h², D*=τ/H. For T's two outside gaps p,r, if max(p,r)≤D*, apply the previously audited Pivot-W bound with 2Δ max(m,h/3)≤2(.08)(1.01/3)<τ. If Δ≤D* and min(p,r)≤D*, the audited sharp one-dominant-gap pivot gives ≤max(hm,H D*)≤τ. If Δ≤D* and min(p,r)>D*, apply Pivot T because |r−p|≤m−2D*, m(H+m+2Δ)<3τ, and (h/3)(m+2Δ)<τ. These follow from h≤1.01, H≤3.0199, m≤.06 and Δ<.08; the pivot statements/proofs are in paired-physical-lemmas.md. Thus remaining m,Δ>D*, and T has a short triple of width t_T=m−max(p,r)<m−D*. Also m>D*≥τ/3.0199>.0264, so μ≤.9934.

## 3. Joint nonlocal layout and sharpened C-only coefficient

As in the previous .08499 middle proof, put shortest adjacent pairs from the T,C short triples as top pairs in columns 1,2, and both W outside adjacent pairs as top pairs in columns 3,4. Put their two remaining short-triple tags in the first bottom row and their outliers in second bottom row. In W's columns put B's endpoints in the first bottom row in order aligned to W's low/high means, and B's inner two entries in the second bottom row in the same order. Replace the top pair rows by mean M and signed difference. Then replace bottom rows by E=old bottom1−M and F=old bottom2−old bottom1. All row operations have determinant absolute factor one. Let K=2−min(w−Δ/2,b). The physical positions of W and B in the original sorted consecutive packets ensure each E entry in W's columns has abs≤K (if B left of W, low W mean at most 1−w+Δ/2, high B endpoint at least −1+b; reflect if B right of W). In those columns, |F_3|+|F_4|≤b by the disjoint outside gaps of B. In T's column |E_T|≤t_T, |F_T|≤m, and in C's column |E_C|≤s, |F_C|≤c.

Give both W top gaps the same sign. In the W-only piece of the determinant expand across its two W gap slots, equivalently fuse W columns with their opposite weighted actual gap factors in rows M,E,F. Fused entries have moduli at most Δ, ΔK, Δb respectively. Expansion across fused column then gives
`|D_W|≤Δ[(m+c)K+(t_T+s)b+t_T c+s m]`.
This is the previous verified exact nonlocal layout. The T top gap has a cofactor ≤4, by reverting to the original bottom rows for this bound; its term is at most 2t_T.

The C top gap coefficient improves drastically over 4. Its complementary 3×3 uses T and the two W columns of rows M,E,F. Expand along the T column. Since |M_i|≤1, the coefficient modulus is at most
`|M_T| K (|F_3|+|F_4|) + |E_T| (|F_3|+|F_4|) + |F_T| 2K ≤ (K+t_T)b+2mK`.
C's top gap ≤s/2, so its term bound is (s/2)[(K+t_T)b+2mK]. Independent T and C gap signs reduce absolute determinant to at most the maximum of the W-only value and T/C term bounds (three-term balancing with one fixed sign, valid up to global sign). No fictitious layout replaces any physical labels.

## 4. Small exact 3D verification

Only variables w,b,c need boxes. In each use m upper min(.06,2−sum lower widths), μ upper .9934 and all other inequalities above. K,T/C/W values use directed integer rounding. Width cube covers [.35,1.01]^3. Exits m<.0264, m or Δ≤D*, or negative s cap are logically certified exclusions; all remaining leaves have the three actual physical term bounds ≤τ. Replay returns 5491 nodes, depth20, leaves (662,506,40,0,1538), least margin 47559/2^36; separate minima for W,C,T are 47559,84649283,892108464 scaled by the same denominator. All arithmetic in checker is exact BigInt except small counters.

```js

function replay(){
const U=1n<<36n, Rlo=(a,b=1)=>BigInt(a)*U/BigInt(b),cup=(a,b)=>(a+b-1n)/b,Rhi=(a,b=1)=>cup(BigInt(a)*U,BigInt(b));
const prodL=(a,b)=>a*b/U,prodU=(a,b)=>cup(a*b,U),divL=(a,b)=>a*U/b;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const T=Rlo(2,25), M0=Rlo(264,10000), M1=Rhi(6,100), X0=Rlo(35,100),X1=Rhi(101,100), Mu=Rhi(9934,10000), Delta=Rhi(8,100);
let count=0, deepest=0, leaf=[0,0,0,0,0], margin=U, margins=[U,U,U], fail=null;
function cover(lo,hi,depth){
 count++; deepest=Math.max(depth,deepest); if(count>10e6){fail=[lo,hi,"cap"];return false;}
 const [w,b,c]=hi;
 const m=min(M1,2n*U-lo[0]-lo[1]-lo[2]);
 if(m<M0){leaf[0]++;return true;}
 const h=max(b,c), H=4n*h-prodL(h,h),rho=divL(T,H);
 if(m<=rho){leaf[1]++;return true;}
 const d=min(Delta,cup(2n*w,3n)-divL(2n*T,prodU(Mu,prodU(b,c))));
 if(d<=rho){leaf[2]++;return true;}
 const s=cup(2n*c,3n)-divL(2n*T,prodU(Mu,prodU(w,b)));
 if(s<0n){leaf[3]++;return true;}
 const t=m-rho, K=2n*U-min(lo[0]-cup(d,2n),lo[1]);
 const E=prodU(m+c,K)+prodU(t+s,b)+prodU(t,c)+prodU(s,m);
 const boundW=prodU(d,E);
 const boundC=prodU(cup(s,2n),prodU(K+t,b)+2n*prodU(m,K));
 const boundT=2n*t, B=max(boundT,max(boundC,boundW));
 if(B<=T){
  leaf[4]++;margin=min(margin,T-B);
  for(const [i,a] of [[0,boundW],[1,boundC],[2,boundT]])margins[i]=min(margins[i],T-a);
  return true;
 }
 if(depth>=48){fail=[lo,hi,depth,boundW,boundC,boundT];return false;}
 let j=0;for(let i=1;i<3;i++)if(hi[i]-lo[i]>hi[j]-lo[j])j=i;
 const hd=hi.slice(), ld=lo.slice();hd[j]=ld[j]=(lo[j]+hi[j])/2n;
 return cover(lo,hd,depth+1)&&cover(ld,hi,depth+1);
}
const ok=cover([X0,X0,X0],[X1,X1,X1],0);
return {ok,count,deepest,leaf,margin:String(margin),margins:margins.map(String),fail:fail?.map(z=>String(z))};
}

const t=replay();
if(!t.ok||t.count!==5491||t.deepest!==20||String(t.leaf)!=="662,506,40,0,1538"||t.margin!=="47559")throw Error(JSON.stringify(t));
console.log(t);
```
