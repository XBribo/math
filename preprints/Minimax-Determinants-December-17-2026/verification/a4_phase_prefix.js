// Exact cap prefix certificate for the four-adjacent-swap, one-central-bridge A4 family.
const phase=[[["7641","1"],["9980","23"],["2599",""],["3999",""]],[["9531",""],["9642","1"],["7899","1"],["0999",""]],[["2467","132"],["9953",""],["0899",""],["1999",""]],[["9874",""],["9510","13"],["9963","32"],["2999",""]],[["6410",""],["9993","3"],["2599",""],["7899","1"]],[["9210","2"],["9963",""],["5799",""],["4899",""]],[["0345","1"],["9998","3"],["1299",""],["6799",""]],[["9860",""],["2459","13"],["9971",""],["3999",""]],[["1689","2"],["0459","13"],["9973",""],["2999",""]],[["0189","3"],["2369","12"],["4579",""],["9999",""]]];
const rankSlots=[[13,14,15,7,4,10,11],[13,10,0,14,15,11,5],[13,14,15,5,10,4,11],[5,13,14,15,10,8,0],[10,14,7,5,4,15,11],[10,0,5,4,14,15,11],[14,7,5,10,11,4,15],[0,9,13,14,15,6,8],[13,14,15,9,6,8,3],[11,2,12,13,14,7,15]];
const L=["12739943068376","13219111678108","449228488993917","18520554714079","9530254664077","38485310734161","58472656228054","364930359145701","26287643569401","8585677204127"].map(BigInt);
const N=[-997770627158780027n,-935151215316208929n,-806451271659005318n,-585170966703545197n,-230031490560689346n,70085853695834741n,322130391939240461n,546908679696634833n,782611632165885419n,1000000000000000000n];
const H=N[9], den=10n**15n, h3=H**3n;
function check(a,m){if(!a)throw Error(m);}
function det(a){if(a.length===1)return a[0][0];return a[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(a.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
function swap(a,j){[a[j],a[j+1]]=[a[j+1],a[j]];}
const sum=x=>x.reduce((a,b)=>a+b,0n),abs=x=>x>=0n?x:-x;
let residual=Array(9).fill(0n), coefficient=Array(7).fill(0n);
for(let g=0;g<10;g++){
 let word=phase[g].map(([s,q])=>{let a=s.split("").map(Number);for(const p of q)swap(a,+p-1);return a;});
 check(phase[g].reduce((s,r)=>s+r[1].length,0)<=4&&phase[g].filter(r=>r[1]).length<=2&&phase[g].reduce((s,r)=>s+[...r[1]].filter(z=>z==="2").length,0)<=1,"phase budget");
 let a=word.map(r=>r.map(i=>N[i])),delta=det(a),sign=delta>0n?1n:-1n;
 check(abs(delta)*100000n>H**4n,"stable orientation at anchor");
 let ranks=word.map(x=>x.slice());
 for(let j=0;j<7;j++){const i=rankSlots[g][j];check(ranks[i>>2][i&3]===9,"cap inventory");ranks[i>>2][i&3]=9+j;}
 for(let i=0;i<4;i++){let q=phase[g][i][1];for(let k=q.length-1;k>=0;k--)swap(ranks[i],+q[k]-1);
 check(ranks[i].every((x,j)=>j===0||x>ranks[i][j-1])||ranks[i].every((x,j)=>j===0||x<ranks[i][j-1]),"cap baseline not monotone");}
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  const C=sign*( (i+j)%2 ? -1n : 1n)*det(a.filter((_,k)=>i!==k).map(r=>r.filter((_,k)=>j!==k)))*L[g],v=word[i][j];
  if(v!==9)residual[v]+=C;else coefficient[rankSlots[g].indexOf(4*i+j)]+=C;
 }
}
const Q=den*h3, err=sum(residual.map(abs))+abs(sum(L)-den)*h3;
check(err*10n**13n<Q,"singleton residual");
let p=0n;const prefix=coefficient.map(x=>(p+=x));
check(prefix.slice(0,6).every(x=>1000n*x>1001n*Q),"first six cap prefixes");
console.log(JSON.stringify({residualNumerator:String(err),denominator:String(Q),prefixNumerators:prefix.map(String)}));
