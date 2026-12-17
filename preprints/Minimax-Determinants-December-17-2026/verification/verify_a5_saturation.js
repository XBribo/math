// Exact integer replay of the joint sign envelope; standalone Node.

const V=[[0,16,0,0],[16,16,0,0],[0,12,0,8],[8,12,0,8],[2,14,4,4],[10,14,4,4],
         [16,0,0,0],[16,4,0,8],[16,12,0,8],[14,2,4,4],[14,10,4,4]];
const expected=[0,135168,266240,393216,393216,393216];
const m=Array(6).fill(0), witness=[];
function det(A){
  if(A.length===1)return A[0][0];
  return A[0].reduce((v,a,j)=>v+(j%2?-1:1)*a*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
}
const ternary=Array.from({length:243},(_,i)=>[0,1,2,3,4].map(j=>Math.floor(i/3**j)%3-1));
let count=0;const second=Array(6).fill(0), winner=Array.from({length:6},()=>new Set());
for(let a=0;a<11;a++)for(let b=a;b<11;b++)for(let c=b;c<11;c++)for(let d=c;d<11;d++)for(let e=d;e<11;e++){
  count++;const v=[a,b,c,d,e], Q=[];
  for(let i=0;i<5;i++){
    const J=[0,1,2,3,4].filter(j=>j!==i);
    Q.push(Array.from({length:16},(_,s)=> (i%2?-1:1)*
      det(J.map(j=>V[v[j]].map((u,t)=>t>=2&&(s>>j&1)?-u:u)))));
  }
  for(const ts of ternary){
    const k=ts.filter(x=>x!==0).length;
    let z=0;
    for(let j=0;j<16;j++)z+=Math.abs(ts[0]*Q[0][j]+ts[1]*Q[1][j]+ts[2]*Q[2][j]+ts[3]*Q[3][j]+ts[4]*Q[4][j]);
    if(z>m[k]){m[k]=z;witness[k]=[v,ts]}
    if(k>=2) {if(z===expected[k])winner[k].add(v.join(",")); else if(z<expected[k])second[k]=Math.max(second[k],z);}
  }
}
if(count!==3003||m.some((x,k)=>x!==expected[k]))throw Error("joint cofactor table mismatch");
const fractions=[[48n,625n],[11016324n,143840000n],[52612881799n,687900000000n],[214191n,2787056n]];
if(fractions.some(([a,b])=>13n*a>=b))throw Error("three-width endpoint bound");
const result={count,den:16*16**4,numerators:m,witness,coarse:"11/1024",precise:"33/3328",weighted:"261/26624"};

const A=new Set(),B=new Set(),J2=new Set();
for(const q of [2,3,7,8])for(const p of [4,5,9,10])A.add([0,1,6,q,p].sort((a,b)=>a-b).join(","));
for(const p of [4,5,9,10])B.add([0,2,7,8,p].sort((a,b)=>a-b).join(","));
for(const p of [9,10])J2.add([0,4,7,8,p].join(","));
const T=[null,null,J2,A,new Set([...A,...B]),new Set([...A,...B])];
for(let j=2;j<=5;j++)if(T[j].size!==winner[j].size||[...winner[j]].some(w=>!T[j].has(w)))throw Error("winning vertex catalogue mismatch at "+j);
if([262144,360448,380928,380928].some((x,i)=>second[i+2]!==x))throw Error("runner-up table mismatch");
console.log(JSON.stringify({count,den:result.den,second,gaps:expected.map((m,j)=>j>=2?m-second[j]:null),winnerCounts:T.slice(2).map(s=>s.size)}));
