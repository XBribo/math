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
let count=0; const kk=Array.from({length:6},()=>Array(6).fill(0));
for(let a=0;a<11;a++)for(let b=a;b<11;b++)for(let c=b;c<11;c++)for(let d=c;d<11;d++)for(let e=d;e<11;e++){
  count++;const v=[a,b,c,d,e], Q=[], L=v.filter(x=>x!==1&&x<=5).length, R=L+v.filter(x=>x===1).length;
  for(let i=0;i<5;i++){
    const J=[0,1,2,3,4].filter(j=>j!==i);
    Q.push(Array.from({length:16},(_,s)=> (i%2?-1:1)*
      det(J.map(j=>V[v[j]].map((u,t)=>t>=2&&(s>>j&1)?-u:u)))));
  }
  for(const ts of ternary){
    const k=ts.filter(x=>x!==0).length;
    let z=0;
    for(let j=0;j<16;j++)z+=Math.abs(ts[0]*Q[0][j]+ts[1]*Q[1][j]+ts[2]*Q[2][j]+ts[3]*Q[3][j]+ts[4]*Q[4][j]);
    if(z>m[k]){m[k]=z;witness[k]=[v,ts]} for(let i=L;i<=R;i++)kk[i][k]=Math.max(kk[i][k],z);
  }
}
if(count!==3003||m.some((x,k)=>x!==expected[k]))throw Error("joint cofactor table mismatch");
const fractions=[[48n,625n],[11016324n,143840000n],[52612881799n,687900000000n],[214191n,2787056n]];
if(fractions.some(([a,b])=>13n*a>=b))throw Error("three-width endpoint bound");
const result={count,den:16*16**4,numerators:m,witness,coarse:"11/1024",precise:"33/3328",weighted:"261/26624"};

const target=[[0,131072,262144,262144,266240,266240],[0,135168,262144,393216,393216,393216],[0,135168,266240,393216,393216,393216],[0,135168,262144,393216,393216,393216],[0,131072,262144,393216,393216,393216],[0,131072,262144,262144,262144,262144]];
if(JSON.stringify(kk)!==JSON.stringify(target))throw Error("branch-conditioned joint table mismatch");
console.log(JSON.stringify({count,den:16*16**4,table:kk}));
