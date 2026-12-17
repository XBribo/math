'use strict';
const V=[[4,2,0],[3,3,0],[3,3,3],[0,0,6],[2,0,4]];
const D=24, WDET=216, expected=[68417280,70129152,61427808,61427808];
const shapeCases=[[0,1,[4,4,0,4]],[0,2,[4,0,4,4]],[1,1,[6,0,2,4]],[1,2,[5,2,0,5]]];
const det=([a,b,c],[d,e,f],[g,h,i])=>a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
function coeff(k,I,j){
 const R=I.map((s,i)=>V[s].map((x,l)=>i===k&&l+1===j?-x:x));
 const C=R.map((_,i)=>(i%2===0?1:-1)*(i===k&&j>0?-1:1)*det(...R.filter((_,r)=>i!==r)));
 return [...C.map(x=>6*x),-C.reduce((s,x,i)=>s+(I[i]===2?3*x:0),0)];
}
function stencil(k,s,h){
 const M=new Map();
 for(let q=0;q<625;q++){
  const I=[0,1,2,3].map(i=>Math.floor(q/5**i)%5);
  const L=h.map((w,j)=>coeff(k,I,j).map(x=>w*x*(j===0||(s>>(j-1))&1?1:-1)));
  const C=L[0].map((_,i)=>Math.abs(L.reduce((v,u)=>v+u[i],0)));
  M.set(C.join(),C);
 }
 const A=[...M.values()];
 const P=A.filter(a=>!A.some(b=>a!==b&&a.every((x,i)=>x<=b[i])));
 if(P.flat().some(c=>c%72))throw Error("maximal shape numerator not integral");
 return P.map(a=>a.map(c=>c/72));
}
const shape=shapeCases.map(([k,s,h])=>stencil(k,s,h));
if(shape.map(s=>s.length).join()!=="27,1,12,9")throw Error("coefficient table");
const add=(A,B)=>{let C=new Map(A);for(const[a,s]of B)C.set(a,(C.get(a)||0)+s);return [...C].filter(([a,s])=>s!==0)};
const times=(A,B)=>{let C=new Map();for(const[a,s]of A)for(const[b,t]of B)C.set(a+b,(C.get(a+b)||0)+s*t);return [...C].filter(([a,s])=>s!==0)};
const scale=(A,s)=>A.map(([a,b])=>[a,b*s]);
const unpack=A=>A.map(([N,n])=>[n,...[0,1,2,3,4].map(i=>(N>>(3*i))&7)]);
function polys(k){
 const z=[0,1,2,3,4].map(i=>[[1<<(3*i),1]]),sum=z.reduce(add,[]);
 const W=[0,1,2,3].map(i=>i===k?z[k]:add(z[k],scale(z[i],4)));
 const U=[0,1,2,3].map(i=>add(W[i],add(scale(sum,-4),scale(W.slice(0,i).reduce(add,[]),2))));
 const B=W.map((_,i)=>W.filter((_,j)=>i!==j).reduce(times,[[0,1]]));
 return [W.reduce(times,[[0,1]]),...U.map((x,i)=>times(x,B[i])),...B.map(x=>scale(times(x,z[4]),8))].map(unpack);
}
const WP=[polys(0),polys(1)];
const fact=Array.from({length:D+1},(_,i)=>[1,i,i*(i-1),i*(i-1)*(i-2),i*(i-1)*(i-2)*(i-3)]);
const den=16*WDET*fact[D][4];
const maxProfile=Math.max(...shape.flat().map(C=>C.reduce((s,x)=>s+x,0)));
const maxPoly=Math.max(...WP.flat().map(L=>L.reduce((s,[n])=>s+Math.abs(n),0)));
if(2n*25n*BigInt(maxProfile)*BigInt(maxPoly)*BigInt(D)**4n>=2n**53n)throw Error("exact integer range");
function val(P,F){let x=0;for(const[n,a,b,c,d,e]of P)x+=n*F[0][a]*F[1][b]*F[2][c]*F[3][d]*F[4][e];return x}
const best=shape.map(()=>({q:0}));let n=0;
for(let a=0;a<=D;a++)for(let b=0;b<=D-a;b++)for(let c=0;c<=D-a-b;c++)for(let d=0;d<=D-a-b-c;d++){
 const A=[a,b,c,d,D-a-b-c-d],F=A.map(i=>fact[i]);++n;
 for(let k=0;k<2;k++){
  const [p,q0,q1,q2,q3,w0,w1,w2,w3]=WP[k].map(L=>val(L,F)),Q=[q0,q1,q2,q3],H=[w0,w1,w2,w3];
  for(let g=4;g>=0;g--){
   if(g<4)Q[g]+=H[g];
   const u=Q.map(Math.abs);
   for(let j=2*k;j<2*k+2;j++)for(const[c0,c1,c2,c3,c4]of shape[j]){
    const q=u[0]*c0+u[1]*c1+u[2]*c2+u[3]*c3+p*c4;
    if(q>best[j].q)best[j]={q,A,g};
   }
  }
 }
}
if(n!==20475||den!==881362944||best.some(({q},j)=>q!==expected[j]||25*q>=2*den))throw Error("stencil threshold/replay");
console.log(JSON.stringify({n,degree:D,den,best}));
