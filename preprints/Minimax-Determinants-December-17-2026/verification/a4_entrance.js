'use strict';
// Exact single-simplex radius proof. No floating-point operations on coefficients.
const V=[[4,2,0],[3,3,0],[3,3,3],[0,0,6],[2,0,4]];
const BB=[[556,500,624,746,556],[500,500,613,708,500],[624,613,708,708,624],[746,708,708,1000,746],[556,500,624,746,556]];
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const dot=(x,y)=>x.reduce((a,b,i)=>a+b*y[i],0);
const det=([a,b,c],[d,e,f],[g,h,i])=>a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(const p of perms)for(let s=0;s<8;s++){
 const x=V[i],y=p.map((k,l)=>(s>>l&1)?-V[j][k]:V[j][k]);
 if(1000000*(dot(x,x)*dot(y,y)-dot(x,y)**2)>36**2*BB[i][j]**2)throw Error("cross norm bound");
}
const raw=new Map();
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++){
 const I=[i,j,k], B=[BB[j][k],BB[i][k],BB[i][j]], q=Math.abs(det(V[i],V[j],V[k]));
 if(![0,18,24,36].includes(q))throw Error("shape triple determinant");
 const r=[q,...B,B.reduce((s,x,l)=>s+x*(I[l]===2?1:0),0)];
 raw.set(r.join(),r);
}
const A=[...raw.values()], table=A.filter(r=>!A.some(b=>r!==b&&r.every((x,i)=>x<=b[i]))).map(r=>r.map(BigInt));
if(table.length!==14)throw Error("shape Pareto cardinality");
// Each exponent vector is encoded in four independent octal digits. Total degree is <=7.
const add=(A,B)=>{let C=new Map(A);for(const[a,s]of B)C.set(a,(C.get(a)||0n)+s);return [...C].filter(([a,s])=>s!==0n)};
const times=(A,B)=>{let C=new Map();for(const[a,s]of A)for(const[b,t]of B)C.set(a+b,(C.get(a+b)||0n)+s*t);return [...C].filter(([a,s])=>s!==0n)};
const scale=(A,s)=>A.map(([a,b])=>[a,b*BigInt(s)]), mul=(...A)=>A.reduce(times,[[0,1n]]);
const z=[0,1,2,3].map(i=>[[1<<(3*i),1n]]),sum=z.reduce(add,[]);
const W=[0,1,2].map(i=>add(scale(sum,100),scale(z[i],185)));
const M=add(scale(sum,18010),scale(W.reduce(add,[]),-35));
const L=W.map((w,i)=>add(scale(sum,-500),add(w,scale(W.slice(0,i).reduce(add,[]),2))));
const R=W.map((w,i)=>add(scale(sum,500),add(scale(w,-1),scale(W.slice(i+1).reduce(add,[]),-2))));
const B=W.map((w,i)=>mul(M,w,...W.flatMap((v,j)=>j!==i?[v,v]:[])));
const F=[mul(...W,sum,sum,sum,sum),mul(M,...W,...W),...B.map((b,i)=>mul(b,L[i])),...B.map((b,i)=>mul(b,R[i]))];
const FA=F.map(A=>A.map(([N,n])=>[n,...[0,1,2,3].map(i=>(N>>(3*i))&7)]));
if(FA.some(L=>L.some(([,a,b,c,d])=>a+b+c+d!==7)))throw Error("homogeneous degree");
const D=28, den=12500n*2n*1000n*250n**6n, cd=den/250n**3n;
const fall=Array.from({length:D+1},(_,i)=>{
 let w=[1n];for(let j=1;j<=7;j++)w.push(w[j-1]*BigInt(i-j+1));return w
});
const cutoff=8640n*den*fall[D][7], abs=n=>n<0n?-n:n;
let best=null,widthIndex,gap,profile,count=0;
for(let a=0;a<=D;a++)for(let b=0;b<=D-a;b++)for(let c=0;c<=D-a-b;c++){
 const X=[a,b,c,D-a-b-c],T=X.map(i=>fall[i]);++count;
 const [p,s,l0,l1,l2,r0,r1,r2]=FA.map(V=>V.reduce((s,[n,a,b,c,d])=>s+n*T[0][a]*T[1][b]*T[2][c]*T[3][d],0n));
 const LL=[l0,l1,l2].map(abs),RR=[r0,r1,r2].map(abs);
 if(p<0n||s<0n)throw Error("positive product coefficient");
 for(let g=0;g<=3;g++){
  const U=[0,1,2].map(i=>g<=i?RR[i]:LL[i]);
  for(const t of table){
   const[q,b0,b1,b2,z]=t;
   const v=108000n*(2n*(b0*U[0]+b1*U[1]+b2*U[2])+z*s)+(1000n*q-137n*108n)*p*cd;
   if(best===null||v>best){best=v;widthIndex=X;gap=g;profile=t;}
  }
 }
}
const margin=cutoff-best;
if(count!==4495||margin!==629255449991984513979600000000000n||margin<=0n)throw Error("radius replay");
console.log(JSON.stringify({D,count,margin:margin.toString(),widthIndex,gap,profile:profile.map(Number)}));
