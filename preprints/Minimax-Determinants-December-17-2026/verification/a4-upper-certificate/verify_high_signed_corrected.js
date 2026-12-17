'use strict';
// MO-82721: seven simultaneous contrast-toggle masks, full five-vertex hull.
// The all-negative mask is handled by the mean term. All 16 independent physical midpoint sign patterns are checked.
const Q=64, limit=Number((80n*8n*6n**4n*24n*BigInt(Q)**4n)/1000n);
const vertices=[[4,2,0],[3,3,0],[3,3,3],[0,0,6],[2,0,4]];
const weights=[[0,0,0],[0,0,4],[2,0,2],[0,2,2],[2,2,2],[1,0,1],[1,1,3],[2,3,0],[0,0,5]];
function det([a,b,c],[e,f,g],[h,i,j]){return a*(f*j-g*i)-b*(e*j-g*h)+c*(e*i-f*h)}
function table(k){
 const T=Array.from({length:7},()=>weights.map(()=>[]));
 for(let n=0;n<625;n++){
  const V=Array.from({length:4},(_,i)=>vertices[Math.floor(n/5**i)%5]);
  const Z=V.map(v=>v[0]===3&&v[1]===3&&v[2]===3?3:0);
  function coeff(j){
   const R=V.map((v,i)=>v.map((x,t)=>i===k&&t===j?-x:x));
   const C=R.map((_,i)=>(i%2?-1:1)*(i===k&&j>=0?-1:1)*det(...R.filter((_,a)=>i!==a)));
   return [...C.map(c=>6*c),-C.reduce((s,c,i)=>s+c*Z[i],0)];
  }
  const D=coeff(-1), E=[0,1,2].map(coeff);
  for(let s=1;s<8;s++)weights.forEach((w,l)=>{
   const vec=D.map((a,i)=>w.reduce((t,b,j)=>t+b*((s>>j&1?1:-1)*E[j][i]-a),8*a));
   T[s-1][l].push(vec);
  });
 }
 return T;
}
function widths(A,midpointSigns){
 const G=A.map(r=>2*Q-r.reduce((s,w)=>s+w,0));
 const L=[];
 for(let g=0;g<=4;g++){
  const U=A.map((r,t)=>{let x=-2*Q;return r.map((w,i)=>{
   const y=x+w+(g<=i?2*G[t]:0); x+=2*w;return y;
  })});
  for(let a=0;a<5;a++)for(let b=a;b<5;b++)for(let c=b;c<5;c++)for(let d=c;d<5;d++){
   const I=[a,b,c,d], C=[0,0,0,0,0];
   for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)
   for(let h=0;h<4;h++)if(h!==i&&h!==j){
    const J=[I[i],I[j],I[h],I[6-i-j-h]];
    let p=1;for(let t=0;t<4;t++)p*=A[J[t]][t]; C[4]+=p;
    for(let t=0;t<4;t++){let v=U[J[t]][t];for(let z=0;z<4;z++)if(z!==t)v*=A[J[z]][z];C[t]+=(midpointSigns>>t&1?-1:1)*v;}
   }
   L.push(C);
  }
 }
 return L;
}
function check(A,T,midpointSigns){
 const L=widths(A,midpointSigns);
 return T.every(mask=>mask.some(rows=>{
  for(const v of L)for(const u of rows)
   if(Math.abs(v[0]*u[0]+v[1]*u[1]+v[2]*u[2]+v[3]*u[3]+v[4]*u[4])>limit)return false;
  return true;
 }));
}

const allMidpointCases=[];
for(const k of [0,1]){
 const T=table(k);
 const A=Array.from({length:5},(_,i)=>Array.from({length:4},(_,j)=>i===k?Q/2:i===j?2*Q:0));
 let cmax=0;
 for(const p of T)for(const q of p)for(const u of q)for(const v of u)cmax=Math.max(cmax,Math.abs(v));
 if(5n*BigInt(cmax)*24n*(2n*BigInt(Q))**4n>=2n**53n||limit>=2**53)throw Error('integer range');
 for(let midpointSigns=0;midpointSigns<16;midpointSigns++){
  let n=0,leaves=0,depth=0;
  function visit(A,d){
   n++;depth=Math.max(d,depth);
   if(check(A,T,midpointSigns)){leaves++;return;}
   let best=-1,I,J;
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
    let h=A[i].map((x,t)=>x-A[j][t]);
    let r=h.reduce((s,x)=>s+x*x,0)+h.reduce((s,x)=>s+x,0)**2;
    if(r>best){best=r;I=i;J=j;}
   }
   let m=A[I].map((x,t)=>(x+A[J][t])/2);
   if(m.some(x=>x%1)||best<=0||d>=18)throw new Error('midpoint sign case '+JSON.stringify({k,midpointSigns,A,d,m}));
   const B=A.slice(),C=A.slice();B[I]=m;C[J]=m;
   visit(B,d+1);visit(C,d+1);
  }
  visit(A,0);
  if(n!==2*leaves-1)throw Error('complete binary covering');
  allMidpointCases.push({k,midpointSigns,n,leaves,depth});
 }
}
if(allMidpointCases.length!==32)throw Error('missing midpoint sign case');
console.log(JSON.stringify({ordinaryMasks:'all 7 for every independent midpoint sign choice',allMidpointCases}));

const BB=[[556,500,624,746,556],[500,500,613,708,500],[624,613,708,708,624],[746,708,708,1000,746],[556,500,624,746,556]];
const s2=v=>v.reduce((a,b)=>a+b*b,0),ipt=(u,v)=>u.reduce((s,x,k)=>s+x*v[k],0);
const per=[ [0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0] ];
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(const v of per)for(let s=0;s<8;s++){
 const a=vertices[i],b=v.map((k,l)=>s>>l&1?-vertices[j][k]:vertices[j][k]);
 if(1000000*(s2(a)*s2(b)-ipt(a,b)**2)>36**2*BB[i][j]**2)throw Error('pair cross ceiling');
}
const list=[];
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++){
 const q=Math.abs(det(vertices[i],vertices[j],vertices[k]));
 if(![0,18,24,36].includes(q))throw Error('hull triple determinant');
 list.push([q,[BB[j][k],BB[i][k],BB[i][j]],[i===2?1:0,j===2?1:0,k===2?1:0]]);
}
const den=2n*1000n**5n;
if(136n*3n*1000n*930n**2n*5000n>=2n**53n)throw Error('radius integer range');
let tested=0, margin=Infinity;
for(let a=400;a<930;a+=5)for(let b=400;b<930;b+=5)for(let c=400;c<930;c+=5){
 let l=[a,b,c],u=l.map(x=>x+5),mm=Math.min(136,2000-a-b-c),pr=u[0]*u[1]*u[2];
 if(mm<60||pr<=240000000)continue;
 tested++;
 const lim={};
 for(let q of [0,18,24,36]){
  // .137 − .3(q/216 − 40000000/pr) with a common denominator
  const Q=BigInt(q),P=BigInt(pr),dd=1000n*10n*216n*P;
  const tt=137n*10n*216n*P-3n*1000n*Q*P+3n*1000n*216n*40000000n;
  lim[q]=Number(den*tt/dd);
 }
 const ww=[u[1]*u[2],u[0]*u[2],u[0]*u[1]];
 for(let g=0;g<4;g++){
  let h=l.map((w,i)=>{let pl=l.slice(0,i).reduce((a,b)=>a+b,0),ph=u.slice(0,i).reduce((a,b)=>a+b,0),sl=l.slice(i+1).reduce((a,b)=>a+b,0),sh=u.slice(i+1).reduce((a,b)=>a+b,0);
    return 2*(g<=i?Math.max(Math.abs(2000-u[i]-2*sh),Math.abs(2000-l[i]-2*sl)):Math.max(Math.abs(-2000+l[i]+2*pl),Math.abs(-2000+u[i]+2*ph)));});
  for(const [q,P,Bz] of list){
   let val=mm*(P[0]*ww[0]*(h[0]+u[0]*Bz[0])+P[1]*ww[1]*(h[1]+u[1]*Bz[1])+P[2]*ww[2]*(h[2]+u[2]*Bz[2]));
   if(val>lim[q])throw Error('radius box '+JSON.stringify({l,q,val,lim:lim[q]}));
   margin=Math.min(margin,lim[q]-val);
  }
 }
}
if(tested!==78783||137*137>=3*80*80)throw Error('radius replay/threshold');
console.log(JSON.stringify({tested,margin,cofactorRadius:'<=.137'}));

{

const WW=4000,Sum=7760,loM=240,hiM=544;
const R=(a,b=1)=>[BigInt(a),BigInt(b)], A=([a,b],[c,d])=>[a*d+b*c,b*d],
 N=([a,b])=>[-a,b], S=(a,b)=>A(a,N(b)), M=([a,b],[c,d])=>[a*c,b*d],
 D=([a,b],[c,d])=>[a*d,b*c], C=([a,b],[c,d])=>a*d-b*c;
const lt=(a,b)=>C(a,b)<0n, mx=(a,b)=>lt(a,b)?b:a, mn=(a,b)=>lt(a,b)?a:b;
const Q=(a,b)=>R(a,b), ff=x=>Number(x[0])/Number(x[1]),zero=R(0), tau=R(8,100);
function topProd(l,u){
 const ls=l[0]+l[1]+l[2],us=u[0]+u[1]+u[2];
 if(ls>Sum)return 0;
 if(us<=Sum)return u[0]*u[1]*u[2];
 if(ls===Sum)return l[0]*l[1]*l[2];
 const z=[...l,...u].sort((a,b)=>a-b);
 for(let j=0;j+1<z.length;j++){
   if(z[j]===z[j+1])continue;
   let i=z[j]+z[j+1],s=0,k=0;
   for(let g=0;g<3;g++){if(i<2*l[g])s+=l[g];else if(i>2*u[g])s+=u[g];else k++;}
   if(!k){if(s!==Sum)continue;const v=z[j];return l.reduce((P,a,i)=>P*Math.max(a,Math.min(u[i],v)),1);}
   const v=Sum-s;
   if(v<k*z[j]||v>k*z[j+1])continue;
   const ns=l.map((a,i)=>Math.max(k*a,Math.min(k*u[i],v))),qq=k**3,zp=ns[0]*ns[1]*ns[2];
   return Math.floor((zp+qq-1)/qq);
 }
 throw Error("water-fill exact optimizer");
}
function guards(l,u,mm,h){
 const RN=10000,HN=1000000;
 let ql=0,qh=680;while(qh-ql>1){const x=(ql+qh)>>1;
  if((RN-x)*(RN-2*x)*HN>2*RN*(3*RN-4*x)*h)ql=x;else qh=x;
 }
 let zl=4650,zh=5000;while(zh-zl>1){
  const z=(zl+zh)>>1;if(z*z*HN<RN*(RN+z)*h)zl=z;else zh=z;
 }
 const [a,b,c]=u.map(x=>R(x,WW)),m=R(mm,WW),H=R(h,HN),x=R(qh,RN),z=R(zl,RN),two=R(2),o=R(1);
 const yp=M(M(two,b),S(R(1,2),D(H,S(o,x)))),y=M(M(two,b),S(R(1,2),H));
 const P=M(M(two,a),x),q=M(c,S(o,M(two,z))),t=D(m,R(3));
 const L=M(R(4),S(R(1,6),H)),k=R(Math.min(2*l[0],l[1],2*l[2]),2*WW);
 const h1=D(M(a,M(c,L)),A(a,c)),h2=D(M(M(two,a),M(c,L)),A(M(two,a),c));
 const d2=mx(D(P,two),mx(q,mn(P,t))),d3=mx(mn(D(P,two),t),mx(h1,mn(h2,t)));
 return [mx(M(P,A(M(S(two,R(l[1],2*WW)),m),M(S(A(two,m),k),yp))),M(mx(q,t),A(M(two,m),M(S(two,m),y)))),
   M(M(two,d2),mx(c,A(m,y))), M(M(two,d3),A(c,A(m,y)))];
}
let nodes=0,passes=0,skips=0,level=0,best=[zero,zero,zero];
function visit(l,u,d){
 nodes++;level=Math.max(level,d);
 const mm=Math.min(hiM,2*WW-l[0]-l[1]-l[2]);if(mm<loM){skips++;return;}
 const p=topProd(l,u);if(p*25<=6*WW**3){skips++;return;}
 const h=Number(2560000000000000n/BigInt(p));
 if(h<147900)throw Error("global H lower");
 const V=guards(l,u,mm,h);
 if(V.every(v=>lt(v,tau))){for(let j=0;j<3;j++)best[j]=mx(best[j],V[j]);passes++;return;}
 if(d===2)throw Error("pair gate exact fail: "+JSON.stringify({l,u,h,upper:V.map(ff)}));
 const m=l.map((x,i)=>(x+u[i])/2);
 if(m.some(x=>x%1))throw Error("mesh");
 for(let k=0;k<8;k++)visit(l.map((x,i)=>k>>i&1?m[i]:x),u.map((x,i)=>k>>i&1?x:m[i]),d+1);
}
for(let a=1600;a<3720;a+=40)for(let b=1600;b<3720;b+=40)for(let c=1600;c<3720;c+=40)
 visit([a,b,c],[a+40,b+40,c+40],0);
if(nodes!==150757||passes!==14333||skips!==136189||level!==2)throw Error("pair coverage replay");
const F=(x,z)=>D(M(z,M(S(R(1),x),S(z,x))),S(A(R(1),z),M(R(2),x)));
function P(a,n){return Array(n).fill(a).reduce(M,R(1));}
if(!lt(D(P(R(1864,1000),3),R(81)),tau)||!lt(D(M(R(4,10),P(R(154,100),2)),R(4)),R(24,100))||!lt(D(M(R(93,100),P(R(101,100),2)),R(4)),R(24,100)))throw Error("width bounds");
if(!lt(F(R(68,1000),R(1,2)),R(1479,10000))||!lt(F(R(0),R(465,1000)),R(1479,10000))||!lt(R(1479,10000),D(tau,M(R(2),P(R(194,300),3)))))throw Error("ratio bounds");
console.log(JSON.stringify({nodes,passes,skips,level,best:best.map(ff)}));

}
