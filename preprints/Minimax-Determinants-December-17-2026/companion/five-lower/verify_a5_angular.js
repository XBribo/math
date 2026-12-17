#!/usr/bin/env node
'use strict';
// Exact mask census and angular cubature for the order-five existence bound.
// Runtime: Node.js 18+; no dependencies or input files.
// Bounded integer grid arithmetic uses Number below 2^53. Rationals and final
// checks use BigInt. Run: node verify_a5_angular.js



const P={};
function perm(a,b,out){if(!b.length){out.push(a);return;}for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>j!==i),out);}
for(const n of [4,5]){P[n]=[];perm([],Array.from({length:n},(_,j)=>j),P[n]);}
const cp=P[5].map(q=>Array.from({length:32},(_,m)=>q.reduce((s,c,i)=>s|((m>>c&1)<<i),0)));
function transpose(r){return r.map((_,j)=>r.reduce((s,x,i)=>s|((x>>j&1)<<i),0));}
function pop(x){let z=0;for(;x;x&=x-1)z++;return z;}
const enc=a=>a.reduce((s,x)=>32*s+x,0),dec=x=>Array.from({length:5},(_,i)=>x>>(5*(4-i))&31);
function canon(r){ let k=Infinity,b=transpose(r);
 for(const p of cp)k=Math.min(k,enc(r.map(i=>p[i]).sort((a,b)=>a-b)),enc(b.map(i=>p[i]).sort((a,b)=>a-b)));return k; }
const maskMap=new Map; let sorted=0;
function gen(a,w,l){
 if(a.length===5){if(w===16){sorted++;let k=canon(a);if(!maskMap.has(k))maskMap.set(k,dec(k));}return;}
 for(let m=l;m<32;m++){let z=w+pop(m);if(z<=16)gen([...a,m],z,m);}
}
gen([],0,0);
function raw(r){let s=0;for(const r0 of [r,transpose(r)])for(const q of cp){const a=r0.map(m=>q[m]);for(const p of P[5])if(p.every((v,i)=>a[v]===r[i]))s++;}return 28800/s;}
const F=[[10,8,6],[8,8,5],[6,5,4]];
function cost(r){
 const n=r.length;let h=3,c=3,g=3120000,jj=null,q=Infinity;
 for(const a of [r,transpose(r)])for(const R of P[n])for(const C of P[n]){
  if(!R.slice(0,n-1).every((v,j)=>(a[v]&a[R[j+1]])>>C[j]&1))continue;
  const H=((a[R[0]]>>C[n-1])&1)+((a[R[n-1]]>>C[n-1])&1);
  const D=((a[R[0]]>>C[n-2])&1)+((a[R[n-1]]>>C[0])&1);
  if(H<h||H===h&&D<c){h=H;c=D;}
  if(n!==5||H)continue;
  const b0=(a[R[1]]>>C[3])&1,b1=(a[R[3]]>>C[0])&1;
  const l=b0+b1,e=(b0|((a[R[1]]>>C[4])&1))+(b1|((a[R[3]]>>C[4])&1));
  const u0=(a[R[1]]>>C[2])&1,u1=(a[R[3]]>>C[1])&1,u=u0+u1;
  const score=(a,b,mode)=>{
    if(u===1&&a+b===1){const same=(a===u0);return mode?(same?578:488):(same?7:6);}
    return (mode?T48:F)[u][a+b];
  };
  const T48=[[836,658,480],[666,658,400],[496,408,320]];
  const w0=(a[R[1]]>>C[4])&1,w1=(a[R[3]]>>C[4])&1;
  let K=156*(score(b0,b1,0)+score(b0|w0,b1|w1,0));
  // On low quadrant boost normalized max by q=1+r(1-m); Jensen gives integral >=9/52.
  // In outside quadrant with designated smaller side and r<=1/2, log gap integral>=2/3.
  if(w0&&w1)K-=27*(6-u);
  else if(w0||w1)K-=27*(u===0?3:u===2?2:((w0&&u0)||(w1&&u1))?2:3);
  if(w0&&!b0)K-=52*(u===0?3:u===2?2:u1?3:2);
  if(w1&&!b1)K-=52*(u===0?3:u===2?2:u0?3:2);

  K*=1000;
  if(u===0){
    const lower=l===1?100:l===2?180:0;
    if(w0||w1)K-=156*lower+8320*(w0+w1);else K-=312*lower;
  }
  if(u===1)K-=312*(w0||w1?90:100);
  if(u===2)K-=312*(l===2?(w0||w1?197:250):(w0||w1?162:180));
  if(!D&&K<g){g=K;jj=[u,l,e,w0,w1];}
  if(D){const TT=[[836,658,480],[666,658,400],[496,408,320]];
        q=Math.min(q,25*score(b0,b1,1)-(u===1?200:u===2?(l===2?444:360):(l===1?168:l===2?288:0)),25*(D===1?627:836));}
 }
 return [h,c,g,jj,q];
}
let main={},gain={},slope={},weight=0,big=0,more=0,extra={}, examples={};
const GEOM={},H3={},Better={},B2={};let ALL=0,SAVED=0,SAVE2=0,G2=0;function wg(a){let best=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
for(let k=0;k<5;k++)for(let l=k+1;l<5;l++){
 const p=(a[i]>>k&1)+2*(a[i]>>l&1),q=(a[j]>>k&1)+2*(a[j]>>l&1);
 if(!(p===1&&q===2||p===2&&q===1))continue;
 const rows=a.filter((_,h)=>h!==i&&h!==j).map(r=>31^(r|((1<<k)|(1<<l))));
 const miss=rows.reduce((s,r)=>s+pop(r),0);
 if(miss<2)return 2;
 if(miss===2&&rows.every(r=>pop(r)<=1)&&pop(rows[0]|rows[1]|rows[2])===2)best=1;
}return best;}

function coarea4(){
 const perm=(a)=>a.length?a.flatMap(z=>perm(a.filter(w=>w!==z)).map(L=>[z,...L])):[[]];
 const P=perm([0,1,2,3]).map(L=>[1<<L[0],(1<<L[0])|(1<<L[1]),15^(1<<L[3])]);
 const B=new Uint16Array(65536);B.fill(65535);let hist={};
 for(let M=0;M<65536;M++){const r=[M&15,(M>>4)&15,(M>>8)&15,M>>12];let c=0,ok=1;
  for(const I of P){let d=1;for(let j=0;j<3;j++){let a=j+1;for(const b of r)if(!(b&~I[j]))a--;if(a<=0){ok=0;break;}d*=a;}if(!ok)break;c+=12/d;}
  if(ok){B[M]=c;hist[c]=(hist[c]||0)+1;}
 }
 return {B,hist};
}

function cut(x,m){let v=0,k=0;for(let j=0;j<5;j++)if(!(m>>j&1)){if(x>>j&1)v|=1<<k;k++;}return v;}
const D4=coarea4().B;
function bestNew(a){let u=65535,v=Infinity;
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(!(a[i]>>j&1)){
  const R=a.filter((_,k)=>k!==i).map(x=>cut(x,1<<j));const H=R.reduce((s,x,k)=>s|x<<(4*k),0);u=Math.min(u,D4[H]);}
 for(let i=0;i<5;i++)for(let h=i+1;h<5;h++)for(let j=0;j<5;j++)for(let k=j+1;k<5;k++){
  const m=(1<<j)|(1<<k),x=a[i]&m,y=a[h]&m;if(x+y!==m||(x&y)||!x||!y)continue;
  const R=a.filter((_,l)=>l!==i&&l!==h).map(x=>cut(x,m));let n=0,all=0;for(const r of R){n+=pop(r);all|=r;if(pop(r)<2){n=0;break;}}
  if(n<6||all!==7||[1,2,4].some(b=>R.filter(r=>r&b).length<2))continue;
  v=Math.min(v,12-n);
 }
 return [u===65535?Infinity:u*1274000,v===Infinity?Infinity:v*121*156000,u,v];
}
function wgOld(a){let best=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
for(let k=0;k<5;k++)for(let l=k+1;l<5;l++){
 const p=(a[i]>>k&1)+2*(a[i]>>l&1),q=(a[j]>>k&1)+2*(a[j]>>l&1);
 if(!(p===1&&q===2||p===2&&q===1))continue;
 const rows=a.filter((_,h)=>h!==i&&h!==j).map(r=>31^(r|((1<<k)|(1<<l))));
 const miss=rows.reduce((s,r)=>s+pop(r),0),c=pop(rows[0]|rows[1]|rows[2]);
 if(miss<2)return 3;
 if(miss===2&&rows.every(r=>pop(r)<=1)&&c===2)best=Math.max(best,2);
 if(miss===3&&rows.every(r=>pop(r)===1)&&c===3)best=Math.max(best,1);
}return best;}

const all=[];
for(const a of maskMap.values()){
 let w=raw(a),[h,c,K,jj,q]=cost(a),old;
 if(h===0)old=c===0?K:(q*260);
 else if(h===1)old=35*312000;
 else if(h===3){
  let ans=[3,3];for(let i=0;i<5;i++)for(let j=0;j<5;j++)if((a[i]>>j)&1){
   const A=a.filter((_,k)=>i!==k).map(x=>cut(x,1<<j));const [h1,c1]=cost(A);
   if(h1<ans[0]||h1===ans[0]&&c1<ans[1])ans=[h1,c1];
  }
  let key=ans.join(',');if(key==='0,1')old=(39*31/8)*312000;else if(key==='0,2')old=(39*31/6)*312000;
  else if(key==='1,2')old=390*312000;
  else if(a.join(',')==='0,15,15,15,15')old=10*312000;
  else if(a.join(',')==='3,3,3,31,31')old=(9/4)*39*312000;
  else throw Error(JSON.stringify([key,a]));
 }else throw Error("unknown h");
 const oldw=wgOld(a);if(oldw)old=Math.min(old,[0,741,620,481][oldw]*3120);
 const [C4,C3]=bestNew(a),J=Math.min(C4,C3,old*49);
 if(!Number.isSafeInteger(J))throw Error("J integer");all.push({a,w,J});
}
const base=all.reduce((s,o)=>s+BigInt(o.w)*BigInt(o.J),0n);
if(base!==154350860275200n)throw Error("baseline regen failed");
const M=all.filter(({a})=>{for(let j=1;j<31;j++){let z=0,k=0;for(let i=0;i<5;i++)if(j>>i&1){z|=a[i];k++;}if(pop(z)<=k)return false;}return true;});

function rigorousGrid(L,masks,Q=100000){
 const deg=Array.from({length:32},(_,m)=>{let p=0;for(;m;m&=m-1)p++;return p});
 const free=Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(j=>m>>j&1));
 const Qc=1000000,fs=[1,1,2,6,24],X=new Int16Array(5),U=new Int16Array(32),Y=new Int16Array(5);
 const center=new Float64Array(32),actual=new Float64Array(32),denoms=new Int16Array(32),desc=[],cm=new Map;
 const transform=(m,j)=> j===0?m:(m&~((1<<j)|1))|((m>>j)&1)|((m&1)<<j);
 const processes=[];
 for(let i=0;i<masks.length;i++){
  let {a}=masks[i],b=[0,0,0,0,0];for(let j=0;j<5;j++)for(let k=0;k<5;k++)if(a[k]>>j&1)b[j]|=1<<k;
  if(Math.max(...b.map(m=>deg[m]))> Math.max(...a.map(m=>deg[m])))a=b;
  let r=0;for(let j=1;j<5;j++)if(deg[a[j]]>deg[a[r]])r=j;
  for(let j=0;j<5;j++){let row=a.map(m=>transform(m,j));processes.push([i,row[r],...row.filter((_,k)=>k!==r)]);}
 }
 const integrals=new Float64Array(masks.length);
 function ceilInt(A,B){let r=Math.ceil(A/B);if(r*B<A)r++;return r;}
 function pack(V){
  V.sort((a,b)=>a-b);let key=1;for(const a of V)key=key*(2*L+1)+a;
  let c=cm.get(key);if(c)return c;
  let s=V.reduce((p,x)=>p+x,0),d=V.length,den=fs[d]*V.reduce((p,x)=>p*(2*x),1),z=new Float64Array(2*s+1);
  const sub=new Int16Array(1<<d),sign=new Int8Array(1<<d);sign[0]=1;
  for(let j=1;j<1<<d;j++){let u=j&-j,k=j^u;sub[j]=sub[k]+2*V[31-Math.clz32(u)];sign[j]=-sign[k];}
  for(let k=0;k<z.length;k++){let g=0;for(let j=0;j<1<<d;j++){let s=k-sub[j];if(s>0){let v=1;for(let k=0;k<d;k++)v*=s;g+=sign[j]*v;}}z[k]=g;}
  c=[s,den,z];cm.set(key,c);return c;
 }
 function cdf([s,den,z],x){if(x<=-s)return 0;if(x>=s)return den;return z[x+s];}
 function density(low,high,target,w,a){
  const on=target+w,off=target-w,base=off>=0?high:low;
  const up=ceilInt(Qc*cdf(low,on),low[1]);
  let down=Math.floor(Qc*cdf(base,off)/base[1]);
  if(down*base[1]>Qc*cdf(base,off))down--;
  return ceilInt(L*(up-down)*Q,a*Qc);
 }
 function mul(a,b){return ceilInt(a*b,Q);}
 let skipped=0,NUM=0;
 X[0]=2*L;
 for(let i1=0;i1<L;i1++)for(let i2=0;i2<L;i2++)for(let i3=0;i3<L;i3++)for(let i4=0;i4<L;i4++){
  X[1]=2*i1+1;X[2]=2*i2+1;X[3]=2*i3+1;X[4]=2*i4+1;
  for(let m=1;m<32;m++){
   let p=free[m].reduce((a,b)=>X[a]>=X[b]?a:b),a=X[p]-(p===0?0:1);
   denoms[m]=a;
   if(!a){center[m]=0;continue;}
   const L0=free[m].filter(j=>j!==p),vary=j=>j===0?0:1;
   const low=pack(L0.map(j=>X[j]-vary(j)).filter(x=>x>0));
   const high=pack(L0.map(j=>X[j]+vary(j)));
   const upper=X[p]+vary(p);
   const err=[1,2,3,4].filter(j=>!(m>>j&1)).length;
   desc[m]=[low,high,upper,err,a];
   center[m]=density(low,high,0,upper,a);
  }
  for(let sign=0;sign<16;sign++){
   Y[0]=X[0];let sum=Y[0];for(let j=1;j<5;j++)sum+=Y[j]=(sign>>(j-1)&1)?X[j]:-X[j];
   U[0]=0;for(let m=1;m<32;m++){
    const u=m&-m;U[m]=U[m^u]+Y[31-Math.clz32(u)];
    if(!denoms[m]){actual[m]=0;continue;}
    const [low,high,w,err,a]=desc[m];actual[m]=density(low,high,Math.max(0,Math.abs(sum-U[m])-err),w,a);
   }
   for(const [i,r,j,k,l,m]of processes){
    let c=center[r],a=actual[j],b=actual[k],d=actual[l],e=actual[m];if(!c||!a||!b||!d||!e)continue;
    integrals[i]+=mul(mul(mul(mul(c,a),b),d),e);NUM++;
   }
  }
 }
return {integrals,den:Q*L**4,NUM,cache:cm.size};
}
function boundaryCap(L,S){
 const perm=(A)=>A.length?A.flatMap(a=>perm(A.filter(b=>a!==b)).map(L=>[a,...L])):[[]];
 let res=0, cc=0,log=Math.log(L),h=1/L;
 function T(R){
  if(R.every(r=>r===R[0])){let p=1,sum=1;for(let i=1;i<R.length;i++){p*=log*R[0]/i;sum+=p;}return h**R[0]*sum;}
  if(R.length===3&&R.some((r,i)=>R.indexOf(r)!==i)){
   let L=R.find((r,i)=>R.indexOf(r)!==i),M=R.find(r=>r!==L),d=M-L;
   return L*L/d**2*h**M+M*((M-2*L)/d**2+L*log/d)*h**L;
  }
  return R.reduce((u,r,i)=>u+h**r*R.reduce((z,s,j)=> i===j?z:z*s/(s-r),1),0);
 }
 for(const p of perm([0,1,2,3,4])){
  let a=0,B=[],first=4;
  for(let k=0;k<4;k++){a|=1<<p[k];let b=S.filter(s=>!(s&~a)).length;if(b&&first===4)first=k;B.push(k+1-b);}
  let w=B.reduce((u,d)=>u/d,1);cc+=w;if(first<4)res+=w*T(B.slice(first));
 }
 return [res,cc];
}

function exactTail8(S){
 const G=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a};
 const R=(a,b=1)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=G(a,b);return [a/g,b/g];};
 const mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),
 add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]), sub=(a,b)=>R(a[0]*b[1]-a[1]*b[0],a[1]*b[1]),
 min=(a,b)=>a[0]*b[1]<=b[0]*a[1]?a:b, less=(a,b)=>a[0]*b[1]<b[0]*a[1],
 pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k));
 const perm=(A)=>A.length?A.flatMap(a=>perm(A.filter(b=>a!==b)).map(L=>[a,...L])):[[]];
 const deg=m=>m.toString(2).replace(/0/g,"").length;let b0=[0,0,0,0,0];for(let j=0;j<5;j++)for(let k=0;k<5;k++)if(S[k]>>j&1)b0[j]|=1<<k;
 if(Math.max(...b0.map(deg))>Math.max(...S.map(deg)))S=b0;
 let root=0;for(let j=1;j<5;j++)if(deg(S[j])>deg(S[root]))root=j;
 const h=R(1,8),one=R(1),zero=R(0),Lminus=R(20794,10000),Lplus=R(20795,10000);
 let lnLower=R(0);
 for(let j=0;j<8;j++){let k=BigInt(2*j+1);lnLower=add(lnLower,R(6n,k*3n**k));}
 let lnUpper=add(lnLower,R(54n,8n*17n*3n**17n));
 if(!less(Lminus,lnLower)||!less(lnUpper,Lplus))throw Error("ln8 bracket");
 function T(D,up){
  if(!D.length)return zero;
  if(D.every(r=>r===D[0])){
   let p=one,sum=one,ln=up?Lplus:Lminus;for(let i=1;i<D.length;i++){p=mul(p,mul(R(D[0],i),ln));sum=add(sum,p);}
   return mul(pow(h,D[0]),sum);
  }
  if(D.length===3&&D.some((r,i)=>D.indexOf(r)!==i)){
   let l=D.find((r,i)=>D.indexOf(r)!==i),m=D.find(r=>r!==l),d=m-l,ln=(d>0)===up?Lplus:Lminus;
   let a0=mul(R(l*l,d*d),pow(h,m)),a1=mul(mul(R(m),pow(h,l)),add(R(m-2*l,d*d),mul(R(l,d),ln)));
   return add(a0,a1);
  }
  return D.reduce((u,r,i)=>add(u,mul(pow(h,r),D.reduce((z,s,j)=> i===j?z:mul(z,R(s,s-r)),one))),zero);
 }
 let res=zero;
 for(const p of perm([0,1,2,3,4])){
  let a=0,B=[],first=4,other=4,E=[],before=0;
  for(let k=0;k<4;k++){a|=1<<p[k];let b=S.filter(s=>!(s&~a)).length,br=S.some((s,i)=>i!==root&&!(s&~a));
   if(b&&first===4)first=k;if(br&&other===4)other=k;
   B.push(k+1-b);E.push(b-before);before=b;
  }
  if(B.some(d=>d<1))throw Error("non-strict mask");
  if(first===4)continue;
  let w=R(1,B.reduce((u,d)=>u*d,1)),base=mul(w,T(B.slice(first),true));
  let x=first===other?zero:sub(base,mul(w,T(B.slice(other),false)));
  if(other===2){
    let z=B[2]+1;
    x=add(x,mul(mul(R(3,2*B[0]*B[1]*z),pow(R(8,5),E[3])),pow(h,z)));
  }
  if(other===1){
    let z=B[2]+1, pos=mul(mul(R(2,z),pow(R(4,3),E[3])),pow(h,z)),neg;
    if(E[2]===0)neg=mul(pow(h,B[1]+1),R(1,B[1]+1));
    else if(E[2]===1)neg=mul(pow(h,B[1]+1),add(mul(Lplus,R(1,B[1]+1)),R(1,(B[1]+1)**2)));
    else neg=mul(pow(h,z),R(1,(E[2]-1)*z));
    neg=mul(mul(neg,R(4)),pow(R(8,3),E[3]));
    x=add(x,mul(R(1,4*B[0]),add(pos,neg)));
  }
  res=add(res,min(base,x));
 }
 return (res[0]*1000000n+res[1]-1n)/res[1];
}

const {integrals:I,den}=rigorousGrid(8,M);
if(den!==409600000)throw Error("cell denominator");
let delta=0n,im=0,nn=0,round=0n;
const scale=15288000n,sz=2048000000n;let total=base*sz;
for(let i=0;i<M.length;i++){
 let {a,w,J}=M[i],old=BigInt(J),T=exactTail8(a),v=10n*BigInt(I[i])+2048n*T;
 round+=T*BigInt(w);
 if(v*scale<old*sz){total-=(old*sz-v*scale)*BigInt(w);im+=w;nn++;}
}
let W=scale*sz, O=726485760n,D=10n**19n,t=1896n;

if (total!==227218081648188192000000n || W!==31309824000000000n ||
    all.length!==198 || M.length!==93 || im!==1150350 || nn!==88 ||
    round!==660379735200n || t*total*O>=D*W)
  throw Error("weight, mask, or strict-union check failed");
if (t*total*O*500000000000000000000n!==D*W*499801673410447457709n)
  throw Error("reduced strict-union fraction failed");
let fact38=1n, pow38=1n, num38=1n;
for(let j=1n;j<=59n;j++){
  fact38*=j; pow38*=38n; num38=j*num38+pow38;
}
if(t*num38<=D*fact38)throw Error("log(1/t) < 38 not certified");
if(sorted!==23700 || all.reduce((s,o)=>s+o.w,0)!==2042975 ||
   M.reduce((s,o)=>s+o.w,0)!==1217550)throw Error("raw mask count failed");
console.log("a(5) > 1.896e-16");
console.log("all mask orbits:", all.length, "; strict Hall:", M.length);
console.log("improved orbits:", nn, "; labelled mask weight:", im);
console.log("weighted lower-bound coefficient:", total.toString() + "/" + W.toString());
console.log("strict union fraction: 499801673410447457709/500000000000000000000");
