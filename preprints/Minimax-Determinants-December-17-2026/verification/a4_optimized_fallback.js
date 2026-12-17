'use strict';
// Standalone verified large optimized-mean branch; excludes all other branches.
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
