'use strict';
// Exact proof for two width polynomials, parameter x in [0,1].
const Abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=Abs(a);b=Abs(b);while(b){let t=a%b;a=b;b=t}return a};
function norm(L,z){L=L.slice();while(L.length>1&&L.at(-1)===0n)L.pop();const g=L.reduce(gcd,z);return [L.map(x=>x/g),z/g]}
const Q=(a,b=1)=>norm([BigInt(a)],BigInt(b));
const add=([a,b],[c,d])=>norm(Array.from({length:Math.max(a.length,c.length)},(_,i)=>(a[i]||0n)*d+(c[i]||0n)*b),b*d);
const neg=([a,b])=>[a.map(x=>-x),b], sub=(a,b)=>add(a,neg(b));
const mul=([a,b],[c,d])=>{let z=Array(a.length+c.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<c.length;j++)z[i+j]+=a[i]*c[j];return norm(z,b*d)};
const p=(...a)=>a.reduce(mul,Q(1)), q=(...a)=>a.reduce(add,Q(0)),sq=a=>mul(a,a);
const m=Q(3,50),t=Q(21,625),delta=Q(103,1000),S=Q(4934,2500),u=Q(800,4967),tau=Q(2,25);
const plo=Q(7,20),b=norm([875n,2309n],2500n),A=sub(S,b),c0=p(A,Q(1,2)),J=p(b,sq(c0)),Z=sub(p(Q(2,3),J),u);
const pos=([a,b])=>a.length===1&&a[0]>0n&&b>0n;
if(!pos(sub(u,p(sub(Q(2,3),delta),p(S,S,S,Q(1,27)))))||!pos(sub(tau,p(Q(2),t))))throw Error("D or T guard");
const Ccap=p(delta,Q(1,2),q(p(q(Q(167,100),t),Q(66,100)),p(Q(12,100),Q(167,100),Q(101,100))));
if(!pos(sub(tau,Ccap)))throw Error("C guard");
const Kcap=sub(Q(2),p(plo,sub(Q(1),p(Q(1,2),delta))));
if(!pos(sub(Q(167,100),Kcap)))throw Error("K guard");
if(!pos(sub(Q(66,100),p(Q(1,4),sq(sub(S,plo))))))throw Error("product guard");
const polys=[0,1].map(s=>{
 const be=s===0?Q(0):Q(1897,2000),ka=s===0?sub(Q(2),b):Q(2);
 const H=sub(ka,p(be,A)),C0=q(p(m,H),p(t,b)),C1=q(H,p(be,m),t,p(delta,q(b,m)));
 const eta=p(Q(2,3),q(C1,p(be,plo))),E=q(C0,p(C1,c0),p(be,sq(c0)));
 return sub(p(Q(4),eta,J,sub(p(tau,J),p(E,c0,Z))),sq(p(sub(p(be,sq(c0)),C0),Z)));
});
const D=64;
const fall=Array.from({length:D+1},(_,i)=>{let x=[1n];for(let j=1;j<=10;j++)x.push(x[j-1]*BigInt(i-j+1));return x});
const min=polys.map(([a,b])=>{
 if(a.length!==11||b<=0n)throw Error("degree or scale");
 let A=null,ix;
 for(let i=0;i<=D;i++){
  const val=a.reduce((s,c,j)=>s+c*fall[i][j]*(fall[D][10]/fall[D][j]),0n);
  if(A===null||val<A){A=val;ix=i}
 }
 return {p:A.toString(),i:ix};
});
if(min[0].p!=="181480140074408432550802727687919186194738819924710819064524800"||min[1].p!=="267098011259953139968014356850736176662917451042766638540660870400"||min.some(({p})=>BigInt(p)<=0n))throw Error("degree 64 replay");
console.log(JSON.stringify({D,count:65,min}));
