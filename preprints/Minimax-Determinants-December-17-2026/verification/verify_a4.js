'use strict';
const args=process.argv.slice(2);
if(args.length!==10)throw Error('usage: node verify_a4.js K n1 n2 ... n9');
const nums=args.map(BigInt),K=nums.shift();
if(K<=0n||nums.some(x=>x<-K||x>=K)||new Set(nums).size!==9)throw Error('invalid witness');
const all=[...nums,K];
function perms(a){if(a.length===0)return [[]];return a.flatMap(v=>perms(a.filter(w=>w!==v)).map(p=>[v,...p]));}
const four=perms([0,1,2,3]);const sym=[];
for(const R of four)for(const C of four)for(const T of [false,true]){
 sym.push(Array.from({length:16},(_,k)=>{const i=k>>2,j=k&3;return 4*R[T?j:i]+C[T?i:j];}));
}
const bin=new Uint8Array(65536);const reps=[];
for(let m=0;m<65536;m++){
 if(bin[m])continue;
 const P=[];for(let j=0;j<16;j++)if((m>>j)&1)P.push(j);
 if(P.length!==9)continue;
 reps.push(P);
 for(const H of sym){let v=0;for(const i of P)v|=1<<H[i];bin[v]=1;}
}
const labels=Uint8Array.from(perms([0,1,2,3,4,5,6,7,8]).flat());
const det2=[];
for(const a of all)for(const b of all)for(const c of all)for(const d of all)det2.push(a*d-b*c);
const f=(a,b,c,d)=>det2[((10*a+b)*10+c)*10+d];
let ans=null,where=null,count=0;
for(const P of reps){
 const H=new Uint8Array(16);H.fill(9);
 for(let k=0;k<labels.length;k+=9){
  for(let j=0;j<9;j++)H[P[j]]=labels[k+j];
  const [a,b,c,d,e,g,h,i,j,k1,l,m,n,p,q,r]=H;
  let D=f(a,b,e,g)*f(l,m,q,r)-f(a,c,e,h)*f(k1,m,p,r)+f(a,d,e,i)*f(k1,l,p,q)
       +f(b,c,g,h)*f(j,m,n,r)-f(b,d,g,i)*f(j,l,n,q)+f(c,d,h,i)*f(j,k1,n,p);
  if(D<0n)D=-D;
  if(ans===null||D<ans){ans=D;where=Array.from(H,id=>all[id].toString());}count++;
 }
}
if(reps.length!==26||count!==9434880)throw Error('unexpected enumeration');
console.log(JSON.stringify({den:K.toString(),nums:nums.map(String),orbits:reps.length,count,minNum:ans.toString(),minDen:(K**4n).toString(),oneMinimizer:where}));
