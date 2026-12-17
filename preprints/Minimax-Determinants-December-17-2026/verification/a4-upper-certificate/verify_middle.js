function replay(){
const U=1n<<36n, Rlo=(a,b=1)=>BigInt(a)*U/BigInt(b),cup=(a,b)=>(a+b-1n)/b,Rhi=(a,b=1)=>cup(BigInt(a)*U,BigInt(b));
const prodL=(a,b)=>a*b/U,prodU=(a,b)=>cup(a*b,U),divL=(a,b)=>a*U/b;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const T=Rlo(2,25), M0=Rlo(264,10000), M1=Rhi(6,100), X0=Rlo(35,100),X1=Rhi(101,100), Mu=Rhi(9934,10000), Delta=Rhi(8,100);
let count=0, deepest=0, leaf=[0,0,0,0,0], margin=U, margins=[U,U,U], fail=null;
function cover(lo,hi,depth){
 count++; deepest=Math.max(depth,deepest); if(count>10e6){fail=[lo,hi,"cap"];return false;}
 const [w,b,c]=hi;
 const m=min(M1,2n*U-lo[0]-lo[1]-lo[2]);
 if(m<M0){leaf[0]++;return true;}
 const h=max(b,c), H=4n*h-prodL(h,h),rho=divL(T,H);
 if(m<=rho){leaf[1]++;return true;}
 const d=min(Delta,cup(2n*w,3n)-divL(2n*T,prodU(Mu,prodU(b,c))));
 if(d<=rho){leaf[2]++;return true;}
 const s=cup(2n*c,3n)-divL(2n*T,prodU(Mu,prodU(w,b)));
 if(s<0n){leaf[3]++;return true;}
 const t=m-rho, K=2n*U-min(lo[0]-cup(d,2n),lo[1]);
 const E=prodU(m+c,K)+prodU(t+s,b)+prodU(t,c)+prodU(s,m);
 const boundW=prodU(d,E);
 const boundC=prodU(cup(s,2n),prodU(K+t,b)+2n*prodU(m,K));
 const boundT=2n*t, B=max(boundT,max(boundC,boundW));
 if(B<=T){
  leaf[4]++;margin=min(margin,T-B);
  for(const [i,a] of [[0,boundW],[1,boundC],[2,boundT]])margins[i]=min(margins[i],T-a);
  return true;
 }
 if(depth>=48){fail=[lo,hi,depth,boundW,boundC,boundT];return false;}
 let j=0;for(let i=1;i<3;i++)if(hi[i]-lo[i]>hi[j]-lo[j])j=i;
 const hd=hi.slice(), ld=lo.slice();hd[j]=ld[j]=(lo[j]+hi[j])/2n;
 return cover(lo,hd,depth+1)&&cover(ld,hi,depth+1);
}
const ok=cover([X0,X0,X0],[X1,X1,X1],0);
return {ok,count,deepest,leaf,margin:String(margin),margins:margins.map(String),fail:fail?.map(z=>String(z))};
}

const t=replay();
if(!t.ok||t.count!==5491||t.deepest!==20||String(t.leaf)!=="662,506,40,0,1538"||t.margin!=="47559")throw Error(JSON.stringify(t));
console.log(t);
