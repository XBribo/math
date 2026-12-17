// Exact active adjacent-phase budget for A4; no floating arithmetic.
function exactScan(){
 const masks=[511,895,991,1911,1915,1981,4479,4591,4735,4831,4959,4975,4990,5071,5085,5086,5102,5755,5758,5807,5821,5822,5870,13261,13726,13741];
 const N=[-1071348053n,-1004110972n,-865920459n,-628322541n,-246994432n,75254112n,345884875n,587238723n,840322841n,1073741824n];
 const m=Array(10000);for(let a=0;a<10;a++)for(let b=0;b<10;b++)for(let c=0;c<10;c++)for(let d=0;d<10;d++)m[1000*a+100*b+10*c+d]=N[a]*N[d]-N[b]*N[c];
 const G=new Uint8Array(16);const T=28n*((1n<<120n)/1000000n);let tested=0,near=[];
 function u(i,j,k,l){return m[1000*G[i]+100*G[j]+10*G[k]+G[l]];}
 for(const mask of masks){G.fill(9);let ids=[];for(let j=0;j<16;j++)if(mask>>j&1)ids.push(j);
 function rec(i,left){if(i===9){
  tested++;
  let d=u(0,1,4,5)*u(10,11,14,15)-u(0,2,4,6)*u(9,11,13,15)+u(0,3,4,7)*u(9,10,13,14)+u(1,2,5,6)*u(8,11,12,15)-u(1,3,5,7)*u(8,10,12,14)+u(2,3,6,7)*u(8,9,12,13);
  if((d<0n?-d:d)<T)near.push({w:Array.from(G).join(""),d:String(d)});return;
 }
 for(let j=0;j<9;j++)if(left>>j&1){G[ids[i]]=j;rec(i+1,left^(1<<j));}
 }rec(0,511);}
 return {tested,near};
}

const assert=(t,m)=>{if(!t)throw Error(m)};
const pp=[];
(function rec(a,b){if(!b.length)pp.push(a);else for(let j=0;j<b.length;j++)rec([...a,b[j]],b.filter((_,i)=>i!==j));})([],[0,1,2,3]);
const masks=[511,895,991,1911,1915,1981,4479,4591,4735,4831,4959,4975,4990,5071,5085,5086,5102,5755,5758,5807,5821,5822,5870,13261,13726,13741];
const seen=new Set();
for (const m of masks) {
 assert(!seen.has(m),"duplicate mask orbit");
 const P=new Set();
 for(const p of pp)for(const q of pp)for(let t=0;t<2;t++){let z=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(m>>(4*i+j)&1)z|=1<<(t?4*p[j]+q[i]:4*p[i]+q[j]);P.add(z);}
 for(const x of P){assert(!seen.has(x),"intersecting mask orbits");seen.add(x)}
}
assert(seen.size===11440,"mask coverage");
function pol(w,sign){let p=new Map();for(const q of pp){let key=0,s=sign;for(let i=0;i<4;i++){let x=+w[4*i+q[i]];if(x<9)key|=1<<x;for(let j=i+1;j<4;j++)if(q[i]>q[j])s=-s;}p.set(key,(p.get(key)??0)+s)}return [...p].filter(x=>x[1]).sort((a,b)=>a[0]-b[0]);}
const key=(w,s)=>pol(w,s).map(x=>x.join(":")).join(",");
function inv(row){let a=0,b=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){a+=row[i]>row[j];b+=row[i]<row[j];}return Math.min(a,b);}
function half(row){const a=row.slice().sort(),l=row.slice(0,2).sort().join("");return Number(l!==a.slice(0,2).join("")&&l!==a.slice(2).join(""));}
function inspect(w){let A=w.match(/.{4}/g).map(q=>q.split("")),v=[99,99,99,99];for(let t=0;t<2;t++){if(t)A=A[0].map((_,j)=>A.map(r=>r[j]));for(const p of pp){const rr=A.map(r=>p.map(j=>r[j])),s=rr.map(inv),b=[s.reduce((u,x)=>u+x,0),s.filter(x=>x).length,Math.max(...s),rr.reduce((u,r)=>u+half(r),0)];v=v.map((x,i)=>Math.min(x,b[i]));}}return v;}
const R=exactScan(), groups=new Map();
assert(R.tested===9434880&&R.near.length===57,"exact scan counts");
for(const {w,d} of R.near){const n=BigInt(d),p=key(w,n<0n?-1:1);if(!groups.has(p))groups.set(p,{m:n<0n?-n:n,ws:[]});groups.get(p).ws.push(w);}
assert(groups.size===20,"polynomial groups");
const G=[...groups.entries()].sort(([,u],[,v])=>u.m<v.m?-1:1).slice(0,10);
const reference=["6741980925993999","9531694287990999","4762993508991999","9487519096392999","6982497513990999","1987994526990399","3961097248995999","9068459291793999","4950169897392999","1098632954799999"];
const expected=[[3,2,1,1],[2,2,1,0],[3,1,1,1],[4,2,2,1],[2,2,1,0],[1,1,1,1],[2,1,1,0],[2,1,1,0],[3,2,2,1],[3,2,2,1]];
const phase=[
 [["7641","1"],["9980","23"],["2599",""],["3999",""]],
 [["9531",""],["9642","1"],["7899","1"],["0999",""]],
 [["2467","132"],["9953",""],["0899",""],["1999",""]],
 [["9874",""],["9510","13"],["9963","32"],["2999",""]],
 [["6410",""],["9993","3"],["2599",""],["7899","1"]],
 [["9210","2"],["9963",""],["5799",""],["4899",""]],
 [["0345","1"],["9998","3"],["1299",""],["6799",""]],
 [["9860",""],["2459","13"],["9971",""],["3999",""]],
 [["1689","2"],["0459","13"],["9973",""],["2999",""]],
 [["0189","3"],["2369","12"],["4579",""],["9999",""]]
];
const result=G.map(([p,g],i)=>{
 assert(g.ws.includes(reference[i]),"active bundle");
 const v=g.ws.map(inspect).reduce((s,x)=>s.map((a,j)=>Math.min(a,x[j])),[99,99,99,99]);
 assert(v.join()==expected[i].join(),"phase metric");
 const lengths=phase[i].map(x=>x[1].length),middles=phase[i].reduce((u,x)=>u+x[1].split("").filter(z=>z==="2").length,0);
 assert(lengths.reduce((u,x)=>u+x,0)===v[0]&&lengths.filter(x=>x).length<=2&&middles===v[3],"witness costs");
 const w=phase[i].map(([r,q])=>{let t=r.split("");assert(inv(t)===0,"witness baseline");for(const c of q){let j=+c-1;[t[j],t[j+1]]=[t[j+1],t[j]];}return t.join("");}).join("");
 assert(key(w,1)===p||key(w,-1)===p,"witness polynomial");
 return [g.ws.length,v,w];
});
console.log(JSON.stringify({tested:R.tested,near:R.near.length,types:groups.size,result},null,2));
