const assert=(b,s)=>{if(!b)throw Error(s)};
const P=(a)=>a.length===0?[[]]:a.flatMap((x,i)=>P(a.filter((_,j)=>j!==i)).map(y=>[x,...y]));
const words=P([0,1,2,3]);
function costs(q) {
  const seen=new Map();
  let todo=[[0,0,[0,1,2,3]],[0,0,[3,2,1,0]]];
  while(todo.length) {
    todo.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    const [k,c,r]=todo.shift(), x=r.join("");
    if(seen.has(x))continue;
    seen.set(x,[k,c]);if(x===q.join(""))return [k,c];
    for(let j=0;j<3;j++){const t=r.slice();[t[j],t[j+1]]=[t[j+1],t[j]];todo.push([k+1,c+Number(j===1),t]);}
  }
}
const h=new Map();
for(const p of words) {
  const d=p.map((_,i)=>costs(p.map(j=>(i+j)%4)));
  const key=[d.reduce((s,a)=>s+a[0],0),d.filter(a=>a[0]).length,d.reduce((s,a)=>s+a[1],0)].join();
  h.set(key,(h.get(key)??0)+1);
}
// The third class needs four center crossings as opposed to only two.
assert(h.size===3&&h.get("8,3,2")===8&&h.get("6,4,2")===8&&h.get("8,4,4")===8,"phase table");
console.log(Object.fromEntries(h));
