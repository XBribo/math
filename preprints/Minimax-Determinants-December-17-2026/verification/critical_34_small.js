'use strict';
// Independent binary-position enumeration, followed by shared-endpoint DP.
// No numerical realizations or floating-point determinant estimates are used.
function capacity(lengths, touch, q) {
  let value=[0,-Infinity];
  for(let i=0;i<lengths.length;i++){
    let next=[-Infinity,-Infinity];
    for(let left=0;left<=1;left++){
      if(touch[i]){
        for(let right=0;right<=1;right++){
          next[1-right]=Math.max(next[1-right],value[left]+Math.floor((lengths[i]-left-right)/q));
        }
      } else {
        next[0]=Math.max(next[0],value[left]+Math.floor((lengths[i]-left)/q));
      }
    }
    value=next;
  }
  return value[0];
}
const expected={'3:3':[31,0,0,31], '3:4':[1016,120,0,896], '3:5':[41965,9009,756,32200],
                '4:3':[34,0,0,34], '4:4':[1589,35,0,1554], '4:5':[90035,3586,504,85945]};
for(let j=3;j<=4;j++) for(let n=3;n<=5;n++){
  const m=n*n-2, good=3*n-2-j, limit=1<<m;
  const result={j,n,total:0,residual:0,pure:0,geometricSat:0,mixed:0,generic:0};
  for(let k=(1<<good)-1;k<limit;){
    result.total++;
    let packed=0;
    for(let i=0;i<m;i++) if(k>>i&1){packed++;i+=2;}
    if(packed<n){
      result.residual++;
      const starts=[],ends=[],lengths=[];
      for(let i=0;i<m;i++){
        if(!(k>>i&1)) continue;
        const start=i;
        while(i+1<m&&(k>>(i+1)&1)) i++;
        starts.push(start);ends.push(i);lengths.push(i-start+3);
      }
      const touch=ends.map((end,i)=>starts[i+1]===end+2);
      const sat=lengths.reduce((a,b)=>a+b,0)-touch.filter(Boolean).length===5*(n-1);
      if(sat)result.geometricSat++;
      let pure=false;
      for(let q=3;q<=n;q++) if(capacity(lengths,touch,q)>=n+3-q) pure=true;
      if(pure)result.pure++;else if(n>=5&&sat)result.mixed++;else result.generic++;
    }
    const c=k&-k,r=k+c;k=(((r^k)>>>2)/c)|r;
  }
  const check=[result.residual,result.pure,result.mixed,result.generic];
  if(check.some((v,i)=>v!==expected[j+':'+n][i])) throw new Error(JSON.stringify(result));
  console.log(JSON.stringify(result));
}
