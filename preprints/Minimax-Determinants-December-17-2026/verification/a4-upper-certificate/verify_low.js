
'use strict';
const P=[86436n,-345824n,190177n,-10991n,203n,-1n];
function ch(n,k){if(k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
function bernsteinTimes10(a,b){
 let q=[];for(let j=0;j<=5;j++){
  let v=0n;for(let k=j;k<=5;k++)v+=P[k]*ch(k,j)*a**BigInt(k-j);
  q.push(v*(b-a)**BigInt(j));
 }
 return q.map((_,i)=>q.slice(0,i+1).reduce((r,v,j)=>r+10n*v*ch(i,j)/ch(5,j),0n));
}
const R=[bernsteinTimes10(32n,48n),bernsteinTimes10(48n,98n)],E=[
 [29147240n,10775656n,6379880n,35428200n,123025000n,289425000n],
 [289425000n,809425000n,2098987500n,4776237500n,8996800000n,11328800000n]
];
if(R.some((r,i)=>r.some((s,j)=>s!==E[i][j]||s<=0n)))throw Error('low .08 polynomial certificate');
if(4n*25n**2n>=4n*675n)throw Error('four-run paired mean bound');
console.log('LOW .08: two positive degree-five Bernstein lists, paired mean <.08');
