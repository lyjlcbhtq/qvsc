'use strict';

// The expression assigned to scout is the original, unmodified V8 pilot.
// The standalone Node runner below was added for reproducibility afterwards.
const scout = ((n,seed,maxSteps,goal)=>{
let m=(n+1)>>1,seed0=seed,t0=Date.now(),best=n*n,total=0,bestStep=0;
let rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
let D=new Int32Array(m),A=new Int16Array(m),X=new Int8Array(m),P=new Int8Array(m),local=new Int8Array(m),tenure=new Int32Array(m);
function score(){
 D.fill(0);let E=0;
 for(let k=1;k<m;k++){
  let c=(k&1)?-1:1;A.fill(0);
  for(let i=k+1;i<m;i++){let j=2*k-i,ii=Math.abs(j),sg=j>0&&(j&1)?-1:1,t=X[i]*X[ii]*sg;A[i]+=t;A[ii]+=t;c+=2*t}
  E+=c*c;
  for(let i=0;i<m;i++){let t=A[i];D[i]+=t*(2*t-c)}
 }return E
}
function seq(P){return Array.from({length:n},(_,i)=>{let u=i-m+1;return P[Math.abs(u)]*(u>0&&(u&1)?-1:1)})}
function plain(x){let en=0;for(let k=1;k<n;k++){let s=0;for(let i=0;i<n-k;i++)s+=x[i]*x[i+k];en+=s*s}return en}
let trace=[];
while(total<maxSteps&&best>goal){
 for(let i=0;i<m;i++)X[i]=1-2*(rng()&1);
 tenure.fill(0);let lbest=n*n,age=0;let budget=Math.min(maxSteps-total,m*(4+rng()%4));
 for(let s=0;s<budget;s++){
  let E=score(),a=0,b=100000,c=0;total++;
  if(E<lbest){lbest=E;age=0;local.set(X)}else age++;
  if(E<best){best=E;bestStep=total;P.set(X);trace.push([total,E]);if(E<=goal)break}
  for(let i=0;i<m;i++){
   let d=D[i];if(tenure[i]>s&&E+8*d>=lbest)continue;
   if(d<b){a=i;b=d;c=1}else if(d===b&&(rng()%++c===0))a=i
  }
  X[a]*=-1;tenure[a]=s+2+(m>>4)+(rng()%(2+(m>>3)));
  if(age>m*2){X.set(local);for(let j=0;j<4;j++)X[rng()%m]*=-1;age=0;tenure.fill(0)}
 }
}
let x=seq(P);return {n,seed:seed0,total,best,verify:plain(x),bestStep,ms:Date.now()-t0,x:x.map(t=>t>0?'+':'-').join(""),trace}
});

module.exports = scout;

if (require.main === module) {
  const targets = [[67, 241], [71, 275], [77, 358], [83, 377]];
  const batches = [
    ['smoke', 120000, 230341, 230341],
    ['A', 140000, 230341, 230345],
    ['B', 140000, 230346, 230350]
  ];
  console.log('batch,n,seed,cap,goal,energy,first_best_step,steps,elapsed_ms');
  for (const [label, cap, lo, hi] of batches) {
    for (const [n, target] of targets) {
      for (let seed = lo; seed <= hi; seed++) {
        const out = scout(n, seed, cap, target);
        if (out.best !== out.verify) throw Error('direct energy mismatch');
        console.log([label, n, seed, cap, target, out.best, out.bestStep, out.total, out.ms].join(','));
      }
    }
  }
}
