// Shared numerical helpers for the synthetic study. See README.md.
// All routines work on the graph matrix or a derived lattice, without targets.
const { gso, lll, parity } = require("./pilot.cjs");

// Synthetic data only. The diagonal is reconstructed from zero-diagonal W.
// Positive-definiteness at the half-integer shift avoids the singular case.
function infer(W) {
  const n=W.length;
  let lo=-1, hi=0;
  for(const row of W) hi=Math.max(hi,row.reduce((s,x)=>s+Math.abs(x),0));
  const A=Array.from({length:n},()=>new Float64Array(n));
  function positive(q) {
    for(let i=0;i<n;i++) {
      const x=A[i];
      for(let j=0;j<=i;j++) {
        const y=A[j];
        let v=i===j?q+.5:W[i][j];
        for(let k=0;k<j;k++)v-=x[k]*y[k];
        if(i===j) {
          if(!(v>0))return false;
          x[i]=Math.sqrt(v);
        } else x[j]=v/y[j];
      }
    }
    return true;
  }
  while(lo+1<hi) {
    let m=Math.floor((lo+hi)/2);
    if(positive(m))hi=m;else lo=m;
  }
  return W.map((row,i)=>{let x=row.slice();x[i]=hi;return x});
}

// Optional sublattice: the kernel vectors whose entries have one common parity.
function impose(K) {
  const p=parity(K),h=p.indexOf(1);
  if(h<0)throw Error("inconsistent parity");
  for(let i=0;i<K.length;i++)if(i!==h && p[i])
    for(let j=0;j<K[h].length;j++)K[h][j]+=K[i][j];
  for(let i=0;i<K.length;i++)if(i!==h)
    for(let j=0;j<K[i].length;j++)K[i][j]*=2;
  lll(K,.99);
}

// In-place GSO updates for short block operations, refreshed every tour.
function blockReduce(K,beta,tours,limit,target) {
  let n=K.length,w=K[0].length,mu,d;
  let blocks=0, visits=0, insertions=0, swaps=0, saturated=0;
  function add(i,j,v) {
    const A=mu[i],B=mu[j],x=K[i],y=K[j];
    A[j]+=v;
    for(let a=0;a<j;a++)A[a]+=v*B[a];
    for(let a=0;a<w;a++)x[a]+=v*y[a];
  }
  function swap(i) {
    let j=i-1, A=mu[i],B=mu[j], a=d[j],b=d[i], t=A[j], g=b+a*t*t;
    if(!(g>0)||++swaps>1e6)throw Error("unstable swap");
    for(let k=0;k<j;k++){let u=A[k];A[k]=B[k];B[k]=u}
    let r=A[j]=t*a/g;d[j]=g;d[i]=a*b/g;
    for(let k=i+1;k<n;k++) {
      const x=mu[k],u=x[i];x[i]=x[j]-t*u;x[j]=u+r*x[i];
    }
    let row=K[i];K[i]=K[j];K[j]=row;
  }
  function fix(start) {
    for(let i=Math.max(1,start);i<n;) {
      const A=mu[i];
      for(let j=i-1;j>=0;j--)
        if(Math.abs(A[j])>.500001)add(i,j,-Math.round(A[j]));
      if(d[i]+d[i-1]*A[i-1]*A[i-1]>=.99*d[i-1])i++;
      else {swap(i);i=Math.max(1,i-1)}
    }
  }
  // Enumerate one projected block, accepting only a primitive combination
  // with a unit coefficient to simplify insertion.
  function improve(start,end) {
    blocks++;
    const z=new Int32Array(end),best=new Int32Array(end);
    let h=-1,nodes=0,bound=d[start]*.99;
    let caps=target?new Float64Array(end):null,D=0,v=[0,Math.log(2)];
    if(target)for(let i=end-1;i>=start;i--) {
      const r=end-i;
      if(r>=2)v[r]=v[r-2]+Math.log(2*Math.PI/r);
      D+=.5*Math.log(d[i]);
      caps[i]=Math.exp(2*(Math.log(target)+D-v[r])/r)+1e-6;
    }
    function search(i,l,head) {
      if(i<start) {
        if(head>=0 && l<bound) {
          bound=l;h=head;best.set(z);
        }
        return false;
      }
      if(++nodes>limit)return true;
      let c=0;for(let j=i+1;j<end;j++)c-=z[j]*mu[j][i];
      let a=Math.round(c),dir=a<c?1:-1;
      for(let r=0;;r++) {
        let v=a+((r&1)?(r+1)>>1:-(r>>1))*dir,t=l+(v-c)**2*d[i];
        if(t>=bound||(caps&&t>caps[i]))break;
        if(l===0 && v<0)continue;
        z[i]=v;
        if(search(i-1,t,head<0&&Math.abs(v)===1?i:head))return true;
      }
      return false;
    }
    if(search(end-1,0,-1))saturated++;
    visits+=nodes;
    if(h<0)return;
    insertions++;
    let sign=best[h];
    for(let i=h+1;i<end;i++)swap(i);
    for(let j=start;j<end-1;j++) {
      let v=best[j+(j>=h?1:0)]*sign;
      if(v)add(end-1,j,v);
    }
    for(let i=end-1;i>start;i--)swap(i);
    fix(start);
  }
  for(let t=0;t<tours;t++) {
    ({mu,d}=gso(K));
    fix(1);
    const before=insertions;
    for(let i=0;i+2<n;i++)improve(i,Math.min(i+beta,n));
    if(before===insertions)break;
  }
  return {blocks,visits,insertions,swaps,saturated};
}

// K-best parity search, two nearest children per partial coefficient vector.
// The first nonzero coefficient is positive (global sign symmetry).
function beam(K,width=2048,{odd=false,base=width,start=Infinity,narrow=false}={}) {
  const k=K.length,n=K[0].length,{mu,d}=gso(K),p=odd?K.map(x=>x[0]&1):parity(K);
  if(!p)return {nodes:0};
  let pivot=odd?p.indexOf(1):-1;
  if(odd&&pivot<0)return {nodes:0};
  let z=narrow?new Int16Array(k*width):new Int32Array(k*width),a=new Float64Array(width),s=new Uint8Array(width);
  let nz=z.slice(),na=a.slice(),ns=s.slice();
  let has=1,deep=k,nodes=0,used=[],caps=new Float64Array(k).fill(n);
  const idx=new Uint32Array(2*width),h=new Int32Array(2*width),l=new Float64Array(2*width);
  for(let i=k-1;i>=0;i--) {
    let count=0;
    for(let u=0;u<has;u++) {
      nodes++;
      let q=k*u,c=0;
      for(let j=i+1;j<k;j++)c-=mu[j][i]*z[q+j];
      let step=2,off=p[i];
      if(odd) {
        step=i===pivot?2:1;off=0;
        if(step===2) {
          off=1;for(let j=i+1;j<k;j++)off^=z[q+j]&p[j];
        }
      }
      let x=off+step*Math.round((c-off)/step),sg=x<c?step:-step;
      for(let t=0;t<2;t++) {
        let v=x+t*sg,e=a[u]+(v-c)**2*d[i];
        if(e>n+1e-6)break;
        if(!s[u]&&v<0){if(x===0)v=-v;else continue}
        let r=2*u+t;
        idx[count++]=r;
        h[r]=v;
        l[r]=e;
      }
    }
    if(!count)break;
    let target=i>=start?base:width;
    if(count>target) {
      let left=0,right=count-1;
      // Stable tie-breaking by source index in a deterministic quickselect.
      while(left<right) {
        let mid=idx[(left+right)>>1],v=l[mid],a=left,b=right;
        while(a<=b) {
          while(l[idx[a]]<v || (l[idx[a]]===v&&idx[a]<mid))a++;
          while(l[idx[b]]>v || (l[idx[b]]===v&&idx[b]>mid))b--;
          if(a<=b){let x=idx[a];idx[a++]=idx[b];idx[b--]=x}
        }
        if(target-1<=b)right=b;
        else if(target-1>=a)left=a;
        else break;
      }
      count=target;
    }
    let best=n+1,worst=0;
    for(let u=0;u<count;u++){
      let r=idx[u],v=r>>1;
      if(narrow&&Math.abs(h[r])>32767)throw Error('coefficient overflow');
      nz[u*k+i]=h[r];
      for(let j=i+1;j<k;j++)nz[u*k+j]=z[v*k+j];
      ns[u]=+(s[v]||h[r]!==0);
      na[u]=l[r];
      best=Math.min(best,l[r]);worst=Math.max(worst,l[r]);
    }
    [a,na]=[na,a];[s,ns]=[ns,s];[z,nz]=[nz,z];
    has=count;deep=i;
    if(count===width)caps[i]=worst;
    if(i%8===0)used.push(Math.round(best*10)/10);
  }
  if(deep===0)for(let r=0;r<has;r++) {
    const x=new Int32Array(n);
    for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[r*k+j];
    if(x.every(v=>v*v===1))return {nodes,sol:x,deep,used};
  }
  return {nodes,deep,used,caps};
}

// Empirical bounds from the worst retained energy in each full beam layer.
function expand(K,profile,{cap:maxNodes=1e7,pad=3,monotone=false}) {
  const k=K.length,n=K[0].length,{mu,d}=gso(K),p=parity(K);
  if(!p)return {nodes:0,err:"parity"};
  let z=new Int32Array(k),nodes=0,sol=null,deep=k,used=[];
  let caps=Float64Array.from({length:k},(_,i)=>Math.min(n,profile[i]+pad)+1e-6);
  if(monotone)for(let i=1;i<k;i++)caps[i]=Math.min(caps[i],caps[i-1]);
  function rec(i,energy,nonzero) {
    if(i<0){
      let x=new Int32Array(n);
      for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[j];
      if(x.every(v=>v*v===1)){sol=x;return true}
      return false;
    }
    if(++nodes>maxNodes)return true;
    if(i<deep){deep=i;used.push(energy)}
    let c=0;for(let j=i+1;j<k;j++)c-=mu[j][i]*z[j];
    let x=p[i]+2*Math.round((c-p[i])*.5),sg=x<c?2:-2;
    for(let s=0;;s++){
      let h=x+(s&1?((s+1)>>1):-(s>>1))*sg,v=energy+(h-c)**2*d[i];
      if(v>caps[i])break;
      if(!nonzero&&h<0)continue;
      z[i]=h;if(rec(i-1,v,nonzero||h!==0))return true;
    }
    return false;
  }
  rec(k-1,0,false);
  return {nodes,sol,deep,used:used.filter((_,i)=>i%8===0).map(x=>Math.round(x*10)/10)};
}

// GSO volume-pruned traversal of the same-parity lattice.
function volume(K, {expected=30000,cap=3e6}) {
  const k=K.length,n=K[0].length,{mu,d}=gso(K);
  const p=K.map(x=>x[0]&1),pivot=p.indexOf(1);
  if(pivot<0)return {nodes:0};
  let z=new Int32Array(k),nodes=0,sol=null,deep=k;
  let caps=new Float64Array(k),D=0,v=[0,Math.log(2)],seen=new Uint32Array(k);
  for(let i=k-1;i>=0;i--) {
    const r=k-i;
    if(r>=2)v[r]=v[r-2]+Math.log(2*Math.PI/r);
    D+=.5*Math.log(d[i]);
    caps[i]=Math.min(n,Math.exp(2*(Math.log(expected)+D-v[r])/r))+1e-6;
  }
  function rec(i,energy,nonzero,odd) {
    if(i<0){
      let x=new Int32Array(n);
      for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[j];
      if(x.every(v=>v*v===1)){sol=x;return true}
      return false;
    }
    if(++nodes>cap)return true;
    seen[i]++;deep=Math.min(deep,i);
    let c=0;for(let j=i+1;j<k;j++)c-=mu[j][i]*z[j];
    let step=i===pivot?2:1,off=i===pivot?1-odd:0;
    let x=off+step*Math.round((c-off)/step),sg=x<c?step:-step;
    for(let s=0;;s++){
      let h=x+(s&1?((s+1)>>1):-(s>>1))*sg,v=energy+(h-c)**2*d[i];
      if(v>caps[i])break;
      if(!nonzero&&h<0)continue;
      z[i]=h;
      if(rec(i-1,v,nonzero||h!==0,odd^(p[i]&h)))return true;
    }
    return false;
  }
  rec(k-1,0,false,0);
  return {nodes,sol,deep,used:[...seen].reverse().filter((x,i)=>i%8===0)};
}

module.exports = {infer, impose, blockReduce, beam, expand, volume};
