// Offline replay of the synthetic-only experiments. No network or graph files.
// Only the run design is imported. Observed results are output-only artifacts.
const {gen, gso, lll, parity, sphere} = require("./pilot.cjs");
const {infer, impose, blockReduce, beam, expand, volume} = require("./core.cjs");
const design = require("./design.json");

// B2. A fixed power law on the allowed partial energy.
function pruned(K,maxNodes,power=1.5,floor=2,offset=0) {
  const k=K.length,n=K[0].length,{mu,d}=gso(K),p=parity(K);
  if(!p)return {nodes:0,err:"parity"};
  let z=new Int32Array(k),nodes=0,sol=null,deep=k,used=[];
  let caps=Float64Array.from({length:k},(_,i)=>Math.min(n,floor+offset*(k-i)+n*((k-i)/k)**power)+1e-6);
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

// B3. The first beam used an ordinary stable sort.
function sortedBeam(K,width=2048) {
  const k=K.length,n=K[0].length,{mu,d}=gso(K),p=parity(K);
  if(!p)return {nodes:0};
  const z0=new Int32Array(k);
  let a=[{z:z0,l:0,nonzero:false}],deep=k,nodes=0,used=[];
  for(let i=k-1;i>=0;i--) {
    let b=[];
    for(let row of a) {
      nodes++;
      let z=row.z,c=0;
      for(let j=i+1;j<k;j++)c-=mu[j][i]*z[j];
      let x=p[i]+2*Math.round((c-p[i])*.5),sg=x<c?2:-2;
      for(let s=0;s<2;s++) {
        let h=x+s*sg,v=row.l+(h-c)**2*d[i];
        if(v>n+1e-6)break;
        if(!row.nonzero&&h<0)continue;
        b.push({z,h,l:v,nonzero:row.nonzero||h!==0});
      }
    }
    if(!b.length)break;
    b.sort((u,v)=>u.l-v.l);
    if(b.length>width)b.length=width;
    for(let row of b){row.z=row.z.slice();row.z[i]=row.h}
    a=b;deep=i;
    if(i%8===0)used.push(Math.round(a[0].l*10)/10);
  }
  if(deep===0)for(let {z} of a) {
    const x=new Int32Array(n);
    for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[j];
    if(x.every(v=>v*v===1))return {nodes,sol:x,deep,used};
  }
  return {nodes,deep,used};
}

// B5. Experimental coordinate penalties change which partial vectors survive.
function boxBeam(K,{width=2048,weight=1,mode=0,start=48}) {
  const k=K.length,n=K[0].length,{mu,d,R}=gso(K),p=parity(K);
  if(!p)return {nodes:0};
  let z=new Int32Array(k*width),a=new Float64Array(width),s=new Uint8Array(width);
  let nz=z.slice(),na=a.slice(),ns=s.slice();
  let has=1,deep=k,nodes=0,used=[];
  let y=new Float32Array(n*width),ny=y.slice(),energy=new Float64Array(2*width),step=energy.slice();
  const idx=new Uint32Array(2*width),h=new Int32Array(2*width),l=new Float64Array(2*width);
  for(let i=k-1;i>=0;i--) {
    let count=0;
    for(let u=0;u<has;u++) {
      nodes++;
      let q=k*u,c=0;
      for(let j=i+1;j<k;j++)c-=mu[j][i]*z[q+j];
      let x=p[i]+2*Math.round((c-p[i])*.5),sg=x<c?2:-2;
      for(let t=0;t<2;t++) {
        let v=x+t*sg,e=a[u]+(v-c)**2*d[i];
        if(e>n+1e-6)break;
        if(!s[u]&&v<0){if(x===0)v=-v;else continue}
        let r=2*u+t;
        idx[count++]=r;
        h[r]=v;
        energy[r]=e;
        step[r]=v-c;
        if(i<start) {
          let diff=0,t=step[r],q=n*u,x=R[i];
          for(let j=0;j<n;j++){
            let z=Math.abs(y[q+j]+t*x[j]);
            if(mode===0)diff+=(z-1)**2;
            else if(mode===1)diff+=Math.max(0,z-1)**2;
            else if(mode===2)diff+=z**4;
            else if(mode===3)diff-=Math.sqrt(.25+z*z);
          }
          l[r]=e+weight*diff;
        } else l[r]=e;
      }
    }
    if(!count)break;
    if(count>width) {
      let left=0,right=count-1;
      // Stable tie-breaking by source index in a deterministic quickselect.
      while(left<right) {
        let mid=idx[(left+right)>>1],v=l[mid],a=left,b=right;
        while(a<=b) {
          while(l[idx[a]]<v || (l[idx[a]]===v&&idx[a]<mid))a++;
          while(l[idx[b]]>v || (l[idx[b]]===v&&idx[b]>mid))b--;
          if(a<=b){let x=idx[a];idx[a++]=idx[b];idx[b--]=x}
        }
        if(width-1<=b)right=b;
        else if(width-1>=a)left=a;
        else break;
      }
      count=width;
    }
    let best=n+1;
    for(let u=0;u<count;u++){
      let r=idx[u],v=r>>1;
      nz[u*k+i]=h[r];
      for(let j=i+1;j<k;j++)nz[u*k+j]=z[v*k+j];
      ns[u]=+(s[v]||h[r]!==0);
      na[u]=energy[r];
      let t=step[r],x=R[i];
      for(let j=0;j<n;j++)ny[u*n+j]=y[v*n+j]+t*x[j];
      best=Math.min(best,na[u]);
    }
    [y,ny]=[ny,y];[a,na]=[na,a];[s,ns]=[ns,s];[z,nz]=[nz,z];
    has=count;deep=i;
    if(i%8===0)used.push(Math.round(best*10)/10);
  }
  if(deep===0)for(let r=0;r<has;r++) {
    const x=new Int32Array(n);
    for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[r*k+j];
    if(x.every(v=>v*v===1))return {nodes,sol:x,deep,used};
  }
  return {nodes,deep,used};
}

// B10. Successive tours reuse only the basis within this one trial.
function attempt(W,config) {
  const {beta=26,rounds=[4,2,2,2,2,2,2],limit=30000,width=8192}=config;
  let t0=Date.now(),n=W.length,G=infer(W);
  let B=G.map((x,i)=>Float64Array.from({length:2*n},(_,j)=>j<n?+(i===j):32*x[j-n]));
  lll(B,.99);
  let K=B.filter(x=>x.subarray(n).every(u=>u===0)).map(x=>x.slice(0,n));
  const odd=2*G[0][0]>=n;
  if(odd)impose(K);
  let m=G[0][0],k=K.length,prep=Date.now()-t0,stages=[];
  for(let tours of rounds) {
    const t1=Date.now(),bk=blockReduce(K,beta,tours,limit),t2=Date.now();
    const row=K.find(x=>x.every(u=>Math.abs(u)===1));
    let r=row?{sol:row,nodes:0}:(odd?volume(K,config):beam(K,width));
    let hit=!!r.sol && G.every(x=>x.reduce((s,v,i)=>s+v*r.sol[i],0)===0);
    stages.push({tours,bk:t2-t1,extra:Date.now()-t2,visits:bk.visits,nodes:r.nodes,deep:r.deep});
    if(hit)return {m,k,prep,stages,hit};
  }
  return {m,k,prep,stages,hit:false};
}

// B12. Independent starts with cyclically reindexed rows and columns.
function cycled(W,config){
  let n=W.length, attempts=[];
  for(let i=0;i<config.restarts;i++) {
    let offset=(i*37)%n;
    let P=Array.from({length:n},(_,j)=>W[(j+offset)%n].map((_,k)=>W[(j+offset)%n][(k+offset)%n]));
    let {stages,prep,m,k,hit}=attempt(P,config);
    attempts.push([prep,stages[0].bk,stages[0].extra,stages[0].deep]);
    if(hit)return {hit,m,k,attempts};
  }
  return {hit:false,attempts};
}

// Consolidation of the historical experiment drivers.
function trial(W,v,config) {
  if(v===10)return attempt(W,config);
  if(v===12)return cycled(W,config);
  const {beta=16,tours=2,limit=30000,odd=false,cap=2e6,width=2048}=config;
  let t0=Date.now(),n=W.length,G=infer(W);
  let B=G.map((x,i)=>Float64Array.from({length:2*n},(_,j)=>j<n?+(i===j):32*x[j-n]));
  lll(B,.99);
  let K=B.filter(x=>x.subarray(n).every(u=>u===0)).map(x=>x.slice(0,n));
  let t1=Date.now();
  if(odd)impose(K);
  let bk=blockReduce(K,beta,tours,limit,config.blockVol),t2=Date.now();
  let row=K.find(x=>x.every(u=>Math.abs(u)===1)),r={sol:row,nodes:0};
  if(!row) {
    switch(v) {
      case 1: if(!odd)r=sphere(K,cap); break;
      case 2: r=pruned(K,cap,config.power,config.floor,config.offset); break;
      case 3: r=sortedBeam(K,width); break;
      case 4: case 11: r=beam(K,width); break;
      case 5: r=boxBeam(K,config); break;
      case 6: case 8: r=beam(K,width,{odd:true}); break;
      case 7: r=beam(K,width,{...config,narrow:true}); break;
      case 9: r=volume(K,config); break;
      case 13: case 14:
        r=beam(K,width);
        if(!r.sol)r=expand(K,r.caps,{...config,monotone:v===14});
        break;
      default: throw Error("Unknown variant");
    }
  }
  const ok=r.sol && G.every(x=>x.reduce((s,w,i)=>s+w*r.sol[i],0)===0);
  let gs=gso(K).d;
  const profile=v===8?[...gs].reverse().filter((x,i)=>i%4===0).map(x=>Math.round(x*10)/10):undefined;
  return {m:G[0][0],k:K.length,row:!!row,nodes:r.nodes,deep:r.deep,used:r.used,hit:!!ok,
    prep:t1-t0,bk:t2-t1,extra:Date.now()-t2,gs:[gs[0],gs[gs.length-1]],profile,...bk};
}

function replay(id) {
  const group=design[id-1];
  if(!group||group.id!==id)throw Error("Invalid trial group");
  const {version,nms,config,batch}=group;
  let attempts=[],t=Date.now(),v=Number(version.slice(5));
  for(const [n,m] of nms)for(const seed of batch){
    try {
      const W=gen(n,m,seed);
      for(let i=0;i<n;i++)W[i][i]=0;
      attempts.push({n,expected:m,seed,...trial(W,v,config)});
    } catch(e) {
      attempts.push({n,expected:m,seed,error:e.message});
    }
  }
  return {id,attempts,wall:Date.now()-t};
}

if (require.main===module) {
  const args=process.argv.slice(2);
  if(!args.length) {
    for(const g of design)console.log(g.id,g.name,g.version,g.nms,g.batch,g.config);
  } else {
    const ids=args.length===1&&args[0]==="all"?design.map(g=>g.id):args.map(Number);
    for(const id of ids)console.log(JSON.stringify(replay(id)));
  }
}
module.exports={replay};
