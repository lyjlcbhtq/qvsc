// Historical V8 pilot, not the submitted solver. No network access.
// String.raw preserves the original helper expressions for a faithful replay.
// eval runs only those source literals. File contents are never treated as code.
const archive = Object.freeze({
wishBase: String.raw`(()=>{
function gen(n,m,seed0){
 let seed=seed0|0,rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};
 let t=Int8Array.from({length:n},()=>rng()&1?1:-1),G=Array.from({length:n},()=>new Int32Array(n)),x=new Int8Array(n);
 for(let j=0;j<m;j++){
  for(let i=0;i<n;i++)x[i]=i<n/2?1:-1;
  for(let i=n-1;i>0;i--){let k=rng()%(i+1),z=x[k];x[k]=x[i];x[i]=z}
  for(let i=0;i<n;i++)x[i]*=t[i];
  for(let i=0;i<n;i++)for(let k=0;k<n;k++)G[i][k]+=x[i]*x[k]
 }
 return G
}
function gso(A){
 let n=A.length,q=A[0].length,R=[],mu=[],d=new Float64Array(n);
 for(let i=0;i<n;i++){
  let x=Float64Array.from(A[i]),u=new Float64Array(n);
  for(let j=0;j<i;j++){
   let y=R[j],c=0;for(let t=0;t<q;t++)c+=x[t]*y[t];c/=d[j];
   for(let t=0;t<q;t++)x[t]-=c*y[t];u[j]=c
  }
  let c=0;for(let t=0;t<q;t++)c+=x[t]*x[t];d[i]=c;R.push(x);mu.push(u)
 }
 return {mu,d,R}
}
function lll(B,delta=0.99,cap=300000){
 let n=B.length,q=B[0].length,{mu,d}=gso(B),swaps=0,reds=0;
 for(let k=1;k<n;){
  let v=mu[k],x=B[k];
  for(let j=k-1;j>=0;j--){if(Math.abs(v[j])<=.500001)continue;
   let c=Math.round(v[j]),u=mu[j],y=B[j];v[j]-=c;reds++;
   for(let i=0;i<j;i++)v[i]-=c*u[i];for(let i=0;i<q;i++)x[i]-=c*y[i]
  }
  let h=k-1,a=d[h],b=d[k],t=v[h],w=b+a*t*t;
  if(w>=delta*a){k++;continue}
  if(!(w>0)||++swaps>cap)throw Error("LLL numerics");
  let s=mu[h];for(let i=0;i<h;i++){let e=v[i];v[i]=s[i];s[i]=e}
  let c=v[h]=t*a/w;d[h]=w;d[k]=a*b/w;
  for(let i=k+1;i<n;i++){let y=mu[i],u=y[k];y[k]=y[h]-t*u;y[h]=u+c*y[k]}
  B[k]=B[h];B[h]=x;k=Math.max(1,h)
 }
 return {swaps,reds}
}
function parity(K){
 let d=K.length,n=K[0].length,A=Array.from({length:n},(_,i)=>Uint8Array.from({length:d+1},(_,j)=>j===d?1:K[j][i]&1));
 for(let i=0;i<d;i++){
  let h=i;while(h<n&&!A[h][i])h++;if(h===n)return null;
  [A[i],A[h]]=[A[h],A[i]];
  for(let j=0;j<n;j++)if(j!==i&&A[j][i])for(let k=i;k<=d;k++)A[j][k]^=A[i][k]
 }
 for(let i=d;i<n;i++)if(A[i][d])return null;
 return A.slice(0,d).map(x=>x[d])
}
function sphere(K,maxNodes=1000000){
 let k=K.length,n=K[0].length,{mu,d}=gso(K),p=parity(K);if(!p)return {error:"parity"};
 let z=new Int32Array(k),nodes=0,leaf=0,sol=null,counts=new Float64Array(k);
 function rec(i,bound,nonzero){
  if(i<0){leaf++;
   let x=new Int32Array(n);for(let j=0;j<k;j++)for(let t=0;t<n;t++)x[t]+=K[j][t]*z[j];
   if(x.every(v=>v*v===1)){sol=x;return true}
   return false
  }
  if(++nodes>maxNodes)return true;counts[i]++;
  let c=0;for(let j=i+1;j<k;j++)c-=mu[j][i]*z[j];
  let x=p[i]+2*Math.round((c-p[i])*.5),sg=x<c?2:-2;
  for(let s=0;;s++){
   let h=x+(s&1?((s+1)>>1):-(s>>1))*sg,v=(h-c)**2*d[i];if(v>bound)break;
   if(!nonzero&&h<0)continue;z[i]=h;if(rec(i-1,bound-v,nonzero||h!==0))return true
  }return false
 }
 rec(k-1,n+1e-6,false);
 return {nodes,leaf,counts:[...counts],sol,gs:[d[0],d[k-1],Math.min(...d),Math.max(...d)]}
}
function test(G,cap=1e6,scale=32,delta=.99){
 let n=G.length,t0=Date.now();
 let B=G.map((row,i)=>Float64Array.from({length:n*2},(_,k)=>k<n?+(i===k):row[k-n]*scale));
 let {swaps,reds}=lll(B,delta),t1=Date.now();
 let K=B.filter(x=>x.subarray(n).every(u=>!u)).map(x=>x.slice(0,n));
 if(!K.length)return {n,err:"noKernel",swaps,reds,k:0,lms:t1-t0};
 let r=sphere(K,cap),check=r.sol&&G.every(row=>row.reduce((s,v,i)=>s+v*r.sol[i],0)===0);
 return {n,m:G[0][0],k:K.length,swaps,reds,lms:t1-t0,ems:Date.now()-t1,...r,check}
}
return {gen,gso,lll,parity,sphere,test}})()`,
wishMC: String.raw`((n,ratio)=>{
 let f=load("qv_pub"+n+"a"+ratio),src=f.content;
 function b64(s){
  let a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",acc=0,u=0,buf=[];
  for(let c of s){let v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;u+=6;if(u>=8){u-=8;buf.push((acc>>u)&255)}}
  return Uint8Array.from(buf)
 }
 function gunzip(b){
  function le(x){return (b[x]|(b[x+1]<<8)|(b[x+2]<<16)|(b[x+3]<<24))>>>0}
  if(b[0]!==31||b[1]!==139||b[2]!==8)throw Error("bad gzip");
  let size=le(b.length-4),crc=le(b.length-8),ptr=10,flags=b[3];
  if(flags&4)ptr+=2+b[ptr]+(b[ptr+1]<<8);
  if(flags&8)while(b[ptr++]);if(flags&16)while(b[ptr++]);if(flags&2)ptr+=2;
  let pos=ptr*8,x=0,out=new Uint8Array(size);
  function read(k){let i=pos>>3,r=(le(i)>>(pos&7))&((1<<k)-1);pos+=k;return r}
  function huff(lens){
    let mx=Math.max(...lens),F=new Int32Array(1<<mx),code=0;
    for(let i=1;i<=mx;i++){
     code*=2;for(let j=0;j<lens.length;j++)if(lens[j]===i){
      let r=0;for(let k=0;k<i;k++)r=(r<<1)|((code>>k)&1);
      for(let k=r;k<F.length;k+=1<<i)F[k]=(j<<5)|i;code++
     }
    }
    return ()=>{let v=F[read(mx)];if(!v)throw Error("bad code");pos+=(v&31)-mx;return v>>5}
  }
  let len=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],last;
  do{
   last=read(1);let kind=read(2),LL,DD;
   if(kind===0){pos=(pos+7)&~7;let count=read(16);read(16);for(let i=0;i<count;i++)out[x++]=read(8);continue}
   if(kind===1){LL=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));DD=huff(Array(32).fill(5))}
   else if(kind===2){
    let nl=257+read(5),nd=1+read(5),nc=4+read(4),sizes=Array(19).fill(0);for(let i=0;i<nc;i++)sizes[order[i]]=read(3);
    let C=huff(sizes),q=[];while(q.length<nl+nd){
     let t=C();if(t<16)q.push(t);else{let count=t===16?3+read(2):t===17?3+read(3):11+read(7);let u=t===16?q[q.length-1]:0;while(count--)q.push(u)}
    }
    LL=huff(q.slice(0,nl));DD=huff(q.slice(nl))
   }else throw Error("bad btype");
   while(true){
    let t=LL();if(t===256)break;if(t<256){out[x++]=t;continue}
    let h=t-257,l=len[h]+read(h===28?0:Math.max(0,(h>>2)-1));
    let d=DD(),k=(d>>1)-1,z=d<4?d+1:1+((2+(d&1))<<k)+read(k);
    if(z>x||x+l>size)throw Error("bad backref");
    while(l--){out[x]=out[x-z];x++}
   }
  }while(!last);
  let check=-1;for(let y of out){check^=y;for(let i=0;i<8;i++)check=(check>>>1)^((check&1)?0xedb88320:0)}
  if(x!==size||(~check>>>0)!==crc)throw Error("CRC mismatch");return out
 }
 let bytes=gunzip(b64(src)),lines=[],start=0;
 for(let i=0;i<=bytes.length;i++)if(i===bytes.length||bytes[i]===10){if(i>start&&bytes[start]>=48&&bytes[start]<=57)lines.push(String.fromCharCode(...bytes.subarray(start,i)));start=i+1}
 let [nn,edges]=lines.shift().trim().split(/\s+/).map(Number);if(nn!==n||edges!==lines.length)throw Error("incorrect size");
 let G=Array.from({length:n},()=>new Int32Array(n)),W=0;
 for(let i=0;i<n;i++)G[i][i]=n*ratio;
 for(let line of lines){
  let [x,y,w]=line.trim().split(/\s+/).map(Number);x--;y--;if(!(x>=0&&y>=0&&x<n&&y<n&&x!==y&&w&&!(G[x][y])))throw Error("invalid edge");G[x][y]=G[y][x]=w;W+=w
 }
 return {G,W,edges,n,bytes:bytes.length,ub:(2*W+n*n*ratio)/4};
})`,
wishPublicCheck: String.raw`((n,ratio,source="wishBase",args=[2e6,32,.99])=>{
 let t=Date.now(),R=eval(load("wishMC"))(n,ratio),readMs=Date.now()-t,L=eval(load(source));
 let {counts,sol,...res}=L.test(R.G,...args),cut=null;
 if(sol){cut=0;for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(sol[i]!==sol[j])cut+=R.G[i][j]}
 return {n,ratio,source,args,readMs,fullMs:Date.now()-t,N:R.edges,target:R.ub,cut,...res}
})`
});

// The original GitHub connector transport is archived as inert comments.
// The offline adapter below instead reads exactly one optional local .mc.gz.
// qvsc = (async(method,args,tag=null)=>{
//  const repo="qvsc-bench/qvsc",f=tools["mcp__codex_apps__github_"+method],a=Object.assign(method.includes("search_")||method==="fetch_file"?{repository_full_name:repo}:{repo_full_name:repo},args);
//  let result=await f(a),out=result.structuredContent||result.content||result;
//  if(tag)store("qv_"+tag,out);return out
// })
// wishRead = (async(n,ratio)=>{
//  let q=eval(load("qvsc")),path="problems/maxcut/instances/planted/planted-wishart-n"+n+"-a"+ratio+".mc.gz",r=await q("fetch_file",{path,encoding:"base64",ref:load("qv_latest").commits[0].sha},"pub"+n+"a"+ratio);
//  text([path,r.content?.length,r.encoding,r.sha,r[0]?.text?.slice(0,130),r.content?.slice(0,4)])
// })

let localGraph;
function load(name) {
  if (Object.hasOwn(archive, name)) return archive[name];
  if (name === "qv_pub100a0.5" && localGraph) return localGraph;
  throw Error("Unknown pilot resource");
}

// Reconstructed orchestration of the two synthetic batches. The solver and
// graph generator above are the original code. Do not return sign vectors.
function synthetic() {
  const init = [], trials = [];
  let L = eval(load("wishBase"));
  for (const n of [32,64,100,128,156]) {
    const { counts, sol, ...r } = L.test(L.gen(n,n/2,138497));
    init.push(r);
  }
  L = eval(load("wishBase"));
  for (const n of [64,100,128,156]) {
    for (const m of [n/2,n/4]) {
      for (let seed=300281; seed<=300284; seed++) {
        const { counts, sol, ...r } = L.test(L.gen(n,m,seed),2e6,32,.99);
        trials.push({seed,...r});
      }
    }
  }
  return {init,trials};
}

function replayGraph(path) {
  const file = require("node:fs").readFileSync(path);
  // This is the Git blob ID of the compressed INPUT GRAPH. It does not
  // identify any solution. The small historical inflater is for this file only.
  const blob = require("node:crypto").createHash("sha1")
    .update("blob " + file.length + "\0").update(file).digest("hex");
  if (blob !== "9240b27ac5addb0cdd1b4fcaef2a43c0e755f2f2")
    throw Error("Expected the pinned public input graph");
  localGraph = { content: file.toString("base64") };
  const replay = eval(load("wishPublicCheck"));
  return replay(100, 0.5, "wishBase", [2000000,32,.99]);
}

if (typeof module !== "undefined" && require.main === module) {
  const args = process.argv.slice(2);
  if (args.length === 1 && args[0] === "synthetic") {
    console.log(JSON.stringify(synthetic(),null,2));
  } else if (args.length === 2 && args[0] === "graph") {
    console.log(JSON.stringify(replayGraph(args[1]),null,2));
  } else {
    throw Error("Usage: node pilot.cjs synthetic | node pilot.cjs graph PATH_TO_PINNED_MC_GZ");
  }
}
if (typeof module !== "undefined") module.exports = eval(load("wishBase"));
