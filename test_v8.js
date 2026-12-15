const fs=require('fs'),vm=require('vm'),assert=require('node:assert/strict'),{Worker}=require('node:worker_threads');
const source=fs.readFileSync(process.argv[2]||'index.html','utf8').split('<script>\n')[1].split('</script>')[0],ctx=vm.createContext({console,Date,setTimeout,clearTimeout});
vm.runInContext(source.slice(0,source.indexOf('function frameAt(')),ctx);
vm.runInContext(source.slice(source.indexOf('function researchKernel('),source.indexOf('// v8 UI;')),ctx);
const run=(s)=>vm.runInContext(s,ctx),json=x=>JSON.parse(JSON.stringify(x));
const modes=['free','on','off'];
const input=run(`(()=>{const s={...defaults,dimension:1,cap:9,removed:0,jitter:0,threshold:1,lu:10.379421,temp:2},m=generate(s),n=m.pts.length;return {s,m,n,center:m.pts.findIndex(p=>p.center),boundary:boundaryIndices(s,m),delta:weights(s,n).map(x=>x*s.deltaFinal),V:pairMatrix(s,m)}})()`);
ctx.input=input;
let max=0;
for(let range of ['full','nearest'])for(let c of modes)for(let b of modes){
 const r=run(`(()=>{const {s,m,n,center,boundary,delta}=input,ss={...s,origin:'${c}',boundary:'${b}',interactionRange:'${range}'},V=pairMatrix(ss,m),fixed=researchFixed(n,center,boundary,'${c}','${b}'),a=researchKernel({n,V,delta,fixed,temp:s.temp},()=>{}),e=gibbsExact(ss,m,V);return {a,e,fixed:Array.from(fixed)}})()`);
 assert(r.a.exact);for(let i=0;i<input.n;i++){max=Math.max(max,Math.abs(r.a.p[i]-r.e.history[0].p[i]));if(r.fixed[i]>=0){assert.equal(r.a.p[i],r.fixed[i]);assert(r.a.cov.slice(i*input.n,(i+1)*input.n).every(v=>v===0))}}
}
assert(max<1e-11);console.log('PASS 18 exact cases vs v7 Gibbs exact; max error',max);
// Independent brute force pair covariance, including attractive terms and different detunings, fixed=1.
const n=4,V=[0,.6,-.2,.7,.6,0,.4,1.1,-.2,.4,0,.1,.7,1.1,.1,0],delta=[.8,.3,-.6,1],fixed=[-1,1,-1,-1],temp=.75;
const kernel=run('researchKernel'),r=kernel({n,V,delta,fixed,temp});
let Z=0,p=Array(n).fill(0),j=Array(n*n).fill(0);
for(let b=0;b<2**n;b++){const x=Array.from({length:n},(_,i)=>(b>>i)&1);if(!x[1])continue;let e=0;for(let i=0;i<n;i++){e-=delta[i]*x[i];for(let k=i+1;k<n;k++)e+=V[i*n+k]*x[i]*x[k]}let w=Math.exp(-e/temp);Z+=w;for(let i=0;i<n;i++){p[i]+=w*x[i];for(let k=0;k<n;k++)j[i*n+k]+=w*x[i]*x[k]}}
p=p.map(v=>v/Z);assert(Math.max(...r.p.map((v,i)=>Math.abs(v-p[i])))<1e-12);assert(Math.max(...r.cov.map((v,i)=>Math.abs(v-(j[i]/Z-p[Math.floor(i/n)]*p[i%n]))))<1e-12);
console.log('PASS independent exact covariance with pinned field and signed V');
// r2 fixed boundary=0 is r1, compare each shared coordinate and graph-layer counts.
const ring=run(`(()=>{let s={...defaults,dimension:2,radius:2,cap:19,removed:0,jitter:0,threshold:1,lu:10.379421,temp:1},m=generate(s),c=m.pts.findIndex(p=>p.center),B=boundaryIndices(s,m),a=researchKernel({n:19,V:pairMatrix(s,m),delta:weights(s,19).map(w=>w*s.deltaFinal),fixed:researchFixed(19,c,B,'free','off'),temp:s.temp});let s1={...s,radius:1,cap:7},m1=generate(s1),b=gibbsExact(s1,m1,pairMatrix(s1,m1));return {layer:researchShells(19,m.edges,c),diff:Math.max(...m1.pts.map((p,i)=>Math.abs(a.p[m.pts.findIndex(q=>p.q===q.q&&p.r===q.r)]-b.history[0].p[i])))}})()`);
assert(ring.diff<1e-12);assert.deepEqual(json([0,1,2].map(l=>ring.layer.filter(x=>x===l).length)),[1,6,12]);console.log('PASS r2 outer-off equivalence r1 and BFS layers');
// N17 analytic reference for interacting pair and 15 independent sites; both samplers MCMC.
const N=17,W=Array(N*N).fill(0);W[1]=W[N]=1.2;const d=Array(N).fill(.5),T=1.3,job={n:N,V:W,delta:d,fixed:Array(N).fill(-1),temp:T,sweeps:16000,chains:4,burnFraction:.5,seed:27};
const z=1+2*Math.exp(.5/T)+Math.exp((1-1.2)/T),expected=(Math.exp(.5/T)+Math.exp((1-1.2)/T))/z,cov=Math.exp((1-1.2)/T)/z-expected**2;
for(let method of ['gibbs','pt']){let r=kernel({...job,method});assert(!r.exact);assert.equal(r.diagnostics.samples,32000);assert(r.pairStride>1&&r.pairSamples>0);assert(Math.abs(r.p[0]-expected)<.035);assert(Math.abs(r.cov[1]-cov)<.035);if(method==='pt')assert(r.diagnostics.swapOK.every((x,i)=>x>0&&x<=r.diagnostics.swapTry[i]));console.log('PASS '+method+' analytic N17', {p:r.p[0],expected,cov:r.cov[1],expectedCov:cov,screen:r.diagnostics.screenPassed,swap:r.diagnostics.swapOK})}
const f=run(`researchEffects({'full/on/free':{p:[1,.8,.2]},'full/off/free':{p:[0,.3,.5]},'full/free/on':{p:[.7,.1,1]},'full/free/off':{p:[.2,.8,0]}},'full',0,[2],3)`);
assert(Math.abs(f.centerToInterior-.5)<1e-12&&Math.abs(f.boundaryToInterior-.7)<1e-12&&Math.abs(f.centerToBoundary-.3)<1e-12&&Math.abs(f.boundaryToCenter-.5)<1e-12);console.log('PASS effect masking and aggregation');
const workerCode='const {parentPort,workerData}=require("node:worker_threads");const kernel='+kernel.toString()+';parentPort.postMessage(kernel(workerData,()=>{}))';
const r6=run(`(()=>{const s={...defaults,dimension:2,radius:6,cap:127,removed:0,jitter:0,threshold:1,lu:10.379421},m=generate(s),n=m.pts.length;return {n,V:Array.from(pairMatrix(s,m)),delta:weights(s,n).map(w=>w*s.deltaFinal),fixed:Array.from(researchFixed(n,m.pts.findIndex(p=>p.center),boundaryIndices(s,m),'on','free')),temp:s.temp,sweeps:500,chains:3,burnFraction:.5,seed:27,method:'pt'}})()`);
const w=new Worker(workerCode,{eval:true,workerData:r6});w.on('message',r=>{assert.equal(r.p.length,127);assert.equal(r.cov.length,127**2);assert(r.p.every(v=>v>=0&&v<=1));assert(r.cov.every(Number.isFinite));assert.equal(r.diagnostics.samples,750);console.log('PASS serialized 127-site PT Worker',JSON.stringify(r.diagnostics));console.log('ALL V8 TESTS PASS')});w.on('error',e=>{console.error(e);process.exitCode=1});
