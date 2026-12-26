'use strict';
const assert=require('node:assert/strict'),M=require('./model');let n=0,maxTrace=0,maxBloch=0,maxGrid=0;
function check(x,m){n++;assert.ok(x,m)}function close(x,y,t=1e-9,m=''){check(Math.abs(x-y)<=t,m+' '+x+' vs '+y)}
const pi=Math.PI,p=M.defaults,free={...p,V:0},def=M.solve(p,121),z=M.solve(free,61);
for(let j=0;j<p.n;j++){close(z.bands[j].lo,M.scale(p)*(j*pi)**2);close(z.bands[j].hi,M.scale(p)*((j+1)*pi)**2);if(j<p.n-1)close(z.bands[j].gap,0);for(const q of [-pi,-2,-1,0,.5,1,2,pi]){const E=M.energy(free,j,q,z.bands);close(M.trace(E,free),Math.cos(q),2e-12);const w=M.wave(free,j,q,z.bands);close(w.norm,1,2e-12);check(w.blochError<2e-10);for(const k of [0,55,150,300])close(w.values[k].density,1/p.a,2e-9)}}
for(let q of [-2,-1,.5,1,2]){const d=M.derivatives(free,0,q,z.bands);close(d.mstar,1,2e-7);close(d.v,2*M.scale(free)*q*p.a*1e-9/M.HBAR,.01)}
const weak={...p,V:.002},weakBands=M.edgeRoots(weak),weakGap=weakBands[1].lo-weakBands[0].hi,pert=2*weak.V*Math.sin(pi*weak.f)/pi;close(weakGap,pert,5e-7);
const strong={...p,V:15,f:.65},strongBands=M.edgeRoots(strong);check(strongBands[0].hi-strongBands[0].lo<def.bands[0].width);
for(let a of [.2,.5,1])for(let V of [.0001,.3,5,15])for(let f of [.05,.3,.65])for(let mu of [.3,1.5]){
 const p={a,V,f,mu,n:5},edges=M.edgeRoots(p),fine=M.edgeRoots(p,2800);
 for(let b=0;b<p.n;b++){const z=edges[b],F=fine[b];check(z.hi>=z.lo);if(b)check(z.lo>=edges[b-1].hi-1e-12);maxGrid=Math.max(maxGrid,Math.abs(z.lo-F.lo),Math.abs(z.hi-F.hi));close(z.lo,F.lo,2e-10);close(z.hi,F.hi,2e-10);
   for(let j=0;j<=10;j++){const q=pi*j/10,E=M.energy(p,b,q,edges),err=Math.abs(M.trace(E,p)-Math.cos(q));maxTrace=Math.max(maxTrace,err);check(err<3e-7,'trace residual');close(E,M.energy(p,b,-q,edges),2e-10);check(E>=z.lo-1e-11&&E<=z.hi+1e-11);const mat=M.matrix(E,p),det=M.det(mat),scale=Math.max(1,...mat.map(Math.abs));check(Math.abs(det-1)<1e-11*scale**2,'determinant scaled error');
   }
   for(const q of [-2,0,.7,pi]){const w=M.wave(p,b,q,edges,220);close(w.norm,1,2e-10);maxBloch=Math.max(maxBloch,w.blochError);check(w.blochError<5e-7);for(const v of w.values){check(Number.isFinite(v.density)&&v.density>=0)}}
 }
}
// Continuous E=V segment and composition law, including evanescent segments.
for(const u of [-25,-5,-1e-12,0,1e-12,5,25])for(const l of [.001,.1,.4,.8]){const a=M.segment(u,l),b=M.mul(M.segment(u,l/2),M.segment(u,l/2));for(let i=0;i<4;i++)close(a[i],b[i],2e-10);close(M.det(a),1,1e-9)}
const w1=M.wave(p,0,.7,def.bands,400),w2=M.wave(p,0,.7,def.bands,800);for(let j=0;j<w1.values.length;j++)close(w1.values[j].density,w2.values[j*2].density,2e-6);
const doS=M.dos(def,150,500);close(doS.total,2*p.n,1e-9);check(doS.bins.every(b=>b.density>=0));const fill=M.filling(def,2,0);close(fill.mu,(def.bands[0].hi+def.bands[1].lo)/2);check(fill.kind.includes('gap'));check(M.filling(def,1,0).kind.includes('Partially'));for(const T of [25,300,1000])for(const electrons of [.5,1,2,3,4,6]){const f=M.filling(def,electrons,T);close(f.occupation,electrons,2e-7)}
const sw=M.sweep(p,31);close(sw[0].gaps[0],0);check(sw.at(-1).width<sw[0].width);check(sw.at(-1).gaps[0]>sw[0].gaps[0]);
console.log(JSON.stringify({assertions:n,defaultBands:def.bands.map(({band,lo,hi,width,gap})=>({band,lo,hi,width,gap})),maxTraceResidual:maxTrace,maxBlochResidual:maxBloch,maxGridChange:maxGrid,weakGap,weakPrediction:pert,DOSIntegral:doS.total,mu_2_electrons:fill.mu,firstSweepEnd:sw.at(-1),waveNorm:w1.norm},null,2))
