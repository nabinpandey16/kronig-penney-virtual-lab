/* Exact transfer-matrix model for 1D periodic rectangular barriers.
   E,V in eV; lengths nm; q=ka dimensionless; mass in units of m_e. */
(function(root,factory){const m=factory();if(typeof module==='object'&&module.exports)module.exports=m;else root.KP=m})(typeof globalThis!=='undefined'?globalThis:this,()=>{
'use strict';
const PI=Math.PI,B=.0380998212,HBAR=6.582119569e-16,KB=8.617333262e-5,defaults={a:.5,V:5,f:.3,mu:1,n:5};
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x)),scale=p=>B/(p.mu*p.a*p.a),sinc=x=>Math.abs(x)<1e-4?1-x*x/6+x**4/120:Math.sin(x)/x,sinhc=x=>Math.abs(x)<1e-4?1+x*x/6+x**4/120:Math.sinh(x)/x;
function segment(z,l){if(l===0)return [1,0,0,1];const t=Math.sqrt(Math.abs(z))*l,c=z>=0?Math.cos(t):Math.cosh(t),s=l*(z>=0?sinc(t):sinhc(t));return [c,s,-z*s,c]}
function mul(A,C){return [A[0]*C[0]+A[1]*C[2],A[0]*C[1]+A[1]*C[3],A[2]*C[0]+A[3]*C[2],A[2]*C[1]+A[3]*C[3]]}
function matrix(E,p){const s=scale(p);return mul(segment((E-p.V)/s,p.f),segment(E/s,1-p.f))}
function half(E,p){const s=scale(p);return mul(segment((E-p.V)/s,p.f/2),segment(E/s,(1-p.f)/2))}
function trace(E,p){const M=matrix(E,p);return (M[0]+M[3])/2}
function det(M){return M[0]*M[3]-M[1]*M[2]}
function validate(p){if(!(p.a>=.2&&p.a<=1&&p.V>=0&&p.V<=15&&p.f>=.05&&p.f<=.65&&p.mu>=.3&&p.mu<=1.5&&Number.isInteger(p.n)&&p.n>=1&&p.n<=8))throw Error('Parameters outside the supported laboratory range.')}
function bisect(fn,a,b){let fa=fn(a),fb=fn(b);if(fa===0)return a;if(fb===0)return b;if(fa*fb>0)throw Error('Unbracketed root');for(let i=0;i<90;i++){const c=a+(b-a)/2;if(c===a||c===b)return Math.abs(fa)<Math.abs(fb)?a:b;const fc=fn(c);if(fc===0)return c;if(Math.sign(fc)===Math.sign(fa)){a=c;fa=fc}else{b=c;fb=fc}}return (a+b)/2}
function edgeRoots(p,grid=1400){validate(p);const s=scale(p);if(p.V===0){let out=[];for(let j=0;j<p.n;j++)out.push({lo:s*(j*PI)**2,hi:s*((j+1)*PI)**2,qLo:j%2?PI:0,qHi:j%2?0:PI});return out}
 // Symmetric half-cell separated boundary problems, not a threshold grid of F(E).
 // NN and DD periodic; ND and DN antiperiodic. Roots of M21, M12, M11, M22.
 const specs=[{i:2,q:0,bc:'NN'},{i:1,q:0,bc:'DD'},{i:0,q:PI,bc:'ND'},{i:3,q:PI,bc:'DN'}];
 const eMax=s*((p.n+2)*PI)**2+p.V, tMax=Math.sqrt(eMax/s),r=[];
 let prevE=0,prev=half(0,p);
 for(let j=1;j<=grid;j++){
   const E=s*(tMax*j/grid)**2,M=half(E,p);
   for(const spec of specs){const a=prev[spec.i],b=M[spec.i];if(a===0||a*b<0){const root=a===0?prevE:bisect(e=>half(e,p)[spec.i],prevE,E);if(root>=-1e-11&&!r.some(v=>v.bc===spec.bc&&Math.abs(v.E-root)<1e-10))r.push({E:Math.max(0,root),q:spec.q,bc:spec.bc})}}
   prevE=E;prev=M;
 }
 r.sort((a,b)=>a.E-b.E);if(r.length<2*p.n)throw Error('Insufficient band-edge roots');
 const out=[];for(let j=0;j<p.n;j++){const L=r[2*j],U=r[2*j+1];if(Math.abs(L.q-U.q)<1e-10)throw Error('Band edge ordering inconsistent; increase root grid.');out.push({lo:L.E,hi:U.E,qLo:L.q,qHi:U.q,bcLo:L.bc,bcHi:U.bc})}return out;
}
function foldq(q){return Math.acos(clamp(Math.cos(q),-1,1))}
function freeMomentum(b,q){ // Sorted free branches at q in [0,π], then reciprocal-lattice wavevector index.
 const z=foldq(q),j=b;const q0=q<0?-z:z;if(j===0)return q0;const m=Math.ceil(j/2),side=(j%2===1?-1:1)*(q<0?-1:1);return q0+2*PI*m*side;
}
function energy(p,b,q,edges){q=foldq(q);const band=edges[b];if(!band)throw Error('Invalid band');if(p.V===0)return scale(p)*freeMomentum(b,q)**2;if(Math.abs(q-band.qLo)<1e-10)return band.lo;if(Math.abs(q-band.qHi)<1e-10)return band.hi;const target=Math.cos(q),fn=E=>trace(E,p)-target,fa=fn(band.lo),fb=fn(band.hi);
 if(fa*fb>0){if(Math.min(Math.abs(fa),Math.abs(fb))<1e-7)return Math.abs(fa)<Math.abs(fb)?band.lo:band.hi;throw Error('Dispersion root not bracketed')};return bisect(fn,band.lo,band.hi)
}
function solve(p,points=121,grid=1400){const edges=edgeRoots(p,grid),q=Array.from({length:points},(_,i)=>i*PI/(points-1)),bands=edges.map((edge,b)=>({...edge,band:b+1,width:edge.hi-edge.lo,gap:b+1<edges.length?Math.max(0,edges[b+1].lo-edge.hi):null,energies:q.map(k=>energy(p,b,k,edges))}));return {p:{...p},q,bands}}
function derivatives(p,b,q,edges){const h=.004,z=foldq(q);if(p.V===0&&(z<h||z>PI-h))return {v:null,mstar:null,curvature:null};const band=edges[b];const closeGap=(z<h||z>PI-h)&&((b>0&&band.lo-edges[b-1].hi<1e-8&&Math.abs(z-band.qLo)<h)||(b+1<edges.length&&edges[b+1].lo-band.hi<1e-8&&Math.abs(z-band.qHi)<h));if(closeGap)return {v:null,mstar:null,curvature:null};
 const em=energy(p,b,q-h,edges),e=energy(p,b,q,edges),ep=energy(p,b,q+h,edges),d1=(ep-em)/(2*h),d2=(ep-2*e+em)/(h*h),curvature=p.a*p.a*d2;
 return {v:d1*p.a*1e-9/HBAR,mstar:Math.abs(curvature)<1e-8?null:2*B/curvature,curvature}
}
const cmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cadd=(a,b)=>[a[0]+b[0],a[1]+b[1]],cscale=(a,s)=>[a[0]*s,a[1]*s],norm2=a=>a[0]*a[0]+a[1]*a[1],phase=q=>[Math.cos(q),Math.sin(q)];
function transform(M,y){return [cadd(cscale(y[0],M[0]),cscale(y[1],M[1])),cadd(cscale(y[0],M[2]),cscale(y[1],M[3]))]}
function wave(p,b,q,edges,samples=300){q=clamp(q,-PI,PI);const E=energy(p,b,q,edges),s=scale(p),M=matrix(E,p),lam=phase(q);let y;
 if(p.V===0){const K=freeMomentum(b,q);y=[[1,0],[0,K]]}
 else {const y1=[[M[1],0],[lam[0]-M[0],lam[1]]],y2=[[lam[0]-M[3],lam[1]],[M[2],0]],n1=norm2(y1[0])+norm2(y1[1]),n2=norm2(y2[0])+norm2(y2[1]);y=n1>=n2?y1:y2;if(Math.max(n1,n2)<1e-20)y=[[1,0],[0,0]];}
 let norm=Math.sqrt(norm2(y[0])+norm2(y[1]));y=y.map(v=>cscale(v,1/norm));
 // Fix arbitrary global phase by choosing largest initial component real.
 const pivot=norm2(y[0])>1e-16?y[0]:y[1];const ph=phase(-Math.atan2(pivot[1],pivot[0]));y=y.map(v=>cmul(v,ph));
 function at(t){const l=1-p.f;return t<=l?transform(segment(E/s,t),y):transform(segment((E-p.V)/s,t-l),transform(segment(E/s,l),y))}
 let values=[],sum=0;for(let j=0;j<=samples;j++){const t=j/samples,v=at(t);const dens=norm2(v[0]);sum+=(j===0||j===samples?.5:1)*dens;values.push({t,psi:v[0],derivative:v[1],density:dens})}
 const normal=Math.sqrt(sum*p.a/samples);values=values.map(v=>({...v,psi:cscale(v.psi,1/normal),derivative:cscale(v.derivative,1/normal),density:v.density/(normal*normal)}));
 const y0=values[0],ye=values.at(-1),z=cmul(y0.psi,lam),zd=cmul(y0.derivative,lam),error=Math.hypot(ye.psi[0]-z[0],ye.psi[1]-z[1],ye.derivative[0]-zd[0],ye.derivative[1]-zd[1])/Math.max(1,Math.sqrt(norm2(y0.psi)+norm2(y0.derivative)));
 return {E,q,values,blochError:error,norm:values.reduce((sum,v,i)=>sum+(i===0||i===samples?.5:1)*v.density,0)*p.a/samples}
}
function dos(sol,bins=150,samples=500){const eMin=sol.bands[0].lo,eMax=sol.bands.at(-1).hi,dE=(eMax-eMin)/bins,counts=Array(bins).fill(0);for(let b=0;b<sol.bands.length;b++)for(let j=0;j<samples;j++){let E=energy(sol.p,b,PI*(j+.5)/samples,sol.bands);const i=clamp(Math.floor((E-eMin)/dE),0,bins-1);counts[i]+=2/samples/dE}return {bins:counts.map((density,i)=>({E:eMin+(i+.5)*dE,density})),dE,total:counts.reduce((a,b)=>a+b,0)*dE}}
function filling(sol,n,T=0,samples=200){const N=sol.bands.length;n=clamp(n,0,2*N);
 if(T===0){if(n===0)return {mu:sol.bands[0].lo,kind:'Empty modeled bands',occupation:0,midgap:false};if(n===2*N)return {mu:sol.bands.at(-1).hi,kind:'All computed bands filled; higher bands not evaluated',occupation:n,midgap:false};
 const full=Math.floor(n/2),rem=n-2*full;if(Math.abs(rem)<1e-10){const lo=sol.bands[full-1].hi,hi=sol.bands[full].lo;return {mu:(lo+hi)/2,kind:hi-lo>1e-8?'Filled band + gap (insulator-like)':'Bands touch (no computed gap)',occupation:n,midgap:true}}
 const b=sol.bands[full],q=b.qLo===0?PI*rem/2:PI*(1-rem/2);return {mu:energy(sol.p,full,q,sol.bands),kind:'Partially filled band (metal-like)',occupation:n,midgap:false}}
 const es=[];for(let b=0;b<N;b++)for(let j=0;j<samples;j++)es.push(energy(sol.p,b,PI*(j+.5)/samples,sol.bands));const f=(E,mu)=>1/(1+Math.exp(clamp((E-mu)/(KB*T),-700,700))),count=mu=>es.reduce((s,E)=>s+f(E,mu),0)*2/samples;
 if(n===0||n===2*N)return {mu:null,kind:'Endpoint occupancy; finite chemical potential not determined',occupation:n,midgap:false};
 let lo=es[0]-50*KB*T,hi=Math.max(...es)+50*KB*T;for(let i=0;i<80;i++){const m=(lo+hi)/2;if(count(m)>n)hi=m;else lo=m}const chem=(lo+hi)/2;return {mu:chem,kind:'Thermal occupation within computed bands',occupation:count(chem),midgap:false}
}
function sweep(p,steps=25){return Array.from({length:steps},(_,i)=>{const V=15*i/(steps-1),edges=edgeRoots({...p,V,n:Math.max(4,p.n)});return {V,gaps:edges.slice(0,3).map((v,j)=>Math.max(0,edges[j+1].lo-v.hi)),width:edges[0].hi-edges[0].lo,weak:2*V*Math.abs(Math.sin(PI*p.f))/PI}})}
return {PI,B,HBAR,KB,defaults,scale,segment,mul,matrix,half,trace,det,edgeRoots,energy,solve,derivatives,wave,dos,filling,sweep,freeMomentum,foldq}
});
