// Regression test for the simulation core of 4D-STEM Tableaux. Usage: node test_core.js path/to/index.html
const fs=require('fs'), html=fs.readFileSync(process.argv[2]||'index.html','utf8');
const a=html.indexOf('// ================================================================ CORE'), b=html.indexOf('// ================================================================ END CORE');
if(a<0||b<0) throw new Error('core markers not found');
const X=new Function(html.slice(a,b)+';return {makeOptics,buildSim,dpAt,vbfAt,meanDP,shapeTwoAtoms,shapeMoS2,mos2Cell,mos2Reflections,shapeAtoms,probeIntensity,detLattice,probeLattice,qMap,ftMag,probeAt};')();
const {makeOptics,buildSim,dpAt,vbfAt,meanDP,shapeTwoAtoms,shapeAtoms,detLattice}=X;
let fail=0; const ok=(c,m)=>{ console.log((c?'PASS ':'FAIL ')+m); if(!c) fail=1; };
const N=128,L=12.8, O=makeOptics(300,21.4,-10,3,30,0.5), sh=shapeTwoAtoms(N,L,1.2,20), sim=buildSim(N,L,O,sh,0.8,'exp');
const work={re:new Float64Array(N*N),im:new Float64Array(N*N)};
// 1. diffraction route == vBF route
let maxd=0, nz=0; const D=40,W=2*D+1, kfs=[[0,0],[10,-7],[-20,15],[3,25]], vb=kfs.map(k=>vbfAt(sim,(k[0]+N)%N,(k[1]+N)%N,work));
for(const [px,py] of [[64,64],[70,59],[50,80],[10,100]]){ const dp=dpAt(sim,px,py,D,work);
  kfs.forEach((k,i)=>{ const x=dp[(D-k[1])*W+k[0]+D], y=vb[i][py*N+px]; if(y>1e-9) nz++; maxd=Math.max(maxd,Math.abs(x-y)/Math.max(1e-9,Math.abs(y))); }); }
ok(nz>8 && maxd<1e-4, `DP and vBF routes agree (max rel diff ${maxd.toExponential(1)}, ${nz} non-trivial points)`);
// 2. dose conservation and mean pattern
const full=dpAt(sim,64,64,N/2-1,work); let s=0; for(const v of full) s+=v; ok(Math.abs(s-1)<1e-4,`pattern sums to 1 (${s.toFixed(6)})`);
const md=meanDP(sim), v53=vbfAt(sim,5,3,work); let m=0; for(const v of v53) m+=v; m/=N*N; ok(Math.abs(md[3*N+5]-m)/m<1e-4,`mean pattern equals mean over probe positions (${md[3*N+5].toExponential(4)} vs ${m.toExponential(4)})`);
// 3. weak-phase limit reproduces C3P-0: G(Q)=phi~(Q) T(Kf,Q), T = i[A*(Kf)A(Kf-Q) - A(Kf)A*(Kf+Q)]
const eps=1e-3, sw=buildSim(N,L,O,sh,eps,'weak'), mf=[8,-5], I=vbfAt(sw,(mf[0]+N)%N,(mf[1]+N)%N,work);
const re=Float64Array.from(I), im=new Float64Array(N*N); sw.fft.fft2(re,im,false);
const pr=Float64Array.from(sh,v=>v*eps), pi=new Float64Array(N*N); sw.fft.fft2(pr,pi,false);
const id=(x,y)=>((y+N)%N)*N+((x+N)%N), A=(x,y)=>[sw.Ar[id(x,y)],sw.Ai[id(x,y)]], mul=(p,q)=>[p[0]*q[0]-p[1]*q[1],p[0]*q[1]+p[1]*q[0]], cj=p=>[p[0],-p[1]];
let e2=0,r2=0; for(const q of [[3,2],[-6,4],[14,-3],[1,0],[-9,-9]]){
  const t1=mul(cj(A(...mf)),A(mf[0]-q[0],mf[1]-q[1])), t2=mul(A(...mf),cj(A(mf[0]+q[0],mf[1]+q[1]))), T=[-(t1[1]-t2[1]),t1[0]-t2[0]];
  const pred=mul([pr[id(...q)],pi[id(...q)]],T).map(v=>v/(N*N)), g=[re[id(...q)],im[id(...q)]];
  e2+=(g[0]-pred[0])**2+(g[1]-pred[1])**2; r2+=pred[0]**2+pred[1]**2; }
ok(Math.sqrt(e2/r2)<0.01,`weak-phase tiles match C3P-0 T(Kf,Q) (rel error ${Math.sqrt(e2/r2).toExponential(1)})`);
// 5. two layers at different depth: DP route == vBF route; dose conserved; zero-depth limit reproduces the one-layer product
{ const s1=shapeAtoms(N,L,[[0.7,0.2]]), s2=shapeAtoms(N,L,[[-0.7,-0.2]]), sum=Float64Array.from(s1,(v,i)=>v+s2[i]);
  const s2l=buildSim(N,L,O,s1,0.8,'exp',s2,60), w2={re:new Float64Array(N*N),im:new Float64Array(N*N)};
  let md2=0, nz2=0; const kf2=[[0,0],[10,-7],[-20,15],[3,25],[-5,-4]], vb2=kf2.map(k=>vbfAt(s2l,(k[0]+N)%N,(k[1]+N)%N,w2));
  for(const [px,py] of [[64,64],[70,59],[50,80],[10,100]]){ const dp=dpAt(s2l,px,py,D,w2);
    kf2.forEach((k,i)=>{ const x=dp[(D-k[1])*W+k[0]+D], y=vb2[i][py*N+px]; if(y>1e-9) nz2++; md2=Math.max(md2,Math.abs(x-y)/Math.max(1e-9,Math.abs(y))); }); }
  ok(nz2>10 && md2<1e-4, `two-layer DP and vBF routes agree (max rel diff ${md2.toExponential(1)}, ${nz2} points)`);
  const f2=dpAt(s2l,64,64,N/2-1,w2); let q=0; for(const v of f2) q+=v; ok(Math.abs(q-1)<1e-4,`two-layer pattern sums to 1 (${q.toFixed(6)})`);
  const one=buildSim(N,L,O,sum,0.8,'exp'), tiny=buildSim(N,L,O,s1,0.8,'exp',s2,1e-6);
  const a1=dpAt(one,70,59,D,w2), a2=dpAt(tiny,70,59,D,w2); let dm=0; for(let i=0;i<a1.length;i++) dm=Math.max(dm,Math.abs(a1[i]-a2[i])); ok(dm<1e-5,`depth -> 0 reproduces the one-layer object (max abs diff ${dm.toExponential(1)})`);
  const far=buildSim(N,L,O,s1,0.8,'exp',s2,60), mm=meanDP(far,w2); let ms=0; for(const v of mm) ms+=v; ok(Math.abs(ms-1)<1e-4,`two-layer sampled mean pattern sums to 1 (${ms.toFixed(6)})`); }
// 6. sinogram trajectory: a point object at the origin appears at R_x = -C1 * theta_x along the scan line (Ma et al. 2026, Fig. 4), sign reversing through focus
{ const w6={re:new Float64Array(N*N),im:new Float64Array(N*N)}; let allok=true, msg=[];
  for(const C1 of [-20,-10,6]){ const O6=makeOptics(300,21.4,C1,0,0,0), sim6=buildSim(N,L,O6,shapeAtoms(N,L,[[0,0]]),1.2,'exp');
    for(const kx of [-10,10]){ const full=vbfAt(sim6,(kx+N)%N,0,w6), row=[]; for(let ix=0;ix<N;ix++) row.push(full[N/2*N+ix]);
      const med=row.slice().sort((p,q)=>p-q)[N>>1]; let best=0,bi=0; for(let ix=N/4;ix<3*N/4;ix++){ const d=Math.abs(row[ix]-med); if(d>best){ best=d; bi=ix; } }
      const got=(bi-N/2)*L/N, exp=-C1*10*O6.lam*kx/L; if(Math.sign(got)!==Math.sign(exp)||Math.abs(got-exp)>0.5){ allok=false; msg.push(`C1=${C1} kx=${kx}: got ${got.toFixed(2)} expected ${exp.toFixed(2)}`); } } }
  ok(allok,'sinogram trajectory follows R = -C1*theta (within 0.5 A, sign reverses through focus)'+(msg.length?' '+msg.join('; '):'')); }
// 7. Fourier-transform tableaux: ftMag equals a direct DFT of the vBF image; qMap (fixed Qp, map over Kf by convolution) equals the brute-force route (vBF image at that Kf, then FT)
{ const w7={re:new Float64Array(N*N),im:new Float64Array(N*N)}, w8={re:new Float64Array(N*N),im:new Float64Array(N*N)};
  const full=X.vbfAt(sim,5,-3+N,w7), Q=15, ft=X.ftMag(full,N,Q,w8); let e2=0, m2=0;
  for(const [u,v] of [[2,1],[-6,4],[9,-11],[14,14]]){ let cr=0,ci=0; for(let y=0;y<N;y++) for(let x=0;x<N;x++){ const ph=-2*Math.PI*(u*x+v*y)/N; cr+=full[y*N+x]*Math.cos(ph); ci+=full[y*N+x]*Math.sin(ph); }
    const exp=Math.hypot(cr,ci)/(N*N), got=ft[(Q-v)*(2*Q+1)+(Q+u)]; e2+=(got-exp)**2; m2+=exp*exp; }
  ok(Math.sqrt(e2/m2)<1e-5,`vBF FT matches a direct DFT (rel err ${Math.sqrt(e2/m2).toExponential(1)})`);
  let e3=0, m3=0; const Dq=12, Qm=30;
  for(const [qx,qy] of [[4,-3],[-9,7],[0,6],[11,11]]){ const qm=X.qMap(sim,qx,qy,Dq,w7,w8);
    for(const [kx,ky] of [[0,0],[3,-5],[-8,2],[10,9],[-11,-11]]){ const vb=X.vbfAt(sim,(kx+N)%N,(ky+N)%N,w7), f2=X.ftMag(vb,N,Qm,w8), exp=f2[(Qm-qy)*(2*Qm+1)+(Qm+qx)], got=qm[(Dq-ky)*(2*Dq+1)+(Dq+kx)]; e3+=(got-exp)**2; m3+=exp*exp; } }
  ok(m3>0&&Math.sqrt(e3/m3)<1e-6,`fixed-Qp map over Kf equals the brute-force vBF route (rel err ${Math.sqrt(e3/m3).toExponential(1)})`);
  // weak phase: qMap * pi*Kmax^2 / |FT phi| = |T(Kf,Qp)|/|A|^2 (the aperture overlap function), and Qp = 0 gives the bright-field disk (=1 inside)
  const sw2=buildSim(N,L,O,sh,1e-3,'weak'), q0=X.qMap(sw2,0,0,40,w7,w8), kx=sw2.KmaxPx; let inside=q0[40*81+40]*N*N/sw2.A0; ok(Math.abs(inside-1)<0.005,`Qp = 0 map is the bright-field disk, 1 inside (${inside.toFixed(4)})`); }
// 8. MoS2 lattice: periodic over the field of view, strain small for a suitable field of view, Mo stronger than S2
{ const n=128; let done=false; for(const l of [25.28,31.6,40,50.56,37.9]){ const C=X.mos2Cell(l); if(n%C.nx) continue; const m=X.shapeMoS2(n,l), s=n/C.nx; let d=0; for(let iy=0;iy<n;iy++) for(let ix=0;ix<n;ix++) d=Math.max(d,Math.abs(m[iy*n+ix]-m[iy*n+(ix+s)%n]));
    ok(d<1e-9,`MoS2 lattice is periodic over one cell (${C.nx} x ${C.ny} cells, L=${l}, max diff ${d.toExponential(1)})`); done=true; break; }
  ok(done,'found a field of view with a whole number of pixels per cell');
  const C=X.mos2Cell(40); ok(Math.abs(C.ex)<0.08&&Math.abs(C.ey)<0.08,`strain for L = 40 is ${(100*C.ex).toFixed(1)}% and ${(100*C.ey).toFixed(1)}%`);
  const m=X.shapeMoS2(n,40), nb=(x,y)=>{ let v=0; for(let dy=-1;dy<=1;dy++) for(let dx=-1;dx<=1;dx++) v=Math.max(v,m[(Math.round(n/2+y/(40/n))+dy)*n+Math.round(n/2+x/(40/n))+dx]); return v; };
  const mo=nb(0,0), s2=nb(0.5*C.ax,C.ay/6); ok(mo>s2&&s2>0.6*mo,`Mo column ${mo.toFixed(2)} stronger than the S2 column ${s2.toFixed(2)}`); }
// 9. MoS2 Qp tiles sit on strong reflections; between them the object spectrum is weak; 3x3 = centre + 6, symmetric about Qp=0
{ const n=256, l=40, R=100, W=2*R+1, Z=()=>({re:new Float64Array(n*n),im:new Float64Array(n*n)}), sp=X.ftMag(Float32Array.from(X.shapeMoS2(n,l)),n,R,Z()), q=X.mos2Reflections(n,l,3,3), at=(x,y)=>sp[(R-y)*W+R+x], mx=Math.max(...sp);
  const nz=q.pts.filter(p=>p.mx||p.my), lo=Math.min(...nz.map(p=>at(p.mx,p.my)))/mx; let off=0; for(let y=-R;y<=R;y++) for(let x=-R;x<=R;x++) if(x%q.nx||y%q.ny||((x/q.nx+y/q.ny)%2)) off=Math.max(off,at(x,y)/mx);
  ok(nz.length===6&&q.pts.length===7&&lo>0.5&&off<0.03,`MoS2 Qp tiles on six strong reflections (weakest ${lo.toFixed(2)} of max, off-lattice ${off.toFixed(3)})`);
  ok(nz.every(p=>nz.some(s=>s.mx===-p.mx&&s.my===-p.my)),"MoS2 Qp tiles come in +Q/-Q pairs"); }
// 4. lattices symmetric about Kf=0
for(const [nr,nc] of [[7,7],[6,6],[4,7],[1,1]]){ const l=detLattice(N,sim.KmaxPx,1.5,nr,nc); const sx=l.pts.reduce((a,p)=>a+p.mx,0), sy=l.pts.reduce((a,p)=>a+p.my,0); ok(sx===0&&sy===0,`detector lattice ${nr}x${nc} symmetric (pitch ${l.pitch})`); }
process.exit(fail);
