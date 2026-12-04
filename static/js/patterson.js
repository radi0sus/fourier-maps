// Patterson tab: P(u,v,w) = 1/V * sum_hkl |F|^2 cos(2 pi (hu+kv+lw)), computed once as a 3D grid (FFT, via density3D from map.js).
// Sections are axis-parallel (u, v or w = const); Harker lines / planes are derived from the symmetry operators and overlaid.
(function(){
'use strict';
const $=id=>document.getElementById(id),cvp=$('cvp'),cx=cvp.getContext('2d');
let pvol=null,pscale=1,hk=[],last=null,active=false,pq=false,pdr=false,pt=null,pqt=null,pdT=null,ppend=false,poff=null,vecC=null,vmarks=[],lastVec=null,PP=null;
const pv={x:0,y:0},DEF={pct:{cs:3,sat:25,u:' %',cmax:10,cstp:0.1,smax:100},sigma:{cs:1,sat:6,u:' σ',cmax:10,cstp:0.1,smax:100},shelx:{cs:30,sat:250,u:'',cmax:300,cstp:1,smax:999}}; // per scale: contour defaults, slider ranges
const modeKey=()=>$('pscl').value; // scale: pct | sigma | shelx

// ---------- Harker elements from the symmetry operators ----------
const gcd=(a,b)=>b?gcd(b,a%b):a;
function nullspace(A){ // basis of {n : A n = 0}
  const m=A.map(r=>r.slice()),piv=[];let r=0;
  for(let c=0;c<3&&r<3;c++){
    let p=r;for(let i=r+1;i<3;i++)if(Math.abs(m[i][c])>Math.abs(m[p][c]))p=i;
    if(Math.abs(m[p][c])<1e-9)continue;
    [m[r],m[p]]=[m[p],m[r]];const d=m[r][c];m[r]=m[r].map(v=>v/d);
    for(let i=0;i<3;i++)if(i!==r){const f=m[i][c];m[i]=m[i].map((v,j)=>v-f*m[r][j]);}
    piv.push(c);r++;
  }
  const out=[];for(const f of[0,1,2].filter(c=>!piv.includes(c))){const v=[0,0,0];v[f]=1;piv.forEach((pc,i)=>{v[pc]=-m[i][f];});out.push(v);}
  return{rank:piv.length,basis:out};
}
function prim(v){ // smallest integer vector with first non-zero entry > 0
  for(let k=1;k<=12;k++){const w=v.map(x=>x*k);
    if(w.every(x=>Math.abs(x-Math.round(x))<1e-6)){let r=w.map(Math.round),g=0;for(const x of r)g=gcd(g,Math.abs(x));
      if(g>1)r=r.map(x=>x/g);if(r.find(x=>x!==0)<0)r=r.map(x=>-x);return r.map(x=>x+0);}}
  return v.map(x=>Math.round(x*100)/100);
}
const fm1=x=>{let r=x-Math.floor(x);return(r<1e-6||r>1-1e-6)?0:r;};
function fs(c){c=fm1(c);if(c===0)return'0';for(const d of[2,3,4,6,8,12]){const k=c*d;if(Math.abs(k-Math.round(k))<1e-6)return Math.round(k)+'/'+d;}return c.toFixed(3);}
function opStr(o){
  return[0,1,2].map(i=>{let s='';for(let j=0;j<3;j++){const r=o.R[i][j];if(Math.abs(r)<1e-9)continue;
    s+=(r<0?'-':(s?'+':''))+(Math.abs(Math.abs(r)-1)<1e-9?'':Math.abs(r))+'xyz'[j];}
    const t=o.t[i];if(Math.abs(t)>1e-9)s+=(t<0?'-':'+')+fs(Math.abs(t));return s||'0';}).join(', ');
}
const nTerms=n=>n.map((x,i)=>x?(x===1?'+':x===-1?'-':(x>0?'+':'')+x)+'uvw'[i]:'').join('').replace(/^\+/,'');
function harker(m){
  const els=[],seen=new Set();
  for(const o of m.ops){
    const M=[0,1,2].map(i=>[0,1,2].map(j=>(i===j?1:0)-o.R[i][j])),MT=[0,1,2].map(i=>[0,1,2].map(j=>M[j][i]));
    const ns=nullspace(MT);if(ns.rank===0||ns.rank===3)continue; // identity / inversion-like: no Harker element
    const N=ns.basis.map(prim),c1=N.map(n=>fm1(-(n[0]*o.t[0]+n[1]*o.t[1]+n[2]*o.t[2]))),c2=c1.map(c=>fm1(-c));
    const kind=ns.rank===2?'plane':'line',vars=[c1];if(c2.some((c,i)=>Math.abs(c-c1[i])>1e-6))vars.push(c2); // Patterson is centrosymmetric: u and -u
    for(const cs of vars){
      const cons=N.map((n,i)=>({n,c:cs[i]})),key=kind+cons.map(c=>c.n.join()+':'+c.c.toFixed(4)).sort().join('|');
      if(seen.has(key))continue;seen.add(key);
      const al=cons.map(c=>{const nz=c.n.map((x,i)=>x?i:-1).filter(i=>i>=0);return nz.length===1&&c.n[nz[0]]===1?{axis:nz[0],pos:c.c}:null;});
      let label;
      if(kind==='plane')label=al[0]?`${'uvw'[al[0].axis]} = ${fs(cons[0].c)}`:`${nTerms(cons[0].n)} = ${fs(cons[0].c)}`;
      else if(al.every(Boolean)){const co=['u','v','w'];al.forEach((a,i)=>{co[a.axis]=fs(cons[i].c);});label=`[${co.join(', ')}]`;}
      else label=cons.map(c=>`${nTerms(c.n)} = ${fs(c.c)}`).join(' & ');
      els.push({kind,cons,label,align:al.find(Boolean)||null,
        tip:`from  ${opStr(o)}  (${kind==='plane'?'rotation / screw axis':'mirror / glide plane'}): Harker ${kind}`});
    }
  }
  els.sort((a,b)=>(a.kind===b.kind?0:a.kind==='plane'?-1:1)||a.label.localeCompare(b.label));
  return els;
}
// elements as they appear in the current section: whole section, lines, points
function hInSec(sec){
  const out={whole:[],lines:[],pts:[]};
  for(const el of hk){
    const L=[];let ok=true;
    for(const c of el.cons){const np=c.n[sec.pi],nq=c.n[sec.qi],rhs=c.c-c.n[sec.a]*sec.s;
      if(!np&&!nq){if(Math.abs(rhs-Math.round(rhs))>0.01)ok=false;}else L.push({np,nq,rhs,el});}
    if(!ok)continue;
    if(!L.length)out.whole.push(el);
    else if(L.length===1)out.lines.push(L[0]);
    else{const det=L[0].np*L[1].nq-L[0].nq*L[1].np;
      if(Math.abs(det)<1e-9){out.lines.push(L[0],L[1]);continue;}
      const dup=new Set();
      for(let k1=-6;k1<=6;k1++)for(let k2=-6;k2<=6;k2++){const r1=L[0].rhs+k1,r2=L[1].rhs+k2,p=(r1*L[1].nq-r2*L[0].nq)/det,q=(L[0].np*r2-L[1].np*r1)/det;
        if(p<-1.6||p>2.6||q<-1.6||q>2.6)continue;const key=Math.round(p*500)+','+Math.round(q*500);if(dup.has(key))continue;dup.add(key);out.pts.push({p,q,el});}}
  }
  return out;
}

// ---------- interatomic vectors (peaks the atoms of the CIF should produce) ----------
// all vectors a(x_j) - b(x_i) over atom pairs and symmetry operators a, b, reduced to 0 <= u < 1; one entry per pair and position
function vecs(){
  const miss=window.simMissing||(()=>false),src=$('pvsrc').value,key=src+'|'+(window.simSig?simSig():'')+'|'+model.atoms.length;
  if(vecC&&vecC.key===key)return vecC;
  const A=model.atoms,ops=model.ops,Z=A.map(a=>(window.elZ?elZ(a.el):6)*(a.occ||1)),seen=new Set(),list=[];let wmax=0;
  for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++){
    const mi=miss(A[i].lab),mj=miss(A[j].lab);
    if(src==='model'&&(mi||mj))continue;if(src==='missing'&&!(mi||mj))continue;
    const w=Z[i]*Z[j],xs=ops.map(o=>[0,1,2].map(c=>dot(o.R[c],A[j].x)+o.t[c])),ys=ops.map(o=>[0,1,2].map(c=>dot(o.R[c],A[i].x)+o.t[c]));
    for(let a=0;a<ops.length;a++)for(let b=0;b<ops.length;b++){
      const f=[0,1,2].map(c=>{const d=xs[a][c]-ys[b][c];const r=d-Math.floor(d);return r>1-1e-4?0:r;});
      if(f.every(x=>x<1e-3))continue; // zero vector = origin peak
      const kk=i+','+j+','+f.map(x=>Math.round(x*1000)%1000).join(',');
      if(seen.has(kk))continue;seen.add(kk);
      list.push({f,w,i,j,self:i===j,part:mi||mj});if(w>wmax)wmax=w;}
  }
  return vecC={key,list,wmax};
}
function vecShown(sec){ // vectors that lie in the current section (within 0.4 A) and are strong enough
  const V=vecs(),minw=(+$('pvmin').value||0)/100*V.wmax,col=i=>[model.M[0][i],model.M[1][i],model.M[2][i]];
  const tol=0.4/(model.V/Math.hypot(...cross(col(sec.pi),col(sec.qi)))),out=[];
  for(const v of V.list){if(v.w<minw)continue;let d=v.f[sec.a]-sec.s;d-=Math.round(d);if(Math.abs(d)<=tol)out.push(v);}
  return{V,out};
}
const vecName=v=>model.atoms[v.i].lab+' – '+model.atoms[v.j].lab+(v.self?'′':'');
const vecText=(v,wmax)=>`${vecName(v)}${v.self?' (atom with its own image)':''}${v.part?', involves a missing atom':''}, weight ${Math.round(100*v.w/wmax)} %, u v w = ${v.f.map(x=>x.toFixed(3)).join(' ')}`;

// ---------- coefficients ----------
// Wilson-type normalisation: <|F|^2>(s) = exp(a + slope*s^2) * sum_j f_j^2 ; E^2 - 1 gives a sharpened, origin-removed Patterson
function wilson(){
  const U=prep.U,K2=prep.K*prep.K,els=[...new Set(model.atoms.map(a=>a.el))];
  const cc=!model.atoms.length&&model.cellContent?Object.entries(model.cellContent):null; // no atoms (.ins before the solution): composition from UNIT
  if(cc)for(const[e]of cc)if(!els.includes(e))els.push(e);
  for(const u of U){const s2=1/(4*u.d*u.d),fe={};for(const e of els)fe[e]=f0(e,s2);let S=0;
    if(cc)for(const[e,n]of cc)S+=n*fe[e]*fe[e];
    else for(const at of model.atoms){const f=fe[at.el]+at.fp;S+=model.ops.length*at.occ/at.stab*(f*f+at.fpp*at.fpp);}u.S=S;u.s2=s2;}
  const idx=U.map((_,i)=>i).sort((a,b)=>U[a].s2-U[b].s2),nb=Math.max(1,Math.min(20,Math.floor(U.length/60))),X=[],Y=[];
  for(let b=0;b<nb;b++){const lo=Math.floor(b*U.length/nb),hi=Math.floor((b+1)*U.length/nb);let si=0,ss=0,s2=0,n=0;
    for(let q=lo;q<hi;q++){const u=U[idx[q]];si+=u.I*K2;ss+=u.S;s2+=u.s2;n++;}
    if(n&&si>0){X.push(s2/n);Y.push(Math.log(si/ss));}}
  let a=0,sl=0;
  if(X.length>=3){const mx=X.reduce((p,c)=>p+c,0)/X.length,my=Y.reduce((p,c)=>p+c,0)/Y.length;let sxy=0,sxx=0;
    for(let i=0;i<X.length;i++){sxy+=(X[i]-mx)*(Y[i]-my);sxx+=(X[i]-mx)**2;}sl=sxy/sxx;a=my-sl*mx;}
  else if(Y.length)a=Y.reduce((p,c)=>p+c,0)/Y.length;
  for(const u of U)u.nrm=Math.exp(a+sl*u.s2)*u.S;
  prep.wil={a,B:-sl/2};
}
function patTerms(dmin,sharp,keepOrigin){ // |F|^2 (or E^2-1; E^2 with keepOrigin, so the origin peak stays) as real coefficients, phase 0, F000 left out
  const T=new Map(),PM=window.simPrep?simPrep(prep):prep,K2=PM.K*PM.K; // PM: partial model of the Fourier tab (or the full model)
  for(let ui=0;ui<prep.U.length;ui++){const u=prep.U[ui];if(u.d<dmin)continue;let co=u.I*K2,cc=PM.U[ui].Fc2;if(sharp){const m=keepOrigin?0:1;co=co/u.nrm-m;cc=cc/u.nrm-m;}
    for(const o of model.ops){let g=hRt(o.R,u.h).map(Math.round);const f=g.find(x=>x!==0);if(f===undefined)continue;if(f<0)g=g.map(x=>-x+0);
      const k=g.join();if(!T.has(k))T.set(k,{g,fo:co,fc:cc,p:0});}}
  return[...T.values()];
}
// highest value of the volume as the (tricubic) section display sees it: grid maximum, refined between grid points
function refinedMax(vol){
  const A=vol.fo,[N1,N2,N3]=vol.N,NN=N1*N2;let bi=0,bm=-Infinity;
  for(let i=0;i<A.length;i++)if(A[i]>bm){bm=A[i];bi=i;}
  const cx=bi%N1,cy=Math.floor(bi/N1)%N2,cz=Math.floor(bi/NN),md=(a,b)=>((a%b)+b)%b;
  const [w0,w1,w2]=[new Float64Array(4),new Float64Array(4),new Float64Array(4)],ix=new Int32Array(4),iy=new Int32Array(4),iz=new Int32Array(4);
  let best=bm;
  for(let a=-10;a<=10;a++)for(let b=-10;b<=10;b++)for(let c=-10;c<=10;c++){
    const p0=cx+a/10,p1=cy+b/10,p2=cz+c/10,b0=Math.floor(p0),b1=Math.floor(p1),b2=Math.floor(p2);
    cubInto(p0-b0,w0);cubInto(p1-b1,w1);cubInto(p2-b2,w2);
    for(let k=0;k<4;k++){ix[k]=md(b0+k-1,N1);iy[k]=md(b1+k-1,N2)*N1;iz[k]=md(b2+k-1,N3)*NN;}
    const v=cub(A,ix,iy,iz,w0,w1,w2);if(v>best)best=v;}
  return best;
}
// rms (about the mean) of the 3D map, leaving out the region within 1 Å of a lattice point (origin peak), like SHELXS
function rmsNoOrigin(vol){
  const [N1,N2,N3]=vol.N,A=vol.fo,M=model.M,R2=1,fr=(i,N)=>{const x=i/N;return x-Math.round(x);};
  let s0=0,s2=0,n=0;
  for(let k=0;k<N3;k++){const z=fr(k,N3);
    for(let j=0;j<N2;j++){const y=fr(j,N2),bx=[M[0][1]*y+M[0][2]*z,M[1][1]*y+M[1][2]*z,M[2][1]*y+M[2][2]*z],o=(k*N2+j)*N1;
      for(let i=0;i<N1;i++){const x=fr(i,N1),c0=M[0][0]*x+bx[0],c1=M[1][0]*x+bx[1],c2=M[2][0]*x+bx[2];
        if(c0*c0+c1*c1+c2*c2<R2)continue;const v=A[o+i];s0+=v;s2+=v*v;n++;}}}
  const mu=s0/n;return Math.sqrt(s2/n-mu*mu)||1;
}
function calcScale(){ // scale factor of the chosen unit; the map itself is not recomputed
  const sc=$('pscl').value,g=pvol.fo;
  if(sc==='sigma')pscale=1/rmsNoOrigin(pvol);
  else{const m=refinedMax(pvol);pscale=m>0?(sc==='shelx'?999:100)/m:1;} // strongest peak (the origin peak, unless it was removed) = 999 or 100 %
}
function computeP(){
  const coef=$('pcoef').value,sharp=coef!=='plain';if(sharp&&!prep.wil)wilson();
  pvol=density3D(model,patTerms(+$('pdmin').value||0,sharp,coef==='e2')); // e2: E² (origin peak kept); sharp: E²−1 (origin peak removed)
  calcScale();if(PP)PP.invalidate();
}

// ---------- section, rendering ----------
function secFrame(){
  const a=+document.querySelector('input[name=paxis]:checked').value,[pi,qi]=[0,1,2].filter(i=>i!==a),s=+$('ppos').value;
  const col=i=>[model.M[0][i],model.M[1][i],model.M[2][i]],Ap=col(pi),Aq=col(qi),e1=unit(Ap),n=unit(cross(Ap,Aq)),e2=cross(n,e1);
  const f=[0,0,0];f[a]=s;f[pi]=.5;f[qi]=.5;
  return{a,pi,qi,s,fr:{o:mv(model.M,f),e1,e2,n},ext0:(Math.hypot(...Ap)+Math.hypot(...Aq))/2};
}
function prender(){
  if(!pvol||!active)return;
  try{
    fitCanvas(cvp);
    const fast=pdr||pq,sec=secFrame(),ext=sec.ext0/(+$('pzoom').value||1),step=Math.max(+$('pgstep').value,2*ext/((fast?121:241)-1)),cs=+$('pcstep').value;
    const fr={o:sec.fr.o.map((v,i)=>v+pv.x*sec.fr.e1[i]+pv.y*sec.fr.e2[i]),e1:sec.fr.e1,e2:sec.fr.e2,n:sec.fr.n};
    const mp=samplePlane(model,pvol,fr,mapExt(cvp,ext),step,$('pmap').value,0,fast);
    for(let i=0;i<mp.g.length;i++)mp.g[i]*=pscale;
    sec.fr=fr;last={mp,ext,sec};if(PP)PP.sync();$('ppng').disabled=false;$('pcpng').disabled=false;
    const txt=pdraw(mp,cs,ext,sec),H=$('pshowH').checked?hInSec(sec):null;
    let s=`section ${'uvw'[sec.a]} = ${sec.s.toFixed(3)}   ·   ${txt}`;
    if(H){const w=H.whole.map(e=>e.label),l=[...new Set([...H.lines.map(x=>x.el.label),...H.pts.map(x=>x.el.label)])];
      if(w.length)s+=`\nthis section is a Harker section: ${w.join(', ')}`;
      if(l.length)s+=`\nHarker elements in this section: ${l.join(', ')}`;
      if(!w.length&&!l.length)s+='\nno Harker element lies in this section';}
    if(lastVec){const top=[];for(const v of lastVec.out.slice().sort((a,b)=>b.w-a.w)){const n=vecName(v);if(!top.includes(n))top.push(n);if(top.length>=3)break;}
      s+=`\nvectors in this section: ${lastVec.out.length}`+(top.length?` (strongest pairs: ${top.join(', ')})`:'');
      if($('pvsrc').value==='missing'&&!(window.simActive&&simActive()))s+='\nswitch on "Simulate refinement" (Fourier tab) to separate model and missing atoms';}
    if(!fast){const P=peaks(mp,ext,sec);s+=P.length?'\npeaks (u v w, height):\n'+P.map(p=>`  ${p.f.map(x=>x.toFixed(3)).join('  ')}   ${p.v.toFixed(1)}${DEF[modeKey()].u}${p.o?'  (origin)':''}`).join('\n'):'\nno peaks in this section';}
    if(PP){PP.update();s+=PP.info();}
    $('pinfo').textContent=s;
  }catch(err){$('pinfo').textContent='Error: '+err.message;}
}
function peaks(mp,ext,sec){
  const{g,nu:n,nv,gs,eu,ev}=mp,fr=sec.fr,out=[];
  for(let j=1;j<nv-1;j++)for(let i=1;i<n-1;i++){const v=g[j*n+i];if(v<=0)continue;
    if(v>g[j*n+i-1]&&v>=g[j*n+i+1]&&v>g[(j-1)*n+i]&&v>=g[(j+1)*n+i]&&v>g[(j-1)*n+i-1]&&v>=g[(j+1)*n+i+1]&&v>g[(j-1)*n+i+1]&&v>=g[(j+1)*n+i-1]){
      const X=-eu+i*gs,Y=-ev+j*gs,f=mv(model.Mi,[0,1,2].map(k=>fr.o[k]+X*fr.e1[k]+Y*fr.e2[k])).map(x=>{const r=x-Math.floor(x);return r>1-1e-6?0:r;});
      const dd=mv(model.M,f.map(x=>x-Math.round(x)));const dist=Math.hypot(...dd);if(dist>=0.3&&dist<0.8)continue; // ripples next to the origin peak; the origin peak itself (dist<0.3) is listed
      if(out.some(o=>o.f.every((x,k)=>{const d=Math.abs(x-f[k]);return Math.min(d,1-d)<0.02;})))continue;out.push({f,v,o:dist<0.3});}}
  return out.sort((a,b)=>b.v-a.v).slice(0,8);
}
const pMode=()=>$('pcm0').checked?'bw':$('pcm2').checked?'shade':'lines';
const psatEnable=()=>{const on=pMode()==='shade';$('psat').disabled=!on;$('psatBox').style.opacity=on?'':'.5';};
['pcm0','pcm1','pcm2'].forEach(id=>$(id).addEventListener('change',psatEnable));psatEnable();
function pdraw(mp,cs,ext,sec){
  const css=getComputedStyle(document.documentElement),fg=css.getPropertyValue('--fg'),bg=css.getPropertyValue('--bg'),mut=css.getPropertyValue('--mut');
  const W=cvp.width,H0=cvp.height,S=Math.min(W,H0)/(2*ext),n=mp.nu,nv=mp.nv,sx=i=>W/2+(-mp.eu+i*mp.gs)*S,sy=j=>H0/2-(-mp.ev+j*mp.gs)*S,fr=sec.fr,unitS=({shelx:'',sigma:' σ',pct:' % of max'})[modeKey()];
  const px=f=>{const c=mv(model.M,f),d=[c[0]-fr.o[0],c[1]-fr.o[1],c[2]-fr.o[2]];return[W/2+dot(d,fr.e1)*S,H0/2-dot(d,fr.e2)*S];};
  const F=(p,q)=>{const f=[0,0,0];f[sec.a]=sec.s;f[sec.pi]=p;f[sec.qi]=q;return px(f);};
  cx.setLineDash([]);cx.globalAlpha=1;cx.fillStyle=bg;cx.fillRect(0,0,W,H0);
  let mn=1e9,mx=-1e9;for(const x of mp.g){if(x<mn)mn=x;if(x>mx)mx=x;}
  // colours as in the Fourier tab: P(Fo²), P(Fc²) in the density-map colour (positive levels), difference Patterson in the Fo − Fc colours
  const pm=pMode(),col=pm==='shade',bwm=pm==='bw',vm=+$('psat').value||1,dif=$('pmap').value==='diff';
  const cP=css.getPropertyValue('--map-pos').trim()||'#14953a',cN=css.getPropertyValue('--map-neg').trim()||'#d92d2d',cB=css.getPropertyValue('--map-fo').trim()||'#2563eb',cPos=dif?cP:cB;
  if(col){const b=hexRGB(bg),cp=hexRGB(cPos),cn=hexRGB(cN);if(!poff||poff.width!==n||poff.height!==nv){poff=document.createElement('canvas');poff.width=n;poff.height=nv;}
    const o=poff.getContext('2d'),im=o.createImageData(n,nv);
    for(let j=0;j<nv;j++)for(let i=0;i<n;i++){const t=Math.max(-1,Math.min(1,mp.g[j*n+i]/vm)),c=t>=0?cp:cn,a=(t<0&&!dif)?0:Math.abs(t)**0.7,p=((nv-1-j)*n+i)*4;
      for(let k=0;k<3;k++)im.data[p+k]=b[k]+(c[k]-b[k])*a;im.data[p+3]=255;}
    o.putImageData(im,0,0);cx.imageSmoothingEnabled=true;const q=mp.gs/2;cx.drawImage(poff,0,0,n,nv,W/2+(-mp.eu-q)*S,H0/2-(mp.ev+q)*S,n*mp.gs*S,nv*mp.gs*S);}
  const k0=dif?Math.max(Math.ceil(mn/cs),-80):1,k1=Math.min(Math.floor(mx/cs),80); // only the difference Patterson gets negative levels; no zero line
  if(k1>=k0){const segs=contourAll(mp.g,mp.nu,cs,k0,k1,mp.nv);
    cx.globalAlpha=col?0.6:1; // over the shading the lines are drawn dark
    for(const[t,c,dash]of[[0,bwm||col?fg:cPos,[]],[1,bwm||col?fg:cN,[6,4]]]){const Sg=segs[t];if(!Sg.n)continue;cx.strokeStyle=c;cx.lineWidth=1.3;cx.setLineDash(dash);cx.beginPath();
      for(let q=0;q<Sg.n;q+=4){cx.moveTo(sx(Sg.a[q]),sy(Sg.a[q+1]));cx.lineTo(sx(Sg.a[q+2]),sy(Sg.a[q+3]));}cx.stroke();}}
  cx.globalAlpha=1;cx.setLineDash([]);
  // Harker overlay
  const H=$('pshowH').checked?hInSec(sec):null,ORG='#e8890c',GRN='#a16207'; // Harker lines dark gold: green is the positive difference density
  if(H){
    cx.lineWidth=2;
    for(const L of H.lines){const pl=L.el.kind==='plane',nn=L.np*L.np+L.nq*L.nq,dn=Math.sqrt(nn);cx.strokeStyle=pl?ORG:GRN;cx.setLineDash(pl?[9,5]:[]);
      for(let k=-12;k<=12;k++){const r=L.rhs+k,bp=L.np*r/nn,bq=L.nq*r/nn,dp=-L.nq/dn*10,dq=L.np/dn*10,A=F(bp-dp,bq-dq),B=F(bp+dp,bq+dq);
        cx.beginPath();cx.moveTo(A[0],A[1]);cx.lineTo(B[0],B[1]);cx.stroke();}}
    cx.setLineDash([]);cx.strokeStyle=GRN;cx.lineWidth=2.5;
    for(const P of H.pts){const[x,y]=F(P.p,P.q);cx.beginPath();cx.arc(x,y,9,0,7);cx.stroke();}
    if(H.whole.length){cx.strokeStyle=ORG;cx.lineWidth=6;cx.strokeRect(3,3,W-6,H0-6);}
  }
  // interatomic vectors
  const VV=$('pshowV').checked&&model?vecShown(sec):null,SELF='#c026d3',CROSS='#0e7490';vmarks=[];lastVec=VV;
  if(VV){
    const P0=F(0,0),P1=F(1,0),P2=F(0,1),dp=[P1[0]-P0[0],P1[1]-P0[1]],dq=[P2[0]-P0[0],P2[1]-P0[1]];
    for(const v of VV.out){const p=v.f[sec.pi],q=v.f[sec.qi],r=3.5+8*Math.sqrt(v.w/VV.V.wmax);
      for(let k1=-3;k1<=3;k1++)for(let k2=-3;k2<=3;k2++){
        const x=P0[0]+(p+k1)*dp[0]+(q+k2)*dq[0],y=P0[1]+(p+k1)*dp[1]+(q+k2)*dq[1];if(x<-15||y<-15||x>W+15||y>H0+15)continue;
        cx.setLineDash(v.part?[3,3]:[]);cx.strokeStyle=bg;cx.lineWidth=4.5;cx.beginPath();cx.arc(x,y,r,0,7);cx.stroke();
        cx.strokeStyle=v.self?SELF:CROSS;cx.lineWidth=2;cx.beginPath();cx.arc(x,y,r,0,7);cx.stroke();vmarks.push({x,y,r,v});}}
    cx.setLineDash([]);
  }
  if(PP)PP.draw(cx,(u,v)=>[W/2+u*S,H0/2-v*S],fg,bg,mut); // profile line
  // unit-cell outline of the section with ticks
  cx.strokeStyle=mut;cx.lineWidth=1;cx.setLineDash([3,3]);cx.beginPath();
  const c=[F(0,0),F(1,0),F(1,1),F(0,1)];cx.moveTo(c[0][0],c[0][1]);for(let i=1;i<4;i++)cx.lineTo(c[i][0],c[i][1]);cx.closePath();cx.stroke();cx.setLineDash([]);
  cx.fillStyle=fg;cx.font='12px system-ui';cx.textAlign='center';
  for(const t of[.25,.5,.75]){const a=F(t,0),b=F(0,t);cx.fillText(t,a[0],a[1]+15);cx.textAlign='right';cx.fillText(t,b[0]-6,b[1]+4);cx.textAlign='center';}
  cx.font='italic 14px system-ui';cx.fillText('uvw'[sec.pi],c[1][0]+4,c[1][1]+17);cx.textAlign='right';cx.fillText('uvw'[sec.qi],c[3][0]-6,c[3][1]-4);
  cx.textAlign='right';cx.font='12px system-ui';cx.fillText('0',c[0][0]-6,c[0][1]+15);
  // scale bar
  const raw=2*ext/6,nice=[0.5,1,2,5,10,20,50].filter(v=>v<=raw).pop()||0.5,L=nice*S;
  cx.strokeStyle=fg;cx.fillStyle=fg;cx.lineWidth=2;cx.beginPath();cx.moveTo(20,H0-24);cx.lineTo(20+L,H0-24);cx.stroke();cx.textAlign='left';cx.font='13px system-ui';cx.fillText(nice+' Å',20,H0-32);
  if($('pshowLegend').checked){
    const bw=300,bh=(col?64:44)+(H?18:0)+(VV?18:0),bx=W-bw-16,by=H0-bh-16;cx.globalAlpha=.9;cx.fillStyle=bg;cx.fillRect(bx,by,bw,bh);cx.globalAlpha=1;
    cx.strokeStyle=mut;cx.lineWidth=1;cx.strokeRect(bx,by,bw,bh);cx.font='12px system-ui';cx.textAlign='left';cx.fillStyle=fg;cx.lineWidth=1.3;
    const nm=({fo:'P(Fo²)',fc:'P(Fc²)',diff:'ΔP'})[$('pmap').value],li=dif?[[bwm||col?fg:cP,[],nm+' +'],[bwm||col?fg:cN,[6,4],nm+' −']]:[[bwm||col?fg:cB,[],nm]];
    let x=bx+10;for(const[c,d,t]of li){cx.strokeStyle=c;cx.lineWidth=1.7;cx.setLineDash(d);cx.beginPath();cx.moveTo(x,by+16);cx.lineTo(x+22,by+16);cx.stroke();cx.setLineDash([]);cx.fillStyle=fg;cx.fillText(t,x+27,by+20);x+=36+cx.measureText(t).width;}cx.lineWidth=1.3;
    let y=by+36;
    if(col){const g=cx.createLinearGradient(bx+10,0,bx+150,0),b=hexRGB(bg);
      const cp=hexRGB(cPos),cn=hexRGB(cN);for(let k=0;k<=8;k++){const t=dif?k/4-1:k/8,cc=t>=0?cp:cn,a=Math.abs(t)**0.7;g.addColorStop(k/8,`rgb(${[0,1,2].map(i=>Math.round(b[i]+(cc[i]-b[i])*a)).join()})`);}
      cx.fillStyle=g;cx.fillRect(bx+10,y-8,140,10);cx.strokeStyle=mut;cx.strokeRect(bx+10,y-8,140,10);cx.fillStyle=fg;
      cx.textAlign='left';cx.fillText(dif?'−'+vm:'0',bx+10,y+14);if(dif){cx.textAlign='center';cx.fillText('0',bx+80,y+14);}cx.textAlign='right';cx.fillText('+'+vm,bx+150,y+14);cx.textAlign='left';
      cx.fillText(`step ${cs}${unitS}`,bx+160,y+1);y+=36;}
    else{cx.fillStyle=fg;cx.fillText(`step ${cs}${unitS}`,bx+10,y);y+=18;}
    if(H){cx.setLineDash([9,5]);cx.strokeStyle=ORG;cx.lineWidth=2;cx.beginPath();cx.moveTo(bx+10,y-4);cx.lineTo(bx+32,y-4);cx.stroke();cx.setLineDash([]);cx.fillStyle=fg;cx.fillText('Harker plane',bx+37,y);
      cx.strokeStyle=GRN;cx.beginPath();cx.moveTo(bx+135,y-4);cx.lineTo(bx+157,y-4);cx.stroke();cx.fillText('Harker line / point',bx+162,y);}
    if(VV){const yy=y+(H?18:0);cx.lineWidth=2;cx.setLineDash([]);cx.strokeStyle=SELF;cx.beginPath();cx.arc(bx+20,yy-4,5,0,7);cx.stroke();cx.fillStyle=fg;cx.fillText('atom + own image',bx+32,yy);
      cx.strokeStyle=CROSS;cx.beginPath();cx.arc(bx+155,yy-4,5,0,7);cx.stroke();cx.fillText('other vector (size ~ Z·Z)',bx+167,yy);}
  }
  return `range ${mn.toFixed(1)} … ${mx.toFixed(1)}${unitS}, step ${cs} (solid +, dashed −, dotted 0)`;
}

// ---------- UI wiring ----------
const live=()=>{if(!ppend){ppend=true;requestAnimationFrame(()=>{ppend=false;prender();});}};
const quick=()=>{pq=true;clearTimeout(pqt);pqt=setTimeout(()=>{pq=false;live();},150);};
function recompute(){clearTimeout(pdT);pdT=setTimeout(()=>{if(!model||!prep||!active)return;computeP();prender();},150);}
function ensure(){
  if(!model||!prep){$('pinfo').textContent='Load a CIF, or a .res / .ins with its .hkl, first (drop zone above).';return;}
  if(!pvol){$('pinfo').textContent='Computing Patterson map ...';setTimeout(()=>{computeP();prender();},20);}else prender();
}
function setMode(){ // sensible defaults per coefficient type
  const d=DEF[modeKey()];
  $('pcstep').max=d.cmax;$('pcstep').step=d.cstp;$('psat').max=d.smax;
  $('pcstep').value=d.cs;$('pcstep').dataset.u=d.u;$('psat').value=d.sat;$('psat').dataset.u=d.u;syncOut();
}
document.querySelectorAll('.tab').forEach(b=>b.addEventListener('click',()=>{
  const t=b.dataset.tab;
  document.querySelectorAll('.tab').forEach(x=>x.classList.toggle('on',x===b));
  for(const k of['side','main']){$(k+'-fourier').hidden=t!=='fourier';$(k+'-patterson').hidden=t!=='patterson';}
  const sc=$('simCard'),as=$('side-'+t); // the Model card follows the tab
  if(sc&&as){as.appendChild(sc);$('simHint').textContent=t==='patterson'?'Tick the atoms of the partial model. The Fc² and Fo²−Fc² maps and the vectors follow the model.':'Click a peak in the map to add the missing atom there (Shift+click removes an atom). Or tick atoms in the list.';}
  active=t==='patterson';if(active)ensure();
}));
$('pcoef').addEventListener('change',()=>{pvol=null;pv.x=pv.y=0;recompute();});
$('pscl').addEventListener('change',()=>{setMode();if(pvol){calcScale();live();}}); // only the scale changes: no new FFT
$('pdmin').addEventListener('input',recompute);
['pmap','ppos','pzoom','pgstep','pcstep','psat','pshowH','pshowV','pvsrc','pvmin','pshowLegend','pcm0','pcm1','pcm2','pax0','pax1','pax2'].forEach(id=>['input','change'].forEach(e=>$(id).addEventListener(e,live)));
['ppos','pzoom','pgstep'].forEach(id=>$(id).addEventListener('input',quick));
document.querySelectorAll('input[name=paxis]').forEach(r=>r.addEventListener('change',()=>{pv.x=pv.y=0;}));
document.querySelectorAll('[data-pos]').forEach(b=>b.addEventListener('click',()=>{$('ppos').value=b.dataset.pos;syncOut();live();}));
$('hkList').addEventListener('click',e=>{const b=e.target.closest('button[data-i]');if(!b)return;const el=hk[+b.dataset.i];if(!el.align)return;
  $('pax'+el.align.axis).checked=true;$('ppos').value=el.align.pos;pv.x=pv.y=0;syncOut();live();});
// pan / zoom / reset / cursor read-out
cvp.addEventListener('pointerdown',e=>{if(!pvol||e.button>0||e.shiftKey)return; // Shift + drag draws a profile line
  pt={clientX:e.clientX,clientY:e.clientY};pdr=true;cvp.classList.add('drag');try{cvp.setPointerCapture(e.pointerId);}catch(_){}});
cvp.addEventListener('pointermove',e=>{
  const r=cvp.getBoundingClientRect();if(!r.width||!last)return;
  if(pt){const a=evUV(cvp,pt,last.ext),b=evUV(cvp,e,last.ext);pv.x-=b.u-a.u;pv.y-=b.v-a.v;pt={clientX:e.clientX,clientY:e.clientY};live();return;}
  const{mp,ext,sec}=last,{u:X,v:Y}=evUV(cvp,e,ext),fr=sec.fr;
  const f=mv(model.Mi,[0,1,2].map(k=>fr.o[k]+X*fr.e1[k]+Y*fr.e2[k])).map(x=>x-Math.floor(x)),i=Math.round((X+mp.eu)/mp.gs),j=Math.round((Y+mp.ev)/mp.gs);
  const v=(i>=0&&j>=0&&i<mp.nu&&j<mp.nv)?mp.g[j*mp.nu+i]:NaN;
  const qx=(e.clientX-r.left)/r.width*cvp.width,qy=(e.clientY-r.top)/r.height*cvp.height;let hv=null,hd=1e9;
  for(const m of vmarks){const d=Math.hypot(m.x-qx,m.y-qy);if(d<m.r+5&&d<hd){hd=d;hv=m.v;}}
  $('preadout').textContent=`u v w = ${f.map(x=>x.toFixed(3)).join('  ')}   |   P = ${isNaN(v)?'–':v.toFixed(1)}${DEF[modeKey()].u}`+(hv&&lastVec?`   |   vector ${vecText(hv,lastVec.V.wmax)}`:'');});
const endDrag=()=>{if(!pt)return;pt=null;pdr=false;cvp.classList.remove('drag');live();};
cvp.addEventListener('pointerup',endDrag);cvp.addEventListener('pointercancel',endDrag);
cvp.addEventListener('wheel',e=>{if(!pvol||!last)return;e.preventDefault();const r=cvp.getBoundingClientRect();if(!r.width)return;
  const z=$('pzoom'),z0=+z.value;z.value=Math.min(+z.max,Math.max(+z.min,z0*Math.exp(-e.deltaY*0.0015)));const z1=+z.value,e0=last.sec.ext0/z0,e1=last.sec.ext0/z1; // z1 as rounded by the slider
  const a=evUV(cvp,e,e0),b=evUV(cvp,e,e1);pv.x+=a.u-b.u;pv.y+=a.v-b.v;z.value=z1;syncOut();quick();live();},{passive:false});
cvp.addEventListener('dblclick',()=>{pv.x=pv.y=0;$('pzoom').value=1;syncOut();live();});
// the canvas follows the shape of its box (also when the tab is shown): new drawing buffer, redraw
if(typeof ResizeObserver==='function')new ResizeObserver(()=>{if(fitCanvas(cvp)&&last)live();}).observe(cvp);
$('ppng').addEventListener('click',()=>{if(!last)return;cvp.toBlob(b=>{const a=document.createElement('a');a.href=URL.createObjectURL(b);
  a.download=`${fileBase}_patterson_${'uvw'[last.sec.a]}${last.sec.s.toFixed(3)}.png`;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),1000);},'image/png');});

$('pcpng').addEventListener('click',()=>{if(last)copyCanvasPNG(cvp,$('pcpng'));});

// hooks called from app.js
window.patReset=()=>{if(PP)PP.reset();pvol=null;last=null;vecC=null;vmarks=[];lastVec=null;hk=[];pv.x=pv.y=0;$('ppng').disabled=true;$('pcpng').disabled=true;$('hkList').textContent='';$('preadout').textContent='';};
window.patReady=()=>{
  hk=harker(model);const L=$('hkList');L.textContent='';
  hk.forEach((el,i)=>{const b=document.createElement('button');b.className='chip'+(el.align?'':' off');b.dataset.i=i;b.dataset.tip=el.tip+(el.align?'':' (not axis-parallel: drawn as overlay only)');
    b.textContent=el.label+(el.kind==='plane'?' (plane)':' (line)');L.appendChild(b);});
  if(!hk.length)L.textContent='none (no rotation, screw or mirror/glide operators)';
  if(active)ensure();
};
// the partial model changed (Fourier tab): Fc² and the vectors follow
window.patModelChanged=()=>{if(!model||!prep)return;vecC=null;if(active)recompute();else pvol=null;};
// ---------- profile along a line (Shift + drag), see profile.js ----------
const isOrigin=c=>{const f=mv(model.Mi,c);return Math.hypot(...mv(model.M,f.map(x=>x-Math.round(x))))<1.2;}; // within 1.2 A of an origin peak
PP=makeProfile({
  cv:cvp,pc:$('pfcP'),stage:$('main-patterson'),ids:{ext:'ppext',fo:'ppFo',fc:'ppFc',df:'ppDif',clear:'ppClear',info:'ppInfo',clip:'ppNoOrig'},
  names:['P(Fo²)','P(Fc²)','ΔP'],unit:()=>({pct:'% of max',sigma:'σ',shelx:'(max = 999)'})[modeKey()],hint:'Shift + drag on the map from peak to peak.',snap:0.9,markGap:78,fracAxis:true,
  clip:{origin:isOrigin},
  ready:()=>!!(pvol&&model&&last),
  key:()=>[$('pcoef').value,modeKey(),pscale.toPrecision(6)].join('|'),
  note:()=>', '+({pct:'% of the strongest peak',sigma:'σ',shelx:'strongest peak = 999'})[modeKey()],
  sampler:()=>makeSampler(pvol,0,pscale),
  view:()=>last?{fr:last.sec.fr,ext:last.ext}:null,
  coord:c=>'u v w = '+mv(model.Mi,c).map(x=>x.toFixed(3)).join(' '),
  pts:()=>{const V=vecs(),minw=(+$('pvmin').value||0)/100*V.wmax;
    return[{f:[0,0,0],lab:'origin',w:V.wmax*2},...V.list.filter(v=>v.w>=minw).map(v=>({f:v.f,lab:[model.atoms[v.i].lab,model.atoms[v.j].lab].sort().join(' – ')+(v.self?'′':''),w:v.w}))];}, // A–B and B–A are the same peak pair
  cands:(P,u,v,fr)=>{ // vector peaks of the section and origin peaks
    const sec=last.sec,fp=mv(model.Mi,P),out=[],add=(f,lab)=>{const c=mv(model.M,f),d=[c[0]-fr.o[0],c[1]-fr.o[1],c[2]-fr.o[2]];out.push({c,lab,u:dot(d,fr.e1),v:dot(d,fr.e2),w:dot(d,fr.n)});};
    for(const w of vecShown(sec).out)add(w.f.map((x,k)=>x+Math.round(fp[k]-x)),vecName(w)); // lattice image next to the pointer
    const b=fp.map(Math.round);for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++){add([b[0]+i,b[1]+j,b[2]+k],'origin');if(Math.abs(out[out.length-1].w)>0.6)out.pop();}
    return out;
  },
  depth:()=>last?(a=>({key:'axis'+a,d:last.sec.s,dir:[model.M[0][a],model.M[1][a],model.M[2][a]],fmt:x=>(x>0?'+':'')+x.toFixed(3)+' along '+'uvw'[a]}))(last.sec.a):null,
  live:()=>live(),setDrag:b=>{pdr=b;}
});
setMode();
window.PattersonCore={vecs,vecShown,vecName,harker,nullspace,patTerms,wilson,computeP:()=>{computeP();return{pvol,pscale};},view:()=>last,profile:PP,pvol:()=>pvol,pscale:()=>pscale};
})();
