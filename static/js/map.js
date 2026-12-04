const TP=2*Math.PI;
// f0 via XFilePrep's IT92 table (s = sin(theta)/lambda, here given as s^2)
function f0(el,s2){const f=scatteringFactor(el,Math.sqrt(s2));if(f===null)throw new Error('No scattering factors for '+el);return f;}
function inv3(m){const[a,b,c]=m[0],[d,e,f]=m[1],[g,h,i]=m[2];const A=e*i-f*h,B=-(d*i-f*g),C=d*h-e*g,det=a*A+b*B+c*C;
 return[[A/det,-(b*i-c*h)/det,(b*f-c*e)/det],[B/det,(a*i-c*g)/det,-(a*f-c*d)/det],[C/det,-(a*h-b*g)/det,(a*e-b*d)/det]];}
const mv=(M,v)=>[0,1,2].map(i=>M[i][0]*v[0]+M[i][1]*v[1]+M[i][2]*v[2]);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=v=>{const n=Math.hypot(...v);return v.map(x=>x/n);};

// cell geometry: orthogonalisation matrix M (columns = a, b, c in A), its inverse, volume, reciprocal lengths
function cellGeom(a,b,c,al,be,ga){
  const r=Math.PI/180,ca=Math.cos(al*r),cb=Math.cos(be*r),cg=Math.cos(ga*r),sg=Math.sin(ga*r);
  const V=a*b*c*Math.sqrt(1-ca*ca-cb*cb-cg*cg+2*ca*cb*cg);
  const M=[[a,b*cg,c*cb],[0,b*sg,c*(ca-cb*cg)/sg],[0,0,V/(a*b*sg)]],Mi=inv3(M);
  const rs=[b*c*Math.sin(al*r)/V,a*c*Math.sin(be*r)/V,a*b*sg/V];
  return{cell:{a,b,c,al,be,ga},V,M,Mi,rs};
}
// Ueq = 1/3 sum_ij Uij a*_i a*_j (a_i . a_j)  (U as [U11,U22,U33,U23,U13,U12])
function ueq(g,u){
  const A=[0,1,2].map(i=>[g.M[0][i],g.M[1][i],g.M[2][i]]),U=[[u[0],u[5],u[4]],[u[5],u[1],u[3]],[u[4],u[3],u[2]]];let s=0;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)s+=U[i][j]*g.rs[i]*g.rs[j]*dot(A[i],A[j]);return s/3;
}
// site symmetry order (number of operators that map the atom onto itself, modulo lattice translations)
function setStab(m){
  for(const at of m.atoms){let k=0;for(const o of m.ops){let ok=true;for(let i=0;i<3;i++){const d=o.R[i][0]*at.x[0]+o.R[i][1]*at.x[1]+o.R[i][2]*at.x[2]+o.t[i]-at.x[i];if(Math.abs(d-Math.round(d))>0.002)ok=false;}if(ok)k++;}at.stab=k||1;}
}
// OMIT h k l lines of a SHELX instruction text (also the .res embedded in a CIF): those reflections are left out, as in SHELXL
function shelxOmits(text){
  const out=[];for(const l of String(text||'').split(/\r?\n/)){const w=l.trim().split(/\s+/);if(w[0].toUpperCase()!=='OMIT'||w.length<4)continue;const h=w.slice(1,4).map(Number);if(h.every(Number.isInteger))out.push(h);}
  return out;
}
function buildModel(cif,refl){ // refl: reflections of a separate file ([h,k,l,F²,σ]); otherwise those of the CIF
  const it=cif.items,L=t=>cif.loops.find(l=>l.tags.includes(t));
  const P=k=>num(it['_cell_'+k]);
  const g=cellGeom(P('length_a'),P('length_b'),P('length_c'),P('angle_alpha'),P('angle_beta'),P('angle_gamma'));
  const sl=L('_space_group_symop_operation_xyz')||L('_symmetry_equiv_pos_as_xyz');
  if(!sl)throw new Error('No symmetry operators in this CIF');
  const st=sl.tags.find(t=>/xyz$/.test(t));
  const ops=sl.rows.map(row=>parseSym(row[sl.tags.indexOf(st)]));
  const disp={},dispI={},dl=L('_atom_type_symbol');
  if(dl&&dl.tags.includes('_atom_type_scat_dispersion_real'))for(const w of dl.rows){disp[w[0]]=num(w[dl.tags.indexOf('_atom_type_scat_dispersion_real')]);const k=dl.tags.indexOf('_atom_type_scat_dispersion_imag');if(k>=0)dispI[w[0]]=num(w[k]);}
  const an={},al2=L('_atom_site_aniso_label');
  if(al2)for(const w of al2.rows){const gu=t=>num(w[al2.tags.indexOf('_atom_site_aniso_u_'+t)]);an[w[0]]=[gu('11'),gu('22'),gu('33'),gu('23'),gu('13'),gu('12')];}
  const sx=L('_atom_site_fract_x');if(!sx)throw new Error('No atom sites in this CIF');
  const ix=t=>sx.tags.indexOf(t),atoms=[];
  for(const w of sx.rows){
    const lab=w[ix('_atom_site_label')];let ts=ix('_atom_site_type_symbol')>=0?w[ix('_atom_site_type_symbol')]:lab;
    ts=ts.replace(/[^A-Za-z]/g,'');const el=ts[0].toUpperCase()+ts.slice(1).toLowerCase();
    const oc=ix('_atom_site_occupancy')>=0?num(w[ix('_atom_site_occupancy')]):1;
    const dg=ix('_atom_site_disorder_group')>=0?parseInt(w[ix('_atom_site_disorder_group')],10):0;
    atoms.push({lab,el,x:['x','y','z'].map(q=>num(w[ix('_atom_site_fract_'+q)])),occ:isNaN(oc)?1:oc,part:isNaN(dg)?0:dg,
      fp:disp[ts]||0,fpp:dispI[ts]||0,Ui:num(w[ix('_atom_site_u_iso_or_equiv')]),Ua:an[lab]||null});
  }
  const wm=/\(([\d.]+)P\)\^2\^\s*\+\s*([\d.]+)P/.exec(it['_refine_ls_weighting_details']||'');
  const ref={R1:num(it._refine_ls_r_factor_gt),wR2:num(it._refine_ls_wr_factor_ref),n:num(it._reflns_number_total),Rint:num(it._diffrn_reflns_av_r_equivalents),dmax:num(it._diffrn_reflns_theta_max)};
  const m=Object.assign(g,{items:it,ops,atoms,qpeaks:[],wa:wm?+wm[1]:0,wb:wm?+wm[2]:0,ref,f000cif:num(it._exptl_crystal_f_000),refl:refl||readRefl(cif),
    omit:shelxOmits(it._shelx_res_file),src:'CIF',calc:new Set(),notes:[]});
  setStab(m);return m;
}
// F000 = electrons per cell (incl. f'): value from the CIF if given, else summed from the model
function f000(m){
  if(m.f000cif>0)return{v:m.f000cif,src:'CIF'};
  let s=0;for(const at of m.atoms)s+=m.ops.length*at.occ/at.stab*(f0(at.el,0)+at.fp);
  return{v:s,src:'model'};
}
function readRefl(cif){
  const L=t=>cif.loops.find(l=>l.tags.includes(t)),out=[];
  let l=L('_refln_index_h'),pre='_refln_',fi='f_squared_meas',si='f_squared_sigma';
  if(!l){l=L('_diffrn_refln_index_h');pre='_diffrn_refln_';fi='intensity_net';si='intensity_u';}
  if(l){
    const q=t=>l.tags.indexOf(pre+t),h=q('index_h'),k=q('index_k'),m=q('index_l'),I=q(fi),S=q(si)>=0?q(si):q('intensity_sigma');
    if(I<0||S<0)throw new Error('Reflection loop has no intensity/sigma columns');
    for(const w of l.rows)out.push([+w[h],+w[k],+w[m],num(w[I]),num(w[S])]);
  }else if(cif.items._shelx_hkl_file){
    for(const r of parseHKL(cif.items._shelx_hkl_file).reflections)out.push([r.h,r.k,r.l,r.f2,r.sigma]);
  }
  if(!out.length)throw new Error('No reflection data found in this CIF');
  return out;
}
const dsq=(g,h)=>{let s=0;for(let i=0;i<3;i++){const v=g.Mi[0][i]*h[0]+g.Mi[1][i]*h[1]+g.Mi[2][i]*h[2];s+=v*v;}return s;}; // 1/d^2
const hRt=(R,h)=>[0,1,2].map(j=>h[0]*R[0][j]+h[1]*R[1][j]+h[2]*R[2][j]); // R^T h
const cmp=(a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2];

// representative of the symmetry-equivalent indices (incl. Friedel mates): the largest one
function canon(m,h){let best=null;
  for(const o of m.ops){const g=hRt(o.R,h).map(Math.round);
    for(const sg of[1,-1]){const c=g.map(x=>sg*x+0);if(!best||cmp(c,best)>0)best=c;}}
  return best;}
// a reflection is systematically absent when an operator maps h onto itself with a phase shift (used when there are no atoms)
function sysAbsent(m,h){for(const o of m.ops){const g=hRt(o.R,h);if(g.every((x,i)=>Math.abs(x-h[i])<1e-6)){const p=dot(h,o.t);if(Math.abs(p-Math.round(p))>1e-3)return true;}}return false;}
function mergeRefl(m){
  const mp=new Map();
  for(const[h,k,l,I,s]of m.refl){
    if(!(s>0)||isNaN(I))continue;const best=canon(m,[h,k,l]);
    const key=best.join(),w=1/(s*s);let e=mp.get(key);
    if(!e){e={h:best,sw:0,swi:0,n:0,v:[]};mp.set(key,e);}e.sw+=w;e.swi+=w*I;e.n++;e.v.push(I);e.ws=(e.ws||[]);e.ws.push(w);
  }
  return[...mp.values()].map(e=>{const I=e.swi/e.sw;let s=1/Math.sqrt(e.sw);
    if(e.n>1){let q=0;for(let i=0;i<e.n;i++)q+=e.ws[i]*(e.v[i]-I)**2;s=Math.max(s,Math.sqrt(q/((e.n-1)*e.sw)));} // larger of internal/external esd, as in SHELXL
    return{h:e.h,I,s,n:e.n,v:e.v};});
}
function calcF(m,h){
  const s2=dsq(m,h)/4,X=2*Math.PI*Math.PI;let A=0,B=0;
  const ops=m.ops.map(o=>({hr:hRt(o.R,h),ht:dot(h,o.t)}));
  for(const at of m.atoms){
    const f=f0(at.el,s2)+at.fp;
    for(const o of ops){
      const g=o.hr;let q;
      if(at.Ua){const u=at.Ua,x=g[0]*m.rs[0],y=g[1]*m.rs[1],z=g[2]*m.rs[2];
        q=x*x*u[0]+y*y*u[1]+z*z*u[2]+2*(x*y*u[5]+x*z*u[4]+y*z*u[3]);}
      else q=at.Ui*4*s2;
      const w=at.occ/at.stab*f*Math.exp(-X*q),p=TP*(dot(g,at.x)+o.ht);
      const c=Math.cos(p),s=Math.sin(p),wi=at.occ/at.stab*at.fpp*Math.exp(-X*q);A+=w*c-wi*s;B+=w*s+wi*c;
    }
  }
  return[A,B];
}
function prepare(m){
  let U=mergeRefl(m);let sa=0,sb=0,nm=0;const nOmit0=U.length;
  if(m.omit&&m.omit.length){const om=new Set(m.omit.map(h=>canon(m,h).join()));U=U.filter(u=>!om.has(u.h.join()));} // OMIT h k l (SHELX)
  const nOmit=nOmit0-U.length,nAll=U.length;
  if(!m.atoms.length){ // no atoms (a .ins before structure solution): only the Patterson map; absences from the operators, scale 1
    U=U.filter(u=>!sysAbsent(m,u.h));
    for(const u of U){u.Fc2=0;u.Fc=0;u.phi=0;u.d=1/Math.sqrt(dsq(m,u.h));u.Fo=Math.sqrt(Math.max(u.I,0));nm+=u.v.length;
      if(u.v.length>1){const mean=u.v.reduce((x,y)=>x+y,0)/u.v.length;for(const x of u.v){sa+=Math.abs(x-mean);sb+=Math.abs(x);}}}
    return{U,K:1,R1:NaN,wR2:NaN,Rint:sa/sb,nSel:U.filter(u=>u.I>2*u.s).length,nRaw:m.refl.length,nAbs:nAll-U.length,nOmit,red:nm/U.length,noAtoms:true};
  }
  for(const u of U){const r=calcF(m,u.h);u.Fc2=r[0]*r[0]+r[1]*r[1];}
  const fmax=Math.max(...U.map(u=>u.Fc2));
  U=U.filter(u=>u.Fc2>1e-9*fmax); // systematic absences (Fc = 0 by symmetry) are dropped, as SHELXL does
  for(const u of U){const r=calcF(m,u.h);u.Fc2=r[0]*r[0]+r[1]*r[1];u.Fc=Math.sqrt(u.Fc2);u.phi=Math.atan2(r[1],r[0]);
    u.d=1/Math.sqrt(dsq(m,u.h));u.Fo=Math.sqrt(Math.max(u.I,0));nm+=u.v.length;
    if(u.v.length>1){const mean=u.v.reduce((x,y)=>x+y,0)/u.v.length;for(const x of u.v){sa+=Math.abs(x-mean);sb+=Math.abs(x);}}}
  let G=0;{let a=0,b=0;for(const u of U){a+=u.I*u.Fc2;b+=u.Fc2*u.Fc2;}G=b/a;} // start value (unweighted), Fc² scaled onto Fo²
  const wt=u=>{const P=(Math.max(u.I*G,0)+2*u.Fc2)/3,s=u.s*G;return 1/(s*s+(m.wa*P)**2+m.wb*P);};
  if(m.qUsed){let a=0,b=0;for(const u of U){a+=u.Fo*u.Fc;b+=u.Fo*u.Fo;}G=(a/b)**2;} // crude model from Q peaks: plain |F| scale (the weighted F² fit is unstable there)
  else for(let it=0;it<6;it++){let a=0,b=0;for(const u of U){const w=wt(u);a+=w*u.I*u.Fc2;b+=w*u.Fc2*u.Fc2;}G=b/a;} // OSF as in SHELXL: Fc² is scaled onto Fo² (minimise Σw(Fo² − k·Fc²)²), not Fo² onto Fc²
  let nw=0,dw=0,rn=0,rd=0,ng=0;
  for(const u of U){const w=wt(u),f2=u.I*G;nw+=w*(f2-u.Fc2)**2;dw+=w*f2*f2;
    if(f2>2*u.s*G){const f=Math.sqrt(f2);rn+=Math.abs(f-u.Fc);rd+=f;ng++;}}
  return{U,K:Math.sqrt(G),R1:rn/rd,wR2:Math.sqrt(nw/dw),Rint:sa/sb,nSel:ng,nRaw:m.refl.length,nAbs:nAll-U.length,nOmit,red:nm/U.length};
}
// an atom, or a Q peak of a .res (Q peaks can define the plane and end a profile line)
function findSite(m,l){return m.atoms.find(x=>x.lab===l)||(m.qpeaks||[]).find(x=>x.lab===l);}
// ---- plane through three sites ----
// A plane needs three different places that are not on one line; otherwise the normal is undefined (NaN map).
class PlaneError extends Error{}
const dist3=(p,q)=>Math.hypot(p[0]-q[0],p[1]-q[1],p[2]-q[2]);
function maxAngle(P){let mx=0;for(let i=0;i<3;i++){const a=P[(i+1)%3].map((v,k)=>v-P[i][k]),b=P[(i+2)%3].map((v,k)=>v-P[i][k]),c=dot(a,b)/(Math.hypot(...a)*Math.hypot(...b));mx=Math.max(mx,Math.acos(Math.max(-1,Math.min(1,c)))*180/Math.PI);}return mx;}
function planeCheck(P,labs){
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(dist3(P[i],P[j])<0.1)throw new PlaneError(`${labs[i]} and ${labs[j]} are at the same place`);
  const a=maxAngle(P);if(a>178)throw new PlaneError(`${labs.join(', ')} lie on a line (${a.toFixed(1)}°)`);
}
// symmetry operator as text, e.g. -x, -y+1/2, z
function fmtOp(R,t){
  const fr=x=>{const n=Math.round(Math.abs(x)*12);if(!n)return'';const g=(a,b)=>b?g(b,a%b):a,k=g(n,12);return 12/k===1?String(n/12):`${n/k}/${12/k}`;};
  return R.map((r,i)=>{let s='';r.forEach((c,j)=>{if(!c)return;s+=(c<0?'-':s?'+':'')+(Math.abs(c)!==1?Math.abs(c):'')+'xyz'[j];});const f=fr(t[i]);if(f)s+=(t[i]<0?'-':'+')+f;return s||'0';}).join(', ');
}
// Cartesian points of the three plane sites. A label that occurs a second time stands for another symmetry image of that atom:
// the one closest to the other sites (so from the same molecule), not at the same place and not on a line with them.
function planePoints(m,labels){
  const sites=labels.map(l=>{const a=findSite(m,l);if(!a)throw new Error('Atom not found: '+l);return a;});
  const P=labels.map((l,i)=>labels.indexOf(l)===i?mv(m.M,sites[i].x):null),notes=[];
  for(let i=0;i<3;i++){if(P[i])continue;
    const fixed=P.map((p,k)=>p?k:-1).filter(k=>k>=0),ref=mv(m.Mi,[0,1,2].map(k=>fixed.reduce((s,f)=>s+P[f][k],0)/fixed.length));let best=null;
    for(const o of m.ops){const x0=[0,1,2].map(k=>dot(o.R[k],sites[i].x)+o.t[k]),b=x0.map((v,k)=>v+Math.round(ref[k]-v));
      for(let tx=-1;tx<=1;tx++)for(let ty=-1;ty<=1;ty++)for(let tz=-1;tz<=1;tz++){const x=[b[0]+tx,b[1]+ty,b[2]+tz],c=mv(m.M,x);
        if(fixed.some(f=>dist3(P[f],c)<0.1))continue;
        if(fixed.length===2&&maxAngle([P[fixed[0]],P[fixed[1]],c])>178)continue;
        const sc=fixed.reduce((s,f)=>s+dist3(P[f],c),0);if(!best||sc<best.sc-1e-6)best={sc,c,R:o.R,t:x.map((v,k)=>v-x0[k]+o.t[k])};}}
    if(!best)throw new PlaneError(`${labels[i]} has no other symmetry image that gives a plane with ${fixed.map(f=>labels[f]).join(', ')}`);
    P[i]=best.c;const nf=fixed.reduce((a,f)=>dist3(P[f],best.c)<dist3(P[a],best.c)?f:a,fixed[0]);
    notes.push(`Atom ${i+1}: ${labels[i]}′ = symmetry image (${fmtOp(best.R,best.t)}), ${dist3(P[nf],best.c).toFixed(2)} Å from ${labels[nf]}`);
  }
  planeCheck(P,labels);
  return{P,notes};
}
function planeFrame(m,labels,off=0){
  const P=planePoints(m,labels).P;
  const o=[0,1,2].map(i=>(P[0][i]+P[1][i]+P[2][i])/3),e1=unit(P[1].map((v,i)=>v-P[0][i]));
  const n=unit(cross(e1,P[2].map((v,i)=>v-P[0][i]))),e2=cross(n,e1);return{o:o.map((v,i)=>v+off*n[i]),e1,e2,n}; // off = parallel shift of the section along its normal (A)
}
// bonds between two atom images: SHELX PART rules (also for _atom_site_disorder_group of a CIF).
// Different non-zero parts are never bonded; a negative part is not bonded to another symmetry image of a non-zero part.
function bondOK(p,q){const a=p.part||0,b=q.part||0;if(a&&b){if(a!==b)return false;if((a<0||b<0)&&p.img!==q.img)return false;}return true;}
// ---- live view: the density is computed ONCE as a 3D grid (FFT); sections are then cut out by interpolation ----
function volTerms(m,pr,dmin){ // half-sphere reflections with phase; Fo and Fc amplitudes kept separately
  const T=new Map();
  for(const u of pr.U){if(u.d<dmin)continue;const fo=pr.K*u.Fo;
    for(const o of m.ops){let g=hRt(o.R,u.h).map(Math.round),p=u.phi-TP*dot(u.h,o.t);
      const f=g.find(x=>x!==0);if(f===undefined)continue;if(f<0){g=g.map(x=>-x+0);p=-p;}
      const k=g.join();if(!T.has(k))T.set(k,{g,fo,fc:u.Fc,p});}}
  return[...T.values()];
}
function fftLine(re,im,n,cs,sn,rev){ // in-place radix-2 forward DFT, exp(-i...)
  for(let i=0;i<n;i++){const j=rev[i];if(j>i){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  for(let len=2;len<=n;len<<=1){const h=len>>1,st=n/len;
    for(let i=0;i<n;i+=len)for(let k=0;k<h;k++){const wr=cs[k*st],wi=-sn[k*st],a=i+k,b=a+h,xr=re[b]*wr-im[b]*wi,xi=re[b]*wi+im[b]*wr;
      re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;}}
}
// Fo + i*Fc are packed into one complex array; both densities are real, so one FFT gives rho_o (real) and rho_c (imaginary)
function density3D(m,terms){
  const hm=[0,0,0];for(const t of terms)for(let i=0;i<3;i++)hm[i]=Math.max(hm[i],Math.abs(t.g[i]));
  const N=hm.map(h=>{let n=32;while(n<4*h+2&&n<256)n*=2;return n;}),[N1,N2,N3]=N,T=N1*N2*N3,re=new Float64Array(T),im=new Float64Array(T);
  const ix=g=>((((g[2]%N3)+N3)%N3)*N2+(((g[1]%N2)+N2)%N2))*N1+(((g[0]%N1)+N1)%N1);
  for(const t of terms){const c=Math.cos(t.p),s=Math.sin(t.p);let k=ix(t.g);
    re[k]+=t.fo*c-t.fc*s;im[k]+=t.fo*s+t.fc*c;
    k=ix(t.g.map(x=>-x));re[k]+=t.fo*c+t.fc*s;im[k]+=-t.fo*s+t.fc*c;} // Friedel partner: conjugates
  for(const[ax,n,stride]of[[0,N1,1],[1,N2,N1],[2,N3,N1*N2]]){
    const cs=new Float64Array(n/2),sn=new Float64Array(n/2),rev=new Uint32Array(n),bits=Math.log2(n);
    for(let k=0;k<n/2;k++){cs[k]=Math.cos(TP*k/n);sn[k]=Math.sin(TP*k/n);}
    for(let i=0;i<n;i++){let r=0;for(let j=0;j<bits;j++)if((i>>j)&1)r|=1<<(bits-1-j);rev[i]=r;}
    const a=new Float64Array(n),b=new Float64Array(n);
    for(let s0=0;s0<T;s0++){const c=ax===0?s0%N1:ax===1?Math.floor(s0/N1)%N2:Math.floor(s0/(N1*N2));if(c)continue;
      for(let i=0;i<n;i++){a[i]=re[s0+i*stride];b[i]=im[s0+i*stride];}
      fftLine(a,b,n,cs,sn,rev);
      for(let i=0;i<n;i++){re[s0+i*stride]=a[i];im[s0+i*stride]=b[i];}}}
  const fo=new Float32Array(T),fc=new Float32Array(T);for(let i=0;i<T;i++){fo[i]=re[i]/m.V;fc[i]=im[i]/m.V;}
  return{N,fo,fc};
}
const wb=[new Float64Array(4),new Float64Array(4),new Float64Array(4)];
function cubInto(t,w){const t2=t*t,t3=t2*t;w[0]=(-t3+2*t2-t)/2;w[1]=(3*t3-5*t2+2)/2;w[2]=(-3*t3+4*t2+t)/2;w[3]=(t3-t2)/2;} // Catmull-Rom weights
function cub(A,ix,iy,iz,w0,w1,w2){let s=0;for(let c=0;c<4;c++)for(let d=0;d<4;d++){const r=iz[c]+iy[d],wy=w2[c]*w1[d];for(let a=0;a<4;a++)s+=wy*w0[a]*A[r+ix[a]];}return s;}
function tri(A,x0,x1,y0,y1,z0,z1,fx,fy,fz){
  const a=A[z0+y0+x0]*(1-fx)+A[z0+y0+x1]*fx,b=A[z0+y1+x0]*(1-fx)+A[z0+y1+x1]*fx,c=A[z1+y0+x0]*(1-fx)+A[z1+y0+x1]*fx,d=A[z1+y1+x0]*(1-fx)+A[z1+y1+x1]*fx;
  return(a*(1-fy)+b*fy)*(1-fz)+(c*(1-fy)+d*fy)*fz;}
// ---- map views: the same Å scale along u and v, but the canvas follows the shape of its box (not always square).
// ext = half the extent along the SHORTER side of the canvas; the longer side shows correspondingly more.
const MAP_BASE=800,MAP_MAXA=3; // canvas pixels along the short side; largest aspect ratio
function fitCanvas(c){ // match the drawing buffer to the shape of the CSS box; true when it changed (the canvas is then blank)
  const r=c.getBoundingClientRect();if(!(r.width>0&&r.height>0))return false;
  const a=Math.min(MAP_MAXA,Math.max(1/MAP_MAXA,r.width/r.height)),W=Math.round(MAP_BASE*Math.max(1,a)),H=Math.round(MAP_BASE*Math.max(1,1/a));
  if(c.width===W&&c.height===H)return false;c.width=W;c.height=H;return true;}
function mapExt(c,ext){const m=Math.min(c.width,c.height);return[ext*c.width/m,ext*c.height/m];} // half extents along u and v (Å)
function evUV(c,e,ext){ // pointer position -> section coordinates u, v (Å, centre = 0)
  const r=c.getBoundingClientRect();if(!r.width||!r.height)return{u:0,v:0};
  const bx=(e.clientX-r.left)/r.width*c.width,by=(e.clientY-r.top)/r.height*c.height,S=Math.min(c.width,c.height)/(2*ext);
  return{u:(bx-c.width/2)/S,v:(c.height/2-by)/S};}
// cut a section out of the 3D grid: tricubic when idle, trilinear (fast=true) while dragging; no per-pixel allocations
// ext: half extent (square) or [half extent along u, along v]; the grid step is the same in both directions
function samplePlane(m,vol,fr,ext,step,type,c0=0,fast=false){
  const[Eu,Ev]=typeof ext==='number'?[ext,ext]:ext,es=Math.min(Eu,Ev),ns=Math.round(2*es/step)+1,gs=2*es/(ns-1);
  const nu=Math.ceil(2*Eu/gs-1e-9)+1,nv=Math.ceil(2*Ev/gs-1e-9)+1,eu=(nu-1)*gs/2,ev=(nv-1)*gs/2; // the grid covers the whole view
  const[N1,N2,N3]=vol.N,g=new Float32Array(nu*nv),[w0,w1,w2]=wb,FO=vol.fo,FC=vol.fc;
  const o=mv(m.Mi,fr.o),e1=mv(m.Mi,fr.e1),e2=mv(m.Mi,fr.e2),ix=new Int32Array(4),iy=new Int32Array(4),iz=new Int32Array(4);
  const md=(a,b)=>{a%=b;return a<0?a+b:a;},dif=type==='diff',two=type==='2fofc',fo=type.startsWith('fo'),NN=N1*N2; // two: 2Fo-Fc = 2*(Fo map) - (Fc map)
  for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){
    const u=-eu+i*gs,v=-ev+j*gs,p0=(o[0]+u*e1[0]+v*e2[0])*N1,p1=(o[1]+u*e1[1]+v*e2[1])*N2,p2=(o[2]+u*e1[2]+v*e2[2])*N3;
    const b0=Math.floor(p0),b1=Math.floor(p1),b2=Math.floor(p2);let val;
    if(fast){const x0=md(b0,N1),x1=md(b0+1,N1),y0=md(b1,N2)*N1,y1=md(b1+1,N2)*N1,z0=md(b2,N3)*NN,z1=md(b2+1,N3)*NN,fx=p0-b0,fy=p1-b1,fz=p2-b2;
      val=dif?tri(FO,x0,x1,y0,y1,z0,z1,fx,fy,fz)-tri(FC,x0,x1,y0,y1,z0,z1,fx,fy,fz):two?2*tri(FO,x0,x1,y0,y1,z0,z1,fx,fy,fz)-tri(FC,x0,x1,y0,y1,z0,z1,fx,fy,fz):tri(fo?FO:FC,x0,x1,y0,y1,z0,z1,fx,fy,fz);}
    else{cubInto(p0-b0,w0);cubInto(p1-b1,w1);cubInto(p2-b2,w2);
      for(let a=0;a<4;a++){ix[a]=md(b0+a-1,N1);iy[a]=md(b1+a-1,N2)*N1;iz[a]=md(b2+a-1,N3)*NN;}
      val=dif?cub(FO,ix,iy,iz,w0,w1,w2)-cub(FC,ix,iy,iz,w0,w1,w2):two?2*cub(FO,ix,iy,iz,w0,w1,w2)-cub(FC,ix,iy,iz,w0,w1,w2):cub(fo?FO:FC,ix,iy,iz,w0,w1,w2);}
    g[j*nu+i]=val+c0;}
  return{g,n:nu,nu,nv,gs,eu,ev};
}
// Fo and Fc of one section in a single pass (shared interpolation weights); every map type is then simple arithmetic
// on the two grids (mapFromPair), so a second map or a changed map type needs no new interpolation.
function samplePair(m,vol,fr,ext,step,fast=false){
  const[Eu,Ev]=typeof ext==='number'?[ext,ext]:ext,es=Math.min(Eu,Ev),ns=Math.round(2*es/step)+1,gs=2*es/(ns-1);
  const nu=Math.ceil(2*Eu/gs-1e-9)+1,nv=Math.ceil(2*Ev/gs-1e-9)+1,eu=(nu-1)*gs/2,ev=(nv-1)*gs/2;
  const[N1,N2,N3]=vol.N,go=new Float32Array(nu*nv),gc=new Float32Array(nu*nv),[w0,w1,w2]=wb,FO=vol.fo,FC=vol.fc,NN=N1*N2;
  const o=mv(m.Mi,fr.o),e1=mv(m.Mi,fr.e1),e2=mv(m.Mi,fr.e2),ix=new Int32Array(4),iy=new Int32Array(4),iz=new Int32Array(4);
  const md=(a,b)=>{a%=b;return a<0?a+b:a;};
  for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){
    const u=-eu+i*gs,v=-ev+j*gs,p0=(o[0]+u*e1[0]+v*e2[0])*N1,p1=(o[1]+u*e1[1]+v*e2[1])*N2,p2=(o[2]+u*e1[2]+v*e2[2])*N3;
    const b0=Math.floor(p0),b1=Math.floor(p1),b2=Math.floor(p2),q=j*nu+i;
    if(fast){const x0=md(b0,N1),x1=md(b0+1,N1),y0=md(b1,N2)*N1,y1=md(b1+1,N2)*N1,z0=md(b2,N3)*NN,z1=md(b2+1,N3)*NN,fx=p0-b0,fy=p1-b1,fz=p2-b2;
      go[q]=tri(FO,x0,x1,y0,y1,z0,z1,fx,fy,fz);gc[q]=tri(FC,x0,x1,y0,y1,z0,z1,fx,fy,fz);continue;}
    cubInto(p0-b0,w0);cubInto(p1-b1,w1);cubInto(p2-b2,w2);
    for(let a=0;a<4;a++){ix[a]=md(b0+a-1,N1);iy[a]=md(b1+a-1,N2)*N1;iz[a]=md(b2+a-1,N3)*NN;}
    const a0=ix[0],a1=ix[1],a2=ix[2],a3=ix[3],u0=w0[0],u1=w0[1],u2=w0[2],u3=w0[3];let so=0,sc=0; // Fo and Fc with the same weights
    for(let c=0;c<4;c++)for(let d=0;d<4;d++){const r=iz[c]+iy[d],wy=w2[c]*w1[d];
      so+=wy*(u0*FO[r+a0]+u1*FO[r+a1]+u2*FO[r+a2]+u3*FO[r+a3]);sc+=wy*(u0*FC[r+a0]+u1*FC[r+a1]+u2*FC[r+a2]+u3*FC[r+a3]);}
    go[q]=so;gc[q]=sc;}
  return{fo:go,fc:gc,nu,nv,gs,eu,ev};
}
function mapFromPair(P,type,c0=0){ // same result as samplePlane(…,type,c0) on the same grid
  const n=P.fo.length,g=new Float32Array(n),F=P.fo,C=P.fc;
  if(type==='diff')for(let i=0;i<n;i++)g[i]=F[i]-C[i];
  else if(type==='2fofc')for(let i=0;i<n;i++)g[i]=2*F[i]-C[i]+c0;
  else{const A=type.startsWith('fo')?F:C;for(let i=0;i<n;i++)g[i]=A[i]+c0;}
  return{g,n:P.nu,nu:P.nu,nv:P.nv,gs:P.gs,eu:P.eu,ev:P.ev};
}
// all contour levels k0..k1 (step cs) in one pass; segments are collected in 3 flat buffers (positive, negative, zero)
// so that only three canvas strokes are needed: returns [{a:Float32Array,n}, ...]; n = row length, nv = number of rows
function contourAll(g,n,cs,k0,k1,nv=n){
  const B=[0,1,2].map(()=>({a:new Float32Array(4096),n:0})),P=new Float64Array(8);
  for(let j=0;j<nv-1;j++)for(let i=0;i<n-1;i++){
    const a=g[j*n+i],b=g[j*n+i+1],c=g[(j+1)*n+i+1],d=g[(j+1)*n+i];
    let lo=a,hi=a;if(b<lo)lo=b;if(b>hi)hi=b;if(c<lo)lo=c;if(c>hi)hi=c;if(d<lo)lo=d;if(d>hi)hi=d;
    const ka=Math.max(k0,Math.ceil(lo/cs)),kb=Math.min(k1,Math.floor(hi/cs));
    for(let k=ka;k<=kb;k++){const lv=k*cs;let q=0;
      if((a>lv)!==(b>lv)){P[q++]=i+(lv-a)/(b-a);P[q++]=j;}
      if((b>lv)!==(c>lv)){P[q++]=i+1;P[q++]=j+(lv-b)/(c-b);}
      if((d>lv)!==(c>lv)){P[q++]=i+(lv-d)/(c-d);P[q++]=j+1;}
      if((a>lv)!==(d>lv)){P[q++]=i;P[q++]=j+(lv-a)/(d-a);}
      const t=B[k>0?0:k<0?1:2];
      for(let r=0;r+3<q;r+=4){if(t.n+4>t.a.length){const u=new Float32Array(t.a.length*2);u.set(t.a);t.a=u;}
        t.a[t.n++]=P[r];t.a[t.n++]=P[r+1];t.a[t.n++]=P[r+2];t.a[t.n++]=P[r+3];}}}
  return B;
}
function contour(g,n,lv){
  const S=[];
  for(let j=0;j<n-1;j++)for(let i=0;i<n-1;i++){
    const a=g[j*n+i],b=g[j*n+i+1],c=g[(j+1)*n+i+1],d=g[(j+1)*n+i],P=[];
    const I=(p,q,x1,y1,x2,y2)=>{const t=(lv-p)/(q-p);P.push([x1+(x2-x1)*t,y1+(y2-y1)*t]);};
    if((a>lv)!==(b>lv))I(a,b,i,j,i+1,j);
    if((b>lv)!==(c>lv))I(b,c,i+1,j,i+1,j+1);
    if((d>lv)!==(c>lv))I(d,c,i,j+1,i+1,j+1);
    if((a>lv)!==(d>lv))I(a,d,i,j,i,j+1);
    for(let k=0;k+1<P.length;k+=2)S.push([P[k][0],P[k][1],P[k+1][0],P[k+1][1]]);
  }
  return S;
}
function overlay(m,fr,ext,slab=0.4){ // atoms (symmetry copies + cell translations) near the section; follows the view, so panning stays populated
  const out=[],seen=new Set(),R=ext+2,lo=[1e9,1e9,1e9],hi=[-1e9,-1e9,-1e9];
  for(const su of[-R,R])for(const sv of[-R,R])for(const sn of[-slab,slab]){
    const f=mv(m.Mi,[0,1,2].map(i=>fr.o[i]+su*fr.e1[i]+sv*fr.e2[i]+sn*fr.n[i]));
    for(let i=0;i<3;i++){lo[i]=Math.min(lo[i],f[i]);hi[i]=Math.max(hi[i],f[i]);}}
  for(const at of m.atoms)m.ops.forEach((o,oi)=>{
    const x0=[0,1,2].map(i=>dot(o.R[i],at.x)+o.t[i]);
    for(let tx=Math.ceil(lo[0]-x0[0]);tx<=Math.floor(hi[0]-x0[0]);tx++)for(let ty=Math.ceil(lo[1]-x0[1]);ty<=Math.floor(hi[1]-x0[1]);ty++)for(let tz=Math.ceil(lo[2]-x0[2]);tz<=Math.floor(hi[2]-x0[2]);tz++){
      const c=mv(m.M,[x0[0]+tx,x0[1]+ty,x0[2]+tz]),d=c.map((v,i)=>v-fr.o[i]),u=dot(d,fr.e1),v=dot(d,fr.e2);
      if(Math.abs(dot(d,fr.n))>=slab||Math.abs(u)>=R||Math.abs(v)>=R)continue;
      const key=Math.round(u*20)+','+Math.round(v*20)+(at.q?'q':'');if(seen.has(key))continue;seen.add(key);out.push({u,v,el:at.el,lab:at.lab,c,dz:dot(d,fr.n),part:at.part||0,img:oi+':'+tx+','+ty+','+tz,h:at.h});}});
  return out;
}
