"use strict";
// Density profile along a line, as a component for the Fourier and the Patterson tab (makeProfile).
// Shift + drag on the map draws the line; its end points snap to what the tab offers (atoms, or Patterson peaks / vectors).
// The profile is cut from the 3D grid, so a line that leaves the plane works too. A strip below the map shows the curves;
// hovering the strip (or the line in the map) moves a marker in the other one.
window.makeProfile=function(cfg){
const PF={line:null,draft:null,hover:null,dkey:'',dat:null,ver:0,prev:null},cv=cfg.cv,pc=cfg.pc,stage=cfg.stage,$id=k=>document.getElementById(cfg.ids[k]);
const LINE='#0ea5a4',KEYS=['fo','fc','df'],COL={fo:'#2563eb',fc:'#8a909c',df:'#14953a'};
const colSync=()=>{const st=getComputedStyle(document.documentElement);COL.fo=st.getPropertyValue('--map-fo').trim()||COL.fo;COL.df=st.getPropertyValue('--map-pos').trim()||COL.df;COL.dfn=st.getPropertyValue('--map-neg').trim()||'#d92d2d';}; // ρ(Fo) and Δρ in the map colours (View card); Δρ in two colours, + above and − below zero
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fmt=(x,d=1)=>(Math.abs(x)<10?x.toFixed(d+1):x.toFixed(d));
const proj=(fr,c)=>{const d=[c[0]-fr.o[0],c[1]-fr.o[1],c[2]-fr.o[2]];return{u:dot(d,fr.e1),v:dot(d,fr.e2),w:dot(d,fr.n)};};

// ---- density at a Cartesian point from a 3D grid (tricubic, the same interpolation as the sections): [Fo, Fc] ----
window.makeSampler=window.makeSampler||function(V,c0,k){
  const [N1,N2,N3]=V.N,Mi=model.Mi,NN=N1*N2,[w0,w1,w2]=wb,ix=new Int32Array(4),iy=new Int32Array(4),iz=new Int32Array(4),md=(a,b)=>{a%=b;return a<0?a+b:a;};
  return c=>{
    const p0=(Mi[0][0]*c[0]+Mi[0][1]*c[1]+Mi[0][2]*c[2])*N1,p1=(Mi[1][0]*c[0]+Mi[1][1]*c[1]+Mi[1][2]*c[2])*N2,p2=(Mi[2][0]*c[0]+Mi[2][1]*c[1]+Mi[2][2]*c[2])*N3;
    const b0=Math.floor(p0),b1=Math.floor(p1),b2=Math.floor(p2);cubInto(p0-b0,w0);cubInto(p1-b1,w1);cubInto(p2-b2,w2);
    for(let a=0;a<4;a++){ix[a]=md(b0+a-1,N1);iy[a]=md(b1+a-1,N2)*N1;iz[a]=md(b2+a-1,N3)*NN;}
    return[(cub(V.fo,ix,iy,iz,w0,w1,w2)+c0)*k,(cub(V.fc,ix,iy,iz,w0,w1,w2)+c0)*k];
  };
};
// points of a list (fractional positions, any lattice translation) within r of the segment A-B: {lab,c,s,perp,w}
window.profileNear=window.profileNear||function(A,B,r,pts){
  const d=B.map((v,i)=>v-A[i]),len=Math.hypot(...d),u=d.map(x=>x/len),fa=mv(model.Mi,A),fb=mv(model.Mi,B),out=[],seen=new Set();
  const pad=[0,1,2].map(i=>r*Math.hypot(model.Mi[i][0],model.Mi[i][1],model.Mi[i][2])*1.2),lo=[0,1,2].map(i=>Math.min(fa[i],fb[i])-pad[i]),hi=[0,1,2].map(i=>Math.max(fa[i],fb[i])+pad[i]);
  for(const p of pts)
    for(let tx=Math.ceil(lo[0]-p.f[0]);tx<=Math.floor(hi[0]-p.f[0]);tx++)for(let ty=Math.ceil(lo[1]-p.f[1]);ty<=Math.floor(hi[1]-p.f[1]);ty++)for(let tz=Math.ceil(lo[2]-p.f[2]);tz<=Math.floor(hi[2]-p.f[2]);tz++){
      const c=mv(model.M,[p.f[0]+tx,p.f[1]+ty,p.f[2]+tz]),q=c.map((v,i)=>v-A[i]),s=dot(q,u),perp=Math.hypot(q[0]-s*u[0],q[1]-s*u[1],q[2]-s*u[2]);
      if(perp>r||s<-r||s>len+r)continue;const k=p.lab+'|'+c.map(v=>Math.round(v*50)).join(',');if(seen.has(k))continue;seen.add(k);
      out.push({lab:p.lab,c,s,perp,w:p.w});}
  return out.sort((a,b)=>a.s-b.s);
};

// ---- the profile of the current line (cached; the key changes with the map, the line and the extension) ----
function data(){
  const L=PF.line;if(!L||!cfg.ready())return null;
  const ext=+$id('ext').value,key=[PF.ver,cfg.key(),ext,...L.A,...L.B,cfg.clip?$id('clip').checked:''].join('|');
  if(PF.dat&&PF.dkey===key)return PF.dat;
  const d=L.B.map((v,i)=>v-L.A[i]),len=Math.hypot(...d),u=d.map(x=>x/len),P0=L.A.map((v,i)=>v-ext*u[i]),tot=len+2*ext,n=Math.max(2,Math.ceil(tot/0.02)+1),smp=cfg.sampler();
  const s=new Float64Array(n),fo=new Float64Array(n),fc=new Float64Array(n),df=new Float64Array(n),org=cfg.clip?new Uint8Array(n):null;
  for(let i=0;i<n;i++){s[i]=tot*i/(n-1);const c=P0.map((v,k)=>v+u[k]*s[i]),r=smp(c);fo[i]=r[0];fc[i]=r[1];df[i]=r[0]-r[1];if(org)org[i]=cfg.clip.origin(c)?1:0;}
  const near=window.profileNear(P0,P0.map((v,i)=>v+u[i]*tot),0.9,cfg.pts()).map(a=>{const r=smp(a.c);return Object.assign(a,{fo:r[0],fc:r[1],df:r[0]-r[1]});});
  const uniq=near.filter((a,i,arr)=>arr.findIndex(b=>b.lab===a.lab&&Math.abs(b.s-a.s)<0.05)===i); // the same pair at the same place counts once
  PF.dkey=key;return PF.dat={s,fo,fc,df,org,n,len,tot,ext,u,P0,near:uniq};
}
const at=(D,s)=>D.P0.map((v,i)=>v+D.u[i]*s);
const valAt=(D,s)=>{const t=Math.max(0,Math.min(D.n-1,s/D.tot*(D.n-1))),i=Math.min(D.n-2,Math.floor(t)),f=t-i,L=a=>a[i]*(1-f)+a[i+1]*f;return{fo:L(D.fo),fc:L(D.fc),df:L(D.df)};};

// ---- the strip ----
function drawStrip(){
  const D=data();pc.hidden=!D;stage.classList.toggle('haspf',!!D);if(!D)return;
  const r=pc.getBoundingClientRect(),dpr=Math.min(2,window.devicePixelRatio||1),W=Math.round((r.width||760)*dpr),H=Math.round((r.height||170)*dpr);
  if(pc.width!==W||pc.height!==H){pc.width=W;pc.height=H;}
  const g=pc.getContext('2d'),fg=css('--fg'),mut=css('--mut'),bd=css('--bd'),bgc=css('--card'),NM=cfg.names;
  g.setTransform(dpr,0,0,dpr,0,0);const w=W/dpr,h=H/dpr;g.clearRect(0,0,w,h);g.fillStyle=bgc;g.fillRect(0,0,w,h);
  const show=KEYS.map((k,i)=>[k,NM[i],$id(k).checked]).filter(x=>x[2]);
  const mL=54,mR=14,mT=30,mB=cfg.fracAxis?42:30,pw=w-mL-mR,ph=h-mT-mB,clip=cfg.clip&&$id('clip').checked;
  let lo=0,hi=0;for(const[k]of show)for(let i=0;i<D.n;i++){if(clip&&D.org[i])continue;const v=D[k][i];if(v<lo)lo=v;if(v>hi)hi=v;}
  if(hi-lo<1e-6){hi=1;lo=-1;}const pad=(hi-lo)*0.08;lo-=pad;hi+=pad;
  const X=s=>mL+s/D.tot*pw,Y=v=>mT+(hi-v)/(hi-lo)*ph;
  g.font='11px system-ui';g.textBaseline='middle';
  const step=(()=>{const raw=(hi-lo)/4,p=Math.pow(10,Math.floor(Math.log10(raw))),m=raw/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p;})();
  g.textAlign='right';g.lineWidth=1;
  for(let v=Math.ceil(lo/step)*step;v<=hi+1e-9;v+=step){const z=Math.abs(v)<step/1e3;g.strokeStyle=z?mut:bd;g.setLineDash(z?[4,3]:[]);g.beginPath();g.moveTo(mL,Y(v));g.lineTo(mL+pw,Y(v));g.stroke();g.fillStyle=mut;g.fillText(fmt(v,Math.abs(v)<1?2:1).replace(/\.0+$/,''),mL-6,Y(v));}
  g.setLineDash([]);g.strokeStyle=mut;g.beginPath();g.moveTo(mL,mT);g.lineTo(mL,mT+ph);g.lineTo(mL+pw,mT+ph);g.stroke();
  g.textAlign='center';g.fillStyle=mut;const xs=D.tot>6?1:D.tot>3?0.5:0.25;for(let s=0;s<=D.tot+1e-9;s+=xs)g.fillText(s.toFixed(xs<1?(xs<0.5?2:1):0),X(s),mT+ph+11);
  g.textAlign='right';g.fillText('Å',w-4,mT+ph+11);g.save();g.translate(11,mT+ph/2);g.rotate(-Math.PI/2);g.textAlign='center';g.fillText(cfg.axis?cfg.axis():cfg.unit(),0,0);g.restore();
  if(cfg.fracAxis){ // second axis in fractional coordinates when the line runs along a cell axis
    for(let k=0;k<3;k++){const ax=[model.M[0][k],model.M[1][k],model.M[2][k]],la=Math.hypot(...ax),cs=dot(D.u,ax)/la;
      if(Math.abs(cs)<0.9994)continue;const f0=mv(model.Mi,D.P0)[k],span=D.tot/la,st=span>1?0.25:span>0.5?0.1:0.05,sg=cs>0?1:-1;
      g.fillStyle=mut;g.textAlign='right';g.fillText('uvw'[k],mL-6,mT+ph+25);g.textAlign='center';
      const a=f0,b=f0+sg*span,lo2=Math.min(a,b),hi2=Math.max(a,b);
      for(let f=Math.ceil(lo2/st-1e-9)*st;f<=hi2+1e-9;f+=st){const s=Math.abs(f-f0)*la;g.fillText((Math.round(f*1e4)/1e4).toFixed(2).replace(/0$/,''),X(s),mT+ph+25);}
      break;}
  }
  g.strokeStyle=LINE;g.lineWidth=1.5;g.setLineDash([2,3]);for(const s of[D.ext,D.ext+D.len]){g.beginPath();g.moveTo(X(s),mT);g.lineTo(X(s),mT+ph);g.stroke();}g.setLineDash([]);
  let rowEnd=[-1e9,-1e9];g.textAlign='center';
  for(const a of D.near){if(a.perp>0.6)continue;const x=X(a.s),row=x-rowEnd[0]>cfg.markGap?0:x-rowEnd[1]>cfg.markGap?1:0;if(x-rowEnd[row]<cfg.markGap*0.55&&a.w!==undefined)continue;rowEnd[row]=x;
    g.strokeStyle=bd;g.lineWidth=1;g.setLineDash([1,3]);g.beginPath();g.moveTo(x,mT+11+row*11);g.lineTo(x,mT+ph);g.stroke();g.setLineDash([]);g.fillStyle=fg;g.fillText(a.lab,x,mT+5+row*11);}
  g.save();g.beginPath();g.rect(mL,mT,pw,ph);g.clip();g.lineJoin='round';
  colSync();for(const[k]of show){g.lineWidth=k==='fc'?1.6:2;g.setLineDash(k==='fc'?[5,3]:[]);const cur=new Path2D();
    for(let i=0;i<D.n;i+=Math.max(1,Math.floor(D.n/(pw*1.5)))){const x=X(D.s[i]),y=Y(D[k][i]);i?cur.lineTo(x,y):cur.moveTo(x,y);}
    if(k!=='df'){g.strokeStyle=COL[k];g.stroke(cur);continue;}
    const y0=Math.min(Math.max(Y(0),mT),mT+ph); // Δρ: the part above zero in the + colour, the part below in the − colour
    for(const[c,top,hgt]of[[COL.df,mT,y0-mT],[COL.dfn,y0,mT+ph-y0]]){if(hgt<=0)continue;g.save();g.beginPath();g.rect(mL,top,pw,hgt);g.clip();g.strokeStyle=c;g.stroke(cur);g.restore();}}
  g.restore();g.setLineDash([]);
  g.textAlign='left';g.fillStyle=fg;g.font='600 12px system-ui';const L=PF.line;
  const title=`${L.labA||'•'} → ${L.labB||'•'}   ${D.len.toFixed(2)} Å`;g.fillText(title,mL,13);g.font='11px system-ui';
  const moved=L.moved&&Math.abs(L.moved)>1e-6&&L.movedFmt?'moved '+L.movedFmt(L.moved)+' with the section':'',subs=[cfg.sub?cfg.sub():'',moved].filter(Boolean).join('   ·   ');
  if(subs){g.fillStyle=mut;g.fillText('   '+subs,mL+g.measureText(title).width*1.07,13);} // e.g. relative to the cell mean
  let lx=w-mR-26;g.textAlign='right';for(const[k,name]of show.slice().reverse()){g.fillStyle=fg;g.fillText(name,lx,13);const tw=g.measureText(name).width;g.lineWidth=2;g.setLineDash(k==='fc'?[4,2]:[]);
    if(k==='df'){g.strokeStyle=COL.df;g.beginPath();g.moveTo(lx-tw-22,13);g.lineTo(lx-tw-13.5,13);g.stroke();g.strokeStyle=COL.dfn;g.beginPath();g.moveTo(lx-tw-13.5,13);g.lineTo(lx-tw-5,13);g.stroke();}
    else{g.strokeStyle=COL[k];g.beginPath();g.moveTo(lx-tw-22,13);g.lineTo(lx-tw-5,13);g.stroke();}g.setLineDash([]);lx-=tw+34;}
  g.fillStyle=mut;g.font='16px system-ui';g.textAlign='right';g.fillText('×',w-6,12);
  if(PF.hover!=null&&PF.hover>=0&&PF.hover<=D.tot){
    const s=PF.hover,v=valAt(D,s),x=X(s);g.strokeStyle=LINE;g.lineWidth=1.2;g.beginPath();g.moveTo(x,mT);g.lineTo(x,mT+ph);g.stroke();
    const lines=[`${s.toFixed(2)} Å`+(cfg.coord?'   '+cfg.coord(at(D,s)):''),...show.map(([k,n])=>`${n} ${v[k].toFixed(2)}`)];g.font='11px system-ui';
    const bw=Math.max(...lines.map(t=>g.measureText(t).width))+14,bh=lines.length*14+8,bx=x+bw+10>mL+pw?x-bw-8:x+8,by=mT+22;
    g.fillStyle=bgc;g.globalAlpha=0.92;g.fillRect(bx,by,bw,bh);g.globalAlpha=1;g.strokeStyle=bd;g.strokeRect(bx,by,bw,bh);
    g.textAlign='left';lines.forEach((t,i)=>{const k=i?show[i-1][0]:null;g.fillStyle=!k?fg:k==='df'&&v.df<0?COL.dfn:COL[k];g.fillText(t,bx+7,by+11+i*14);});
  }
  pc._geom={mL,pw,w,h,tot:D.tot};
}

// the line goes with the section: when the section is moved along its normal (offset / position), the line moves by the same amount
function sync(){
  const dep=cfg.depth?cfg.depth():null;
  if(!dep){PF.prev=null;return;}
  if(PF.line&&PF.prev&&PF.prev.key===dep.key&&Math.abs(dep.d-PF.prev.d)>1e-9){
    const dd=dep.d-PF.prev.d;for(let k=0;k<3;k++){const t=dep.dir[k]*dd;PF.line.A[k]+=t;PF.line.B[k]+=t;}
    PF.line.moved=(PF.line.moved||0)+dd;PF.line.movedFmt=dep.fmt;PF.dat=null;
  }
  PF.prev={key:dep.key,d:dep.d};
}
const api={
  sync,
  invalidate(){PF.ver++;PF.dat=null;},
  reset(){PF.line=PF.draft=null;PF.hover=null;PF.dat=null;PF.prev=null;pc.hidden=true;stage.classList.remove('haspf');ui();},
  update(){if(PF.line)drawStrip();},
  info(){
    const D=PF.line&&data();if(!D)return'';const NM=cfg.names;
    let s=`\nProfile ${PF.line.labA||'•'} → ${PF.line.labB||'•'}, ${D.len.toFixed(2)} Å (extended by ${D.ext} Å at both ends)${cfg.note?cfg.note():''}${PF.line.moved&&Math.abs(PF.line.moved)>1e-6&&PF.line.movedFmt?`, moved ${PF.line.movedFmt(PF.line.moved)} with the section`:''}`;
    let on=D.near.filter(a=>a.perp<0.4&&a.s>=D.ext-0.3&&a.s<=D.ext+D.len+0.3);
    if(on.some(a=>a.w!==undefined))on=on.sort((a,b)=>b.w-a.w);on=on.slice(0,8);
    if(on.length)s+='\n'+on.map(a=>`  ${a.lab}: ${NM[0]} ${a.fo.toFixed(1)}, ${NM[1]} ${a.fc.toFixed(1)}, ${NM[2]} ${a.df.toFixed(1)} ${cfg.unit()}`).join('\n');
    return s;
  },
  draw(ctx,XY,fg,bg,mut){ // the line (or the line being dragged) and the hover marker, in the map
    const L=PF.draft||PF.line,V=cfg.view();if(!L||!V)return;const fr=V.fr;
    const a=proj(fr,L.A),b=proj(fr,L.B),al=w=>Math.max(0.35,Math.min(1,1.1-Math.abs(w)/3)),P=p=>XY(p.u,p.v);
    ctx.save();ctx.lineCap='round';const D=PF.line&&!PF.draft?data():null;
    if(D&&D.ext>0){const s0=P(proj(fr,at(D,0))),s1=P(proj(fr,at(D,D.tot)));ctx.setLineDash([3,4]);ctx.lineWidth=1.8;ctx.strokeStyle=LINE;ctx.globalAlpha=0.6;ctx.beginPath();ctx.moveTo(s0[0],s0[1]);ctx.lineTo(s1[0],s1[1]);ctx.stroke();ctx.setLineDash([]);}
    const pa=P(a),pb=P(b);ctx.globalAlpha=Math.min(al(a.w),al(b.w));ctx.strokeStyle=LINE;ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(pa[0],pa[1]);ctx.lineTo(pb[0],pb[1]);ctx.stroke();
    for(const[p,q]of[[a,pa],[b,pb]]){ctx.globalAlpha=al(p.w);ctx.lineWidth=2.5;ctx.beginPath();ctx.arc(q[0],q[1],8,0,7);ctx.stroke();}
    if(D&&PF.hover!=null&&PF.hover>=0&&PF.hover<=D.tot){const m=P(proj(fr,at(D,PF.hover)));ctx.globalAlpha=1;ctx.fillStyle=LINE;ctx.strokeStyle=bg;ctx.lineWidth=2;ctx.beginPath();ctx.arc(m[0],m[1],5.5,0,7);ctx.fill();ctx.stroke();}
    ctx.restore();
  },
  state:PF,data
};

// ---- gestures: Shift + drag draws the line ----
function pointInfo(e){
  const V=cfg.view();if(!V)return null;const fr=V.fr,{u,v}=evUV(cv,e,V.ext);
  const P=[0,1,2].map(i=>fr.o[i]+u*fr.e1[i]+v*fr.e2[i]);
  let best=null,bd=cfg.snap;for(const a of cfg.cands(P,u,v,fr)){const s=Math.hypot(a.u-u,a.v-v)+0.15*Math.abs(a.w);if(s<bd){bd=s;best=a;}}
  return best?{c:best.c.slice(),lab:best.lab}:{c:P,lab:null};
}
let gs=null;
cv.addEventListener('pointerdown',e=>{
  if(!e.shiftKey||e.metaKey||e.ctrlKey||e.altKey||e.button>0||!cfg.ready())return;
  const p=pointInfo(e);if(!p)return;gs={A:p,moved:0,x:e.clientX,y:e.clientY};try{cv.setPointerCapture(e.pointerId);}catch(_){}e.preventDefault();
});
cv.addEventListener('pointermove',e=>{
  if(gs){gs.moved=Math.hypot(e.clientX-gs.x,e.clientY-gs.y);
    if(gs.moved>4){const q=pointInfo(e);if(q){PF.draft={A:gs.A.c,B:q.c,labA:gs.A.lab,labB:q.lab};cfg.setDrag(true);cfg.live();}}return;}
  const V=cfg.view();if(!PF.line||!V||PF.draft)return;
  const D=data();if(!D)return;const fr=V.fr,r=cv.getBoundingClientRect(),ext=V.ext;if(!r.width)return;
  const{u,v}=evUV(cv,e,ext),a=proj(fr,at(D,0)),b=proj(fr,at(D,D.tot)),dx=b.u-a.u,dy=b.v-a.v,l2=dx*dx+dy*dy;
  let h=null;if(l2>1e-9){const t=Math.max(0,Math.min(1,((u-a.u)*dx+(v-a.v)*dy)/l2)),d=Math.hypot(u-(a.u+t*dx),v-(a.v+t*dy));if(d<0.35)h=t*D.tot;}
  if(h!==PF.hover){PF.hover=h;drawStrip();}
});
const endDrag=()=>{
  if(!gs)return;const g=gs;gs=null;const d=PF.draft;PF.draft=null;cfg.setDrag(false);
  if(d&&g.moved>4){const len=Math.hypot(d.B[0]-d.A[0],d.B[1]-d.A[1],d.B[2]-d.A[2]);if(len>0.3){PF.line=d;PF.line.moved=0;PF.hover=null;PF.dat=null;PF.prev=null;sync();ui();}}
  cfg.live();
};
cv.addEventListener('pointerup',endDrag);cv.addEventListener('pointercancel',endDrag);
cv.addEventListener('pointerleave',()=>{if(PF.hover!=null&&!gs){PF.hover=null;if(PF.line){drawStrip();cfg.live();}}});

// ---- strip: hover shows the marker in the map, click on the x removes the line ----
let raf=0;
pc.addEventListener('pointermove',e=>{
  if(!pc._geom||!PF.line)return;const r=pc.getBoundingClientRect(),G=pc._geom,x=(e.clientX-r.left)/r.width*G.w;
  const s=(x-G.mL)/G.pw*G.tot;PF.hover=s>=0&&s<=G.tot?s:null;drawStrip();
  if(!raf)raf=requestAnimationFrame(()=>{raf=0;cfg.live();});
});
pc.addEventListener('pointerleave',()=>{PF.hover=null;if(PF.line){drawStrip();cfg.live();}});
pc.addEventListener('click',e=>{const r=pc.getBoundingClientRect(),G=pc._geom;if(!G)return;if((e.clientX-r.left)/r.width*G.w>G.w-24&&(e.clientY-r.top)/r.height*G.h<24)clear();});
function clear(){PF.line=PF.draft=null;PF.hover=null;PF.dat=null;pc.hidden=true;stage.classList.remove('haspf');ui();if(cfg.ready())cfg.live();}

// ---- panel ----
function ui(){const D=PF.line&&cfg.ready()?data():null;$id('info').textContent=D?`${PF.line.labA||'•'} → ${PF.line.labB||'•'}, ${D.len.toFixed(2)} Å`:cfg.hint;}
KEYS.forEach(k=>$id(k).addEventListener('change',()=>{if(PF.line)drawStrip();}));
if(cfg.clip)$id('clip').addEventListener('change',()=>{if(PF.line){PF.dat=null;drawStrip();}});
$id('ext').addEventListener('input',()=>{if(PF.line){PF.dat=null;drawStrip();cfg.live();}});
$id('clear').addEventListener('click',clear);
window.addEventListener('resize',()=>{if(PF.line)drawStrip();});
ui();
return api;
};

// ================= Fourier tab =================
(function(){
const FP=makeProfile({
  cv:$('cv'),pc:$('pfc'),stage:$('main-fourier'),ids:{ext:'pfext',fo:'pfFo',fc:'pfFc',df:'pfDif',clear:'pfClear',info:'pfInfo'},
  names:['ρ(Fo)','ρ(Fc)','Δρ'],unit:()=>'e/Å³',axis:()=>'ρ (e/Å³)',sub:()=>absMap()?'absolute (with F000)':'relative to the cell mean',hint:'Shift + drag on the map from atom to atom.',snap:0.7,markGap:34,
  ready:()=>!!(model&&vol),
  key:()=>String(absMap()),
  note:()=>absMap()?', absolute density (with F000)':', density relative to the cell mean',
  sampler:()=>makeSampler(vol,absMap()?f000(model).v/model.V:0,1),
  view:()=>last&&last[5]?{fr:last[5],ext:last[2]}:null,
  pts:()=>model.atoms.concat(model.qpeaks||[]).flatMap(a=>model.ops.map(o=>({f:[0,1,2].map(i=>dot(o.R[i],a.x)+o.t[i]),lab:a.lab}))),
  cands:(P,u,v,fr)=>{ // atoms of the section, and the molecule around it (also the parts beside the section)
    const cand=last[3].concat(qOver||[]).map(a=>({lab:a.lab,c:a.c,u:a.u,v:a.v,w:a.dz})); // atoms and the Q peaks drawn
    if(window.OrientCore){try{for(const a of OrientCore.molecule().atoms){const p=proj(fr,a.c);cand.push({lab:a.lab,c:a.c,u:p.u,v:p.v,w:p.w});}}catch(_){}}
    return cand;
  },
  depth:()=>last&&last[5]?{key:'offset',d:+$('off').value||0,dir:last[5].n,fmt:x=>(x>0?'+':'')+x.toFixed(2)+' Å'}:null,
  live:()=>live(),setDrag:b=>{drag=b;}
});
window.profileInvalidate=FP.invalidate;window.profileReset=FP.reset;window.profileUpdate=()=>{FP.sync();FP.update();};window.profileInfo=FP.info;
window.profileDraw=(ux,vy,fg,bg,mut)=>FP.draw(ctx,(u,v)=>[ux(u),vy(v)],fg,bg,mut);
window.ProfileCore={state:FP.state,data:FP.data};
function proj(fr,c){const d=[c[0]-fr.o[0],c[1]-fr.o[1],c[2]-fr.o[2]];return{u:dot(d,fr.e1),v:dot(d,fr.e2),w:dot(d,fr.n)};}
})();
