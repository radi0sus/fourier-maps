// CPK-like colours (readable on light and dark backgrounds) and covalent radii for bond drawing
const ATOM_COLOR={H:'#9aa0a6',B:'#e8a0a0',C:'#6b7280',N:'#3b6fe0',O:'#e03b3b',F:'#4cc3d9',S:'#d4a017',Cl:'#2eb82e',P:'#e07b2b',Fe:'#e0762b',Cu:'#b87333',Ni:'#3fae3f',Co:'#d96ba0',Zn:'#7d80b0',Mn:'#9c7ac7'};
const RAD={H:.31,B:.84,C:.76,N:.71,O:.66,F:.57,S:1.05,Cl:1.02,P:1.07,Fe:1.32,Cu:1.32,Ni:1.24,Co:1.26,Zn:1.22,Mn:1.39};
let model=null,prep=null,last=null,baseInfo='',fileBase='map',qOver=null;
function hexRGB(s){s=s.trim().replace('#','');if(s.length===3)s=s.replace(/./g,'$&$&');return[0,2,4].map(i=>parseInt(s.slice(i,i+2),16));}
const $=id=>document.getElementById(id),cv=$('cv'),ctx=cv.getContext('2d');
// Model file: a CIF or a SHELX .res / .ins. Reflection file: a SHELX .hkl (HKLF 4) or a CIF-format list (.fcf, COD .hkl:
// a _refln loop). Both may be dropped together or one after the other (the first one waits for its partner). The kind is
// decided by the content, not only by the extension. A CIF with its own reflections needs no partner.
const PAIR={model:null,refl:null},extOf=n=>((/\.([^.]+)$/.exec(n.replace(/(\.[^.]+)\.txt$/i,'$1'))||[])[1]||'').toLowerCase(); // 'x.res.txt' (renamed by a phone) counts as .res
const baseOf=n=>{let b=n.toLowerCase();while(/\.(txt|hkl|fcf|cif|res|ins)$/.test(b))b=b.replace(/\.[^.]+$/,'');return b;};
const REFL_TAGS=/^\s*(_refln_index_h|_diffrn_refln_index_h|_shelx_hkl_file)\b/im;
function kindOf(name,text){
  const e=extOf(name);
  if(e==='res'||e==='ins')return'ins';
  if(/^\s*_atom_site_fract_x\b/im.test(text))return'cif';
  if(REFL_TAGS.test(text))return'reflcif';
  if(e==='cif')return'cif';
  return'hkl';
}
async function loadFile(list){
  const fs=list&&list.length!==undefined?[...list]:list?[list]:[];if(!fs.length)return;
  const got=[];for(const f of fs){const text=await f.text();got.push({name:f.name,text,kind:kindOf(f.name,text)});}
  const models=got.filter(g=>g.kind==='cif'||g.kind==='ins'),refls=got.filter(g=>g.kind==='hkl'||g.kind==='reflcif');
  const together=models.length>0&&refls.length>0;
  if(models.length){const m=models.find(g=>g.kind==='cif')||models.find(g=>/\.res$/i.test(g.name))||models[0]; // .res before .ins: it holds the current model and the Q peaks
    m.hasRefl=m.kind==='cif'&&REFL_TAGS.test(m.text);
    if(!together&&PAIR.refl&&(m.hasRefl||(PAIR.refl.used&&baseOf(PAIR.refl.name)!==baseOf(m.name))))PAIR.refl=null; // an old reflection file is reused only when it fits
    PAIR.model=m;}
  if(refls.length){const r=refls.find(g=>PAIR.model&&baseOf(g.name)===baseOf(PAIR.model.name))||refls[0];
    if(!together&&PAIR.model&&PAIR.model.used&&baseOf(PAIR.model.name)!==baseOf(r.name))PAIR.model=null;
    PAIR.refl=r;}
  const M=PAIR.model,R=PAIR.refl;
  if(M&&(R||M.hasRefl)){
    M.used=true;if(R)R.used=true;
    const refl=R?()=>reflFromText(R.text,R.kind):null,label=R?M.name+' + '+R.name:M.name;
    return loadModel(label,M.name,async()=>{
      if(M.kind==='ins')return buildModelSHELX(M.text,refl(),M.name,R.kind==='reflcif');
      const m=buildModel(parseCIF(M.text),refl&&refl());
      if(R)m.notes.push(`reflections from ${R.name} (${R.kind==='reflcif'?'CIF format':'SHELX HKLF 4'})${M.hasRefl?', not from the CIF':''}`);
      return m;});
  }
  const have=M||R;if(!have){$('info').textContent='Unknown files: '+fs.map(f=>f.name).join(', ');return;}
  const want=M?(M.kind==='cif'?'reflection file (.hkl or .fcf): this CIF has no reflections':'.hkl file with the reflections'):'model file (CIF, .res or .ins) with cell, symmetry and atoms';
  $('dzname').textContent=have.name+' – now add the '+(M?'reflections':'model');$('dzname').classList.remove('ph');
  $('info').textContent=`${have.name} read. Add the ${want} (Open file, or drop it anywhere).`;
}
// reflections of a separate file: [h,k,l,F²,σ]
function reflFromText(text,kind){
  if(kind==='reflcif')return readRefl(parseCIF(text));
  const out=parseHKL(text).reflections.map(r=>[r.h,r.k,r.l,r.f2,r.sigma]);
  if(!out.length)throw new Error('No reflections in the .hkl file');return out;
}
async function loadModel(label,first,build){
  $('dzname').textContent=label;$('dzname').classList.remove('ph');fileBase=first.replace(/\.[^.]+$/,'');last=null;vol=null;view.x=view.y=0;$('png').disabled=true;$('cpng').disabled=true;if(window.patReset)patReset();if(window.simReset)simReset();if(window.orientReset)orientReset();if(window.profileReset)profileReset();if(window.infoReset)infoReset();
  try{
    $('info').textContent='Reading '+label+' ...';
    model=await build();modelLabel=label;
    await setupModel(false);
  }catch(err){$('info').textContent='Error: '+err.message;}
}
// first three non-H atoms that are not on one line (all atoms if there are fewer)
function defaultPlane(){
  const L=model.atoms.filter(a=>a.el!=='H').map(a=>a.lab),A=L.length>=3?L:model.atoms.map(a=>a.lab),n=Math.min(A.length,12);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){try{planePoints(model,[A[i],A[j],A[k]]);return[A[i],A[j],A[k]];}catch(_){}}
  return[0,1,2].map(i=>A[Math.min(i,A.length-1)]);
}
// merge, R values, plane lists, maps. Also after the Q peaks used as atoms have changed (keep = keep the plane and view).
let modelLabel='';
async function setupModel(keep){
  $('info').textContent='Merging and computing structure factors ...';
  await new Promise(r=>setTimeout(r));
  prep=prepare(model);
  const noAt=!model.atoms.length,old=['a1','a2','a3'].map(id=>$(id).value);
  $('info').textContent=`${modelLabel}: ${prep.U.length} unique reflections, dmin = ${Math.min(...prep.U.map(u=>u.d)).toFixed(2)} Å (cell, space group, composition and R values: Structure card)`+
    (prep.nOmit?`\n${prep.nOmit} reflection${prep.nOmit>1?'s':''} left out by OMIT`:'')+(model.notes||[]).map(n=>'\n'+n).join('')+(window.qReport?qReport(model):'');
  const opt=l=>`<option>${l}</option>`,qs=model.qpeaks||[]; // Q peaks can define the plane too
  for(const id of['a1','a2','a3'])$(id).innerHTML=model.atoms.map(a=>opt(a.lab)).join('')+(qs.length?`<optgroup label="Q peaks">${qs.map(q=>opt(q.lab)).join('')}</optgroup>`:'');
  if(window.qCardUpdate)qCardUpdate();
  baseInfo=$('info').textContent;if(window.infoUpdate)infoUpdate();
  $('tabFourier').disabled=noAt;
  if(keep){if(window.patReset)patReset();if(window.simReset)simReset();if(window.profileReset)profileReset();}
  if(noAt){ // a .ins before the structure solution: no phases, only the Patterson map
    vol=null;last=null;
    $('info').textContent=baseInfo+'\nNo atoms: no Fourier map (no phases). The Patterson map works (Patterson tab), Fc² and vectors stay empty.';
    setResLimit();if(window.patReady)patReady();document.querySelector('.tab[data-tab=patterson]').click();return;}
  const all=[...model.atoms.map(a=>a.lab),...qs.map(q=>q.lab)];
  if(keep&&old.every(l=>all.includes(l))&&new Set(old).size===3)old.forEach((l,i)=>{$('a'+(i+1)).value=l;});
  else{if(window.orientReset)orientReset();defaultPlane().forEach((l,i)=>{$('a'+(i+1)).value=l;});} // default plane: the first three non-H atoms that span a plane
  goodLabs=[];planeMsg='';
  $('info').textContent+='\nComputing 3D density ...';await new Promise(r=>setTimeout(r));
  if(window.simReady)simReady();setResLimit();computeVolume();render();if(window.patReady)patReady();
}
// phones and tablets: iOS and Android know no file types for .cif/.res/.ins/.hkl/.fcf and grey such files out in the picker
// when 'accept' lists them, so there the filter is dropped (the kind is recognised from name and content anyway)
if(matchMedia('(pointer:coarse)').matches||/iPhone|iPad|iPod|Android/i.test(navigator.userAgent)||(navigator.platform==='MacIntel'&&navigator.maxTouchPoints>1))$('file').removeAttribute('accept');
$('file').addEventListener('change',e=>{loadFile(e.target.files);e.target.value='';});
// the whole window is the drop target (a counter, because dragenter/dragleave also fire for child elements)
const veil=$('dropveil'),hasFiles=e=>e.dataTransfer&&[...e.dataTransfer.types].includes('Files');let dragN=0;
window.addEventListener('dragenter',e=>{if(!hasFiles(e))return;e.preventDefault();dragN++;veil.hidden=false;});
window.addEventListener('dragover',e=>{if(hasFiles(e))e.preventDefault();});
window.addEventListener('dragleave',e=>{if(!hasFiles(e))return;dragN=Math.max(0,dragN-1);if(!dragN)veil.hidden=true;});
window.addEventListener('drop',e=>{if(!hasFiles(e))return;e.preventDefault();dragN=0;veil.hidden=true;loadFile(e.dataTransfer.files);});
// slider read-outs
let dFloor=0; // d-spacing of the highest-resolution reflection of the data
function syncOut(){document.querySelectorAll('input[type=range]').forEach(r=>{const o=$(r.id+'Out');if(!o)return;
  if(r.dataset.dmin&&dFloor>0){o.textContent=+r.value<=+r.min+1e-9?`all data (d ≥ ${dFloor.toFixed(2)} Å)`:(+r.value).toFixed(2)+' Å';return;} // the left end of the resolution sliders is the data limit
  o.textContent=(+r.value).toFixed((r.step.split('.')[1]||'').length)+(r.dataset.u||'');});}
// resolution sliders: the left end is 'all data' (the d_min of the data), so every position has an effect
function setResLimit(){
  dFloor=Math.min(...prep.U.map(u=>u.d));const lo=Math.max(0,Math.floor(dFloor/0.05+1e-9)*0.05);
  for(const id of['dmin','pdmin']){const s=$(id);s.min=lo.toFixed(2);s.max=Math.max(2,lo+0.5).toFixed(2);s.value=lo.toFixed(2);}
  syncOut();
}
document.querySelectorAll('input[type=range]').forEach(r=>r.addEventListener('input',syncOut));syncOut();
$('type').addEventListener('change',()=>{$('cstep').value=$('type').value==='diff'?0.05:0.5;syncOut();});
// ---- live view: 3D density once per file / resolution limit, sections are cut out instantly ----
let goodLabs=[],planeMsg='',offc=null,vol=null,pending=false,dTimer=null,drag=false,quick=false,qt=null;const view={x:0,y:0};
function computeVolume(){vol=density3D(model,volTerms(model,window.simPrep?simPrep(prep):prep,+$('dmin').value||0));if(window.profileInvalidate)profileInvalidate();}
function render(){
  if(!vol)return;
  try{
    fitCanvas(cv);
    const fast=drag||quick,ext=4/(+$('zoom').value||1),E=mapExt(cv,ext),step=Math.max(+$('gstep').value,2*(4/(+$('zoom').value||1))/((fast?121:241)-1)),cs=+$('cstep').value,type=$('type').value,F=f000(model);
    let lab3=['a1','a2','a3'].map(i=>$(i).value),fr;const mkFrame=l=>window.orientFrame?orientFrame(model,l,+$('off').value||0):planeFrame(model,l,+$('off').value||0); // orientFrame: plane through the atoms, optionally turned (orient.js)
    try{fr=mkFrame(lab3);if(lab3.join()!==goodLabs.join())planeMsg='';goodLabs=lab3;}
    catch(err){ // three atoms that give no plane: the lists go back to the last plane, which stays
      if(!(err instanceof PlaneError)||!goodLabs.length||goodLabs.join()===lab3.join())throw err;
      planeMsg=`Plane not changed: ${err.message}. Choose another atom.`;lab3=goodLabs;lab3.forEach((l,i)=>{$('a'+(i+1)).value=l;});fr=mkFrame(lab3);}
    fr.o=fr.o.map((v,i)=>v+view.x*fr.e1[i]+view.y*fr.e2[i]); // pan: shifts the centre of the section within its plane
    const mp=samplePlane(model,vol,fr,E,step,type,type.endsWith('_abs')?F.v/model.V:0,fast);
    qOver=model.qpeaks&&model.qpeaks.length&&$('showQ').checked?overlay({M:model.M,Mi:model.Mi,ops:model.ops,atoms:model.qpeaks.map(q=>Object.assign({q:true},q))},fr,Math.max(...E),+$('slab').value||0.4):null; // Q peaks of a .res
    last=[mp,cs,ext,overlay(model,fr,Math.max(...E),Math.max(+$('slab').value||0.4,window.simGhosts&&simGhosts()?1.2:0)),type,fr];$('png').disabled=false;$('cpng').disabled=false;
    if(window.profileUpdate)profileUpdate();
    $('info').textContent=baseInfo+'\n'+draw(...last)+(type.endsWith('_abs')?`\nF000 = ${F.v.toFixed(1)} e (${F.src}) -> +${(F.v/model.V).toFixed(3)} e/Å³ added`:'')+(window.simInfo?simInfo():'')+(window.orientInfo?orientInfo():'')+(planeMsg?'\n'+planeMsg:'')+(window.profileInfo?profileInfo():'');
  }catch(err){$('info').textContent='Error: '+err.message;}
}
const live=()=>{if(!pending){pending=true;requestAnimationFrame(()=>{pending=false;render();});}};
// atoms in the map: 'none', 'slab' (atoms and bonds within the atom slab) or 'mol' (slab + the bonded molecule, orient.js)
window.atomMode=()=>(document.querySelector('input[name=atmode]:checked')||{value:'slab'}).value;
// colour scale of the blue/red shading: auto = max |ρ| of the section; fixed = a value per map type (log slider 0.01 … 100 e/Å³),
// kept across files, so maps of different refinement stages are coloured alike
const CS={fix:{}},csFromPos=p=>10**(-2+4*p/1000),csToPos=v=>Math.round(Math.min(1000,Math.max(0,(Math.log10(v)+2)*250)));
const csFmt=v=>v>=10?v.toFixed(1):v>=0.1?v.toFixed(2):v.toFixed(3);
function csSync(vm,auto){$('csat').value=csToPos(vm);$('csatVal').textContent=(auto?'auto · ':'')+csFmt(vm)+' e/Å³';}
$('csat').addEventListener('input',()=>{$('csAuto').checked=false;CS.fix[$('type').value]=csFromPos(+$('csat').value);live();}); // moving the slider fixes the scale
$('csAuto').addEventListener('change',()=>{if(!$('csAuto').checked&&last)CS.fix[$('type').value]=CS.last||1;live();});
const csEnable=()=>{const col=$('cm1').checked;$('csat').disabled=!col;$('csAuto').disabled=!col;$('csatBox').style.opacity=col?'':'.5';};
['cm0','cm1'].forEach(id=>$(id).addEventListener('change',csEnable));csEnable();
['a1','a2','a3','off','slab','zoom','gstep','cstep','type','am0','am1','am2','showQ','showLegend','cm0','cm1'].forEach(id=>['input','change'].forEach(e=>$(id).addEventListener(e,live)));
$('dmin').addEventListener('input',()=>{clearTimeout(dTimer);dTimer=setTimeout(()=>{if(!model||!model.atoms.length)return;computeVolume();render();},150);});
function draw(mp,cs,ext,atoms,type){
  const css=getComputedStyle(document.documentElement),fg=css.getPropertyValue('--fg'),bg=css.getPropertyValue('--bg'),mut=css.getPropertyValue('--mut');
  const W=cv.width,H=cv.height,S=Math.min(W,H)/(2*ext),ux=u=>W/2+u*S,vy=v=>H/2-v*S,sx=i=>ux(-mp.eu+i*mp.gs),sy=j=>vy(-mp.ev+j*mp.gs); // S: px per Å, same along u and v
  ctx.fillStyle=bg;ctx.fillRect(0,0,W,H);
  let mn=1e9,mx=-1e9;for(const x of mp.g){if(x<mn)mn=x;if(x>mx)mx=x;}
  const col=document.querySelector('input[name=cmode]:checked').value==='col',vAuto=Math.max(Math.abs(mn),Math.abs(mx))||1,csAuto=$('csAuto').checked;
  CS.last=vAuto;if(!csAuto&&!(CS.fix[type]>0))CS.fix[type]=vAuto; // first fixed value of a map type: the current maximum
  const vm=csAuto?vAuto:CS.fix[type];csSync(vm,csAuto);
  if(col){ // shaded density: blue = positive, red = negative, background colour = zero
    const n=mp.nu,nv=mp.nv;if(!offc||offc.width!==n||offc.height!==nv){offc=document.createElement('canvas');offc.width=n;offc.height=nv;}const off=offc,o=off.getContext('2d'),im=o.createImageData(n,nv),b=hexRGB(bg);
    for(let j=0;j<nv;j++)for(let i=0;i<n;i++){const t=mp.g[j*n+i]/vm,c=t>=0?[47,109,246]:[224,59,59],a=Math.min(1,Math.abs(t))**0.7,p=((nv-1-j)*n+i)*4;
      for(let k=0;k<3;k++)im.data[p+k]=b[k]+(c[k]-b[k])*a;im.data[p+3]=255;}
    o.putImageData(im,0,0);ctx.imageSmoothingEnabled=true;const q=mp.gs/2;ctx.drawImage(off,0,0,n,nv,ux(-mp.eu-q),vy(mp.ev+q),n*mp.gs*S,nv*mp.gs*S);
  }
  const k0=Math.max(Math.ceil(mn/cs),-40),k1=Math.min(Math.floor(mx/cs),40);
  ctx.strokeStyle=fg;ctx.lineWidth=1.3;ctx.globalAlpha=col?0.6:1;
  const segs=contourAll(mp.g,mp.nu,cs,k0,k1,mp.nv);
  [[0,[]],[1,[6,4]],[2,[1.5,3.5]]].forEach(([t,dash])=>{const S=segs[t];if(!S.n)return;ctx.setLineDash(dash);ctx.beginPath();
    for(let q=0;q<S.n;q+=4){ctx.moveTo(sx(S.a[q]),sy(S.a[q+1]));ctx.lineTo(sx(S.a[q+2]),sy(S.a[q+3]));}ctx.stroke();});
  ctx.globalAlpha=1;ctx.setLineDash([]);ctx.font='13px system-ui';ctx.textAlign='center';ctx.strokeStyle=mut;ctx.lineWidth=2.5;
  const sl=+$('slab').value||0.4,miss=window.simMissing||(()=>false),at0=atomMode()!=='none'?atoms.filter(a=>miss(a.lab)||Math.abs(a.dz)<sl):[],at2=at0.filter(a=>!miss(a.lab));
  if(window.orientDraw)orientDraw(ux,vy,fg,bg,mut); // molecule skeleton, picked atoms, pivot
  if(window.profileDraw)profileDraw(ux,vy,fg,bg,mut); // profile line
  for(let i=0;i<at2.length;i++)for(let j=i+1;j<at2.length;j++){const p=at2[i],q=at2[j];
    if(bondOK(p,q)&&Math.hypot(p.c[0]-q.c[0],p.c[1]-q.c[1],p.c[2]-q.c[2])<(RAD[p.el]||1.4)+(RAD[q.el]||1.4)+0.4){ctx.beginPath();ctx.moveTo(ux(p.u),vy(p.v));ctx.lineTo(ux(q.u),vy(q.v));ctx.stroke();}}
  if(qOver){ctx.save();ctx.strokeStyle=mut;ctx.fillStyle=mut;ctx.font='11px system-ui';ctx.lineWidth=1; // Q peaks: dashed line to atoms within 1.6 A, cross, name
    for(const q of qOver){ctx.setLineDash([2,3]);for(const a of at2)if(Math.hypot(a.c[0]-q.c[0],a.c[1]-q.c[1],a.c[2]-q.c[2])<1.6){ctx.beginPath();ctx.moveTo(ux(q.u),vy(q.v));ctx.lineTo(ux(a.u),vy(a.v));ctx.stroke();}
      ctx.setLineDash([]);ctx.lineWidth=2;const X=ux(q.u),Y=vy(q.v);ctx.beginPath();ctx.moveTo(X-5,Y-5);ctx.lineTo(X+5,Y+5);ctx.moveTo(X-5,Y+5);ctx.lineTo(X+5,Y-5);ctx.stroke();ctx.lineWidth=1;
      ctx.fillText(q.lab,X,Y+16);}
    ctx.restore();ctx.font='13px system-ui';ctx.textAlign='center';}
  for(const a of at2){ctx.fillStyle=ATOM_COLOR[a.el]||'#a050c0';ctx.beginPath();ctx.arc(ux(a.u),vy(a.v),6,0,7);ctx.fill();
    ctx.strokeStyle=bg;ctx.lineWidth=1.5;ctx.stroke();ctx.fillStyle=fg;ctx.fillText(a.el,ux(a.u),vy(a.v)-10);}
  if(window.simGhosts&&simGhosts()){ctx.save();ctx.setLineDash([3,3]);ctx.lineWidth=1.5;ctx.strokeStyle=mut;ctx.fillStyle=mut; // atoms that are not in the model yet
    for(const a of at0)if(miss(a.lab)){const o=Math.abs(a.dz)>=sl;ctx.globalAlpha=o?.6:1;ctx.beginPath();ctx.arc(ux(a.u),vy(a.v),7,0,7);ctx.stroke(); // paler and with its height when it lies beside the plane
      ctx.fillText(a.el+(o?` ${a.dz>0?'+':'−'}${Math.abs(a.dz).toFixed(1)} Å`:''),ux(a.u),vy(a.v)-12);}ctx.restore();}
  ctx.strokeStyle=fg;
  const L=S;ctx.strokeStyle=fg;ctx.fillStyle=fg;ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,H-24);ctx.lineTo(20+L,H-24);ctx.stroke();
  ctx.textAlign='left';ctx.fillText('1 Å',20,H-32);
  if($('showLegend').checked){ // legend box, bottom right
    const bx=W-292,by=H-80,bw=276,bh=64;ctx.globalAlpha=.9;ctx.fillStyle=bg;ctx.fillRect(bx,by,bw,bh);ctx.globalAlpha=1;
    ctx.strokeStyle=mut;ctx.lineWidth=1;ctx.strokeRect(bx,by,bw,bh);ctx.font='12px system-ui';ctx.textAlign='left';ctx.fillStyle=fg;ctx.lineWidth=1.3;
    let x=bx+10;for(const[d,t,w]of[[[],'positive',85],[[6,4],'negative',90],[[1.5,3.5],'zero',0]]){
      ctx.strokeStyle=fg;ctx.setLineDash(d);ctx.beginPath();ctx.moveTo(x,by+16);ctx.lineTo(x+22,by+16);ctx.stroke();ctx.setLineDash([]);ctx.fillText(t,x+27,by+20);x+=w;}
    if(col){const g=ctx.createLinearGradient(bx+10,0,bx+150,0),b=hexRGB(bg);
      for(let k=0;k<=8;k++){const t=k/4-1,c=t>=0?[47,109,246]:[224,59,59],a=Math.abs(t)**0.7;g.addColorStop(k/8,`rgb(${[0,1,2].map(i=>Math.round(b[i]+(c[i]-b[i])*a)).join()})`);}
      ctx.fillStyle=g;ctx.fillRect(bx+10,by+28,140,10);ctx.strokeStyle=mut;ctx.strokeRect(bx+10,by+28,140,10);
      ctx.fillStyle=fg;ctx.textAlign='left';ctx.fillText('−'+vm.toFixed(2),bx+10,by+54);ctx.textAlign='center';ctx.fillText('0',bx+80,by+54);ctx.textAlign='right';ctx.fillText('+'+vm.toFixed(2),bx+150,by+54);ctx.textAlign='left';
      ctx.fillStyle=mut;ctx.fillText(csAuto?'auto scale':'fixed scale',bx+160,by+54);}
    ctx.fillStyle=fg;ctx.fillText(`step ${cs} e/Å³`,col?bx+160:bx+10,col?by+37:by+42);
  }
  return `map range ${mn.toFixed(2)} … ${mx.toFixed(2)} e/Å³, contour step ${cs} (solid +, dashed −, dotted 0)`+(col?`, colour scale ±${csFmt(vm)} e/Å³ (${csAuto?'auto':'fixed'})`:'');
}

// PNG export of the canvas as displayed
$('png').addEventListener('click',()=>{if(!last)return;
  cv.toBlob(b=>{const a=document.createElement('a');a.href=URL.createObjectURL(b);a.download=`${fileBase}_${last[4]}.png`;
    document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),1000);},'image/png');});

// Copy the canvas as PNG to the clipboard (shared with the Patterson tab)
window.copyCanvasPNG=async(canvas,btn)=>{
  const t0=btn.dataset.label||(btn.dataset.label=btn.textContent);
  const flash=m=>{btn.textContent=m;clearTimeout(btn._t);btn._t=setTimeout(()=>{btn.textContent=t0;},1600);};
  if(!navigator.clipboard||!window.ClipboardItem){flash('Not supported');return;}
  try{
    const blob=new Promise((res,rej)=>canvas.toBlob(b=>b?res(b):rej(new Error('toBlob failed')),'image/png'));
    await navigator.clipboard.write([new ClipboardItem({'image/png':blob})]);
    flash('Copied \u2713');
  }catch(e){console.error(e);flash('Copy failed');}
};
$('cpng').addEventListener('click',()=>{if(last)copyCanvasPNG(cv,$('cpng'));});

// ---- pan (drag), zoom (wheel, around the pointer), reset (double-click) ----
['a1','a2','a3'].forEach(id=>$(id).addEventListener('change',()=>{view.x=view.y=0;}));
let pt=null;
cv.addEventListener('pointerdown',e=>{if(!vol||e.button>0||e.metaKey||e.ctrlKey||e.altKey||e.shiftKey)return; // Cmd/Ctrl/Alt + drag turns the section (orient.js), Shift + drag draws a profile line (profile.js)
  pt={clientX:e.clientX,clientY:e.clientY};drag=true;cv.classList.add('drag');try{cv.setPointerCapture(e.pointerId);}catch(_){}});
cv.addEventListener('pointermove',e=>{if(!pt)return;const r=cv.getBoundingClientRect();if(!r.width)return;const ext=4/(+$('zoom').value||1),a=evUV(cv,pt,ext),b=evUV(cv,e,ext);
  view.x-=b.u-a.u;view.y-=b.v-a.v;pt={clientX:e.clientX,clientY:e.clientY};live();});
const endDrag=()=>{if(!pt)return;pt=null;drag=false;cv.classList.remove('drag');live();};
cv.addEventListener('pointerup',endDrag);cv.addEventListener('pointercancel',endDrag);
cv.addEventListener('wheel',e=>{if(!vol)return;e.preventDefault();const r=cv.getBoundingClientRect();if(!r.width)return;
  const z=$('zoom'),z0=+z.value;z.value=Math.min(+z.max,Math.max(+z.min,z0*Math.exp(-e.deltaY*0.0015)));const z1=+z.value,e0=4/z0,e1=4/z1; // z1 as rounded by the slider
  const a=evUV(cv,e,e0),b=evUV(cv,e,e1); // the point under the pointer stays where it is
  view.x+=a.u-b.u;view.y+=a.v-b.v;z.value=z1;syncOut();live();},{passive:false});
cv.addEventListener('dblclick',()=>{view.x=view.y=0;$('zoom').value=1;syncOut();live();});

// while a slider or the wheel is moving: cheap preview (coarser grid, trilinear), full quality 150 ms after the last change
const quickMode=()=>{quick=true;clearTimeout(qt);qt=setTimeout(()=>{quick=false;live();},150);};
['off','slab','zoom','gstep'].forEach(id=>$(id).addEventListener('input',quickMode));
cv.addEventListener('wheel',quickMode,{passive:true});
// the canvas follows the shape of its box (window size, full screen, profile strip): new drawing buffer, redraw
if(typeof ResizeObserver==='function')new ResizeObserver(()=>{if(fitCanvas(cv))live();}).observe(cv);
