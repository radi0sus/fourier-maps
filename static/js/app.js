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
// atoms offered for the plane: no H / D (all atoms only when there are fewer than three others)
const planeAtoms=m=>{const h=m.atoms.filter(a=>a.el!=='H'&&a.el!=='D');return h.length>=3?h:m.atoms;};
// each list greys out the atoms that give no plane with the two atoms chosen in the other lists (on a line, or the
// same place), so the reason is seen before choosing; the note under the lists says which ones and why
let planeOptKey='';
function markPlaneOptions(){
  const L=['a1','a2','a3'].map(id=>$(id).value),key=L.join('|');if(key===planeOptKey)return;planeOptKey=key;
  const bad=new Set();
  ['a1','a2','a3'].forEach((id,k)=>{for(const o of $(id).options){const T=L.slice();T[k]=o.value;let ok=true;
    if(o.value!==L[k])try{planePoints(model,T);}catch(e){ok=!(e instanceof PlaneError);}
    o.disabled=!ok;if(!ok)bad.add(o.value);}});
  const n=$('planeNote');if(n){n.textContent=bad.size?`Greyed out: ${[...bad].slice(0,8).join(', ')}${bad.size>8?' …':''} (on one line with the other two atoms). To use ${bad.size>1?'them':'it'}, change one of the other atoms first.`:'';n.hidden=!bad.size;}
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
  const heavy=planeAtoms(model);
  for(const id of['a1','a2','a3'])$(id).innerHTML=heavy.map(a=>opt(a.lab)).join('')+(qs.length?`<optgroup label="Q peaks">${qs.map(q=>opt(q.lab)).join('')}</optgroup>`:'');
  if(window.qCardUpdate)qCardUpdate();
  baseInfo=$('info').textContent;if(window.infoUpdate)infoUpdate();
  $('tabFourier').disabled=noAt;
  if(keep){if(window.patReset)patReset();if(window.simReset)simReset();if(window.profileReset)profileReset();}
  if(noAt){ // a .ins before the structure solution: no phases, only the Patterson map
    vol=null;last=null;
    $('info').textContent=baseInfo+'\nNo atoms: no Fourier map (no phases). The Patterson map works (Patterson tab), Fc² and vectors stay empty.';
    setResLimit();if(window.patReady)patReady();document.querySelector('.tab[data-tab=patterson]').click();return;}
  const all=[...heavy.map(a=>a.lab),...qs.map(q=>q.lab)];
  if(keep&&old.every(l=>all.includes(l))&&new Set(old).size===3)old.forEach((l,i)=>{$('a'+(i+1)).value=l;});
  else{if(window.orientReset)orientReset();defaultPlane().forEach((l,i)=>{$('a'+(i+1)).value=l;});} // default plane: the first three non-H atoms that span a plane
  goodLabs=[];planeMsg='';planeOptKey='';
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
// ---- live view: 3D density once per file / resolution limit, sections are cut out instantly ----
let SC={vol:null,key:'',pair:null},goodLabs=[],planeMsg='',offc=null,vol=null,pending=false,dTimer=null,drag=false,quick=false,qt=null;const view={x:0,y:0};
function computeVolume(){vol=density3D(model,volTerms(model,window.simPrep?simPrep(prep):prep,+$('dmin').value||0));if(window.profileInvalidate)profileInvalidate();}
function render(){
  if(!vol)return;
  try{
    fitCanvas(cv);
    const fast=drag||quick,ext=4/(+$('zoom').value||1),E=mapExt(cv,ext),step=Math.max(+$('gstep').value,2*(4/(+$('zoom').value||1))/((fast?121:241)-1)),cs=+$('cstep').value,showD=$('showDiff').checked,showB=$('showFo').checked,btype=$('type').value,absB=showB&&btype.endsWith('_abs'),F=f000(model);
    let lab3=['a1','a2','a3'].map(i=>$(i).value),fr;const mkFrame=l=>window.orientFrame?orientFrame(model,l,+$('off').value||0):planeFrame(model,l,+$('off').value||0); // orientFrame: plane through the atoms, optionally turned (orient.js)
    try{fr=mkFrame(lab3);if(lab3.join()!==goodLabs.join())planeMsg='';goodLabs=lab3;}
    catch(err){ // three atoms that give no plane: the lists go back to the last plane, which stays
      if(!(err instanceof PlaneError)||!goodLabs.length||goodLabs.join()===lab3.join())throw err;
      planeMsg=`Plane not changed: ${err.message}. Choose another atom.`;lab3=goodLabs;lab3.forEach((l,i)=>{$('a'+(i+1)).value=l;});fr=mkFrame(lab3);}
    markPlaneOptions();
    fr.o=fr.o.map((v,i)=>v+view.x*fr.e1[i]+view.y*fr.e2[i]); // pan: shifts the centre of the section within its plane
    // the interpolated section (Fo and Fc) is kept while plane, view and 3D grid stay the same: contour steps, colours,
    // map choice and the colour scale then only redraw
    const sKey=[...fr.o,...fr.e1,...fr.e2].map(x=>x.toFixed(6)).join()+'|'+E.join()+'|'+step+'|'+fast;
    if(SC.vol!==vol||SC.key!==sKey)SC={vol,key:sKey,pair:(showD||showB)?samplePair(model,vol,fr,E,step,fast):null};
    if(!SC.pair&&(showD||showB))SC.pair=samplePair(model,vol,fr,E,step,fast);
    const maps={d:showD?mapFromPair(SC.pair,'diff'):null,b:showB?mapFromPair(SC.pair,btype,absB?F.v/model.V:0):null,btype};
    const type=[showD?'diff':'',showB?btype:''].filter(Boolean).join('+')||'atoms';
    qOver=model.qpeaks&&model.qpeaks.length&&$('showQ').checked?overlay({M:model.M,Mi:model.Mi,ops:model.ops,atoms:model.qpeaks.map(q=>Object.assign({q:true},q))},fr,Math.max(...E),+$('slab').value||0.4):null; // Q peaks of a .res
    last=[maps,cs,ext,overlay(model,fr,Math.max(...E),Math.max(+$('slab').value||0.4,window.simGhosts&&simGhosts()?1.2:0)),type,fr];$('png').disabled=false;$('cpng').disabled=false;
    if(window.profileUpdate)profileUpdate();
    $('info').textContent=baseInfo+'\n'+draw(...last)+(absB?`\nF000 = ${F.v.toFixed(1)} e (${F.src}) -> +${(F.v/model.V).toFixed(3)} e/Å³ added`:'')+(window.simInfo?simInfo():'')+(window.orientInfo?orientInfo():'')+(planeMsg?'\n'+planeMsg:'')+(window.profileInfo?profileInfo():'');
  }catch(err){$('info').textContent='Error: '+err.message;}
}
const live=()=>{if(!pending){pending=true;requestAnimationFrame(()=>{pending=false;render();});}};
// atoms in the map: 'none', 'slab' (atoms and bonds within the atom slab) or 'mol' (slab + the bonded molecule, orient.js)
window.atomMode=()=>(document.querySelector('input[name=atmode]:checked')||{value:'slab'}).value;
// Map colours: Fo − Fc green (+) and red (−), the optional density map (Fo, 2Fo − Fc, Fc ...) blue; all three can be changed.
// The colours come from the CSS variables --map-pos, --map-neg and --map-fo (light and dark theme).
// Display (View card): 'lines' = coloured contour lines, 'shade' = lines + shaded density, 'bw' = black / white for print.
// The shading belongs to the difference map, or to the blue map when the difference map is off; it saturates at the
// colour scale Colour scale ±: auto (strongest point of the section) or a fixed value.
const BNAME={fo:'Fo','2fofc':'2Fo−Fc',fc:'Fc',fo_abs:'Fo (abs.)',fc_abs:'Fc (abs.)'};
// map colours (View card): pickers set --map-pos / --map-neg / --map-fo on <html>, which overrides both themes;
// Default removes them again. Kept in localStorage, so a page reload keeps them.
const MC={colPos:'--map-pos',colNeg:'--map-neg',colMap:'--map-fo'},root=document.documentElement;
const toHex=c=>{c=c.trim();if(/^#[0-9a-f]{6}$/i.test(c))return c;if(/^#[0-9a-f]{3}$/i.test(c))return'#'+[...c.slice(1)].map(x=>x+x).join('');return'#000000';};
const mcSync=()=>{const st=getComputedStyle(root);for(const[id,v]of Object.entries(MC))$(id).value=toHex(st.getPropertyValue(v));};
const mcRedraw=()=>{live();if(window.profileUpdate)profileUpdate();const p=$('ppos');if(p)p.dispatchEvent(new Event('input'));}; // Patterson redraws through its own handler
const mcSave=()=>{try{const o={};for(const v of Object.values(MC)){const x=root.style.getPropertyValue(v);if(x)o[v]=x;}localStorage.setItem('mapColours',JSON.stringify(o));}catch(_){}};
try{const o=JSON.parse(localStorage.getItem('mapColours')||'{}');for(const[k,v]of Object.entries(o))if(Object.values(MC).includes(k)&&/^#[0-9a-f]{6}$/i.test(v))root.style.setProperty(k,v);}catch(_){}
for(const[id,v]of Object.entries(MC))$(id).addEventListener('input',()=>{root.style.setProperty(v,$(id).value);mcSave();mcRedraw();});
$('colReset').addEventListener('click',()=>{for(const v of Object.values(MC))root.style.removeProperty(v);try{localStorage.removeItem('mapColours');}catch(_){}mcSync();mcRedraw();});
mcSync();{const mq=matchMedia('(prefers-color-scheme: dark)');if(mq.addEventListener)mq.addEventListener('change',mcSync);}
// opacity of Fo − Fc + and −: with Link on, moving one slider moves the other by the same amount
{let prev={opPos:100,opNeg:100};for(const[id,ot]of[['opPos','opNeg'],['opNeg','opPos']])$(id).addEventListener('input',()=>{
  if($('opLink').checked){const d=+$(id).value-prev[id];$(ot).value=Math.min(100,Math.max(0,+$(ot).value+d));}
  prev={opPos:+$('opPos').value,opNeg:+$('opNeg').value};syncOut();},true);}
{const fadeEnable=()=>{const on=atomMode()!=='none';$('fade').disabled=!on;$('fadeBox').style.opacity=on?'':'.5';};
  ['am0','am1','am2'].forEach(id=>$(id).addEventListener('change',fadeEnable));setTimeout(fadeEnable);}
window.absMap=()=>$('showFo').checked&&$('type').value.endsWith('_abs'); // absolute density (with F000) only when such a density map is shown
// colour scale of the shading: auto = max |ρ| of the section; fixed = a value per shaded map ('diff' or 'blue'),
// log slider 0.01 … 100 e/Å³, kept across files, so maps of different refinement stages are coloured alike
const CS={fix:{},last:1},csFromPos=p=>10**(-2+4*p/1000),csToPos=v=>Math.round(Math.min(1000,Math.max(0,(Math.log10(v)+2)*250)));
const csFmt=v=>v>=10?v.toFixed(1):v>=0.1?v.toFixed(2):v.toFixed(3),csKey=()=>$('showDiff').checked?'diff':'blue';
function csSync(vm,auto){$('csat').value=csToPos(vm);$('csatVal').textContent=(auto?'auto · ':'')+csFmt(vm)+' e/Å³';}
$('csat').addEventListener('input',()=>{$('csAuto').checked=false;CS.fix[csKey()]=csFromPos(+$('csat').value);live();}); // moving the slider fixes the scale
$('csAuto').addEventListener('change',()=>{if(!$('csAuto').checked)CS.fix[csKey()]=CS.last||1;live();});
const csEnable=()=>{const on=mapMode()==='shade';$('csat').disabled=!on;$('csAuto').disabled=!on;$('csatBox').style.opacity=on?'':'.5';};
['cm0','cm1','cm2'].forEach(id=>$(id).addEventListener('change',csEnable));
window.mapMode=()=>(document.querySelector('input[name=cmode]:checked')||{value:'shade'}).value;csEnable();
['a1','a2','a3','off','slab','zoom','gstep','cstep','fstep','opPos','opNeg','opMap','fade','type','showDiff','showFo','am0','am1','am2','showQ','showLegend','cm0','cm1','cm2'].forEach(id=>['input','change'].forEach(e=>$(id).addEventListener(e,live)));
$('dmin').addEventListener('input',()=>{clearTimeout(dTimer);dTimer=setTimeout(()=>{if(!model||!model.atoms.length)return;computeVolume();render();},150);});
const mapRange=mp=>{let mn=1e9,mx=-1e9;for(const x of mp.g){if(x<mn)mn=x;if(x>mx)mx=x;}return[mn,mx];};
// fade mask: blends the map towards the background away from the atoms shown (Atoms: In slab or Molecule).
// Distance in 3D from each point of the section to the nearest of these atoms, on a coarse grid (every 4th map
// point; the mask is smooth, the canvas scales it up). Full map within R0, faded by 'fade' beyond R1.
const FADE_R0=1.6,FADE_R1=2.4;let fadeC=null,fadeKey='',fadeS=null,fadePts=[];
// fade factor of something drawn at (u, v, w) in the section frame: 1 near the atoms of the mask, 1 − fade far away
const fadeAt=(u,v,w,fade)=>{let m=FADE_R1*FADE_R1;for(const p of fadePts){const d2=(u-p[0])**2+(v-p[1])**2+(w-p[2])**2;if(d2<m)m=d2;}
  const t=Math.min(1,Math.max(0,(Math.sqrt(m)-FADE_R0)/(FADE_R1-FADE_R0)));return 1-fade*t*t*(3-2*t);};
function fadeMask(mp,atoms,fade,bg){
  const mode=atomMode();if(!fade||mode==='none')return null;
  const sl=+$('slab').value||0.4,miss=window.simMissing||(()=>false),fr=last&&last[5];if(!fr)return null;
  let pts; // [u, v, w] of the atoms in the section frame
  if(mode==='mol'&&window.molAtoms){const M=molAtoms()||[];pts=M.map(a=>{const d=[0,1,2].map(i=>a.c[i]-fr.o[i]);return[dot(d,fr.e1),dot(d,fr.e2),dot(d,fr.n)];});}
  else pts=atoms.filter(a=>miss(a.lab)||Math.abs(a.dz)<sl).map(a=>[a.u,a.v,a.dz]);
  fadePts=pts;pts=pts.filter(p=>Math.abs(p[2])<FADE_R1);
  const k=4,gs=mp.gs*k,nu=Math.ceil((mp.nu-1)/k)+1,nv=Math.ceil((mp.nv-1)/k)+1;
  const key=SC.key+'|'+mode+'|'+sl+'|'+pts.length+'|'+(pts[0]||[]).map(x=>x.toFixed(3)).join();
  if(key!==fadeKey||!fadeS){fadeKey=key;fadeS=new Float32Array(nu*nv); // 0 near atoms … 1 far away
    for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){const u=-mp.eu+i*gs,v=-mp.ev+j*gs;let m=FADE_R1*FADE_R1;
      for(const p of pts){const du=u-p[0];if(du>FADE_R1||du<-FADE_R1)continue;const dv=v-p[1];if(dv>FADE_R1||dv<-FADE_R1)continue;const d2=du*du+dv*dv+p[2]*p[2];if(d2<m)m=d2;}
      const t=Math.min(1,Math.max(0,(Math.sqrt(m)-FADE_R0)/(FADE_R1-FADE_R0)));fadeS[j*nu+i]=t*t*(3-2*t);}}
  if(!fadeC||fadeC.width!==nu||fadeC.height!==nv){fadeC=document.createElement('canvas');fadeC.width=nu;fadeC.height=nv;}
  const o=fadeC.getContext('2d'),im=o.createImageData(nu,nv),b=hexRGB(bg);
  for(let j=0;j<nv;j++)for(let i=0;i<nu;i++){const p=((nv-1-j)*nu+i)*4;im.data[p]=b[0];im.data[p+1]=b[1];im.data[p+2]=b[2];im.data[p+3]=Math.round(255*fade*fadeS[j*nu+i]);}
  o.putImageData(im,0,0);return{c:fadeC,nu,nv,gs};
}
function draw(maps,cs,ext,atoms,type){
  const css=getComputedStyle(document.documentElement),fg=css.getPropertyValue('--fg'),bg=css.getPropertyValue('--bg'),mut=css.getPropertyValue('--mut');
  const cP=css.getPropertyValue('--map-pos').trim()||'#14953a',cN=css.getPropertyValue('--map-neg').trim()||'#d92d2d',cB=css.getPropertyValue('--map-fo').trim()||'#2563eb';
  const W=cv.width,H=cv.height,S=Math.min(W,H)/(2*ext),ux=u=>W/2+u*S,vy=v=>H/2-v*S; // S: px per Å, same along u and v
  ctx.fillStyle=bg;ctx.fillRect(0,0,W,H);
  const mode=mapMode(),bw=mode==='bw',D=maps.d,B=maps.b,fs=+$('fstep').value,opP=(+$('opPos').value)/100,opN=(+$('opNeg').value)/100,opB=(+$('opMap').value)/100,rD=D?mapRange(D):null,rB=B?mapRange(B):null;
  const shadeMp=mode==='shade'?(D||B):null,auto=$('csAuto').checked||CS.fix[D?'diff':'blue']===undefined;
  let vm=0;if(shadeMp){if(auto){const r=D?rD:rB;vm=Math.max(Math.abs(r[0]),Math.abs(r[1]),1e-6);CS.last=vm;}else vm=CS.fix[D?'diff':'blue'];csSync(vm,auto);}
  if(shadeMp){ // shaded density below the lines
    const mp=shadeMp,n=mp.nu,nv=mp.nv;if(!offc||offc.width!==n||offc.height!==nv){offc=document.createElement('canvas');offc.width=n;offc.height=nv;}
    const o=offc.getContext('2d'),im=o.createImageData(n,nv),b=hexRGB(bg),cp=hexRGB(D?cP:cB),cn=hexRGB(cN),oP=D?opP:opB,oN=D?opN:opB; // opacity of the shaded map (+ and − separately for Fo − Fc)
    for(let j=0;j<nv;j++)for(let i=0;i<n;i++){const t=mp.g[j*n+i]/vm,p=((nv-1-j)*n+i)*4,a=((t<0&&!D)?0:Math.min(1,Math.abs(t))**0.7)*(t>=0?oP:oN),c=t>=0?cp:cn;
      for(let k=0;k<3;k++)im.data[p+k]=b[k]+(c[k]-b[k])*a;im.data[p+3]=255;}
    o.putImageData(im,0,0);ctx.imageSmoothingEnabled=true;const q=mp.gs/2;ctx.drawImage(offc,0,0,n,nv,ux(-mp.eu-q),vy(mp.ev+q),n*mp.gs*S,nv*mp.gs*S);
  }
  const lines=(mp,step,k0,k1,specs)=>{ // specs: [buffer (0 = +, 1 = −), colour, dash, width]; the zero level is not drawn
    if(k1<k0)return;const segs=contourAll(mp.g,mp.nu,step,k0,k1,mp.nv),sx=i=>ux(-mp.eu+i*mp.gs),sy=j=>vy(-mp.ev+j*mp.gs);
    for(const[t,c,dash,lw,al]of specs){const Sg=segs[t];if(!Sg.n)continue;if(al!==undefined)ctx.globalAlpha=al;ctx.strokeStyle=c;ctx.lineWidth=lw;ctx.setLineDash(dash);ctx.beginPath();
      for(let q=0;q<Sg.n;q+=4){ctx.moveTo(sx(Sg.a[q]),sy(Sg.a[q+1]));ctx.lineTo(sx(Sg.a[q+2]),sy(Sg.a[q+3]));}ctx.stroke();}};
  if(B){ctx.globalAlpha=opB;lines(B,fs,1,Math.min(Math.floor(rB[1]/fs),60),[[0,bw?mut:cB,[],1.1]]);} // density map first (below), positive levels only
  if(D){const sh=!!shadeMp,f=sh?0.6:1; // over its own green / red shading the difference lines are drawn dark
    lines(D,cs,Math.max(Math.ceil(rD[0]/cs),-40),Math.min(Math.floor(rD[1]/cs),40),[[0,bw||sh?fg:cP,[],sh?1.2:1.4,f*opP],[1,bw||sh?fg:cN,[6,4],sh?1.2:1.4,f*opN]]);}
  const fd=(+$('fade').value)/100,FM=(D||B)?fadeMask(D||B,atoms,fd,bg):null;
  if(FM){const mp=D||B,q=FM.gs/2;ctx.globalAlpha=1;ctx.imageSmoothingEnabled=true; // fade away from the atoms: background painted over the map
    ctx.drawImage(FM.c,0,0,FM.nu,FM.nv,ux(-mp.eu-q),vy(-mp.ev+(FM.nv-1)*FM.gs+q),FM.nu*FM.gs*S,FM.nv*FM.gs*S);}
  ctx.globalAlpha=1;ctx.setLineDash([]);ctx.font='13px system-ui';ctx.textAlign='center';ctx.strokeStyle=mut;ctx.lineWidth=2.5;
  const sl=+$('slab').value||0.4,miss=window.simMissing||(()=>false),at0=atomMode()!=='none'?atoms.filter(a=>miss(a.lab)||Math.abs(a.dz)<sl):[],at2=at0.filter(a=>!miss(a.lab));
  const af=a=>FM?fadeAt(a.u,a.v,a.dz,fd):1; // atoms, bonds, labels and Q peaks of neighbours fade with the map
  if(window.orientDraw)orientDraw(ux,vy,fg,bg,mut); // molecule skeleton, picked atoms, pivot
  if(window.profileDraw)profileDraw(ux,vy,fg,bg,mut); // profile line
  for(let i=0;i<at2.length;i++)for(let j=i+1;j<at2.length;j++){const p=at2[i],q=at2[j];
    if(bondOK(p,q)&&Math.hypot(p.c[0]-q.c[0],p.c[1]-q.c[1],p.c[2]-q.c[2])<(RAD[p.el]||1.4)+(RAD[q.el]||1.4)+0.4){ctx.beginPath();ctx.moveTo(ux(p.u),vy(p.v));ctx.lineTo(ux(q.u),vy(q.v));ctx.globalAlpha=Math.min(af(p),af(q));ctx.stroke();ctx.globalAlpha=1;}}
  if(qOver){ctx.save();ctx.strokeStyle=mut;ctx.fillStyle=mut;ctx.font='11px system-ui';ctx.lineWidth=1; // Q peaks: dashed line to atoms within 1.6 A, cross, name
    for(const q of qOver){ctx.globalAlpha=af(q);ctx.setLineDash([2,3]);for(const a of at2)if(Math.hypot(a.c[0]-q.c[0],a.c[1]-q.c[1],a.c[2]-q.c[2])<1.6){ctx.beginPath();ctx.moveTo(ux(q.u),vy(q.v));ctx.lineTo(ux(a.u),vy(a.v));ctx.stroke();}
      ctx.setLineDash([]);ctx.lineWidth=2;const X=ux(q.u),Y=vy(q.v);ctx.beginPath();ctx.moveTo(X-5,Y-5);ctx.lineTo(X+5,Y+5);ctx.moveTo(X-5,Y+5);ctx.lineTo(X+5,Y-5);ctx.stroke();ctx.lineWidth=1;
      ctx.fillText(q.lab,X,Y+16);}
    ctx.restore();ctx.font='13px system-ui';ctx.textAlign='center';}
  for(const a of at2){ctx.globalAlpha=af(a);ctx.fillStyle=ATOM_COLOR[a.el]||'#a050c0';ctx.beginPath();ctx.arc(ux(a.u),vy(a.v),6,0,7);ctx.fill();
    ctx.strokeStyle=bg;ctx.lineWidth=1.5;ctx.stroke();ctx.fillStyle=fg;ctx.fillText(a.el,ux(a.u),vy(a.v)-10);}ctx.globalAlpha=1;
  if(window.simGhosts&&simGhosts()){ctx.save();ctx.setLineDash([3,3]);ctx.lineWidth=1.5;ctx.strokeStyle=mut;ctx.fillStyle=mut; // atoms that are not in the model yet
    for(const a of at0)if(miss(a.lab)){const o=Math.abs(a.dz)>=sl;ctx.globalAlpha=(o?.6:1)*af(a);ctx.beginPath();ctx.arc(ux(a.u),vy(a.v),7,0,7);ctx.stroke(); // paler and with its height when it lies beside the plane
      ctx.fillText(a.el+(o?` ${a.dz>0?'+':'−'}${Math.abs(a.dz).toFixed(1)} Å`:''),ux(a.u),vy(a.v)-12);}ctx.restore();}
  const L=S;ctx.strokeStyle=fg;ctx.fillStyle=fg;ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,H-24);ctx.lineTo(20+L,H-24);ctx.stroke();
  ctx.textAlign='left';ctx.fillText('1 Å',20,H-32);
  if($('showLegend').checked&&(D||B)){ // legend box, bottom right: line samples, steps, colour bar of the shading
    ctx.font='12px system-ui';const items=[];
    if(D)items.push([bw||shadeMp?fg:cP,[],'Fo−Fc +',1.4],[bw||shadeMp?fg:cN,[6,4],'Fo−Fc −',1.4]);if(B)items.push([bw?mut:cB,[],BNAME[maps.btype]||'density map',1.1]);
    const stepTxt=[D?`Fo−Fc step ${cs}`:'',B?`${BNAME[maps.btype]} step ${fs}`:''].filter(Boolean).join(' · ')+' e/Å³';
    const sg=v=>(v>0?'+':v<0?'−':'')+Math.abs(v).toFixed(2); // lowest and highest value of the section, named as such so it is not read as the colour scale
    const rngTxt='min / max in section: '+[D?`Fo−Fc ${sg(rD[0])} / ${sg(rD[1])}`:'',B?`${BNAME[maps.btype]} ${sg(rB[0])} / ${sg(rB[1])}`:''].filter(Boolean).join(' · ')+' e/Å³';
    const csTxt=`Colour scale (${auto?'auto':'fixed'}), e/Å³`;
    const iw=items.reduce((s,it)=>s+36+ctx.measureText(it[2]).width,0)-8,bw2=Math.max(iw,ctx.measureText(stepTxt).width,ctx.measureText(rngTxt).width,shadeMp?160:0)+20,bh=shadeMp?122:68,bx=W-bw2-16,by=H-bh-16;
    ctx.globalAlpha=.9;ctx.fillStyle=bg;ctx.fillRect(bx,by,bw2,bh);ctx.globalAlpha=1;ctx.strokeStyle=mut;ctx.lineWidth=1;ctx.strokeRect(bx,by,bw2,bh);ctx.textAlign='left';
    let x=bx+10;for(const[c,d,t,lw]of items){ctx.strokeStyle=c;ctx.lineWidth=lw+0.4;ctx.setLineDash(d);ctx.beginPath();ctx.moveTo(x,by+16);ctx.lineTo(x+22,by+16);ctx.stroke();ctx.setLineDash([]);ctx.fillStyle=fg;ctx.fillText(t,x+27,by+20);x+=36+ctx.measureText(t).width;}
    ctx.fillStyle=mut;ctx.fillText(stepTxt,bx+10,by+40);ctx.fillText(rngTxt,bx+10,by+58);
    if(shadeMp){const g=ctx.createLinearGradient(bx+10,0,bx+150,0),b=hexRGB(bg),cp=hexRGB(D?cP:cB),cn=hexRGB(cN),y=by+68;
      ctx.strokeStyle=mut;ctx.globalAlpha=.4;ctx.beginPath();ctx.moveTo(bx+10,y);ctx.lineTo(bx+bw2-10,y);ctx.stroke();ctx.globalAlpha=1; // separator: below it only the shading
      ctx.fillStyle=fg;ctx.fillText(csTxt,bx+10,y+18);
      for(let k=0;k<=8;k++){const t=D?k/4-1:k/8,c=t>=0?cp:cn,a=Math.abs(t)**0.7;g.addColorStop(k/8,`rgb(${[0,1,2].map(i=>Math.round(b[i]+(c[i]-b[i])*a)).join()})`);}
      ctx.fillStyle=g;ctx.fillRect(bx+10,y+26,140,10);ctx.strokeStyle=mut;ctx.strokeRect(bx+10,y+26,140,10);ctx.fillStyle=fg;
      ctx.textAlign='left';ctx.fillText(D?'−'+vm.toFixed(2):'0',bx+10,y+50);if(D){ctx.textAlign='center';ctx.fillText('0',bx+80,y+50);}ctx.textAlign='right';ctx.fillText('+'+vm.toFixed(2),bx+150,y+50);
      ctx.textAlign='left';}
  }
  const out=[];
  if(D)out.push(`Fo−Fc ${rD[0].toFixed(2)} … ${rD[1].toFixed(2)} e/Å³, step ${cs} (${bw?'solid +, dashed −':'green +, red − dashed'})`);
  if(B)out.push(`${BNAME[maps.btype]} ${rB[0].toFixed(2)} … ${rB[1].toFixed(2)} e/Å³, step ${fs} (positive levels)`);
  if(FM)out.push(`faded by ${Math.round(fd*100)} % beyond ${FADE_R1} Å from the atoms shown (${atomMode()==='mol'?'molecule':'in slab'})`);
  if(shadeMp)out.push(`shading: ${D?'Fo−Fc':BNAME[maps.btype]}, full colour at ±${csFmt(vm)} e/Å³ (${auto?'auto':'fixed'})`);
  return out.length?out.join('\n'):'no map shown (Fo − Fc and the density map are switched off)';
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
