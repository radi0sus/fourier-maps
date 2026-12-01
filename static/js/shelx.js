// SHELX .ins / .res reader: builds the same model object as buildModel() does from a CIF (map.js),
// so everything behind it (FFT, sections, Patterson, simulated refinement) works unchanged.
// Reflections come from a separate .hkl (HKLF 4).
//
// Read: TITL, CELL, ZERR, LATT, SYMM, SFAC (short and long form), DISP, UNIT, FVAR, WGHT (the first one),
// TEMP, SIZE, OMIT, HKLF (matrix and scale), PART, RESI, the atom list, Q peaks (also after END) and the REM lines
// with R1, wR2, GooF and parameters written by SHELXL. Everything else (AFIX, restraints, L.S., ...) is skipped.
// Atom parameters: free variables (10m+p) are resolved with FVAR, negative Uiso of riding atoms becomes
// |U| x Ueq of the preceding atom, the SHELX sof (which contains the site multiplicity) becomes the chemical
// occupancy, and f', f'' come from DISP or from International Tables Vol. C Table 4.2.6.8 (dispersion-table.js).
(function(){
const ELS=('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe '+
  'Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf').split(' ');
// standard atomic weights (IUPAC, 5 significant digits; as in xfileprep crystal-data.js), H ... U
const AW=[1.008,4.0026,6.94,9.0122,10.81,12.011,14.007,15.999,18.998,20.180,22.990,24.305,26.982,28.085,30.974,32.06,35.45,39.948,39.098,40.078,44.956,47.867,50.942,51.996,
  54.938,55.845,58.933,58.693,63.546,65.38,69.723,72.630,74.922,78.971,79.904,83.798,85.468,87.62,88.906,91.224,92.906,95.95,98,101.07,102.91,106.42,107.87,112.41,114.82,118.71,121.76,
  127.60,126.90,131.29,132.91,137.33,138.91,140.12,140.91,144.24,145,150.36,151.96,157.25,158.93,162.50,164.93,167.26,168.93,173.05,174.97,178.49,180.95,183.84,186.21,190.23,192.22,
  195.08,196.97,200.59,204.38,207.2,208.98,209,210,222,223,226,227,232.04,231.04,238.03];
const normEl=s=>{let e=String(s).replace(/[^A-Za-z]/g,'');e=e[0].toUpperCase()+e.slice(1,2).toLowerCase();if(e==='D')return'H';if(!ELS.includes(e)&&ELS.includes(e[0]))e=e[0];return e;};
const zOf=e=>ELS.indexOf(e)+1;
const isNum=s=>/^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/.test(s);
// instructions that are not atoms (first four characters)
const INSTR=new Set(('TITL CELL ZERR LATT SYMM SFAC DISP UNIT LAUE REM MORE TIME END HKLF OMIT SHEL BASF TWIN EXTI SWAT HOPE MERG SPEC RESI MOVE ANIS AFIX HFIX FRAG FEND EXYZ EADP EQIV CONN PART '+
  'BIND FREE DFIX DANG BUMP SAME SADI CHIV FLAT DELU SIMU DEFS ISOR NCSY SUMP L.S. CGLS BLOC DAMP STIR WGHT FVAR BOND CONF MPLA RTAB HTAB LIST ACTA SIZE TEMP WPDB FMAP GRID PLAN MOLE RIGU '+
  'ABIN ANSC ANSR NEUT PRIG WIGL XNPD BEDE LONE TWST SPIN BLOC').split(' '));
const CENT={1:[],2:[[.5,.5,.5]],3:[[2/3,1/3,1/3],[1/3,2/3,2/3]],4:[[0,.5,.5],[.5,0,.5],[.5,.5,0]],5:[[0,.5,.5]],6:[[.5,0,.5]],7:[[.5,.5,0]]};
const LATTSYM={1:'P',2:'I',3:'R',4:'F',5:'A',6:'B',7:'C'};

// lines: '=' at the end continues the instruction on the next line; lines starting with a blank are comments;
// '!' starts a comment
function lines(text){
  const out=[];let buf=null;
  for(const raw of text.split(/\r?\n/)){
    let l=raw.replace(/\s+$/,'');
    if(buf!==null){buf+=' '+l.trim();if(buf.endsWith('=')){buf=buf.slice(0,-1);continue;}out.push(buf);buf=null;continue;}
    if(!l||/^\s/.test(l))continue;
    const kw=l.slice(0,4).toUpperCase();
    if(kw!=='TITL'&&kw!=='REM '&&kw!=='REM'){const k=l.indexOf('!');if(k>=0)l=l.slice(0,k).replace(/\s+$/,'');}
    if(kw!=='TITL'&&!kw.startsWith('REM')&&l.endsWith('=')){buf=l.slice(0,-1);continue;}
    out.push(l);
  }
  if(buf!==null)out.push(buf);
  return out;
}
function parseSHELX(text){
  const S={cell:null,lambda:null,zerr:null,latt:1,symm:[],sfac:[],sfacFp:{},disp:{},unit:[],fvar:[],wght:null,temp:null,size:null,omit:[],twoTh:null,
    hklf:null,atoms:[],q:[],rem:{},title:'',notes:[]};
  let end=false,part=0,resi=0,anyResi=false,lastNonRiding=null;
  const raw=[]; // atoms before the free variables are known (FVAR may follow later in rare files)
  for(const l of lines(text)){
    const w=l.trim().split(/\s+/),kw=w[0].toUpperCase(),k4=kw.slice(0,4),nums=w.slice(1).map(Number);
    if(k4==='TITL'){S.title=l.slice(4).trim();continue;}
    if(k4==='REM'||kw.startsWith('REM')){
      let m;const t=l.slice(3);
      if((m=/R1\s*=\s*([\d.]+)\s+for\s+(\d+)/i.exec(t))){S.rem.R1=+m[1];S.rem.nGt=+m[2];}
      if((m=/and\s+([\d.]+)\s+for\s+all\s+(\d+)/i.exec(t))){S.rem.R1all=+m[1];S.rem.nAll=+m[2];}
      if((m=/wR2\s*=\s*([\d.]+)/i.exec(t)))S.rem.wR2=+m[1];
      if((m=/GooF\s*=\s*S\s*=\s*([\d.]+)/i.exec(t)))S.rem.GooF=+m[1];
      if((m=/(\d+)\s+parameters\s+refined/i.exec(t)))S.rem.npar=+m[1];
      if((m=/Highest difference peak\s+([-\d.]+),\s*deepest hole\s+([-\d.]+)/i.exec(t))){S.rem.peak=+m[1];S.rem.hole=+m[2];}
      continue;
    }
    if(INSTR.has(k4)){
      switch(k4){
        case 'CELL':S.lambda=nums[0];S.cell=nums.slice(1,7);break;
        case 'ZERR':S.zerr=nums[0];break;
        case 'LATT':S.latt=nums[0];break;
        case 'SYMM':S.symm.push(w.slice(1).join(''));break;
        case 'SFAC':{const t=w.slice(1);
          if(t.length>=10&&!isNum(t[0])&&t.slice(1,10).every(isNum)){ // long form: El a1 b1 a2 b2 a3 b3 a4 b4 c f' f'' mu r wt
            const e=normEl(t[0]);S.sfac.push(e);if(t.length>=12)S.sfacFp[S.sfac.length-1]=[+t[10],+t[11]];}
          else for(const x of t)if(!isNum(x))S.sfac.push(normEl(x));
          break;}
        case 'DISP':if(w.length>=4)S.disp[normEl(w[1])]=[+w[2],+w[3]];break;
        case 'UNIT':S.unit=nums;break;
        case 'FVAR':S.fvar.push(...nums);break;
        case 'WGHT':if(!S.wght)S.wght=nums;break;
        case 'TEMP':S.temp=nums[0];break;
        case 'SIZE':S.size=nums.slice(0,3);break;
        case 'OMIT':if(w.length>=4&&nums.slice(0,3).every(Number.isInteger))S.omit.push(nums.slice(0,3));else if(w.length===3&&nums[1]>0)S.twoTh=nums[1];break;
        case 'HKLF':S.hklf={n:nums[0],s:nums.length>1?nums[1]:1,R:nums.length>=11?[nums.slice(2,5),nums.slice(5,8),nums.slice(8,11)]:null};end=true;break;
        case 'END':end=true;break;
        case 'PART':part=nums[0]||0;break;
        case 'RESI':{const r=w.slice(1).find(x=>/^-?\d+$/.test(x));resi=r?+r:0;if(resi)anyResi=true;break;}
      }
      continue;
    }
    // atom or Q peak: name sfac x y z [sof [U11 U22 U33 U23 U13 U12 | Uiso] [peak]]
    if(w.length<5||!/^-?\d+$/.test(w[1])||!w.slice(2,5).every(isNum))continue;
    const isQ=/^Q\d+$/i.test(w[0]);
    if(end&&!isQ)continue; // after HKLF/END only Q peaks
    const v=w.slice(2).map(Number);
    if(isQ){S.q.push({lab:w[0].toUpperCase(),sfac:+w[1],v,h:v.length>=6?v[v.length-1]:NaN});continue;}
    const a={name:w[0],sfac:+w[1],v,part,resi};raw.push(a);
  }
  // free variables: x = 10m + p ; m = 1: fixed at p ; m > 1: p*fv(m) ; m < -1: p*(fv(|m|)-1)
  const fvMiss=new Set();
  const fv=x=>{if(!(Math.abs(x)>=5))return x;const m=Math.sign(x)*Math.floor((Math.abs(x)+5)/10),p=x-10*m;
    if(Math.abs(m)===1)return p;const f=S.fvar[Math.abs(m)-1];if(f===undefined){fvMiss.add(Math.abs(m));return p;}return m>0?p*f:p*(f-1);};
  for(const a of raw){
    const x=a.v.slice(0,3).map(fv),sof=a.v.length>3?fv(a.v[3]):1,u=a.v.slice(4);
    let Ua=null,Ui=NaN,ride=null;
    if(u.length>=6)Ua=u.slice(0,6).map(fv);
    else if(u.length>=1){if(u[0]<-0.5&&u[0]>-5)ride=-u[0];else Ui=fv(u[0]);}
    else Ui=0.05;
    S.atoms.push({lab:anyResi&&a.resi?a.name+'_'+a.resi:a.name,sfac:a.sfac,x,sof,Ua,Ui,ride,part:a.part});
  }
  if(fvMiss.size)S.notes.push('free variable(s) '+[...fvMiss].join(', ')+' not defined in FVAR; their atoms use p only');
  return S;
}
// all operators from LATT + SYMM (identity first), as {R,t}
function shelxOps(S){
  const base=[parseSym('x,y,z'),...S.symm.map(s=>parseSym(s))],cen=[[0,0,0],...(CENT[Math.abs(S.latt)]||[])],out=[],seen=new Set();
  const add=o=>{const t=o.t.map(x=>{let r=x-Math.floor(x);if(r>1-1e-6)r=0;return r;}),k=o.R.flat().join(',')+'|'+t.map(x=>Math.round(x*12)).join(',');if(seen.has(k))return;seen.add(k);out.push({R:o.R,t});};
  for(const o of base)for(const c of cen){add({R:o.R,t:o.t.map((x,i)=>x+c[i])});if(S.latt>0)add({R:o.R.map(r=>r.map(x=>-x)),t:o.t.map((x,i)=>-x-c[i])});}
  return out;
}
// space group from the operators: compare with the 530 settings of the Hall table (xfileprep)
function findSG(ops){
  if(typeof HALL_SYMBOLS_TABLE==='undefined'||typeof generateSpaceGroupOperators!=='function')return null;
  const key=o=>o.R.map(r=>r.join(',')).join(';')+'|'+o.t.map(x=>((Math.round(x*12)%12)+12)%12).join(',');
  const mine=new Set(ops.map(key));
  for(const e of HALL_SYMBOLS_TABLE){let g;try{g=generateSpaceGroupOperators(e.hall);}catch(_){continue;}
    if(g.length!==mine.size)continue;if(g.every(o=>mine.has(o.R.map(r=>r.join(',')).join(';')+'|'+o.t.join(','))))return e;}
  return null;
}
const SYSTEM=n=>n<=2?'triclinic':n<=15?'monoclinic':n<=74?'orthorhombic':n<=142?'tetragonal':n<=167?'trigonal':n<=194?'hexagonal':'cubic';
const fmt=(x,d)=>(+x.toFixed(d)).toString();

// .ins/.res text (+ .hkl text or null) -> model, as buildModel() in map.js
function buildModelSHELX(text,hkl,name,fromFcf){ // hkl: .hkl text, or reflections [h,k,l,F²,σ] (fromFcf: a CIF-format list, already transformed)
  const S=parseSHELX(text);
  if(!S.cell||S.cell.length<6)throw new Error('No CELL instruction in '+(name||'the file'));
  if(!S.sfac.length)throw new Error('No SFAC instruction in '+(name||'the file'));
  const g=cellGeom(...S.cell),ops=shelxOps(S),notes=S.notes.slice(),calc=new Set();
  // f', f'': DISP > long SFAC > International Tables (wavelength within 1 %)
  const tab=typeof dispersionForWavelength==='function'?dispersionForWavelength(S.lambda):null;
  const disp=e=>{if(S.disp[e])return S.disp[e];const i=S.sfac.indexOf(e);if(i>=0&&S.sfacFp[i])return S.sfacFp[i];if(tab)return[tab.fp[e]||0,tab.fpp[e]||0];return[0,0];};
  if(!tab&&S.sfac.some(e=>!S.disp[e]&&e!=='H'))notes.push(`λ = ${S.lambda} Å matches no wavelength of the dispersion table: f′ = f″ = 0 (add DISP lines for exact values)`);
  const elOf=n=>{const e=S.sfac[n-1];if(!e)throw new Error('SFAC number '+n+' out of range');return e;};
  const atoms=[];let prevU=null;
  for(const a of S.atoms){
    const el=elOf(a.sfac),[fp,fpp]=disp(el);let Ui=a.Ui;
    if(a.ride){Ui=prevU!==null?a.ride*prevU:0.05;}
    const at={lab:a.lab,el,x:a.x,occ:a.sof,sof:a.sof,part:a.part,fp,fpp,Ui,Ua:a.Ua};
    if(a.Ua)at.Ui=ueq(g,a.Ua);
    if(!a.ride)prevU=a.Ua?at.Ui:Ui; // riding atoms refer to the last atom that is not riding itself
    atoms.push(at);
  }
  const qAll=S.q.map(q=>{const el=S.sfac[q.sfac-1]||'C';return{lab:q.lab,el,x:q.v.slice(0,3),h:q.h};});
  // only Q peaks (fresh from the structure solution): the peaks above the largest gap in height are used as atoms
  // (element from their SFAC number), otherwise there would be no phases at all. The choice can be changed in the Q peaks card.
  const qSel=new Map();
  if(!atoms.length&&qAll.length){
    const s=qAll.slice(),ok=s.every(q=>isFinite(q.h));let n=s.length;
    if(ok&&s.length>3){s.sort((p,q)=>q.h-p.h);let best=0;
      for(let i=2;i<s.length-1;i++){const r=s[i].h/s[i+1].h;if(r>best&&s[i+1].h>0){best=r;n=i+1;}}if(best<1.5)n=s.length;}
    for(const q of s.slice(0,n))qSel.set(q.lab,q.el);
    notes.push(`no atoms, only Q peaks: the ${n} strongest (above the largest gap in height) are used as ${[...new Set(s.slice(0,n).map(q=>q.el))].join('/')} atoms with Uiso = 0.05 (change in the Q peaks card)`);
  }
  // reflections
  let refl=[];
  if(hkl&&fromFcf)refl=hkl.slice();
  else if(hkl){
    const rows=typeof hkl==='string'?parseHKL(hkl).reflections.map(r=>[r.h,r.k,r.l,r.f2,r.sigma]):hkl,R=S.hklf&&S.hklf.R,sc=S.hklf?S.hklf.s||1:1;
    for(const r of rows){let h=r.slice(0,3);if(R)h=[0,1,2].map(i=>R[i][0]*h[0]+R[i][1]*h[1]+R[i][2]*h[2]);refl.push([h[0],h[1],h[2],r[3]*sc,r[4]*sc]);}
    if(R&&!R.flat().every((x,i)=>x===[1,0,0,0,1,0,0,0,1][i]))notes.push('HKLF matrix applied to the indices');
    if(S.hklf&&S.hklf.n===5)notes.push('HKLF 5 (twin data): all lines are read as one component, the twin law is not applied');
    else if(S.hklf&&S.hklf.n!==4)notes.push('HKLF '+S.hklf.n+': only HKLF 4 (F² and σ) is supported');
  }
  if(!refl.length)throw new Error('No reflections: drop the .hkl file together with the '+(name?name.replace(/^.*\./,'.'):'.ins/.res'));
  if(S.twoTh){const st=Math.sin(S.twoTh*Math.PI/360)/S.lambda,s2max=4*st*st,n0=refl.length;
    refl=refl.filter(r=>dsq({Mi:g.Mi},r)<=s2max+1e-9);if(refl.length<n0)notes.push(`OMIT ${S.twoTh}° (2θ): ${n0-refl.length} reflections left out`);}
  // items with CIF names, so the Structure card can show them (computed ones are marked)
  const it={},put=(k,v,c)=>{if(v===null||v===undefined||v===''||(typeof v==='number'&&!isFinite(v)))return;it[k]=String(v);if(c)calc.add(k);};
  const ks=['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma'];ks.forEach((k,i)=>put('_cell_'+k,S.cell[i]));
  put('_diffrn_radiation_wavelength',S.lambda);
  const rad=[[0.71073,'Mo K\\a'],[1.54184,'Cu K\\a'],[0.56087,'Ag K\\a'],[1.34139,'Ga K\\a'],[0.5135,'In K\\a']].find(r=>Math.abs(r[0]-S.lambda)<0.003);if(rad)put('_diffrn_radiation_type',rad[1]);
  if(S.temp!==null)put('_diffrn_ambient_temperature',fmt(S.temp+273.15,1)); // TEMP is in °C
  const Z=S.zerr;if(Z)put('_cell_formula_units_z',fmt(Z,2));
  const sg=findSG(ops);
  if(sg){const hm=sg.hm.replace(/^(\S) 1 (\S+) 1$/,'$1 $2').replace(/^(\S) (\S+) 1 1$/,'$1 $2').replace(/^(\S) 1 1 (\S+)$/,'$1 $2');
    put('_space_group_name_h-m_alt',hm,true);put('_space_group_it_number',sg.number,true);put('_space_group_name_hall',sg.hall,true);put('_space_group_crystal_system',SYSTEM(sg.number),true);}
  // composition from UNIT (whole cell) and Z
  const cellContent={};S.sfac.forEach((e,i)=>{const n=S.unit[i];if(n>0)cellContent[e]=(cellContent[e]||0)+n;});
  if(Object.keys(cellContent).length){
    if(Z>0){const els=Object.keys(cellContent),order=els.includes('C')?['C','H',...els.filter(e=>e!=='C'&&e!=='H').sort()].filter(e=>els.includes(e)):els.sort();
      put('_chemical_formula_sum',order.map(e=>{const n=cellContent[e]/Z;return e+(Math.abs(n-1)>1e-6?fmt(n,2):'');}).join(' '),true);
      const mw=order.reduce((s,e)=>s+(AW[zOf(e)-1]||0)*cellContent[e]/Z,0);put('_chemical_formula_weight',fmt(mw,2),true);
      put('_exptl_crystal_density_diffrn',(Z*mw/(0.602214*g.V)).toFixed(3),true);}
    put('_exptl_crystal_f_000',fmt(Object.entries(cellContent).reduce((s,[e,n])=>s+n*zOf(e),0),1),true); // electrons per cell, as SHELXL writes it (without f')
  }
  if(S.size)put('_exptl_crystal_size',S.size.map(x=>fmt(x,3)).join(' × ')+' mm');
  if(S.rem.R1!==undefined)put('_refine_ls_r_factor_gt',S.rem.R1);
  if(S.rem.wR2!==undefined)put('_refine_ls_wr_factor_ref',S.rem.wR2);
  if(S.rem.GooF!==undefined)put('_refine_ls_goodness_of_fit_ref',S.rem.GooF);
  if(S.rem.npar!==undefined)put('_refine_ls_number_parameters',S.rem.npar);
  if(S.rem.peak!==undefined)put('_refine_diff_density_max',S.rem.peak),put('_refine_diff_density_min',S.rem.hole);
  const wa=S.wght?S.wght[0]:0.1,wb=S.wght?S.wght[1]||0:0;if(!S.wght)notes.push('no WGHT instruction: weights 1/[σ²(Fo²)+(0.1P)²] (SHELXL default)');
  const ext=(name||'').replace(/^.*\./,'.').toLowerCase();
  const m=Object.assign(g,{items:it,ops,atoms,baseAtoms:atoms,qAll,qpeaks:qAll,qUsed:false,sfacEls:[...new Set(S.sfac)],dispOf:disp,wa,wb,ref:{R1:S.rem.R1,wR2:S.rem.wR2,n:S.rem.nAll,Rint:NaN,dmax:NaN},
    f000cif:NaN,refl,omit:S.omit,src:ext==='.ins'||ext==='.res'?ext:'.res',calc,notes,cellContent,latt:LATTSYM[Math.abs(S.latt)]||'P',title:S.title});
  setStab(m);
  for(const a of m.atoms)a.occ=a.sof*a.stab; // SHELX sof = occupancy / site multiplicity factor
  applyQ(m,qSel);
  return m;
}
// Q peaks used as atoms in Fc: sel = Map(label -> element). They get occupancy 1, Uiso 0.05 and part 0, and join the
// atom list (plane, Model card, Patterson vectors); the others stay Q peaks. A model built only from Q peaks is scaled on |F|.
function applyQ(m,sel){
  m.qSel=new Map(sel);
  const add=m.qAll.filter(q=>sel.has(q.lab)).map(q=>{const el=sel.get(q.lab),d=m.dispOf(el);return{lab:q.lab,el,x:q.x,occ:1,sof:1,part:0,fp:d[0],fpp:d[1],Ui:0.05,Ua:null,fromQ:true,h:q.h};});
  m.atoms=m.baseAtoms.concat(add);m.qpeaks=m.qAll.filter(q=>!sel.has(q.lab));m.qUsed=add.length>0&&!m.baseAtoms.length;
  const keep=m.atoms;m.atoms=add;setStab(m);m.atoms=keep;
}
// Q peaks for the log: height and the nearest atom (all symmetry images)
function qReport(m){
  if(!m.qAll||!m.qAll.length)return'';
  const near=x=>{let best=null,bd=1e9;for(const a of m.atoms)for(const o of m.ops){const y=[0,1,2].map(i=>dot(o.R[i],a.x)+o.t[i]-x[i]).map(v=>v-Math.round(v));
      for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++){const d=Math.hypot(...mv(m.M,[y[0]+i,y[1]+j,y[2]+k]));if(d<bd){bd=d;best=a.lab;}}}return best?`${bd.toFixed(2)} Å from ${best}`:'';};
  const L=m.qAll.slice(0,20).map(q=>`  ${q.lab.padEnd(4)} ${isFinite(q.h)?q.h.toFixed(2).padStart(7):'      –'}   ${m.qSel&&m.qSel.has(q.lab)?'in Fc as '+m.qSel.get(q.lab):near(q.x)}`);
  return`\nQ peaks (${m.qAll.length}, height as in the file${m.items._refine_diff_density_max?'; highest peak '+m.items._refine_diff_density_max+', deepest hole '+m.items._refine_diff_density_min+' e/Å³':''}):\n`+L.join('\n')+(m.qAll.length>20?`\n  … ${m.qAll.length-20} more`:'');
}
window.qReport=qReport;window.applyQ=applyQ;
window.buildModelSHELX=buildModelSHELX;
window.ShelxCore={parseSHELX,shelxOps,findSG,lines};
})();
