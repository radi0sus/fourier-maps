"use strict";
// Touch / tablet mode. Additive: mouse input goes through the old code untouched.
// Touch and pen pointers get (1) a mode bar (Pan / Turn / Profile) that stands in for the modifier keys,
// (2) two-finger pinch zoom + pan, (3) tap read-out, (4) tap tooltips. Add ?touch=1 to the URL to force the bar, ?touch=0 to hide it.
(function(){
const A=$('cv'),B=$('cvp'),T=e=>e.pointerType==='touch'||e.pointerType==='pen',isPat=()=>!$('main-patterson').hidden;
const Q=location.search,OFF=/[?&]touch=0/.test(Q),MODS={pan:{},turn:{altKey:true},line:{shiftKey:true}};
let mode='pan',synth=false,pinch=null,tipT=0;const fing=new Map();
const show=()=>{if(!OFF)document.body.classList.add('touch');};
if(matchMedia('(pointer:coarse)').matches||/[?&]touch=1/.test(Q))show();
const eff=()=>isPat()&&mode==='turn'?'pan':mode;

// ---- mode bar ----
const bar=document.createElement('div');bar.id='touchbar';
bar.innerHTML='<div class="tb-grip" title="Drag to move the bar · double-tap: back to the bottom"><i></i><i></i></div><div class="tb-body"><div><button data-m="pan">Pan</button><button data-m="turn">Turn</button><button data-m="line">Profile</button><button data-r="1">Reset view</button></div><div class="tb-hint"></div></div>';
document.body.appendChild(bar);
// the bar can be moved with its grip (left edge); the position is kept per browser, double-tap on the grip puts it back
const grip=bar.querySelector('.tb-grip'),KEY='fm-touchbar-pos';let drag=null,lastTap=0;
function place(x,y,save){ // x,y: top-left corner in px, kept inside the window
  const w=bar.offsetWidth,h=bar.offsetHeight,W=innerWidth,H=innerHeight;
  x=Math.min(Math.max(4,x),Math.max(4,W-w-4));y=Math.min(Math.max(4,y),Math.max(4,H-h-4));
  bar.classList.add('moved');bar.style.left=x+'px';bar.style.top=y+'px';
  if(save){dispatchEvent(new Event('fm-touchbar'));}
  if(save)try{localStorage.setItem(KEY,JSON.stringify({fx:x/Math.max(1,W-w),fy:y/Math.max(1,H-h)}));}catch(_){}
}
function unplace(){bar.classList.remove('moved');bar.style.left=bar.style.top='';dispatchEvent(new Event('fm-touchbar'));try{localStorage.removeItem(KEY);}catch(_){}}
function restore(){let p=null;try{p=JSON.parse(localStorage.getItem(KEY)||'null');}catch(_){}
  if(p&&isFinite(p.fx)&&isFinite(p.fy)&&bar.offsetWidth){place(p.fx*(innerWidth-bar.offsetWidth),p.fy*(innerHeight-bar.offsetHeight),false);dispatchEvent(new Event('fm-touchbar'));}}
grip.addEventListener('pointerdown',e=>{e.preventDefault();e.stopPropagation();const r=bar.getBoundingClientRect();
  drag={id:e.pointerId,dx:e.clientX-r.left,dy:e.clientY-r.top,x0:e.clientX,y0:e.clientY,moved:false};grip.setPointerCapture(e.pointerId);bar.classList.add('dragging');});
grip.addEventListener('pointermove',e=>{if(!drag||e.pointerId!==drag.id)return;e.preventDefault();
  if(!drag.moved&&Math.hypot(e.clientX-drag.x0,e.clientY-drag.y0)<4)return;drag.moved=true;place(e.clientX-drag.dx,e.clientY-drag.dy,false);});
const endDrag=e=>{if(!drag||e.pointerId!==drag.id)return;bar.classList.remove('dragging');
  if(drag.moved)place(parseFloat(bar.style.left),parseFloat(bar.style.top),true);
  else{const t=performance.now();if(t-lastTap<350){unplace();lastTap=0;}else lastTap=t;} // double-tap: back to the bottom centre
  drag=null;};
grip.addEventListener('pointerup',endDrag);grip.addEventListener('pointercancel',endDrag);
grip.addEventListener('dblclick',unplace);
addEventListener('resize',()=>{if(bar.classList.contains('moved'))place(parseFloat(bar.style.left),parseFloat(bar.style.top),true);});
new ResizeObserver(()=>{if(!bar.classList.contains('moved'))restore();}).observe(bar); // the bar has a size only once it is shown
const HINT={pan:['Drag pans · pinch zooms · tap adds a model atom (Model card)','Drag pans · pinch zooms · tap reads out a point'],
  turn:['Drag turns the section · tap picks atoms for a new plane',''],
  line:['Drag from atom to atom draws a profile line · tap removes a model atom','Drag draws a profile line']};
function setMode(m){
  if(m)mode=m;const e=eff(),pat=isPat();
  bar.querySelectorAll('[data-m]').forEach(b=>{b.classList.toggle('on',b.dataset.m===e);if(b.dataset.m==='turn')b.disabled=pat;});
  bar.querySelector('.tb-hint').textContent=HINT[e][pat?1:0];
  try{const O=window.OrientCore&&OrientCore.state;if(O){O.mod=!pat&&e!=='pan';O.hover=true;if(O.mod&&model&&vol)live();}}catch(_){} // like a held modifier key: shows the molecule skeleton
}
bar.addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;
  if(b.dataset.r)(isPat()?B:A).dispatchEvent(new MouseEvent('dblclick',{bubbles:true}));else setMode(b.dataset.m);});
document.querySelectorAll('.tab').forEach(t=>t.addEventListener('click',()=>setTimeout(()=>setMode(),0)));
setMode();

// ---- pointers ----
const fire=(el,ev)=>{synth=true;try{el.dispatchEvent(ev);}finally{synth=false;}};
const ptr=(el,type,x,y,id=9001)=>fire(el,new PointerEvent(type,{pointerId:id,pointerType:'mouse',button:0,buttons:type==='pointerup'?0:1,clientX:x,clientY:y,bubbles:true,cancelable:true}));
const shadow=(e,m)=>{for(const k of['shiftKey','metaKey','ctrlKey','altKey'])Object.defineProperty(e,k,{value:e[k]||!!m[k],configurable:true});}; // the mode acts like a held key
const mine=e=>!synth&&T(e)&&(e.target===A||e.target===B);
function down(e){
  if(!mine(e))return;show();
  fing.set(e.pointerId,{x:e.clientX,y:e.clientY,x0:e.clientX,y0:e.clientY,t:e.pointerType});
  if(pinch||fing.size>2){e.stopImmediatePropagation();return;}
  if(fing.size===2){ // second finger: cancel the first finger's gesture, then pinch/pan with both
    const[[id,f],[,g]]=[...fing.entries()],c=e.target,cx=(f.x+g.x)/2,cy=(f.y+g.y)/2;
    fire(c,new PointerEvent('pointercancel',{pointerId:id,pointerType:f.t,bubbles:true}));
    pinch={el:c,d:Math.hypot(f.x-g.x,f.y-g.y)||1,over:false};ptr(c,'pointerdown',cx,cy);
    e.stopImmediatePropagation();e.preventDefault();return;
  }
  shadow(e,MODS[eff()]);
}
function move(e){
  if(synth||!T(e)||!fing.has(e.pointerId))return;
  const f=fing.get(e.pointerId);f.x=e.clientX;f.y=e.clientY;
  if(!pinch)return;e.stopImmediatePropagation();
  if(pinch.over||fing.size<2)return;
  const[a,b]=[...fing.values()],cx=(a.x+b.x)/2,cy=(a.y+b.y)/2,d=Math.hypot(a.x-b.x,a.y-b.y)||1,s=d/pinch.d;
  if(Math.abs(Math.log(s))>0.002){fire(pinch.el,new WheelEvent('wheel',{deltaY:-Math.log(s)/0.0015,clientX:cx,clientY:cy,bubbles:true,cancelable:true}));pinch.d=d;} // same zoom code as the mouse wheel
  ptr(pinch.el,'pointermove',cx,cy);
}
function up(e){
  if(synth||!T(e)||!fing.has(e.pointerId))return;
  const f=fing.get(e.pointerId);fing.delete(e.pointerId);
  if(pinch){e.stopImmediatePropagation();
    if(!pinch.over){pinch.over=true;ptr(pinch.el,'pointerup',-9e3,-9e3);} // far away, so that no atom is added
    if(!fing.size)pinch=null;return;}
  shadow(e,MODS[eff()]);
  if(e.type==='pointerup'&&Math.hypot(e.clientX-f.x0,e.clientY-f.y0)<=6){const c=e.target,x=e.clientX,y=e.clientY;setTimeout(()=>ptr(c,'pointermove',x,y),0);} // tap: read-out at that point
}
document.addEventListener('pointerdown',down,true);document.addEventListener('pointermove',move,true);
document.addEventListener('pointerup',up,true);document.addEventListener('pointercancel',up,true);
document.addEventListener('pointerleave',e=>{if(mine(e))e.stopImmediatePropagation();},true); // keep the read-out after the finger is lifted

// ---- tooltips on tap ----
document.addEventListener('click',e=>{
  if(!T(e))return;
  document.querySelectorAll('.tip-open').forEach(x=>x.classList.remove('tip-open'));
  const t=e.target.closest&&e.target.closest('[data-tip]');if(!t)return;
  t.classList.add('tip-open');clearTimeout(tipT);tipT=setTimeout(()=>t.classList.remove('tip-open'),5000);
});
})();
