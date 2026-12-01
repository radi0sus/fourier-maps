// Q peaks card (.res / .ins): which Q peaks are used as atoms in Fc, and with which element.
// Ticking only prepares the choice; "Use ticked peaks in Fc" recomputes everything (applyQ in shelx.js, setupModel in app.js).
(function(){
let draft=new Map(); // label -> element of the ticked peaks
const same=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
const els=()=>{const e=model.sfacEls.filter(x=>x!=='H');return model.sfacEls.includes('H')?e.concat('H'):e;};
const elOf=lab=>{const s=$('qList').querySelector(`select[data-lab="${lab}"]`);return s?s.value:'C';};

function rows(){
  const L=$('qList'),E=els();L.textContent='';
  for(const q of model.qAll){
    const cb=document.createElement('input');cb.type='checkbox';cb.dataset.lab=q.lab;cb.checked=draft.has(q.lab);
    const nm=document.createElement('span');nm.textContent=q.lab;
    const h=document.createElement('span');h.className='qh';h.textContent=isFinite(q.h)?q.h.toFixed(2):'–';
    const sel=document.createElement('select');sel.dataset.lab=q.lab;
    const cur=draft.get(q.lab)||q.el;
    sel.innerHTML=(E.includes(cur)?E:[cur,...E]).map(e=>`<option${e===cur?' selected':''}>${e}</option>`).join('');
    L.append(cb,nm,h,sel);
  }
}
function stat(){
  const changed=!same(draft,model.qSel),none=!model.baseAtoms.length&&!draft.size;
  $('qApply').disabled=!changed||none;
  $('qStat').textContent=`${model.qSel.size} of ${model.qAll.length} Q peaks in Fc`+
    (none?' · without atoms at least one peak is needed for phases':changed?' · changed, not yet applied':'');
}
window.qCardUpdate=()=>{
  const has=!!(model&&model.qAll&&model.qAll.length);$('qCard').hidden=!has;if(!has)return;
  draft=new Map(model.qSel);rows();
  const used=model.qAll.filter(q=>draft.has(q.lab)&&isFinite(q.h)).map(q=>q.h),hs=model.qAll.map(q=>q.h).filter(isFinite);
  $('qMin').value=used.length?+Math.min(...used).toFixed(2):hs.length?+Math.max(...hs).toFixed(2):'';
  stat();
};
$('qList').addEventListener('change',e=>{
  const lab=e.target.dataset.lab;if(!lab||!model)return;
  if(e.target.type==='checkbox'){if(e.target.checked)draft.set(lab,elOf(lab));else draft.delete(lab);}
  else{draft.set(lab,e.target.value);$('qList').querySelector(`input[data-lab="${lab}"]`).checked=true;} // choosing an element ticks the peak
  stat();
});
$('qPick').addEventListener('click',()=>{
  if(!model)return;const t=+$('qMin').value;if(!isFinite(t))return;
  draft=new Map(model.qAll.filter(q=>q.h>=t).map(q=>[q.lab,elOf(q.lab)]));
  $('qList').querySelectorAll('input[type=checkbox]').forEach(c=>{c.checked=draft.has(c.dataset.lab);});stat();
});
$('qNone').addEventListener('click',()=>{if(!model)return;draft=new Map();$('qList').querySelectorAll('input[type=checkbox]').forEach(c=>{c.checked=false;});stat();});
$('qApply').addEventListener('click',async()=>{
  if(!model)return;$('qApply').disabled=true;
  try{applyQ(model,draft);await setupModel(true);}catch(err){$('info').textContent='Error: '+err.message;}
});
})();
