'use strict';
const $=id=>document.getElementById(id);
let rawEPS=null,parsed=null,view={scale:1,x:0,y:0},busy=false;
let rotation={x:0,y:0,z:0};
let rotationSteps=[]; // ordered ORTEP 502 rotations; not Euler offsets
let rotating=null;
let activeWorker=null, queuedRotation=null, lastDragRender=0, inFlight=null, nextJobId=0;
let desiredRevision=0, completedRevision=0;
const DRAG_INTERVAL_MS=180;

let lastCif=null;
let centroidCandidates=[];
let selectedCentroidId="";
let centroidHiddenBondKeys=new Set();
function refreshCentroidCandidates(){
 centroidCandidates=WebOrtepCentroids.detect(lastCif);selectedCentroidId="";
 const select=$("centroidSelect");select.replaceChildren();
 select.add(new Option("Normal metal–carbon bonds",""));
 for(const c of centroidCandidates)select.add(new Option(`${c.metal}–${c.size===5?"Cp":"arene"} (${c.ring.join(", ")})`,c.id));
 $("centroidPanel").hidden=!centroidCandidates.length;
 select.disabled=false;
}
$("centroidSelect").onchange=()=>{selectedCentroidId=$("centroidSelect").value;updateGrowth();};
let cifBlocks=[];
let seedSelection="";
let hiddenAtomLabels=new Set();
let hiddenAtomInstances=new Set();
// Stable selection keys: CIF label + ORTEP ADC suffix, independent of atom renumbering.
let hiddenInstanceKeys=new Set();
const instanceKey=(label,id)=>label+":"+(Number(id)%100000);
function effectiveInstanceHidden(atom,id){
 const part=lastCif.disorder.assignments[atom.label]?.part??0;
 return hiddenInstanceKeys.has(instanceKey(atom.label,id)) || (part<0 && showNegativePartEquivalents.get(part)===false && id%100000!==55501);
}
function syncHiddenAtomInstances(atoms){
 hiddenAtomInstances=new Set();
 for(let i=0;i<atoms.length;i++){
  const label=atoms[i].label,prefix=label+":";
  for(const key of hiddenInstanceKeys){if(key.startsWith(prefix)){
   const suffix=Number(key.slice(prefix.length));
   if(Number.isSafeInteger(suffix)&&suffix>=0&&suffix<100000)hiddenAtomInstances.add((i+1)*100000+suffix);
  }}
 }
}

let grownAtomInstances=new Map(); // label -> actual ORTEP ADCs, traced at 406
function orderedInputAtoms(){
 if(!lastCif)return [];
 return lastCif.atoms.filter(a=>visibleParts.has(lastCif.disorder.assignments[a.label]?.part??0)&&hydrogenAllowed(a,$('hydrogenMode').value)&&!hiddenAtomLabels.has(a.label))
  .sort((a,b)=>WebOrtepCIF.elementNumber(a.element)-WebOrtepCIF.elementNumber(b.element));
}
function updateGrownAtoms(log){
 const matches=[...log.matchAll(/WEBORTEP_(?:GROWN|DISPLAY)_ATOMS([^\r\n]*)/g)];
 // Backward-compatible fallback when an older cached WASM lacks the trace.
 // Bond endpoints are genuine ORTEP atom IDs, but omit unbonded instances.
 const bondIds=matches.length?[]:[...log.matchAll(/WEBORTEP_BOND_DRAW atom1=(\d+) atom2=(\d+)/g)].flatMap(m=>[m[1],m[2]]);
 if(!matches.length&&!bondIds.length)return;
 const atoms=orderedInputAtoms(),next=new Map();
 for(const raw of (matches.length?matches.flatMap(m=>m[1].trim().split(/\s+/)):bondIds)){
   const id=Number(raw),index=Math.floor(id/100000)-1;
   if(!Number.isSafeInteger(id)||index<0||index>=atoms.length)continue;
   const label=atoms[index].label;
   if(!next.has(label))next.set(label,new Set());
   next.get(label).add(id);
 }
 // Retain deliberately hidden IDs for restoration, but not stale generated copies.
 for(const id of hiddenAtomInstances){const atom=atoms[Math.floor(id/100000)-1];if(atom){
   if(!next.has(atom.label))next.set(atom.label,new Set());next.get(atom.label).add(id);
 }}
 grownAtomInstances=new Map([...next].map(([label,ids])=>[label,[...ids].sort((a,b)=>a-b)]));
 if($('atomVisibilityDialog').open)renderAtomVisibilityChoices();
}
let hiddenBondKeys=new Set();
let generatedBonds=[];
let manualBonds=new Map(), displayedAtoms=new Set(), activeManual=[];
let stableHiddenBonds=new Map();
let bondPopulationReady=false;
const stableEndpoint=(id,atoms=orderedInputAtoms())=>{const atom=atoms[Math.floor(id/100000)-1];return atom?instanceKey(atom.label,id):null;};
function resolveManual(atoms){
 const ids=new Map(atoms.map((a,i)=>[a.label,i+1]));
 const resolve=k=>{const split=k.lastIndexOf(':'),label=k.slice(0,split),index=ids.get(label),id=index*100000+Number(k.slice(split+1));return index&&!effectiveInstanceHidden(atoms[index-1],id)?id:null;};
 return [...manualBonds].map(([key,b])=>({key,a:resolve(b.a),b:resolve(b.b),distance:b.distance})).filter(b=>b.a&&b.b);
}
function setBondHidden(b,hidden){const a=stableEndpoint(b.a),c=stableEndpoint(b.b);if(a&&c){const k=[a,c].sort().join('|');if(hidden)stableHiddenBonds.set(k,{a,b:c});else stableHiddenBonds.delete(k);}if(hidden)hiddenBondKeys.add(bondKey(b.a,b.b));else hiddenBondKeys.delete(bondKey(b.a,b.b));}
function changeManual(){updateGrowth(true);}
function renderAddBonds(){
 const host=$('bondResults');host.replaceChildren();
 const atoms=orderedInputAtoms(),q=$('bondSearch').value.trim().toLowerCase();
 const matches=b=>{const a=atoms[Math.floor(b.a/100000)-1],c=atoms[Math.floor(b.b/100000)-1];return a&&c&&($('bondIncludeHydrogen').checked||!isHydrogen(a)&&!isHydrogen(c))&&(!q||(a.label+' '+c.label).toLowerCase().includes(q));};
 function row(b,action,fn){if(action!=='Remove'&&!matches(b))return;const el=document.createElement('div');el.className='bondRow';const button=document.createElement('button');button.type='button';button.textContent=action;button.onclick=fn;const label=document.createElement('span');label.textContent=[b.a,b.b].map(id=>atoms[Math.floor(id/100000)-1].label+' ['+String(id%100000).padStart(5,'0')+']').join('–');const d=document.createElement('small');d.textContent=b.distance.toFixed(2)+' Å';el.append(button,label,d);host.append(el);}
 for(const b of activeManual)row(b,'Remove',()=>{manualBonds.delete(b.key);changeManual();});
 if(!bondPopulationReady){$('bondCount').textContent=inFlight||queuedRotation?'Waiting for current drawing…':'No native atom population received. Rebuild v0.6.2b and check the rendering log.';return;}
 const existing=new Set(generatedBonds.filter(b=>!hiddenBondKeys.has(b.key)&&!centroidHiddenBondKeys.has(b.key)).map(b=>b.key));
 for(const key of centroidHiddenBondKeys)existing.add(key);
 for(const b of activeManual)existing.add(bondKey(b.a,b.b));
 try{
 const candidates=WebOrtepManualBonds.search({atoms,cell:lastCif.cell,symops:lastCif.symops,displayed:displayedAtoms,radius:Number($('addBondRadius').value),symmetry:$('addBondSymmetry').checked,existing,allowed:id=>!effectiveInstanceHidden(atoms[Math.floor(id/100000)-1],id)});
 for(const b of candidates){const key=bondKey(b.a,b.b);row(b,hiddenBondKeys.has(key)?'Restore':'Add',()=>{if(hiddenBondKeys.has(key)){setBondHidden(b,false);queueRender(true);renderBondChoices();return;}const a=stableEndpoint(b.a),c=stableEndpoint(b.b);if(!a||!c)return;const stable=[a,c].sort().join('|');manualBonds.set(stable,{a,b:c,distance:b.distance});changeManual();});}
 $('bondCount').textContent=host.children.length+' matching pairs'+(host.children.length?'':' — try increasing the radius or enabling symmetry equivalents.');
 }catch(e){$('bondCount').textContent='Add bonds: '+e.message;console.error(e);}
}

function bondKey(a,b){a=String(Math.round(Number(a)));b=String(Math.round(Number(b)));return Number(a)<Number(b)?a+':'+b:b+':'+a;}
function bondAtomLabel(id){
 const index=Math.floor(Number(id)/100000)-1;
 // ORTEP atom indices follow element-grouped instruction records, not CIF order.
 const records=($('instructions').value.split(/\r?\n/).filter(line=>/^[A-Za-z][A-Za-z0-9_]*\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+/.test(line)));
 return records[index]?.trim().split(/\s+/)[0]||String(id);
}
// Keep the complete unsuppressed bond inventory as the sorting baseline.
// A hidden bond continues to contribute to its endpoints' coordination counts.
let bondSortDirty=true;
let sortedBondInventory=[];
let bondStructureSignature=null;
function bondElement(label){
 const m=String(label).match(/^([A-Z][a-z]?)/);
 return m?m[1]:'';
}
function bondSortRank(b, degree){
 const a=bondElement(bondAtomLabel(b.a)), c=bondElement(bondAtomLabel(b.b));
 const special=x=>!!x&&!['C','H','N','O','F'].includes(x);
 if(special(a)&&special(c))return 0;
 if(special(a)||special(c))return 1;
 if((a==='H'&&(degree.get(String(b.a))||0)>1)||(c==='H'&&(degree.get(String(b.b))||0)>1))return 2;
 if((a==='C'&&(degree.get(String(b.a))||0)>4)||(c==='C'&&(degree.get(String(b.b))||0)>4))return 3;
 return 4;
}
function orderedBonds(){
 if(!bondSortDirty)return sortedBondInventory;
 const neighbors=new Map();
 for(const b of generatedBonds){
  for(const [id,other] of [[b.a,b.b],[b.b,b.a]]){
   const key=String(id);
   if(!neighbors.has(key))neighbors.set(key,new Set());
   neighbors.get(key).add(String(other));
  }
 }
 const degree=new Map([...neighbors].map(([key,set])=>[key,set.size]));
 sortedBondInventory=generatedBonds.map((b,index)=>({b,index,rank:bondSortRank(b,degree)}))
  .sort((x,y)=>x.rank-y.rank||x.index-y.index).map(x=>x.b);
 bondSortDirty=false;
 return sortedBondInventory;
}
function setBondMode(add){
 $('editBondTab').setAttribute('aria-pressed',String(!add));
 $('addBondTab').setAttribute('aria-pressed',String(add));
 renderBondChoices();
}
function renderBondChoices(){
 const add=$('addBondTab').getAttribute('aria-pressed')==='true';
 $('addBondControls').hidden=!add;
 if(add){renderAddBonds();return;}
 const host=$('bondResults');host.replaceChildren();const q=$('bondSearch').value.trim().toLowerCase();const withH=$('bondIncludeHydrogen').checked;
 const rows=orderedBonds().filter(b=>!activeManual.some(m=>bondKey(m.a,m.b)===b.key)).filter(b=>{const a=bondAtomLabel(b.a),c=bondAtomLabel(b.b);return (withH||bondElement(a)!=='H'&&bondElement(c)!=='H')&&(!q||(a+' '+c).toLowerCase().includes(q));});
 for(const bond of rows){const row=document.createElement('div');row.className='bondRow';const cb=document.createElement('input');cb.type='checkbox';cb.checked=!hiddenBondKeys.has(bond.key);cb.title='Show bond';cb.onchange=()=>{setBondHidden(bond,!cb.checked);queueRender(true);};const label=document.createElement('label');label.textContent=bondAtomLabel(bond.a)+'–'+bondAtomLabel(bond.b);const distance=document.createElement('small');distance.textContent=bond.distance.toFixed(2)+' Å';row.append(cb,label,distance);host.append(row);}
 $('bondCount').textContent=rows.length+' of '+generatedBonds.length+' traced bond pairs';
}
function updateBondTrace(log){
 // Do not rebuild the inventory from a suppressed drawing: it would lose the
 // hidden pairs, change coordination counts, and reorder the checklist.
 
 const found=new Map();for(const match of log.matchAll(/WEBORTEP_BOND_DRAW atom1=(\d+) atom2=(\d+) distance=([\d.]+)/g)){const a=Number(match[1]),b=Number(match[2]);const key=bondKey(a,b);if(!found.has(key)&&!activeManual.some(m=>bondKey(m.a,m.b)===key))found.set(key,{a,b,key,distance:Number(match[3])});}
 let changed=false;
 const existing=new Set(generatedBonds.map(b=>b.key));
 for(const [key,b] of found){if(!existing.has(key)){generatedBonds.push(b);changed=true;}}
 if(changed)bondSortDirty=true;
 if($('bondDialog').open)renderBondChoices();
}
// Toggle ORTEP-native atom labels while an editing panel is open.
function editorsNeedLabels(){return $('bondDialog').open||$('atomVisibilityDialog').open;}
function syncEditorLabels(){
 if(!lastCif)return;
 const height=editorsNeedLabels()?'    0.120':'    0.000';
 const old=$('instructions').value;
 const show=editorsNeedLabels();
 const lines=old.split('\n').filter(line=>!/^\s*0\s+302\s+90(?:\.0+)?\s*$/.test(line));
 const boundary=lines.findIndex(line=>/^\s*0\s+301\s/.test(line));
 if(show&&boundary>=0)lines.splice(boundary+1,0,'  0   302   90.000');
 const next=lines.map(line=>{
  if(!/^\s*1\s+70[245]\s/.test(line)||line.length<72)return line;
  return line.slice(0,45)+height+line.slice(54);
 }).join('\n');
 if(next!==old){$('instructions').value=next;queueRender(true);}
}
for(const id of ['bondDialog','atomVisibilityDialog'])
 $(id).addEventListener('close',syncEditorLabels);
$('openBonds').onclick=()=>{if(!lastCif){status('Import a CIF first');return;}$('styleDialog').close();$('atomVisibilityDialog').close();$('seedDialog').close();renderBondChoices();$('bondDialog').show();syncEditorLabels();};
$('closeBonds').onclick=()=>$('bondDialog').close();
$('editBondTab').onclick=()=>setBondMode(false);$('addBondTab').onclick=()=>setBondMode(true);$('addBondRadius').onchange=renderBondChoices;$('addBondSymmetry').onchange=renderBondChoices;
$('bondSearch').oninput=renderBondChoices;$('bondIncludeHydrogen').onchange=renderBondChoices;
$('restoreBonds').onclick=()=>{stableHiddenBonds.clear();hiddenBondKeys.clear();renderBondChoices();queueRender(true);};

let pageRatio='4/3';
const STYLE_KEY='webortep.preferences.v1';
const STYLE_DEFAULTS={solidBondRadius:0.03,bondToHydrogenRadius:0.01,ellipsoidStyle:702,ellipsoidProbability:50,elementColors:{}};
// All new color selections use positive indexed palette entries.
const LEGACY_PALETTE=[{id:0,hex:'#000000',name:'Black'},{id:1,hex:'#ffffff',name:'White'},{id:2,hex:'#ff0000',name:'Red'},{id:3,hex:'#222222',name:'Dark'},{id:4,hex:'#00aa00',name:'Green'},{id:5,hex:'#0000ff',name:'Blue'},{id:6,hex:'#ffff00',name:'Yellow'},{id:7,hex:'#00ffff',name:'Cyan'},{id:8,hex:'#ff00ff',name:'Magenta'},{id:9,hex:'#999999',name:'Gray'},{id:10,hex:'#ff8000',name:'Orange'},{id:11,hex:'#aa66cc',name:'Purple'},{id:12,hex:'#222222',name:'Carbon'},{id:13,hex:'#e5e5e5',name:'Hydrogen'},{id:14,hex:'#b38b70',name:'Boron'},{id:15,hex:'#99cc32',name:'Fluorine'},{id:16,hex:'#ff1cb0',name:'Iridium'},{id:17,hex:'#3333ff',name:'Nitrogen'},{id:18,hex:'#ff3333',name:'Oxygen'},{id:19,hex:'#ff8000',name:'Phosphorus'}];
const defaultPalette={C:12,H:13,B:14,F:15,Ir:16,N:17,O:18,P:19};
function loadPreferences(){try{const obj=JSON.parse(localStorage.getItem(STYLE_KEY)||'{}');if(obj.version!==1)return {styles:structuredClone(STYLE_DEFAULTS),hydrogenMode:'all'};const x=obj.styles||{};return {styles:{...STYLE_DEFAULTS,...x,elementColors:{...(x.elementColors||{})}},hydrogenMode:['all','none','non-carbon'].includes(obj.hydrogenMode)?obj.hydrogenMode:'all'};}catch{return {styles:structuredClone(STYLE_DEFAULTS),hydrogenMode:'all'};}}
let preferences=loadPreferences();
// Migrate old packed-RGB preferences without ever passing negative RGB integers to ORTEP.
for(const [element,value] of Object.entries(preferences.styles.elementColors)){
 if(typeof value==='string' && /^#[0-9a-f]{6}$/i.test(value)){
  const match=WEBORTEP_NAMED_COLORS.find(c=>c.hex.toLowerCase()===value.toLowerCase());
  if(match)preferences.styles.elementColors[element]=match.id;
  else delete preferences.styles.elementColors[element];
 }
}

function savePreferences(){try{localStorage.setItem(STYLE_KEY,JSON.stringify({version:1,...preferences}));}catch(e){status('Browser storage unavailable; settings apply for this session only');}}
function styleFields(){for(const [id,key] of [['solidRadius','solidBondRadius'],['hydrogenRadius','bondToHydrogenRadius'],['ellipsoidStyle','ellipsoidStyle'],['ellipsoidProbability','ellipsoidProbability']])$(id).value=preferences.styles[key];}
function elementChoices(){
 const host=$('elementColorChoices');host.replaceChildren();
 if(!lastCif){host.textContent='Import a CIF to choose element colors.';return;}
 const elements=[...new Set(lastCif.atoms.map(a=>a.element))].sort();
 for(const element of elements){
  const row=document.createElement('div');row.className='colorRow';
  const label=document.createElement('label');label.textContent=element;
  const select=document.createElement('select');
  const current=preferences.styles.elementColors[element];
  const defaultOption=document.createElement('option');defaultOption.value='default';defaultOption.textContent='Original default';select.append(defaultOption);
  // Older numeric overrides remain usable and are not silently discarded.
  if(Number.isInteger(current) && !WEBORTEP_NAMED_COLORS.some(c=>c.id===current)){
   const legacy=document.createElement('option');legacy.value=String(current);
   legacy.textContent='Legacy ORTEP index '+current;select.append(legacy);
  }
  for(const color of WEBORTEP_NAMED_COLORS){
   const opt=document.createElement('option');opt.value=String(color.id);opt.textContent=color.name;select.append(opt);
  }
  select.value=current===undefined?'default':String(current);
  const swatch=document.createElement('span');swatch.className='colorSwatch';
  function updateSwatch(){
   const val=select.value;
   const original=WebOrtepCIF.defaultColorHex(element);
   swatch.style.background=val==='default'?original:/^#[0-9a-f]{6}$/i.test(val)?val:(WEBORTEP_NAMED_COLORS.find(p=>p.id===Number(val))?.hex||LEGACY_PALETTE.find(p=>p.id===Number(val))?.hex||original);
  }
  updateSwatch();
  select.onchange=()=>{
   if(select.value==='default')delete preferences.styles.elementColors[element];
   else preferences.styles.elementColors[element]=Number(select.value);
   updateSwatch();savePreferences();updateGrowth();
  };
  row.append(label,swatch,select);host.append(row);
 }
}
$('openStyles').onclick=()=>{styleFields();elementChoices();$('atomVisibilityDialog').close();$('seedDialog').close();$('bondDialog').close();$('styleDialog').show();};
$('closeStyles').onclick=()=>$('styleDialog').close();
for(const [id,key] of [['solidRadius','solidBondRadius'],['hydrogenRadius','bondToHydrogenRadius'],['ellipsoidStyle','ellipsoidStyle'],['ellipsoidProbability','ellipsoidProbability']])$(id).onchange=()=>{const value=Number($(id).value);if(!Number.isFinite(value)){styleFields();return;}preferences.styles[key]=value;savePreferences();if(lastCif){updateGrowth();}};
$('resetStyles').onclick=()=>{preferences.styles=structuredClone(STYLE_DEFAULTS);styleFields();elementChoices();savePreferences();if(lastCif){updateGrowth();}};
$('hydrogenMode').value=preferences.hydrogenMode;

function status(s){const el=$('status');el.textContent=s;el.hidden=!s;}
function download(name,content,mime){const blob=new Blob([content],{type:mime}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
function syncFields(){ $('scale').value=Number(view.scale.toFixed(3));$('panx').value=Number(view.x.toFixed(2));$('pany').value=Number(view.y.toFixed(2)); }
function syncPageAspect(){if(parsed){const p=WebOrtepVector.exportPage(parsed,pageRatio);$('figure').style.aspectRatio=`${p.width} / ${p.height}`;}else{$('figure').style.aspectRatio=pageRatio==='original'?'4 / 3':pageRatio.replace('/',' / ');}}
function refresh(){syncPageAspect();$('zoomValue').textContent=Math.round(view.scale*100)+'%';if(!parsed)return;const svg=WebOrtepVector.svg(parsed,view,pageRatio);$('figure').innerHTML=svg;syncFields();}
function reset(){view={scale:1,x:0,y:0};refresh();}
function rotationFields(){for(const axis of ['x','y','z'])$('rot'+axis).textContent=Number(rotation[axis].toFixed(2))+'°';}
$('pageRatio').onchange=()=>{pageRatio=$('pageRatio').value;syncPageAspect();refresh();};
document.querySelectorAll('[data-zoom-step]').forEach(button=>button.addEventListener('click',()=>{
 const next=Math.max(0.2,Math.min(5,view.scale*(1+Number(button.dataset.zoomStep)/100)));
 view.scale=next;refresh();
}));
$('resetRotation').onclick=()=>{rotation={x:0,y:0,z:0};rotationSteps=[];rotationFields();status('Rotation reset');queueRender(true);};
document.querySelectorAll('[data-rotate-axis]').forEach(button=>button.addEventListener('click',()=>{const axis=button.dataset.rotateAxis;const delta=Number(button.dataset.rotateStep);rotation[axis]=+(rotation[axis]+delta).toFixed(2);addStep(({x:1,y:2,z:3})[axis],delta);rotationFields();queueRender(true);}));
function addStep(axis,deg){if(!Number.isFinite(deg)||Math.abs(deg)<0.0001)return;const last=rotationSteps.at(-1);if(last&&last.axis===axis)last.deg+=deg;else rotationSteps.push({axis,deg});}
let visibleParts=new Set();
let showNegativePartEquivalents=new Map();
function isHydrogen(atom){return WebOrtepCIF.elementNumber(atom.element)===1;}
function hydrogenAllowed(atom,mode){
 if(!isHydrogen(atom))return true;
 if(mode==='all')return true;
 if(mode==='none')return false;
 const parent=lastCif.hydrogenParents?.parents[atom.label];
 const parentAtom=lastCif.atoms.find(a=>a.label===parent);
 return !parentAtom || WebOrtepCIF.elementNumber(parentAtom.element)!==6;
}

function resetRotationForImport(){rotation={x:0,y:0,z:0};rotationSteps=[];rotationFields();}
function showDisorder(){
 const d=lastCif.disorder, panel=$('disorderPanel'),choices=$('disorderChoices');
 panel.hidden=d.parts.length===1&&d.parts[0]===0;
 $('disorderSource').textContent=d.source;
 choices.replaceChildren();
 for(const part of d.parts){
   const label=document.createElement('label');label.style.display='block';
   const cb=document.createElement('input');cb.type='checkbox';cb.checked=visibleParts.has(part);
   cb.onchange=()=>{if(cb.checked)visibleParts.add(part);else visibleParts.delete(part);updateGrowth();};
   const count=lastCif.atoms.filter(a=>d.assignments[a.label]?.part===part).length;
   label.append(cb,document.createTextNode(` Part ${part} (${count} atoms)`));choices.append(label);
   if(part<0){
     const sub=document.createElement('label');sub.style.display='block';sub.style.marginLeft='1.5em';
     const eq=document.createElement('input');eq.type='checkbox';eq.checked=showNegativePartEquivalents.get(part)!==false;
     eq.onchange=()=>{showNegativePartEquivalents.set(part,eq.checked);updateGrowth();if($('atomVisibilityDialog').open)renderAtomVisibilityChoices();};
     sub.append(eq,document.createTextNode(' Show symmetry equivalents'));choices.append(sub);
   }
 }
}
function visibleSeedAtoms(){
 if(!lastCif)return [];
 return lastCif.atoms.filter(a=>visibleParts.has(lastCif.disorder.assignments[a.label]?.part??0)&&hydrogenAllowed(a,$('hydrogenMode').value)&&!hiddenAtomLabels.has(a.label));
}
function updateSeedUI(){
 $('seedPickerRow').hidden=$('growthMode').value!=='seed-grow';
 $('seedAtom').value=seedSelection;
 $('seedSelected').textContent=seedSelection||'Choose a seed';
}
function renderSeedChoices(){
 const atoms=visibleSeedAtoms();
 const search=$('seedSearch').value.trim().toLowerCase();
 const all=$('seedShowAll').checked;
 const preferred=atoms.filter(a=>!['C','H','N','O','F'].includes(a.element.toUpperCase()));
 const counts=new Map();const fallback=atoms.filter(a=>{const el=a.element.toUpperCase();if(!['C','N','O','F'].includes(el))return false;const n=counts.get(el)||0;counts.set(el,n+1);return n<3;});
 const shortlist=all?atoms:(preferred.length?preferred:fallback);
 $('seedHint').textContent=preferred.length?'Showing non-C/H/N/O/F atoms first.':'Showing up to three C, N, O, F atoms per element.';
 const matches=shortlist.filter(a=>a.label.toLowerCase().includes(search));
 const results=$('seedResults');results.replaceChildren();
 for(const atom of matches){
   const b=document.createElement('button');b.type='button';b.textContent=atom.label;
   if(atom.label===seedSelection)b.classList.add('selected');
   b.onclick=()=>{seedSelection=atom.label;updateSeedUI();$('seedDialog').close();updateGrowth();};
   results.append(b);
 }
 $('seedCount').textContent=`${matches.length} of ${atoms.length} visible atoms shown`;
 if(!matches.length){const empty=document.createElement('p');empty.className='hint';empty.textContent='No matching atoms. Try Show all elements or another search.';results.append(empty);}
}
function updateHiddenCount(){
 const n=hiddenAtomLabels.size+hiddenInstanceKeys.size;
 $('hiddenCount').textContent=n?`${n} hidden`:'All atoms shown';
}
function renderAtomVisibilityChoices(){
 const results=$('atomVisibilityResults');results.replaceChildren();
 if(!lastCif)return;
 const search=$('atomVisibilitySearch').value.trim().toLowerCase();
 const onlyHidden=$('atomVisibilityOnlyHidden').checked;
 const mode=$('growthMode').value;
 const matches=lastCif.atoms.filter(a=>{
   const ids=grownAtomInstances.get(a.label)||[];
   return (!onlyHidden||hiddenAtomLabels.has(a.label)||!hydrogenAllowed(a,$('hydrogenMode').value)||ids.some(id=>effectiveInstanceHidden(a,id)))&&(`${a.label} ${a.element}`).toLowerCase().includes(search);
 });
 for(const atom of matches){
  const row=document.createElement('div');row.className='atomVisibilityItem';
  const unavailable=!hydrogenAllowed(atom,$('hydrogenMode').value);
  if(unavailable){row.classList.add('unavailable');row.title='Hidden by Hydrogen display setting';}
  const master=document.createElement('label');master.className='atomVisibilityMaster';
  const cb=document.createElement('input');cb.type='checkbox';cb.checked=!unavailable&&!hiddenAtomLabels.has(atom.label);cb.disabled=unavailable;
  cb.onchange=()=>{if(cb.checked)hiddenAtomLabels.delete(atom.label);else hiddenAtomLabels.add(atom.label);updateHiddenCount();updateGrowth();renderAtomVisibilityChoices();};
  master.append(cb,document.createTextNode(atom.label));master.title='Show entire CIF site '+atom.label;
  row.append(master);
  if(!unavailable){
   const ids=grownAtomInstances.get(atom.label)||[];
   const homeIndex=orderedInputAtoms().findIndex(a=>a.label===atom.label)+1;
   const home=homeIndex*100000+55501;
   const copies=ids.filter(id=>id!==home);
   if(copies.length){
     const group=document.createElement('span');group.className='atomVisibilityInstances';
     for(const [index,id] of [[0,home],...copies.map((id,i)=>[i+1,id])]){
       const label=document.createElement('label');label.className='atomVisibilityInstance';
       const input=document.createElement('input');input.type='checkbox';input.checked=!effectiveInstanceHidden(atom,id);
       const part=lastCif.disorder.assignments[atom.label]?.part??0;
       const bulkSuppressed=index!==0&&part<0&&showNegativePartEquivalents.get(part)===false;
       input.disabled=bulkSuppressed||hiddenAtomLabels.has(atom.label);
       input.onchange=()=>{const key=instanceKey(atom.label,id);if(input.checked)hiddenInstanceKeys.delete(key);else hiddenInstanceKeys.add(key);updateHiddenCount();updateGrowth();renderAtomVisibilityChoices();};
       label.append(input,document.createTextNode(index===0?'O':'S'+index));
       label.title=(index===0?'Original asymmetric-unit site':'Symmetry-generated instance')+' · ADC '+id+(bulkSuppressed?' · hidden by negative-PART setting':'');
       group.append(label);
     }
     row.append(group);
   }
  }
  results.append(row);
 }
 $('atomVisibilityMatches').textContent=`${matches.length} of ${lastCif.atoms.length} atoms`;
}
$('chooseVisibleAtoms').onclick=()=>{if(!lastCif){status('Import a CIF first');return;}$('atomVisibilitySearch').value='';$('atomVisibilityOnlyHidden').checked=false;renderAtomVisibilityChoices();$('styleDialog').close();$('seedDialog').close();$('bondDialog').close();$('atomVisibilityDialog').show();syncEditorLabels();};
$('closeAtomVisibility').onclick=()=>$('atomVisibilityDialog').close();
$('atomVisibilitySearch').oninput=renderAtomVisibilityChoices;
$('atomVisibilityOnlyHidden').onchange=renderAtomVisibilityChoices;
$('showAllAtoms').onclick=()=>{hiddenAtomLabels.clear();hiddenAtomInstances.clear();hiddenInstanceKeys.clear();updateHiddenCount();renderAtomVisibilityChoices();updateGrowth();};
$('chooseSeed').onclick=()=>{$('seedSearch').value='';$('seedShowAll').checked=false;renderSeedChoices();$('styleDialog').close();$('atomVisibilityDialog').close();$('bondDialog').close();$('seedDialog').showModal();$('seedSearch').focus();};
$('closeSeed').onclick=()=>$('seedDialog').close();
$('seedSearch').oninput=renderSeedChoices;
$('seedShowAll').onchange=renderSeedChoices;
function updateGrowth(preserveRotation=false){
 updateSeedUI();
 if(!lastCif)return;
 try{
   const filtered={...lastCif,atoms:lastCif.atoms.filter(a=>visibleParts.has(lastCif.disorder.assignments[a.label]?.part??0)&&hydrogenAllowed(a,$('hydrogenMode').value)&&!hiddenAtomLabels.has(a.label))};
   if(!filtered.atoms.length)throw Error('Select at least one visible disorder part');
   const signature=JSON.stringify([filtered.atoms.map(a=>a.label),$('growthMode').value,seedSelection]);
   if(bondStructureSignature!==signature){grownAtomInstances.clear();generatedBonds=[];sortedBondInventory=[];bondSortDirty=true;hiddenBondKeys.clear();bondStructureSignature=signature;}
   const ordered=[...filtered.atoms].sort((a,b)=>WebOrtepCIF.elementNumber(a.element)-WebOrtepCIF.elementNumber(b.element));
   syncHiddenAtomInstances(ordered);
   for(const b of stableHiddenBonds.values()){const resolve=k=>{const i=k.lastIndexOf(':'),n=ordered.findIndex(a=>a.label===k.slice(0,i))+1;return n?n*100000+Number(k.slice(i+1)):null;};const a=resolve(b.a),c=resolve(b.b);if(a&&c)hiddenBondKeys.add(bondKey(a,c));}
   const candidate=centroidCandidates.find(c=>c.id===selectedCentroidId)||null;
   const labels=new Set(filtered.atoms.map(a=>a.label));
   const selectedCentroid=candidate&&labels.has(candidate.metal)&&candidate.ring.every(label=>labels.has(label))?candidate:null;
   if(candidate&&!selectedCentroid)status('Centroid unavailable: its metal or ring atoms are hidden by current visibility settings.');
   // The explicit centroid bond is added by the instruction writer. Suppress
   // only native ORTEP bonds from this metal to the selected ring carbons.
   centroidHiddenBondKeys=new Set();
   if(selectedCentroid){
     const grouped=[...filtered.atoms].sort((a,b)=>WebOrtepCIF.elementNumber(a.element)-WebOrtepCIF.elementNumber(b.element));
     const address=label=>{const i=grouped.findIndex(a=>a.label===label);return i<0?null:(i+1)*100000+55501;};
     const m=address(selectedCentroid.metal);
     for(const label of selectedCentroid.ring){const c=address(label);if(m&&c)centroidHiddenBondKeys.add(bondKey(m,c));}
   }
   activeManual=resolveManual(ordered);bondPopulationReady=false;if($('bondDialog').open)renderBondChoices();
   const result=WebOrtepCIF.toInstructions(filtered,{manualBonds:activeManual,centroid:selectedCentroid,contents:$('growthMode').value,seedLabel:(filtered.atoms.some(a=>a.label===seedSelection)?seedSelection:filtered.atoms[0].label),styles:preferences.styles,editorLabels:editorsNeedLabels(),hiddenAtomInstances:[...hiddenAtomInstances],excludedNegativeParts:[...showNegativePartEquivalents].filter(([part,show])=>part<0&&!show).map(([part])=>part)});
   $('instructions').value=result.instructions;if(!preserveRotation)resetRotationForImport();
   $('cifSummary').textContent=`${filtered.atoms.length}/${lastCif.atoms.length} visible atoms · H: ${filtered.atoms.filter(isHydrogen).length}/${lastCif.atoms.filter(isHydrogen).length} · ${lastCif.symops.length} symmetry operations · ${result.warnings.join('; ')}`;
   queueRender(true);
 }catch(err){status('Selection settings: '+err.message);}
}
function selectCifBlock(index){
 const item=cifBlocks[index];if(!item)return;
 try{
  lastCif=WebOrtepCIF.parse(item.text);manualBonds.clear();stableHiddenBonds.clear();activeManual=[];displayedAtoms.clear();bondPopulationReady=false;
  visibleParts=new Set(lastCif.disorder.parts);showNegativePartEquivalents=new Map();hiddenAtomInstances.clear();hiddenInstanceKeys.clear();grownAtomInstances.clear();refreshCentroidCandidates();seedSelection='';hiddenAtomLabels.clear();hiddenBondKeys.clear();generatedBonds=[];sortedBondInventory=[];bondSortDirty=true;bondStructureSignature=null;updateHiddenCount();
  $('growthMode').value='aunit';$('centroidSelect').disabled=false;showDisorder();updateGrowth();elementChoices();
  status(`Loaded structure ${index+1}: ${item.name}. Rendering…`);
 }catch(err){$('cifSummary').textContent='Import failed: '+err.message;status('CIF import error: '+err.message);}
}
$('structureSelect').onchange=()=>selectCifBlock(Number($('structureSelect').value));
async function importCifFile(file){
 if(!file)return;
 try{
  const text=await file.text();
  const blocks=WebOrtepCIF.listBlocks(text);
  if(!blocks.length)throw Error('No CIF data blocks found');
  cifBlocks=blocks;
  const select=$('structureSelect');select.replaceChildren();
  cifBlocks.forEach((block,i)=>{const opt=document.createElement('option');opt.value=String(i);opt.textContent=`${i+1}. ${block.name}`;select.append(opt);});
  $('structurePanel').hidden=cifBlocks.length<2;
  select.value='0';selectCifBlock(0);
 }catch(err){$('cifSummary').textContent='Import failed: '+err.message;status('CIF import error: '+err.message);}
}
$('cifFile').onchange=async e=>{
 const input=e.currentTarget,file=input.files?.[0];
 try{await importCifFile(file);}finally{input.value='';}
};
// Drag-and-drop uses the same CIF import path as the file picker.
// Only file drops are intercepted; ordinary text drag-and-drop is unaffected.
const cifDropZone=$('cifDropZone');
let fileDragDepth=0;
function hasDraggedFiles(e){return Array.from(e.dataTransfer?.types||[]).includes('Files');}
function clearCifDrop(){fileDragDepth=0;cifDropZone.classList.remove('dragActive');}
document.addEventListener('dragenter',e=>{
 if(!hasDraggedFiles(e))return;
 e.preventDefault();fileDragDepth++;cifDropZone.classList.add('dragActive');
});
document.addEventListener('dragover',e=>{
 if(!hasDraggedFiles(e))return;
 e.preventDefault();e.dataTransfer.dropEffect='copy';
});
document.addEventListener('dragleave',e=>{
 if(!hasDraggedFiles(e))return;
 fileDragDepth=Math.max(0,fileDragDepth-1);
 if(!fileDragDepth)cifDropZone.classList.remove('dragActive');
});
document.addEventListener('drop',async e=>{
 if(!hasDraggedFiles(e))return;
 e.preventDefault();clearCifDrop();
 const files=Array.from(e.dataTransfer.files||[]);
 if(files.length!==1){status('Drop one CIF file at a time');return;}
 const file=files[0];
 if(!/\.(cif|mcif|txt)$/i.test(file.name)){status('Drop a .cif, .mcif, or .txt CIF file');return;}
 await importCifFile(file);
});
window.addEventListener('blur',clearCifDrop);
$('growthMode').onchange=()=>{updateSeedUI();updateGrowth();};
$('hydrogenMode').onchange=()=>{preferences.hydrogenMode=$('hydrogenMode').value;savePreferences();if($('atomVisibilityDialog').open)renderAtomVisibilityChoices();updateGrowth();};

$('file').onchange=async e=>{const input=e.currentTarget,f=input.files?.[0];if(!f)return;try{$('instructions').value=await f.text();resetRotationForImport();status('Loaded '+f.name);}finally{input.value='';}};
function queueRender(final=false){
 const instructions=$('instructions').value;
 if(!instructions.trim()){status('Load instructions first');return;}
 let prepared;
 try{prepared=WebOrtepRotation.apply(instructions,rotationSteps);}catch(e){status(e.message);return;}
 $('exportEPS').disabled=true;$('exportSVG').disabled=true;
 const revision=++desiredRevision;
 // Only one in-flight render. Coalesce subsequent moves into the latest state.
 queuedRotation={prepared,final,angles:{...rotation},revision};
 startNextRender();
}
function ensureWorker(){
 if(activeWorker)return activeWorker;
 const worker=new Worker('./renderer-worker.js?v=0.6.2b');
 activeWorker=worker;
 worker.onmessage=({data})=>{
   const job=inFlight;
   if(!job || data.id!==job.id)return;
   inFlight=null;
   $('render').disabled=false;
   $('log').textContent=data.log||'';
   if(data.ok&&job.revision===desiredRevision){
     const log=data.log||'';const m=[...log.matchAll(/WEBORTEP_DISPLAY_ATOMS([^\r\n]*)/g)].pop();
     const population=Array.isArray(data.population)?data.population:m?m[1].trim().split(/\s+/).map(Number):null;
     if(population!==null){displayedAtoms=new Set(population.filter(id=>orderedInputAtoms()[Math.floor(id/100000)-1]));bondPopulationReady=true;}
     else {bondPopulationReady=false;displayedAtoms.clear();}
     updateBondTrace(log);updateGrownAtoms(log);if($('bondDialog').open)renderBondChoices();
   }
   if(!data.ok){status('ORTEP render failed: '+data.error);startNextRender();return;}
   try{
     // Show intermediate frames while dragging, even if newer mouse positions exist.
     // A pending final frame always takes precedence over an older intermediate frame.
     const show=job.final || (rotating!==null && !queuedRotation?.final);
     if(show){
       const nextEPS=new TextDecoder('latin1').decode(data.eps);
       const nextParsed=WebOrtepVector.parse(nextEPS);
       rawEPS=nextEPS;parsed=nextParsed;refresh();
       completedRevision=job.revision;
       status('');
       $('stats').textContent=`${parsed.paths.length.toLocaleString()} paths`;
       // Exports are enabled only for a completed final orientation.
       $('exportEPS').disabled=!job.final;
       $('exportSVG').disabled=!job.final;
     }
   }catch(e){status('EPS preview error: '+e.message);}
   startNextRender();
 };
 worker.onerror=e=>{
   status('Worker error: '+e.message);
   inFlight=null;worker.terminate();activeWorker=null;
   $('render').disabled=false;
 };
 return worker;
}
function startNextRender(){
 if(inFlight || !queuedRotation)return;
 const job=queuedRotation;queuedRotation=null;
 job.id=++nextJobId;inFlight=job;
 $('render').disabled=true;
 ensureWorker().postMessage({id:job.id,instructions:job.prepared,hiddenBonds:[...new Set([...hiddenBondKeys,...centroidHiddenBondKeys])]});
}
$('render').onclick=()=>queueRender(true);
$('fit').onclick=reset;
$('fitPage').onclick=()=>{if(!parsed)return;syncPageAspect();refresh();status('Page fitted to display');};
$('fitMolecule').onclick=()=>{if(!parsed)return;view=WebOrtepVector.fitMolecule(parsed,pageRatio);refresh();status('Molecule fitted to export page');};
for(const [id,key] of [['scale','scale'],['panx','x'],['pany','y']])$(''+id).onchange=()=>{view[key]=Number($(id).value);view=WebOrtepVector.clampView(view);refresh();};
$('exportEPS').onclick=()=>{if(parsed)download('webortep.eps',WebOrtepVector.transformedEPS(rawEPS,parsed,view,pageRatio),'application/postscript');};
$('exportSVG').onclick=()=>{if(parsed)download('webortep.svg',WebOrtepVector.svg(parsed,view,pageRatio),'image/svg+xml');};
function svgPoint(e){const svg=$('figure').querySelector('svg');const p=svg.createSVGPoint();p.x=e.clientX;p.y=e.clientY;return p.matrixTransform(svg.getScreenCTM().inverse());}
let dragging=null;
$('figure').addEventListener('pointerdown',e=>{
 if(!parsed||e.button!==0)return;
 if(e.shiftKey){dragging={x:e.clientX,y:e.clientY,vx:view.x,vy:view.y};}
 else{rotating={x:e.clientX,y:e.clientY,base:{...rotation},steps:rotationSteps.map(s=>({...s})),mode:e.ctrlKey?'z':'xy',moved:false};}
 $('figure').setPointerCapture(e.pointerId);
});
$('figure').addEventListener('pointermove',e=>{
 if(rotating){const r=$('figure').getBoundingClientRect();const dx=(e.clientX-rotating.x)/Math.max(r.width,1),dy=(e.clientY-rotating.y)/Math.max(r.height,1);
  if(Math.abs(dx)+Math.abs(dy)>0.002)rotating.moved=true;
  // ORTEP's experimentally verified display convention: horizontal drag -> X,
  // vertical drag -> Y. Ctrl+horizontal drag -> Z (mode fixed at pointerdown).
  // Keep sequential 502 cards; do not change ORTEP's rotation mathematics.
  if(rotating.mode==='z'){
   const nextZ=+(rotating.base.z-dx*180).toFixed(2);
   addStep(3,nextZ-rotation.z);rotation.z=nextZ;
  }else{
   const nextX=+(rotating.base.x-dx*180).toFixed(2);
   const nextY=+(rotating.base.y+dy*180).toFixed(2);
   addStep(1,nextX-rotation.x);addStep(2,nextY-rotation.y);
   rotation.x=nextX;rotation.y=nextY;
  }
  rotationFields();if(rotating.moved){const now=performance.now();if(now-lastDragRender>=DRAG_INTERVAL_MS){lastDragRender=now;queueRender(false);}}return;}
 if(!dragging||!parsed)return;
 const b=WebOrtepVector.pageBox(parsed,pageRatio),r=$('figure').getBoundingClientRect(),pxPerUnit=Math.min(r.width/(b[2]-b[0]),r.height/(b[3]-b[1]));
 view.x=dragging.vx+(e.clientX-dragging.x)/pxPerUnit;view.y=dragging.vy+(e.clientY-dragging.y)/pxPerUnit;refresh();
});
function endPointer(){
 if(rotating){const moved=rotating.moved;rotating=null;if(moved)queueRender(true);}
 dragging=null;
}
$('figure').addEventListener('pointerup',endPointer);$('figure').addEventListener('pointercancel',()=>{if(rotating){rotation=rotating.base;rotationSteps=rotating.steps;rotationFields();rotating=null;queueRender(true);}dragging=null;});
$('figure').addEventListener('wheel',e=>{if(!parsed)return;e.preventDefault();const point=svgPoint(e),ax=point.x,ay=point.y;const old=view.scale,next=Math.max(.2,Math.min(5,old*Math.exp(-e.deltaY*.001)));view.x=ax-(next/old)*(ax-view.x);view.y=ay-(next/old)*(ay-view.y);view.scale=next;refresh();},{passive:false});
syncPageAspect();
