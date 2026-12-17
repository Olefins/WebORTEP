/* Sequential ORTEP 502 rotations; supports 506 best-view CIFTEP files. */
(function(root){
'use strict';
function card(axis,angle){
  if(![1,2,3].includes(axis)||!Number.isFinite(angle))throw Error('Invalid axis/angle');
  return '      502'+String(axis).padStart(9)+angle.toFixed(4).padStart(9)+String(0).padStart(9);
}
function instructionNumber(line){
  // ORTEP standard instruction cards: LA in columns 1-3, instruction in 4-9.
  // A continuation card has a blank instruction field.
  if(!/^(?:\s*|\s*[0-3]\s*)$/.test(line.slice(0,3)))return null;
  const field=line.slice(3,9);
  return /^\s*-?\d+\s*$/.test(field)?Number(field):null;
}
function apply(source,steps=[]){
  if(!Array.isArray(steps))throw Error('Expected sequential rotation steps');
  const inserted=[];
  for(const s of steps){
    if(!s||![1,2,3].includes(s.axis)||!Number.isFinite(s.deg))throw Error('Invalid rotation step');
    if(Math.abs(s.deg)>3600)throw Error('Rotation step too large');
    if(Math.abs(s.deg)>=1e-7)inserted.push(card(s.axis,s.deg));
  }
  const normalized=source.replace(/\r\n?/g,'\n');
  if(!inserted.length)return normalized;
  const lines=normalized.split('\n');
  // CIFTEP's 506 has continuation records. The first 604 follows the entire
  // orientation block, making it a safe insertion point for extra rotations.
  let idx=lines.findIndex(l=>instructionNumber(l)===604);
  if(idx<0){
    // For other valid instruction sets, append after the final 502 or 506
    // and its continuation cards, before drawing starts.
    const last=lines.reduce((acc,l,i)=>[501,502,505,506].includes(instructionNumber(l))?i:acc,-1);
    if(last>=0){
      idx=last+1;
      while(idx<lines.length && /^\s*[0-3]\s*$/.test(lines[idx].slice(0,3)) && !lines[idx].slice(3,9).trim())idx++;
    }else{
      idx=lines.findIndex(l=>[704,705,811,812,821,822,202,-1].includes(instructionNumber(l)));
      if(idx<0)throw Error('Could not find a safe insertion point for ORTEP rotations');
    }
  }
  lines.splice(idx,0,...inserted);
  return lines.join('\n');
}
root.WebOrtepRotation={apply,card,instructionNumber};
})(typeof module==='object'&&module.exports?module.exports:globalThis);
