/* WebORTEP 0.4: small-molecule CIF reader and experimental ORTEP instruction generator.
   Parsing is independent of the ORTEP drawing engine; ORTEP remains authoritative for geometry. */
(function(root){'use strict';
function tokens(src){
 src=src.replace(/\r\n?/g,'\n');const out=[];let i=0,bol=true;
 while(i<src.length){
  const c=src[i];if(/\s/.test(c)){bol=c==='\n'?true:(bol&&/\s/.test(c));i++;continue;}
  if(c==='#'){while(i<src.length&&src[i]!=='\n')i++;continue;}
  if(c===';'&&bol){i++;let start=i;let end=src.indexOf('\n;',i);if(end<0)throw Error('Unterminated CIF semicolon text');out.push(src.slice(start,end));i=end+2;while(i<src.length&&src[i]!=='\n')i++;bol=false;continue;}
  bol=false;
  if(c==='\''||c==='"'){const quote=c;let start=++i;while(i<src.length){if(src[i]===quote&&(i+1===src.length||/\s/.test(src[i+1])))break;i++;}if(i>=src.length)throw Error('Unterminated CIF quoted value');out.push(src.slice(start,i));i++;continue;}
  let start=i;while(i<src.length&&!/\s/.test(src[i]))i++;out.push(src.slice(start,i));
 }
 return out;
}
function parseBlock(src){const t=tokens(src),scalars={},loops=[];let i=0;
 while(i<t.length){const key=t[i].toLowerCase();if(key==='loop_'){
  i++;const cols=[];while(i<t.length&&t[i].startsWith('_'))cols.push(t[i++].toLowerCase());if(!cols.length)throw Error('Empty CIF loop');
  const values=[];while(i<t.length){const v=t[i],l=v.toLowerCase();if(l==='loop_'||l.startsWith('data_')||l.startsWith('save_')||v.startsWith('_')||l==='stop_')break;values.push(v);i++;}
  if(values.length%cols.length)throw Error('Incomplete CIF loop '+cols[0]);const rows=[];for(let j=0;j<values.length;j+=cols.length){const r={};cols.forEach((c,k)=>r[c]=values[j+k]);rows.push(r);}loops.push({cols,rows});
 }else if(key.startsWith('_')){if(i+1>=t.length)throw Error('Missing CIF value for '+key);scalars[key]=t[i+1];i+=2;}else{i++;}}
 return {scalars,loops};
}
function number(v){if(v==null||v==='?'||v==='.')return NaN;return Number(String(v).replace(/\(\d+\)$/,''));}
function get(row,...keys){for(const k of keys){if(row[k.toLowerCase()]!=null)return row[k.toLowerCase()];}return undefined;}
function listBlocks(src){const normalized=src.replace(/\r\n?/g,'\n');const matches=[...normalized.matchAll(/^data_([^\r\n]*)/gmi)];if(!matches.length)return [{name:'Structure 1',text:normalized}];return matches.map((m,i)=>({name:m[1].trim()||`Structure ${i+1}`,text:normalized.slice(m.index,i+1<matches.length?matches[i+1].index:undefined)}));}
function parse(src){const blocks=listBlocks(src).map(b=>b.text);let block,blockSource;
 for(const b of blocks){const x=parseBlock(b);if(x.loops.some(l=>l.cols.includes('_atom_site_fract_x'))){block=x;blockSource=b;break;}}
 if(!block)throw Error('No fractional-coordinate atom loop found');
 const s=block.scalars;const cell=['a','b','c'].map(x=>number(s['_cell_length_'+x])).concat(['alpha','beta','gamma'].map(x=>number(s['_cell_angle_'+x])));
 if(cell.some(x=>!Number.isFinite(x)||x<=0))throw Error('Incomplete unit-cell parameters');
 const atomLoop=block.loops.find(l=>l.cols.includes('_atom_site_fract_x'));
 const anisoLoop=block.loops.find(l=>l.cols.includes('_atom_site_aniso_label'));
 const anis=new Map((anisoLoop?.rows||[]).map(r=>[get(r,'_atom_site_aniso_label'),r]));
 const atoms=atomLoop.rows.map(r=>{
  const label=get(r,'_atom_site_label');if(!label||label==='?')throw Error('Atom without label');
  const element=get(r,'_atom_site_type_symbol')||label.match(/^[A-Za-z]+/)?.[0]||'C';
  const xyz=['x','y','z'].map(k=>number(get(r,'_atom_site_fract_'+k)));
  if(xyz.some(x=>!Number.isFinite(x)))throw Error('Invalid coordinates for '+label);
  const a=anis.get(label);const u=a?['11','22','33','12','13','23'].map(k=>number(get(a,'_atom_site_aniso_u_'+k))):null;
  const uiso=number(get(r,'_atom_site_u_iso_or_equiv'));
  return {label,element,xyz,occupancy:number(get(r,'_atom_site_occupancy')),u:u&&u.every(Number.isFinite)?u:null,uiso,disorderGroup:get(r,'_atom_site_disorder_group'),disorderAssembly:get(r,'_atom_site_disorder_assembly')};
 });
 const symloop=block.loops.find(l=>l.cols.includes('_space_group_symop_operation_xyz')||l.cols.includes('_symmetry_equiv_pos_as_xyz'));
 let symops=(symloop?.rows||[]).map(r=>get(r,'_space_group_symop_operation_xyz','_symmetry_equiv_pos_as_xyz').replace(/\s+/g,'').toLowerCase());
 let symmetrySource='explicit CIF operations';
 if(!symops.length){
   const groups=root.WebOrtepSpacegroups||globalThis.WebOrtepSpacegroups;
   if(!groups)throw Error('Space-group database not loaded');
   const normalize=s=>String(s||'').toLowerCase().replace(/[\s_\u2212]/g,'').replace(/['"]/g,'');
   const hall=get(s,'_space_group_name_hall','_symmetry_space_group_name_hall');
   const hm=get(s,'_space_group_name_h-m_alt','_symmetry_space_group_name_h-m');
   const numberSG=number(get(s,'_space_group_it_number','_symmetry_int_tables_number'));
   let candidates=[];
   if(hall&&hall!=='?')candidates=groups.filter(g=>normalize(g.hall)===normalize(hall));
   if(!candidates.length&&hm&&hm!=='?')candidates=groups.filter(g=>normalize(g.hm)===normalize(hm)||normalize(g.xhm)===normalize(hm));
   if(!candidates.length&&Number.isInteger(numberSG))candidates=groups.filter(g=>g.n===numberSG);
   if(!candidates.length)throw Error('Cannot resolve space group; provide explicit CIF symmetry operations or a recognized Hall/H-M symbol or IT number');
   if(candidates.length>1){
     // Do not silently choose a setting that may change atomic geometry.
     const unique=new Set(candidates.map(g=>g.ops.join('|')));
     if(unique.size>1)throw Error('Ambiguous space-group setting ('+candidates.length+' choices). Supply explicit symmetry operations or a Hall symbol.');
   }
   symops=candidates[0].ops;
   symmetrySource='Gemmi table: '+candidates[0].xhm;
 }
 return {cell,atoms,symops,symmetrySource,disorder:extractDisorder(blockSource,atoms),hydrogenParents:extractHydrogenParents(blockSource,atoms,cell)};
}

function extractDisorder(src,atoms){
 const atomKeys=new Map(atoms.map(a=>[a.label.toUpperCase(),a.label]));
 const assignments=new Map();let source='CIF disorder groups';
 for(const a of atoms){
   const v=String(a.disorderGroup??'.').trim();
   const part=/^[+-]?\d+$/.test(v)?Number(v):0;
   const assembly=(!a.disorderAssembly||['.','?'].includes(a.disorderAssembly))?null:a.disorderAssembly;
   assignments.set(a.label,{part,assembly});
 }
 // SHELXL embeds the complete .res as a semicolon-delimited CIF text field.
 // Respect PART state across non-atom instructions and ignore Q peaks.
 const match=src.replace(/\r\n?/g,'\n').match(/(?:^|\n)\s*_shelx_res_file\s*\n;([^]*?)\n;/i);
 let matched=0;
 if(match){
   let part=0;const seen=new Set();
   for(let line of match[1].split('\n')){
     line=line.trim();
     const directive=line.match(/^PART\s+([+-]?\d+)(?:\s|$)/i);
     if(directive){part=Number(directive[1]);continue;}
     const fields=line.split(/\s+/);
     if(fields.length<5||!atomKeys.has(fields[0].toUpperCase()))continue;
     if(!/^[+-]?\d+$/.test(fields[1])||!fields.slice(2,5).every(v=>Number.isFinite(Number(v))))continue;
     const label=atomKeys.get(fields[0].toUpperCase());
     if(seen.has(label))continue;
     seen.add(label);matched++;
     assignments.set(label,{...assignments.get(label),part});
   }
   if(matched)source='embedded SHELXL .res ('+matched+' labels matched; others use CIF fallback)';
 }
 const parts=[...new Set([...assignments.values()].map(x=>x.part))].sort((a,b)=>a-b);
 return {assignments:Object.fromEntries(assignments),parts,source};
}

// Hydrogen attachment is drawing metadata only; ORTEP remains responsible for bonds.
// Prefer SHELXL .res atom ordering, where an H normally follows its parent heavy atom.
// For CIFs without a matching .res entry, use the closest non-H site (minimum image).
function extractHydrogenParents(src,atoms,cell){
 const byLabel=new Map(atoms.map(a=>[a.label.toUpperCase(),a]));
 const isH=a=>elementNumber(a.element)===1;
 const parents={};let resMatched=0;
 const match=src.replace(/\r\n?/g,'\n').match(/(?:^|\n)\s*_shelx_res_file\s*\n;([^]*?)\n;/i);
 if(match){
   let previousHeavy=null;let continuation=false;
   for(const raw of match[1].split('\n')){
     const line=raw.trim();
     if(!line||line.startsWith('!'))continue;
     if(continuation){continuation=line.endsWith('=');continue;}
     const fields=line.split(/\s+/);
     const a=byLabel.get(fields[0].toUpperCase());
     if(a&&fields.length>=5&&/^[+-]?\d+$/.test(fields[1])&&fields.slice(2,5).every(v=>Number.isFinite(Number(v)))){
       if(isH(a)){
         if(previousHeavy){parents[a.label]=previousHeavy.label;resMatched++;}
       }else previousHeavy=a;
     }
     continuation=line.endsWith('=');
   }
 }
 // Convert fractional displacements into Cartesian squared distances, using
 // the full triclinic cell metric (not independent axis lengths).
 const [a,b,c,alpha,beta,gamma]=cell;
 const rad=Math.PI/180,ca=Math.cos(alpha*rad),cb=Math.cos(beta*rad),cg=Math.cos(gamma*rad);
 function d2(p,q){
   let best=Infinity;
   for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++){
     const x=p.xyz[0]-q.xyz[0]+i,y=p.xyz[1]-q.xyz[1]+j,z=p.xyz[2]-q.xyz[2]+k;
     const d=a*a*x*x+b*b*y*y+c*c*z*z+2*a*b*cg*x*y+2*a*c*cb*x*z+2*b*c*ca*y*z;
     if(d<best)best=d;
   }
   return best;
 }
 const heavy=atoms.filter(a=>!isH(a));let fallback=0;
 for(const h of atoms.filter(isH)){
   if(parents[h.label])continue;
   let nearest=null,best=Infinity;
   for(const atom of heavy){const d=d2(h,atom);if(d<best){best=d;nearest=atom;}}
   if(nearest){parents[h.label]=nearest.label;fallback++;}
 }
 return {parents,source:match?'SHELXL .res ordering with distance fallback':'CIF distance fallback',resMatched,fallback};
}

function fmt(n,width,precision){const s=n.toFixed(precision);if(s.length>width)throw Error('ORTEP fixed-width overflow: '+s);return s.padStart(width);}
// Parse an affine CIF symmetry triplet into exact-ish numeric coefficients.
// Unlike a handwritten space-group table, this accepts general linear terms
// such as -x+y+1/2. The ORTEP engine interprets the resulting numeric cards.
function parseFraction(text){
 const m=/^([+-]?\d+)\/(\d+)$/.exec(text);
 if(m){const d=Number(m[2]);if(!d)throw Error('Zero symmetry denominator');return Number(m[1])/d;}
 const n=Number(text);if(!Number.isFinite(n))throw Error('Invalid symmetry translation: '+text);return n;
}
function parseSymop(op){
 const parts=op.toLowerCase().replace(/\s+/g,'').split(',');
 if(parts.length!==3)throw Error('Symmetry operation must contain three coordinates: '+op);
 const rows=[],trans=[];
 for(const expr of parts){
  const row=[0,0,0];let t=0;
  const terms=expr.replace(/-/g,'+-').split('+').filter(Boolean);
  if(!terms.length)throw Error('Empty symmetry expression: '+op);
  for(const raw of terms){
   const term=raw.replace(/^\+/, '');
   const axis=/^(-?)(\d*\/?\d*)?([xyz])$/.exec(term);
   if(axis){
    const index='xyz'.indexOf(axis[3]);
    const coef=axis[2]?parseFraction(axis[2]):1;
    row[index]+=(axis[1]==='-'?-1:1)*coef;
   }else t+=parseFraction(term);
  }
  if(row.some(v=>!Number.isInteger(v)||Math.abs(v)>9))throw Error('Unsupported symmetry matrix: '+op);
  rows.push(row);trans.push(t);
 }
 const [a,b,c]=rows;
 const det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
 if(Math.abs(det)!==1)throw Error('Invalid crystallographic symmetry rotation: '+op);
 return {rows,trans};
}
function symmetryCard(op,terminator=false){
 if(terminator)return '0'+ ' '.repeat(69);
 const {rows,trans}=parseSymop(op);
 // ORTEP's numeric symmetry format: (I1,3(F14.10,3F3.0)).
 // The first integer is the continue/stop flag (1/0).
 let out='1';
 for(let i=0;i<3;i++){
  out+=fmt(trans[i],14,10);
  for(let j=0;j<3;j++)out+=fmt(rows[i][j],3,0);
 }
 return out;
}
// CIFTEP-compatible ORTEP instruction writer, adapted from Y. Lin's tepw.py
// (LGPL; see THIRD_PARTY_NOTICES.md). CIF parsing and space-group lookup
// remain in WebORTEP; ORTEP itself performs selection, bonding and projection.
const ELEMENTS=(' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds').trim().split(/\s+/);
const RADII=[0,0.23,1.5,0.68,0.35,0.83,0.68,0.68,0.68,0.64,1.5,0.97,1.1,1.35,1.2,1.05,1.02,0.99,1.51,1.33,0.99,1.44,1.47,1.33,1.35,1.35,1.34,1.33,1.5,1.52,1.45,1.22,1.17,1.21,1.22,1.21,1.5,1.47,1.12,1.78,1.56,1.48,1.47,1.35,1.4,1.45,1.5,1.59,1.69,1.63,1.46,1.46,1.47,1.4,1.5,1.67,1.34,1.87,1.83,1.82,1.81,1.8,1.8,1.99,1.79,1.76,1.75,1.74,1.73,1.72,1.94,1.72,1.57,1.43,1.37,1.35,1.37,1.32,1.5,1.5,1.7,1.55,1.54,1.54,1.68,1.21,1.5,1.5,1.9,1.88,1.79,1.61,1.58,1.55,1.53,1.51,0.99,1.54,1.83,1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5];
function elementNumber(symbol){const s=String(symbol||'').replace(/[^a-zA-Z].*$/,'');const normalized=s.charAt(0).toUpperCase()+s.slice(1).toLowerCase();return ELEMENTS.indexOf(normalized)+1;}
function field(v,w,p=null){const s=p===null?String(Math.trunc(v)):Number(v).toFixed(p);if(!Number.isFinite(Number(v))||s.length>w)throw Error('ORTEP field overflow or invalid number: '+s+' (width '+w+')');return s.padStart(w);}
function card(la,ins,params=[],kind='float'){if(params.length>7)throw Error('Too many parameters for ORTEP card');return field(la,3)+field(ins,6)+params.map(v=>field(v,9,kind==='int'?null:3)).join('');}
function mixedCard(la,integers=[],floats=[]){if(integers.length>5||floats.length>7)throw Error('Too many ORTEP mixed-card fields');return field(la,3)+'      '+integers.map(v=>field(v,3)).join('')+'   '.repeat(5-integers.length)+floats.map(v=>field(v,6,2)).join('');}
const OR3W_ELEMENT_COLORS={"H": "000000", "He": "70DB93", "Li": "BFBFBF", "Be": "BFBFBF", "B": "BC8F8F", "C": "000000", "N": "0000FF", "O": "FF0000", "F": "99CC32", "Ne": "70DB93", "Na": "FFFF00", "Mg": "BFBFBF", "Al": "BFBFBF", "Si": "3299CC", "P": "FF8000", "S": "FFFF00", "Cl": "70DB93", "Ar": "70DB93", "K": "9932CC", "Ca": "BFBFBF", "Sc": "BFBFBF", "Ti": "E6E8FA", "V": "BFD8D8", "Cr": "00FF00", "Mn": "DB70DB", "Fe": "B87333", "Co": "70DB93", "Ni": "4F2F2F", "Cu": "D98719", "Zn": "A52A2A", "Ga": "BC8F8F", "Ge": "BC8F8F", "As": "BC8F8F", "Se": "8FBC8F", "Br": "A52A2A", "Kr": "BC8F8F", "Rb": "BFBFBF", "Sr": "BFBFBF", "Y": "BFBFBF", "Zr": "BFBFBF", "Nb": "BFBFBF", "Mo": "BFBFBF", "Tc": "BFBFBF", "Ru": "DB70DB", "Rh": "8C1717", "Pd": "4A756E", "Ag": "BFBFBF", "Cd": "BFBFBF", "In": "BC8F8F", "Sn": "E6E8FA", "Sb": "EAADEA", "Te": "CFB53B", "I": "70DB93", "Xe": "BC8F8F", "Cs": "BFBFBF", "Ba": "BFBFBF", "La": "BFBFBF", "Ce": "BFBFBF", "Pr": "BFBFBF", "Nd": "BFBFBF", "Pm": "BFBFBF", "Sm": "BFBFBF", "Eu": "BFBFBF", "Gd": "3299CC", "Tb": "BFBFBF", "Dy": "BFBFBF", "Ho": "BFBFBF", "Er": "BFBFBF", "Tm": "BFBFBF", "Yb": "BFBFBF", "Lu": "BFBFBF", "Hf": "BFBFBF", "Ta": "BFBFBF", "W": "BFBFBF", "Re": "BFBFBF", "Os": "FFFF00", "Ir": "FF1CB0", "Pt": "EAADEA", "Au": "CFB53B", "Hg": "FF7F00", "Tl": "32CC99", "Pb": "BFBFBF", "Bi": "BFBFBF", "Po": "BC8F8F", "At": "BC8F8F", "Rn": "BC8F8F", "Fr": "BFBFBF", "Ra": "BFBFBF", "Ac": "BFBFBF", "Th": "BFBFBF", "Pa": "BFBFBF", "U": "FFFF00", "Np": "BFBFBF", "Pu": "BFBFBF", "Am": "BFBFBF", "Cm": "BFBFBF", "Bk": "BFBFBF", "Cf": "BFBFBF", "Es": "BFBFBF", "Fm": "BFBFBF", "Md": "BFBFBF", "No": "BFBFBF", "Lr": "BFBFBF", "Rf": "BFBFBF", "Ha": "BFBFBF", "D": "FFFFFF"};
const WEBORTEP_DEFAULT_COLOR_INDEX={"H":13,"He":177,"Li":24,"Be":24,"B":14,"C":12,"N":17,"O":18,"F":15,"Ne":177,"Na":120,"Mg":24,"Al":24,"Si":174,"P":19,"S":120,"Cl":177,"Ar":177,"K":161,"Ca":24,"Sc":24,"Ti":31,"V":23,"Cr":107,"Mn":179,"Fe":29,"Co":177,"Ni":176,"Cu":26,"Zn":137,"Ga":125,"Ge":125,"As":125,"Se":100,"Br":137,"Kr":125,"Rb":24,"Sr":24,"Y":24,"Zr":24,"Nb":24,"Mo":24,"Tc":24,"Ru":179,"Rh":30,"Pd":27,"Ag":24,"Cd":24,"In":125,"Sn":31,"Sb":180,"Te":28,"I":177,"Xe":125,"Cs":24,"Ba":24,"La":24,"Ce":24,"Pr":24,"Nd":24,"Pm":24,"Sm":24,"Eu":24,"Gd":174,"Tb":24,"Dy":24,"Ho":24,"Er":24,"Tm":24,"Yb":24,"Lu":24,"Hf":24,"Ta":24,"W":24,"Re":24,"Os":120,"Ir":16,"Pt":180,"Au":28,"Hg":181,"Tl":175,"Pb":24,"Bi":24,"Po":125,"At":125,"Rn":125,"Fr":24,"Ra":24,"Ac":24,"Th":24,"Pa":24,"U":120,"Np":24,"Pu":24,"Am":24,"Cm":24,"Bk":24,"Cf":24,"Es":24,"Fm":24,"Md":24,"No":24,"Lr":24,"Rf":24,"Ha":24,"D":58};
const WEBORTEP_LEGACY_SWATCH={C:"#222222",H:"#E5E5E5",B:"#B38B70",F:"#99CC32",Ir:"#FF1CB0",N:"#3333FF",O:"#FF3333",P:"#FF8000"};
function defaultColorHex(element){return WEBORTEP_LEGACY_SWATCH[element]||"#"+(OR3W_ELEMENT_COLORS[element]||"BFBFBF");}
function colorForElement(en){
 const rgb=OR3W_ELEMENT_COLORS[ELEMENTS[en-1]] || "BFBFBF";
 return -parseInt(rgb,16);
}
function symmetryText(op){
 // Preserve CIF fractional translations, not decimal approximations.
 const normalized=String(op).trim().replace(/\s+/g,'').replace(/\u2212/g,'-').toUpperCase();
 parseSymop(normalized); // validation, including determinant
 if(normalized.length>68)throw Error('ORTEP symmetry operation too long: '+op);
 return normalized;
}
// Native ORTEP 411 exclusions for symmetry-generated negative-PART sites.
// Partition translation digits 3..7 into boxes excluding the home cell.
function negativePartExclusions(sorted,assignments,excludedParts,ops){
 const ordered=[].concat(...sorted.map(([,group])=>group));
 const identity=ops.findIndex(op=>{const x=parseSymop(op);return x.rows.every((row,i)=>row.every((v,j)=>v===(i===j?1:0)))&&x.trans.every(v=>Math.abs(v)<1e-9);})+1;
 if(!identity)throw Error('Cannot suppress equivalents without identity symmetry operation');
 const nops=ops.length,lines=[];
 const boxes=[[[3,4],[3,7],[3,7]],[[6,7],[3,7],[3,7]],[[5,5],[3,4],[3,7]],[[5,5],[6,7],[3,7]],[[5,5],[5,5],[3,4]],[[5,5],[5,5],[6,7]]];
 const addr=(atom,sym,abc)=>atom*100000+abc[0]*10000+abc[1]*1000+abc[2]*100+sym;
 const emit=(atom,a,b,lo,hi)=>{if(a<=b)lines.push(card(0,411,[addr(atom,a,lo),-addr(atom,b,hi)],'int'));};
 for(let i=0;i<ordered.length;i++){
   const part=assignments[ordered[i].label]?.part??0;
   if(part>=0||!excludedParts.has(part))continue;
   lines.push('# Exclude symmetry equivalents of '+ordered[i].label+' (PART '+part+')');
   for(const b of boxes)emit(i+1,1,nops,b.map(x=>x[0]),b.map(x=>x[1]));
   emit(i+1,1,identity-1,[5,5,5],[5,5,5]);
   emit(i+1,identity+1,nops,[5,5,5],[5,5,5]);
 }
 return lines;
}
function toInstructions(cif,opts={}){
 const styles=opts.styles||{};
 const solidRadius=Number(styles.solidBondRadius??0.03),hydrogenRadius=Number(styles.bondToHydrogenRadius??0.01);
 const ellipsoidStyle=Number(styles.ellipsoidStyle??702),probability=Number(styles.ellipsoidProbability??50);
 if(![solidRadius,hydrogenRadius].every(v=>Number.isFinite(v)&&v>=0.001&&v<=0.5))throw Error("Invalid bond thickness");
 if(![702,705,706].includes(ellipsoidStyle)||!Number.isFinite(probability)||probability<1||probability>99)throw Error("Invalid ellipsoid settings");
 const paletteOverrides=styles.elementColors||{};
 const {cell,atoms,symops}=cif;
 const selectedCentroid=opts.centroid||null;
 if(!atoms.length)throw Error('No atoms in CIF');
 if(atoms.length>999)throw Error('ORTEP atom count exceeds 999');
 const seen=new Set(),ops=[];
 for(const op of symops){const key=JSON.stringify(parseSymop(op));if(!seen.has(key)){seen.add(key);ops.push(symmetryText(op));}}
 if(!ops.length||ops.length>95)throw Error('Unsupported number of symmetry operations: '+ops.length);
 const groups=new Map();
 for(const atom of atoms){
   const en=elementNumber(atom.element);
   if(en<1||en>RADII.length-1)throw Error('Unknown element for '+atom.label+': '+atom.element);
   if(String(atom.label).length>6)throw Error('Atom label exceeds ORTEP six-character limit: '+atom.label);
   if(!groups.has(en))groups.set(en,[]);
   groups.get(en).push(atom);
 }
 const sorted=[...groups.entries()].sort((a,b)=>a[0]-b[0]);
 const lines=['WebORTEP CIF import', '1'+cell.map((v,i)=>field(v,i===0?8:9,3)).join('')];
 // CIFTEP writes symbolic symmetry operators, with 1 marking the final record.
 ops.forEach((op,i)=>lines.push((i===ops.length-1?'1   ':'    ')+op));
 const ranges=[];let n=0,sum=[0,0,0];
 for(const [en,group] of sorted){const first=n+1;
   for(const a of group){n++;a.xyz.forEach((v,i)=>sum[i]+=v);
     lines.push(String(a.label).padEnd(6)+' '.repeat(21)+a.xyz.map(v=>field(v,9,5)).join('')+'        0');
     if(en!==1 && a.u){lines.push(a.u.map(v=>field(v,9,5)).join('')+'        8');}
     else{const u=en===1?0.10:(Number.isFinite(a.uiso)?a.uiso:0.04);lines.push(field(u,9,5)+' '.repeat(53)+'7');}
   }
   ranges.push({en,first,last:n});
 }
 // A construction point is included in the atom population, but deliberately
 // excluded from all element-group bond searches and all atom drawing cards.
 let centroidNumber=null;
 if(selectedCentroid){
   if(!selectedCentroid.ring.every(label=>atoms.some(a=>a.label===label&&a.element==='C'))||!atoms.some(a=>a.label===selectedCentroid.metal))throw Error('Centroid ring atoms are not present');
   centroidNumber=n+1;
   lines.push('Ct1'.padEnd(6)+' '.repeat(21)+selectedCentroid.centroid.map(v=>field(v,9,5)).join('')+'        0');
   // ORTEP Type 6 is an isotropic temperature-factor atom.  O3-W uses
   // B = 0.78957 for its centroid (RMS radius ~0.100 Angstrom); Type 7
   // dummy spheres do not participate in the open centroid bond correctly.
   // Keep this construction-point convention independent of CIF ADPs.
   lines.push(field(0.78957,9,5)+' '.repeat(53)+'6');
 }
 // CIFTEP's dummy points are needed by some view and cell instructions.
 lines.push('ORIG                         0.00000  0.00000  0.00000        7');
 lines.push('  0.01000  0.00000  0.00000  0.00000  0.00000  0.00000        0');
 lines.push('CELLMDPT                     0.50000  0.50000  0.50000        0');
 lines.push('  0.00000  0.00000  0.00000  0.00000  0.00000  0.00000        0');
 lines.push('CENTROID                   '+sum.map(v=>field(v/n,9,5)).join('')+'        0');
 lines.push('1 0.00000  0.00000  0.00000  0.00000  0.00000  0.00000        0');
 const editorLabels=opts.editorLabels===true;
 const contents=opts.contents||'aunit';if(!['aunit','grow','seed-grow'].includes(contents))throw Error('Unsupported selection mode: '+contents);
 lines.push('# Set plot boundaries',card(0,301,[10.7,8.2,30,0.3]));
 if(editorLabels)lines.push('# Upright temporary editor labels',card(0,302,[90]));
 lines.push(card(0,201),card(0,204,[0],'int'),card(0,205,[1]));
 const seed=opts.seedLabel?([].concat(...sorted.map(([en,group])=>group)).findIndex(a=>a.label.toUpperCase()===String(opts.seedLabel).toUpperCase())+1):Number(opts.seedAtom||1);
 if(contents==='seed-grow'){
   if(!Number.isInteger(seed)||seed<1||seed>n)throw Error('Seed atom index must be between 1 and '+n);
   const addr=seed*100000+55501;
   lines.push('# Select seed atom',card(0,401,[addr,-addr],'int'));
 }else lines.push('# Insert asymmetric unit',card(0,401,[155501,-((n+(centroidNumber?1:0))*100000+55501)],'int'));
 if(contents==='grow'||contents==='seed-grow'){
   if(ranges.length*ranges.length>128)throw Error('ORTEP 406 supports at most 128 screening conditions; found '+(ranges.length*ranges.length));
   lines.push('# Grow fragment using ORTEP 406',card(2,406,[1,n,1,n,4],'int'));
   for(let i=0;i<ranges.length;i++)for(let j=0;j<ranges.length;j++){
     const a=ranges[i],b=ranges[j],last=i===ranges.length-1&&j===ranges.length-1;
     lines.push(mixedCard(last?0:2,[a.first,a.last,b.first,b.last,0],[0.65,RADII[a.en]+RADII[b.en]+0.25]));
   }
 }
 if((contents==='grow'||contents==='seed-grow') && opts.excludedNegativeParts?.length){
   lines.push(...negativePartExclusions(sorted,cif.disorder?.assignments||{},new Set(opts.excludedNegativeParts),ops));
 }
 // Exact per-instance exclusions, using full ORTEP ADCs traced after 406.
 // A single positive ADC on a 411 card removes only that instance.
 const excludedInstances=new Set((opts.hiddenAtomInstances||[]).map(Number));
 const availableNumbers=new Set([].concat(...sorted.map(([,group])=>group)).map((_,i)=>i+1));
 if(excludedInstances.size){
   lines.push('# Hide selected atom instances (native ORTEP 411)');
   for(const id of [...excludedInstances].sort((a,b)=>a-b)){
     const atom=Math.floor(id/100000);
     if(!Number.isSafeInteger(id)||id<=0||!availableNumbers.has(atom))continue;
     // In non-growth mode only the identity/home-cell ASU is inserted.
     if(contents==='aunit' && id!==atom*100000+55501)continue;
     lines.push(card(0,411,[id],'int'));
   }
 }
 if(contents==='seed-grow' && centroidNumber){
   const ctAddr=centroidNumber*100000+55501;
   lines.push('# Insert synthetic centroid after fragment growth',card(0,401,[ctAddr,-ctAddr],'int'));
 }
 // Snapshot native population before inserting individual manual endpoints.
 const groupedAtoms=[].concat(...sorted.map(([,group])=>group));
 const manual=(opts.manualBonds||[]).filter(b=>[b.a,b.b].every(id=>availableNumbers.has(Math.floor(id/100000))&&!excludedInstances.has(id)));
 lines.push(card(0,401,[-999],'int'));
 for(const b of manual)lines.push(card(0,401,[-997,b.a,b.b],'int'));
 for(const id of new Set(manual.flatMap(b=>[b.a,b.b])))lines.push(card(0,401,[id],'int'));
 lines.push(card(0,401,[-998],'int'));
 const explicit=(opcode,b)=>{const h=[b.a,b.b].some(id=>elementNumber(groupedAtoms[Math.floor(id/100000)-1].element)===1);return [card(2,opcode,[b.a,b.b],'int'),mixedCard(0,[0,0,0,0,h?1:5],[0,0,h?hydrogenRadius:solidRadius])];};
 // CIFTEP best-plane view, weighted to ignore hydrogens in orientation only.
 lines.push('# Best-plane orientation from ORTEP',card(2,506));
 ranges.forEach((r,i)=>lines.push(mixedCard(i===ranges.length-1?0:2,[r.first,r.last,0,0,0],[r.en===1?0:1])));
 lines.push(card(0,604,[0,0,0,-probability],'int'),card(0,611,[0,0,0.85]),card(0,1001,[0.04]));
 // ORTEP stores bonds before drawing atoms, as in original CIFTEP.
 for(let i=0;i<ranges.length;i++)for(let j=i;j<ranges.length;j++){
   const a=ranges[i],b=ranges[j],hydrogen=a.en===1;
   lines.push(card(2,822),mixedCard(0,[a.first,a.last,b.first,b.last,hydrogen?1:5],[0.65,RADII[a.en]+RADII[b.en]+0.25,hydrogen?hydrogenRadius:solidRadius]));
 }
 if(selectedCentroid){
   const grouped=[].concat(...sorted.map(([,group])=>group));
   const metalIndex=grouped.findIndex(a=>a.label===selectedCentroid.metal)+1;
   lines.push('# Store explicit metal-centroid bond',card(2,822),mixedCard(0,[centroidNumber,centroidNumber,metalIndex,metalIndex,1],[0.65,4.0,solidRadius]));
 }
 for(const b of manual)lines.push(...explicit(821,b));
 for(const r of ranges){const h=r.en===1;
   const element=ELEMENTS[r.en-1];
   const selectedColor=paletteOverrides[element];
   // Indexed named colors only; no direct RGB encoding in instruction 204.
   const colorIndex=selectedColor!==undefined && Number.isInteger(Number(selectedColor))
     ?Number(selectedColor):(WEBORTEP_DEFAULT_COLOR_INDEX[element]??24);
   if(!Number.isInteger(colorIndex)||colorIndex<0||colorIndex>=256)throw Error('Invalid palette index for '+element);
   lines.push(card(0,204,[colorIndex],'int'));
   const drawStyle=h?704:(ellipsoidStyle===706?(element==='C'?702:705):ellipsoidStyle);
   lines.push(field(1,3)+field(drawStyle,6)+(drawStyle!==705?[0,0,0,0]:[4,0,4,0]).map(v=>field(v,9)).join('')+[editorLabels?0.12:0,0,0].map(v=>field(v,9,3)).join(''));
   // Mixed 4I9 continuation, exactly as CIFTEP.
   lines.push(field(0,3)+'      '+[0,0,r.first,r.last].map(v=>field(v,9)).join(''));
 }
 lines.push(card(0,204,[3],'int'));
 for(let i=0;i<ranges.length;i++)for(let j=i;j<ranges.length;j++){
   const a=ranges[i],b=ranges[j],hydrogen=a.en===1;
   lines.push(card(2,802),mixedCard(0,[a.first,a.last,b.first,b.last,hydrogen?1:5],[0.65,RADII[a.en]+RADII[b.en]+0.25,hydrogen?hydrogenRadius:solidRadius]));
 }
 if(selectedCentroid){
   // Explicit open metal-centroid bond; never generate centroid-carbon bonds.
   const grouped=[].concat(...sorted.map(([,group])=>group));
   const metalIndex=grouped.findIndex(a=>a.label===selectedCentroid.metal)+1;
   if(metalIndex<1)throw Error('Metal atom missing for centroid');
   lines.push('# Explicit open metal-centroid bond',card(0,204,[3],'int'),card(2,802),mixedCard(0,[centroidNumber,centroidNumber,metalIndex,metalIndex,1],[0.65,4.0,solidRadius]));
 }
 for(const b of manual)lines.push(...explicit(801,b));
 lines.push(card(0,202),card(0,-1));
 const warnings=[];
 return {instructions:lines.join('\n')+'\n',warnings};
}

root.WebOrtepCIF={ELEMENTS,listBlocks,parse,toInstructions,extractDisorder,tokens,parseSymop,symmetryCard,extractHydrogenParents,elementNumber,defaultColorHex};
})(typeof module==='object'&&module.exports?module.exports:globalThis);
