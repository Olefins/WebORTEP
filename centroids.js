/* Coordinated-ring candidate detector. Only unambiguous asymmetric-unit rings are
   proposed; no symmetry-expanded ring is guessed from CIF labels. */
(function(root){'use strict';
const TRANSITION_METALS=new Set('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg'.split(' '));
const LANTHANIDES=new Set('La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu'.split(' '));
const ACTINIDES=new Set('Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' '));
const METALS=new Set([...TRANSITION_METALS,...LANTHANIDES,...ACTINIDES]);
function limits(element){return ACTINIDES.has(element)?[3.25,2.9]:LANTHANIDES.has(element)?[3.2,2.9]:[2.9,2.8];}
function cart(f,c){const [a,b,d,A,B,G]=c,rad=Math.PI/180,ca=Math.cos(A*rad),cb=Math.cos(B*rad),cg=Math.cos(G*rad),sg=Math.sin(G*rad);return [a*f[0]+b*cg*f[1]+d*cb*f[2],b*sg*f[1]+d*(ca-cb*cg)/sg*f[2],d*Math.sqrt(Math.max(0,1-cb*cb-Math.pow((ca-cb*cg)/sg,2)))*f[2]];}
function distance(a,b){return Math.hypot(...a.map((v,i)=>v-b[i]));}
function detect(cif){const atoms=cif.atoms,cell=cif.cell,carbons=atoms.filter(a=>a.element==='C'),metals=atoms.filter(a=>METALS.has(a.element));const out=[];
 const positions=new Map(atoms.map(a=>[a.label,cart(a.xyz,cell)]));const adj=new Map(carbons.map(a=>[a.label,[]]));
 for(let i=0;i<carbons.length;i++)for(let j=i+1;j<carbons.length;j++){const a=carbons[i],b=carbons[j],d=distance(positions.get(a.label),positions.get(b.label));if(d>=1.17&&d<=1.70){adj.get(a.label).push(b.label);adj.get(b.label).push(a.label);}}
 const cycles=new Map();
 function walk(path){const last=path[path.length-1];for(const next of adj.get(last)||[]){if(next===path[0]&&path.length>=5&&path.length<=6){const key=[...path].sort().join('|');if(!cycles.has(key))cycles.set(key,[...path]);}else if(path.length<6&&!path.includes(next))walk([...path,next]);}}
 for(const a of carbons)walk([a.label]);
 for(const ring of cycles.values())for(const metal of metals){const [maxContact,maxCentroid]=limits(metal.element),pts=ring.map(label=>positions.get(label)),mp=positions.get(metal.label),contacts=pts.filter(p=>{const d=distance(p,mp);return d>=1.6&&d<=maxContact;}).length;
 if(contacts<ring.length-1)continue;
 const center=[0,1,2].map(i=>pts.reduce((s,p)=>s+p[i],0)/pts.length),mc=distance(center,mp);
 if(mc<1.2||mc>maxCentroid)continue;
 // A selected ring must be local to one fractional image; otherwise symmetry
 // resolution must be performed by ORTEP before a centroid can be constructed.
 const fractions=ring.map(label=>atoms.find(a=>a.label===label).xyz);
 if([0,1,2].some(i=>Math.max(...fractions.map(p=>p[i]))-Math.min(...fractions.map(p=>p[i]))>0.65))continue;
 const frac=[0,1,2].map(i=>fractions.reduce((s,p)=>s+p[i],0)/fractions.length);
 out.push({id:metal.label+':'+ring.slice().sort().join(','),metal:metal.label,ring:ring.slice(),size:ring.length,centroid:frac,contacts,metalCentroidDistance:mc});}
 return out.sort((a,b)=>b.contacts-a.contacts||a.metalCentroidDistance-b.metalCentroidDistance);
}
root.WebOrtepCentroids={detect,cart,distance};
})(typeof module==='object'&&module.exports?module.exports:globalThis);
