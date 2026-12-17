(function(root){'use strict';
const CIF=root.WebOrtepCIF||(typeof require==='function'?require('./cif.js').WebOrtepCIF:null);
const pair=(a,b)=>a<b?`${a}:${b}`:`${b}:${a}`;
function search({atoms,cell,symops,displayed,radius=3,symmetry=true,allowed=()=>true,existing=new Set()}){
 if(!Number.isFinite(radius)||radius<=0||radius>20)throw Error('Search radius must be between 0 and 20 Å');
 const ops=[...new Map(symops.map(s=>{const op=CIF.parseSymop(s);return [JSON.stringify(op),op]})).values()];
 const [a,b,c,A,B,G]=cell, rad=Math.PI/180,ca=Math.cos(A*rad),cb=Math.cos(B*rad),cg=Math.cos(G*rad),sg=Math.sin(G*rad);
 const x=b*cg,y=b*sg,z=c*cb,w=c*(ca-cb*cg)/sg,v=Math.sqrt(c*c-z*z-w*w);
 if(!(v>0&&y>0))throw Error('Invalid cell metric');
 const cart=f=>[a*f[0]+x*f[1]+z*f[2],y*f[1]+w*f[2],v*f[2]];
 const bounds=[Math.hypot(1/a,-x/(a*y),(x*w/y-z)/(a*v)),Math.hypot(1/y,-w/(y*v)),1/v].map(q=>q*radius+1e-8);
 const bases=atoms.map(atom=>ops.map(op=>op.rows.map((row,i)=>row.reduce((sum,k,j)=>sum+k*atom.xyz[j],op.trans[i]))));
 const pos=id=>{const i=Math.floor(id/100000)-1,s=id%100000,op=s%100;const p=bases[i]?.[op-1];return p&&p.map((q,j)=>q+[Math.floor(s/10000)-5,Math.floor(s/1000)%10-5,Math.floor(s/100)%10-5][j]);};
 const active=new Set([...displayed].filter(id=>pos(id)&&allowed(id)));
 const occupied=[...active].map(id=>({id,p:pos(id)}));
 const coincident=(p,q)=>p.every((n,i)=>Math.abs(n-q[i])<=.001);
 const out=new Map();
 for(const from of active){const p=pos(from),seen=new Set();
  function consider(to,q){if(from===to||!allowed(to))return;if(!active.has(to)&&occupied.some(o=>coincident(q,o.p)))return;const d=Math.hypot(...cart(q.map((n,i)=>n-p[i])));if(d<1e-5||d>=radius)return;
   const key=pair(from,to);
   const physical=cart(q).map(n=>Math.round(n*100000)).join(',');if(seen.has(physical))return;seen.add(physical);if(existing.has(key))return;
   if(!out.has(key))out.set(key,{a:from,b:to,key,distance:d});
  }
  for(const to of active)consider(to,pos(to));
  if(symmetry)for(let i=0;i<atoms.length;i++)for(let j=0;j<ops.length;j++){
   const q=bases[i][j],lo=q.map((n,k)=>Math.max(-4,Math.ceil(p[k]-n-bounds[k]))),hi=q.map((n,k)=>Math.min(4,Math.floor(p[k]-n+bounds[k])));
   for(let u=lo[0];u<=hi[0];u++)for(let t=lo[1];t<=hi[1];t++)for(let r=lo[2];r<=hi[2];r++)consider((i+1)*100000+(u+5)*10000+(t+5)*1000+(r+5)*100+j+1,[q[0]+u,q[1]+t,q[2]+r]);
  }
 }
 return [...out.values()].sort((a,b)=>a.distance-b.distance||a.a-b.a||a.b-b.b);
}
root.WebOrtepManualBonds={search,pair};
})(typeof module==='object'&&module.exports?module.exports:globalThis);
