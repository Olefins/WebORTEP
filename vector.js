/* ORTEP native EPS subset -> SVG. No rasterization or PostScript execution. */
(function(root) {
  'use strict';
  const esc = s => String(s).replace(/&/g,'&amp;').replace(/"/g,'&quot;').replace(/</g,'&lt;');
  function parse(eps) {
    const lines = eps.replace(/\r\n?/g,'\n').split('\n');
    let bbox = null, scale=[1,1], translate=[0,0], rotate=0, width=5, rgb=[0,0,0], cap=1;
    let setup=false, paths=[], commands=[], count=0, colors=0;
    const num = x => Number(x);
    const finite = a => a.every(Number.isFinite);
    function flush(){ if(commands.length){paths.push({d:commands.join(' '),width,rgb:[...rgb],cap});commands=[];} }
    for(let idx=0;idx<lines.length;idx++) {
      const line=lines[idx].trim();
      if(!line)continue;
      if(line.startsWith('%%BoundingBox:')) {
        const m=line.match(/^%%BoundingBox:\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)/);
        if(m)bbox=m.slice(1).map(Number);
        continue;
      }
      if(line==='%%BeginPageSetup'){setup=true;continue;}
      if(line==='%%EndPageSetup'){setup=false;continue;}
      if(line.startsWith('%')||line==='/m {moveto} def'||line==='/l {lineto} def')continue;
      if(line==='stroke'){flush();continue;}
      if(line==='showpage'||line==='0 setgray 1 setlinecap 5 setlinewidth'){
        if(line.startsWith('0 setgray')){flush();rgb=[0,0,0];cap=1;width=5;}
        continue;
      }
      const t=line.split(/\s+/),op=t[t.length-1],args=t.slice(0,-1).map(num);
      if(!finite(args))throw new Error('Non-numeric EPS command on line '+(idx+1));
      if((op==='m'||op==='l')&&args.length===2){commands.push(op==='m'?'M'+args.join(' '):'L'+args.join(' '));count++;continue;}
      if(op==='setrgbcolor'&&args.length===3){flush();rgb=args;colors++;continue;}
      if(op==='setlinewidth'&&args.length===1){flush();width=args[0];continue;}
      if(op==='scale'&&args.length===2&&setup){scale=args;continue;}
      if(op==='translate'&&args.length===2&&setup){translate=args;continue;}
      if(op==='rotate'&&args.length===1&&setup){rotate=args[0];continue;}
      if(op==='setgray'&&args.length===1){flush();rgb=[args[0],args[0],args[0]];continue;}
      if(op==='setlinecap'&&args.length===1){flush();cap=args[0];continue;}
      throw new Error('Unsupported EPS operator at line '+(idx+1)+': '+line.slice(0,100));
    }
    flush();
    if(!bbox||bbox[2]<=bbox[0]||bbox[3]<=bbox[1])throw new Error('Missing or invalid EPS bounding box');
    if(!paths.length)throw new Error('No vector paths found in EPS');
    return {bbox,scale,translate,rotate,paths,count,colors};
  }
  function pageBox(parsed, ratio='4/3') {
    const [x0,y0,x1,y1]=parsed.bbox;
    if (ratio==='original') return [...parsed.bbox];
    const [rw,rh]=ratio.split('/').map(Number);
    if (!(rw>0&&rh>0)) throw new Error('Invalid page ratio');
    const target=rw/rh, originalW=x1-x0, originalH=y1-y0;
    // Expand, never shrink, the page so the original figure is not cropped.
    const w=Math.max(originalW,originalH*target), h=w/target;
    const cx=(x0+x1)/2, cy=(y0+y1)/2;
    return [cx-w/2,cy-h/2,cx+w/2,cy+h/2];
  }
  function geometryBounds(parsed) {
    let minX=Infinity,minY=Infinity,maxX=-Infinity,maxY=-Infinity;
    const a=parsed.rotate*Math.PI/180, ca=Math.cos(a),sa=Math.sin(a);
    for(const p of parsed.paths){
      const re=/[ML](-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)/g;
      let m;
      while((m=re.exec(p.d))!==null){
        const x=Number(m[1]),y=Number(m[2]);
        const px=parsed.scale[0]*(parsed.translate[0]+ca*x-sa*y);
        const py=parsed.scale[1]*(parsed.translate[1]+sa*x+ca*y);
        minX=Math.min(minX,px);maxX=Math.max(maxX,px);
        minY=Math.min(minY,py);maxY=Math.max(maxY,py);
      }
    }
    if(!Number.isFinite(minX)) throw new Error('No molecular coordinates');
    return [minX,minY,maxX,maxY];
  }
  function fitMolecule(parsed,ratio='4/3',margin=0.07){
    const [x0,y0,x1,y1]=pageBox(parsed,ratio),[gx0,gy0,gx1,gy1]=geometryBounds(parsed);
    const pw=x1-x0,ph=y1-y0,gw=Math.max(gx1-gx0,1),gh=Math.max(gy1-gy0,1);
    const scale=Math.min(5,Math.max(.2,Math.min(pw*(1-2*margin)/gw,ph*(1-2*margin)/gh)));
    const tx=(x0+x1)/2-scale*(gx0+gx1)/2;
    const ty=(y0+y1)/2-scale*(gy0+gy1)/2;
    return {scale,x:tx,y:-ty};
  }
  function clampView(v){return {scale:Math.max(.2,Math.min(5,Number(v.scale)||1)),x:Number(v.x)||0,y:Number(v.y)||0};}
  // One page coordinate system for SVG and EPS: origin at lower-left,
  // positive dimensions in PostScript points. Never rotate the molecule here.
  function exportPage(parsed, ratio='4/3') {
    const [x0,y0,x1,y1]=pageBox(parsed,ratio);
    return {x0,y0,width:Math.ceil(x1-x0),height:Math.ceil(y1-y0)};
  }
  function svg(parsed,view={scale:1,x:0,y:0},ratio='4/3'){
    const v=clampView(view),{x0,y0,width,height}=exportPage(parsed,ratio);
    const ps=parsed;
    const paths=ps.paths.map(p=>`<path d="${esc(p.d)}" fill="none" stroke="rgb(${p.rgb.map(x=>Math.round(Math.max(0,Math.min(1,x))*255)).join(',')})" stroke-width="${p.width}" stroke-linecap="${p.cap===1?'round':p.cap===2?'square':'butt'}" stroke-linejoin="round"/>`).join('\n');
    // The outer translation normalizes the original ORTEP page origin.
    // The Y flip converts PostScript coordinates into SVG screen coordinates.
    return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}pt" height="${height}pt" viewBox="0 0 ${width} ${height}"><rect x="0" y="0" width="${width}" height="${height}" fill="white"/><g transform="translate(${-x0} ${-y0})"><g transform="translate(0 ${2*y0+height}) scale(1 -1)"><g transform="translate(${v.x} ${-v.y}) scale(${v.scale})"><g transform="scale(${ps.scale.join(' ')}) translate(${ps.translate.join(' ')}) rotate(${ps.rotate})">${paths}</g></g></g></g></svg>`;
  }
  function transformedEPS(eps,parsed,view={scale:1,x:0,y:0},ratio='4/3'){
    const v=clampView(view),{x0,y0,width,height}=exportPage(parsed,ratio);
    let out=eps.replace(/\r\n?/g,'\n');
    // The DSC orientation comment caused viewers to rotate the same EPS
    // differently. Retain the actual PostScript rotate operation.
    out=out.replace(/^%%Orientation:[^\n]*\n?/gm,'');
    const clip=`newpath 0 0 moveto ${width} 0 lineto ${width} ${height} lineto 0 ${height} lineto closepath clip newpath`;
    const layout=`${-x0} ${-y0} translate\n${v.x} ${-v.y} translate\n${v.scale} ${v.scale} scale`;
    const setup=/%%BeginPageSetup\s*\n([\s\S]*?)%%EndPageSetup/;
    if(!setup.test(out))throw new Error('EPS lacks BeginPageSetup');
    out=out.replace(setup,(whole,body)=>{
      // Remove any older page clipping rectangle before installing ours.
      const oldClip=/newpath\s+[-\d.]+\s+[-\d.]+\s+moveto[\s\S]*?closepath\s+clip\s+newpath/;
      const nativeBody=body.replace(oldClip,'');
      return `%%BeginPageSetup\n${clip}\n${layout}\n${nativeBody}%%EndPageSetup`;
    });
    // EPS BoundingBox may appear in the header as (atend), with the numeric
    // definition in the trailer. Replace both and leave a single authoritative
    // numeric header. The page origin is now always (0,0).
    out=out.replace(/^%%BoundingBox:[^\n]*\n/gm,'');
    out=out.replace(/^%%HiResBoundingBox:[^\n]*\n/gm,'');
    const header=`%%BoundingBox: 0 0 ${width} ${height}\n%%HiResBoundingBox: 0 0 ${width} ${height}\n`;
    const firstLine=out.indexOf('\n');
    if(firstLine<0)throw new Error('Invalid EPS header');
    out=out.slice(0,firstLine+1)+header+out.slice(firstLine+1);
    return out;
  }
  root.WebOrtepVector={parse,svg,transformedEPS,clampView,pageBox,exportPage,geometryBounds,fitMolecule};
})(typeof module==='object'&&module.exports?module.exports:globalThis);
