import {laws, strengthQuartz} from './models.mjs?v=review7';
const mantleLaw=laws.find(l=>l.id==='dislocation');

// Differential strength in MPa at 1 km intervals, depth in km.
// A power law written for stress in MPa is inverted at a prescribed rate.
export function envelope({moho,base,tm,friction,pore,exponent,mode}) {
  const ratio=(Math.hypot(1,friction)+friction)**2;
  const factor=mode==='normal'?1-1/ratio:ratio-1;
  const rows=[];
  let force=0;
  for(let z=0;z<=base;z++) {
    const temp=z<=moho ? 15+(tm-15)*z/moho : tm+(1350-tm)*(z-moho)/(base-moho);
    const lith=9.81*(2.8*Math.min(z,moho)+3.3*Math.max(0,z-moho));
    const brittle=factor*lith*(1-pore);
    // Use both rheologies at the interface so no fictitious averaging across the jump occurs.
    const layers=z===moho?['crust','mantle']:[z<moho?'crust':'mantle'];
    for (const layer of layers) {
      const law=layer==='crust'?strengthQuartz:mantleLaw;
      const A=law.A*100**(law.r??0), n=law.n, Q=law.E*1000+(law.V??0)*lith;
      const ductile=Math.exp((exponent*Math.LN10-Math.log(A)+Q/(8.314*(temp+273.15)))/n);
      const strength=Math.min(brittle,ductile);
      const previous=rows.at(-1);
      if (previous) force+=(previous.strength+strength)/2*(z-previous.z)*.001; // MPa·km → TN/m
      rows.push({z,layer,temp,lith,brittle,ductile,strength});
    }
  }
  const peak=rows.reduce((a,b)=>a.strength>=b.strength?a:b);
  const transition=rows.find(r=>r.ductile<=r.brittle&&r.layer==='crust');
  return {rows,force,peak,transition};
}

// Bunge ZXZ Euler angles, passive sample-to-crystal g. Rows of g give
// the crystal Cartesian axes in sample coordinates. Fold antipodes to +Z.
export function pole([a,b,c],axis) {
  const [u,v,w]=[a,b,c].map(x=>x*Math.PI/180);
  const A=Math.cos(u), B=Math.cos(v), C=Math.cos(w);
  const a1=Math.sin(u), b1=Math.sin(v), c1=Math.sin(w);
  const [x,y,z]=[
    [A*C-a1*c1*B,a1*C+A*c1*B,c1*b1],
    [-A*c1-a1*C*B,-a1*c1+A*C*B,C*b1],
    [a1*b1,-A*b1,B],
  ][axis];
  const sign=z < -1e-14 ? -1:1;
  const scale=sign/Math.sqrt(1+Math.abs(z));
  return [x*scale,y*scale];
}

// Check the file before starting the Python runtime. PyMTEX parses the scan.
export async function readCtf(file) {
  if(!/\.ctf$/i.test(file.name)) throw Error('ctf');
  const text=await file.text();
  if(!/^\uFEFF?Channel Text File[ \t]*(?:\r?\n|$)/.test(text)) throw Error('ctf');
  return text;
}

// AIMER notebook output, single-phase runs with three or five active modes.
export function readRun(source) {
  const lines=source.trim().split(/\r?\n/);
  const headers=lines.shift().trim().toLowerCase();
  const count=headers.split(',').length;
  if(![7,9].includes(count)||headers!=='evm,svm,strain,avacs,mode1,mode2,mode3'+(count===9?',mode4,mode5':'')) throw Error('format');
  if(lines.length<2||lines.length>10001) throw Error('length');
  const data=lines.map(line=>{
    const row=line.split(',').map(x=>x.trim()?Number(x):NaN);
    if(row.length!==count || row.some(x=>!Number.isFinite(x)||x<0||x>1e10) ||
       Math.abs(row.slice(4).reduce((a,b)=>a+b,0)-1)>.002) throw Error('values');
    return row;
  });
  if(!data.some(r=>r[0]>0)||!data.some(r=>r[1]>0)) throw Error('range');
  return data;
}
