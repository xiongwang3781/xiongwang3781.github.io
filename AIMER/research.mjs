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
      const [A,n,Q]=layer==='crust' ? [10**-11.2*100,4,135000] : [1.1e5,3.5,530000+15*lith];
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

export function readEuler(text, inputUnit='deg') {
  const rows=text.replace(/^\uFEFF/,'').split(/\r\n?|\n/);
  const ctf=rows[0].trim().toLowerCase().startsWith('channel text file');
  const ang=!ctf && rows.some(s=>/^\s*#\s*(?:grid|phase|tem_pixperum|ncols_odd)\b/i.test(s));
  let indices, excluded=0;
  const phases=new Map();
  if(ang) indices=[0,1,2,7];
  const unit=ang?'rad':ctf?'deg':inputUnit;
  let count=0;
  for (let i=0;i<rows.length;i++) {
    const line=rows[i].trim();
    if (!line || line.startsWith('#')) continue;
    const cols=line.split(/[,;\t]/.test(line)&&!ang?/[,;\t]/:/\s+/).map(v=>v.trim().replace(/^"(.*)"$/,'$1'));
    if(!indices){
      if(ctf && !/^phase\s+x\s+y\b/i.test(line)) continue;
      const names=cols.map(k=>k.replace(/[_ ()°]/g,'').toLowerCase());
      const first=names.indexOf('euler1');
      indices=(first>=0?['euler1','euler2','euler3']:['phi1','phi','phi2']).map(k=>names.indexOf(k));
      indices.push(names.indexOf('phase'));
      if(indices.slice(0,3).includes(-1)) throw Error('header');
      continue;
    }
    const phase=indices[3]===-1?1:Number(cols[indices[3]]);
    if (indices[3]>=0 && !cols[indices[3]] || !Number.isSafeInteger(phase) || phase<0) throw Error(String(i+1));
    if (phase===0 || (ang && Number(cols[6])<0)) {excluded++;continue;}
    const angles=indices.slice(0,3).map(k=>cols[k]?Number(cols[k])*(unit==='rad'?180/Math.PI:1):NaN);
    if (angles.some((v,k)=>!Number.isFinite(v) || Math.abs(v)>(k===1?180:360)+.001 || k===1 && v<-.001)) throw Error(String(i+1));
    if(++count>150000) throw Error('many');
    if (!phases.has(phase)) phases.set(phase,[]);
    phases.get(phase).push(angles);
  }
  if(!count) throw Error('empty');
  return {phases,excluded,unit};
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
