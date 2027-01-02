import {root} from './crust.mjs?v=crust1';
import {evaluate,materials,mechanisms,measures,geoURL,derivation} from './flow-laws.mjs?v=crust1';
import {sources,identifier} from './sources.mjs?v=by27';
import {experiments} from './flow-samples.mjs?v=review7';

export const colors=['#08786e','#c05020','#5253ad','#977012','#ae3474'];
export const escapeText=value=>String(value).replaceAll('&','&amp;').replaceAll('<','&lt;')
  .replaceAll('>','&gt;').replaceAll('"','&quot;');
const sup=x=>String(x).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹⁻'[c==='-'?10:+c]).join('');
export const power=x=>'10'+sup(x);
export const short=x=>Number(x.toPrecision(4));
export function scientific(log,digits=3) {
  let order=Math.floor(log),n=Number((10**(log-order)).toPrecision(digits));
  if(n===10) {order++;n=1;}
  return order>=-2 && order<=3?String(Number((n*10**order).toPrecision(digits))):n+' × '+power(order);
}
export const lawParts=(l,t)=>[t(...materials[l.material]),t(...l.variant),t(...mechanisms[l.mechanism]),
  l.C?l.fixedT+' K':'',l.r?(l.water==='Cwt'?'Cwt':l.water?'Cₒₕ':'fH₂O'):''];
export const lawName=(l,t)=>lawParts(l,t).filter(Boolean).join(' · ');
export function settingsLine(l,p) {
  return [p.T+' K',p.P!=null?(l.effectiveP?'Pₑ ':'P ')+p.P+' GPa':'',
    p.d?'d '+p.d+' μm':'',p.L?'L '+p.L+' μm':'',p.Cwt?p.Cwt+' ppm wt':'',p.COH?p.COH+' H/10⁶ Si':'',
    p.f?'fH₂O '+p.f+' MPa':'',p.XMg?'XMg '+p.XMg:''].filter(Boolean).join(' · ');
}
export function flags(p,t) {
  if(p.inactive) return p.issues.includes('T')?t('温度不适用','Inactive at this T'):p.issues.includes('σ')?t('超出实验应力','Outside stress range'):t('粒径不适用','Inactive at this d');
  if(!p.issues.length) return '';
  return t('外推','Extrapolation')+' · '+p.issues.map(x=>x==='scenario'?t('情景','scenario'):x).join(', ');
}
const log10=Math.log10;
const linspace=(lo,hi,n)=>Array.from({length:n+1},(_,i)=>i===n?hi:lo+(hi-lo)*i/n);
function ticks(lo,hi,n,logAxis=false) {
  const step=(hi-lo)/n,scale=10**Math.floor(log10(step));
  const delta=logAxis?Math.max(1,Math.round(step)):[1,2,2.5,5,10].find(d=>d*scale>=step)*scale;
  const start=Math.ceil(lo/delta);
  return Array.from({length:Math.max(0,Math.floor(hi/delta)-start+1)},(_,i)=>Number(((start+i)*delta).toPrecision(12)));
}

// Prefer readable 1–2–5 ticks on short logarithmic spans. For a very
// narrow interval, pick round MPa values and keep their true log positions.
function stressTicks(lo,hi,compact) {
  const span=hi-lo;
  if(span>=3) return ticks(lo,hi,compact?4:7,true);
  if(span<.65) return ticks(10**lo,10**hi,compact?3:5).map(log10);
  const decades=ticks(Math.floor(lo),Math.ceil(hi),5,true);
  const steps=span<1.5 && !compact?[1,2,3,5,7]:[1,2,5];
  return decades.flatMap(d=>steps.map(step=>d+log10(step))).filter(x=>x>=lo-1e-10 && x<=hi+1e-10);
}

// Probe, displayed curves and exported samples use the same log-space values.
// No interpolation between temperatures for the tabulated Opx and Brg fits.
export function series(laws,s,inverse,overlay=true) {
  const fixed=laws.filter(l=>l.fixedT).map(l=>l.fixedT);
  const x0=inverse?Math.min(s.TMin,...fixed):log10(s.stressMin);
  const x1=inverse?Math.max(s.TMax,...fixed):log10(s.stressMax);
  const probe=inverse?s.T:log10(s.stress);
  const variable=!inverse || laws.some(l=>!l.fixedT);
  const traces=laws.map((law,i)=>{
    const at=evaluate(law,s,inverse);
    const dot=inverse && !!law.fixedT;
    const sample=x=>{
      const p=x===probe || dot ? at:
        evaluate(law,inverse?{...s,T:x}:{...s,stress:10**x},inverse);
      return {x,y:inverse?p.logStress:p.logRate,p};
    };
    const point=sample(dot?law.fixedT:probe);
    let points=[];
    if(!at.inactive || (inverse && law.limitedT) || (!inverse && law.limitedStress && at.issues.includes('σ'))) {
      const extra=inverse?law.temperature:law.stress?.map(v=>v==null?null:log10(v));
      const xs=[...linspace(x0,x1,160),probe,...(extra||[])].filter(x=>x!=null&&x>=x0&&x<=x1);
      points=dot?[point]:Array.from(new Set(xs)).sort((a,b)=>a-b).map(sample).filter(pt=>!pt.p.inactive);
    }
    const samples=!overlay||inverse?[]:experiments(law,s.T)
      .filter(o=>(o.d==null || o.d===s.d) && (o.COH==null || o.COH===s.COH) && o.stress>=s.stressMin && o.stress<=s.stressMax)
      .map(o=>({...o,x:log10(o.stress),y:log10(o.rate)}));
    return {law,point,points,color:colors[i],dot,samples};
  });
  const ys=traces.flatMap(tr=>[...tr.points,...tr.samples].map(pt=>pt.y));
  const min=ys.length?Math.min(...ys):0,max=ys.length?Math.max(...ys):1;
  const margin=Math.max(.25,(max-min)*.045);
  const y0=Math.floor(min-margin),y1=Math.ceil(max+margin);
  const crossings=[];
  if(!inverse) for(const [i,a] of traces.entries()) for(const [j,b] of traces.entries()){
    if(j<=i || !a.points.length || !b.points.length || a.law.alpha || b.law.alpha ||
      a.law.measure!==b.law.measure || a.point.p.T!==b.point.p.T || a.point.p.P!==b.point.p.P) continue;
    if([a,b].some(({law})=>law.expSlope || law.peierls)) {
      // Bracket crossings on the shared stress interval. Re-evaluate the
      // constitutive equations, since the traces are curved in log space.
      const delta=x=>{
        const at={...s,stress:10**x};
        return evaluate(a.law,at).logRate-evaluate(b.law,at).logRate;
      };
      let lo=Math.max(a.points[0].x,b.points[0].x), prev=delta(lo);
      const end=Math.min(a.points.at(-1).x,b.points.at(-1).x);
      for(const {x:hi} of a.points) {
        if(hi<=lo || hi>end) continue;
        const next=delta(hi);
        if(prev*next<0 || next===0 && prev!==0) {
          const x=root(v=>-Math.sign(prev)*delta(v),lo,hi);
          crossings.push({i,j,x,stress:short(10**x)});
        }
        prev=next;
        lo=hi;
      }
      continue;
    }
    if(a.law.n===b.law.n) continue;
    const intercept=tr=>tr.points[0].y-tr.law.n*tr.points[0].x;
    const x=(intercept(b)-intercept(a))/(a.law.n-b.law.n);
    if([a,b].every(tr=>x>=tr.points[0].x && x<=tr.points.at(-1).x))
      crossings.push({i,j,x,stress:short(10**x)});
  }
  return {x0,x1,y0,y1,traces,probe,variable,inverse,crossings:crossings.sort((a,b)=>a.x-b.x)};
}

export function axisTitle(data,t) {
  const types=[...new Set(data.traces.map(tr=>tr.law.measure))];
  const stress=types.length===1 && types[0]==='shear'?t('剪切实验','General shear')+' σ = 2τ (MPa)':
    (types.length===1?t(...measures[types[0]]):t('应力','Stress'))+' σ (MPa)';
  return data.inverse?[t('温度','Temperature')+' T (K)',stress]:[stress,t('应变率','Strain rate')+' ε̇ (s⁻¹)'];
}
export function probeText(data,s,t) {
  if(!data.inverse) return 'σ = '+s.stress+' MPa';
  return 'ε̇ = '+scientific(s.exponent)+' s⁻¹'+(data.variable?'   ·   '+s.T+' K':'');
}
export const pointValue=(point,inverse)=>point.p.inactive?'—':scientific(point.y)+(inverse?' MPa':' s⁻¹');

export function marker(x,y,color,index,r=5) {
  const shape=[
    `<circle r="${r}"/>`,
    `<rect x="${-r*.86}" y="${-r*.86}" width="${r*1.72}" height="${r*1.72}" rx="1"/>`,
    `<path d="M0,${-r*1.25} L${r*1.15},${r*.85} H${-r*1.15} Z"/>`,
    `<path d="M0,${-r*1.25} L${r*1.15},0 0,${r*1.25} ${-r*1.15},0 Z"/>`,
    `<path d="M0,${-r}v${r*2}M${-r},0h${r*2}" stroke="${color}" stroke-width="3"/>`
  ][index];
  return `<g fill="${color}" transform="translate(${x},${y})" stroke="white" stroke-width="1.5">${shape}</g>`;
}
export const swatch=i=>`<svg aria-hidden="true" width="28" height="16" viewBox="0 0 28 16"><path d="M1 8h26" stroke="${colors[i]}" stroke-width="2.5"/>${marker(14,8,colors[i],i,5)}</svg>`;
const ink='#193946',muted='#506976',grid='#e0e9eb';
const label=(x,y,str,anchor='middle',props='')=>`<text x="${x}" y="${y}" text-anchor="${anchor}" ${props}>${escapeText(str)}</text>`;
const stroke=(x,y,X,Y,col=grid,attrs='')=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${col}" ${attrs}/>`;

// Use a 2D vector plot both on the page and in publication downloads.
export function chart(data,s,t,{compact=false,poster=false}={}) {
  const {x0,x1,y0,y1,probe,traces,inverse,variable}=data;
  const [xTitle,yTitle]=axisTitle(data,t);
  const w=poster?1040:compact?390:800, h=poster?548:compact?316:364;
  const left=compact?61:78,top=poster?92:18,right=w-(compact?22:32),bottom=h-(compact?53:57);
  const X=v=>+(left+(right-left)*(v-x0)/(x1-x0)).toFixed(2);
  const Y=v=>+(bottom-(bottom-top)*(v-y0)/(y1-y0)).toFixed(2);
  const xt=inverse?ticks(x0,x1,compact?4:7):stressTicks(x0,x1,compact);
  const yt=ticks(y0,y1,compact?5:7,true);
  const axisFont=`font-size="${compact?14:16}" font-weight="550"`;
  let out=`<g fill="${muted}">`;
  for(const x of xt) {
    const text=inverse?x:Number((10**x).toPrecision(9));
    const anchor=X(x)>w-5-String(text).length*4?'end':'middle';
    out+=stroke(X(x),top,X(x),bottom)+label(X(x),bottom+21,text,anchor);
  }
  for(const y of yt) {
    out+=stroke(left,Y(y),right,Y(y))+label(left-8,Y(y)+5,power(y),'end');
  }
  out+=`</g><path d="M${left} ${top}V${bottom}H${right}" stroke="#82999f" stroke-width="1.2" fill="none"/>`;
  out+=label((left+right)/2,h-10,xTitle,'middle',axisFont)
    +label(0,0,yTitle,'middle',`transform="translate(${compact?15:21},${(top+bottom)/2}) rotate(-90)" ${axisFont}`);
  if(variable) out+=stroke(X(probe),top,X(probe),bottom,'#465c68','stroke-dasharray="3 4" stroke-width="1.4"');
  for(const {color,points} of traces) {
    let line='',dashed=null;
    const emit=()=>`<path d="${line}" fill="none" stroke="${color}" stroke-width="${poster?3:2.6}" stroke-linejoin="round" ${dashed?'stroke-dasharray="7 5"':''}/>`;
    for(let k=1;k<points.length;k++) {
      const a=points[k-1],b=points[k];
      const dash=!!(a.p.issues.length || b.p.issues.length);
      if(dash!==dashed) {
        if(line) out+=emit();
        line=`M${X(a.x)},${Y(a.y)}`;
        dashed=dash;
      }
      line+=`L${X(b.x)},${Y(b.y)}`;
    }
    if(line) out+=emit();
  }
  if(!poster && variable) out+=`<rect data-probe="" x="${left}" y="${top}" width="${right-left}" height="${bottom-top}" fill="transparent"/>`;
  for(const {color,samples} of traces) for(const {x,y,run,stress} of samples) {
    out+=`<circle cx="${X(x)}" cy="${Y(y)}" r="4.1" fill="white" stroke="${color}" stroke-width="1.6"><title>${escapeText(run)} · ${short(stress)} MPa · ${scientific(y)} s⁻¹</title></circle>`;
  }
  traces.forEach(({color,point,points,dot},i)=>{
    if(points.length && !point.p.inactive) out+=marker(X(point.x),Y(point.y),color,i,dot?7:6);
  });
  let H=h;
  if(poster) {
    const title=inverse?t('温度与流动应力','Flow stress vs temperature'):t('应力与应变率','Strain rate vs stress');
    out+=label(28,34,'AIMER   /   Flow Law     ·     '+title,'start','font-size="22" font-weight="bold"')
      +label(w-28,34,probeText(data,s,t),'end','font-size="18"')
      +label(28,64,t('单项预测，未求和。虚线表示超出已录入范围或外推情景。不同应力定义及固定实验条件请分别解读。','Individual terms. Dashes denote extrapolation or scenarios. Compare stress definitions and fixed conditions separately.'),'start',`fill="${muted}"`);
    for(const [i,{law,point,color,samples}] of traces.entries()) {
      const y=H+33;
      const refs=law.refs.map(id=>identifier(sources[id]));
      const observed=samples.length?'○ '+sampleLabel(law,t)+' · '+samples.length:'';
      const context=[settingsLine(law,point.p),t(...measures[law.measure]),flags(point.p,t),observed].filter(Boolean).join('   /   ');
      out+=stroke(25,H+9,w-25,H+9)+stroke(28,y-5,58,y-5,color,'stroke-width="3"')+marker(43,y-5,color,i)
        +label(70,y,lawName(law,t),'start','font-size="17" font-weight="600"')
        +label(w-26,y,pointValue(point,inverse),'end',`fill="${color}" font-weight="bold" font-size="17"`)
        +label(70,y+22,context,'start')
        +label(70,y+44,sources[law.refs[0]].author+'    ·    '+refs.slice(0,2).join('  ·  '),'start',`fill="${muted}"`);
      if(refs.length>2) {
        out+=label(70,y+65,t('相关文献','Related studies')+'    ·    DOI '+refs.slice(2).join('  ·  '),'start',`fill="${muted}"`);
        H+=21;
      }
      H+=89;
    }
    H+=10;
  }
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${H}" width="${w}" height="${H}" role="img" aria-label="${escapeText(yTitle+' / '+xTitle)}" font-family="Arial, Noto Sans CJK SC, sans-serif" font-size="${compact?12.5:14}" fill="${ink}"><rect width="100%" height="100%" fill="white"/>${out}</svg>`;
}


// Use full numeric values in CSV. Only the UI rounds for readability.
const csvRow=row=>row.map(v=>'"'+String(v??'').replaceAll('"','""')+'"').join(',');
export const csv=rows=>'\uFEFF'+rows.map(csvRow).join('\r\n')+'\r\n';
const provenance=l=>[l.key,materials[l.material][0],materials[l.material][1],l.kind,derivation(l),
  ...l.variant,l.mechanism,l.measure,l.refs.map(id=>sources[id].doi).filter(Boolean).join(' | '),
  l.refs.map(id=>sources[id].url).filter(Boolean).join(' | ')];
const identity=['id','material_zh','material_en','type','derivation','variant_zh','variant_en','mechanism','stress_convention','doi','archive_url'];
export function termUnits(l) {
  if(l.transport) return 'SI';
  if(l.alpha || l.normalized || l.peierls) return 's⁻¹';
  const unit=['s⁻¹','MPa^−'+l.n];
  if(l.p) unit.push('μm^'+l.p);
  if(l.r) unit.push((l.water==='Cwt'?'(ppm wt)':l.water?'(H/10⁶ Si)':'(MPa H₂O)')+'^−'+l.r);
  return unit.join(' ');
}
export function parameterCSV(laws) {
  const range=pair=>pair||[null,null];
  return csv([
    [...identity,'A','log10_A','C_at_fixed_T','prefactor_units','n','p','water_exponent_r','water_variable',
      'Mg_exponent_u','Q_kJ_mol','H_kJ_mol','V_cm3_mol','R_J_mol_K','length_variable','pressure_variable',
      'fixed_T_K','fixed_P_GPa','fixed_f_MPa','paired_P_GPa_f_MPa','experiment_min_T_K','experiment_max_T_K',
      'experiment_min_P_GPa','experiment_max_P_GPa','P_max_exclusive','min_stress_MPa','max_stress_MPa',
      'min_d_um','max_d_um','applicable_min_d_um','applicable_max_d_um','min_XMg','max_XMg',
      'D_m2_s','delta_D_m3_s','molar_volume_m3_mol','ln_rate0_s-1','alpha_MPa-1','min_rate_s-1','max_rate_s-1','restricted_T','original_notation','map','strength','source_type','locator',
      'references','coefficient_record','notes_zh','notes_en','normalized_variables','limited_stress','publication_year',
      'exponential_C_MPa-2_s-1','shear_modulus_MPa','peierls_stress_MPa','barrier_p','barrier_q','min_L_um','max_L_um'],
    ...laws.map(l=>[...provenance(l),l.expSlope?null:l.A,l.A&&!l.expSlope?Number(Math.log10(l.A).toPrecision(14)):null,l.C,termUnits(l),l.n,l.p,l.r,l.r?l.water||'fH2O_MPa':'',l.u,
      l.enthalpy?null:l.E,l.enthalpy?l.E:null,l.V,l.C||l.alpha?null:l.R??8.314,l.neck?'L':l.p||l.transport?'d':'',
      l.effectiveP?'Peff':l.V!=null?'P':'',l.fixedT,l.fixedP,l.fixedF,l.pair?'0.15/140 | 0.30/280':'',
      ...range(l.temperature),...range(l.pressure),!!l.upperOpen,...range(l.stress),...range(l.neck?null:l.size),
      ...range(l.activeSize),...range(l.mgRange),l.transport?.D,l.transport?.deltaD,l.transport?.omega,
      l.lnRate0,l.alpha??l.expSlope,...range(l.rate),!!l.limitedT,l.original,l.map,!!l.strength,l.source||(l.scenario?'scenario':l.geo?'GeoParams':'study'),l.locator,
      l.refs.map(id=>{const b=sources[id];return [b.author,b.title,b.publication].join('. ');}).join(' | '),geoURL(l),...l.note,
      l.peierls?'sigma / mu, sigma / sigma_p':l.normalized?'sigma_eq / (1 MPa), d / (1 μm)':'',!!l.limitedStress,sources[l.refs[0]].year,
      l.expSlope?l.A:null,l.mu,l.peierls,l.peierls?1:null,l.peierls?2:null,...range(l.neck?l.size:null)])
  ]);
}

export function sampleLabel(law,t) {
  return law.key==='gab'?t('时间校正值','Time corrected'):
    law.key==='anh'?t('压痕换算值','Indentation conversions'):t('实验值','Experimental data');
}
export function curveCSV(data) {
  const finite=x=>Number.isFinite(x)&&x>0?x:null;
  return csv([
    [...identity,'sweep','probe','T_K','P_GPa','Peff_GPa','d_um','L_um','fH2O_MPa','COH_H_per_1e6_Si','H2O_ppm_wt','XMg',
      'stress_MPa','log10_stress_MPa','strain_rate_s-1','log10_strain_rate_s-1','outside_recorded_bounds_or_scenario','inactive','source','run'],
    ...data.traces.flatMap(({law,point,points,samples})=>[
      ...(points.length && !point.p.inactive?points:[...points,point]).map(({x,p})=>[
      ...provenance(law),data.inverse?'T':'stress',point.x===x,p.T,law.effectiveP?null:p.P,law.effectiveP?p.P:null,
      p.d,p.L,p.f,p.COH,p.Cwt,p.XMg,finite(10**p.logStress),p.logStress,finite(10**p.logRate),p.logRate,p.issues.join('|'),!!p.inactive,'model',null]),
      ...samples.map(o=>[...provenance(law),'stress',false,o.T,o.P,null,o.d,null,null,o.COH,null,null,
        o.stress,o.x,o.rate,o.y,null,false,o.source,o.run])
    ])
  ]);
}


// An overview of the parameter space. Group identical (n,Q) pairs in the
// data, never jitter experimental values to separate overlapping markers.
export function overview(laws,t,focus='',compact=false,poster=false) {
  const groups=new Map();
  for(const law of laws) {
    if(!law.n || law.E==null || law.enthalpy || law.expSlope) continue;
    const key=law.n+'_'+law.E;
    if(!groups.has(key)) groups.set(key,{key,n:law.n,Q:law.E,rows:[]});
    groups.get(key).rows.push(law);
  }
  const points=[...groups.values()].sort((a,b)=>a.n-b.n || a.Q-b.Q);
  const count=points.reduce((n,p)=>n+p.rows.length,0);
  if(!count) return {points,count,svg:''};
  const w=compact?386:790,h=compact?315:375;
  const left=compact?58:66,right=w-19,top=poster?62:15,bottom=h-(poster?83:52);
  const width=right-left,height=bottom-top;
  const xTitle=t('应力指数 n（对数轴）','Stress exponent n (log scale)');
  const yTitle=t('活化能 Q (kJ/mol)','Activation energy Q (kJ/mol)');
  const title=t('流动律参数分布','Flow law parameters');
  let out='';
  const maxN=Math.max(20,...points.map(p=>p.n));
  for(const n of [1,1.5,2,3,4,5,7,10,15,20,25].filter(n=>n<=maxN)){
    const x=left+width*log10(n)/log10(maxN);
    if(!compact||![1.5,5,15].includes(n)) out+=stroke(x,top,x,bottom)+label(x,bottom+19,n);
  }
  const maxQ=Math.max(800,Math.ceil(Math.max(...points.map(p=>p.Q))/100)*100);
  for(let q=0;q<=maxQ;q+=100) {
    const y=bottom-height*q/maxQ;
    out+=stroke(left,y,right,y)+label(left-10,y+4,q,'end');
  }
  out+=`<path d="M${left} ${top}V${bottom}H${right}" stroke="#82999f" fill="none"/>`
    +label((left+right)/2,bottom+42,xTitle,'middle','font-weight="550"')
    +label(0,0,yTitle,'middle',`transform="translate(17,${(top+bottom)/2}) rotate(-90)" font-weight="550"`);
  const [mineral,rock]=colors;
  for(const p of points) {
    p.x=left+width*log10(p.n)/log10(maxN);
    p.y=bottom-height*p.Q/maxQ;
    const radius=(compact?4.5:5.5)+Math.min(3,(p.rows.length-1)*1.25);
    const minerals=p.rows.some(l=>l.kind==='mineral'),rocks=p.rows.some(l=>l.kind==='rock');
    const caption=p.rows.map(l=>lawName(l,t)+' · '+sources[l.refs[0]].author).join(' / ');
    const data=p.rows.map(l=>identifier(sources[l.refs[0]])).join(' | ');
    out+=`<g data-point="${p.key}" transform="translate(${p.x},${p.y})"><title>${escapeText(caption)} · n = ${p.n}, Q = ${p.Q} kJ/mol</title><desc>${escapeText(data)}</desc>`;
    if(rocks) out+=`<rect x="${-radius}" y="${-radius}" width="${radius*2}" height="${radius*2}" rx="1" fill="${rock}" fill-opacity=".82" stroke="white"/>`;
    if(minerals) out+=`<circle r="${rocks?radius*.68:radius}" fill="${mineral}" fill-opacity=".83" stroke="white"/>`;
    out+='</g>';
  }
  if(poster) {
    out+=label(22,29,'AIMER   /   '+title+'  ·  '+count,'start','font-weight="bold" font-size="18"')
      +label(w-18,29,'● '+t('矿物','Minerals')+'    ','end',`fill="${mineral}" transform="translate(-85,0)"`)
      +label(w-18,29,'■ '+t('岩石','Rocks'),'end',`fill="${rock}"`)
      +label(22,h-13,t('仅绘制同时列有 n、Q 的条目。重合点合并，文献与参数见配套 CSV。','Only entries with n and Q. Identical pairs overlap. See the parameter CSV for sources.'),'start');
  }
  const focusPoint=points.find(p=>p.key===focus)||points[0];
  if(!poster) out+=`<circle data-focus="" cx="${focusPoint.x}" cy="${focusPoint.y}" r="11" fill="none" stroke="${ink}" stroke-width="1.6" pointer-events="none"/>`;
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" role="img" aria-label="${title}" font-family="Arial, Noto Sans CJK SC, sans-serif" font-size="${compact?12:14}" fill="${ink}"><rect width="100%" height="100%" fill="white"/>${out}</svg>`;
  return {points,count,focusPoint,svg};
}
