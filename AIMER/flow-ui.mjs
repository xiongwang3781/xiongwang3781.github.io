import {slyPanel,mountSly} from './flow-sly.mjs?v=review8';
import {flowLaws,byKey,materials,mechanisms,measures,initialConditions,inputs,fromMap,
  bibliography,geoURL,evaluate,derivations,derivation,rankedLaws,publicationYear} from './flow-laws.mjs?v=crust1';
import {evidence,mountEvidence} from './flow-evidence.mjs?v=crust1';
import {sources,referenceRIS,identifier,referenceURL} from './sources.mjs?v=by27';
import {experiments} from './flow-samples.mjs?v=review7';
import {chart,series,overview,swatch,colors,lawName,lawParts,escapeText as esc,short,scientific,settingsLine,sampleLabel,
  flags,pointValue,probeText,termUnits,parameterCSV,curveCSV} from './flow-plot.mjs?v=crust1';

const $=id=>document.getElementById(id);
const mineralCount=new Set(flowLaws.filter(l=>l.kind==='mineral').map(l=>l.material)).size;
const rockCount=Object.keys(materials).length-mineralCount;
export function flowBanner(t) {
  return `<h1>${t('流动律参数库','Flow Law Catalogue')}</h1>
    <div class="flow-intro">
      <span>${mineralCount} ${t('类矿物','minerals')} · ${rockCount} ${t('类岩石','rocks')}</span>
      <button id="flow-to-catalog">${t('参数表','Parameters')} · ${flowLaws.length} ↓</button>
      <button id="flow-to-isto">${t('奥尔良 · 石英实验','Orléans · Quartz')} ↓</button>
      <button id="flow-to-sly">${t('低温压痕 · Sly','Indentation · Sly')} ↓</button>
      <button id="flow-to-ji">${t('嵇少丞等 · 文献对照','Ji et al. · Source check')} ↓</button>
      <button id="flow-to-refs">${t('参考文献','References')} · ${bibliography.length} ↓</button>
    </div>`;
}
const presets=[
  ['干橄榄石 · 三种机制','Dry olivine · mechanisms','ol-diff ol-gbs ol-dis',{}],
  ['水不饱和透辉石 · Li 2024','Unsaturated Di · Li 2024','di-li24',{T:1473,COH:202,stress:250,stressMin:100,stressMax:700}],
  ['透辉石晶格扩散 · Ghosh 2021','Di (Fo) · Ghosh 2021','di-fo21',{T:1423.15,d:1.22,stress:55.5,stressMin:8,stressMax:120}],
  ['湿钠长石 · Ab₁₀₀','Wet albite · Ab₁₀₀','ab-wet-diff ab-wet-dis',{T:1173,d:10,stress:30}],
  ['原顽火辉石–橄榄石 · PI-343','Protoenstatite–Ol · PI-343','en-343-diff en-343-dis',{T:1523.15,d:7,stress:150}],
  ['斜方顽火辉石–橄榄石 · PI-541','Orthoenstatite–Ol · PI-541','en-541-diff en-541-dis',{T:1523.15,d:8,stress:250}],
  ['大麻坪橄榄石 · 姜等 2026','Damaping olivine · Jiang 2026','ol-zheng26',{T:1473,stress:300,stressMin:100,stressMax:600}],
  ['干拉长石 · Bystricky 2027','Dry labradorite · Bystricky 2027','by27-all-pl-diff by27-all-pl-dis',{T:1423.15,d:3.5,stress:150,stressMin:10,stressMax:400,TMin:1323.15,TMax:1423.15,exponent:-5}],
  ['干斜长石–单斜辉石 · PI-573','Dry Pl–Cpx · PI-573','by27-pi-573-t5-diff by27-pi-573-t5-dis',{T:1423.15,d:2.9,stress:200,stressMin:10,stressMax:500,TMin:1373.15,TMax:1448.15,exponent:-5}],
  ['单斜辉石–斜长石 · Zhang 2025','Cpx–Pl · Zhang 2025','cpxpl-as cpxpl-added',{T:1323,stress:150,stressMin:10,stressMax:500}],
  ['湿橄榄石 · Silber 2022','Wet olivine · Silber 2022','sil22-sc-2-0.7 sil22-sc-3-0.7 sil22-sc-2-1 sil22-sc-3-1',{T:1073,P:10,d:.77,Cwt:735,stress:70}],
  ['干橄榄石 · Silber 2025','Dry olivine · Silber 2025','sil25-sc-2-295 sil25-sc-3-295 sil25-sc-2-375 sil25-sc-3-375',{T:1100,P:5,d:.35,stress:510}],
  ['镁橄榄石 · Li 2026','Forsterite · Li 2026','fo-li26',{T:1473,d:.78,stress:112.9,stressMin:40,stressMax:400,exponent:-5.5,TMin:1423,TMax:1523}],
  ['干橄榄石–单斜辉石 · Zheng 2026','Dry Ol–Cpx · Zheng 2026','olcpx-10 olcpx-30 olcpx-50 ol-zheng26 di-zheng26',{T:1473,stress:350,stressMin:100,stressMax:650,exponent:-5,TMin:1423,TMax:1523}],
  ['橄榄石 · 干湿与红外标定','Olivine · water calibrations','ol-dis ol-WH23-1 ol-HK03-1',{T:1523,P:.3,stress:100,exponent:-5}],
  ['石英 · 粒径与水逸度','Quartz · grain size and water','qz-gss qz-ic',{T:1323,f:300,d:5,exponent:-6}],
  ['石英岩 · 熔体与校正','Quartzite · melt and corrections','qt-gt qt-melt qt-corr',{T:1173,stress:100,exponent:-6}],
  ['钙长石 · 干湿对比','Anorthite · dry and wet','an-dry-0 an-dry-1 an-wet-0 an-wet-1',{T:1323,d:3,stress:100,exponent:-5}],
  ['拉长石 · An₅₀ · 10 μm','Labradorite · An₅₀ · 10 μm','pl-lab22 pl-sillab122 pl-sillab522',{T:1473.15,stress:10,stressMin:2,stressMax:60}],
  ['拉长石 · An₆₀ · 区 I','Labradorite · An₆₀ · regime I','pl-lab98',{T:1473,d:14,stress:10,stressMin:2,stressMax:65}],
  ['湿斜长石 · An₆₀','Wet plagioclase · An₆₀','pl-diff pl-dis',{T:1173,d:10,stress:30,exponent:-7}],
  ['天然湿斜长石 · Baïsset 2024','Wet natural plagioclase · Baïsset 2024','pl-bai24',{T:1023.15,stress:200,exponent:-5.5,TMin:973.15,TMax:1073.15}],
  ['湿单斜辉石 · 水饱和','Wet Cpx · water saturated','cpx-wet-diff cpx-wet-dis',{T:1400,d:30,stress:100,exponent:-5}],
  ['透辉石 · 干湿与成分','Diopside · water and Fe','di-dry-dis di-wet-dis di-jiang',{T:1423,stress:100,stressMin:20,stressMax:450,exponent:-5}],
  ['干斜方辉石 · 两种约束','Dry Opx · two constraints','opx-r1523 opx-m1523 opx-dis',{T:1523,d:70,stress:7,exponent:-6}],
  ['湿斜方辉石 · 活化体积','Wet Opx · assumed V','opx-wet-diff opx-v10 opx-v20 opx-v30',{T:1593.15,d:20,stress:80,exponent:-6}],
  ['方解石 · 镁含量与粒径','Calcite · Mg and grain size','cal-diff cal-fine cal-coarse',{T:1073,d:50,stress:15,exponent:-5}],
  ['布里奇曼石 · 下地幔','Bridgmanite · lower mantle','brg-diff brg-3 brg-3.5',{T:1900,d:3000,stress:.1,stressMin:.001,exponent:-16}],
  ['纯橄岩 · 干湿与应力','Dunite · water and stress','dun-high dun-aheim dun-low dun-dry',{T:1523,stress:100,exponent:-5}],
  ['辉绿岩 · 三种样品','Diabase · three samples','db-old db-md db-col',{T:1223,stress:300,exponent:-6}],
  ['下地壳 · 麻粒岩与角闪岩','Granulite and amphibolite','gra-f gra-m gra-wen amp',{T:1100,stress:100,exponent:-6}],
  ['花岗岩、石英岩与闪长岩 · Hansen 1982','Granite, quartzite and diorite · Hansen 1982','gr-h82-dry gr-h82-wet qt-h82-dry qt-hansen dior-h82',{T:1033.15,stress:500,stressMin:100,stressMax:1500,TMin:800,TMax:1350,exponent:-6}],
  ['云母与云母片岩 · Tokle 2023','Micas and mica schist · Tokle 2023','ms-power ms-exp bt-easy bt-hard msch-x45z',{T:673.15,stress:40,stressMin:10,stressMax:150,TMin:293.15,TMax:673.15,exponent:-5}],
  ['蓝闪石 · 高低应力与扩散','Glaucophane · glide, creep and diffusion','gl-glide gl bs',{T:923.15,L:2.1,stress:1100,stressMin:70,stressMax:2800,exponent:-5}],
  ['蓝闪石与蓝片岩 · 剪切','Glaucophane and blueschist','gl bs',{T:948,stress:100,exponent:-5}],
  ['岩盐 · 高低应力','Rock salt · stress regimes','salt-low salt-high',{T:400,stress:5,stressMin:.01,stressMax:100,exponent:-9}],
  ['辉长岩与辉绿岩 · 下地壳','Gabbro and diabase','gab db-md db-col',{T:1323.15,stress:300,stressMin:10,exponent:-5}],
  ['硬石膏 · 压痕实验','Anhydrite · indentation','anh',{T:1193.15,stress:15,stressMin:5,stressMax:50,exponent:-5}],
  ['房山白云岩 · 高低温','Dolomite · two regimes','dol-ltp dol-dis',{T:1100,stress:400,stressMin:50,stressMax:1000,exponent:-5,TMin:300,TMax:1250}],
  ['角闪岩 · 钙质角闪石含量','Amphibolites · calcic amphibole','amp-wang amp gra-f gra-m',{T:1073.15,stress:600,exponent:-14,stressMin:10,stressMax:1500,TMin:773.15,TMax:1273.15}],
  ['藏南下地壳 · 斜长石成分','Southern Tibet · plagioclase','wang-s1-2 wang-s1-4 wang-s1-3 wang-s1-5 wang-s1-6',{T:973.15,exponent:-13}],
  ['藏南下地壳 · 表 S1 端元','Southern Tibet · Table S1','wang-s1-1 wang-s1-3 wang-s1-9 wang-s1-10 wang-s1-11',{T:973.15,exponent:-13}],
  ['奥尔良 · Tana 石英岩','Orléans · Tana quartzite','qt-ghosh qt-ghosh-r092 qt-hirth',{T:1173.15,f:1500,P:1,stress:125,stressMin:15,stressMax:500,exponent:-6,TMin:973.15,TMax:1223.15}],
  ['石英岩 · Simpson 原样与加水','Simpson quartzite · water','qt-koch-wet qt-koch-dry',{T:1073.15,P:1,stress:300,exponent:-6}],
  ['辉石 · 透辉石至硬玉','Pyroxene · Di to Jd','mo-di mo-75 mo-50 mo-jd',{T:1273.15,stress:600,stressMin:35,stressMax:2800,TMin:1140,TMax:1430,exponent:-5}],
  ['石英岩 · Quadrant 与 Simpson','Quartzite · Quadrant and Simpson','qt-hansen qt-koch-wet qt-koch-dry',{T:1033.15,P:1,stress:300,stressMin:20,stressMax:1500,exponent:-6}],
  ['石榴石 · 归一化流动律','Garnets · normalized law','grt-wj-alm grt-wj-grs grt-wj-pyr grt-wj-sps grt-wj-uv',{T:1423,stress:150,stressMin:40,stressMax:650,TMin:1330,TMax:1560,exponent:-6}],
  ['攀枝花辉长岩 · 两个温区','Panzhihua gabbro · two regimes','gab-he-hot gab-he-mid',{T:1273.15,stress:500,stressMin:50,stressMax:1500,TMin:1140,TMax:1450,exponent:-5}],
  ['合成石盐 · 两个温区','Synthetic halite · two regimes','salt-fr-cool salt-fr-hot',{T:673.15,stress:15,stressMin:.1,stressMax:100,TMin:500,TMax:1100,exponent:-5}],
  ['强度剖面 · 地壳与地幔','Strength · crust and mantle','qt-hirth ol-dis',{T:973,f:100,P:1,exponent:-15}]
];
function preset(i) {
  const conditions={...initialConditions,...presets[i][3]};
  conditions.TMin=presets[i][3].TMin??Math.max(300,Math.floor((conditions.T-300)/100)*100);
  conditions.TMax=presets[i][3].TMax??Math.min(2200,conditions.TMin+700);
  return {keys:presets[i][2].split(' '),conditions,index:i};
}
const openingPreset=presets.findIndex(row=>row[2].startsWith('qt-ghosh '));
let state=preset(openingPreset), inverse=false, overlay=true,resizeFlow=()=>{};
let displayOverview=false,focusKey='';
const baseFilters={q:'',kind:'',material:'',mechanism:'',derivation:'',selected:false,latest:true};
const filters={...baseFilters};
const clearFilters=()=>Object.assign(filters,baseFilters);
export function compareMap(s) {
  state={...fromMap(s),index:-1};
  inverse=false;
  clearFilters();
}
export function compareStrength(s) {
  state=preset(presets.length-1);
  state.conditions.exponent=s.exponent;
  state.conditions.T=s.tm+273.15;
  state.conditions.P=9.81*2.8*s.moho/1000;
  state.conditions.TMin=500;
  state.conditions.TMax=1400;
  inverse=true;
  clearFilters();
}
export function resizeComparison() {resizeFlow();}
const selected=()=>state.keys.map(key=>byKey.get(key));
const ext=(url,caption)=>`<a href="${esc(url)}" target="_blank" rel="noopener">${esc(caption)} ↗</a>`;
const doiLink=(ref,caption)=>ext(referenceURL(ref),caption??identifier(ref));
const cite=b=>`<b>${esc(b.author)}</b>. ${esc(b.title)}. <em>${esc(b.publication)}</em>. ${doiLink(b)}`;
const norm=v=>v.normalize('NFKD').replace(/\p{Mark}/gu,'').toLowerCase().trim();
const index=new Map(flowLaws.map(l=>[l.key,norm([l.key,...materials[l.material],...l.variant,
  ...mechanisms[l.mechanism],...measures[l.measure],...derivations[derivation(l)],...l.note,l.locator,l.map,...l.refs,
  ...l.refs.flatMap(id=>Object.values(sources[id]))].join(' '))]));
function results() {
  const words=norm(filters.q).split(/\s+/);
  const matchesMaterial=l=>filters.material==='quartz-family'?['qz','qt'].includes(l.material):
    !filters.material||l.material===filters.material;
  const list=flowLaws.filter(l=>(!filters.selected||state.keys.includes(l.key)) &&
    matchesMaterial(l) && (!filters.kind||l.kind===filters.kind) &&
    (!filters.derivation||derivation(l)===filters.derivation) &&
    (!filters.mechanism||l.mechanism===filters.mechanism) && words.every(w=>index.get(l.key).includes(w)));
  return rankedLaws(list,filters.latest);
}

function controls(t) {
  return {
    T:[t('温度','Temperature'),'K',290,2200,1],
    P:[t('压力','Pressure'),'GPa',0,10,.01],
    Peff:[t('有效压力','Effective P'),'GPa',0,8,.01],
    stress:[t('应力','Stress'),'MPa',.001,4000,'log'],
    exponent:[t('log₁₀ 应变率','log₁₀ rate'),'s⁻¹',-20,-1,.1],
    d:[t('晶粒直径','Grain size'),'μm',.1,10000,'log'],
    L:[t('颈部长度','Neck length'),'μm',.1,100000,'log'],
    f:[t('水逸度','Fugacity'),'MPa',1,150000,'log'],
    Cwt:[t('水质量含量','Water by mass'),'ppm wt',1,10000,'log'],
    COH:[t('含水量','Water'),'H/10⁶ Si',1,10000,'log'],
    XMg:[t('MgCO₃ 摩尔分数','MgCO₃ fraction'),'',.001,.17,'log']
  };
}
// Keep the comparison in the URL fragment. Never serialize uploads, search
// text or the user's other workspaces. Presets use stable law IDs.
export function comparisonHash() {
  const q=new URLSearchParams();
  const base=state.index<0?initialConditions:preset(state.index).conditions;
  if(state.index<0) q.set('laws',state.keys.join(','));
  else q.set('example',state.keys[0]);
  if(inverse) q.set('view','stress');
  if(!overlay) q.set('points','0');
  for(const [k,v] of Object.entries(state.conditions)) if(v!==base[k]) q.set(k,v);
  return '#flow-law?'+q;
}
function validRange(key,lo,hi) {
  return key==='T'?hi-lo>=1:hi/lo>=1.01;
}
export function restoreComparison(query) {
  const q=new URLSearchParams(query);
  const i=presets.findIndex(row=>row[2].split(' ')[0]===q.get('example'));
  const next=i>=0?preset(i):{keys:(q.get('laws')||'').split(','),conditions:{...initialConditions},index:-1};
  const {keys,conditions:s}=next;
  if(keys.length>colors.length || new Set(keys).size!==keys.length || !keys.every(k=>byKey.has(k))) return false;
  const defs=controls(zh=>zh);
  for(const k of Object.keys(s)) if(q.has(k)) {
    const v=Number(q.get(k)),spec=defs[k.replace(/Min$|Max$/,'')];
    if(!q.get(k).trim() || !Number.isFinite(v) ||
      (k==='cpxP'?![.15,.3].includes(v):v<spec[2] || v>spec[3])) return false;
    s[k]=v;
  }
  if(!validRange('T',s.TMin,s.TMax) || !validRange('stress',s.stressMin,s.stressMax)) return false;
  state=next;
  inverse=q.get('view')==='stress';
  overlay=q.get('points')!=='0';
  displayOverview=false;
  clearFilters();
  reconcileRange();
  return true;
}
const boundsText=([a,b],unit,open=false)=>[a===b?a:a==null?'≤ '+b:b==null?'≥ '+a:open?'< '+b:a+'–'+b,unit].join(' ').trim();
function domain(l,t) {
  const list=[];
  if(l.fixedT) list.push('T = '+l.fixedT+' K');
  if(l.fixedP) list.push(t('参考围压','Reference P')+' '+l.fixedP+' GPa');
  if(l.fixedF) list.push('fH₂O = '+l.fixedF+' MPa');
  if(l.pair) list.push('P / fH₂O = 150 / 140, 300 / 280 MPa');
  if(l.temperature) list.push('T '+boundsText(l.temperature,'K'));
  if(l.pressure) list.push((l.effectiveP?'Pₑ ':'P ')+boundsText(l.pressure,'GPa',l.upperOpen));
  if(l.stress) list.push('σ '+boundsText(l.stress,'MPa'));
  if(l.rate) list.push('ε̇ '+l.rate.map(r=>scientific(Math.log10(r))).join(' – ')+' s⁻¹');
  if(l.waterRange) list.push(boundsText(l.waterRange,l.water==='Cwt'?'ppm wt':'H/10⁶ Si'));
  if(l.size) list.push((l.neck?'L ':'d ')+boundsText(l.size,'μm'));
  if(l.activeSize) list.push(t('适用粒径','Active size')+' '+boundsText(l.activeSize,'μm'));
  if(l.mgRange) list.push('XMg '+boundsText(l.mgRange,''));
  return list.length?list.join('   ·   '):t('未收录定量边界，使用前请核对原文。','Numerical bounds unavailable. Check the original study.');
}
const coeff=l=>l.alpha?'α = '+l.alpha:l.transport?'D + δD':(l.C||l.expSlope?'C = ':'')+scientific(Math.log10(l.C??l.A));
const logA=l=>l.A?Number(Math.log10(l.A).toFixed(4)):null;
const superscripts=s=>esc(s).replace(/\^([−\d.]+)/g,'<sup>$1</sup>');
const getRefs=l=>l.refs.map(id=>sources[id]);
const geoLink=l=>l.geo?ext(geoURL(l),'GeoParams.jl'):'';
function formula(l) {
  if(l.peierls) return 'ε̇ = A (σ/μ)² exp[−1000 H (1 − σ/σₚ)² / (R T)]';
  if(l.expSlope) return 'ε̇ = C σ² exp[α σ − 1000 Q / (R T)]';
  if(l.alpha) return 'ln ε̇ = ln ε̇₀ + α σ';
  if(l.transport) return 'ε̇ = 42 Ω σ / (R T d²) · (D + π δD / d)';
  const part=[l.C?'C(T)':'A',(l.normalized?'(σ<sub>eq</sub> / 1 MPa)':'σ')+'<sup>'+l.n+'</sup>'];
  if(l.p) part.push((l.neck?'L':l.normalized?'(d / 1 μm)':'d')+'<sup>−'+l.p+'</sup>');
  if(l.r) part.push((l.water==='Cwt'?'C<sub>wt</sub>':l.water?'C<sub>OH</sub>':'f<sub>H₂O</sub>')+'<sup>'+l.r+'</sup>');
  if(l.u) part.push('X<sub>Mg</sub><sup>'+l.u+'</sup>');
  if(!l.C) part.push('exp[−1000 '+(l.enthalpy?'H':l.V?'(Q + '+(l.effectiveP?'Pₑ':'P')+' V)':'Q')+' / (R T)]');
  return 'ε̇ = '+part.join(' ');
}
function paramBlock(l,t) {
  const terms=l.alpha?[['ln ε̇₀',l.lnRate0],['α',l.alpha+' MPa⁻¹']]:l.transport?[
    ['D',l.transport.D+' m²/s'],['δD',l.transport.deltaD+' m³/s'],['Ω',l.transport.omega+' m³/mol']
  ]:[
    [l.C?'C(T)':l.expSlope?'C':'A',scientific(Math.log10(l.C??l.A),6)+' '+superscripts(termUnits(l))],
    [l.expSlope?'log₁₀ C':'log₁₀ A',logA(l)],
    [l.expSlope||l.peierls?'σⁿ · n':'n',l.n],['p',l.p],['r',l.r],['u',l.u],
    [l.enthalpy?'H':'Q',l.E==null?null:l.E+' kJ/mol'],['V',l.V==null?null:l.V+' cm³/mol']
  ];
  if(l.expSlope) terms.push(['α',l.expSlope+' MPa⁻¹']);
  if(l.peierls) terms.push(['μ',l.mu+' MPa'],['σₚ',l.peierls+' MPa']);
  if(!l.C && !l.alpha) terms.push(['R',(l.R??8.314)+' J/(mol K)']);
  const p=evaluate(l,state.conditions,inverse);
  // A shared DD05 dislocation term should return to the selected sieve class.
  const run=l.run??l.runs?.find(r=>state.keys.some(k=>k==='dd05-'+r))??l.runs?.[0];
  return `<div class="flow-detail">
    <div class="flow-formula">${formula(l)}</div>
    <div class="flow-terms">${terms.filter(([,v])=>v!=null).map(([k,v])=>`<span><b>${k}</b> ${v}</span>`).join('')}</div>
    ${l.original?`<p>${t('原式','As published')}　${superscripts(l.original)}</p>`:''}
    <p>${t(...measures[l.measure])} · ${l.transport?t('此式的 σ 和 d 按 Pa 和 m 计算。','Here σ and d use Pa and m.'):t('σ 用 MPa，长度用 μm，T 用 K，P 用 GPa。','Use σ in MPa, lengths in μm, T in K and P in GPa.')}</p>
    <h3>${t(...derivations[derivation(l)])} · ${t('适用条件','Scope')}</h3>
    <p>${esc(domain(l,t))}</p><p>${esc(t(...l.note))}</p>
    <p class="flow-at">${settingsLine(l,p)} · ${inverse?'ε̇ = '+scientific(state.conditions.exponent)+' s⁻¹':'σ = '+state.conditions.stress+' MPa'}
      → <b>${pointValue({p,y:inverse?p.logStress:p.logRate},inverse)}</b> ${flags(p,t)}</p>
    <h3>${t('出处','Sources')}　${esc(l.locator)}</h3>
    ${l.s1?`<p>${t('数值采用 Wang 等（2026）补充表 S1。其他论文用于说明其来源或模型依据。','Values follow Wang et al. (2026), supplementary Table S1. Other references document the inputs or rationale.')}</p>`:''}
    ${l.geo?`<p>${t('参数转录核对','Coefficient record')} · ${geoLink(l)}</p>`:''}
    ${getRefs(l).map(b=>`<p>${cite(b)}</p>`).join('')}
    <div class="flow-row">${l.map?`<a href="#${l.map}${run?'?run='+run:''}">${t('查看变形机制图','View mechanism map')} ↗</a>`:''}
    ${l.strength?`<a href="#strength">${t('查看强度剖面','View strength profile')} ↗</a>`:''}
    </div></div>`;
}

function methods(t,icon) {
  return `<details id="methods" class="info"><summary>${icon('book')}${t('计算方法与使用限制','Methods and limitations')}${icon('down')}</summary>
    <div class="prose">
      <p>${t('本库收录 AIMER 机制图、岩石圈强度剖面所用的蠕变项，并补充常见矿物和整岩的实验标定。每行是一项流动律、独立拟合或指定情景。','This catalogue includes the creep terms used in AIMER maps and lithospheric strength profiles, alongside additional mineral and whole-rock experiments. Each row represents a term, an alternative fit or a specified scenario.')}</p>
      <p class="math">ε̇ = A σ<sup>n</sup> d<sup>−p</sup> W<sup>r</sup> X<sub>Mg</sub><sup>u</sup> exp[−1000 (Q + PV) / (RT)]</p>
      <p>${t('应变率 ε̇ 用 s⁻¹，应力 σ 用 MPa，粒径 d 用 μm，温度 T 用 K。活化能 Q（或表观活化焓 H）用 kJ/mol，压力 P 用 GPa，活化体积 V 用 cm³/mol。1 GPa·cm³/mol = 1 kJ/mol。R 通常取 8.314 J/(mol·K)。','Use ε̇ in s⁻¹, σ in MPa, d in μm, T in K, activation energy Q (or apparent activation enthalpy H) in kJ/mol, P in GPa and V in cm³/mol. 1 GPa·cm³/mol = 1 kJ/mol. R is normally 8.314 J/(mol·K).')}</p>
      <p>${t('n 为应力指数，p 为粒径指数，r 为水的指数，u 为 MgCO₃ 摩尔分数的指数。W 依原式取水逸度 fH₂O（MPa）或含水量 Cₒₕ（H/10⁶ Si）。A 的单位随这些指数变化，不能直接比较。破折号表示该项未纳入，不代表实测为零。','n, p, r and u describe stress, grain size, water and MgCO₃ mole fraction, respectively. W is either water fugacity (MPa) or Cₒₕ (H/10⁶ Si). Prefactor units depend on the exponents. A dash means omitted. Explicit zeros are shown separately.')}</p>
      <p>${t('第一张图固定温度，幂律的双对数斜率为 n。第二张图固定应变率，逐项反解应力。交点表示两项预测值相等，此时可能有其他机制占优。固定温度拟合只在对应温度显示单点。房山白云岩低温段用 ln ε̇ = ln ε̇₀ + ασ，两段之间留空。','At fixed temperature the log–log slope of a power law is n. The second plot solves for stress at a fixed strain rate. Crossings show two rates are equal, even if another term dominates. Fixed-temperature fits plot as single points. Low-temperature Fangshan dolomite follows ln ε̇ = ln ε̇₀ + ασ. The transitional interval is blank.')}</p>
      <p>${t('空心圆为文献表中的同温度实验数据。Tana 石英岩只叠加含 0.1 wt% 添加水的实验，透辉石用水饱和实验值，硬石膏用压痕换算的参考值，辉长岩用时间校正值。切换到温度图时不叠加实验点。','Open circles denote data at the displayed temperature. Tana quartzite includes only runs with 0.1 wt% added water. Diopside uses saturated runs, anhydrite uses converted indentation values, and gabbro uses time-corrected rates. Experimental points appear only in the stress–rate view.')}</p>
      <p>${t('各项独立绘制，不对不同实验、替代拟合或情景求和。图上虚线表示超出已录入的实验条件或采用外推情景。实线只表示没有触发这些提示，部分文献的实验范围尚未完整录入。地质应变率常远低于实验范围，定量使用前请核实原文。','Terms are independent. Alternative fits and scenarios are never added. Dashes denote extrapolations beyond recorded bounds or assumed scenarios. A solid line only means no such flag, as some experimental ranges are incomplete. Geological rates often fall far below experimental ones. Consult the source before quantitative use.')}</p>
      <p>${t('部分参数来自论文汇编、补充材料或 GeoParams.jl 的文献整理。点开条目可核对转录记录。未注明压力项时不附加 PV。湿样没有 r 时，含水条件已由实验限定。','Some coefficients come from compilations, supplements or GeoParams.jl records. Open a row for provenance. No PV term is added where absent. For wet fits without r, water conditions are specific to the experiments.')}</p>
    </div></details>
    <details id="flow-refs" class="info"><summary>${icon('book')}${t('参考文献','References')} · ${bibliography.length}${icon('down')}</summary>
    <div class="prose"><div class="flow-row"><p>${t('矿物','Minerals')} ${mineralCount}　${t('岩石','Rocks')} ${rockCount}　${t('参数条目','Entries')} ${flowLaws.length}</p>
      <button class="outline" id="flow-ris-all">${icon('export',16)}${t('全部引文','All references')} · RIS</button></div>
    <ol>${bibliography.map(b=>`<li>${cite(b)} <button class="flow-link" data-ref="${esc(identifier(b))}">${t('查参数','Find entries')} ↑</button></li>`).join('')}</ol></div>
    </details>`;
}

const choice=(v,label,selected)=>`<option value="${esc(v)}" ${v===selected?'selected':''}>${esc(label)}</option>`;
function catalog(t,icon,action) {
  const group=(id,label,values)=>`<select id="flow-${id}" aria-label="${label}">${choice('',label,filters[id])}
    ${Object.entries(values).map(([k,v])=>choice(k,t(...v),filters[id])).join('')}</select>`;
  return `<section class="panel" id="flow-catalog">
    <div class="panel-title"><h2>${t('流动律参数库','Flow law catalogue')} <span id="flow-count" class="badge"></span></h2>
      <div class="actions">${action('flow-ris',t('引文 · RIS','Cite · RIS'),'book','outline')}
      ${action('flow-csv',t('参数表 · CSV','Parameters · CSV'),'export','outline')}</div></div>
    <div class="flow-filters">
      <input type="search" id="flow-q" aria-label="${t('搜索参数库','Search catalogue')}" placeholder="${t('材料、实验条件、作者或 DOI','Material, condition, author or DOI')}" value="${esc(filters.q)}">
      ${group('kind',t('全部类别','All types'),{mineral:['矿物','Minerals'],rock:['岩石','Rocks']})}
      ${group('material',t('全部材料','All materials'),{'quartz-family':['石英与石英岩','Quartz and quartzite'],...materials})}
      ${group('mechanism',t('全部机制','All mechanisms'),mechanisms)}
      ${group('derivation',t('全部来源','All sources'),derivations)}
      <button class="flow-link" id="flow-all">${t('重置筛选','Reset filters')}</button>
    </div>
    <div class="flow-versions">
      <div class="flow-switch"><button id="flow-latest">${t('最新拟合','Latest fits')}</button>
        <button id="flow-history">${t('全部版本','All versions')}</button></div>
      <button class="flow-link" id="flow-quartz">${t('石英与石英岩','Quartz and quartzite')}</button>
      <span>${t('最新拟合按材料、机制和水条件分组，同年并列。适用性请查实验条件。','Latest year per material, mechanism and water condition, including ties. Check experimental conditions before use.')}</span>
    </div>
    <div class="flow-actions">
      <div class="flow-switch">
        <button id="flow-show-table">${t('参数表','Table')}</button>
        <button id="flow-show-overview">${t('参数分布图','Parameter plot')}</button>
      </div>
      <label class="toggle"><input type="checkbox" id="flow-selected" ${filters.selected?'checked':''}>${t('仅看已选','Selected only')}</label>
      <button id="flow-clear" class="flow-link">${t('清空对比','Clear selection')}</button>
      <button id="flow-view" class="flow-link"></button>
    </div>
    <div id="flow-overview" hidden></div>
    <div class="flow-scroll" tabindex="0" aria-label="${t('参数表','Parameter table')}">
      <table><thead><tr><th>${t('对比','Plot')}</th><th>${t('材料与条件','Material and fit')}</th><th>${t('机制','Mechanism')}</th>
        <th>A / C / C(T)</th><th>log₁₀ A / C</th><th>n</th><th>p</th><th>r</th><th>u</th><th>Q / H<br><small>kJ/mol</small></th><th>V<br><small>cm³/mol</small></th>
        <th>${t('主要引文','Lead reference')}</th><th></th></tr></thead>
        <tbody id="flow-results"></tbody></table>
      <p id="flow-none" hidden>${t('没有符合条件的条目。请更换关键词或重置筛选。','No matching entries. Change the keywords or reset filters.')}</p>
    </div>
    <p class="flow-foot">${t('最多对比 5 项。点击材料名查看公式、单位、实验范围与全部引文。A 的单位因流动律而异，— 表示未使用。CSV 导出当前筛选结果，RIS 导出对应引文，可导入 Zotero。','Compare up to five terms. Click a name for the equation, units, bounds and sources. A has fit-specific units. A dash marks an omitted term. CSV exports filtered entries. RIS exports their references for Zotero.')}</p>
  </section>`;
}

function row(l,t,icon) {
  const active=state.keys.indexOf(l.key);
  const b=getRefs(l)[0];
  const cells=[[l.C||l.transport||l.alpha||l.expSlope?'':'A',coeff(l)],[l.expSlope?'log₁₀ C':'log₁₀ A',logA(l)],[l.expSlope||l.peierls?'σⁿ · n':'n',l.n],['p',l.transport?'2 + 3':l.p],['r',l.r],['u',l.u],
    [l.enthalpy?'':'Q',l.enthalpy?'H '+l.E:l.E],['V',l.V]];
  const water=l.r?(l.water==='Cwt'?'Cwt':l.water?'Cₒₕ':'fH₂O'):'';
  const sub=[t(...l.variant),l.C?l.fixedT+' K':'',water,
    !l.s1 && derivation(l)!=='fit'?t(...derivations[derivation(l)]):''].filter(Boolean).join(' · ');
  return `<tr data-id="${l.key}" ${active>=0?`class="is-plotted" style="--trace:${colors[active]}"`:''}>
    <td><label><input type="checkbox" data-compare="${l.key}" aria-label="${esc(lawName(l,t))}" ${active>=0?'checked':''}></label></td>
    <td><button data-detail="${l.key}"><b>${t(...materials[l.material])}</b> <small class="flow-year">${publicationYear(l)}</small><span>${esc(sub)}</span></button></td>
    <td>${t(...mechanisms[l.mechanism])}</td>
    ${cells.map(([k,v])=>`<td data-param="${k}" ${v==null?'class="omitted"':''}>${v??'—'}</td>`).join('')}
    <td>${doiLink(b,b.author)}${l.refs.length>1?` <button class="flow-link" data-detail="${l.key}">+${l.refs.length-1}</button>`:''}</td>
    <td><button data-detail="${l.key}" aria-label="${t('详情','Details')} · ${esc(lawName(l,t))}">${icon('book',17)}</button></td>
  </tr>`;
}

function renderOverview(t,icon,list) {
  const group=$('flow-overview');
  const {points,count,focusPoint,svg}=overview(list,t,focusKey,group.clientWidth<730);
  if(!count) {
    group.innerHTML=`<p class="flow-foot">${t('当前筛选中没有同时列出 n 和 Q 的条目。请切换到参数表查看其他公式。','No entries in this selection have both n and Q. Switch to the table for other formulations.')}</p>`;
    return;
  }
  group.innerHTML=`<div class="flow-scatter">
    <div><div class="flow-legend">
      <b style="color:${colors[0]}">● ${t('矿物','Minerals')}</b>
      <b style="color:${colors[1]}">■ ${t('岩石','Rocks')}</b>
      <span>${count} / ${list.length} ${t('项含 n 和 Q','entries with n and Q')}</span>
      <button id="flow-scatter-svg" class="flow-link">${icon('export',14)} SVG</button>
    </div><div id="flow-scatter-plot">${svg}</div></div>
    <div class="flow-point">
      <b>${t('选点查看流动律','Select a point')}</b>
      <p class="muted">${t('点击图中数据点，或通过下拉框选择。相同的 n 和 Q 合并显示。','Click a marker or use the list. Identical n and Q pairs are grouped.')}</p>
      <select aria-label="${t('应力指数与活化能','Stress exponent and activation energy')}" id="flow-point-pick">
      ${points.map(p=>choice(p.key,'n = '+p.n+'   ·   Q = '+p.Q+' kJ/mol',focusPoint.key)).join('')}</select>
      <div id="flow-point-entries"></div>
      <p class="muted">${t('仅比较参数分布。含 H、C(T)、扩散系数或低温指数律的记录请查参数表。','For enthalpy H, C(T), diffusion coefficients or exponential plasticity, see the table.')}</p>
    </div>
  </div>`;
  const showPoint=p=>{
    focusKey=p.key;
    $('flow-point-pick').value=p.key;
    const ring=group.querySelector('[data-focus]');
    ring.setAttribute('cx',p.x);
    ring.setAttribute('cy',p.y);
    $('flow-point-entries').innerHTML=p.rows.map(l=>`<div class="flow-hit">
      <label><input type="checkbox" data-compare="${l.key}" ${state.keys.includes(l.key)?'checked':''}>${t('对比','Compare')}</label>
      <button data-detail="${l.key}">${esc(lawName(l,t))}</button><span>${esc(sources[l.refs[0]].author)}</span></div>`).join('');
  };
  showPoint(focusPoint);
  $('flow-point-pick').onchange=e=>showPoint(points.find(p=>p.key===e.target.value));
  $('flow-scatter-plot').onclick=e=>{
    const svg=$('flow-scatter-plot').firstElementChild;
    const {x,y}=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
    const dist=p=>Math.hypot(p.x-x,p.y-y);
    const closest=points.reduce((a,b)=>dist(a)<dist(b)?a:b);
    if(dist(closest)<=18) showPoint(closest);
  };
}
function updateTable(t,icon,reset=false) {
  const list=results();
  const previous=document.activeElement?.dataset.compare;
  $('flow-show-table').setAttribute('aria-pressed',!displayOverview);
  $('flow-latest').setAttribute('aria-pressed',filters.latest);
  $('flow-history').setAttribute('aria-pressed',!filters.latest);
  $('flow-show-overview').setAttribute('aria-pressed',displayOverview);
  $('flow-overview').hidden=!displayOverview;
  $('flow-results').closest('.flow-scroll').hidden=displayOverview;
  $('flow-results').innerHTML=displayOverview?'':list.map(l=>row(l,t,icon)).join('');
  if(displayOverview) renderOverview(t,icon,list);
  else $('flow-overview').replaceChildren();
  $('flow-count').textContent=list.length+' / '+flowLaws.length;
  $('flow-view').textContent=t('查看图表','View plot')+' ('+state.keys.length+'/'+colors.length+') ↑';
  $('flow-none').hidden=!!list.length;
  $('flow-csv').disabled=!list.length;
  $('flow-ris').disabled=!list.length;
  $('flow-clear').disabled=!state.keys.length;
  $('flow-selected').checked=filters.selected;
  if(reset) $('flow-results').closest('.flow-scroll').scrollTop=0;
  if(previous) document.querySelector('[data-compare="'+previous+'"]')?.focus({preventScroll:true});
  for(const option of $('flow-material').options) {
    option.hidden=!!option.value && !!filters.kind && !flowLaws.some(l=>l.kind===filters.kind&&l.material===option.value);
  }
}

function fieldKeys() {
  const fields=new Set(selected().flatMap(inputs));
  if(!inverse) fields.add('stress');
  else fields.add('exponent');
  return ['T','P','Peff','cpxP','stress','exponent','d','L','f','COH','Cwt','XMg'].filter(k=>fields.has(k));
}
function renderInputs(t,icon) {
  const s=state.conditions;
  const defs=controls(t);
  const fields=fieldKeys();
  const field=k=>{
    if(k==='cpxP')return `<div class="flow-pair"><label for="fl-cpxP">${t('饱和单斜辉石 · 围压 / 水逸度','Wet Cpx · P / fH₂O')} (MPa)</label>
      <select id="fl-cpxP">${choice(.15,'150 / 140',s.cpxP)}${choice(.3,'300 / 280',s.cpxP)}</select></div>`;
    const [name,unit,lo,hi,step]=defs[k];
    return `<div class="control"><label for="fl-${k}">${name}</label>
      <div class="input"><input type="number" id="fl-${k}" value="${s[k]}" min="${lo}" max="${hi}" step="any" required> ${unit}</div>
      <input type="range" id="fl-slide-${k}" aria-label="${name}" min="${step==='log'?Math.log10(lo):lo}" max="${step==='log'?Math.log10(hi):hi}" step="${step==='log'?'.001':step}">
      <div class="ends"><span>${lo}</span><span id="fl-hint-${k}"></span><span>${hi}</span></div></div>`;
  };
  const range=inverse?'T':'stress';
  const limits=defs[range];
  const bounds=['Min','Max'].map((end,i)=>`<input id="fl-${range+end}" type="number" aria-label="${t(i?'横轴上限':'横轴下限',i?'X maximum':'X minimum')}" min="${limits[2]}" max="${limits[3]}" step="any" value="${s[range+end]}" required>`);
  $('flow-controls').innerHTML=`<div class="flow-pick"><label for="flow-preset">${t('对比示例','Examples')}</label>
    <select id="flow-preset">${state.index<0?choice(-1,t('自选组合','Custom selection'),-1):''}
    ${presets.map(([zh,en],i)=>choice(i,t(zh,en),state.index)).join('')}</select></div>
    ${state.keys.length?fields.map(field).join(''):''}
    ${state.keys.length?`<details class="flow-limits"><summary>${t('横轴范围','X range')} · ${limits[1]} ${icon('down',14)}</summary>
      <div>${bounds.join('<span>–</span>')}</div>
      <p class="muted">${t('范围须包含读数点和固定温度。','Include the probe and fixed temperatures.')}</p></details>`:''}
    <button class="outline wide" id="flow-choose">${icon('layers',16)}${t('从参数库选择','Select from catalogue')} ↓</button>`;
}

function syncControls() {
  const s=state.conditions;
  for(const key of fieldKeys()) {
    if(key==='cpxP' || !$('fl-'+key)) continue;
    const v=s[key],num=$('fl-'+key),range=$('fl-slide-'+key);
    if(document.activeElement!==num) num.value=v;
    range.value=['d','L','f','COH','Cwt','stress','XMg'].includes(key)?Math.log10(v):v;
    range.style.setProperty('--progress',100*(range.value-range.min)/(range.max-range.min)+'%');
    range.setAttribute('aria-valuetext',v);
    $('fl-hint-'+key).textContent=key==='T'?Number((v-273.15).toFixed(2))+' °C':key==='exponent'?scientific(v)+' s⁻¹':'';
  }
  for(const k of ['TMin','TMax','stressMin','stressMax']) if($('fl-'+k)) $('fl-'+k).value=s[k];
}
function temperatures() {
  return selected().map(l=>l.fixedT??state.conditions.T);
}
function reconcileRange() {
  const s=state.conditions,temps=temperatures();
  s.TMin=Math.min(...temps,s.TMin);
  s.TMax=Math.max(...temps,s.TMax);
  s.stressMin=Math.min(s.stressMin,s.stress);
  s.stressMax=Math.max(s.stressMax,s.stress);
}
function caveats(data,t) {
  const traces=data.traces;
  const values=f=>new Set(traces.map(f));
  const messages=[];
  if(traces.some(tr=>tr.law.expSlope))
    messages.push(t('指数式的 σ² 是前因子。白云母两式为备选拟合，黑云母两式对应不同取向，各项不能相加。','The exponential forms have a σ² prefactor. Compare alternative muscovite fits and distinct biotite orientations separately.'));
  if(traces.some(tr=>tr.law.map==='blueschist'))
    messages.push(t('σ = 2τ，ε̇ = γ̇/√3。蓝片岩扩散项使用显微布丁颈长 L。蓝闪石集合体和蓝片岩的对比沿用 Hufford 等图 9。','σ = 2τ, ε̇ = γ̇/√3. Use microboudin neck length L for blueschist diffusion. Fig. 9 compares glaucophane aggregates with blueschist.'));
  if(traces.some(tr=>tr.law.refs.includes('By27')))
    messages.push(t('d 为变形后斜长石的算术平均粒径。总应变率仅对同一试次、同一拟合的两项求和。表 4 和表 5 为备选拟合。','Use the post-deformation mean Pl diameter. Sum the two rates only within a single fit. Tables 4 and 5 give alternatives.'));
  if(traces.some(tr=>tr.law.refs.includes('ZPl25')))
    messages.push(t('原样 1423 K 和加水组 1373 K 显著弱化，未参与 Q 拟合。对应模型值为外推。','Weakening at 1423 K (as-is) and 1373 K (water-added). Q fits exclude these series. Predictions there are extrapolations.'));
  if(traces.some(tr=>tr.law.refs.includes('Sil22')||tr.law.refs.includes('Sil25')))
    messages.push(t('同一材料的不同归一化假设仅作比较，不能相加。','Alternative normalizations for each material. Do not add the rates.'));
  if(traces.some(tr=>tr.law.refs.includes('WJ99')))
    messages.push(t('五种石榴石共用一个拟合。虚线超出对应矿物的稳态实验温度范围。','The garnets share one fit. Dashed segments lie outside the steady-flow temperature window of each composition.'));
  if(traces.some(tr=>tr.law.refs.includes('He03')||tr.law.refs.includes('Fr94')))
    messages.push(t('各温区单独计算。切换至固定应变率可同时查看两段。','Separate temperature regimes. Use fixed strain rate to view both branches.'));
  if(traces.some(tr=>tr.law.refs.includes('Mo10')))
    messages.push(t('辉石只显示实验温度和应力范围内的曲线。原文表 2 的 Di₂₅Jd₇₅ 参数无法复现表 1，已排除，见文献对照表 2.55。','Pyroxene curves are limited to the experimental T and stress windows. The Di₂₅Jd₇₅ fit fails to reproduce Table 1 and is excluded. See comparison row 2.55.'));
  if(traces.some(tr=>tr.law.refs.includes('G22')))
    messages.push(t('水逸度为独立输入，预设 1500 MPa 仅作演示。改变水逸度只影响曲线，实测点按原表保留。','Fugacity is set independently. The 1500 MPa preset is illustrative. Changing it affects the curves only. Observations retain their reported values.'));
  if(traces.some(tr=>tr.law.s1))
    messages.push(t('S1 标记的是 Wang 等（2026）的模型参数，反演值与替代值依表注单列。','S1 denotes Wang et al. (2026) model inputs. Inverted and proxy values are labelled.'));
  if(values(tr=>tr.law.measure).size>1)
    messages.push(t('应力定义不同，仅比较数量级。','Stress definitions differ. Compare orders of magnitude only.'));
  if(values(tr=>tr.point.p.P).size>1 || values(tr=>tr.point.p.T).size>1)
    messages.push(t('各项的温压条件不同或未指定，见下方读数。','P–T conditions differ or are unspecified. Check the readouts.'));
  if(values(tr=>tr.law.calibration).has('HK03') && values(tr=>tr.law.calibration).has('WH23'))
    messages.push(t('HK03 与 WH23 的红外标定不同，此处比较同一输入数值。','HK03 and WH23 use different IR scales. Numerical water inputs are held equal.'));
  if(data.inverse && traces.some(tr=>tr.dot))
    messages.push(t('固定温度的流动律只显示单点。','Fixed-temperature laws appear as single points.'));
  return messages.join(' ');
}
function reading({law,color,point},i,t,icon) {
  const name=lawName(law,t),issue=flags(point.p,t);
  return `<div class="flow-reading" style="--trace:${color}">
    <span class="flow-key">${swatch(i)}${i+1}</span>
    <button data-detail="${law.key}" class="flow-series"><b>${esc(name)}</b>
      <span>${settingsLine(law,point.p)} · ${t(...measures[law.measure])}</span></button>
    <div class="flow-metric"><b>${pointValue(point,inverse)}</b>${issue?`<span>${esc(issue)}</span>`:''}</div>
    <button data-remove="${law.key}" aria-label="${t('移除','Remove')} ${esc(name)}">${icon('close',15)}</button>
  </div>`;
}
function crossings(data,t) {
  if(!data.crossings.length) return '';
  const chips=data.crossings.map(({i,j,stress})=>`<button data-stress="${stress}"><b style="color:${colors[i]}">${i+1}</b>×<b style="color:${colors[j]}">${j+1}</b>　${stress} MPa</button>`);
  return `<div class="flow-cross">${t('等速交点','Crossings')} ${chips.join('')}</div>`;
}
// Keep only distinguishing labels in the small legend. The full names,
// conditions, extrapolation flags and values stay in the readout below.
function legend(traces,t) {
  const parts=traces.map(({law})=>lawParts(law,t));
  return traces.map(({law,color,points},i)=>{
    const name=lawName(law,t);
    const label=parts[i].filter((v,j)=>v && (parts.length===1 || parts.some(row=>row[j]!==v))).join(' · ');
    return `<button data-detail="${law.key}" style="color:${color}" title="${esc(name)}" aria-label="${esc(name)}">
      ${swatch(i)}${esc(label||name)}${points.length?'':t('（不适用）',' (inactive)')}</button>`;
  }).join('');
}
function draw(t,icon) {
  const s=state.conditions;
  const data=series(selected(),s,inverse,overlay);
  const empty=!data.traces.some(tr=>tr.points.length);
  for(const id of ['zoom','saveSVG','savePNG','saveCSV']) $(id).disabled=empty;
  $('flow-copy').disabled=!state.keys.length;
  for(const mode of ['rate','strength']) $('flow-'+mode).setAttribute('aria-pressed',(mode==='strength')===inverse);
  $('flow-probe').textContent=state.keys.length?probeText(data,s,t):'';
  $('flow-traces').innerHTML=legend(data.traces,t);
  const compact=$('flow-plot').clientWidth<540;
  $('flow-plot').innerHTML=empty?
    `<div class="flow-empty">${state.keys.length?t('当前条件不适用，请核对温度、粒径、应力或应变率范围。','Check the temperature, grain size, stress or rate range.'):t('从参数库勾选流动律，或选择对比示例。','Choose an example or select laws in the catalogue.')}</div>`:
    chart(data,s,t,{compact});
  const anyDash=data.traces.some(tr=>!tr.dot && tr.points.some(pt=>pt.p.issues.length));
  $('flow-caption').textContent=empty?'':[
    data.variable?t('点击图内取值','Click the plot to probe'):'',
    anyDash?t('虚线为外推或假设情景','Dashed lines indicate extrapolations or scenarios'):'',
    t('单项计算，未求和','Individual terms, no summation')].filter(Boolean).join(' · ');
  $('flow-warning').textContent=caveats(data,t);
  $('flow-observed').innerHTML=inverse?'':experimentTools(data,t);
  $('flow-readings').innerHTML=data.traces.map((tr,i)=>reading(tr,i,t,icon)).join('')+crossings(data,t);
  return data;
}
function experimentTools(data,t) {
  const plots=data.traces.filter(tr=>experiments(tr.law).length);
  if(!plots.length) return '';
  return `<label class="toggle"><input id="fl-overlay" type="checkbox" ${overlay?'checked':''}>${t('叠加同温度实验点','Overlay matching experiments')}</label>`+
    plots.map(({law,color,samples})=>{
      const observations=experiments(law);
      const ts=[...new Set(observations.map(o=>o.T))].sort((a,b)=>a-b);
      const stepField=observations[0].COH!=null?'COH':observations[0].d!=null?'d':null;
      const temperatures=ts.map(v=>choice(v,v+' K',state.conditions.T)).join('');
      const runs=[...new Set(samples.map(o=>o.run))].join(', ');
      return `<div class="flow-experiment"><span style="color:${color}">○ ${sampleLabel(law,t)} · ${esc(sources[law.refs[0]].author)} · ${law.sampleTable||'Table 1'}</span>
        ${stepField?`<select data-observation="${law.key}" aria-label="${t('实验加载阶段','Experimental step')}">
          <option value="">${t('选择加载阶段','Select a load step')}</option>
          ${observations.map((o,i)=>choice(i,o.run+' · '+o.T+' K · '+o[stepField]+(stepField==='d'?' μm · ':' H/10⁶ Si · ')+o.stress+' MPa',
            o.T===state.conditions.T && o[stepField]===state.conditions[stepField] && o.stress===state.conditions.stress?i:-1)).join('')}</select>`:
          `<select data-temperatures aria-label="${t('实验温度','Experimental T')}">${choice('',t('选择温度','Select T'),!ts.includes(state.conditions.T)?'':'-')}${temperatures}</select>`}
        ${overlay?`<span>${samples.length?runs+' · n = '+samples.length:t('当前条件或范围内无数据','No data for these conditions or range')}</span>`:''}</div>`;
    }).join('');
}

export function mountFlow(root,{t,icon,action,solo,notify,download,saveFigure}) {
  root.innerHTML=`<div class="workspace">
    <aside><div class="panel-title"><h2>${icon('settings',19)}${t('对比条件','Conditions')}</h2>${action('reset',t('重置','Reset'),'reset')}</div>
    <div class="settings" id="flow-controls"></div></aside>
    <section class="panel" id="flow-comparison">
      <div class="panel-title"><h2>${t('流动律对比','Compare flow laws')}</h2>
        <div class="actions">${solo('zoom',t('放大图表','Expand figure'),'zoom')}
          <details id="export"><summary>${icon('export',16)}${t('导出','Export')}${icon('down',14)}</summary>
          <div>${['SVG','PNG','CSV'].map(type=>action('save'+type,(type==='CSV'?t('曲线','Curves'):t('图像','Figure'))+' · '+type)).join('')}
            ${action('flow-copy',t('复制对比链接','Copy comparison link'))}</div>
          </details>
        </div>
      </div>
      <div class="flow-chart">
        <div class="flow-row"><div class="flow-switch">
          <button id="flow-rate">${t('应力–应变率','Stress–rate')}</button>
          <button id="flow-strength">${t('温度–流动应力','Temperature–stress')}</button>
        </div><b id="flow-probe"></b></div>
        <div id="flow-traces"></div><div id="flow-plot"></div>
        <p id="flow-caption"></p><div id="flow-observed"></div><p id="flow-warning"></p>
      </div>
      <div id="flow-readings"></div>
    </section></div>
    ${catalog(t,icon,action)}${evidence(t,icon)}${slyPanel(t)}${methods(t,icon)}`;
  const defs=controls(t);
  let data;
  const redraw=()=>{syncControls();data=draw(t,icon);};
  const refresh=()=>{reconcileRange();renderInputs(t,icon);redraw();updateTable(t,icon);};
  const scroll=id=>$(id).scrollIntoView({block:'start'});
  const reFilter=(extra={})=>{
    clearFilters();
    Object.assign(filters,extra);
    for(const k of ['kind','material','mechanism','derivation','q']) $('flow-'+k).value=filters[k];
    updateTable(t,icon,true);
  };
  const changeSelection=(key,include)=>{
    if(include && state.keys.length===colors.length) {
      notify(t('最多同时对比 5 项，请先取消一项。','Select up to five terms. Remove one before adding another.'));
      updateTable(t,icon);
      return;
    }
    state.keys=state.keys.filter(k=>k!==key);
    if(include) state.keys.push(key);
    state.index=-1;
    refresh();
  };
  const adjust=(k,value)=>{
    const s=state.conditions;
    if(k.endsWith('Min') || k.endsWith('Max')) {
      const key=k.replace(/Min$|Max$/,'');
      const pts=key==='T'?temperatures():[s.stress];
      const lo=k.endsWith('Min')?value:s[key+'Min'],hi=k.endsWith('Max')?value:s[key+'Max'];
      if(lo>Math.min(...pts) || hi<Math.max(...pts) || !validRange(key,lo,hi)){
        notify(t('请包含读数点与固定温度。温度跨度至少 1 K，应力跨度至少 1%。','Include the probe and fixed temperatures. Minimum span is 1 K or 1% in stress.'));
        syncControls();
        return;
      }
    }
    s[k]=value;
    reconcileRange();
    redraw();
  };
  function modal(title,body) {
    const dialog=$('expanded');
    dialog.innerHTML=`<div class="bar"><h2>${esc(title)}</h2>${solo('dismiss',t('关闭','Close'),'close')}</div>${body}`;
    $('dismiss').onclick=()=>dialog.close();
    for(const a of dialog.querySelectorAll('a[href^="#"]')) a.onclick=()=>dialog.close();
    dialog.showModal();
    dialog.scrollTop=0;
  }

  const plotEvidence=mountEvidence(t,download,T=>{
    state=preset(openingPreset);
    state.conditions.T=T;
    inverse=false;
    overlay=true;
    refresh();
    scroll('flow-comparison');
  });
  $('reset').onclick=()=>{state=preset(openingPreset);inverse=false;overlay=true;displayOverview=false;reFilter();refresh();};
  mountSly(t,download);
  $('flow-to-sly').onclick=()=>scroll('sly');
  $('flow-to-isto').onclick=()=>scroll('isto');
  $('flow-to-ji').onclick=()=>{$('ji-review').open=true;scroll('ji-review');};
  $('flow-to-catalog').onclick=()=>{
    displayOverview=false;
    updateTable(t,icon);
    scroll('flow-catalog');
  };
  $('flow-to-refs').onclick=()=>{$('flow-refs').open=true;scroll('flow-refs');};
  for(const id of ['table','overview']) $('flow-show-'+id).onclick=()=>{
    displayOverview=id==='overview';
    updateTable(t,icon);
  };
  for(const view of ['rate','strength']) $('flow-'+view).onclick=()=>{inverse=view==='strength';refresh();};
  $('flow-view').onclick=()=>scroll('flow-comparison');
  $('flow-clear').onclick=()=>{
    state.keys=[];
    state.index=-1;
    filters.selected=false;
    refresh();
  };
  $('flow-all').onclick=()=>reFilter();
  $('flow-selected').onchange=e=>{
    filters.selected=e.target.checked;
    if(filters.selected)filters.latest=false;
    updateTable(t,icon,true);
  };
  $('flow-quartz').onclick=()=>reFilter({material:'quartz-family',latest:false});
  $('flow-latest').onclick=()=>{
    filters.latest=true;
    filters.selected=false;
    $('flow-derivation').value=filters.derivation='';
    updateTable(t,icon,true);
  };
  $('flow-history').onclick=()=>{filters.latest=false;updateTable(t,icon,true);};
  for(const k of ['kind','material','mechanism','derivation','q']) $('flow-'+k).oninput=e=>{
    filters[k]=e.target.value;
    if((k==='derivation'||k==='q')&&filters[k])filters.latest=false;
    if(k==='kind') $('flow-material').value=filters.material='';
    updateTable(t,icon,true);
  };
  root.onchange=e=>{
    const el=e.target;
    if(el.id==='fl-overlay') {overlay=el.checked;redraw();return;}
    if(el.dataset.observation) {
      if(el.value==='') return;
      const {T,d,COH,stress}=experiments(byKey.get(el.dataset.observation))[+el.value];
      Object.assign(state.conditions,{T,stress},COH!=null?{COH}:{d});
      reconcileRange();
      redraw();
      return;
    }
    if(el.hasAttribute('data-temperatures')) {if(el.value) adjust('T',+el.value);else redraw();return;}
    if(el.dataset.compare) changeSelection(el.dataset.compare,el.checked);
    if(el.id==='flow-preset') {state=preset(+el.value);refresh();}
    if(!el.id.startsWith('fl-') || el.type==='range') return;
    const key=el.id.slice(3);
    if(!el.checkValidity()) {
      notify(t('请输入范围内的数值。','Enter a value in range.')+' '+el.min+' – '+el.max);
      el.value=state.conditions[key];
      return;
    }
    adjust(key,+el.value);
  };
  root.oninput=e=>{
    const el=e.target;
    if(!el.id.startsWith('fl-slide-')) return;
    const k=el.id.slice(9),[, ,lo,hi,step]=defs[k];
    const v=step==='log'?short(10**Number(el.value)):+el.value;
    adjust(k,Math.min(hi,Math.max(lo,v)));
  };
  root.onclick=e=>{
    const b=e.target.closest('button');
    if(!b) return;
    const {detail,ref,remove,stress}=b.dataset;
    if(b.id==='flow-choose') scroll('flow-catalog');
    if(b.id==='flow-scatter-svg') download(new Blob([overview(results(),t,'',false,true).svg],{type:'image/svg+xml;charset=utf-8'}),'SVG','n-Q');
    if(detail) {
      const l=byKey.get(detail);
      modal(lawName(l,t),paramBlock(l,t));
    }
    if(remove) changeSelection(remove,false);
    if(ref) {displayOverview=false;reFilter({q:ref,latest:false});scroll('flow-catalog');}
    if(stress) adjust('stress',Number(stress));
  };
  $('flow-plot').onclick=e=>{
    const rect=$('flow-plot').querySelector('[data-probe]')?.getBoundingClientRect();
    if(!rect || e.clientY<rect.top || e.clientY>rect.bottom) return;
    const fraction=(e.clientX-rect.left)/rect.width;
    if(fraction<0 || fraction>1) return;
    const x=data.x0+(data.x1-data.x0)*fraction;
    const key=inverse?'T':'stress',s=state.conditions;
    const value=inverse?Number(x.toFixed(2)):Number((10**x).toPrecision(6));
    adjust(key,Math.max(s[key+'Min'],Math.min(s[key+'Max'],value)));
  };
  $('zoom').onclick=()=>modal(t('流动律对比','Flow law comparison'),
    `<div id="bigchart">${chart(data,state.conditions,t,{poster:true})}</div>`);
  const saveCSV=(text,name)=>download(new Blob([text],{type:'text/csv;charset=utf-8'}),'CSV',name);
  $('flow-csv').onclick=()=>saveCSV(parameterCSV(results()),'parameters');
  const ris=ids=>download(new Blob([referenceRIS(ids)],{type:'application/x-research-info-systems;charset=utf-8'}),'RIS','references');
  $('flow-ris').onclick=()=>ris(results().flatMap(l=>l.refs));
  $('flow-ris-all').onclick=()=>ris(bibliography.map(b=>b.id));
  $('flow-copy').onclick=async()=>{
    $('export').open=false;
    const url=new URL(comparisonHash(),location.href);
    url.search='';
    try {
      await navigator.clipboard.writeText(url.href);
      notify(t('对比链接已复制，包含曲线和计算条件。','Comparison link copied with curves and settings.'));
    } catch {
      const title=t('复制对比链接','Copy comparison link');
      modal(title,`<input type="text" readonly id="flow-url" aria-label="${title}" value="${esc(url.href)}">`);
      $('flow-url').select();
    }
  };
  for(const type of ['SVG','PNG','CSV']) $('save'+type).onclick=()=>{
    $('export').open=false;
    if(type==='CSV') return saveCSV(curveCSV(data),inverse?'temperature-stress':'stress-rate');
    saveFigure(chart(data,state.conditions,t,{poster:true}),type)
      .catch(()=>notify(t('图像导出失败，请尝试 SVG。','Export failed. Try SVG.')));
  };
  refresh();
  resizeFlow=()=>{redraw();plotEvidence();if(displayOverview)renderOverview(t,icon,results());};
}
