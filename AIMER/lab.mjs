import {xTemp} from './crust.mjs?v=crust1';
import {creep, fabric, strain, mapDefaults, mapRuns, diopside, stressDomain, readSamples, temperatureLimits, cpxFugacity, calciteTerms} from './models.mjs?v=crust1';
import {mechanism, distributions, deformation, pretty, scientific, mechanismKey, strengthFigure, poleFigure, vpscFigure} from './figures.mjs?v=crust1';
import {runs} from './olivine.mjs';
import {envelope, pole, readCtf, readRun} from './research.mjs?v=review7';
import {sources} from './sources.mjs?v=by27';
import {flowBanner,mountFlow,compareMap,compareStrength,resizeComparison,restoreComparison} from './flow-ui.mjs?v=crust1';
import {piezoBanner,mountPiezometers,selectPiezometer} from './piezo-ui.mjs?v=review8';

const $ = id => document.getElementById(id);
const newMap = mineral => ({mineral, ...mapDefaults[mineral], contours:true, rows:[]});
const maps = Object.fromEntries(Object.keys(mapDefaults).map(id=>[id,newMap(id)]));
const defaults = {
  map: newMap('olivine'), 'flow-law':{}, piezometer:{},
  grains: {bins:14, sector:10, rows:null},
  strain: {gamma:1, shortening:0, grid:10},
  strength: {moho:35, base:130, tm:600, friction:.6, pore:.4, exponent:-15, mode:'normal'},
  ebsd: {data:null, phase:1, axis:2, resolution:72},
  vpsc: {path:0, active:0, step:25, film:0, custom:null},
  griggs: {}, apparatus: {}
};
const tabs = Object.keys(defaults);
const states = structuredClone(defaults);
const mineralRoute = id => Object.hasOwn(maps,id);
function currentRoute() {
  if (location.hash==='#anvil') history.replaceState(history.state,'','#griggs');
  return location.hash.slice(1);
}
const initialHash = currentRoute();
states.map = maps[mineralRoute(initialHash) ? initialHash : 'olivine'];
const selected = () => states[tab];
const screenSize = matchMedia('(max-width: 600px)');
let tab = tabs.includes(initialHash) ? initialHash : 'map';
const griggsTabs = ['griggs','apparatus'];
const isGriggsLab = () => griggsTabs.includes(tab);
let lang = 'zh';
try {
  const saved = localStorage.getItem('xw-homepage-lang');
  if (saved === 'zh' || saved === 'en') lang=saved;
} catch { /* Storage may be disabled. */ }
const t = (zh,en) => lang === 'zh' ? zh : en;
const griggsLabName = () => t('Griggs 实验','Griggs lab');
const minerals = () => ({
  olivine: t('干橄榄石','Dry olivine'),
  'wet-olivine': t('湿橄榄石','Wet olivine'),
  quartz: t('石英','Quartz'),
  plagioclase: t('斜长石（钙长石端元）','Plagioclase (anorthite)'),
  'dry-an55': t('干拉长石 · An55.3','Dry labradorite · An55.3'),
  'an-di': t('钙长石–透辉石 · 温度–应力','Anorthite–diopside · T–stress'),
  blueschist: t('蓝闪石与蓝片岩 · 颈长','Glaucophane and blueschist · neck length'),
  'pl-cpx': t('干斜长石–单斜辉石','Dry plagioclase–clinopyroxene'),
  'protoen-ol': t('原顽火辉石–橄榄石 · 300 MPa','Protoenstatite–olivine · 300 MPa'),
  'orthoen-ol': t('斜方顽火辉石–橄榄石 · 450 MPa','Orthoenstatite–olivine · 450 MPa'),
  'wet-albite': t('湿钠长石 · Ab₁₀₀','Wet albite · Ab₁₀₀'),
  'wet-an60': t('湿斜长石 · An₆₀','Wet plagioclase · An₆₀'),
  diopside: t('干透辉石 · DD05','Dry diopside · DD05'),
  'wet-diopside': t('湿透辉石 · DD05','Wet diopside · DD05'),
  clinopyroxene: t('干单斜辉石','Dry clinopyroxene'),
  'wet-clinopyroxene': t('湿单斜辉石','Wet clinopyroxene'),
  orthopyroxene: t('干斜方辉石','Dry orthopyroxene'),
  'wet-orthopyroxene': t('湿斜方辉石','Wet orthopyroxene'),
  calcite: t('方解石','Calcite'),
  bridgmanite: t('布里奇曼石','Bridgmanite')
});
function runLabel(fit) {
  if(fit.di) return fit.sample+' · '+fit.di+'% Di';
  if(!fit.pl) return 'PI-'+fit.run+' · '+fit.en+'% En';
  if(fit.run==='all-pl') return t('All Pl · 联合拟合','All Pl · joint fit');
  return fit.pl+'% Pl · '+fit.sample+' · '+t('表 ','Table ')+fit.table;
}
function selectRun(s,fit) {
  s.run=fit.run;
  for(const [key,[min,max]] of [['T',fit.temperature],['stress',fit.stress]])
    s[key]=Math.max(min,Math.min(max,s[key]));
  if(fit.d) s.d=fit.d[0];
}
const mapHash=s=>'#'+s.mineral+(s.run?'?run='+s.run:'');
const mapBadge = s => s.run ? minerals()[s.mineral]+' · '+runLabel(mapRuns[s.run]) : s.mineral==='plagioclase'
  ? (s.water==='wet' ? t('湿钙长石','Wet anorthite') : t('干钙长石','Dry anorthite'))
  : minerals()[s.mineral];
const text = {
  title: () => t('岩石变形实验室','Rock Deformation Lab'),
  tool: () => toolsList()[tab],
  badge: () => ({
    map:states.map.run?runLabel(mapRuns[states.map.run]):mapBadge(states.map),
    grains:selected().rows && !selected().example ? t('导入数据','Imported') : t('模拟数据','Synthetic data'),
    strain:t('平面应变','Plane strain'), strength:t('分层模型','Two layers'),
    vpsc:selected().path===2?t('导入数据','Imported'):t('橄榄石','Olivine'),
    ebsd:selected().data?'PyMTEX':t('模拟数据','Synthetic data'),
  })[tab],
  method: () => t('计算方法','Methods'), resources: () => t('相关资源','Resources'),
  zoom: () => t('放大图表','Expand figure'), save: () => t('导出','Export'),
  close: () => t('关闭','Close'), reset: () => t('重置','Reset'),
  overlay: () => t('叠加实验数据','Overlay samples'),
  upload: () => t('导入数据','Import data'),
};
function toolsList(){
  return {
    'flow-law':'Flow Law',map:t('变形机制图','Mechanism map'),strain:t('有限应变模拟','Finite strain'),
    grains:t('粒径与取向统计','Grain size and fabric'),ebsd:t('EBSD 取向投影','EBSD pole projection'),
    vpsc:t('VPSC8 多晶模拟','VPSC8 simulation'),
    strength:t('岩石圈强度剖面','Lithospheric strength'),griggs:t('实验概览','Overview'),
    apparatus:t('5 GPa 流变仪三维模型','5 GPa Griggs 3D model')
  };
}
const topics = () => [
  ['map',t('变形机制图','Deformation Mechanism Maps'),['map','strain']],
  ['flow','Flow Law',['flow-law']],
  ['piezometer',t('应力计','Piezometers'),['piezometer']],
  ['strength',t('岩石圈强度','Strength'),['strength']],
  ['grains',t('显微构造与 EBSD','Microstructures & EBSD'),['ebsd','grains']],
  ['vpsc',t('VPSC 模拟','VPSC'),['vpsc']],
  ['griggs',griggsLabName(),griggsTabs]
];
const paths = {
  piezometer:'M4 19a10 10 0 1 1 16 0H4zM12 6v2M5 12h2M17 12h2M12 15l4-6M13 15a1 1 0 1 1-2 0 1 1 0 1 1 2 0',
  flow:'M3 3v18h18M6 16l15-5M6 19 19 3',
  lab:'M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z',
  book:'M12 6C9 4 6 4 2 5v14q6-2 10 0 4-2 10 0V5q-6-1-10 1v13',
  layers:'m2 7 10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5',
  globe:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M2 12h20M12 2c-6 6-6 14 0 20 6-6 6-14 0-20Z',
  external:'M9 5H4v15h15v-5M14 3h7v7M21 3l-11 11', down:'m6 9 6 6 6-6', close:'M5 5l14 14M5 19 19 5',
  map:'M3 6c6-9 11 9 18 0M3 12c6-9 11 9 18 0M3 18c6-9 11 9 18 0',
  strength:'M3 3v18h18M3 3l11 7-8 3 13 1-16 7',
  vpsc:'M3 18V6l9-4 9 4v12l-9 4zM3 6l9 5 9-5M12 11v11',
  griggs:'M4 3h16M4 21h16M6 3v18M18 3v18M10 3v5h4V3M10 21v-5h4v5M9 10h6v4H9z',
  grains:'m8 2 5 3v6l-5 3-5-3V5zm5 9 6 2 2 6-5 3-6-2-2-6m5-9 6-1 3 5-3 4',
  strain:'M2 20 8 4h14l-6 16zm13-16-6 16m-4-8h14',
  settings:'M3 6h4m4 0h10M3 12h10m4 0h4M3 18h4m4 0h10M11 6a2 2 0 1 1-4 0 2 2 0 1 1 4 0M17 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0M11 18a2 2 0 1 1-4 0 2 2 0 1 1 4 0',
  reset:'M3 4v6h6M3 10a9 9 0 1 1 1 7',zoom:'M4 10V4h6m4 0h6v6M4 14v6h6m4 0h6v-6',
  export:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',upload:'M12 15V3m-5 5 5-5 5 5M4 15v5h16v-5',
  point:'M3 3l7 17 2-8 8-2zM13 13l7 7',lock:'M5 10h14v11H5zm3 0V7a4 4 0 1 1 8 0v3m-4 4v3',
  play:'M6 3v18l14-9z', pause:'M8 4v16M16 4v16',
};
const icon = (id,size=18) => `<svg aria-hidden="true" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"><path d="${paths[id]}"/></svg>`;
const action = (id, name, glyph, cls='') => `<button id="${id}" class="${cls}">${glyph?icon(glyph,16):''}${name}</button>`;
const solo = (id, name, glyph) => `<button id="${id}" title="${name}" aria-label="${name}" class="square">${icon(glyph)}</button>`;
const close = () => solo('dismiss',text.close(),'close');
const muted = str => `<p class="muted">${str}</p>`;
const dot = (color, name) => `<span class="key"><i style="background:${color}"></i>${name}</span>`;
const sample = Array.from({length:240},(_,i) => {
  // Deterministic two-population example for teaching, never a measured sample.
  const u = i*2.399963, v=i*1.13437;
  return [+(Math.exp(.42*Math.sin(u)+.28*Math.cos(v))*(i%4===0?83:34)).toFixed(2),
    +((210 + 25*Math.sin(u)+17*Math.sin(v)+(i%8===0?82:0))%180).toFixed(2)];
});


const controls = {
  step:[() => t('加载步','Step'),'',0,25,1],
  moho:[() => t('莫霍面深度','Moho depth'),'km',15,65,1],
  base:[() => t('岩石圈厚度','Thickness'),'km',75,220,5],
  tm:[() => t('莫霍面温度','Moho temp.'),'°C',300,1000,10],
  friction:[() => t('摩擦系数','Friction μ'),'',.1,1,.05],
  pore:[() => t('孔压比','Pore ratio'),'',0,.95,.05],
  exponent:[() => t('log₁₀ 应变率','log₁₀ rate'),'s⁻¹',-18,-11,.5],
  resolution:[() => t('投影网格数','Grid size'),'',24,144,6],
  T:[() => t('温度','Temperature'),'K',800,1800,1],
  XMg:[() => t('MgCO₃ 摩尔分数','MgCO₃ mole fraction'),'',.001,.17,.000001],
  f:[() => t('水逸度 fH₂O','Water fugacity'),'MPa',1,600,1],
  COH:[() => t('含水量','Water content'),'H/10⁶ Si',1,10000,1],
  P:[() => t('压力','Pressure'),'GPa',0,6,.1],
  d:[() => states.map.mineral==='blueschist'?t('显微布丁颈长','Neck length'):mapRuns[states.map.run]?.pl?t('斜长石粒径','Plagioclase diameter'):t('晶粒直径','Grain diameter'),'μm',1,10000,'log'],
  stress:[() => states.map.mineral==='blueschist'?'σ = 2τ':states.map.mineral==='calcite'?t('等效应力','Equivalent stress'):t('差应力','Differential stress'),'MPa',.1,100,'log'],
  bins:[() => t('粒径分组数','Size bins'),'',4,32,1],
  gamma:[() => t('简单剪切应变 γ','Shear strain γ'),'',-3,3,.01],
  shortening:[() => t('垂直缩短率','Vertical shortening'),'%',0,60,1],
  grid:[() => t('网格分区','Grid divisions'),'',4,20,1]
};
function stressLimits() {
  const {minLogStress,maxLogStress}=stressDomain(states.map.mineral);
  return [10**minLogStress,+pretty(10**maxLogStress)];
}
function field(key) {
  const [name, unit, low, high, step] = controls[key], log=step==='log';
  const [min,max] = key==='stress'?stressLimits():
    key==='d' && selected().mineral==='blueschist'?[1,1e5]:
    (key==='T' && temperatureLimits[selected().mineral]) || [low,high];
  const start = log ? Math.log10(min) : min, end = log ? Math.log10(max) : max;
  return `<div class="control">
    <label for="${key}">${name()}</label>
    <div class="input"><input id="${key}" type="number" min="${min}" max="${max}" step="${log?'any':step}" required value="${selected()[key]}">${unit}</div>
    <input type="range" id="range-${key}" aria-label="${name()} ${unit}" min="${start}" max="${end}" step="${log?.001:step}">
    <div class="ends"><span>${min}</span><span>${max}</span></div>
  </div>`;
}
function sync(key) {
  const value = selected()[key], range=$('range-'+key);
  if (document.activeElement!==$(key)) $(key).value=value;
  range.value=controls[key][4]==='log'?Math.log10(value):value;
  range.setAttribute('aria-valuetext',value+' '+controls[key][1]);
  range.style.setProperty('--progress',(range.value-range.min)/(range.max-range.min)*100+'%');
}
const vpscPath = n=>[t('轴向压缩','Axial compression'),t('简单剪切','Simple shear'),t('导入结果','Imported run')][n];
const vpscCase = i=>i?t('开放 · 3 模式','Open · 3 modes'):t('封闭 · 5 模式','Closed · 5 modes');
const vpscData = s=>s.path===2?[s.custom]:runs[s.path];
const films = ()=>[
  ['FiveModes_evolution_PPT.gif',t('五种应变路径','Five strain paths')],
  ['BimodalDRX_GrainRefinement_evolution_PPT.gif',t('动态重结晶细粒化','DRX grain refinement')],
  ['BimodalDRX_AC70_to_SS_Overprint_PPT.gif',t('压缩转剪切','Compression to shear')],
  ['SS_Elyaszadeh_prism3_evolution_PPT.gif',t('简单剪切组构','Simple shear fabric')]
];
function vpscGallery(s) {
  const [file,title]=films()[s.film];
  const src='../products/vpsc-amphibole/'+file;
  return `<section class="film panel">
    <div class="panel-title"><h2>${t('角闪石组构演化','Hornblende fabric evolution')}</h2>
    <select id="film" aria-label="${t('动画','Animation')}">${films().map(([,name],i)=>`<option value="${i}" ${s.film===i?'selected':''}>${name}</option>`).join('')}</select></div>
    <a href="${src}" target="_blank" rel="noopener"><img loading="lazy" src="${src}" alt="${title}"></a>
    ${muted(t('独立的角闪石 VPSC8 合成显微构造序列。点击查看原图。','Separate hornblende VPSC8 synthetic microstructures. Click for full size.'))}
  </section>`;
}

function vpscSettings(s) {
  controls.step[3]=vpscData(s)[0].length-1;
  return `<div><label for="path">${t('加载路径','Loading path')}</label>
    <select id="path">${(s.custom?[0,1,2]:[0,1]).map(i=>`<option value="${i}" ${i===s.path?'selected':''}>${vpscPath(i)}</option>`).join('')}</select></div>
    ${s.path===2?'':`<div><label for="case">${t('单晶屈服面','Single-crystal yield surface')}</label>
    <select id="case">${[0,1].map(i=>`<option value="${i}" ${i===s.active?'selected':''}>${vpscCase(i)}</option>`).join('')}</select></div>`}
    ${field('step')}
    ${muted(t('拖动滑块查看各加载步的应力和滑移活动。内置曲线由 VPSC8 预先计算。','Scrub through the precomputed VPSC8 stress and slip activity at each step.'))}
    <h3>${t('运行新模拟','New simulation')}</h3>
    <a class="outline wide download" href="AIMER-VPSC8.ipynb" download>${icon('export',16)} ${t('下载计算笔记本','Download notebook')}</a>
    ${muted(t('在 Colab 或 Linux Jupyter 中设置步数和应变增量，运行后导回 aimer.csv。需要 gfortran。','Set steps and strain increments in Colab or Linux Jupyter with gfortran. Import the resulting aimer.csv.'))}
    <label for="simfile" class="outline wide download">${icon('upload',16)} ${t('导入','Import')} aimer.csv</label>
    <input id="simfile" type="file" accept=".csv">`;
}
function bindVpsc(s) {
  $('path').onchange=e=>{
    s.path=Number(e.target.value);
    s.active=0;
    s.step=vpscData(s)[0].length-1;
    page();
  };
  if($('case')) $('case').onchange=e=>{s.active=Number(e.target.value);draw();};
  $('film').onchange=e=>{
    s.film=Number(e.target.value);
    const [file,title]=films()[s.film];
    const link=document.querySelector('.film a');
    link.href='../products/vpsc-amphibole/'+file;
    link.firstElementChild.src=link.href;
    link.firstElementChild.alt=title;
  };
  $('simfile').onchange=async e=>{
    const file=e.target.files[0];
    if(!file)return;
    try {
      if(file.size>2e6)throw Error('limit');
      const rows=readRun(await file.text());
      if(!e.target.isConnected)return;
      Object.assign(s,{custom:rows,active:0,path:2,step:rows.length-1});
      page();
    } catch {
      e.target.value='';
      notify(t('请使用计算笔记本生成的 aimer.csv，文件上限 2 MB。','Use the notebook’s aimer.csv, up to 2 MB.'));
    }
  };
}

function vpscMethods(){
  return `<p><a href="https://github.com/lanl/VPSC_code/tree/99ad39b8a869b600bd100238dbb88ae9ec8261cf/ex09_olivine" target="_blank" rel="noopener"><u>LANL VPSC8 · ex09_olivine</u></a> · <a href="VPSC-LICENSE.txt" target="_blank" rel="noopener"><u>BSD 3-Clause</u></a></p>
  <p>${t('黏塑性自洽模型。500 个初始随机取向，采用切线近似。轴向压缩沿用原算例，速度梯度为 diag(0.5, 0.5, −1)。简单剪切改为仅 L₁₂ = 1。两条路径各加载 25 步，分别控制 |ΔE₃₃| 或 ΔE₁₂ 为 0.02。','Viscoplastic self-consistent model with 500 random orientations and tangent interaction. The reference compression uses diag(0.5, 0.5, −1). The shear variant prescribes only L₁₂ = 1. Each run has 25 increments of 0.02 in |E₃₃| or E₁₂.')}</p>
  <p>${t('封闭算例启用 M1–M5，开放算例从封闭算例第一步保存的状态初始化，仅启用 M1、M3 和 M4。柱长表示各模式活动比例。AVACS 是每颗晶粒平均活跃滑移系数目。','The closed case enables M1–M5. The open case starts from the first saved step of the closed case with M1, M3 and M4. Bars report relative activity. AVACS is the mean number of active slip systems per grain.')}</p>
  <p>${t('Evm 和 Svm 直接读取 STR_STR.OUT，滑移活动来自 ACT_PH1.OUT。Svm 使用模型单位。示例的热弹性参数未经橄榄石标定，请勿直接外推到天然岩石。图下方的角闪石动画属于另一组模拟。','Evm and Svm come from STR_STR.OUT and activities from ACT_PH1.OUT. Svm uses model units. The thermal and elastic constants are placeholders. Avoid extrapolation to natural rocks. The hornblende animations below are independent simulations.')}</p>`;
}

function choice(key,label,options,current=selected()[key]) {
  return `<div class="water"><label for="${key}">${label}</label>
    <select id="${key}">${Object.entries(options).map(([value,name])=>
      `<option value="${value}" ${String(current)===value?'selected':''}>${name}</option>`).join('')}</select></div>`;
}
const constraints = () => ({
  rheological:t('流变学约束','Rheological'),
  microstructural:t('显微构造约束','Microstructural')
});
function contourControl(s) {
  if (s.contourMode) return `<label class="toggle">${t('等值线','Contours')}
    <select id="contourMode">
      <option value="total" ${s.contours&&s.contourMode==='total'?'selected':''}>${t('总应变率','Total rate')}</option>
      <option value="dominant" ${s.contours&&s.contourMode==='dominant'?'selected':''}>${t('主导机制应变率','Dominant rate')}</option>
      <option value="off" ${s.contours?'':'selected'}>${t('关闭','Off')}</option>
    </select></label>`;
  return `<label class="toggle"><input type="checkbox" id="contours" ${s.contours?'checked':''}>${t('等值线','Contours')}</label>`;
}
function settings() {
  const s = selected();
  const sub = (txt) => `<h3>${txt}</h3>`;
  const importBtn = action('load',tab==='map'?text.overlay():text.upload(),'upload','outline wide');
  if(tab==='strength') return `<label for="mode">${t('断层类型','Fault regime')}</label>
    <select id="mode"><option value="normal">${t('正断层 · 伸展','Normal · extension')}</option><option value="reverse" ${s.mode==='reverse'?'selected':''}>${t('逆断层 · 挤压','Reverse · compression')}</option></select>`+
    ['moho','base','tm','exponent','friction','pore'].map(field).join('');
  if(tab==='vpsc') return vpscSettings(s);
  if(tab==='ebsd') return ebsdSettings(s);
  const remove = s.rows?.length ? `<div class="loaded">${s.rows.length} ${t('个数据点','observations')}${action('clear',t('移除','Remove'))}</div>`:'';
  if (tab==='map') {
    const mineral = `<div class="mineral"><label for="mineral">${t('矿物或岩石','Mineral or rock')}</label>
      <select id="mineral">${Object.entries(minerals()).map(([key,label])=>
        `<option value="${key}" ${s.mineral===key?'selected':''}>${label}</option>`).join('')}</select></div>`;
    let conditions = field('T');
    if (s.mineral==='olivine'||s.mineral==='wet-olivine') conditions+=field('P');
    if(s.mineral==='wet-olivine') conditions+=
      choice('calibration',t('含水量标定','Water calibration'),{
        WH23:references.WH23[1], HK03:references.HK03[1]
      })+field('COH');
    if(s.mineral==='orthopyroxene') conditions=
      choice('opxT',t('温度 · 450 MPa','T · 450 MPa'),{1473:'1200 °C',1523:'1250 °C'},s.T)+
      choice('constraint',t('扩散蠕变约束','Constraint'),constraints());
    if(s.mineral==='wet-clinopyroxene') conditions+=
      choice('cpxP',t('围压 / 水逸度','Pressure / fH₂O'),
        Object.fromEntries([...cpxFugacity].map(([p,f])=>[p,`${p*1000} / ${f} MPa`])),s.P);
    if(s.mineral==='wet-orthopyroxene') conditions=
      `<div class="fixed"><strong>1320 °C · 4.6 GPa</strong>${muted('fH₂O ≈ 100 GPa')}</div>`+
      choice('opxV',t('位错活化体积（假设）','Assumed V* · disl.'),{
        10:'10 cm³/mol',20:'20 cm³/mol',30:'30 cm³/mol'
      });
    if(s.mineral==='calcite') conditions+=field('XMg');
    if(s.mineral==='quartz') conditions+=field('f');
    if(s.mineral==='plagioclase') conditions+=choice('water',t('含水条件','Water content'),{
      dry:t('干','Dry')+' · 0.004 wt%', wet:t('湿','Wet')+' · 0.07 wt%'
    });
    if(Object.hasOwn(diopside,s.mineral)) conditions+=
      `<div class="fixed"><strong>${s.water==='wet'?t('未预干燥','As received'):t('预干燥','Predried')} · 300 MPa</strong>${muted('H₂O ≈ '+(s.water==='wet'?'0.05':'0.004')+' wt%')}</div>`;
    if(s.run){
      const fit=mapRuns[s.run];
      conditions+=choice('run',fit.di?t('配比 · 原料粒级 · 水','Mix · size class · water'):fit.pl?t('斜长石体积分数 · 拟合','Pl vol% · fit'):t('实验 · 顽火辉石体积分数','Run · vol% enstatite'),
        Object.fromEntries(Object.values(mapRuns).filter(r=>r.map===s.mineral).map(r=>[r.run,runLabel(r)])))+
        muted([...new Set(fit.temperature)].join('–')+' K · σ '+fit.stress.join('–')+' MPa');
      if(fit.di) conditions+=muted((fit.water==='wet'?t('未预干燥','As received'):t('预干燥','Predried'))+' · Di &lt; '+fit.cutoff+' μm · 300 MPa');
      if(fit.pl) conditions+=muted('P '+fit.pressures.join('/')+' MPa · d(Pl) '+fit.d.join('/')+' μm');
    }
    if(s.mineral==='wet-albite') conditions+=muted('Ab₁₀₀ · 0.2 wt% H₂O');
    if(s.mineral==='wet-an60') conditions+=
      `<div class="fixed"><strong>${t('合成拉长石','Synthetic labradorite')}</strong>${muted('0.3 wt% H₂O')}</div>`;
    if(s.mineral==='clinopyroxene') conditions+=
      `<div class="fixed"><strong>${t('热压集合体','Hot-pressed aggregate')}</strong>${muted(t('实验围压','Confinement')+' 300–430 MPa')}</div>`;
    if(s.mineral==='bridgmanite') conditions=
      `<div class="fixed"><strong>1900 K · 25 GPa</strong>${muted(t('下地幔顶部','Top of lower mantle'))}</div>`+
      choice('n',t('位错蠕变应力指数','Stress exponent'),{3:'n = 3',3.5:'n = 3.5'});
    return mineral+conditions+sub(t('探测点','Probe point'))+(s.mineral==='an-di'?'':field('d'))+field('stress')+importBtn+remove;
  }
  if (tab==='grains') return `
    <div class="sample"><strong>${text.badge()}</strong>
      ${muted((s.rows||sample).length+t(' 颗晶粒',' grains'))}
      ${importBtn}${remove}</div>
    ${field('bins')}
    <label for="sector">${t('玫瑰图扇区宽度','Rose sector width')}</label>
    <select id="sector">${[5,10,15,20,30].map(v=>`<option value="${v}" ${s.sector===v?'selected':''}>${v}°</option>`).join('')}</select>
    ${muted(t('每行输入一个颗粒的直径和长轴角度。角度从水平向右起逆时针计算。','Enter diameter and long-axis angle for each grain. Angles run counterclockwise from +X.'))}`;
  return `<div class="presets">${action('simple',t('简单剪切','Simple shear'))}${action('pure',t('纯剪切','Pure shear'))}</div>
    ${field('gamma')}${field('shortening')}${field('grid')}
    ${action('play',t('播放变形','Play deformation'),'play','outline wide')}
    ${muted(t('从初始形状逐步变形到当前设定值。','Progress from the undeformed shape to the selected values.'))}`;
}

const axes=['Xc','Yc','Zc'];
const demo={phases:new Map([[1,Array.from({length:2500},(_,i)=>[
  (i%5===0?85:244)+18*Math.cos(1.081*i)+13*Math.cos(i*3.241),
  46+15*Math.sin(.436*i)+8*Math.sin(2.93*i),
  170+54*Math.sin(2.225*i)
])]]),excluded:0,unit:'deg'};

let activeWorker;
function runPyMTEX(args,modal,status) {
  return new Promise((resolve,reject)=>{
    const worker=activeWorker??=new Worker('./pymtex-worker.js');
    const cancel=()=>{
      worker.terminate();
      activeWorker=null;
      reject(Error('PyMTEX'));
    };
    modal.addEventListener('close',cancel,{once:true});
    const done=()=>modal.removeEventListener('close',cancel);
    worker.onerror=()=>{done(); cancel();};
    worker.onmessage=({data:result})=>{
      if(result.status) {
        status.textContent=t('PyMTEX 正在处理取向与晶粒…','PyMTEX is processing the scan…');
        return;
      }
      done();
      if(result.error){
        activeWorker=null;
        worker.terminate();
        reject(Error(result.error));
      } else resolve(result.data);
    };
    worker.postMessage(args);
  });
}

function ebsdSettings(s) {
  const info=s.data||demo;
  const grains=info.grains?.filter(r=>r[0]===s.phase)||[];
  return `<div class="sample"><strong>${info.version?'PyMTEX '+info.version+(info.example?t(' · 示例',' · Example'):''):text.badge()}</strong>
    ${muted('Oxford Instruments · Channel 5')}${action('load',t('导入 CTF 文件','Import CTF file'),'upload','outline wide')}
    ${grains.length?`<p>${grains.length} ${t('个重构晶粒','reconstructed grains')}</p>
      ${muted(t('平均等效直径 ','Mean diameter ')+pretty(grains.reduce((sum,r)=>sum+r[3],0)/grains.length)+' μm')}
      ${action('grainSave',t('导出晶粒表','Grain table')+' · CSV','export','outline wide')}`:''}</div>
    <div><label for="phase">${t('矿物相编号','Phase ID')}</label>
    <select id="phase">${[...info.phases.keys()].map(n=>`<option value="${n}" ${n===s.phase?'selected':''}>${n}</option>`).join('')}</select></div>
    <div><label for="axis">${t('晶体坐标轴','Crystal axis')}</label>
    <select id="axis">${axes.map((a,i)=>`<option value="${i}" ${i===s.axis?'selected':''}>${a}</option>`).join('')}</select></div>
    ${field('resolution')}${muted(t('PyMTEX 仅读取 .ctf 文件，可按取向差重构晶粒。首次导入需联网加载 Python 组件。','PyMTEX reads .ctf files only and can reconstruct grains. First import downloads the Python runtime.'))}`;
}
function pointAt(row,axis){
  return row.length>3?row.slice(3+2*axis,5+2*axis):pole(row,axis);
}
function exampleScan() {
  const header = 'Channel Text File\nXCells\t12\nYCells\t8\nXStep\t1\nYStep\t1\nPhases\t1\n'+
    '4.75;10.2;5.98\t90;90;90\tForsterite\t3\t62\nPhase\tX\tY\tBands\tError\tEuler1\tEuler2\tEuler3\n';
  const rows=Array.from({length:96},(_,i)=>[1,i%12,Math.floor(i/12),8,0,i%12<6?15:60,45,10].join('\t'));
  return new File([header,rows.join('\n'),'\n'],'AIMER-demo.ctf');
}

function importCtf() {
  const modal=$('import');
  modal.innerHTML=`<div class="bar"><h2>${t('导入 CTF 文件','Import CTF file')}</h2>${close()}</div>
    <p>PyMTEX · Oxford Instruments / Channel 5</p>
    ${muted(t('仅支持 .ctf 文件，最多 15 万个已标定点、25 MB。数据在本机处理。','Only .ctf files, up to 150,000 indexed points and 25 MB. Processing stays on this device.'))}
    <input type="file" id="file" accept=".ctf" aria-label="Channel 5 CTF">
    ${action('scan',t('试用双晶粒 CTF 示例','Try a two-grain CTF example'),'play')}
    <label class="toggle"><input type="checkbox" checked id="rebuild">${t('重构晶粒','Reconstruct grains')}</label>
    <div class="criteria">
      <label>${t('晶界阈值 (°)','Threshold (°)')}<input type="number" required min="1" max="60" step="any" id="threshold" value="10"></label>
      <label>${t('最少像素','Min. pixels')}<input type="number" required min="1" max="1000" id="minPixels" value="5"></label>
    </div>
    <p id="progress" role="status"></p><p id="error" role="alert"></p>
    <div class="bar">${action('template',t('下载示例 CTF','Sample CTF'))}${action('apply',t('导入并投影','Project'),'upload','primary')}</div>`;
  const input=$('file'), rebuild=$('rebuild'), threshold=$('threshold'), minPixels=$('minPixels');
  const button=$('apply'), example=$('scan'), error=$('error'), progress=$('progress');
  const syncFields=()=>{threshold.disabled=minPixels.disabled=!rebuild.checked||button.disabled;};
  rebuild.onchange=syncFields;
  input.onchange=()=>{error.textContent='';};
  $('template').onclick=()=>download(exampleScan(),'CTF');
  $('dismiss').onclick=()=>modal.close();
  example.onclick=()=>processScan(exampleScan(),true);
  button.onclick=()=>processScan(input.files[0],false);

  async function processScan(file,isExample) {
    if(!file) return error.textContent=t('请选择 .ctf 文件。','Choose a .ctf file.');
    if(file.size>25e6) return error.textContent=t('文件大于 25 MB。','File exceeds 25 MB.');
    if(rebuild.checked && (!threshold.reportValidity()||!minPixels.reportValidity())) return;
    const params={threshold:rebuild.checked?Number(threshold.value):0,minPixels:Number(minPixels.value)};
    error.textContent='';
    button.disabled=example.disabled=input.disabled=rebuild.disabled=true;
    syncFields();
    try {
      const content=await readCtf(file);
      if(!button.isConnected||!modal.open)return;
      progress.textContent=t('正在启动本地 PyMTEX，首次需下载约 32 MB…','Starting local PyMTEX. First load is about 32 MB…');
      const data=await runPyMTEX({content,...params},modal,progress);
      if(!button.isConnected||!modal.open)return;
      data.phases=new Map();
      for(const [phase,...row] of data.rows) {
        if(!data.phases.has(phase))data.phases.set(phase,[]);
        data.phases.get(phase).push(row);
      }
      delete data.rows;
      states.ebsd.data=Object.assign(data,params,{example:isExample});
      states.ebsd.phase=data.phases.keys().next().value;
      modal.close();
      page();
    } catch(e) {
      progress.textContent='';
      error.textContent=e.message==='ctf'
        ? t('请导入原始 .ctf 文件，首行应包含 Channel Text File。','Choose an original .ctf file with Channel Text File on the first line.')
        : t('PyMTEX 未能读取数据。请检查网络、CTF 文件头和已标定点数。','PyMTEX could not process the scan. Check your connection, CTF header and indexed pixel count. ')+e.message;
    } finally {
      button.disabled=example.disabled=input.disabled=rebuild.disabled=false;
      syncFields();
    }
  }
  modal.showModal();
}

function additionalMethods(id) {
  if (id==='ebsd') return `
    <p><a href="https://github.com/mtex-toolbox/pymtex" target="_blank" rel="noopener"><u>PyMTEX</u></a> · Python mtex 1.0.0 · Pyodide 0.28.3</p>
    <p>${t('仅读取 Oxford Instruments 的 Channel 5 原始 .ctf 文件。欧拉角以度为单位，矿物相编号从 1 起，0 代表未标定。','Only original Oxford Instruments Channel 5 .ctf scans are accepted. Euler angles are in degrees. Phase IDs start at 1 with 0 for unindexed pixels.')}</p>
    <p>${t('使用被动旋转 g 将样品坐标变到晶体坐标。g 的各行分别是晶体笛卡尔基轴在样品系的分量。将所选轴翻转至上半球后作等面积投影。每个网格按像素计数，对数着色。空白表示无点。','The passive matrix g maps sample to crystal coordinates. Its rows give Cartesian crystal axes in sample coordinates. Fold the selected axis to the upper hemisphere and project it onto an equal-area disk. Color encodes log pixel count per bin. Empty bins are blank.')}</p>
    <p class="math">(X, Y) = (x, y) / √(1 + z)</p>
    <p>${t('请先核对采集坐标系和欧拉角约定。PyMTEX 应用 CTF 默认参考系校正，使用 calcGrains 按相与取向差重构，按晶粒边界面积计算等效圆直径。极图未按对称性扩展。晶体笛卡尔轴不一定等于晶格轴。计数图不代表归一化极密度或 ODF。','Check acquisition axes and Euler conventions first. PyMTEX uses its default CTF correction and calcGrains for reconstruction. Equivalent diameters follow from the grain polygon area. No symmetry expansion is applied to the plot. Cartesian axes need not coincide with lattice axes. Counts are neither normalized pole densities nor an ODF.')}</p>`;
  return `
    <p>${t('教学模型。地表 15 °C、岩石圈底 1350 °C，地温按莫霍面分段线性插值。地壳与地幔密度取 2800 和 3300 kg/m³，重力加速度取 9.81 m/s²。垂直应力等于上覆岩层重量。','Illustrative model. The geotherm is linear in each layer from 15 °C at the surface through the Moho temperature to 1350 °C at the base. Densities are 2800 and 3300 kg/m³. Vertical stress is lithostatic with g = 9.81 m/s².')}</p>
    <p class="math">K = (√(1 + μ²) + μ)² · σ′ᵥ = (1 − λ) ρ̄gz</p>
    <p>${t('采用无黏聚力、最优取向断层的摩擦准则。伸展强度为 (1 − 1/K)σ′ᵥ，挤压强度为 (K − 1)σ′ᵥ。μ 为摩擦系数，λ 为孔隙流体压力与岩压之比。','Cohesionless, optimally oriented faults give (1 − 1/K)σ′ᵥ in extension and (K − 1)σ′ᵥ in compression. μ is friction and λ the pore pressure fraction of lithostatic pressure.')}</p>
    <p class="math">σ = [ ε̇ exp(Q / RT) / A ]¹⁄ⁿ</p>
    <p>${t('应力单位 MPa，T 用 K。地壳采用石英位错蠕变示例（Hirth 等，2001），取固定水逸度 100 MPa，合并后 A = 10⁻⁹·²，n = 4，Q = 135 kJ/mol。地幔采用机制图中的干橄榄石位错蠕变，P 取岩压。','Stress in MPa, T in K. Illustrative quartz dislocation creep (Hirth et al., 2001) assumes fixed water fugacity of 100 MPa, giving effective A = 10⁻⁹·², n = 4 and Q = 135 kJ/mol. The mantle uses dry olivine dislocation creep from the mechanism map with lithostatic P.')}</p>
    <p>${cite('10.1007/s005310000152','Hirth et al. (2001)')} · ${referenceLink(references.WH23,t('表 1','Table 1'))}</p>
    <p>${t('每千米取摩擦和蠕变强度的较小值。莫霍面上下分别取值，分段梯形积分。地壳脆韧转换深度取蠕变首次控制强度处，无交点显示横线。未计入应变软化、矿物混合或局部热异常。','Take the lower strength at 1 km spacing and integrate by trapezoids separately across each layer. Crustal BDT is the first creep-limited depth, or a dash when absent. No strain softening, mineral mixing or local thermal anomalies.')}</p>`;
}

function apparatus() {
  const model='../products/hthp-3d-suite/cugw_5_gpa_griggs_3d.html';
  return `<section class="panel viewer">
    <div class="panel-title">${toolSwitcher()}
      <a href="${model}" class="primary" target="_blank" rel="noopener">${t('新窗口打开','Open in new tab')}${icon('external',15)}</a>
    </div>
    <p>${t('按 12 步组装 34 个零件，切换剖面观察样品、加热器和 45° 热电偶接头。','Follow the 12-step assembly of 34 parts. Inspect the sample, heater and 45° thermocouple joint in section.')}</p>
    <iframe title="${toolsList().apparatus}" src="${model}" allowfullscreen></iframe>
  </section>
  <details class="info" id="methods"><summary>${icon('book')}${t('模型说明','About the model')}${icon('down')}</summary>
    <div class="prose"><p>${t('可旋转、缩放或分解查看 Griggs 流变仪。需要浏览器支持 WebGL，手机上建议横屏或新窗口查看。','Rotate, zoom and disassemble the Griggs apparatus in a WebGL browser. On mobile, try landscape view or a new tab.')}</p></div>
  </details>`;
}

function griggs() {
  if (tab==='apparatus') return apparatus();
  const base='../products/hthp-3d-suite/';
  return `<section class="panel tools">
    <div class="assembly">
      <figure><img src="${base}griggs_axial_compression.gif" alt=""><figcaption>${t('轴向压缩','Axial compression')}</figcaption></figure>
      <figure><img src="${base}griggs_simple_shear.gif" alt=""><figcaption>${t('简单剪切','Simple shear')}</figcaption></figure>
    </div>
    <div class="tool-details">
      <h2>${t('CUGW 5 GPa 改良型 Griggs 流变仪','CUGW 5 GPa modified Griggs apparatus')}</h2>
      <p>${t('导入 Excel 实验数据，识别接触点、校正装置柔度，对比多组应力–应变曲线。','Import Excel data to fit contact points, correct for apparatus compliance and compare stress–strain curves.')}</p>
      <p>${t('对比轴向压缩和简单剪切组装，在三维剖面中查看样品位置与热电偶走向。','Compare axial compression and simple shear assemblies. Inspect the sample position and thermocouple path in the 3D cutaway.')}</p>
      <div class="actions">
        <a class="primary" href="../Griggs_CUGW_blank.html" target="_blank" rel="noopener">${t('打开数据处理工具','Open data studio')}${icon('external',15)}</a>
        <a class="outline" href="#apparatus">${t('打开三维模型','Open 3D model')}</a>
      </div>
    </div>
  </section>
  <details class="info" id="methods"><summary>${icon('book')}${t('实验数据与模型','Data and model')}${icon('down')}</summary>
    <div class="prose">${t('数据处理工具面向 CUGW 5 GPa 的 .xlsx 和 .xlsm 记录。先核对通道、样品尺寸和加载模式，再拟合接触点。三维模型用于理解装置几何关系。','Use CUGW 5 GPa .xlsx or .xlsm files. Verify channels, specimen dimensions and loading mode before fitting contact. The 3D model illustrates assembly geometry.')}</div>
  </details>`;
}

function page() {
  stop();
  document.documentElement.lang=t('zh-CN','en');
  document.title='AIMER · '+(tab==='piezometer'?t('应力计','Piezometers'):tab==='flow-law'?'Flow Law':text.title());
  $('header').innerHTML=`<div class="wrap bar">
    <a class="brand" href="./"><img width="35" height="35" alt="" src="mark.svg">AIMER</a>
    <nav><a class="active" href="#lab">${t('工作台','Workspace')}</a>
      <a href="#methods">${text.method()}</a><a href="#resources">${text.resources()}</a>
    </nav>
    <div class="actions">
      ${action('language',t('EN','中文'),'globe')}
      <a class="home" href="../" target="_top">Xiong Wang ${icon('external',15)}</a>
    </div>
  </div>`;
  $('main').innerHTML=`
    <div class="banner"><div class="wrap">
      <div class="eyebrow" lang="en"><i></i><span><b>AI</b> for <b>M</b>icrostructure <b>E</b>volution and <b>R</b>heology</span></div>
      ${tab==='piezometer'?piezoBanner(t):tab==='flow-law'?flowBanner(t):`<h1>${text.title()}</h1>
      <p>${t('探索矿物尺度的显微构造与岩石的宏观流变行为。','Explore how grain-scale fabrics relate to the flow of rocks.')}</p>`}
    </div></div>
    <div class="tabbar" id="lab"><div class="wrap">
      ${topics().map(([id,name,ids])=>`<a href="#${ids[0]}" data-tab="${ids[0]}" ${ids.includes(tab)?'aria-current="page"':''}>${icon(id,20)}${name}</a>`).join('')}
    </div></div>
    <div class="wrap body">
      ${tab==='piezometer'?'<div id="piezo-root"></div>':tab==='flow-law'?'<div id="flow-root"></div>':isGriggsLab()?griggs():`<div class="workspace">
        <aside>
          <div class="panel-title"><h2>${icon('settings',19)}${t('参数设置','Parameters')}</h2>${action('reset',text.reset(),'reset')}</div>
          ${toolSwitcher()}
          <div class="settings">${settings()}</div>
        </aside>
        <section class="panel">
          <div class="panel-title">
            <h2>${text.tool()} <span class="badge">${text.badge()}</span></h2>
            <div class="actions">${solo('zoom',text.zoom(),'zoom')}
              <details id="export"><summary>${icon('export',16)}${text.save()}${icon('down',14)}</summary>
                <div>${['SVG','PNG','CSV'].map(type=>action('save'+type,(type==='CSV'?t('数据','Data'):t('图像','Figure'))+' · '+type)).join('')}</div>
              </details>
            </div>
          </div>
          <div class="figure">
            <div class="toolbar"><div id="legend"></div>${tab==='map'?contourControl(selected()):''}</div>
            <div id="chart"></div><div id="hint"></div>
          </div>
          <div id="stats"></div>
        </section>
      </div>
      <details id="methods" class="info"><summary>${icon('book',20)}${text.method()}${icon('down',18)}</summary>
        <div class="prose">${tab==='map'||tab==='strength'?'<a id="flow-transfer" class="outline" href="#flow-law">'+icon('flow')+t('在 Flow Law 中对比这些流动律','Compare these terms in Flow Law')+' ↗</a>':''}${methods()}</div>
      </details>`}
      ${tab==='vpsc'?vpscGallery(selected()):''}
      <section id="resources"><h2>${text.resources()}</h2>${resources()}</section>
    </div>`;
  document.querySelector('footer').innerHTML=`<div class="wrap"><a href="../" target="_top">AIMER &nbsp; / &nbsp; Xiong Wang</a>
    <span><em lang="fr">aimer</em> ${t('法语动词，意为“爱、喜欢”','French verb meaning “to love, to like”')}</span>
    <a href="https://github.com/xiongwang3781/xiongwang3781.github.io/tree/main/AIMER" target="_blank" rel="noopener">GitHub ↗</a>
    <span>${icon('lock',15)}${t('导入的数据仅在本机处理','Imported data stays on this device')}</span></div>`;
  $('language').onclick=changeLanguage;
  if(tab==='piezometer') mountPiezometers($('piezo-root'),{t,icon,download});
  else if(tab==='flow-law') mountFlow($('flow-root'),{t,icon,action,solo,notify,download,saveFigure});
  else if(!isGriggsLab()) { bind(); draw(); }
  if($('flow-transfer')) $('flow-transfer').onclick=()=>tab==='map'?compareMap(selected()):compareStrength(selected());
}

function toolSwitcher() {
  const ids=topics().find(([, ,group])=>group.includes(tab))[2];
  return ids.length>1?`<div class="switcher">${ids.map(id=>`<a href="#${id}" data-tab="${id}" ${tab===id?'aria-current="page"':''}>${toolsList()[id]}</a>`).join('')}</div>`:'';
}


const cite = (doi,name) => `<a href="https://doi.org/${doi}" target="_blank" rel="noopener">${name} ↗</a>`;
const references = Object.fromEntries(Object.entries(sources).map(([id,{doi,author}])=>
  [id,[doi,author.replaceAll('&','&amp;')]]));
const mapReferences = s => ({
  olivine:['WH23'], 'wet-olivine':[s.calibration], quartz:['RB04gss','RB04ic'], plagioclase:['RD00'], 'wet-an60':['RD04'],
  'dry-an55':['By27'], 'pl-cpx':['By27'], 'an-di':['DD05'], blueschist:['HF26','T23'],
  'wet-albite':['RD04'], 'protoen-ol':['By24'], 'orthoen-ol':['By24'],
  diopside:['DD05','BD08'], 'wet-diopside':['DD05','BD08'],
  clinopyroxene:['BM01'], 'wet-clinopyroxene':['HM05','CH06','BD08'],
  orthopyroxene:['BS14'], 'wet-orthopyroxene':['ZH17','ZH20','BC21'],
  calcite:['GH25'], bridgmanite:['T22','Y00']
})[s.mineral].map(id=>references[id]);
const referenceLink = ([doi,author],detail) => cite(doi,author+' · '+detail);

function opxMethods(s,model) {
  const [diff,dis] = model.laws;
  return `<p>${cite(...references.BS14)} · ${t('表 1、式 3、5、8 及图 3','Table 1, Eqs. 3, 5, 8 and Fig. 3')} ·
    <a href="https://espm.wustl.edu/files/2016/11/Bruijn-2014-2gm8yus.pdf" target="_blank" rel="noopener">${t('作者存档','Author copy')} ↗</a> ·
    <a href="https://espm.wustl.edu/publications/#:~:text=Grain-size%20sensitive%20rheology%20of%20orthopyroxene" target="_blank" rel="noopener">${t('配套数据','Supporting data')} ↗</a></p>
    <p>${t('斜方顽火辉石（En₉₁）集合体，围压 450 MPa。位错蠕变取自文中引用的 Lawlis（1998）。作者假设粒径敏感项为扩散蠕变，分别用低应力流变数据和动态重结晶粒径压差计约束它，两种估计各自独立。','Orthoenstatite aggregates (En₉₁), 450 MPa. The dislocation law is from Lawlis (1998) as reported by Bruijn &amp; Skemer. They interpret grain-size-sensitive flow as diffusion creep and infer its rate separately from low-stress experiments and a recrystallized grain-size piezometer.')}</p>
    <p class="math">ε̇<sub>diff</sub> = C(T) σ d<sup>−p</sup> &nbsp;·&nbsp; ε̇<sub>dis</sub> = A σ<sup>n</sup> exp[−1000 H / (RT)]</p>
    <p><b>${constraints()[s.constraint]} · ${s.T-273} °C</b> · C(T) = ${scientific(diff.C)} μmᵖ MPa⁻¹ s⁻¹ · p = ${diff.p}</p>
    <p>A = ${scientific(dis.A)} MPa⁻ⁿ s⁻¹ · n = ${dis.n} · H = ${dis.E} kJ/mol · σ (MPa) · d (μm) · R = ${model.R} J/(mol·K)</p>
    <p>${t('按表 1 的中心值计算，按式 8 以 μm 代入粒径，显微构造法取 p = 2.49。颜色表示主导机制，临界粒径对应两种机制等速的边界。默认虚线按原文图 3 绘制两项之和（10⁻¹² 至 10⁻⁴ s⁻¹，间隔两个数量级）。可切换为主导机制的应变率，在边界处总应变率为单项的两倍。','Calculations use central estimates from Table 1 and Eq. 8 with d in μm and p = 2.49 for the microstructural approach. Colors indicate the faster mechanism. The critical diameter marks equal rates. By default, dashed lines follow Fig. 3 and show the sum every two decades from 10⁻¹² to 10⁻⁴ s⁻¹. Switch to the dominant rate to compare. At the boundary the sum is twice the dominant rate.')}</p>
    <p>${t('C(T) 已包含温度效应。仅使用表列的 1200、1250 °C 两组系数，沿用作者数据文件中的 1473、1523 K 近似值。1250 °C、7 MPa 时，流变学和显微构造约束的临界粒径分别约为 46 和 100 μm。','C(T) includes the temperature dependence. Only the tabulated 1200 and 1250 °C slices are available, using 1473 and 1523 K as in the authors’ data files. At 1250 °C and 7 MPa, the rheological and microstructural estimates of critical grain size are about 46 and 100 μm, respectively.')}</p>`;
}

function olivineSource(s) {
  const source=`${cite(...mapReferences(s)[0])} · ${t('表 1','Table 1')}`;
  if (s.mineral==='olivine') return `${source}
    <p>${t('干橄榄石扩散项采用 HZK11，与位错调节的晶界滑移项配套。晶界滑移的活化体积按表注取位错蠕变的值。','The HZK11 dry diffusion law is paired with dislocation-accommodated grain-boundary sliding. The activation volume for sliding is assumed equal to that for dislocation creep as in the table notes.')}</p>`;
  return `${source}
    <p>${s.calibration==='WH23'
      ? t('采用 ppm H/Si 两行。作者按式 5 更新了含水量标定（β = 3.5），扩散项采用新的活化体积 1.9 cm³/mol。','Uses the ppm H/Si rows. Equation 5 updates the water calibration (β = 3.5). Diffusion uses the revised activation volume of 1.9 cm³/mol.')
      : t('采用恒定 C<sub>OH</sub> 两行。表注 c、e 的算例为 1673 K、1 GPa、1000 H/10⁶ Si、10 000 μm、0.3 MPa，扩散和位错应变率分别约为 7.8 × 10⁻¹⁵ 和 2.5 × 10⁻¹² s⁻¹。','Uses the constant C<sub>OH</sub> rows. Table notes c and e give diffusion and dislocation rates of about 7.8 × 10⁻¹⁵ and 2.5 × 10⁻¹² s⁻¹ at 1673 K, 1 GPa, 1000 H/10⁶ Si, 10 000 μm and 0.3 MPa.')}</p>
    <p>${t('C<sub>OH</sub> 为每百万个 Si 原子对应的氢原子数。请按样品的含水量标定选用参数，切换时保留输入数值，不自动换算。勿直接输入水逸度或 H₂O 质量浓度。仅计算两项湿蠕变，低含水量下可能高估强度，未模拟干湿过渡。','C<sub>OH</sub> counts hydrogen atoms per million Si atoms. Match the calibration to your sample. Switching keeps the numeric input unchanged. Water fugacity and ppm by weight H₂O require separate conversions. These two wet terms can overestimate strength at low water content. The dry–wet transition is outside this model.')}</p>
    <p>${t('基础实验在 1473–1573 K、围压 100–450 MPa 下进行。图中超出该范围的结果涉及外推。','The underlying experiments used 1473–1573 K and 100–450 MPa confinement. Results beyond this range involve extrapolation.')} · ${cite('10.1029/2000JB900179','Mei &amp; Kohlstedt (2000a)')} · ${cite('10.1029/2000JB900180','Mei &amp; Kohlstedt (2000b)')}</p>`;
}

function wetPyroxeneSource(s) {
  const [diff,dis,parameters]=mapReferences(s);
  const cpx=s.mineral==='wet-clinopyroxene';
  const links=`<p>${referenceLink(diff,t('扩散蠕变','Diffusion creep'))} ·
    ${referenceLink(dis,t('位错蠕变','Dislocation creep'))} ·
    ${referenceLink(parameters,cpx?t('补充表 1','Supplemental Table 1'):t('图 11','Fig. 11'))}`;
  if(cpx) return links+` · <a href="https://www.annualreviews.org/deliver/fulltext/ea/36/1/ea.36.burgmann.all.pdf?itemId=/content/suppdata/10.1146/annurev.earth.36.031207.124326/1" target="_blank" rel="noopener">PDF ↗</a></p>
    <p>${t('Sleaford Bay 水饱和单斜辉石岩。扩散蠕变实验覆盖 1321–1421 K、100–300 MPa，位错蠕变实验覆盖 1373–1473 K、差应力 34–261 MPa。图中只开放温度交集 1373–1421 K，围压与水逸度按 Chen 等的两组条件配对。水逸度与矿物含水量是不同物理量。','Water-saturated Sleaford Bay clinopyroxenite. Diffusion experiments span 1321–1421 K and 100–300 MPa confinement. Dislocation experiments span 1373–1473 K and 34–261 MPa differential stress. The map uses their shared 1373–1421 K interval and the two pressure–fugacity pairs of Chen et al. Water fugacity differs from mineral water content.')}</p>
    <p>${t('两项均采用 Bürgmann 与 Dresen 汇编的中心值，位错项按表取 V = 0。两项来自独立实验，叠加值未做联合标定。以 1400 K、100 MPa 差应力为例，围压从 150 增至 300 MPa 时，临界粒径从 39.8 降至 25.9 μm。','Parameters use the central values compiled by Bürgmann and Dresen, with V = 0 for dislocation creep. These independent laws have no joint calibration. At 1400 K and 100 MPa differential stress, the critical diameter falls from 39.8 to 25.9 μm as confinement increases from 150 to 300 MPa.')}</p>`;
  return links+` · <a href="https://www.mdpi.com/2075-163X/11/9/995/s1" target="_blank" rel="noopener">${t('补充表 S1','Table S1')} ↗</a></p>
    <p><b>${t('温压外推','Pressure and temperature extrapolation')}</b> · ${t('含水顽火辉石的扩散蠕变实验在 3.8–6.3 GPa、1323–1573 K，位错蠕变实验在 0.3 GPa、1373–1473 K。按 Boneh 等对 H69-15F 样品的估算，固定 4.6 GPa、1320 °C（1593.15 K），高于两组实验的温度上限。扩散项的水逸度估计为 100 GPa，计算时换为 100 000 MPa。位错项的含水效应已计入 A。','Hydrous enstatite experiments used 3.8–6.3 GPa at 1323–1573 K for diffusion and 0.3 GPa at 1373–1473 K for dislocation creep. The model follows Boneh et al. for sample H69-15F at 4.6 GPa and 1320 °C (1593.15 K), hotter than either experimental range. Estimated water fugacity for diffusion is 100 GPa, entered as 100 000 MPa. The dislocation prefactor A already includes the water effect.')}</p>
    <p>${t('位错蠕变的活化体积是假设值。按表 S1 将 V = 10、20、30 cm³/mol 分别与 E = 600、597、594 kJ/mol 配对。默认 20 仅为中间情景。在图 11 的重结晶粒径 20 μm、估计差应力 80 MPa 下，切换 V 可比较主导机制。','The dislocation activation volume is assumed. Table S1 pairs V = 10, 20 and 30 cm³/mol with E = 600, 597 and 594 kJ/mol, respectively. The default of 20 is the middle scenario. Compare V at the recrystallized grain size of 20 μm and estimated stress of 80 MPa in Fig. 11.')}</p>
    ${action('literature',t('载入图 11 的粒径与应力','Load Fig. 11 grain size and stress'),'reset','outline')}`;
}

// Two rows of the published supplement. The observations are fit data,
// kept separate from model predictions and any points imported by the user.
const calciteExamples = [
  {id:'fineCalcite', ref:['10.1016/S0012-821X(03)00284-X','Herwegh et al. (2003)'], run:'Mgcc-60_cd-77',
    point:{T:1073,d:14.55,XMg:.07,stress:50.4}, observed:4.87e-5},
  {id:'coarseCalcite', ref:['10.1029/95JB02500','Rutter (1995)'], run:'37',
    point:{T:1073,d:272,XMg:.00925,stress:42}, observed:8e-6}
];

function calciteMethods(model) {
  const terms=[t('扩散','Diffusion'),t('细粒位错','Fine dislocation'),t('粗粒位错','Coarse dislocation')];
  return `<p>${referenceLink(references.GH25,t('表 4–5，式 6–11','Tables 4–5, Eqs. 6–11'))} ·
    ${cite('10.5194/se-16-877-2025-supplement',t('实验数据','Experimental data'))} ·
    <a href="https://se.copernicus.org/articles/16/877/2025/se-16-877-2025-supplement.zip" target="_blank" rel="noopener">ZIP ↗</a></p>
    <p class="math">ε̇ᵢ = Aᵢ (σ<sub>eq</sub> / 1 MPa)ⁿ (d / 1 μm)⁻ᵖ X<sub>MgCO₃</sub>ᵘ exp[−${model.E*1000} / (RT)]</p>
    <div class="table-scroll"><table><thead><tr><th>${t('蠕变项','Creep term')}</th><th>A (s⁻¹)</th><th>n</th><th>p</th><th>u</th></tr></thead><tbody>
    ${calciteTerms.map(({A,n,p,u},i)=>`<tr><td>${terms[i]}</td><td>${scientific(A)}</td><td>${n}</td><td>${p}</td><td>${u}</td></tr>`).join('')}
    </tbody></table></div>
    <p>${t('等效应力在轴对称压缩下为差应力的绝对值，纯剪应力加载时为 √3 |τ|。X 为 MgCO₃ 摩尔分数，1 mol% 应输入 0.01。按原文用 0.001 近似低镁端元。','Equivalent stress equals the absolute differential stress in axisymmetric compression and √3 |τ| in simple shear. Enter the MgCO₃ mole fraction X as 0.01 for 1 mol%. The model uses 0.001 as the low-Mg limit.')}</p>
    <p>${t('所有粒径都包含扩散项。d &lt; 30 μm 时加细粒位错项，d &gt; 200 μm 时加粗粒位错项，中间区间两项都加。原文未指定端点，AIMER 将 30 和 200 μm 计入中间区间。棕色点划线表示公式切换。色区比较扩散速率与适用位错项之和，临界应力对应两者相等。虚线为较大者的等应变率线。','Diffusion is always active. Add fine dislocation creep below 30 μm, coarse dislocation creep above 200 μm and both in between. AIMER assigns the two unspecified endpoints to the middle interval. Brown dash-dot lines mark the switches. Fields compare diffusion with the sum of active dislocation terms. The critical stress marks equal rates. Dashed contours show the faster rate.')}</p>
    <p>${t('模型在 1073 K 标定。温度滑块从图 5 的 673 K 延伸至补充数据中卡拉拉大理岩实验的最高温度 1108 K。细粒合成样品的 X 为 0.07–0.17，粗粒天然样品为 0.000013–0.023974。超出相应范围为外推。三项均假定 Q = 200 kJ/mol，固定 X 时温度只改变速率，等速边界不动。模型无独立水或压力项。','The temperature control spans the 673 K example in Fig. 5 to the highest Carrara temperature in the supplement (1108 K). Calibration at 1073 K used X = 0.07–0.17 for fine synthetic material and 0.000013–0.023974 for coarse natural material. Values outside each range are extrapolated. All terms assume Q = 200 kJ/mol, so temperature changes rates but leaves the boundary fixed at constant X. There is no separate water or pressure term.')} R = ${model.R} J/(mol·K)</p>
    <p><b>${t('实验对照 · 1073 K','Experimental comparison · 1073 K')}</b> · ${t('数据来自模型所用的实验汇编，不能作为独立验证。','These experiments appear in the calibration compilation and do not constitute independent validation.')}</p>
    ${calciteExamples.map(({id,ref,run,point,observed})=>{
      const prediction=creep({mineral:'calcite',...point}).at(point.d,point.stress).total;
      return `<div class="comparison"><div>${cite(...ref)} · ${run} · d = ${point.d} μm · σ<sub>eq</sub> = ${point.stress} MPa · X = ${point.XMg}<br>
        ${t('实测','Observed')} ${scientific(observed)} s⁻¹ · ${t('模型','Model')} ${scientific(prediction)} s⁻¹</div>
        ${action(id,point.d<30?t('载入合成镁方解石','Load synthetic Mg-calcite'):t('载入卡拉拉大理岩','Load Carrara marble'),'reset','outline')}</div>`;
    }).join('')}`;
}

function plSource(fit) {
  const fixed=fit.table===5;
  return referenceLink(references.By27,fit.sample+' · Eq. 1 · Tables 2, 3, '+fit.table)+
    '<p>'+t('干样，拉长石为 An55.3，Pl 表示其体积分数。用变形后斜长石的算术平均粒径。围压为实验条件，式（1）不含压力修正。扩散项固定 n = 1、p = 3。',
      'Dry An55.3 labradorite. Pl denotes its volume fraction. Use the post-deformation number mean Pl diameter. Confinement is experimental metadata. Eq. 1 fixes diffusion n = 1 and p = 3 with no pressure correction.')+'</p>'+
    '<p>'+(fit.run==='all-pl'?t('PI-530、PB-308 与 PI-532 的最后 5 步联合拟合。表 4 和表 5 共用这一组值。','Joint fit to PI-530, PB-308 and the final five PI-532 steps, common to Tables 4 and 5.'):
      fixed?t('表 5 固定位错项 n。双相试次的 n 由端元线性插值得到。','Table 5 fixes dislocation n. Mixtures use linear interpolation between end members.'):
      t('表 4 对位错项 n 自由拟合。','Table 4 fits dislocation n freely.'))+
    (fit.errors[1][2]===null?t(' 该试次的位错活化能也固定。',' Dislocation Q is also fixed for this run.'):'')+
    (fit.sample==='PI-573'?t(' 剔除最初 7 步。',' The first seven steps were excluded.'):'')+
    (fit.sample==='PB-314'?t(' 应力上限取表 3 的 296 MPa，表 2 列为 292 MPa。',' Upper stress from Table 3 is 296 MPa. Table 2 lists 292 MPa.'):'')+'</p>'+
    cite('10.5281/zenodo.24175114',t('作者公开数据','Original data'));
}
function mapMethods(s) {
  if (s.mineral==='bridgmanite') {
    const {logA,H}=creep(s);
    return `<p>${referenceLink(references.T22,t('式 1–2、表 S2','Eqs. 1–2, Table S2'))} ·
      ${cite(...references.Y00)}</p>
      <p>${t('只计算 25 GPa、1900 K。扩散项合并晶格与晶界扩散，位错项选用 D111 实验的两套拟合之一。切换应力指数时同步改变 A 和 H。','Fixed at 25 GPa and 1900 K. Lattice and grain-boundary diffusion add. The stress exponent selects one of two D111 dislocation fits, including the matching A and H.')}</p>
      <p class="math">ε̇<sub>diff</sub> = 42 σ Ω (Dₗ + π δD<sub>gb</sub> / d) / (RTd²)</p>
      <p>σ (Pa) · d (m) · Dₗ = 1.6 × 10⁻¹⁹ m²/s · δD<sub>gb</sub> = 2.0 × 10⁻²⁵ m³/s</p>
      <p>${t('Ω 近似取 MgSiO₃ 的摩尔体积 23.307 cm³/mol，由 BurnMan 3.2.0 的 SLB_2011 状态方程估算。','Ω is approximated by the MgSiO₃ molar volume of 23.307 cm³/mol estimated with the SLB_2011 equation of state in BurnMan 3.2.0.')}</p>
      <p class="math">ε̇<sub>dis</sub> = A σⁿ exp[−1000 H / (RT)]</p>
      <p>σ (GPa) · n = ${s.n} · log₁₀ A = ${logA} (GPa⁻ⁿ s⁻¹) · H = ${H} kJ/mol · R = 8.314 J/(mol·K)</p>
      <p>${t('界线为两项等速处，虚线为主导机制应变率（10⁻²⁰ 至 10⁻⁴ s⁻¹，每两个数量级一条），总应变率取两项之和。低应力区为外推，未纳入纯攀移蠕变。','The boundary marks equal rates. Dashed lines mark the dominant rate every two decades from 10⁻²⁰ to 10⁻⁴ s⁻¹. The total sums both terms. Low-stress predictions extrapolate and exclude pure climb creep.')}</p>`;
  }
  const model = creep(s);
  const wet = s.mineral==='wet-olivine', ol = s.mineral==='olivine'||wet, q = s.mineral==='quartz';
  const wetPx=s.mineral==='wet-clinopyroxene'||s.mineral==='wet-orthopyroxene';
  const includeV=ol||wetPx, includeF=q||wetPx;
  const showA=wet||s.mineral==='wet-orthopyroxene';
  const convention = `<p>${t('颜色表示应变率最大的机制，分界线上两种机制等速。虚线为主导机制的等应变率线，总应变率按各项相加估算。','Colors show the fastest mechanism. Rates are equal on the boundary. Dashed lines give the dominant rate. The estimated total sums the component rates.')} 10⁻¹⁸ – ${model.maxContour===-9?'10⁻⁹':'10⁻³'} s⁻¹</p>`;
  const limits = `<p>${t('图域包含实验范围外的外推值，未考虑相变、熔融或脆性破坏。','The map includes extrapolations and omits phase changes, melting and brittle failure.')}</p>`;
  const example = wet ? t('载入 HK03 表 1 算例','Load HK03 Table 1 example') :
    t('载入 1250 °C、7 MPa 算例','Load 1250 °C, 7 MPa example');
  const loadExample = action('literature',example,'reset','outline');
  if (s.mineral==='orthopyroxene') return opxMethods(s,model)+loadExample+limits;
  if (s.mineral==='calcite') return calciteMethods(model)+limits;
  if(s.mineral==='blueschist') return `
    <p>${referenceLink(references.HF26,'§4.4 · Figs. 8–9')} · ${referenceLink(references.T23,'Eq. 5')}</p>
    <p>${t('按图 9 对比蓝片岩中钠质角闪石的扩散蠕变、蓝闪石集合体的位错蠕变和位错滑移。L 是显微布丁颈部的算术平均长度。颜色与虚线分别标示最快机制及其应变率（间隔两个数量级），三项之和仅用于比较。','Fig. 9 compares diffusion creep of sodic amphibole in blueschist with dislocation creep and glide in glaucophane aggregates. L is the arithmetic mean microboudin neck length. Colors show the fastest process. Contours mark its rate every two decades. The sum is for comparison only.')}</p>
    <div class="presets">${[350,450,550].map(c=>action('hf'+c,c+' °C')).join('')}</div>
    <p class="math">ε̇<sub>diff</sub> = 2.43 × 10¹¹ σ² L⁻¹ exp[−384000 / (RT)]<br>
    ε̇<sub>dis</sub> = 2.32 × 10¹⁰ σ³ exp[−450000 / (RT)]<br>
    ε̇<sub>glide</sub> = 10<sup>38.0181</sup> (σ / 60600)² exp[−800000 (1 − σ / 22000)² / (8.3145 T)]</p>
    <p>σ = 2τ (MPa) · ε̇ = γ̇/√3 (s⁻¹) · T (K) · L (μm) · R = 8.314 J/(mol·K)</p>
    <p>${t('图 9 的三种温度均低于实验温度。扩散项约束为 923–973 K、82–502 MPa、L = 2–3.2 μm，位错蠕变为 873–973 K、220–1372 MPa，滑移为 873–948 K、1059–2080 MPa。滑移项仅有 11 个加载阶跃。','All three Fig. 9 slices are below the experimental temperatures. Diffusion covers 923–973 K, 82–502 MPa and L = 2–3.2 μm. Dislocation creep covers 873–973 K and 220–1372 MPa. Glide uses only eleven steps at 873–948 K and 1059–2080 MPa.')}</p>`+limits;
  const source = ol ? olivineSource(s)
    : wetPx ? wetPyroxeneSource(s)
    : q ? `${referenceLink(references.RB04gss,t('粒径敏感蠕变','Grain-size-sensitive flow'))} ·
      ${referenceLink(references.RB04ic,t('晶内塑性','Intracrystalline flow'))}
      <p>${t('两组石英集合体实验的围压均为 300 MPa，但含水条件不同。粒径敏感项固定 n = 1、p = 2，无显式水逸度项。仅晶内塑性项乘以水逸度 fH₂O，默认 300 MPa。晶内塑性实验温度为 1273–1473 K。两项并列用于比较，叠加结果未经联合标定。','Both quartz studies used 300 MPa confining pressure but different water conditions. The grain-size-sensitive fit fixes n = 1 and p = 2. Only the intracrystalline term depends explicitly on water fugacity fH₂O (default 300 MPa). The intracrystalline experiments spanned 1273–1473 K. The two laws were fitted separately and their sum has no joint calibration.')}</p>`
    : model.thermal ? `${referenceLink(references.DD05,'Eq. 1 · Tables 3a, 3b')}
      <p>${t('横轴按 1/T 等距，显示温度 K。选定配比和含水条件后，将各原料粒级的扩散项与相同配比的位错项配对。25、35、45 μm 为透辉石原料的筛分上限。表中各项无连续粒径变量，p 取 0。','The horizontal scale is linear in 1/T and labeled in K. Each diffusion fit uses the dislocation fit for the same composition and water condition. The 25, 35 and 45 μm sieve limits describe the starting diopside. No continuous diameter term occurs in these fits (p = 0).')}</p>
      <p>${t('围压 300 MPa。1323–1523 K 和 20–450 MPa 为整组实验范围，各样品范围可能较窄。W 为未预干燥样，D 为预干燥样。原表应力以 Pa 表示，换算为 MPa 时 A 乘以 10⁶ⁿ。','Confinement 300 MPa. The full study spans 1323–1523 K and 20–450 MPa. Individual ranges can be narrower. W denotes as-received and D predried material. Conversion from Pa to MPa multiplies A by 10⁶ⁿ.')}</p>`
    : mapRuns[s.run]?.pl ? plSource(mapRuns[s.run])
    : s.run ? `${referenceLink(references.By24,'PI-'+s.run+' · Eq. 1 · Tables 2, '+(mapRuns[s.run].proto?'6':'7'))}
      <p>${t('干样。选择实验编号后使用该试样的两个拟合项。En 为顽火辉石体积分数，余量为橄榄石。原顽火辉石域为主要相域。扩散项假定 p = 3，位错项固定 n = 3.5。两相采用单一代表粒径，部分粒径由作者估算，图中边界受此假设影响。',
        'Dry samples. Both fits belong to the selected run. En is volume percent enstatite, balance olivine. Protoenstatite applies to the predominant field. Fixed p = 3 and n = 3.5. Boundaries depend on a single representative grain size, sometimes estimated by the authors.')}</p>
      <p>${t('PI-402 和 PI-453 固定两项活化能，PI-450 固定位错项活化能。单温度实验在其他温度下为外推。','PI-402 and PI-453 fix both activation energies. PI-450 fixes the dislocation energy. Other temperatures extrapolate single-temperature runs.')}</p>`
    : s.mineral==='wet-albite' ? `${referenceLink(references.RD04,'Table 1 · p. 175')}
      <p>${t('Offerhaus 等（2001）湿钠长石汇编值。0.2 wt% H₂O 已隐含在参数中。原实验范围待核，边界仅供模型比较。','Wet albite from Offerhaus et al. (2001) as compiled. Hydration is implicit at 0.2 wt% H₂O. Original bounds unverified. Model comparison only.')}</p>`
    : s.mineral==='wet-an60' ? `${referenceLink(references.RD04,t('表 1，第 175 页','Table 1, p. 175'))}
      <p>${t('合成拉长石（An₆₀），含 0.3 wt% H₂O。采用 Rybacki 与 Dresen 汇编的 Dimanov 等未发表实验参数，已与原文表 1 核对。扩散与位错蠕变的 log₁₀ A 分别为 1.1 ± 0.6 和 −1.5 ± 0.5，图中使用中心值。两项均未另加水逸度或压力项。实验是否采用 Paterson 型装置以及温度和应力范围尚待核实。','Synthetic labradorite (An₆₀), 0.3 wt% H₂O. Rybacki &amp; Dresen compiled unpublished data from Dimanov et al. Coefficients checked against the GeoParams transcription. The map uses central log₁₀ A values of 1.1 ± 0.6 for diffusion and −1.5 ± 0.5 for dislocation creep. Neither term adds a fugacity or pressure correction. Use of a Paterson-type apparatus and the experimental temperature and stress bounds remain unverified.')}</p>
      <p class="math">d<sub>c</sub> = [10<sup>2.6</sup> exp(82000 / RT) / σ²]<sup>1/3</sup> μm</p>
      <p>${t('固定温度和差应力时，小于临界粒径以扩散蠕变为主，大于临界粒径以位错蠕变为主。','At fixed temperature and differential stress, diffusion dominates below the critical grain diameter and dislocation creep dominates above it.')}</p>
      <p><a href="#flow-law?example=pl-bai24">${t('天然湿斜长石 · Baïsset 等（2024）','Wet natural plagioclase · Baïsset et al. (2024)')} ↗</a> · ${t('Griggs 型装置，约 0.29 wt% H₂O。该位错蠕变公式单独计算，未用于本图。','Griggs-type apparatus, ≈0.29 wt% H₂O. This independent dislocation creep fit is excluded from the map.')}</p>`
    : Object.hasOwn(diopside,s.mineral) ? `${referenceLink(references.DD05,t('纯透辉石实验','Pure diopside experiments'))} ·
      ${referenceLink(references.BD08,t('补充表 1','Supplementary Table 1'))}
      <p>${t('本图采用 Flow Law 库中既有的纯透辉石两项汇编值。Paterson 装置，300 MPa。整组实验范围为 1323–1523 K、20–450 MPa，不能视为每个纯相拟合的单独范围。预干燥样约含 0.004 wt% H₂O，未预干燥样约 0.05 wt%，后者假设水饱和。','This map uses the existing pair of compiled pure-diopside fits. Paterson apparatus at 300 MPa. The 1323–1523 K and 20–450 MPa bounds describe the full study. Individual fits can have narrower ranges. Predried samples contained about 0.004 wt% H₂O. As-received samples contained about 0.05 wt% and were assumed saturated.')}</p>
      <p>${t('原实验使用粒径上限为 25、35 或 45 μm 的原料。扩散项按汇编重构为 p = 3，临界粒径和边界为模型估计。此处不混用 Jiang 等（2026）的位错项。','The starting particle classes had upper cutoffs of 25, 35 or 45 μm. The compiled diffusion term reconstructs p = 3. Critical sizes and boundaries are model estimates. The separate Jiang et al. (2026) dislocation law is excluded.')}</p>`
    : s.mineral==='clinopyroxene' ? `${referenceLink(references.BM01,t('式 5','Eq. 5'))}
      <p>${t('干燥热压单斜辉石集合体（Ca₁.₀Mg₀.₈Fe₀.₂Si₂O₆），实验围压 300–430 MPa，温度 1100–1250 °C。两项采用热压样品的混合蠕变拟合，位错项 log₁₀ A = 10.8。天然粗粒样品另有拟合。此图不适用于斜方辉石。','Dry hot-pressed clinopyroxenite (Ca₁.₀Mg₀.₈Fe₀.₂Si₂O₆), 300–430 MPa confinement and 1100–1250 °C. The mixed fit uses log₁₀ A = 10.8 for dislocation creep. Natural coarse-grained samples have a distinct fit. These laws exclude orthopyroxene.')}</p>`
    : `${referenceLink(references.RD00,t('表 2','Table 2'))}
      <p>${t('合成钙长石集合体，围压 300 MPa，实验温度 1140–1480 K、差应力 30–600 MPa。干、湿样含水量分别为 0.004 和 0.07 wt%，平均粒径约 2.7 和 3.4 μm。扩散蠕变取 p = 3。此端元参数不能代表所有斜长石成分。','Synthetic anorthite, 300 MPa confinement, 1140–1480 K and 30–600 MPa differential stress. Dry and wet samples contained 0.004 and 0.07 wt% water with mean sizes of 2.7 and 3.4 μm, respectively. Diffusion uses p = 3. These end-member laws do not span the plagioclase solid solution.')}</p>`;
  return convention+`
    <p class="math">ε̇ᵢ = Aᵢ σⁿ d⁻ᵖ ${wet?'C<sub>OH</sub>ʳ ':includeF?'f<sub>H₂O</sub>ʳ ':''}exp[−1000 ${includeV?'(E + PV)':'E'} / (RT)]</p>
    <div class="table-scroll"><table><thead><tr><th>${t('机制','Mechanism')}</th><th>${showA?'A':'log₁₀ A'}</th><th>n</th><th>p</th><th>E</th>${includeV?'<th>V</th>':''}${includeF||wet?'<th>r</th>':''}</tr></thead>
    <tbody>${model.laws.map(({id,A,n,p,E,V,r})=>`<tr><td>${mechanismKey(t,id).name}</td><td>${wet?A:showA?scientific(A):+Math.log10(A).toFixed(6)}</td><td>${n}</td><td>${p}</td><td>${E}</td>${includeV?`<td>${V}</td>`:''}${includeF||wet?`<td>${r||0}</td>`:''}</tr>`).join('')}</tbody></table></div>
    <p>σ (MPa) · d (μm) · T (K) · E (kJ/mol) · ${includeV?'P (GPa) · V (cm³/mol) · ':''}${includeF?'fH₂O (MPa) · ':''}R = ${model.R} J/(mol·K) · A (${includeF?'MPa⁻⁽ⁿ⁺ʳ⁾':'MPa⁻ⁿ'} μmᵖ ${wet?'(H/10⁶ Si)⁻ʳ ':''}s⁻¹)</p>
    <div>${source}</div>`+(wet?loadExample:'')+limits;
}

function methods() {
  if(tab==='vpsc') return vpscMethods();
  if(tab==='strength'||tab==='ebsd')return additionalMethods(tab);
  if (tab==='map') return mapMethods(selected());
  if (tab==='grains') return `
    <p>${t('每个颗粒权重相同。D₅₀ 为按数量统计的直径中位数。直方图采用等宽分组，区间左闭右开，最后一组包含最大值。','Each grain has equal weight. D₅₀ is the number median. Bins include the left edge and exclude the right, except the last bin includes the maximum.')}</p>
    <p class="math">C = mean(cos 2θ) · S = mean(sin 2θ) · R = √(C² + S²) · θ̄ = atan2(S, C) / 2</p>
    <p>${t('二维长轴取向以 180° 为周期，0° 指向右方，逆时针为正。玫瑰图按数量线性缩放半径，对向镜像。R 越接近 1，方向越集中。R 接近 0 时均值不稳定，低于 10⁻¹⁰ 时不显示。此处统计颗粒形态，不推算晶体学取向。','Long axes in the section have a 180° period. Positive angles run counterclockwise from +X. Opposite rose sectors mirror the same count, with radius proportional to count. R near 1 indicates alignment. Mean direction is unstable near zero and hidden below 10⁻¹⁰. These are shape orientations only.')}</p>`;
  return `<p>${t('假设二维均匀变形且面积守恒。先沿 Y 方向缩短并沿 X 方向等面积伸长，再沿 X 方向简单剪切。正剪应变使上边向右移动。','Homogeneous, area-preserving plane strain. Shortening along Y and extension along X are followed by simple shear along X. Positive shear shifts the upper edge to the right.')}</p>
    <p class="math">b = 1 − ${t('缩短率','shortening fraction')} · F = [[1/b, γb], [0, b]] · det F = 1</p>
    <p>${t('主伸长比为 FFᵀ 特征值的平方根。长轴方位从 +X 逆时针计，初始圆无主方向。播放时两项参数随进度线性变化，坐标等比例缩放以显示整个样品。模型只描述几何变化，无法预测应力或矿物组构。','Principal stretches are square roots of the eigenvalues of FFᵀ. The major-axis angle is measured counterclockwise from +X and is undefined for a circle. Playback ramps both parameters linearly and rescales the view isotropically. This kinematic model does not predict stress or crystal fabric.')}</p>`;
}


function resources() {
  const links = [
    ['grains','../products/vpsc-amphibole/FiveModes_evolution_PPT.gif',t('角闪石组构演化','Hornblende fabric evolution'),t('五种变形模式下的 VPSC8 模拟','VPSC8 simulations of five strain paths')]
  ];
  if (!isGriggsLab()) {
    links.unshift(['griggs','#griggs',griggsLabName(),t('实验数据处理与 5 GPa 流变仪三维模型','Data reduction and the 5 GPa Griggs 3D model')]);
  }
  return `<div class="links">${links.map(([id,url,title,desc])=>`<a href="${url}" ${url.startsWith('#')?'':'target="_blank" rel="noopener"'}>${icon(id,21)}<div>${title}${muted(desc)}</div>${icon('external',16)}</a>`).join('')}</div>`;
}
function stat(name,value,unit='') {
  return `<div><span>${name}</span><strong>${value} <small>${unit}</small></strong></div>`;
}
const angleText = a => a===null?'—':pretty(a)+'°';
function draw() {
  const s=selected(), compact=screenSize.matches;
  for(const key of Object.keys(controls)) if (key in s && $(key)) sync(key);
  let fig, legend, hint, stats;
  if (tab==='map') {
    const model=creep(s), r=model.at(s.d,s.stress);
    const keys=model.laws.map(law=>mechanismKey(t,law.id));
    const labels=keys.map(key=>key.name);
    fig=mechanism(s,model,t,compact,mapBadge(s));
    legend=labels.map((l,i)=>dot(keys[i].color,l)).join('')+(s.rows.length?dot('#b73b34',s.example?t('模拟数据','Synthetic'):t('实验点','Samples')):'');
    hint=icon('point',15)+t('点击图内任意位置调整探测点','Click the map to move the probe');
    if (s.mineral!=='olivine') {
      const run=mapRuns[s.run];
      const scope=run?.pl ? t('干样 · d 取变形后斜长石的算术平均粒径。','Dry · d is the mean Pl diameter after deformation.') : {
        'an-di':t('300 MPa · 以 T 为横轴，原料粒级固定。','300 MPa · T axis at fixed sieve class.'),
        blueschist:t('名义围压 1 GPa · 跨样品比较，包含外推。L 为显微布丁颈长。','Nominal 1 GPa · Cross-sample comparison with extrapolation. L is neck length.'),
        'wet-olivine':t(`${s.calibration} · 含水量按 H/10⁶ Si 输入，低含水量下慎用。`,`${s.calibration} · Enter H/10⁶ Si. Use caution at low water content.`),
        orthopyroxene:t(`斜方顽火辉石 · 450 MPa · ${constraints()[s.constraint]}，扩散项为估算值。`,`Orthoenstatite · 450 MPa · ${constraints()[s.constraint]} estimate of diffusion creep.`),
        quartz:t('围压 300 MPa · 两组实验含水条件不同，叠加仅供比较。','300 MPa · Fits differ in water conditions. Use the sum for comparison only.'),
        'protoen-ol':t('干样 · 300 MPa，粒径指数固定为 3。','Dry · 300 MPa, fixed size exponent 3.'),
        'orthoen-ol':t('干样 · 450 MPa，粒径指数固定为 3。','Dry · 450 MPa, fixed size exponent 3.'),
        'wet-albite':t('湿钠长石 · 0.2 wt% H₂O，原实验范围待核。','Wet albite · 0.2 wt% H₂O. Bounds unverified.'),
        'wet-an60':t('合成 An₆₀ · 0.3 wt% H₂O · 实验范围待核。','Synthetic An₆₀ · 0.3 wt% H₂O · Experimental bounds unverified.'),
        plagioclase:t('围压 300 MPa · 仅限钙长石端元。','300 MPa · Anorthite end member only.'),
        diopside:t('预干燥 · 扩散项的粒径效应为重构值。','Predried · Reconstructed grain-size dependence.'),
        'wet-diopside':t('未预干燥 · 扩散项的粒径效应为重构值。','As received · Reconstructed grain-size dependence.'),
        clinopyroxene:t('干燥热压样品 · 实验围压 300–430 MPa。','Dry hot-pressed samples · 300–430 MPa.'),
        'wet-clinopyroxene':t(`水饱和 · fH₂O = ${model.fugacity} MPa，两项独立标定。`,`Water saturated · fH₂O = ${model.fugacity} MPa. Independently fitted laws.`),
        'wet-orthopyroxene':t(`温度超出实验范围，位错项从 0.3 外推至 4.6 GPa，假设 V = ${s.opxV} cm³/mol。`,`Above experimental T. Dislocation creep extrapolated from 0.3 to 4.6 GPa with assumed V = ${s.opxV} cm³/mol.`),
        calcite:t('棕色点划线标出公式切换位置（30、200 μm）。','Brown lines mark model switches at 30 and 200 μm.'),
        bridgmanite:t('25 GPa · 1900 K · 低应力区为外推。','25 GPa · 1900 K · Extrapolation at low stress.')
      }[s.mineral];
      const outside=run ? (run.d && (s.d<run.d[0]||s.d>run.d.at(-1))) ||
        s.T<run.temperature[0]||s.T>run.temperature[1]||s.stress<run.stress[0]||s.stress>run.stress[1]
        : Object.hasOwn(diopside,s.mineral) ? s.stress<20||s.stress>450 : {
        'wet-olivine':s.T<1473||s.T>1573||s.P<.1||s.P>.45,
        quartz:s.T<1273||s.T>1473,
        plagioclase:s.T<1140||s.T>1480||s.stress<30||s.stress>600,
        clinopyroxene:s.T<1373||s.T>1523,
        'wet-clinopyroxene':s.stress<34||s.stress>261
      }[s.mineral];
      let warning=outside ? t('探测点超出基础实验范围。','Probe outside the original experiments.') : '';
      if (outside && s.mineral==='wet-clinopyroxene')
        warning=t('差应力超出位错实验范围 34–261 MPa。','Stress outside the 34–261 MPa dislocation experiments.');
      if (s.mineral==='calcite') {
        if(s.T!==1073) warning+=t('温度偏离标定值 1073 K。','Temperature differs from the 1073 K fit. ');
        if(s.XMg<.07 || (s.d>=30 && s.XMg>.023974))
          warning+=t('部分项的 Mg 含量为外推。','Some terms extrapolate in Mg content.');
      }
      hint=`<span>${scope} ${warning} <a href="#methods" class="scope">${text.method()} ↓</a></span>`;
      if (r.criticalDiameter!==undefined) {
        const value=r.criticalDiameter;
        const shown=value<1||value>1e4?scientific(value):pretty(value);
        hint=`<span><strong>${t('临界粒径','Critical diameter')} ${shown} μm</strong> · σ = ${s.stress} MPa<br>${hint}</span>`;
      }
      if (r.criticalNeck!==undefined)
        hint=`<span><strong>${t('临界颈长','Critical neck length')} ${pretty(r.criticalNeck)} μm</strong> · σ = ${s.stress} MPa<br>${hint}</span>`;
      if (model.thermal)
        hint=`<span><strong>${t('临界差应力','Critical differential stress')} ${pretty(r.criticalStress)} MPa</strong> · T = ${s.T} K<br>${hint}</span>`;
      else if (r.criticalStress!==undefined)
        hint=`<span><strong>${t('临界等效应力','Critical equivalent stress')} ${pretty(r.criticalStress)} MPa</strong> · d = ${s.d} μm<br>${hint}</span>`;
    }
    stats=stat(t('主导机制','Dominant mechanism'),compact ? keys[r.dominant].label : labels[r.dominant])+stat(s.mineral==='blueschist'?t('三项合计 · 仅比较','Sum · comparison only'):t('总应变率','Total strain rate'),scientific(r.total),'s⁻¹')+
      stat(t('主导机制占比','Dominant share'),(100*r.rates[r.dominant]/r.total).toFixed(1)+'%');
    stats+=`<div class="rates">${labels.map((name,i)=>`<div>${dot(keys[i].color,name)} <b>${scientific(r.rates[i])} s⁻¹</b></div>`).join('')}</div>`;
  } else if (tab==='grains') {
    const rows=s.rows||sample, f=fabric(rows,s.bins,s.sector);
    fig=distributions(s,f,t,compact);
    legend=dot('#38998e',t('颗粒数','Grain count'))+dot('#b45227',t('中位粒径 / 平均方向','Median size / mean direction'));
    hint=t('长轴取向以 180° 为周期，图中成对显示。','Axial orientations repeat every 180°.');
    stats=stat(t('平均粒径','Mean size'),pretty(f.mean),'μm')+stat('D₅₀',pretty(f.median),'μm')+stat(t('平均方向','Mean axis'),angleText(f.direction))+stat(t('集中度 R','Resultant R'),f.R.toFixed(3));
  } else if(tab==='vpsc'){
    const series=vpscData(s), r=series[s.active][s.step];
    fig=vpscFigure(series,s.active,s.step,t,compact);
    legend=series.map((data,i)=>dot(i?'#695ea7':'#08796e',vpscCase(data[0].length===7))).join('');
    hint=t('纵轴为模型应力，柱状图显示所选算例的相对活动。','Stress in model units. Bars show relative activity for the selected run.');
    stats=stat(t('等效应变','Strain')+' Evm',r[0])+stat(t('等效应力','Stress')+' Svm',r[1])+
      stat(t('累积应变','Accum. strain'),r[2])+stat(t('平均活跃系数目','Active systems'),r[3]);
  } else if(tab==='strength') {
    const result=envelope(s);
    fig=strengthFigure(s,result,t,compact);
    legend=dot('#08796e',t('地壳强度','Crust'))+dot('#695ea7',t('地幔强度','Mantle'))+dot('#b45227',t('地温','Geotherm'));
    hint=t('取摩擦强度与蠕变强度的较小值，深度间隔 1 km。','Minimum of frictional and creep strengths at 1 km intervals.');
    stats=stat(t('峰值强度','Peak strength'),pretty(result.peak.strength),'MPa')+stat(t('峰值深度','Peak depth'),result.peak.z,'km')+stat(t('地壳脆韧转换','Crustal BDT'),result.transition?.z??'—',result.transition?'km':'')+stat(t('积分强度','Integrated'),pretty(result.force),'TN/m');
  } else if(tab==='ebsd'){
    const set=s.data||demo;
    const rows=set.phases.get(s.phase);
    const points=rows.map(row=>pointAt(row,s.axis));
    fig=poleFigure(points,axes[s.axis],s.resolution,t);
    legend=dot('#329a91',t('低计数','Low count'))+dot('#c98239',t('高计数','High count'));
    hint=t('上半球等面积投影 · 晶体笛卡尔轴 · 未作对称扩展','Upper hemisphere · Cartesian crystal axis · No symmetry expansion');
    stats=stat(t('相编号','Phase'),s.phase)+stat(t('选中像素','Pixels'),rows.length)+stat(t('排除未标定点','Unindexed'),set.excluded)+stat(t('输入单位','Input unit'),set.unit);
  } else {
    const f=strain(s.gamma,s.shortening);
    fig=deformation(s,f,t,compact);
    legend=dot('#93a2a9',t('初始形状','Reference'))+dot('#38998e',t('变形网格','Deformed grid'))+dot('#b45227',t('应变椭圆','Strain ellipse'));
    hint=t('平面内面积守恒，图形自动等比例缩放。','Area is conserved. Both axes scale together.');
    stats=stat(t('长轴伸长比','Major stretch'),pretty(f.major))+stat(t('短轴伸长比','Minor stretch'),pretty(f.minor))+stat(t('轴比','Axis ratio'),pretty(f.ratio))+stat(t('长轴方位','Major axis'),angleText(f.angle));
  }
  $('legend').innerHTML=legend;
  $('hint').innerHTML=hint;
  $('chart').innerHTML=fig;
  $('stats').innerHTML=stats;
  if ($('expanded').open) {
    $('bigchart').innerHTML=fig;
    $('bigstats').textContent=tab==='map'
      ? `${mapSettings(s,creep(s))} · ε̇ = ${scientific(creep(s).at(s.d,s.stress).total)} s⁻¹`
      : hint;
  }
}

let playback;
function stop() {
  if(!playback) return;
  cancelAnimationFrame(playback.id);
  Object.assign(states.strain,playback.end);
  playback=null;
  $('play').innerHTML=icon('play',16)+t('播放变形','Play deformation');
}
function animate() {
  const s=states.strain;
  if(playback) {
    const {gamma,shortening}=s;
    stop();
    Object.assign(s,{gamma,shortening});
    draw();
    return;
  }
  if(!s.gamma && !s.shortening) return notify(t('请先设置剪切或缩短量。','Choose shear or shortening first.'));
  playback={end:{gamma:s.gamma,shortening:s.shortening}};
  $('play').innerHTML=icon('pause',16)+t('暂停','Pause');
  const start=performance.now();
  function frame(now) {
    const z=Math.min(1,Math.max(0,(now-start)/4000));
    if(z<1){
      s.gamma=+(playback.end.gamma*z).toFixed(2);
      s.shortening=Math.round(playback.end.shortening*z);
      playback.id=requestAnimationFrame(frame);
    } else stop();
    draw();
  }
  playback.id=requestAnimationFrame(frame);
}
let timer;
function notify(msg) {
  $('notice').textContent=msg;
  clearTimeout(timer);
  timer=setTimeout(()=>$('notice').textContent='',3400);
}
function probe(e) {
  const box=e.currentTarget.querySelector('#plot')?.getBoundingClientRect();
  if (!box) return;
  const x=(e.clientX-box.left)/box.width, y=(e.clientY-box.top)/box.height;
  if (x<0 || x>1 || y<0 || y>1) return;
  const s=selected();
  if(s.mineral==='an-di') s.T=Math.round(xTemp(4*x));
  else s.d=+pretty(10**((s.mineral==='blueschist'?5:4)*x));
  const {minLogStress:lower,maxLogStress:upper}=stressDomain(states.map.mineral);
  selected().stress=+pretty(10**(upper-(upper-lower)*y));
  draw();
}


function changeLanguage() {
    lang=t('en','zh');
    try {localStorage.setItem('xw-homepage-lang',lang);} catch { /* In-memory language still works. */ }
    page();
}
function bind() {
  $('reset').onclick=()=>{
    stop();
    if(tab==='map') {
      const {mineral}=states.map;
      states.map=maps[mineral]=newMap(mineral);
      if(states.map.run) history.replaceState(null,'',mapHash(states.map));
    } else states[tab]=structuredClone(defaults[tab]);
    page();
  };
  $('zoom').onclick=()=>{
    const modal=$('expanded');
    modal.innerHTML=`<div class="bar"><h2>${text.tool()} · ${text.badge()}</h2>${close()}</div>
      <div class="toolbar">${$('legend').innerHTML}</div>
      <div id="bigchart">${$('chart').innerHTML}</div><div id="bigstats"></div>`;
    $('bigchart').onclick=probe;
    $('dismiss').onclick=()=>modal.close();
    modal.showModal();
    draw();
  };
  for(const type of ['CSV','PNG','SVG']) $('save'+type).onclick=()=>{
    $('export').open=false;
    save(type).catch(()=>notify(t('导出失败，请尝试 SVG 格式。','Export failed. Try SVG.')));
  };
  const s=selected();
  for(const key of Object.keys(controls)) {
    if (!(key in s) || !$(key)) continue;
    const number=$(key), range=$('range-'+key);
    range.oninput=()=>{
      stop();
      s[key]=controls[key][4]==='log'?+pretty(10**Number(range.value)):Number(range.value);
      number.value=s[key];
      draw();
    };
    number.oninput=()=>{
      stop();
      if (number.validity.valid) s[key]=Number(number.value);
      draw();
    };
    number.onblur=()=>{
      if (!number.validity.valid) {
        notify(t('已恢复上次有效值。请输入范围内的有效数字。','Last valid value restored. Enter a valid number in range.'));
        number.value=s[key];
      }
    };
    number.onkeydown=e=>{if(e.key==='Enter') number.blur();};
  }
  if(tab==='map'){
    function loadPoint(point) {
      // Update settings and the probe only. Keep all user overlays.
      Object.assign(s,point);
      history.replaceState(null,'','#'+s.mineral);
      page();
      $('methods').open=true;
      $('chart').scrollIntoView({block:'center'});
    }
    if(s.mineral==='blueschist') for(const c of [350,450,550]) $('hf'+c).onclick=()=>loadPoint({T:c+273.15});
    if ($('literature')) $('literature').onclick=()=>loadPoint({
      'wet-olivine':{T:1673,P:1,COH:1000,d:10000,stress:.3,calibration:'HK03'},
      orthopyroxene:{T:1523,d:70,stress:7,contours:true,contourMode:'total'},
      'wet-orthopyroxene':{d:20,stress:80}
    }[s.mineral]);
    if (s.mineral==='calcite') for(const {id,point} of calciteExamples) $(id).onclick=()=>loadPoint(point);
    $('mineral').onchange=e=>{
      states.map=maps[e.target.value];
      history.replaceState(null,'',mapHash(states.map));
      page();
      $('mineral').focus({preventScroll:true});
    };
    for (const id of ['run','n','water','calibration','opxT','constraint','cpxP','opxV']) {
      if (!$(id)) continue;
      const key=({opxT:'T',cpxP:'P'})[id]||id;
      $(id).onchange=e=>{
        s[key]=typeof s[key]==='number'?Number(e.target.value):e.target.value;
        if(id==='run'){
          selectRun(s,mapRuns[s.run]);
          history.replaceState(null,'',mapHash(s));
        }
        const open=$('methods').open;
        page();
        $('methods').open=open;
        $(id).focus({preventScroll:true});
      };
    }
    $('chart').onclick=probe;
    if ($('contours')) $('contours').onchange=e=>{s.contours=e.target.checked; draw();};
    if ($('contourMode')) $('contourMode').onchange=e=>{
      s.contours=e.target.value!=='off';
      if (s.contours) s.contourMode=e.target.value;
      draw();
    };
  }
  if(tab==='grains') $('sector').onchange=e=>{s.sector=Number(e.target.value);draw();};
  if(tab==='strength') $('mode').onchange=e=>{s.mode=e.target.value;draw();};
  else if(tab==='vpsc') bindVpsc(s);
  else if(tab==='ebsd'){
    $('axis').onchange=e=>{s.axis=Number(e.target.value);draw();};
    $('phase').onchange=e=>{s.phase=Number(e.target.value);page();};
    if($('grainSave')) $('grainSave').onclick=()=>{
      const {grains,threshold,minPixels}=s.data;
      const data=grains.filter(r=>r[0]===s.phase).map(r=>[...r,threshold,minPixels].join(','));
      download(new Blob(['phase,pixels,area_um2,diameter_um,threshold_deg,min_pixels\n'+data.join('\n')],{type:'text/csv'}),'CSV');
    };
    $('load').onclick=importCtf;
  } else if(tab==='strain'){
    $('play').onclick=animate;
    for (const id of ['simple','pure']) $(id).onclick=()=>{
      stop();
      s.gamma=id==='simple'?1:0;
      s.shortening=id==='pure'?35:0;
      draw();
    };
  } else {
    $('load').onclick=importDialog;
    if ($('clear')) $('clear').onclick=()=>{s.rows=defaults[tab].rows;page();};
  }
}

function importDialog() {
  const map=tab==='map';
  const modal=$('import');
  const stressHeader=states.map.mineral==='calcite'?'EquivalentStress':'Stress';
  const thermal=map && states.map.mineral==='an-di', neck=map && states.map.mineral==='blueschist';
  const example=thermal?'Temperature_K,Stress\n1323,80\n1423,120\n1523,350':
    neck?'NeckLength,EquivalentStress\n2.1,200\n50,500\n1000,1500':map?'GrainSize,'+stressHeader+'\n5,2\n35,16\n180,9\n4000,75':'diameter_um,angle_deg\n'+sample.map(row=>row.join(',')).join('\n');
  const desc=map?(thermal?t('温度 1323–1523 K，','Temperature 1323–1523 K, '):neck?t('颈长 1–100000 μm，','Neck length 1–100000 μm, '):t('粒径 1–10000 μm，','Diameter 1–10000 μm, '))+controls.stress[0]()+` ${stressLimits().join('–')} MPa`:
    t('粒径 0.001–10⁶ μm，长轴角度 0–180°','Diameter 0.001–10⁶ μm, long-axis angle 0–180°');
  modal.innerHTML=`<div class="bar"><h2>${map?text.overlay():text.upload()}</h2>${close()}</div>
    <p>${desc}</p>
    ${muted(t('每行一组，两列用逗号或制表符分隔。可省略表头。','One pair per row, separated by a comma or tab. Header optional.'))}
    <input type="file" id="file" accept=".csv,.txt,.tsv" aria-label="${text.upload()}">
    <textarea id="pairs" spellcheck="false" aria-label="${desc}" placeholder="${example.split('\n').slice(0,4).join('\n')}"></textarea>
    <p id="error" role="alert"></p>
    <div class="bar">${action('example',t('填入模拟数据','Use synthetic data'))}${action('apply',t('应用数据','Apply data'),'upload','primary')}</div>`;
  $('dismiss').onclick=()=>modal.close();
  const tooMany=t('最多支持 ','Limit of ')+(map?5000:100000)+t(' 行数据、5 MB。',' rows and 5 MB.');
  $('file').onchange=async e=>{
    const file=e.target.files[0];
    if (!file) return;
    $('pairs').value='';
    if(file.size>5e6) return $('error').textContent=tooMany;
    $('apply').disabled=true;
    try {
      $('pairs').value=await file.text();
      $('error').textContent='';
    } catch { $('error').textContent=t('文件读取失败','Unable to read the file'); }
    finally { $('apply').disabled=false; }
  };
  $('example').onclick=()=>{$('pairs').value=example;$('error').textContent='';};
  $('apply').onclick=()=>{
    try {
      if ($('pairs').value.length>5e6) throw Error('many');
      const rows=readSamples($('pairs').value,tab,states.map.mineral);
      selected().rows=rows;
      selected().example=$('pairs').value.trim()===example;
      modal.close();
      page();
      notify(t('已载入 ','Loaded ')+rows.length+t(' 条记录',' rows'));
    } catch (err) {
      $('error').textContent=({
        header:map && states.map.mineral==='calcite'
          ? t('请核对应力类型，表头用 GrainSize,EquivalentStress（μm、MPa）。','Check the stress measure. Use GrainSize,EquivalentStress (μm, MPa).')
          : t('请使用示例中的表头，或仅保留两列数字。','Use the example header or two numeric columns only.'),
        empty:t('请选择文件或粘贴数据。','Select a file or paste data.'),
        many:tooMany
      })[err.message]||t('请检查第 '+err.message+' 行的数值和单位。','Check values and units on line '+err.message+'.');
    }
  };
  modal.showModal();
}


function csv(s) {
  if(tab==='vpsc') {
    const data=vpscData(s)[s.active];
    const head='Evm,Svm,STRAIN,AVACS,MODE1,MODE2,MODE3'+(data[0].length===9?',MODE4,MODE5':'');
    return [head,...data.map(r=>r.join(','))].join('\n');
  }
  if(tab==='strength'){
    const head='z_km,layer,T_C,lithostatic_MPa,friction_MPa,creep_MPa,yield_MPa,regime,friction_coeff,pore_ratio,log10_rate,moho_km,tm_C,base_km';
    return [head,...envelope(s).rows.map(r=>[...Object.values(r),s.mode,s.friction,s.pore,s.exponent,s.moho,s.tm,s.base].join(','))].join('\n');
  }
  if(tab==='ebsd'){
    const head='phase,phi1,Phi,phi2,unit,axis,x_equal_area,y_equal_area,source';
    return [head,...(s.data||demo).phases.get(s.phase).map(row=>[s.phase,...row.slice(0,3),'deg',axes[s.axis],...pointAt(row,s.axis),s.data?(s.data.example?'PyMTEX-example':'PyMTEX'):'synthetic'].join(','))].join('\n');
  }
  if(tab==='map'){
    const model=creep(s);
    const rates=model.laws.map(({id})=>id+'_s-1');
    const calcite=s.mineral==='calcite';
    const neck=s.mineral==='blueschist', fit=mapRuns[s.run];
    const lines=[['source','T_K','P_GPa',neck?'neck_length_um':'diameter_um','stress_MPa',...rates,neck?'comparison_sum_s-1':'total_s-1','dominant','mineral','water',
      'fH2O_MPa','dislocation_n','confinement_range_MPa','COH_H_per_1e6_Si','water_calibration','opx_constraint',
      neck?'critical_neck_um':'critical_diameter_um','flow_law_doi','stress_measure','assumed_Vdis_cm3_mol','XMgCO3','critical_stress_MPa',
      'fine_dislocation_s-1','coarse_dislocation_s-1','model_scope'].join(',')];
    const material=({'wet-diopside':'diopside',plagioclase:'anorthite','wet-an60':'plagioclase_An60','wet-olivine':'olivine',orthopyroxene:'orthoenstatite',
      'wet-clinopyroxene':'clinopyroxene','wet-orthopyroxene':'orthopyroxene'})[s.mineral]||s.mineral;
    const water=fit?.water || s.water || (s.mineral.startsWith('wet-')?'wet':['olivine','clinopyroxene','orthoenstatite'].includes(material)?'dry':'');
    const scope=fit?.di?fit.sample+'_T_sigma':neck?'T23_HF26_neck':fit?.pl?s.run+'_'+fit.pl+'volpct_Pl_An55.3_dPl':s.run?'PI-'+s.run+'_'+fit.en+'volpct_En':Object.hasOwn(diopside,s.mineral)?'DD05_BD08_reconstructed_p3':({'wet-an60':'synthetic_An60_0.3wt%_H2O_unverified_bounds','wet-orthopyroxene':'PT_extrapolation','wet-clinopyroxene':'independent_fits',
      calcite:'piecewise_Mg_calcite'})[s.mineral];
    const dislN=s.n??model.laws.find(l=>l.id==='dislocation')?.n;
    const doi=mapReferences(s).map(([doi])=>doi).join('|');
    function add(source,d,stress) {
      const r=model.at(d,stress);
      lines.push([source,model.thermal?d??s.T:s.T,model.pressure,model.thermal?'':d,stress,...r.rates,r.total,model.laws[r.dominant].id,
        material,water,model.fugacity,dislN,s.mineral==='clinopyroxene'?'300-430':fit?.pressures?.join('|')??'',s.COH,s.calibration,s.constraint,
        r.criticalNeck??r.criticalDiameter,doi,neck?'sigma=2tau':calcite?'equivalent':'differential',s.opxV,s.XMg,r.criticalStress,r.fineRate,r.coarseRate,scope].join(','));
    }
    add('probe',s.d,s.stress);
    for(const [d,sigma] of s.rows) add(s.example?'synthetic':'sample',d,sigma);
    const steps=Math.ceil(50*(model.maxLogStress-model.minLogStress));
    for(let j=0;j<=steps;j++) for(let i=0;i<=50*(model.maxLogSize??4);i++)
      add('grid',model.thermal?1323+i:10**(i/50),j===steps?stressLimits()[1]:10**(j/50+model.minLogStress));
    return lines.join('\n');
  }
  if(tab==='grains'){
    const rows=s.rows||sample, f=fabric(rows,s.bins,s.sector);
    const lines=['diameter_um,angle_deg,source,size_bins,sector_deg,mean_um,median_um,mean_axis_deg,R'];
    rows.forEach(([d,a])=>lines.push([d,a,s.rows&&!s.example?'imported':'synthetic',s.bins,s.sector,f.mean,f.median,f.direction,f.R].join(',')));
    return lines.join('\n');
  }
  const f=strain(s.gamma,s.shortening);
  return 'gamma,shortening_percent,Fxx,Fxy,Fyx,Fyy,major,minor,ratio,axis_deg\n'+
    [s.gamma,s.shortening,f.a,f.h,0,f.b,f.major,f.minor,f.ratio,f.angle].join(',');
}
function download(blob,format,name) {
  const a=document.createElement('a');
  a.href=URL.createObjectURL(blob);
  const s=states.map;
  const suffix=tab==='map'?[s.mineral,s.run&&(mapRuns[s.run].pl||mapRuns[s.run].di?s.run:'PI-'+s.run),s.mineral==='plagioclase'&&s.water,s.n&&'n'+s.n,s.calibration,s.COH&&'H'+s.COH,s.constraint,
    s.constraint&&(s.T-273)+'C',s.mineral==='wet-clinopyroxene'&&s.P*1000+'MPa',s.opxV&&'V'+s.opxV,s.XMg&&'X'+s.XMg]:[];
  a.download=['AIMER',tab,...suffix,name].filter(Boolean).join('-')+'.'+format.toLowerCase();
  a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),60000);
}
function mapSettings(s,model) {
  const calcite=s.mineral==='calcite';
  const settings=[s.T+' K'];
  if (mapRuns[s.run]?.pl) settings.push('An55.3 · P '+mapRuns[s.run].pressures.join('/')+' MPa');
  else if (s.mineral==='wet-albite') settings.push('Ab₁₀₀ · 0.2 wt% H₂O');
  else if (s.mineral==='wet-an60') settings.push('An₆₀ · 0.3 wt% H₂O');
  else if (s.mineral==='clinopyroxene') settings.push('300–430 MPa');
  else if(model.pressure!=null) settings.push(model.pressure+' GPa');
  if(s.opxV) settings.push('fH₂O ≈ 100 GPa',t('外推，假设 V','Extrapolated, assumed V')+' = '+s.opxV+' cm³/mol');
  else if(model.fugacity) settings.push('fH₂O = '+model.fugacity+' MPa');
  if(s.n) settings.push('n = '+s.n);
  if(s.COH) settings.push(s.COH+' H/10⁶ Si');
  if(s.constraint) settings.push(constraints()[s.constraint]);
  if(calcite) settings.push('X(MgCO₃) = '+s.XMg,t('分段点 30 / 200 μm','Switches at 30 / 200 μm'));
  if(!model.thermal) settings.push((s.mineral==='blueschist'?'L':'d')+' = '+s.d+' μm');
  settings.push((calcite?'σeq':s.mineral==='blueschist'?'σ = 2τ':'σ')+' = '+s.stress+' MPa');
  return settings.join(' · ');
}
async function save(type) {
  const s=selected();
  if(type==='CSV') return download(new Blob([csv(s)],{type:'text/csv;charset=utf-8'}),type);
  const model=tab==='map'?creep(s):null;
  const svg=model ? new DOMParser().parseFromString(mechanism(s,model,t,false,mapBadge(s)), 'image/svg+xml').documentElement : $('chart').firstElementChild.cloneNode(true);
  const w=Number(svg.getAttribute('width')),h=Number(svg.getAttribute('height'));
  const v=tab==='strength'?`${s.mode} · μ=${s.friction} · λ=${s.pore} · log ε̇=${s.exponent} · ${s.moho}/${s.base} km · ${s.tm} °C`:
    tab==='vpsc'?`${vpscPath(s.path)} · ${vpscCase(vpscData(s)[s.active][0].length===7)} · ${t('步','Step ')}${s.step} · Svm (${t('模型单位','model units')})`:
    tab==='ebsd'?`Phase ${s.phase} · ${axes[s.axis]} · n = ${(s.data||demo).phases.get(s.phase).length} · ${s.resolution} × ${s.resolution}`:
    tab==='map'?mapSettings(s,model):
    tab==='grains'?`n = ${(s.rows||sample).length}    Δθ = ${s.sector}°`:
    `γ = ${s.gamma}    ${t('垂直缩短','Y shortening')} = ${s.shortening}%`;
  const legend=[...$('legend').children].map((e,i)=>`<rect x="15" y="${h+68+21*i}" width="11" height="11" fill="${e.firstElementChild.style.background}"/><text x="34" y="${h+78+21*i}">${e.textContent}</text>`).join('');
  const sources=tab==='map' ? mapReferences(s) : [];
  const note=tab==='map' ? [
    s.contours && (s.contourMode==='total' ? t('虚线 · 总应变率 (s⁻¹)','Dashed lines · total rate (s⁻¹)') :
      t('虚线 · 主导机制应变率 (s⁻¹)','Dashed lines · dominant rate (s⁻¹)')),
    ...sources.map(([doi,author])=>sources.length===1?author+' · '+doi:doi)
  ].filter(Boolean).join(' · '):'';
  const header=`<text x="14" y="23" font-weight="600" font-size="16">${text.tool()} · ${text.badge()}</text><text x="14" y="44">${v}</text>`;
  const H=h+95+$('legend').childElementCount*21;
  const outer=`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${H}" viewBox="0 0 ${w} ${H}" font-family="Arial, sans-serif" font-size="13" fill="#163340"><rect width="100%" height="100%" fill="white"/>${header}<g transform="translate(0 54)">${new XMLSerializer().serializeToString(svg)}</g>${legend}<text x="14" y="${H-12}">${note}</text></svg>`;
  return saveFigure(outer,type);
}
async function saveFigure(outer,type) {
  const blob=new Blob([outer],{type:'image/svg+xml;charset=utf-8'});
  if(type==='SVG')return download(blob,type);
  const img=new Image();
  img.src=URL.createObjectURL(blob);
  try {
    await img.decode();
    const canvas=document.createElement('canvas');
    canvas.width=img.naturalWidth*3; canvas.height=img.naturalHeight*3;
    canvas.getContext('2d').drawImage(img,0,0,canvas.width,canvas.height);
    download(await new Promise(resolve=>canvas.toBlob(resolve)),type);
  } finally {URL.revokeObjectURL(img.src);}
}

document.addEventListener('click',e=>{
  if(e.target.closest('a[href="#methods"]')) $('methods').open=true;
  if($('export') && !e.target.closest('#export')) $('export').open=false;
});
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&$('export')) $('export').open=false;});
for(const modal of document.querySelectorAll('dialog'))modal.addEventListener('close',()=>modal.replaceChildren());
function navigate() {
  const hash=currentRoute(),shared=hash.startsWith('flow-law?');
  const section=['isto','ji-review','flow-catalog','sly'].includes(hash);
  const piezo=hash.startsWith('piezometer?');
  const [route,query]=hash.split('?');
  const id=piezo?'piezometer':shared||section?'flow-law':mineralRoute(route)?route:hash;
  const fit=mineralRoute(id) && mapRuns[new URLSearchParams(query).get('run')];
  const switchRun=fit?.map===id && maps[id].run!==fit.run;
  const switchTool=tabs.includes(id)||mineralRoute(id);
  if (mineralRoute(id) && (tab!=='map' || states.map!==maps[id] || switchRun)) {
    stop();
    states.map=maps[id];
    if(switchRun) selectRun(states.map,fit);
    tab='map';
    page();
  } else if(tabs.includes(id)) {
    if(shared && !restoreComparison(hash.slice('flow-law?'.length)))
      notify(t('对比链接无效，已保留当前选择。','Invalid comparison link. Current selection retained.'));
    if(piezo) selectPiezometer(new URLSearchParams(hash.slice('piezometer?'.length)).get('method'));
    if(tab!==id||shared||piezo){stop();tab=id;page();}
  } else if (id==='methods' && $('methods')) {
    $('methods').open=true;
    $('methods').scrollIntoView();
  } else if (!id && tab!=='map') {
    stop();tab='map';
    page();
  }
  if(section) {
    if(hash==='ji-review') $('ji-review').open=true;
    $(hash).scrollIntoView();
  } else if(switchTool && $('lab').getBoundingClientRect().top<0) $('lab').scrollIntoView();
}
window.addEventListener('hashchange',navigate);
screenSize.addEventListener('change',()=>{if(tab==='flow-law')resizeComparison();else if(tab!=='piezometer'&&!isGriggsLab())draw();});
if(!initialHash.startsWith('flow-law?') && !initialHash.startsWith('piezometer?')) page();
navigate();
