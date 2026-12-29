import {creep, fabric, strain, laws, readSamples} from './models.mjs';
import {mechanism, distributions, deformation, pretty, scientific, names, palette, strengthFigure, poleFigure} from './figures.mjs';
import {runs} from './olivine.mjs';
import {vpscFigure} from './figures.mjs';
import {envelope, pole, readEuler, readRun} from './research.mjs';

const $ = id => document.getElementById(id);
const defaults = {
  map: {T:1223, P:1.5, d:200, stress:10, contours:true, rows:[]},
  grains: {bins:14, sector:10, rows:null},
  strain: {gamma:1, shortening:0, grid:10},
  strength: {moho:35, base:130, tm:600, friction:.6, pore:.4, exponent:-15, mode:'normal'},
  ebsd: {data:null, phase:1, axis:2, resolution:72},
  vpsc: {path:0, active:0, step:25, film:0, custom:null},
  griggs: {}
};
const tabs = Object.keys(defaults);
const states = structuredClone(defaults);
const selected = () => states[tab];
const screenSize = matchMedia('(max-width: 600px)');
let tab = tabs.includes(location.hash.slice(1)) ? location.hash.slice(1) : 'map';
let lang = 'zh';
try {
  const saved = localStorage.getItem('xw-homepage-lang');
  if (saved === 'zh' || saved === 'en') lang=saved;
} catch { /* Storage may be disabled. */ }
const t = (zh,en) => lang === 'zh' ? zh : en;
const text = {
  title: () => t('岩石变形实验室','Rock Deformation Lab'),
  tool: () => toolsList()[tab],
  badge: () => ({
    map:t('干橄榄石','Dry olivine'),
    grains:selected().rows && !selected().example ? t('导入数据','Imported') : t('模拟数据','Synthetic data'),
    strain:t('平面应变','Plane strain'), strength:t('分层模型','Two layers'),
    vpsc:selected().path===2?t('导入数据','Imported'):t('橄榄石','Olivine'),
    ebsd:selected().data?.version?'PyMTEX':selected().data?t('原始角度','Raw angles'):t('模拟数据','Synthetic data'),
  })[tab],
  method: () => t('计算方法','Methods'), resources: () => t('相关资源','Resources'),
  zoom: () => t('放大图表','Expand figure'), save: () => t('导出','Export'),
  close: () => t('关闭','Close'), reset: () => t('重置','Reset'),
  overlay: () => t('叠加实验数据','Overlay samples'),
  upload: () => t('导入数据','Import data'),
};
function toolsList(){
  return {
    map:t('变形机制图','Mechanism map'),strain:t('有限应变模拟','Finite strain'),
    grains:t('粒径与取向统计','Grain size and fabric'),ebsd:t('EBSD 取向投影','EBSD pole projection'),
    vpsc:t('VPSC8 多晶模拟','VPSC8 simulation'),
    strength:t('岩石圈强度剖面','Lithospheric strength'),griggs:t('Griggs 实验','Griggs lab')
  };
}
const topics = () => [
  ['map',t('岩石流变','Rheology'),['map','strain']],
  ['strength',t('岩石圈强度','Strength'),['strength']],
  ['grains',t('显微构造与 EBSD','Microstructures & EBSD'),['ebsd','grains']],
  ['vpsc',t('VPSC 模拟','VPSC'),['vpsc']],
  ['griggs',t('Griggs 实验','Griggs lab'),['griggs']]
];
const paths = {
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
  P:[() => t('压力','Pressure'),'GPa',0,6,.1],
  d:[() => t('晶粒直径','Grain diameter'),'μm',1,10000,'log'],
  stress:[() => t('差应力','Differential stress'),'MPa',.1,100,'log'],
  bins:[() => t('粒径分组数','Size bins'),'',4,32,1],
  gamma:[() => t('简单剪切应变 γ','Shear strain γ'),'',-3,3,.01],
  shortening:[() => t('垂直缩短率','Vertical shortening'),'%',0,60,1],
  grid:[() => t('网格分区','Grid divisions'),'',4,20,1]
};
function field(key) {
  const [name, unit, min, max, step] = controls[key], log=step==='log';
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

function settings() {
  const s = selected();
  const sub = (txt) => `<h3>${txt}</h3>`;
  const importBtn = action('load',tab==='map'?text.overlay():text.upload(),'upload','outline wide');
  if(tab==='strength') return `<label for="mode">${t('断层类型','Fault regime')}</label>
    <select id="mode"><option value="normal">${t('正断层 · 伸展','Normal · extension')}</option><option value="reverse" ${s.mode==='reverse'?'selected':''}>${t('逆断层 · 挤压','Reverse · compression')}</option></select>`+
    ['moho','base','tm','exponent','friction','pore'].map(field).join('');
  if(tab==='vpsc') return vpscSettings(s);
  if(tab==='ebsd') return ebsdSettings(s,importBtn);
  const remove = s.rows?.length ? `<div class="loaded">${s.rows.length} ${t('个数据点','observations')}${action('clear',t('移除','Remove'))}</div>`:'';
  if (tab==='map') return field('T')+field('P')+sub(t('探测点','Probe point'))+field('d')+field('stress')+importBtn+remove;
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

function ebsdSettings(s,importBtn) {
  const info=s.data||demo;
  const grains=info.grains?.filter(r=>r[0]===s.phase)||[];
  return `<div class="sample"><strong>${info.version?'PyMTEX '+info.version+(info.example?t(' · 示例',' · Example'):''):text.badge()}</strong>
    ${muted('CTF · ANG · CSV / TSV')}${importBtn}
    ${grains.length?`<p>${grains.length} ${t('个重构晶粒','reconstructed grains')}</p>
      ${muted(t('平均等效直径 ','Mean diameter ')+pretty(grains.reduce((sum,r)=>sum+r[3],0)/grains.length)+' μm')}
      ${action('grainSave',t('导出晶粒表','Grain table')+' · CSV','export','outline wide')}`:''}</div>
    <div><label for="phase">${t('矿物相编号','Phase ID')}</label>
    <select id="phase">${[...info.phases.keys()].map(n=>`<option value="${n}" ${n===s.phase?'selected':''}>${n}</option>`).join('')}</select></div>
    <div><label for="axis">${t('晶体坐标轴','Crystal axis')}</label>
    <select id="axis">${axes.map((a,i)=>`<option value="${i}" ${i===s.axis?'selected':''}>${a}</option>`).join('')}</select></div>
    ${field('resolution')}${muted(t('默认用 PyMTEX 读取取向并重构晶粒。首次导入需联网加载 Python 组件。','PyMTEX reads orientations and reconstructs grains. First import downloads the Python runtime.'))}`;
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

function importEuler() {
  const modal=$('import');
  modal.innerHTML=`<div class="bar"><h2>${t('导入 EBSD 数据','Import EBSD data')}</h2>${close()}</div>
    <p>${t('选择 CTF、ANG 扫描或欧拉角表格。','Choose a CTF or ANG scan, or an Euler table.')}</p>
    ${muted(t('表格列名为 phi1、Phi、phi2，可另加 phase 列。最多 15 万个已标定点、25 MB。','Tables require phi1, Phi, phi2 and optional phase. Up to 150,000 indexed points and 25 MB.'))}
    <input type="file" id="file" accept=".csv,.tsv,.txt,.ang,.ctf" aria-label="EBSD">
    ${action('scan',t('试用双晶粒 CTF 示例','Try a two-grain CTF example'),'play')}
    <label for="engine">${t('处理方式','Engine')}</label>
    <select id="engine"><option value="python">PyMTEX · mtex 1.0.0</option><option value="raw">${t('原始角度快速预览','Quick preview · raw angles')}</option></select>
    <div id="grainOptions">
      <label class="toggle"><input type="checkbox" checked id="rebuild">${t('重构晶粒（仅 CTF / ANG）','Reconstruct grains (CTF / ANG only)')}</label>
      <div class="criteria">
        <label>${t('晶界阈值 (°)','Threshold (°)')}<input type="number" required min="1" max="60" id="threshold" value="10"></label>
        <label>${t('最少像素','Min. pixels')}<input type="number" required min="1" max="1000" id="minPixels" value="5"></label>
      </div>
    </div>
    <label for="unit">${t('表格角度单位（CTF、ANG 自动识别）','Table units (automatic for CTF and ANG)')}</label>
    <select id="unit"><option value="deg">${t('度','Degrees')}</option><option value="rad">${t('弧度','Radians')}</option></select>
    <p id="progress" role="status"></p><p id="error" role="alert"></p>
    <div class="bar">${action('template',t('下载示例 CSV','Sample CSV'))}${action('apply',t('导入并投影','Project'),'upload','primary')}</div>`;
  $('engine').onchange=()=>$('grainOptions').hidden=$('engine').value!=='python';
  $('template').onclick=()=>download(new Blob(['phi1,Phi,phi2,phase\n'+demo.phases.get(1).map(r=>r.join(',')+',1').join('\n')],{type:'text/csv'}),'CSV');
  $('dismiss').onclick=()=>modal.close();
  $('scan').onclick=()=>{
    const transfer=new DataTransfer();
    transfer.items.add(exampleScan());
    $('file').files=transfer.files;
    $('engine').value='python';
    $('grainOptions').hidden=false;
    $('rebuild').checked=true;
    $('threshold').value=10;
    $('minPixels').value=5;
    $('apply').click();
  };
  $('apply').onclick=async()=>{
    const file=$('file').files[0],unit=$('unit').value;
    const button=$('apply'),error=$('error'),progress=$('progress');
    if(!file) return error.textContent=t('请选择文件。','Choose a file.');
    if(file.size>25e6) return error.textContent=t('文件大于 25 MB。','File exceeds 25 MB.');
    const usePy=$('engine').value==='python';
    const kind=file.name.toLowerCase().split('.').pop();
    const scan=['ang','ctf'].includes(kind);
    const rebuild=usePy&&scan&&$('rebuild').checked;
    if(rebuild && (!$('threshold').reportValidity()||!$('minPixels').reportValidity())) return;
    const threshold=rebuild?+$('threshold').value:0,minPixels=+$('minPixels').value||1;
    error.textContent='';
    const exampleButton=$('scan');
    button.disabled=exampleButton.disabled=true;
    try {
      const source=await file.text();
      if(!button.isConnected||!modal.open)return;
      let data;
      if(usePy) {
        let content=source, excluded=0;
        if(!scan){
          const table=readEuler(source,unit);
          excluded=table.excluded;
          content=JSON.stringify([...table.phases].flatMap(([phase,rows])=>rows.map(r=>[phase,...r])));
        }
        progress.textContent=t('正在启动本地 PyMTEX，首次需下载约 32 MB…','Starting local PyMTEX. First load is about 32 MB…');
        data=await runPyMTEX({kind,content,unit,threshold,minPixels},modal,progress);
        data.excluded+=excluded;
        data.phases=new Map();
        for(const [phase,...row] of data.rows) {
          if(!data.phases.has(phase))data.phases.set(phase,[]);
          data.phases.get(phase).push(row);
        }
        delete data.rows;
        Object.assign(data,{threshold,minPixels,example:file.name==='AIMER-demo.ctf'});
      } else data=readEuler(source,unit);
      if(!button.isConnected||!modal.open)return;
      states.ebsd.data=data;
      states.ebsd.phase=data.phases.keys().next().value;
      modal.close();
      page();
    } catch(e) {
      progress.textContent='';
      error.textContent={
        empty:t('没有可用的标定点。','No indexed points.'),
        many:t('已标定点超过 15 万，请先截取子区。','More than 150,000 indexed points. Select a smaller region.'),
        header:t('未识别欧拉角列，请对照示例 CSV 检查。','Unknown Euler columns. Check the sample CSV.')
      }[e.message]||(/^\d+$/.test(e.message)?t('请检查文件行号 ','Check file line ')+e.message:
        t('PyMTEX 未完成。请检查网络和文件头，或选择原始角度预览。','PyMTEX failed. Check the connection and file header or select raw preview. ')+e.message);
    } finally {button.disabled=exampleButton.disabled=false;}
  };
  modal.showModal();
}

function additionalMethods(id) {
  if (id==='ebsd') return `
    <p><a href="https://github.com/mtex-toolbox/pymtex" target="_blank" rel="noopener"><u>PyMTEX</u></a> · Python mtex 1.0.0 · Pyodide 0.28.3</p>
    <p>${t('支持标准 Channel 5 CTF（度）、带标准注释头的 EDAX ANG（弧度）和从 MTEX 等工具导出的 Bunge ZXZ 欧拉角表格。数值相编号从 1 起，0 代表未标定。ANG 中 CI 为负的点也被排除。单相表格可省略 phase 列。','Supports standard Channel 5 CTF (degrees), EDAX ANG with a standard comment header (radians) and Bunge ZXZ tables exported from tools such as MTEX. Numeric phase IDs start at 1. Phase 0 and negative ANG confidence indices are excluded. Single-phase tables may omit the phase column.')}</p>
    <p>${t('使用被动旋转 g 将样品坐标变到晶体坐标。g 的各行分别是晶体笛卡尔基轴在样品系的分量。将所选轴翻转至上半球后作等面积投影。每个网格按像素计数，对数着色。空白表示无点。','The passive matrix g maps sample to crystal coordinates. Its rows give Cartesian crystal axes in sample coordinates. Fold the selected axis to the upper hemisphere and project it onto an equal-area disk. Color encodes log pixel count per bin. Empty bins are blank.')}</p>
    <p class="math">(X, Y) = (x, y) / √(1 + z)</p>
    <p>${t('请先核对采集坐标系和欧拉角约定。PyMTEX 按格式应用默认参考系校正，使用 calcGrains 按相与取向差重构，按晶粒边界面积计算等效圆直径。快速预览只读原始角度。极图未按对称性扩展。晶体笛卡尔轴不一定等于晶格轴。计数图不代表归一化极密度或 ODF。','Check acquisition axes and Euler conventions first. PyMTEX uses its default vendor corrections and calcGrains for reconstruction. Equivalent diameters follow from the grain polygon area. Raw preview skips correction and reconstruction. No symmetry expansion is applied to the plot. Cartesian axes need not coincide with lattice axes. Counts are neither normalized pole densities nor an ODF.')}</p>`;
  return `
    <p>${t('教学模型。地表 15 °C、岩石圈底 1350 °C，地温按莫霍面分段线性插值。地壳与地幔密度取 2800 和 3300 kg/m³，重力加速度取 9.81 m/s²。垂直应力等于上覆岩层重量。','Illustrative model. The geotherm is linear in each layer from 15 °C at the surface through the Moho temperature to 1350 °C at the base. Densities are 2800 and 3300 kg/m³. Vertical stress is lithostatic with g = 9.81 m/s².')}</p>
    <p class="math">K = (√(1 + μ²) + μ)² · σ′ᵥ = (1 − λ) ρ̄gz</p>
    <p>${t('采用无黏聚力、最优取向断层的摩擦准则。伸展强度为 (1 − 1/K)σ′ᵥ，挤压强度为 (K − 1)σ′ᵥ。μ 为摩擦系数，λ 为孔隙流体压力与岩压之比。','Cohesionless, optimally oriented faults give (1 − 1/K)σ′ᵥ in extension and (K − 1)σ′ᵥ in compression. μ is friction and λ the pore pressure fraction of lithostatic pressure.')}</p>
    <p class="math">σ = [ ε̇ exp(Q / RT) / A ]¹⁄ⁿ</p>
    <p>${t('应力单位 MPa，T 用 K。地壳采用石英位错蠕变示例（Hirth 等，2001），取固定水逸度 100 MPa，合并后 A = 10⁻⁹·²，n = 4，Q = 135 kJ/mol。地幔采用机制图中的干橄榄石位错蠕变，P 取岩压。','Stress in MPa, T in K. Illustrative quartz dislocation creep (Hirth et al., 2001) assumes fixed water fugacity of 100 MPa, giving effective A = 10⁻⁹·², n = 4 and Q = 135 kJ/mol. The mantle uses dry olivine dislocation creep from the mechanism map with lithostatic P.')}</p>
    <p>${t('每千米取摩擦和蠕变强度的较小值。莫霍面上下分别取值，分段梯形积分。地壳脆韧转换深度取蠕变首次控制强度处，无交点显示横线。未计入应变软化、矿物混合或局部热异常。','Take the lower strength at 1 km spacing and integrate by trapezoids separately across each layer. Crustal BDT is the first creep-limited depth, or a dash when absent. No strain softening, mineral mixing or local thermal anomalies.')}</p>`;
}

function griggs() {
  const base='../products/hthp-3d-suite/';
  return `<section class="tools">
    <article><img src="../products/griggs-data-reduction/preview.png" alt="Griggs">
      <div><h2>${t('Griggs 力学数据处理','Griggs data reduction')}</h2>
      <p>${t('导入 CUGW 5 GPa 改良型流变仪的 Excel 数据，识别接触点、校正装置柔度、对比多组应力与应变曲线。','Load CUGW 5 GPa Excel runs, fit contact points, correct for apparatus compliance and compare stress–strain curves.')}</p>
      <a class="primary" href="../Griggs_CUGW_blank.html" target="_blank" rel="noopener">${t('打开数据处理工具','Open data studio')}</a></div></article>
    <article><div class="assembly">${['axial_compression','simple_shear'].map((v,i)=>`<figure><img src="${base}griggs_${v}.gif" alt=""><figcaption>${i?t('简单剪切','Simple shear'):t('轴向压缩','Axial compression')}</figcaption></figure>`).join('')}</div>
      <div><h2>${t('5 GPa 流变仪三维组装','5 GPa Griggs assembly')}</h2>
      <p>${t('对比轴向压缩和简单剪切组装，检查样品位置、热电偶走向和装置剖面。','Compare compression and shear assemblies, inspect sample position and trace the thermocouple through the cutaway.')}</p>
      <a class="primary" href="${base}cugw_5_gpa_griggs_3d.html" target="_blank" rel="noopener">${t('打开三维模型','Open 3D model')}</a></div></article>
    </section><details class="info" id="methods"><summary>${icon('book')}${t('实验数据与模型','Data and models')}${icon('down')}</summary><div class="prose">${t('数据处理工具面向 CUGW 5 GPa 的 .xlsx 和 .xlsm 记录。先核对通道、样品尺寸和加载模式，再拟合接触点。三维模型用于理解装置几何关系。','Use CUGW 5 GPa .xlsx or .xlsm files. Verify channels, specimen dimensions and loading mode before fitting contact. The 3D model illustrates assembly geometry.')}</div></details>`;
}

function page() {
  stop();
  document.documentElement.lang=t('zh-CN','en');
  document.title='AIMER · '+text.title();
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
      <div class="eyebrow"><i></i>AIMER &nbsp; / &nbsp; GEOSCIENCE</div>
      <h1>${text.title()}</h1>
      <p>${t('探索矿物尺度的显微构造与岩石的宏观流变行为。','Explore how grain-scale fabrics relate to the flow of rocks.')}</p>
    </div></div>
    <div class="tabbar" id="lab"><div class="wrap">
      ${topics().map(([id,name,ids])=>`<a href="#${ids[0]}" data-tab="${ids[0]}" ${ids.includes(tab)?'aria-current="page"':''}>${icon(id,20)}${name}</a>`).join('')}
    </div></div>
    <div class="wrap body">
      ${tab==='griggs'?griggs():`<div class="workspace">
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
            <div class="toolbar"><div id="legend"></div>${tab==='map'?`<label class="toggle"><input type="checkbox" id="contours" ${selected().contours?'checked':''}>${t('等值线','Contours')}</label>`:''}</div>
            <div id="chart"></div><div id="hint"></div>
          </div>
          <div id="stats"></div>
        </section>
      </div>
      <details id="methods" class="info"><summary>${icon('book',20)}${text.method()}${icon('down',18)}</summary>
        <div class="prose">${methods()}</div>
      </details>`}
      ${tab==='vpsc'?vpscGallery(selected()):''}
      <section id="resources"><h2>${text.resources()}</h2>${resources()}</section>
    </div>`;
  document.querySelector('footer').innerHTML=`<div class="wrap"><a href="../" target="_top">AIMER &nbsp; / &nbsp; Xiong Wang</a><span>${icon('lock',15)}${t('导入的数据仅在本机处理','Imported data stays on this device')}</span></div>`;
  $('language').onclick=changeLanguage;
  if(tab!=='griggs') { bind(); draw(); }
}

function toolSwitcher() {
  const ids=topics().find(([, ,group])=>group.includes(tab))[2];
  return ids.length>1?`<div class="switcher">${ids.map(id=>`<a href="#${id}" data-tab="${id}" ${tab===id?'aria-current="page"':''}>${toolsList()[id]}</a>`).join('')}</div>`:'';
}


function methods() {
  if(tab==='vpsc') return vpscMethods();
  if(tab==='strength'||tab==='ebsd')return additionalMethods(tab);
  if (tab==='map') return `
    <p>${t('干橄榄石幂律。逐点计算三种机制的应变率，颜色表示应变率最大的机制。探测点总应变率按三项相加估算，虚线标出主导机制的等应变率（10⁻¹⁸ 至 10⁻⁹ s⁻¹）。','Dry olivine power laws. Each field shows the fastest mechanism. The probe sums all three rates. Dashed contours show only the fastest rate, from 10⁻¹⁸ to 10⁻⁹ s⁻¹.')}</p>
    <p class="math">ε̇ᵢ = Aᵢ σⁿ d⁻ᵖ exp[−1000 (E + PV) / (RT)]</p>
    <table><thead><tr><th>${t('机制','Mechanism')}</th><th>A</th><th>n</th><th>p</th><th>E</th><th>V</th></tr></thead>
    <tbody>${laws.map(({n,p,E,V},i)=>`<tr><td>${names(t)[i]}</td><td>${['10⁷·⁶','10⁴·⁸','1.1 × 10⁵'][i]}</td><td>${n}</td><td>${p}</td><td>${E}</td><td>${V}</td></tr>`).join('')}</tbody></table>
    <p>σ (MPa) · d (μm) · T (K) · P (GPa) · E (kJ/mol) · V (cm³/mol) · R = 8.314 J/(mol·K) · A (MPa⁻ⁿ μmᵖ s⁻¹)</p>
    <p>${t('参数沿用 AIMER 干橄榄石脚本（脚本标注 Warren & Hansen, 2023）。原扩散项中的常数压力 1.5 GPa 在此改为所选压力。默认条件为 1223 K、1.5 GPa。控件范围用于探索，定量应用前请核对原始流动律、单位及标定范围。','Parameters follow the AIMER dry olivine script, attributed there to Warren & Hansen (2023). Diffusion uses the selected pressure in place of the original fixed 1.5 GPa. Defaults are 1223 K and 1.5 GPa. Controls allow exploration beyond calibration limits. Verify original laws and units before quantitative use.')}</p>`;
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
    ['map','Griggs_CUGW_blank.html',t('Griggs 实验数据处理','Griggs data reduction'),t('应力、应变与实验曲线','Stress, strain and experimental curves')],
    ['grains','products/vpsc-amphibole/FiveModes_evolution_PPT.gif',t('角闪石组构演化','Hornblende fabric evolution'),t('五种变形模式下的 VPSC8 模拟','VPSC8 simulations of five strain paths')],
    ['strain','products/hthp-3d-suite/cugw_5_gpa_griggs_3d.html',t('高温高压实验装置','High-pressure apparatus'),t('5 GPa Griggs 流变仪三维模型','3D model of a 5 GPa Griggs apparatus')]
  ];
  return `<div class="links">${links.map(([id,url,title,desc])=>`<a href="../${url}" target="_blank" rel="noopener">${icon(id,21)}<div>${title}${muted(desc)}</div>${icon('external',16)}</a>`).join('')}</div>`;
}
function stat(name,value,unit='') {
  return `<div><span>${name}</span><strong>${value} <small>${unit}</small></strong></div>`;
}
const angleText = a => a===null?'—':pretty(a)+'°';
function draw() {
  const s=selected(), compact=screenSize.matches;
  for(const key of Object.keys(controls)) if (key in s) sync(key);
  let fig, legend, hint, stats;
  if (tab==='map') {
    const model=creep(s), r=model.at(s.d,s.stress), labels=names(t);
    fig=mechanism(s,model,t,compact);
    legend=labels.map((l,i)=>dot(palette[i],l)).join('')+(s.rows.length?dot('#b73b34',s.example?t('模拟数据','Synthetic'):t('实验点','Samples')):'');
    hint=icon('point',15)+t('点击图内任意位置调整探测点','Click the map to move the probe');
    stats=stat(t('主导机制','Dominant mechanism'),labels[r.dominant])+stat(t('总应变率','Total strain rate'),scientific(r.total),'s⁻¹')+
      stat(t('主导机制占比','Dominant share'),(100*r.rates[r.dominant]/r.total).toFixed(1)+'%');
    stats+=`<div class="rates">${labels.map((name,i)=>`<div>${dot(palette[i],name)} <b>${scientific(r.rates[i])} s⁻¹</b></div>`).join('')}</div>`;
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
      ? `d = ${s.d} μm · σ = ${s.stress} MPa · ε̇ = ${scientific(creep(s).at(s.d,s.stress).total)} s⁻¹`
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
  selected().d=+pretty(10**(4*x));
  selected().stress=+pretty(10**(2-3*y));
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
    states[tab]=structuredClone(defaults[tab]);
    page();
  };
  $('zoom').onclick=()=>{
    const modal=$('expanded');
    modal.innerHTML=`<div class="bar"><h2>${text.tool()}</h2>${close()}</div>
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
    if (!(key in s)) continue;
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
    $('chart').onclick=probe;
    $('contours').onchange=e=>{s.contours=e.target.checked; draw();};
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
    $('load').onclick=importEuler;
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
  const example=map?'GrainSize,Stress\n5,2\n35,16\n180,9\n4000,75':'diameter_um,angle_deg\n'+sample.map(row=>row.join(',')).join('\n');
  const desc=map?t('粒径 1–10000 μm，差应力 0.1–100 MPa','Diameter 1–10000 μm, stress 0.1–100 MPa'):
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
      const rows=readSamples($('pairs').value,tab);
      selected().rows=rows;
      selected().example=$('pairs').value.trim()===example;
      modal.close();
      page();
      notify(t('已载入 ','Loaded ')+rows.length+t(' 条记录',' rows'));
    } catch (err) {
      $('error').textContent=({
        header:t('请使用示例中的表头，或仅保留两列数字。','Use the example header or two numeric columns only.'),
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
    return [head,...(s.data||demo).phases.get(s.phase).map(row=>[s.phase,...row.slice(0,3),'deg',axes[s.axis],...pointAt(row,s.axis),s.data?.version?'PyMTEX':s.data?'raw':'synthetic'].join(','))].join('\n');
  }
  if(tab==='map'){
    const model=creep(s);
    const lines=['source,T_K,P_GPa,diameter_um,stress_MPa,diffusion_s-1,gbs_s-1,dislocation_s-1,total_s-1,dominant'];
    function add(source,d,stress) {
      const r=model.at(d,stress);
      lines.push([source,s.T,s.P,d,stress,...r.rates,r.total,laws[r.dominant].id].join(','));
    }
    add('probe',s.d,s.stress);
    for(const [d,sigma] of s.rows) add(s.example?'synthetic':'sample',d,sigma);
    for(let j=0;j<=150;j++) for(let i=0;i<=200;i++) add('grid',10**(i/50),10**(j/50-1));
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
function download(blob,format) {
  const a=document.createElement('a');
  a.href=URL.createObjectURL(blob);
  a.download='AIMER-'+tab+'.'+format.toLowerCase();
  a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),60000);
}
async function save(type) {
  const s=selected();
  if(type==='CSV') return download(new Blob([csv(s)],{type:'text/csv;charset=utf-8'}),type);
  const svg=$('chart').firstElementChild.cloneNode(true);
  const w=svg.width.baseVal.value,h=svg.height.baseVal.value;
  const v=tab==='strength'?`${s.mode} · μ=${s.friction} · λ=${s.pore} · log ε̇=${s.exponent} · ${s.moho}/${s.base} km · ${s.tm} °C`:
    tab==='vpsc'?`${vpscPath(s.path)} · ${vpscCase(vpscData(s)[s.active][0].length===7)} · ${t('步','Step ')}${s.step} · Svm (${t('模型单位','model units')})`:
    tab==='ebsd'?`Phase ${s.phase} · ${axes[s.axis]} · n = ${(s.data||demo).phases.get(s.phase).length} · ${s.resolution} × ${s.resolution}`:
    tab==='map'?`T = ${s.T} K    P = ${s.P} GPa    d = ${s.d} μm    σ = ${s.stress} MPa`:
    tab==='grains'?`n = ${(s.rows||sample).length}    Δθ = ${s.sector}°`:
    `γ = ${s.gamma}    ${t('垂直缩短','Y shortening')} = ${s.shortening}%`;
  const legend=[...$('legend').children].map((e,i)=>`<rect x="15" y="${h+68+21*i}" width="11" height="11" fill="${e.firstElementChild.style.background}"/><text x="34" y="${h+78+21*i}">${e.textContent}</text>`).join('');
  const note=tab==='map' && s.contours?t('虚线 · 主导机制应变率 (s⁻¹)','Dashed lines · dominant rate (s⁻¹)'):'';
  const header=`<text x="14" y="23" font-weight="600" font-size="16">${text.tool()} · ${text.badge()}</text><text x="14" y="44">${v}</text>`;
  const H=h+95+$('legend').childElementCount*21;
  const outer=`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${H}" viewBox="0 0 ${w} ${H}" font-family="Arial, sans-serif" font-size="13" fill="#163340"><rect width="100%" height="100%" fill="white"/>${header}<g transform="translate(0 54)">${new XMLSerializer().serializeToString(svg)}</g>${legend}<text x="14" y="${H-12}">${note}</text></svg>`;
  const blob=new Blob([outer],{type:'image/svg+xml;charset=utf-8'});
  if(type==='SVG')return download(blob,type);
  const img=new Image();
  img.src=URL.createObjectURL(blob);
  try {
    await img.decode();
    const canvas=document.createElement('canvas');
    canvas.width=w*3; canvas.height=H*3;
    canvas.getContext('2d').drawImage(img,0,0,w*3,H*3);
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
  const id=location.hash.slice(1);
  if(tabs.includes(id)) {
    if(tab!==id){stop();tab=id;page();}
  } else if (id==='methods' && $('methods')) {
    $('methods').open=true;
    $('methods').scrollIntoView();
  } else if (!id && tab!=='map') {
    stop();tab='map';
    page();
  }
}
window.addEventListener('hashchange',navigate);
screenSize.addEventListener('change',()=>{if(tab!=='griggs')draw();});
page();
navigate();
