import {reviewRows,names,resolvedStatus} from './flow-review.mjs?v=flow3';
import {byKey,materials} from './flow-laws.mjs?v=review7';
import {quartzRuns} from './flow-samples.mjs?v=review7';
import {sources,reading,referenceRIS} from './sources.mjs?v=review7';
import {csv,colors,marker,scientific,termUnits,escapeText as esc} from './flow-plot.mjs?v=review7';

const $=id=>document.getElementById(id);
const doiLink=(doi,text=doi)=>'<a href="https://doi.org/'+esc(doi)+'" target="_blank" rel="noopener">'+esc(text)+' ↗</a>';
const extraLink=(url,title)=>'<a href="'+esc(url)+'" target="_blank" rel="noopener">'+esc(title)+' ↗</a>';
const batch=reviewRows.filter(o=>o.locator);
const resolved=batch.filter(o=>resolvedStatus.has(o.status));
const auditFilters={
  all:[['全部','All'],()=>true],
  quartz:[['石英','Quartz'],o=>o.name==='石英'&&o.table===2],
  batch:[['本轮全部','Follow-up'],o=>!!o.locator],
  resolved:[['查到完整参数','Complete equation'],o=>resolvedStatus.has(o.status)],
  remaining:[['本轮待核','Incomplete'],o=>o.locator&&!resolvedStatus.has(o.status)]
};
const source=id=>sources[id]??reading[id];
const status={
  checked:['原文三项相符','Three coefficients match'],
  revised:['原式与综述有差异','Original differs'],
  derived:['按原式换算','Derived from original'],
  alternate:['另有原始出处','Alternate primary source'],
  special:['原式已核 · 剪切','Verified shear law'],
  limited:['原文信息不全','Partial evidence'],
  parallel:['仅有相关资料','Indirect evidence'],
  synthesis:['二次汇编待溯源','Synthesis to trace'],
  caution:['公式或单位待厘清','Model or units unresolved'],
  primary:['已核对原始文献','Primary source checked'], partial:['已核对 n 和 Q','n and Q checked'],
  compilation:['已核对所引汇编','Compilation checked'], related:['关联拟合','Related fit'],
  conflict:['原文内部不一致','Inconsistent source data'],pending:['未取得所引稿件','Cited work unavailable'],
  modified:['综述修正','Review adjustment'],duplicate:['重复','Duplicate']
};
const water={'干':'Dry','湿':'Wet','未标注':'Unspecified'};
const groups={'Pl-Cpx复合岩':'Pl–Cpx rocks','长英质复合岩':'Felsic rocks','下地壳复合岩':'Lower crust','上地幔复合岩':'Upper mantle',
  '斜长石':'Plagioclase','辉石':'Pyroxene','石榴石':'Garnet',...names};
const studies=[
  ['Ai26','石英与金云母','Quartz and phlogopite','800 °C、1 GPa 下的一般剪切。整体强度随金云母比例和连通性变化。','General shear at 800 °C and 1 GPa. Strength varies with the fraction and connectivity of phlogopite.'],
  ['G24','细粒石英','Fine quartz','比较阿肯色燧石的加水、原样及干燥实验，讨论晶界迁移与滑移。','Comparison of water-added, as-is and dried Arkansas novaculite. Grain boundary migration and sliding accommodate strain.'],
  ['Po24','水的空间分布','Water distribution','Tana 石英岩在 900 °C、1 GPa 下的加水量为 0–0.5 wt%。加水超过 0.2 wt% 后，强度变化不再单调。','At 900 °C and 1 GPa, adding more than 0.2 wt% water to Tana quartzite produced both weakening and strengthening.'],
  ['St24','变形中的水含量','Water during deformation','在 0.6–2 GPa 下用 FTIR 比较晶内和晶界附近的水含量。','FTIR measurements at 0.6–2 GPa distinguish water in grains from water near grain boundaries.'],
  ['G22','恒载与温度阶跃','Constant load and temperature steps','Tana 石英岩添加 0.1 wt% 水。式 4 取 n = 2、Q = 110 kJ/mol、r = 1。','Tana quartzite with 0.1 wt% added water. Eq. 4 uses n = 2, Q = 110 kJ/mol and r = 1.'],
  ['Ne21','围压效应','Pressure dependence','在 900 °C、0.6–2 GPa 下，含水石英岩流动应力随围压升高而降低。','At 900 °C and 0.6–2 GPa the flow stress of hydrous quartzite decreased with confinement.']
];
const series=[
  ['Tana','added','Tana · 加水','Tana · added water'],
  ['Tana','as-is','Tana · 原样','Tana · as-is'],
  ['Novaculite','added','燧石 · 加水','Novaculite · added water'],
  ['Novaculite','as-is','燧石 · 原样','Novaculite · as-is'],
  ['Novaculite','dry','燧石 · 干燥','Novaculite · dried']
];
const symbol=o=>series.findIndex(([rock,w])=>rock===o.material&&w===o.water);
const temps=[900,850,800,750];
const opt=(k,v)=>`<option value="${esc(k)}">${esc(v)}</option>`;
const fitSummary=(law,t)=>{
  const terms=[t(...materials[law.material]),'n = '+law.n,(law.enthalpy?'H':'Q')+' = '+law.E+' kJ/mol',
    'A = '+scientific(Math.log10(law.A),5)+' '+termUnits(law)];
  if(law.r) terms.push((law.water?'Cₒₕ':'fH₂O')+' · r = '+law.r);
  if(law.V!=null) terms.push('V = '+law.V+' cm³/mol');
  return terms.join(' · ');
};
export function evidence(t,icon) {
  return `<section class="panel evidence" id="isto">
    <div class="panel-title"><h2>${t('奥尔良大学 · 石英变形实验','Orléans · Quartz deformation')}</h2>
      <div class="actions"><button class="outline" id="isto-fit">${t('对比流动律','Compare fits')} ↑</button>
      <button class="outline" id="isto-svg">SVG</button><button class="outline" id="isto-csv">${icon('export',15)} CSV</button></div></div>
    <div class="isto-grid"><div>
      <div class="flow-row"><label for="isto-temp">${t('实验温度','Temperature')}</label>
        <select id="isto-temp">${temps.map(c=>opt(c,c+' °C')).join('')}</select><b>1 GPa</b><span id="isto-count" class="badge"></span></div>
      <div id="isto-plot"></div><div id="isto-key"></div>
    </div><div class="study-list">
      <h3>${t('同一围压下，水和粒径如何影响强度？','How do water and grain size affect strength?')}</h3>
      <p>${t('同一应变率下，越靠左的样品所需差应力越低。选择图例可隐藏一组，悬停查看实验编号和读数。','At the same strain rate, points farther left require less differential stress. Toggle a group below the plot or hover for run details.')}</p>
      <p>${t('粗粒 Tana 石英岩约 200 μm，细粒燧石初始二维平均粒径 3.8 μm。加水组添加 0.1 wt% H₂O。原样和 300 °C 干燥组分列。','Coarse Tana quartzite is ~200 μm. The initial 2D mean for fine novaculite is 3.8 μm. Water-added runs use 0.1 wt% H₂O. As-is and 300 °C dried samples are distinct.')}</p>
      <p>${doiLink(sources.G22.doi,'Ghosh et al. (2022)')} · <a target="_blank" rel="noopener" href="https://hdl.handle.net/10037/27586">${t('接收稿表 2a、2b','Manuscript, Tables 2a–b')} ↗</a><br>
        ${doiLink(reading.G24.doi,'Ghosh et al. (2024)')} · <a target="_blank" rel="noopener" href="https://hdl.handle.net/10037/36586">${t('接收稿表 1','Manuscript, Table 1')} ↗</a> · ${doiLink(reading.G24c.doi,t('勘误','Corrigendum'))}</p>
      <p class="notice">${t('66 个台阶读数中，2024 年的 30 个已按接收稿表 1 核对，排除了两个峰值和空值。勘误与原文的关联已确认，尚未取得勘误正文。这 30 个点仅供对照，不参与拟合。','Of 66 steps, 30 match Table 1 of the 2024 accepted manuscript, excluding two peaks and blanks. The correction targets this paper. Its text remains unavailable. These 30 observations are excluded from fitting.')}</p>
      <p>${extraLink('https://insu.hal.science/insu-04649827v1',t('勘误题录','Correction record'))} · ${doiLink('10.5281/zenodo.10800930',t('原始 EBSD 数据','Raw EBSD data'))}</p>
      <details><summary>${t('实验文献','Experimental studies')} · ${studies.length} ${icon('down',15)}</summary>
      ${studies.map(([id,a,b,c,d])=>`<article><b>${t(a,b)}</b> · ${doiLink(source(id).doi,source(id).author)}<p>${t(c,d)}</p></article>`).join('')}
      <button id="isto-ris" class="flow-link">${t('导出文献及勘误','Studies and correction')} · RIS</button></details>
    </div></div>
  </section>
  <details class="info evidence" id="ji-review"><summary>${icon('book')}${t('嵇少丞等（2021）· 原始文献对照','Ji et al. (2021) · Source comparison')} <span class="badge">${reviewRows.length}</span>${icon('down')}</summary>
    <div class="review-info"><p>${doiLink(reading.Ji21.doi,t(reading.Ji21.title,'Ji, Li & Xu (2021)'))} · ${t('地质学报 95(1) · 表 2、表 3','Acta Geologica Sinica 95(1) · Tables 2 and 3')}</p>
    <p>${t('表 2 有 91 行矿物参数，表 3 有 36 行岩石参数。这里保留综述原值，仅供查阅。点击“查看公式”可核对计算库实际采用的参数与单位。','91 mineral and 36 rock records. The transcription below is read-only. Open a linked fit to check the coefficients and units used in calculations.')}</p>
    <p>${t('本轮逐行查找了 '+batch.length+' 条。'+resolved.length+' 条找到完整公式或三项参数，其中包括由原式换算、另有出处和仅适用剪切的记录。其余 '+(batch.length-resolved.length)+' 条仍缺证据。间接资料只作对照。Q、H 默认用 kJ/mol，A 默认用 MPa⁻ⁿ s⁻¹。','Follow-up on '+batch.length+' rows. Complete expressions or coefficients were located for '+resolved.length+', including conversions, alternate sources and a shear-only law. Evidence remains incomplete for '+(batch.length-resolved.length)+'. Indirect sources are for comparison only.')}</p>
    <div class="audit-filters">${Object.entries(auditFilters).map(([k,[label,filter]])=>'<button class="outline" data-audit="'+k+'" aria-pressed="'+(k==='all')+'">'+t(...label)+' · '+reviewRows.filter(filter).length+'</button>').join('')}</div></div>
    <div class="review-controls">
    <input type="search" id="ji-query" aria-label="${t('检索综述','Search review')}" placeholder="${t('矿物、岩石、作者、DOI','Material, author or DOI')}">
    <select id="ji-table" aria-label="${t('综述原表','Review table')}">${opt('',t('全部材料','All materials'))}${opt(2,t('表 2 · 矿物','Table 2 · Minerals'))}${opt(3,t('表 3 · 岩石','Table 3 · Rocks'))}</select>
    <select id="ji-status" aria-label="${t('核对状态','Review status')}">${opt('',t('全部状态','All statuses'))}${Object.entries(status).map(([k,v])=>opt(k,t(...v))).join('')}</select>
    <span id="ji-count" class="badge"></span><button class="outline" id="ji-csv">${icon('export',15)} CSV</button><button class="outline" id="ji-ris">${t('综述','Review')} · RIS</button></div>
    <div class="review-scroll" tabindex="0"><table><thead><tr>
    <th>${t('原表位置','Location')}</th><th>${t('材料与条件','Material')}</th><th>n</th><th>Q<br>kJ/mol</th><th>A<br>MPa⁻ⁿ s⁻¹</th><th>${t('综述所引文献','Cited work')}</th><th>${t('核对结果与计算库参数','Review notes and catalogue values')}</th></tr></thead>
    <tbody id="ji-rows"></tbody></table></div></details>`;
}

export function quartzSVG(points,temp,t,compact=false,poster=false) {
  const w=compact?354:630,h=compact?298:328,left=60,right=w-20,top=poster?56:16,bottom=h-48;
  const X=v=>left+(right-left)*Math.log10(v/15)/Math.log10(500/15);
  const Y=v=>bottom-(bottom-top)*(Math.log10(v)+8.3)/3.3;
  const text=(x,y,s,align='middle')=>`<text x="${x}" y="${y}" text-anchor="${align}">${esc(s)}</text>`;
  let body='';
  if(poster) body+=text(left,24,t('奥尔良大学 · 石英变形实验','Orléans · Quartz deformation')+'    '+temp+' °C     1 GPa','start');
  for(const v of [20,50,100,200,400]) body+=`<path d="M${X(v)} ${top}V${bottom}" stroke="#dce6e8"/>`+text(X(v),bottom+20,v);
  for(const [v,label] of [[1e-8,'10⁻⁸'],[1e-7,'10⁻⁷'],[1e-6,'10⁻⁶'],[1e-5,'10⁻⁵']])
    body+=`<path d="M${left} ${Y(v)}H${right}" stroke="#dce6e8"/>`+text(left-7,Y(v)+5,label,'end');
  body+=`<path d="M${left} ${top}V${bottom}H${right}" fill="none" stroke="#6e8e98"/>`+
    text((left+right)/2,h-6,t('差应力','Differential stress')+' σ (MPa)')+
    `<g transform="translate(16 ${(top+bottom)/2}) rotate(-90)">${text(0,0,t('应变率','Strain rate')+' (s⁻¹)')}</g>`;
  for(const o of points) {
    const i=symbol(o);
    body+='<g><title>'+esc(o.run+' · '+o.stress+' MPa · '+scientific(Math.log10(o.rate))+' s⁻¹')+'</title>'+marker(X(o.stress),Y(o.rate),colors[i],i,5)+'</g>';
  }
  let height=h;
  if(poster) {
    series.forEach(([, ,a,b],i)=>{
      if(!points.some(o=>symbol(o)===i))return;
      height+=22;
      body+=marker(left,height-5,colors[i],i,5)+text(left+14,height,t(a,b),'start');
    });
    height+=28;
    for(const ref of ['G22','G24']) if(points.some(o=>o.ref===ref)) {
      body+=text(left,height,source(ref).author+'   '+source(ref).doi,'start');
      height+=20;
      if(ref==='G24') {
        body+=text(left,height,t('接收稿数据，勘误内容待核实','Accepted manuscript. Correction unverified')+'   '+reading.G24c.doi,'start');
        height+=20;
      }
    }
  }
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${height}" role="img" aria-label="${t('石英实验应力与应变率','Measured stress and strain rate for quartz')}" fill="#204352" font-family="Arial,sans-serif" font-size="13"><rect width="100%" height="100%" fill="white"/>${body}</svg>`;
}

export function reviewCSV(rows) {
  return csv([['table_row','page','figure_number','material_zh','material_en','water_as_labelled','mineral_code_or_rock_group','group_or_composition',
    'review_n','review_Q_kJ_mol','review_A_MPa^-n_s^-1','cited_by_review','bibliographic_links','status','related_law_id',
    'catalogue_material','catalogue_n','catalogue_Q_kJ_mol','catalogue_H_kJ_mol','catalogue_A','catalogue_A_units',
    'catalogue_r','catalogue_water_variable','catalogue_V_cm3_mol','catalogue_doi','catalogue_url','audit_locator','additional_evidence_url','followup_status','status_zh','status_en','notes_zh','notes_en','review_doi','use_review_values_for_calculation'],
    ...rows.map(o=>{
      const l=byKey.get(o.law);
      return [o.id,o.page,o.serial,o.name,names[o.name],water[o.water],o.label,o.group,o.n,o.Q,o.A,o.author,o.citations.join(' | '),o.status,o.law,
        l?materials[l.material][1]:null,l?.n,l?.enthalpy?null:l?.E,l?.enthalpy?l.E:null,l?.A,l?termUnits(l):null,
        l?.r,l?.r?l.water||'fH2O_MPa':null,l?.V,l?.refs.map(id=>sources[id].doi).filter(Boolean).join(' | '),
        l?.refs.map(id=>sources[id].url).filter(Boolean).join(' | '),o.locator,o.evidenceURL,
        o.locator?(resolvedStatus.has(o.status)?'equation located':'incomplete'):null,...status[o.status],
        o.notes?.[0],o.notes?.[1],reading.Ji21.doi,false];
    })]);
}
export function quartzCSV(rows) {
  return csv([['run','sample','water_treatment','T_K','P_GPa','stress_MPa','rate_s^-1','doi','table','correction_doi','version'],
    ...rows.map(o=>[o.run,o.material,o.water==='added'?'0.1 wt% added':o.water,o.T,o.P,o.stress,o.rate,source(o.ref).doi,
      o.ref==='G22'?(['OR86','OR89','OR90'].includes(o.run)?'2a':'2b'):'1',
      o.ref==='G24'?reading.G24c.doi:null,o.ref==='G24'?'accepted manuscript, correction unverified':'accepted manuscript'])]);
}

export function mountEvidence(t,download,compare) {
  const save=(content,type,name)=>download(new Blob([content],{type:({CSV:'text/csv;charset=utf-8',SVG:'image/svg+xml',RIS:'application/x-research-info-systems'})[type]}),type,name);
  const temp=()=>+$('isto-temp').value;
  const hidden=new Set();
  const active=()=>quartzRuns.filter(o=>o.T===temp()+273.15&&!hidden.has(symbol(o)));
  function plot() {
    const rows=active();
    $('isto-count').textContent=rows.length+' '+t('点','points');
    $('isto-plot').innerHTML=quartzSVG(rows,temp(),t,$('isto-plot').clientWidth<500);
    for(const el of $('isto-key').children){
      const i=+el.dataset.group;
      el.hidden=!quartzRuns.some(o=>symbol(o)===i&&o.T===temp()+273.15);
      el.setAttribute('aria-pressed',!hidden.has(i));
      el.disabled=!hidden.has(i)&&rows.every(o=>symbol(o)===i);
    }
  }
  $('isto-key').innerHTML=series.map(([, ,a,b],i)=>`<button data-group="${i}"><svg width="16" height="16" aria-hidden="true">${marker(8,8,colors[i],i,5)}</svg>${t(a,b)}</button>`).join('');
  $('isto-key').onclick=e=>{
    const btn=e.target.closest('button');
    if(!btn)return;
    const i=+btn.dataset.group;
    if(hidden.has(i))hidden.delete(i);else hidden.add(i);
    plot();
  };
  $('isto-temp').onchange=()=>{hidden.clear();plot();};
  $('isto-fit').onclick=()=>compare(temp()+273.15);
  $('isto-csv').onclick=()=>save(quartzCSV(active()),'CSV','ISTO-'+temp()+'C');
  $('isto-svg').onclick=()=>save(quartzSVG(active(),temp(),t,false,true),'SVG','ISTO-'+temp()+'C');
  $('isto-ris').onclick=()=>save(referenceRIS([...studies.map(r=>r[0]),'G24c']),'RIS','ISTO');
  plot();
  let rows=[];
  let audit='all';
  for(const btn of $('ji-review').querySelectorAll('[data-audit]')) btn.onclick=()=>{
    audit=btn.dataset.audit;
    for(const el of btn.parentElement.children) el.setAttribute('aria-pressed',String(el===btn));
    for(const key of ['query','table','status']) $('ji-'+key).value='';
    refresh();
  };
  function refresh() {
    const query=$('ji-query').value.toLowerCase().trim().split(/\s+/);
    rows=reviewRows.filter(o=>auditFilters[audit][1](o)&&(!$('ji-table').value||o.table===+$('ji-table').value)&&
      (!$('ji-status').value||o.status===$('ji-status').value)&&
      query.every(w=>[o.id,o.name,names[o.name],o.water,water[o.water],o.label,o.group,groups[o.group],o.author,o.locator,o.evidenceURL,...o.citations,...(o.notes||[])].join(' ').toLowerCase().includes(w)));
    $('ji-count').textContent=rows.length+' / '+reviewRows.length;
    $('ji-csv').disabled=!rows.length;
    $('ji-rows').innerHTML=rows.map(o=>{
      const law=byKey.get(o.law);
      const code=o.table===2?o.label:t(o.label,groups[o.label]);
      const where=t('表 ','Table ')+o.table+' · p. '+o.page;
      return `<tr><td><b>${o.id}</b><small>${where}</small><small>${o.serial?t('组内序号 ','No. ')+o.serial:'—'}</small></td>
      <td><strong>${t(o.name,names[o.name])}</strong><small>${esc(code)} · ${t(o.water,water[o.water])}</small>${o.table===3&&o.group?'<small>'+esc(o.group)+'</small>':''}</td>
      <td>${o.n}</td><td>${o.Q}</td><td>${scientific(Math.log10(o.A),5)}</td>
      <td>${esc(o.author)}${o.citations.map(c=>'<small>'+(c.startsWith('10.')?doiLink(c):esc(c))+'</small>').join('')}</td>
      <td><strong class="${resolvedStatus.has(o.status)?'audit-found':''}">${t(...status[o.status])}</strong> ${law?`<button class="flow-link" data-detail="${o.law}">${o.locator&&!resolvedStatus.has(o.status)?t('相关公式','Related fit'):t('查看公式','View fit')} ↗</button>
      <small class="fit-summary">${esc(fitSummary(law,t))}</small>`:''}
      ${o.locator?'<small class="audit-source">'+(o.evidenceURL?extraLink(o.evidenceURL,o.locator):esc(o.locator))+'</small>':''}
      ${o.notes?'<small>'+esc(t(...o.notes))+'</small>':''}</td></tr>`;
    }).join('')||`<tr><td colspan="7">${t('无匹配记录','No matches')}</td></tr>`;
    $('ji-rows').closest('.review-scroll').scrollTop=0;
  }
  for(const k of ['query','table','status'])$('ji-'+k).oninput=refresh;
  $('ji-review').ontoggle=()=>{if($('ji-review').open)refresh();};
  $('ji-csv').onclick=()=>save(reviewCSV(rows),'CSV','Ji-2021');
  $('ji-ris').onclick=()=>save(referenceRIS(['Ji21']),'RIS','Ji-2021');
  return plot;
}
