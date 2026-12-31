import {mountXRD} from './piezo-diffraction.mjs?v=review8';
import {grainTables,grainStatistic} from './piezo-grains.mjs?v=review7';
import {catalog, families, minerals, evaluate} from './piezometers.mjs?v=review8';
import {references} from './piezo-references.mjs?v=review7';
import {audit,evidenceTypes} from './piezo-audit.mjs?v=review8';
import {referenceURL, referenceRIS} from './sources.mjs?v=review7';
import {escapeText as esc} from './flow-plot.mjs?v=review7';

const all = {family:'', mineral:'', query:'', evidence:'', numeric:false};
const grainInputs=new Map();
const state = {...all, selected:catalog[0].id, inputs:new Map()};
export function selectPiezometer(id) {
  const entry=catalog.find(e=>e.id===id);
  if(!entry) return false;
  Object.assign(state,all,{family:entry.family,selected:id});
  return true;
}
const cite = id => references[id];
const count = catalog.filter(entry=>entry.model).length;
const total = Object.keys(references).length;
const clean = value => value.normalize('NFKD').replace(/\p{M}/gu,'').toLowerCase();
const index = new Map(catalog.map(e=>[e.id,clean([
  ...e.name, ...e.note, audit[e.id].location, ...evidenceTypes[audit[e.id].level], ...e.output, ...families[e.family], ...e.phases.flatMap(key=>minerals[key]),
  ...e.refs.flatMap(id=>[cite(id).title, cite(id).author, cite(id).doi, ...cite(id).authors])
].join(' '))]));

export function piezoBanner(t) {
  return `<h1>${t('岩石应力计','Rock piezometers')}</h1>
    <p class="pz-intro">${t(`${catalog.length} 个方法与标定条目　·　${count} 个可计算　·　${total} 篇参考文献`,
      `${catalog.length} methods and calibrations　·　${count} calculators　·　${total} references`)}</p>`;
}

const format = (x,n=4) => x===0?'0':Math.abs(x)<0.001 || Math.abs(x)>=1e5
  ? x.toExponential(n-1).replace(/\.?0+e/,'e').replace('e+','e')
  : String(+x.toPrecision(n));
const label = (f,tr) => tr(f.label)+(f.unit?' ('+f.unit+')':'');
function limits(model) {
  const ranges=[];
  if(model?.inputRange) ranges.push(model.inputRange.join('–')+' '+model.fields[0].unit);
  if(model?.stressRange) ranges.push(model.stressRange.join('–')+' MPa');
  return ranges.join(' · ');
}
function status(e,t) {
  if(e.stage) return t(...e.stage);
  if(e.model?.requiresReference) return t('参照换算','Reference scaling');
  if(e.id==='twin-tensor'||e.id==='hr-ebsd') return t('张量换算','Tensor conversion');
  if(e.id==='taylor') return t('通用模型','General model');
  if(e.id==='sg-custom') return t('跨矿物估算','Extrapolation');
  return e.model?t('可计算','Calculator'):t('文献','Literature');
}
function trace(entry,tr) {
  const a=audit[entry.id], ref=cite(a.source);
  return {level:tr(evidenceTypes[a.level]), author:ref.author, doi:ref.doi,
    location:[a.location,a.detail&&tr(a.detail)].filter(Boolean).join(' · '),
    link:a.link||referenceURL(ref)};
}

const wallNote=['Johnson 等（2026）图 7 的间距为用 W1025、W1051 两个样品换算的等效值，非实测亚晶截距。取 b = 0.51 nm，μ = 42 GPa。仅在原数据范围内显示，反算应力仅作对照，勿与主结果平均。',
  'Johnson et al. (2026) Fig. 7 uses inferred spacings anchored to W1025 and W1051, not measured intercepts. Use b = 0.51 nm and μ = 42 GPa. In-range comparison only. Do not average with the primary result.'];

export function catalogCSV(entries,t) {
  const tr = pair=>t(...pair);
  const headers = t(['分类','矿物或材料','方法','类型','估算量','输入及单位','关系式','已收录的标定范围','测量要求与限制','来源','DOI','核对依据','核对文献','核对文献 DOI','位置及说明','核对链接','条目 ID'],
    ['Family','Mineral or material','Method','Type','Quantity','Inputs and units','Relation','Recorded calibration bounds','Protocol and limitations','Sources','DOI','Evidence','Checked source','Checked DOI','Location and notes','Source link','Entry ID']);
  const rows = entries.map(e=>{
    const a=trace(e,tr);
    return [tr(families[e.family]), e.phases.map(k=>tr(minerals[k])).join(' / '),tr(e.name),status(e,t),
    (e.model?.outputs??[e.output]).map((pair,i)=>tr(pair)+(e.model?.units?' ('+e.model.units[i]+')':'')).join(' / '),e.model?.fields.map(f=>label(f,tr)).join(' / '),
    e.model?.wall?e.model.formula+'   /   '+e.model.wall.equation:e.model?.formula,limits(e.model),
    tr(e.note)+(e.model?.wall?' '+tr(wallNote):''),e.refs.map(k=>cite(k).author).join(' | '),
    e.refs.map(k=>cite(k).doi).join(' | '),a.level,a.author,a.doi,a.location,a.link,e.id];
  });
  return '\uFEFF'+[headers,...rows].map(row=>row.map(v=>'"'+(v??'').replaceAll('"','""')+'"').join(',')).join('\r\n');
}

// Vary only the first input. Both axes are logarithmic. A plotting window is not a fit interval.
function curve(model, values, tr, t) {
  const input=values[0], f=model.fields[0];
  const [lo,hi]=model.domain;
  const x0=Math.log10(Math.min(lo,input)), x1=Math.log10(Math.max(hi,input));
  const samples=Array.from({length:81},(_,i)=>{
    const x=x0+(x1-x0)*i/80;
    return [x,Math.log10(model.calculate(10**x,...values.slice(1)))];
  });
  const ys=samples.map(p=>p[1]);
  const y0=Math.min(...ys), y1=Math.max(...ys);
  if(!Number.isFinite(y1-y0) || y1===y0) return '';
  const X=x=>58+(x-x0)/(x1-x0)*284, Y=y=>137-(y-y0)/(y1-y0)*106;
  const px=X(Math.log10(input)), py=Y(Math.log10(model.calculate(...values)));
  const path=samples.map(([x,y])=>X(x).toFixed(2)+','+Y(y).toFixed(2)).join(' ');
  const title=label(f,tr);
  return `<figure class="pz-plot"><svg role="img" aria-label="${esc(title)} · MPa" viewBox="0 0 372 174">
    <text x="58" y="15">MPa</text><text x="342" y="15" text-anchor="end">${t('双对数坐标','Log–log axes')}</text>
    ${[0,.5,1].map(i=>{
      const x=x0+i*(x1-x0), y=y0+i*(y1-y0);
      return `<path d="M${X(x)} 31v106 M58 ${Y(y)}h284" stroke="#dce7e9"/>
        <text x="${X(x)}" y="158" text-anchor="middle">${format(10**x,3)}</text>
        <text x="51" y="${Y(y)+4}" text-anchor="end">${format(10**y,3)}</text>`;
    }).join('')}
    <path d="M58 ${py} H${px} V137" fill="none" stroke="#c87739" stroke-dasharray="4 3"/>
    <polyline points="${path}" fill="none" stroke="#08786e" stroke-width="2.6"/>
    <circle cx="${px}" cy="${py}" r="5.5" fill="#ce6d23" stroke="white" stroke-width="2"/>
  </svg><figcaption>${esc(title)}</figcaption></figure>`;
}

function methods(t,icon) {
  return `<details class="info" id="methods"><summary>${icon('book',20)}${t('文献范围与计算方法','Scope and calculations')}${icon('down')}</summary>
    <div class="prose">
      <p>${t('本目录汇集截至 2026 年 12 月检索到的岩石变形与古应力研究，通过 Crossref、OpenAlex、OpenAIRE 和 Semantic Scholar 检索，追溯期刊原文、摘要、补充材料及参考文献。条目包括实验标定、自然样品应用和相关反演方法，仍可能有遗漏。','This catalog covers rock deformation and paleostress studies located through December 2026 using Crossref, OpenAlex, OpenAIRE, Semantic Scholar, articles, supplements and cited references. It includes experimental calibrations, natural applications and related inversions. Coverage is incomplete.')}</p>
      <p>${t('同一矿物、测量方案和应力定义下，优先采用可核实的修订标定。保留不同阈值、步长和统计量的分支。会议摘要、预印本单独标注。部分反演仅提供限定条件下的计算或后处理。参数与单位待核的条目仅列文献。','Verified revisions take precedence for the same mineral, protocol and stress measure. Different thresholds, step sizes and statistics have separate entries. Abstracts and preprints are labeled. Some inversions are limited to specific cases or post-processing. Entries with unverified parameters or units are listed for reference.')}</p>
      <p>${t('应力与压力以 MPa 显示，埋深用 m，GND 密度用 m⁻²。区分差应力、等效应力、分切应力和包裹体残余压力。曲线只改变第一项输入，其余量固定。坐标范围仅用于绘图。仅对已收录的标定范围提示外推。结果为点估计，使用前请核对原文适用条件和误差。','Stresses and pressures use MPa, depth uses m and GND densities use m⁻². Distinguish differential, equivalent and resolved shear stress from inclusion pressure. Curves vary only the first input. Axis limits are for display. Estimates are point values. Extrapolation checks use recorded bounds only. Check conditions and uncertainty in the original study.')}</p>
      <p>${t('核对依据对应页面所列的公式或方法。摘要和转引均标明来源。推导式另列所用关系，参照换算需要同条件的实测值。未取得全文或未核清的内容可能影响适用范围。','The evidence label applies to the displayed relation or method. Abstracts and secondary tables identify the source. Derived relations show their basis. Reference scaling requires matched measurements. Missing full texts or unresolved details may limit applicability.')}</p>
      <p>${t('CSV 包含筛选条目的公式、条件、文献和核对位置。RIS 导出去重后的文献，可直接导入 Zotero。','CSV exports formulas, conditions, sources and verification locations for the filtered entries. Import the deduplicated RIS bibliography into Zotero.')}</p>
    </div></details>`;
}

export function mountPiezometers(root,{t,icon,download}) {
  const tr = pair=>t(...pair);
  const $ = id=>root.querySelector('#pz-'+id);
  const search = t('搜索方法、矿物、作者或 DOI','Search method, mineral, author or DOI');
  const groups = [['',[ '全部','All' ]],...Object.entries(families)];
  root.innerHTML=`<div class="pz-families" role="group" aria-label="${t('应力计分类','Piezometer families')}">
    ${groups.map(([key,pair])=>`<button data-family="${key}">${tr(pair)} <span></span></button>`).join('')}
    </div><div class="pz-layout"><aside>
      <div class="pz-filters">
        <div class="pz-row"><h2>${icon('book')}${t('应力计目录','Catalog')}</h2>
          <button id="pz-clear">${icon('reset',15)}${t('清除筛选','Clear filters')}</button></div>
        <input id="pz-query" type="search" placeholder="${search}" aria-label="${search}">
        <div class="pz-row"><select id="pz-mineral" aria-label="${t('矿物与材料','Mineral or material')}">
          <option value="">${t('全部矿物与材料','All materials')}</option>
          ${Object.entries(minerals).map(([key,pair])=>`<option value="${key}">${tr(pair)}</option>`).join('')}
        </select></div>
        <div class="pz-row"><select id="pz-evidence" aria-label="${t('核对依据','Evidence')}">
          <option value="">${t('全部核对依据','All evidence')}</option>
          ${Object.entries(evidenceTypes).map(([key,pair])=>`<option value="${key}">${tr(pair)}</option>`).join('')}
        </select><label><input type="checkbox" id="pz-numeric">${t('仅可计算','Calculators only')}</label></div>
      </div>
      <div class="pz-row pz-count"><span id="pz-total" role="status"></span>
        <button id="pz-csv" class="outline" title="${t('导出筛选后的目录','Export filtered catalog')}">${icon('export',14)} CSV</button>
        <button id="pz-ris" class="outline" title="${t('导出筛选后的文献','Export filtered references')}">${icon('export',14)} RIS</button>
      </div>
      <div id="pz-list"></div>
    </aside><section id="pz-detail" class="panel" tabindex="-1"></section></div>${methods(t,icon)}`;
  const list=$('list'), detail=$('detail');
  const buttons=[...root.querySelectorAll('[data-family]')];
  let entries=[];

  const controls=()=>[...detail.querySelectorAll('#pz-fields input, #pz-fields textarea')];

  function calculate(entry) {
    const {model}=entry;
    const values=controls().map(el=>el.type==='number'?el.valueAsNumber:el.value);
    $('input-mode').textContent=state.inputs.has(entry.id)?t('已编辑输入','Edited inputs'):t('示例数据','Example inputs');
    const result=evaluate(entry,values);
    if(!result) {
      const reason=model.reason?tr(model.reason):entry.id==='raman'?t('输入三个峰位移，206 峰位移须 ≥ 0。','Enter all three shifts. The 206 shift must be ≥ 0.'):
        entry.id==='sedimentary'?t('请填写正数，并确保 0 < ν < 0.5。','Use positive values with 0 < ν < 0.5.'):
        t('请为每项输入有效正数。','Enter a valid positive number for each field.');
      $('numbers').innerHTML=`<p class="pz-warning">${esc(reason)}</p>`;
      $('curve').innerHTML='';
      return;
    }
    const outputs=model.outputs??[entry.output];
    $('numbers').innerHTML=`<div class="pz-values">${outputs.map((pair,i)=>`<div>
      <span>${tr(pair)}</span><strong>${format(result.outputs[i])} <small>${model.units?.[i]??'MPa'}</small></strong></div>`).join('')}</div>
      ${result.fit?`<p class="pz-limits">${result.fit.title?tr(result.fit.title):t('最大似然估计','Maximum likelihood')}　${result.fit.label} = ${format(result.fit.value,6)}${result.fit.unit?' '+result.fit.unit:''}</p>`:''}
      ${result.wall?`<details class="pz-limits pz-wall">
        <summary>${t('等效亚晶壁间距对照','Equivalent subgrain wall spacing')} · ${format(result.wall.spacing)} µm</summary>
        <p>λ = ${format(result.wall.spacing)} µm　σ ≈ ${format(result.wall.stress)} MPa
        ${result.wall.stress<34||result.wall.stress>189?t('（超出 34–189 MPa）','(outside 34–189 MPa)'):''}</p>
        <p>${esc(model.wall.equation)}</p><p>${tr(wallNote)}</p></details>`:''}
      ${result.warnings.map(w=>`<p class="pz-warning">${tr(w)}</p>`).join('')}`;
    $('curve').innerHTML=model.domain?curve(model,values,tr,t):'';
  }

  function show(entry) {
    if(!entry) {
      detail.innerHTML=`<div class="pz-empty">${t('没有符合条件的条目。请更改分类或清除筛选。','No matches. Choose another family or clear the filters.')}</div>`;
      return;
    }
    const {model,id}=entry;
    const table=grainTables[id];
    const inputs=state.inputs.get(id)??model?.fields.map(f=>f.example);
    const bounds=limits(model);
    const a=trace(entry,tr);
    detail.innerHTML=`<div class="pz-head">
        <div class="pz-row"><span class="badge">${tr(families[entry.family])}</span>
          <span>${esc(cite(entry.refs[0]).author)}</span></div>
        <h2>${tr(entry.name)}</h2>
      </div>
      ${model?`<div class="pz-work ${model.domain?'':'pz-multiple'}">
        <div>
          ${model.requiresReference?`<p class="pz-warning">${t('仅作相对换算。示例参照值为模拟数据，须替换为同条件的实测密度和应力。','Relative scaling only. Replace the synthetic reference values with measured density and stress under matching conditions.')}</p>`:''}
          <div class="pz-row pz-input-head"><span id="pz-input-mode"></span>
            <button id="pz-example">${icon('reset',14)}${t('恢复示例','Reset example')}</button></div>
          ${table?`<details id="pz-paste" ${grainInputs.has(id)?'open':''}>
            <summary>${table.heading?tr(table.heading):t('从逐粒数据计算','Calculate from individual grains')}</summary>
            <label>${tr(table.guide)}<textarea rows="5" spellcheck="false" placeholder="${esc(table.example)}">${esc(grainInputs.get(id)??'')}</textarea></label>
            <p id="pz-stat" role="status"></p></details>`:''}
          <div id="pz-fields">${model.fields.map((f,i)=>f.parse?
            `<label class="pz-table">${label(f,tr)}<textarea rows="${f.rows??4}" required spellcheck="false">${esc(inputs[i])}</textarea></label>`:
            `<label>${tr(f.label)}<span class="input"><input type="number" step="any" required value="${esc(inputs[i])}">${f.unit}</span></label>`).join('')}</div>
          <div id="pz-numbers" role="status"></div>
        </div><div id="pz-curve"></div>
      </div>
      <div class="pz-formula">${esc(model.formula)}</div>
      <p class="pz-limits">${bounds?t('已录入范围','Recorded bounds')+'　'+bounds:
        t('未设置完整的数值范围，请核对下方适用条件。','Numerical limits are incomplete. Check the conditions below.')}</p>`:
        `<div class="pz-literature">${icon('book')}<b>${status(entry,t)}</b> · ${tr(entry.output)}</div>`}
      <div class="pz-check" data-level="${audit[id].level}">
        <b>${a.level}</b><a href="${esc(a.link)}" target="_blank" rel="noopener">${esc(a.author)} ↗</a>
        <span>${esc(a.location)}</span>
      </div>
      <h3>${t('测量方法与适用条件','Protocol and limitations')}</h3>
      ${id==='sg-poly'?'<div id="pz-xrd"></div>':''}
      <p class="pz-note">${esc(tr(entry.note))}</p>
      <h3>${t('参考文献','References')}</h3>
      ${entry.refs.map(cite).map(b=>`<a class="pz-source" href="${esc(referenceURL(b))}" target="_blank" rel="noopener">
        <b>${esc(b.author)}</b> ${esc(b.title)}
        <span>${b.type==='DATA'?t('数据集','Dataset')+' · ':b.type==='CONF'?t('会议摘要','Conference abstract')+' · ':b.type==='UNPB'?t('预印本','Preprint')+' · ':''}${esc(b.container)} · ${esc(b.doi)} ↗</span></a>`).join('')}`;
    if(id==='sg-poly') mountXRD($('xrd'),t,download);
    if(model) {
      if(table) {
        const panel=$('paste'),area=panel.querySelector('textarea');
        area.oninput=()=>{
          const raw=area.value,stats=grainStatistic(id,raw);
          if(raw.trim()) grainInputs.set(id,raw);
          else grainInputs.delete(id);
          $('stat').textContent=stats?'N = '+stats.n+(stats.knee?' · GOS = '+format(stats.knee,6)+'°':''):
            raw.trim()?t('请检查数据列、有效数值及拟合条件。','Check columns, valid values and fitting conditions.'):'';
          if(id==='perimeter-02'&&stats?.n<200) $('stat').textContent+=t(' · 少于原文建议的约 200–300 粒，请检查代表性。',' · Below the suggested ~200–300 grains. Check representativeness.');
          const input=controls()[table.index??0];
          input.value=stats?stats.value:'';
          state.inputs.set(id,controls().map(el=>el.value));
          calculate(entry);
        };
        if(grainInputs.has(id)) area.oninput();
      }
      function clearGrains() {
        if(!table) return;
        grainInputs.delete(id);
        $('paste').querySelector('textarea').value='';
        $('stat').textContent='';
        $('paste').open=false;
      }
      $('fields').oninput=event=>{
        if(table&&event.target===controls()[table.index??0]) clearGrains();
        state.inputs.set(id,controls().map(el=>el.value));
        calculate(entry);
      };
      $('example').onclick=()=>{
        clearGrains();
        state.inputs.delete(id);
        controls().forEach((el,i)=>el.value=model.fields[i].example);
        calculate(entry);
      };
      calculate(entry);
    }
  }

  function render() {
    const words=clean(state.query.trim()).split(/\s+/);
    const matches=catalog.filter(e=>(!state.mineral||e.phases.includes(state.mineral))&&
      (!state.evidence||audit[e.id].level===state.evidence)&&
      (!state.numeric||e.model)&&words.every(word=>index.get(e.id).includes(word)));
    const group=family=>matches.filter(e=>!family||family===e.family);
    for(const button of buttons) {
      const {family}=button.dataset;
      button.setAttribute('aria-pressed',family===state.family);
      button.querySelector('span').textContent=group(family).length;
    }
    entries=group(state.family);
    const current=entries.find(e=>e.id===state.selected)??entries[0];
    if(current) state.selected=current.id;
    $('total').textContent=t(entries.length+' 个条目',entries.length+' '+(entries.length===1?'entry':'entries'));
    $('csv').disabled=$('ris').disabled=!entries.length;
    list.innerHTML=entries.map(e=>`<button data-entry="${e.id}" aria-pressed="${e===current}">
      <strong>${tr(e.name)}</strong>
      <span>${esc(cite(e.refs[0]).author)}<em class="${e.model?'pz-ready':''}">${status(e,t)}</em></span></button>`).join('');
    const selected=list.querySelector('[aria-pressed=true]');
    list.scrollTop=selected?.offsetTop??0;
    show(current);
  }

  function sync() {
    $('query').value=state.query;
    $('mineral').value=state.mineral;
    $('evidence').value=state.evidence;
    $('numeric').checked=state.numeric;
    render();
  }
  for(const b of buttons) b.onclick=()=>{state.family=b.dataset.family;render();};
  $('query').oninput=e=>{state.query=e.target.value;render();};
  $('mineral').onchange=e=>{state.mineral=e.target.value;render();};
  $('evidence').onchange=e=>{state.evidence=e.target.value;render();};
  $('numeric').onchange=e=>{state.numeric=e.target.checked;render();};
  $('clear').onclick=()=>{Object.assign(state,all,{selected:catalog[0].id});sync();};
  list.onclick=event=>{
    const target=event.target.closest('button');
    if(!target) return;
    state.selected=target.dataset.entry;
    for(const b of list.children) b.setAttribute('aria-pressed',b===target);
    show(entries.find(e=>e.id===state.selected));
    if(matchMedia('(max-width:780px)').matches) {
      detail.focus({preventScroll:true});
      detail.scrollIntoView({block:'start'});
    }
  };
  $('csv').onclick=()=>download(new Blob([catalogCSV(entries,t)],{type:'text/csv;charset=utf-8'}),'csv','catalog');
  $('ris').onclick=()=>download(new Blob([referenceRIS(entries.flatMap(e=>e.refs),references)],
    {type:'application/x-research-info-systems;charset=utf-8'}),'ris','references');
  sync();
}
