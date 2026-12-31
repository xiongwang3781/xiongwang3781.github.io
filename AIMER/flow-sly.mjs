// Sly et al. (2023) Table 2. Model-inferred stress, irrespective of
// orientation. Each pair is the reported mean and one standard deviation
// in GPa. These are four conversions of the same indentation experiment.
import {csv} from './flow-plot.mjs?v=review7';

const doi='10.1016/j.tecto.2023.229850';
const names=['Johnson (1970)','Evans & Goetze (1979)','Mata & Alcalá (2003)','Ginder et al. (2018)'];
const minerals=[['正长石','Orthoclase'],['斜长石','Plagioclase'],['石英','Quartz']];
const palette=['#137456','#bf591c','#3367b1'];
const temperatures=[23,100,200,300,400,500];
const shapes=[[1,1],[1,2],[.5,1],[.5,2]];
const table=[
  [[8.15,.70,8.63,.84,11.72,.79],[7.86,.75,8.09,.59,10.92,.82],
   [7.61,.52,7.57,.67,10.14,.93],[7.22,.37,7.29,.63,9.74,.62],
   [6.63,.42,6.78,.54,9.31,.64],[6.33,.43,6.63,.63,8.98,.66]],
  [[8.14,.71,8.56,.94,11.72,.79],[7.83,.81,7.94,.77,10.92,.82],
   [7.46,.64,7.30,.89,10.10,.93],[6.84,.60,6.73,1.07,9.65,.67],
   [5.92,.88,5.71,1.03,9.07,.64],[5.40,1.02,5.44,1.08,8.60,.88]],
  [[4.89,.58,4.96,.57,7.10,.65],[4.50,.53,4.55,.46,6.46,.46],
   [4.22,.39,4.17,.45,5.88,.35],[3.90,.30,3.86,.45,5.44,.33],
   [3.51,.36,3.44,.38,5.04,.29],[3.25,.35,3.36,.42,4.81,.31]],
  [[3.65,.31,3.87,.38,5.25,.35],[3.52,.34,3.62,.26,4.89,.37],
   [3.41,.23,3.39,.30,4.54,.42],[3.24,.17,3.27,.28,4.36,.28],
   [2.97,.19,3.04,.24,4.17,.29],[2.84,.19,2.97,.28,4.02,.30]]
];

export const slyRows=table.flatMap((series,model)=>series.flatMap((row,i)=>
  minerals.map(([,phase],j)=>({model,phase,C:temperatures[i],mean:row[j*2],sd:row[j*2+1]}))));
export const slyCSV=()=>csv([
  ['model','phase','temperature_C','temperature_K','stress_definition','mean_GPa','SD_GPa','doi','source'],
  ...slyRows.map(r=>[names[r.model],r.phase,r.C,r.C+273.15,r.model===2?'reference':'yield',r.mean,r.sd,doi,'Table 2'])
]);

// The fifth combination (Evans and Goetze, p = q = 1) is in main Fig. 4.
export function slyFigure(model,shape) {
  const i=model*4+shape;
  return i===4?'Fig. 4':'Fig. S'+(i<4?i+1:i);
}

// Eq. 3. On 0 < σ ≤ σp the rate is monotone. Outside this domain
// an even q also permits an unphysical high-stress branch.
export function slyStress(T,{logA,H,peierls,p,q,logRate}) {
  if(![T,logA,H,peierls,p,q,logRate].every(Number.isFinite)||T<=0||H<=0||
     peierls<=0||p<=0||q<=0) throw RangeError('Invalid Peierls conditions');
  if(logRate>logA+2*Math.log10(peierls)) return null;
  // The exponential factor is at most one. Solve in log space to
  // retain accuracy even at the slowest user-selectable strain rate.
  let lo=(logRate-logA)/2,hi=Math.log10(peierls);
  const scale=1000*H/(8.314462618*T*Math.LN10);
  for(let n=0;n<60;n++){
    const mid=(lo+hi)/2;
    const ratio=Math.min(1,10**mid/peierls);
    const rate=logA+2*mid-scale*(1-ratio**p)**q;
    if(rate<logRate) lo=mid;
    else hi=mid;
  }
  return 10**((lo+hi)/2);
}

function stressPlot(model,trial,t) {
  const max=Math.ceil(Math.max(...table[model].flatMap(r=>[r[0]+r[1],r[2]+r[3],r[4]+r[5]]),...trial.map(o=>o.s))/2)*2;
  const x=c=>54+c*.99,y=s=>291-238*s/max;
  const label=(X,Y,v,anchor='middle')=>`<text x="${X}" y="${Y}" text-anchor="${anchor}">${v}</text>`;
  const quantity=model===2?t('参考应力','Reference stress'):t('屈服应力','Yield stress');
  const title=quantity+' (GPa) · '+names[model].replaceAll('&','&amp;');
  let body=label(16,26,title,'start')+label(296,346,t('温度','Temperature')+' (°C)');
  for(let i=0;i<=5;i++){
    const s=i*max/5,h=y(s);
    body+=`<path stroke="#dce5e8" d="M44 ${h}H560"/>`+label(36,h+5,+s.toFixed(1),'end');
  }
  for(const C of temperatures)body+=label(x(C),315,C);
  for(const [j,color] of palette.entries()) {
    const points=table[model].map((row,i)=>[x(temperatures[i]),row[j*2],row[j*2+1]]);
    body+=`<g stroke="${color}" stroke-width="1.6" fill="white">`;
    for(const [X,s,sd] of points) {
      const Y=y(s),a=y(s+sd),b=y(s-sd);
      const shape=[`<rect x="-4" y="-4" width="8" height="8"/>`,
        '<path d="M0 -5L5 0L0 5L-5 0Z"/>','<path d="M0 -5L5 4H-5Z"/>'][j];
      body+=`<path opacity=".67" d="M${X} ${a}V${b}M${X-4} ${a}h8M${X-4} ${b}h8"/>
        <g transform="translate(${X} ${Y})"><title>${t(...minerals[j])} · ${s} ± ${sd} GPa</title>${shape}</g>`;
    }
    body+='</g>';
  }
  if(trial.length) body+=`<polyline fill="none" stroke="#6b3f96" stroke-width="2.4" stroke-dasharray="6 4" points="${trial.map(o=>x(o.C)+','+y(o.s)).join(' ')}"/>`;
  return `<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${quantity}" viewBox="0 0 584 364" font-family="system-ui,sans-serif" font-size="15" fill="#294653"><title>${title}</title>${body}</svg>`;
}

const options=values=>values.map((v,i)=>`<option value="${i}">${v}</option>`).join('');
const grid=(id,label,start,end,step)=>`<label>${label}<select id="sly-${id}"><option value="">—</option>${
  Array.from({length:(end-start)/step+1},(_,i)=>`<option>${start+i*step}</option>`).join('')}</select></label>`;

export function slyPanel(t) {
  return `<section class="panel evidence" id="sly">
    <div class="panel-title"><h2>${t('低温压痕 · 长石与石英','Low-temperature indentation · feldspar and quartz')}</h2>
      <div class="actions"><a href="https://doi.org/${doi}" target="_blank" rel="noopener">Sly et al. (2023) ↗</a>
      <button class="outline" id="sly-csv">${t('表 2 · 72 行','Table 2 · 72 rows')} ↓ CSV</button></div></div>
    <div class="isto-grid"><div>
      <div class="flow-row"><label for="sly-model">${t('压痕换算模型','Indentation model')}</label>
        <select id="sly-model">${options(names)}</select></div>
      <div id="sly-plot"></div>
      <div class="sly-key">${minerals.map((m,i)=>`<b style="color:${palette[i]}">${['□','◇','△'][i]} ${t(...m)}</b>`).join('')}
      <span>± 1 SD</span></div>
      <div class="sly-scroll"><table><thead><tr><th>°C</th>${minerals.map(m=>`<th>${t(...m)}</th>`).join('')}</tr></thead><tbody id="sly-data"></tbody></table></div>
      <p class="flow-foot">${t('单位 GPa。表 2 汇总不同取向的压痕换算值。Mata 模型给出参考应力，其余为屈服应力。四种换算来自同一批压痕。',
        'GPa. Table 2 pools orientations. Mata gives reference stress. The other models give yield stress. All four convert the same indents.')}</p>
    </div>
    <div class="study-list">
      <h3>${t('Peierls 流动律试算 · 式（3）','Peierls stress calculator · Eq. 3')}</h3>
      <p>ε̇ = Aσ² exp{−H*/RT [1 − (σ/σₚ)ᵖ]ᑫ}</p>
      <p>${t('从论文的搜索网格选择参数。虚线为自选参数的预测，点和误差棒保持表 2 原值。',
        'Select a trial from the published search grid. The dashed curve uses your parameters. Points and error bars retain Table 2 values.')}</p>
      <div class="sly-inputs">
        <label>p, q<select id="sly-shape">${options(shapes.map(x=>x.join(', ')))}</select></label>
        <label>log₁₀ ε̇ (s⁻¹)<input type="number" min="-20" max="0" step="any" value="-2" id="sly-rate"></label>
        ${grid('logA','log₁₀ A (GPa⁻² s⁻¹)',-2,12,1)}
        ${grid('H','H* (kJ/mol)',100,1000,100)}
        ${grid('peierls','σₚ (GPa)',3,25,1)}
        <label>${t('温度','Temperature')} (°C)<input id="sly-C" type="number" min="23" max="500" step="any" value="23"></label>
      </div>
      <div class="sly-value" id="sly-value" aria-live="polite"></div>
      <button class="outline" id="sly-trial" disabled>${t('试算曲线','Trial curve')} ↓ CSV</button>
      <p class="notice" id="sly-figure"></p>
      <p>${t('23–500 °C，压痕应变率约 10⁻² s⁻¹。高应力、低温条件下的换算对模型敏感。请勿直接用作天然岩石的稳态流动应力。',
        '23–500 °C at about 10⁻² s⁻¹. Inferred strength depends on the indentation model. Application to steady-state rock flow requires independent constraints.')}</p>
    </div></div></section>`;
}
export function mountSly(t,download){
  const el=id=>document.getElementById('sly-'+id);
  const save=(text,name)=>download(new Blob([text],{type:'text/csv;charset=utf-8'}),'csv','Sly2023-'+name);
  el('csv').onclick=()=>save(slyCSV(),'Table2');
  function redraw(){
    const model=+el('model').value,shape=+el('shape').value;
    const [p,q]=shapes[shape];
    el('figure').textContent=slyFigure(model,shape)+' · '+t(
      '原图色带来自 RMSE 最低的 1% 参数组合。尚缺补充表 5–8，不以单条曲线代替色带。切换压痕模型仅改变观测对照。',
      'The original envelope uses the lowest 1% of RMSE values. Tables S5–S8 are needed to reproduce it. Model selection changes only the comparison data.');
    el('data').innerHTML=table[model].map((row,i)=>`<tr><th scope="row">${temperatures[i]}</th>${
      minerals.map((_,j)=>`<td>${row[2*j].toFixed(2)} ± ${row[2*j+1].toFixed(2)}</td>`).join('')}</tr>`).join('');
    const cfg={p,q,H:+el('H').value,peierls:+el('peierls').value,logA:+el('logA').value,logRate:+el('rate').value};
    const C=+el('C').value;
    let result=t('请选择 A、H* 和 σₚ。','Select A, H* and σₚ.');
    const trial=[];
    if(['C','rate'].some(k=>!el(k).value||!el(k).validity.valid)){
      result=t('温度限 23–500 °C，log₁₀ ε̇ 限 −20 至 0。','Use 23–500 °C and log₁₀ ε̇ from −20 to 0.');
    } else if(['H','peierls','logA'].every(k=>el(k).value)){
      const stress=slyStress(C+273.15,cfg);
      if(stress===null) result=t('指定应变率超过 Aσₚ²，物理解不存在。','Rate exceeds Aσₚ². No solution below the Peierls stress.');
      else {
        const temps=new Set([C,...temperatures,...Array.from({length:48},(_,i)=>30+10*i)]);
        for(const c of [...temps].sort((a,b)=>a-b))trial.push({C:c,s:slyStress(c+273.15,cfg)});
        result=`${t('自选参数','Trial')} · ${C} °C → ${stress.toPrecision(5)} GPa (${(stress*1e3).toPrecision(5)} MPa)`;
        if(cfg.logRate!==-2) result+=' · '+t('应变率偏离实验量级','Rate differs from the nominal test rate');
      }
    }
    el('value').textContent=result;
    el('trial').disabled=trial.length===0;
    el('trial').onclick=()=>save(csv([
      ['source','doi','temperature_C','temperature_K','log10_rate_s-1','log10_A_GPa-2_s-1','H_kJ_mol','Peierls_GPa','p','q','stress_GPa','stress_MPa'],
      ...trial.map(o=>['Eq. 3 user trial',doi,o.C,o.C+273.15,cfg.logRate,cfg.logA,cfg.H,cfg.peierls,p,q,o.s,o.s*1e3])
    ]),'trial');
    el('plot').innerHTML=stressPlot(model,trial,t);
  }
  document.getElementById('sly').oninput=redraw;
  redraw();
}
