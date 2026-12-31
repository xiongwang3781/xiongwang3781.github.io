// Goddard et al. (2023), preprint SI pp. 7–8. The introduction
// interchanges S2 and S3. Follow the captions and column headings.
// Experiment, sample, step, indexed %, MAD ± SD, peaks S2, averages S3.
// Reflection order is fixed across the two tables. Null means unreported.
import {csv} from './flow-plot.mjs?v=review7';

const windows={
  390:['整个实验','whole experiment'],391:['温度阶跃后','after T step'],
  396:['速率阶跃后','after rate step'],404:['速率阶跃后','after rate step'],
  409:['最后 0.2 应变区间','final 0.2 strain'],502:['温度阶跃后','after T step'],
  508:['最后一次速率阶跃后','after final rate step']
};
const entries=[
  [390,'OSS',.1,72,.40,.33,[590,700,720],[470,520,540]],
  [390,'Mix',.075,68,.51,.38,[1140,1120,1590,1420,2100,1350],[930,910,1360,1040,1730,1150]],
  [391,'OSS',.1,86,.45,.30,[560,610,710],[250,240,260]],
  [391,'Mix',.1,87,.37,.26,[750,640,910,980,1310,1010],[470,250,530,570,830,610]],
  [396,'OSS',.1,69,.51,.38,[1130,1370,1480],[290,290,300]],
  [396,'Mix',.1,62,.41,.36,[1490,1340,1750],[610,500,780]],
  [404,'OSS',.2,90.7,.33,.30,[100,100,100],[30,50,40]],
  [404,'Mix',.2,83,.44,.36,[530,470,600,610,720,770],[250,110,270,260,330,290]],
  [409,'Mix-Top',.2,65,.63,.53,[1250,1510,1810,1490,2910,1630],[360,200,430,340,660,320]],
  [409,'Mix-Bot',.2,82,.50,.38,[1180,1300,1680,1410,2420,1660],[250,180,380,290,690,410]],
  [502,'OSS',.2,80,.51,.36,[830,1250,1300],[590,590,690]],
  [502,'Mix',.3,79,.45,.35,[null,null,null,1110,1650,1270],[null,null,null,620,1050,670]],
  [508,'OSS',.5,98.3,.29,.21,[330,350,420],[250,240,260]],
  [508,'Mix',.3,87,.39,.32,[430,250,340,410,370,360],[330,-50,250,190,280,170]]
];
const hkl=['{112}','{131}','{130}','{421}','{610}','{321}'];
export const xrd=entries.flatMap(([run,sample,step,indexed,mad,sd,peaks,means])=>
  peaks.flatMap((peak,i)=>peak==null?[]:[{run,sample,step,indexed,mad,sd,phase:i<3?'Ol':'Opx',
    hkl:hkl[i],peak,mean:means[i],window:windows[run][1]}]));

export const xrdCSV=()=>csv([
  ['experiment','sample','phase','hkl','S2_peak_MPa','S3_average_MPa','average_window','S1_step_um',
    'indexed_pct_before_cleaning','MAD_reported','MAD_SD_reported','S2_note','source','article_doi'],
  ...xrd.map(o=>['San'+o.run,o.sample,o.phase,o.hkl,o.peak,o.mean,o.window,o.step,o.indexed,o.mad,o.sd,
    o.run===391?'Anomalous data point ignored':'','Goddard et al. (2023) SI, Tables S1-S3','10.22541/essoar.169755254.46171679/v1'])
]);

export function mountXRD(root,t,download) {
  root.innerHTML=`<div class="pz-row"><label>${t('原位衍射对照','In situ XRD')}
    <select>${Object.keys(windows).map(r=>`<option value="${r}">San${r}</option>`).join('')}</select></label>
    <button class="outline">${t('全部实验','All runs')} ↓ CSV</button></div>
    <div aria-live="polite"></div>
    <p class="pz-note">${t('OSS 为橄榄石应力传感器，Mix 为双相试样。Ol 为橄榄石，Opx 为斜方辉石。表头与引言的表号说明相反，此处按表头区分峰值和区间平均值。应力取整至 10 MPa，空缺未补值。',
      'OSS is the olivine stress sensor. Mix denotes a two-phase sample. Ol = olivine, Opx = orthopyroxene. The SI introduction reverses S2 and S3. Values follow the table headings, rounded to 10 MPa. Unreported peaks are omitted.')}</p>`;
  const picker=root.querySelector('select');
  const refresh=()=>{
    const run=+picker.value;
    const samples=entries.filter(r=>r[0]===run);
    root.querySelector('[aria-live]').innerHTML=`<p>${t('平均区间','Averaging window')} · ${t(...windows[run])}</p>
      <p>EBSD · ${samples.map(([,s,d])=>s+' '+d+' μm').join(' / ')}</p>
      <table><thead><tr><th>${t('样品','Sample')}</th><th>${t('相','Phase')} {hkl}</th>
      <th>S2 · ${t('峰值','Peak')}<br>MPa</th><th>S3 · ${t('平均','Mean')}<br>MPa</th></tr></thead>
      <tbody>${xrd.filter(r=>r.run===run).map(r=>`<tr><td>${r.sample}</td><td>${r.phase} ${r.hkl}</td><td>${r.peak}</td><td>${r.mean}</td></tr>`).join('')}</tbody></table>
      ${run===391?t('表 S2 排除了异常点。','S2 excludes an anomalous point.'):run===508?t('Mix 中 Ol {131} 的 −50 MPa 按原表保留。','Mix Ol {131} retains −50 MPa as printed.') : ''}`;
  };
  root.querySelector('button').onclick=()=>download(new Blob([xrdCSV()],{type:'text/csv;charset=utf-8'}),'csv','Goddard-2023-S1-S3');
  picker.onchange=refresh;
  refresh();
}
