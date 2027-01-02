import {ddTerms,ddRuns,blueschistLaws,curvedLogRate,root} from './crust.mjs?v=crust1';
// Differential stress in MPa, grain size in μm, T in K, pressure in GPa.
// Each entry is ONE published term or explicitly identified scenario.
// Map and strength coefficients are imported to keep the calculators in sync.
import {laws, wetOlivine, quartz, anorthite, wetAn60, wetAlbite, enRuns, plFits, diopside, strengthQuartz, clinopyroxene, wetCpx, cpxFugacity,
  orthopyroxene, wetOpx, calciteTerms, bridgmaniteFits, bridgmaniteAtOneMPa, bridgmaniteDiffusion}
  from './models.mjs?v=crust1';
import {sources} from './sources.mjs?v=by27';

export const materials = {
  fo:['镁橄榄石','Forsterite','Fo iron-free olivine 无铁橄榄石'],
  ol:['橄榄石','Olivine'], qz:['石英','Quartz'], an:['钙长石','Anorthite','plagioclase 斜长石 An100'],
  pl:['斜长石','Plagioclase'], cpx:['单斜辉石','Clinopyroxene','cpx 单斜辉石岩 clinopyroxenite'],
  di:['透辉石','Diopside','cpx 单斜辉石'], omp:['绿辉石','Omphacite','cpx 单斜辉石'],
  jd:['硬玉','Jadeite','cpx 单斜辉石'], opx:['斜方辉石','Orthopyroxene','opx 顽火辉石 enstatite'],
  cal:['方解石','Calcite','carbonate 碳酸盐'], mag:['菱镁矿','Magnesite','carbonate 碳酸盐'],
  brg:['布里奇曼石','Bridgmanite','MgSiO3 钙钛矿 perovskite'], gl:['蓝闪石','Glaucophane','amphibole 角闪石'],
  anh:['硬石膏','Anhydrite'],hbl:['普通角闪石','Hornblende','Amphibole 钙质角闪石'],
  ab:['钠长石','Albite','plagioclase 斜长石'],grt:['石榴子石','Garnet','石榴石'],
  ep:['绿帘石','Epidote'],mica:['云母','Mica','白云母 黑云母 muscovite biotite'],
  enol:['顽火辉石–橄榄石','Enstatite–olivine','En Ol dry 两相集合体'],
  cpxpl:['单斜辉石–斜长石','Clinopyroxene–plagioclase','Cpx Pl Pl–Cpx 斜长石–单斜辉石'],
  andi:['钙长石–透辉石','Anorthite–diopside','An Di synthetic'],
  olcpx:['橄榄石–单斜辉石','Olivine–clinopyroxene','Ol Cpx dry two-phase 橄榄岩 两相集合体'],
  msch:['云母片岩','Mica schist'], dior:['闪长岩','Diorite'],
  qt:['石英岩','Quartzite'], dun:['纯橄岩','Dunite','橄榄岩 peridotite'],
  gr:['花岗岩','Granite'], db:['辉绿岩','Diabase','dolerite'], gra:['麻粒岩','Granulite'],
  amp:['角闪岩','Amphibolite','斜长角闪岩'], ecl:['榴辉岩','Eclogite'], bs:['蓝片岩','Blueschist'],
  gab:['辉长岩','Gabbro'],dol:['白云岩','Dolomite rock','dolostone 白云石 carbonate 碳酸盐岩'],
  salt:['岩盐','Rock salt','halite 石盐']
};
const rocks=new Set(['msch','dior','enol','cpxpl','andi','olcpx','qt','dun','gr','db','gra','amp','ecl','bs','gab','dol','salt']);
export const mechanisms={
  diffusion:['扩散蠕变','Diffusion'],dislocation:['位错蠕变','Dislocation'],gbs:['晶界滑移','GBS'],
  gss:['粒径敏感蠕变','Grain-size sensitive'],intracrystalline:['晶内塑性','Intracrystalline'],
  glide:['位错滑移','Dislocation glide'],mixed:['混合蠕变','Mixed creep'],bulk:['整体拟合','Bulk fit'],ltp:['低温塑性','Low-T plasticity']
};
export const measures={
  model:['模型流动应力','Model flow stress'],
  differential:['差应力','Differential stress'],equivalent:['等效应力','Equivalent stress'],
  shear:['剪切实验 · σ = 2τ','General shear · σ = 2τ'],indent:['压痕换算应力','Indentation reference stress']
};
const dry=['干','Dry'],wet=['湿','Wet'];
const power=(A,n,E,p=0,extra={})=>({A,n,E,p,...extra});
const entries=[];
function add(key,material,variant,mechanism,fit,ref,locator,note,options={}) {
  const {id,...params}=fit;
  entries.push({key,material,kind:rocks.has(material)?'rock':'mineral',variant,
    mechanism:mechanism||id,measure:'differential',...params,
    refs:ref.split(' '),locator,note,...options});
}

// The temperature, pressure, grain size and stress windows below refer only
// to documented bounds. Missing bounds do not imply unrestricted validity.
// Li et al. (2026), Eq. 4. Grain size varies between stress steps.
add('fo-li26','fo',['干 · 无铁','Dry · Fe-free'],'diffusion',power(10**5.4,1,365,2.9),'LiFo26','§3.3 · Eq. 4 · Table 2',
  ['合成镁橄榄石（≥98 vol%），<20 H/10⁶ Si。Paterson 轴向压缩，名义围压 300 MPa。各阶段粒径由生长模型估算，范围窄。仅显示与所选温度和粒径同时匹配的实测点。勿与含铁橄榄石位错项配对。',
   'Synthetic forsterite (≥98 vol%), <20 H/10⁶ Si. Paterson compression at nominal 300 MPa. Stage diameters are grain-growth estimates over a narrow range. Points match both temperature and size. Do not pair with Fe-bearing olivine dislocation creep.'],
  {composition:'Fo',temperature:[1423,1523],fixedP:.3,stress:[47.1,376.1],size:[.78,1.35],rate:[8.1e-7,1.2e-5],sampleTable:'Table 2',
   original:'log₁₀ A = 5.4 ± 0.73, n = 1.0 ± 0.09, p = 2.9 ± 0.23, Q = 365 ± 22.7 kJ/mol'});

// The experimental series and two reference end members in Zheng et al. Table 2.
// Each row is an independent fit. Do not interpolate or combine the terms.
for(const [pct,logA,n,Q,stress,rate,errors] of [
  [10,1.3,4.3,479,[191,579],[4.8e-6,5.4e-5],[.3,.5,63]],
  [30,1.3,4.1,464,[177,571],[4.9e-6,5.4e-5],[.2,.4,51]],
  [50,2.1,3.4,432,[196,552],[5.2e-6,5.4e-5],[1.1,.3,46]]
]) {
  add('olcpx-'+pct,'olcpx',['干 · '+pct+'% Cpx','Dry · '+pct+'% Cpx'],'bulk',power(10**logA,n,Q),'ZOl26','Eq. 1 · Tables 1–2',
    ['干两相集合体的整体拟合，Cpx 为单斜辉石体积分数。Paterson 轴向压缩，以位错蠕变为主。各比例分别拟合，不叠加、不插值。',
     'Bulk fit for dry two-phase aggregates. Cpx is the clinopyroxene volume fraction. Paterson axial compression dominated by dislocation creep. Use each fit separately without summing or interpolating.'],
    {composition:pct+'% Cpx',temperature:[1423,1523],fixedP:.3,stress,rate,
      original:'log₁₀ A = '+logA+' ± '+errors[0]+', n = '+n+' ± '+errors[1]+', Q = '+Q+' ± '+errors[2]+' kJ/mol'});
}
add('ol-zheng26','ol',['大麻坪 · 纯橄岩','Damaping · dunite'],'dislocation',power(1e3,3.9,500),'JOl26 ZOl26','Eq. 2 · Table 2 · Fig. 4',
  ['姜哲轩等正式刊于 2026 年。Paterson 装置，初始平均粒径 43 ± 14 μm，围压 300–313 MPa。表 2 排除标 a 的四个硬化阶段，保留 19 个加载阶段。无压力修正项。',
   'Jiang et al., print year 2026. Paterson apparatus, starting mean 43 ± 14 μm. Confinement 300–313 MPa. The 19 fitted stages exclude four hardening steps marked a. No pressure correction.'],
  {composition:'Damaping',temperature:[1423,1523],stress:[150.9,538.4],rate:[2e-6,4.8e-5],sampleTable:'Table 2',original:'log₁₀ A = 3.0 ± 0.8, n = 3.9 ± 0.3, Q = 500 ± 30.3 kJ/mol (Eq. 2)'});
add('di-zheng26','di',['干 · 表 2 端元','Dry · Table 2 end member'],'dislocation',power(10**(-2.5),4.8,399),'ZOl26','Table 2 note b · Table S1 · ref. 64',
  ['纯干透辉石对照，按 Zheng 等表 2 计算。原实验未单独发表，公开数据集 DOI 10.17632/xhs33js3k8.1。名义围压约 300 MPa，无显式氧逸度项。',
   'Dry diopside control from Zheng et al. Table 2. The experiments are cited there as unpublished with dataset DOI 10.17632/xhs33js3k8.1. Nominal 300 MPa. No explicit oxygen fugacity term.'],
  {composition:'Di-Zheng26',source:'table',fixedP:.3,temperature:[1423,1523],original:'log₁₀ A = −2.5 ± 0.8, n = 4.8 ± 0.3, Q = 399 ± 30 kJ/mol'});

// Each row is one mechanism or one bulk fit, never a sum across experiments.
add('di-li24','di',['水不饱和','Water unsaturated'],'dislocation',power(1.9e-3,4.3,427,0,{r:1.2}),'LiDi24','Eq. 5 · Table 1 · Fig. 5',
  ['取式（5）的 n = 4.3。按式（4）校正至读数时刻的结构水含量，以 H/10⁶ Si 输入。仅拟合 σ > 140 MPa 的数据，低于 1423 K 可能有脆性贡献。前因子单位按式中指数配平，正文旁注的 MPa⁻³ 不一致。',
   'Eq. 5 gives n = 4.3. Use structural water at the stress reading (Eq. 4), H/10⁶ Si. Fit only above 140 MPa. Brittle contributions possible below 1423 K. Prefactor dimensions follow the equation, differing from the MPa⁻³ label in the text.'],
  {fixedP:.3,water:'COH',waterRange:[89,380],temperature:[1323,1523],stress:[142,608],original:'A = (1.9 ± 0.8) × 10⁻³, n = 4.3 ± 0.3, r = 1.2 ± 0.2, Q = 427 ± 31 kJ/mol'});
add('di-fo21','di',['含 4 或 10% Fo','4 or 10% Fo'],'diffusion',power(8.01e19,1,720,2),'GDi21','Eq. 4 · Tables 1, 3 · Fig. 5',
  ['无铁透辉石含 4 或 10 vol% 镁橄榄石，空气中单轴分级加载。输入对应阶段的透辉石粒径 dε。KG-389 缺 dε，未叠图。晶格扩散，Q = 720 ± 70 kJ/mol。不能替代含钙长石组，文中只说明后者约快三倍。',
   'Fe-free diopside with 4 or 10 vol% Fo. Uniaxial steps in air. Use the diopside size at each step. KG-389 lacks dε and is omitted. Lattice diffusion, Q = 720 ± 70 kJ/mol. The An-bearing series is only described as about three times faster.'],
  {composition:'Di(Fo)',temperature:[1373.15,1443.15],stress:[8.6,111.1],size:[.49,4.05]});

// Tables 4 and 5 are alternative fits to the same experiments.
for(const {run,map,sample,pl,pressures,d,table,P,temperature,stress,laws,errors} of Object.values(plFits)){
  const label=sample+' · '+pl+'% Pl';
  const mode=table===4?['自由 n','free n']:table===5?['固定 n','fixed n']:['联合拟合','joint fit'];
  const detail={
    'All Pl':['PI-530、PB-308 和 PI-532 末 5 步，共 40 点。','40 points from PI-530, PB-308 and the final five PI-532 steps.'],
    'PI-573':['排除组织演化期的前 7 步。','Excludes the first seven steps during microstructural evolution.'],
    'PB-314':['应力上限按表 3 取 296 MPa，表 2 列为 292 MPa。','Upper stress is 296 MPa in Table 3 and 292 MPa in Table 2.']
  }[sample]||['',''];
  const conditions=' Ni/NiO · '+pressures.join('/')+' MPa · d(Pl) = '+d.join('/')+' μm. ';
  const fixedQ=errors[1][2]===null;
  const unc=(v,e)=>v+(e==null?'':' ± '+e);
  laws.forEach((term,i)=>{
    const [da,dn,dq]=errors[i];
    add('by27-'+run+(i?'-dis':'-diff'),pl===100?'pl':'cpxpl',
      ['干 · '+label+' · '+mode[0],'Dry · '+label+' · '+mode[1]],null,term,'By27',
      'Eq. 1 · Tables 2, 3, '+table+' · '+sample,
      ['Paterson 干燥轴压实验，拉长石 An55.3。'+(pl<100?'Pl 为体积分数，余量为单斜辉石（salite）。':'')+'d 采用变形后斜长石的算术平均粒径。仅同一拟合的两项相加。'+conditions+
        (table===5&&pl<100?'位错 n 由端元线性插值固定。':'')+(fixedQ?'位错 Q 也固定。':'')+detail[0],
       'Dry Paterson compression, labradorite An55.3. '+(pl<100?'Pl in vol%, balance clinopyroxene (salite). ':'')+'Use the post-deformation number mean Pl diameter. Sum only within this fit.'+conditions+
        (table===5&&pl<100?'Dislocation n fixed by end-member interpolation. ':'')+(fixedQ?'Dislocation Q also fixed. ':'')+detail[1]],
      {map,run,composition:sample,temperature,stress,fixedP:P,pressure:P?undefined:pressures.map(p=>p/1000),
       size:i?undefined:[d[0],d.at(-1)],
       original:'log₁₀ A = '+unc(Math.log10(term.A),da)+', n = '+unc(term.n,dn)+', Q = '+unc(term.E,dq)+' kJ/mol (1σ)'});
  });
}

for(const {map,run,en,proto,P,temperature,stress,fixed,laws} of Object.values(enRuns)){
  const code='PI-'+run, suffix=' · '+en+'% En · '+code;
  for(const term of laws) add('en-'+run+'-'+(term.p?'diff':'dis'),en===100?'opx':'enol',
    [(proto?'原顽火辉石域':'斜方顽火辉石域')+suffix,(proto?'Protoenstatite':'Orthoenstatite')+suffix],
    null,term,'By24','Eq. 1 · Tables 2, '+(proto?'6':'7')+' · '+code,
    ['干样，En 为顽火辉石体积分数，余量为橄榄石。同一试样的两项相加。扩散项固定 p = 3，位错项固定 n = 3.5。拟合使用实测或估算的平均粒径。'+(fixed==='both'?'两项 Q 均固定。':fixed?'位错项 Q 固定。':''),
     'Dry aggregate. En is vol% enstatite, balance olivine. Add terms only within this run. Fixed p = 3 for diffusion and n = 3.5 for dislocation creep. Measured or estimated mean size.'+(fixed==='both'?' Both Q values fixed.':fixed?' Fixed dislocation Q.':'')],
    {map,run,composition:code,temperature,stress,fixedP:P});
}
add('en-561-dis','enol',['斜方顽火辉石域 · 50% En · PI-561','Orthoenstatite · 50% En · PI-561'],'dislocation',power(10**2.8,3.5,454),'By24','Tables 2, 7 · PI-561',
  ['干样，50 vol% En。低应力数据不足，未约束扩散项。','Dry 50 vol% En. Insufficient low-stress data to constrain diffusion.'],{composition:'PI-561',fixedP:.45,temperature:[1423.15,1473.15],stress:[280,396]});
add('en-ortho-joint','opx',['干 · 斜方顽火辉石联合拟合','Dry · orthoenstatite joint fit'],'dislocation',power(10**6.4,3.5,577),'By24','§3.1.2 · Eq. 2 · Fig. 4',
  ['纯斜方顽火辉石 PI-512 与 PI-539 联合拟合，仅位错项。','Combined dislocation fit to pure orthoenstatite PI-512 and PI-539.'],
  {composition:'orthoen joint',fixedP:.45,temperature:[1473.15,1548.15],stress:[111,460],original:'log₁₀ A = 6.4 ± 0.7, n = 3.5, Q = 577 ± 19 kJ/mol'});

for(const wetAdded of [false,true]){
  add(wetAdded?'cpxpl-added':'cpxpl-as','cpxpl',wetAdded?['加水 · 56:44','Water added · 56:44']:['原样 · 56:44','As-is · 56:44'],
    'bulk',wetAdded?power(10**2.3,3.7,347):power(10**6.7,3.6,504),'ZPl25','Table 1 · Eq. '+(wetAdded?5:4),
    ['单斜辉石与斜长石按 56:44 配制，Paterson 三轴压缩。含水效应隐含。最高温度组发生明显弱化，未用于拟合 Q，保留实测点以供对照。'+(wetAdded?'式（5）中 n 的误差为 ±1.0，摘要为 ±1.4。':''),
     'Paterson compression, Cpx:Pl = 56:44. Separate bulk fits with implicit hydration. The weakest high-T series was excluded from the Q fit but retained as observations.'+(wetAdded?' Uncertainty on n is ±1.0 in Eq. 5 and ±1.4 in the abstract.':'')],
    {fixedP:.3,composition:wetAdded?'water added':'as is',temperature:wetAdded?[1173,1323]:[1273,1373],stress:wetAdded?[32.1,252]:[114,464.5]});
}
add('ol-ox22','ol',['氧化 · 含镁铁尖晶石','Oxidized · magnesioferrite'],'gbs',power(10**(-.7),3,262,1),'Oh22','Eq. 3 · Fig. 5c · Table 1',
  ['仅适用于镁铁尖晶石稳定域的细粒橄榄石，约 9–12 GPa。假定 n = 3、p = 1、r = 0。Q* 是含压力贡献的表观焓，不能再加 PV。粒径由 m 换为 µm。',
   'Fine olivine with magnesioferrite at about 9–12 GPa. Assumes n = 3, p = 1 and r = 0. Q* includes pressure. No additional PV term. Grain size converted from m to µm.'],
  {composition:'oxidized',enthalpy:true,temperature:[1160,1350],original:'A = 10⁻⁶·⁷ m s⁻¹ MPa⁻³, Q* = 262 ± 107 kJ/mol'});

// Regime I fit in SI. One Pa→MPa factor and d(m) = d(µm) × 10⁻⁶.
add('pl-lab98','pl',['An₆₀ · 残余熔体 · 区 I','An₆₀ · residual melt · regime I'],'diffusion',
  power(1.09e-15*1e6*10**(6*2.7),1,338,2.7),'D98','Eq. 2 · §3.1.4 · Fig. 5',
  ['合成拉长石，常压。残余熔体从不足 1 至 10 ± 2 vol%，用合并拟合，熔体比例未显式建模。仅限低应力牛顿区。所列应力为整项研究范围。无熔体组单独的 Q = 365 kJ/mol 不与该 A 混用。',
   'Synthetic labradorite at atmospheric pressure. Pooled fit for <1 to 10 ± 2 vol% residual melt, with melt implicit. Low-stress Newtonian regime only. Stress bounds cover the study. The melt-free Q of 365 kJ/mol has a different scope.'],
  {composition:'An60-Lab98',temperature:[1323,1523],size:[12,16],stress:[2,65],
    original:'A = 1.09 × 10⁻¹⁵ m²·⁷ Pa⁻¹ s⁻¹, n = 1 ± 0.1, m = −2.7 ± 0.3, Q = 338 ± 27 kJ/mol'});

// A₀ already includes the reference size of 10 µm. The authors assumed
// m = −3 during normalization and did not measure a grain-size exponent.
for(const [id,glass,logA,da,Q,dq] of [
  ['Lab','<1',9.03,.52,433,14],['SilLab1','≈1',12.08,.76,520,21],['SilLab5','≈5',16.73,.64,673,18]
]){
  const label='An₅₀ · '+id+' · 10 µm';
  add('pl-'+id.toLowerCase()+'22','pl',[label,label],'diffusion',power(10**logA,1,Q),'D22','Eq. 1 · p. 775 · Figs. 3–4',
    ['合成拉长石，熔体 '+glass+' vol%。仅用牛顿段。A₀ 已包含归一至 10 μm 的粒径项（假定 m = −3）。温度取方法 §2.2 的 1100–1225 °C，摘要上限为 1250 °C。应力为实验总范围。',
     'Synthetic labradorite with '+glass+' vol% melt. Newtonian branch only. A₀ includes normalization to 10 µm assuming m = −3. Methods §2.2 states 1100–1225 °C, versus 1250 °C in the abstract. Stress bounds span all runs.'],
    {composition:id,temperature:[1373.15,1498.15],stress:[3,60],original:'log₁₀ A₀ = '+logA+' ± '+da+' at 10 µm, n = 1, Q = '+Q+' ± '+dq+' kJ/mol'});
}

// Dimanov & Dresen (2005), Tables 3a–b: Pa to MPa conversion.
// The class suffix is a sieve cutoff, not a grain diameter variable.
// Omit the repeated Rybacki & Dresen anorthite rows with footnotes.
for(const [id,term] of Object.entries(ddTerms)){
  const runs=Object.values(ddRuns).filter(f=>f.laws.includes(term)).map(f=>f.run);
  const {n,A}=term;
  const w=id.endsWith('W'),material=id.startsWith('Di')?'di':id==='AnW'?'an':'andi';
  add('dd05-'+id.toLowerCase(),material,[(w?'湿':'干')+' · '+id,(w?'Wet':'Dry')+' · '+id],
    null,term,'DD05','Table 3'+(w?'a':'b')+' · '+id,
    ['原表以 Pa 为应力单位，已转换为 MPa。An 后的数字为透辉石体积分数，Di 后的数字为透辉石原料粒径上限（μm）。原表未显式拟合粒径项。温度和应力仅为整项研究范围。',
     'Converted from Pa to MPa. A number after An denotes vol% diopside, after Di the starting upper cutoff (μm). No explicit size variable in these fits. Bounds describe the entire study.'],
    {composition:id,...(runs.length?{map:'an-di',runs}:{}),fixedP:.3,temperature:[1323,1523],stress:[20,450],original:'A = '+Number((A/10**(6*n)).toPrecision(5))+' Pa^(−'+n+') s⁻¹'});
}

// Silber Table 3 alternatives are normalizations of the same observations.
for(const [material,code,rows] of [
  ['San Carlos','sc',[[295,2,6.56,6.9],[295,3,5.42,5.2],[375,2,11.07,9.4],[375,3,9.93,7.7]]],
  ['Solgel','sg',[[295,2,6.27,6.5],[295,3,4.94,4.4],[375,2,10.78,9],[375,3,9.45,6.9]]]
]) for(const [Q,p,logA,V] of rows){
  const label=material+' · m'+p+' · E'+Q;
  add('sil25-'+code+'-'+p+'-'+Q,'ol',['干 · '+label,'Dry · '+label],'diffusion',
    power(10**logA,1,Q,p,{V}),'Sil25','Eq. 1 · Tables 2–3',
    ['初始扩散阶段，n = 1。E、m 为假定值，各行是同一材料的备选归一化，参数误差大，不叠加。粒径为所取时刻的估算值。',
     'Early diffusion stage, n = 1. Different assumed E and m normalize the same material. Large uncertainties. Do not sum alternatives. Use estimated size at the sampled time.'],
    {composition:'Sil25-'+code,temperature:[980,1250],pressure:[2.9,8.8],stress:code==='sc'?[110,950]:[55,940],size:code==='sc'?[.17,.63]:[.15,.62],original:'log₁₀ A = '+logA});
}
for(const [material,code,rows] of [
  ['San Carlos','sc',[[.7,2,45862,3.1],[.7,3,19353,1.9],[1,2,2131,3.1],[1,3,899,1.9]]],
  ['Solgel','sg',[[.7,2,51305,3.2],[.7,3,21975,2.4],[1,2,2384,3.2],[1,3,1021,2.4]]]
]) for(const [r,p,A,V] of rows){
  const label=material+' · m'+p+' · r'+r;
  add('sil22-'+code+'-'+p+'-'+r,'ol',['湿 · '+label,'Wet · '+label],'diffusion',
    power(A,1,295,p,{r,V}),'Sil22','Tables 2–3 · Fig. 7',
    ['含水量按质量 ppm 输入。归一化固定 n = 1、E = 295 kJ/mol（依图注及归一化段落），各 m、r 组合是替代假设，不能相加。实验终态含水量约 600–800 ppm，作者归一到 1500 ppm。',
     'Use ppm by weight. Normalizations assume n = 1 and 295 kJ/mol per the normalization text and figure caption. Choose one m,r pair. Final water ~600–800 ppm. Authors normalized to 1500 ppm.'],
    {composition:'Sil22-'+code,water:'Cwt',waterRange:[600,800],temperature:[973,1123],pressure:[3,10],stress:[21,243]});
}

const olNote=['干橄榄石三项采用同一汇编。扩散项为 HZK11，晶界滑移的 V 取位错项的值。',
  'The dry suite uses HZK11 diffusion. Sliding assumes the dislocation activation volume.'];
laws.forEach((law,i)=>add(['ol-diff','ol-gbs','ol-dis'][i],'ol',dry,null,law,'WH23','Table 1',olNote,
  {map:'olivine',strength:i===2,source:'table'}));
const wetOlBounds={temperature:[1473,1573],pressure:[.1,.45]};
for (const [calibration,set] of Object.entries(wetOlivine)) {
  const wh=calibration==='WH23';
  const note=wh?['按更新的红外标定输入 H/10⁶ Si。更新系数 β = 3.5，扩散项 V = 1.9。','Enter H/10⁶ Si using the updated infrared calibration (β = 3.5). Diffusion uses V = 1.9.']:
    ['恒定含水量拟合，沿用 HK03 标定。与 WH23 使用不同的红外标定。','Constant water content on the HK03 calibration. WH23 uses a different infrared calibration.'];
  set.forEach((law,i)=>add('ol-'+calibration+'-'+i,'ol',['湿 · '+calibration,'Wet · '+calibration],null,law,
    calibration+(i?' MK00b':' MK00a'),wh?'Table 1 · Eq. 5':'Table 1 · constant Cₒₕ',note,
    {map:'wet-olivine',calibration,water:'COH',source:'table',...wetOlBounds}));
}
add('ol-hk-diff','ol',['干 · HK03 版本','Dry · HK03 version'],'diffusion',power(1.5e9,1,375,3,{V:6}),'WH23 HK03','Table 1 · HK03',
  ['WH23 表列的另一套干扩散系数。请勿与 HZK11 扩散项相加。','Alternative dry diffusion fit in WH23. Do not add it to the HZK11 term.'],{source:'table'});
add('ol-f-diff','ol',['湿 · HK03','Wet · HK03'],'diffusion',power(2.5e7,1,375,3,{r:1,V:20}),'HK03 BD08','Table 1 · constant fH₂O',
  ['水逸度拟合，采用原表 V = 0–20 cm³/mol 的上限。','Constant-fugacity calibration. V is the upper limit of 0–20 cm³/mol.'],
  {geo:'diff82',source:'table'});
add('ol-f-dis','ol',['湿 · HK03','Wet · HK03'],'dislocation',power(1600,3.5,520,0,{r:1.2,V:22}),'HK03 BD08','Table 1 · constant fH₂O',
  ['本项用水逸度。与同文的恒定含水量拟合择一使用。','Uses water fugacity. An alternative to the constant-water-content calibration.'],
  {geo:'dis464',source:'table'});
add('ol-f-kj','ol',['湿 · 开放体系','Wet · open system'],'dislocation',power(10**2.9,3,470,0,{r:1.2,V:24}),'KJ03 BD08','Table 3 · Suppl. Table 1',
  ['取原表 log₁₀ A = 2.9。GeoParams 指出其预测比文中实验数据高约 0.2 个对数单位。','Published log₁₀ A = 2.9. GeoParams reports an offset of about +0.2 log units from the experiments.'],
  {geo:'dis699',source:'table'});
add('ol-disgbs','ol',['高压 · DisGBS','High P · DisGBS'],'gbs',power(10**1.11,3,423,1,{r:1.25,V:17.6}),'O15','Eq. 2 · Fig. 3',
  ['位错调节的晶界滑移。原式粒径用 m，改用 μm 后 log₁₀ A 增加 6。1273 K 的变形机制可能已改变。','Dislocation-accommodated sliding. Add 6 to log₁₀ A to use μm instead of m. The 1273 K tests may reflect another mechanism.'],
  {temperature:[1323,1473],pressure:[1.5,6.7],geo:'diff451',original:'log₁₀ A = −4.89 ± 0.24 (d in m), n = 3.0 ± 0.3, Q = 423 ± 56, V = 17.6 ± 0.8'});
add('ol-faul','ol',['干 · 无熔体','Dry · melt-free'],'diffusion',power(2e10,1.37,484,3),'FJ07','Eq. 2 · §32',
  ['溶胶–凝胶合成的 Fo₉₀ 集合体。采用正文拟合的 n = 1.37。','Sol-gel Fo₉₀ aggregates. Uses the fitted n = 1.37.'],
  {geo:'diff169',temperature:[1423,1633],fixedP:.3,size:[3,6],stress:[15,210]});
add('ol-kj','ol',['干 · 开放体系','Dry · open system'],'dislocation',power(10**6.1,3,510,0,{V:14}),
  'KJ03 BD08','Table 3 · Suppl. Table 1',['干样，开放体系参数。','Dry open-system calibration.'],{source:'table'});
add('ol-mei-diff','ol',['湿 · 水逸度','Wet · fugacity'],'diffusion',power(4.8e4,1.1,295,3,{r:1,V:20}),
  'MK00a','Eq. 4 · §4.1',['采用 V = 20 的拟合，输入水逸度。','Fit for V = 20, using water fugacity.'],{geo:'diff53',...wetOlBounds});
add('ol-mei-dis','ol',['湿 · 高应力','Wet · high stress'],'bulk',power(1.5e3,3,470,0,{r:.98,V:20}),
  'MK00b','Eq. 2',['高应力段拟合包含扩散贡献，不能再叠加扩散项。','High-stress fit includes a diffusion contribution. Do not add diffusion again.'],
  {geo:'dis641',...wetOlBounds,stress:[120,null]});

// Ghosh et al. (2022), Eq. 4 and the alternative r immediately below it.
// Use the numerical fugacity in MPa, independently of confining pressure.
for(const alt of [false,true]) add(alt?'qt-ghosh-r092':'qt-ghosh','qt',
  ['加水 · Tana · r = '+(alt?'0.92':'1'),'Wet · Tana · r = '+(alt?'0.92':'1')],'mixed',
  power(alt?2.83e-9:1.56e-9,2,110,0,{r:alt ? .92 : 1}),'G22',alt?'After Eq. 4 · r = 0.92':'Eq. 4 · Tables 2a–b',
  [ '奥尔良大学 ISTO 恒载实验，Tana 石英岩约 200 μm，添加 0.1 wt% H₂O。位错滑移与晶界过程共同作用。水逸度由用户指定，原文以压力和温度求取。两套 r 共用实验。'+(alt?'此为文中备选值。':''),
    'ISTO, Université d’Orléans. Constant-load Tana quartzite, ~200 μm, 0.1 wt% added H₂O. Glide accommodated by boundary processes. Enter fugacity separately. The authors calculated it from P and T. Both r values use the same experiments.'+(alt?' Alternative value.':'')],
  {fixedP:1,temperature:[1023.15,1173.15],stress:[39.83,312.75],rate:[8.47e-8,2.29e-6],
    original:alt?'A = 2.83 × 10⁻⁹, r = 0.92':'A = 1.56 × 10⁻⁹, r = 1',
    ...(alt?{scenario:true}:{sampleTable:'Tables 2a–b'})});
add('qz-gss','qz',['热压 · 巴西石英','Hot-pressed · Brazil'],null,quartz[0],'RB04gss','§4.1 · JSG 26, 2011–2023',
  ['固定 n = 1、p = 2。含水条件与晶内塑性实验不同。GeoParams 复核认为原式比部分实测值慢约 0.4 个对数单位，仍在拟合误差内。','Fixed n = 1 and p = 2. Water conditions differ from the intracrystalline study. GeoParams reports an offset of about −0.4 log units for part of the data, within the fit uncertainty.'],
  {map:'quartz',fixedP:.3,geo:'diff422',enthalpy:true,original:'log₁₀ A = −0.4 ± 2.1, H = 220 kJ/mol'});
add('qz-ic','qz',['热压 · 合成石英岩','Hot-pressed · synthetic'],null,quartz[1],'RB04ic','JSG 26 · 259–270',
  ['水逸度在原式中单独计入。','Water fugacity enters explicitly.'],{map:'quartz',fixedP:.3,temperature:[1273,1473],geo:'dis987'});
add('qz-fu','qz',['湿 · 细粒','Wet · fine-grained'],'mixed',power(10**-2.97,1.7,183,.51,{r:1}),
  'F18','Eq. 8',['高温段晶内与晶界过程共同作用。','High-temperature fit combining intracrystalline and boundary processes.'],
  {geo:'diff510',temperature:[1073,1223],size:[1.7,12],fixedP:1.5});
for(const low of [true,false]) add(low?'qz-low':'qz-high','qz',low?['湿 · 低压','Wet · low P']:['湿 · 高压','Wet · high P'],
  'dislocation',power(10**(low?-9.30:-7.9),low?3.5:2,low?118:77,0,{r:.49,V:2.59}),'Lu21','Table 2',
  low?['低压组 P < 0.56 GPa。','Low-pressure group at P < 0.56 GPa.']:['高压组 P = 0.7–1.6 GPa。','High-pressure group at P = 0.7–1.6 GPa.'],
  {pressure:low?[0,.56]:[.7,1.6],upperOpen:low,measure:'equivalent'});

for (const condition of ['dry','wet']) {
  const isWet=condition==='wet';
  const label=isWet?wet:dry;
  anorthite[condition].forEach((law,i)=>add('an-'+condition+'-'+i,'an',label,null,law,'RD00','Table 2',
    isWet?['合成钙长石，含水量 0.07 wt%，平均粒径 3.4 μm。','Synthetic anorthite, 0.07 wt% water and mean diameter 3.4 μm.']:
      ['合成钙长石，含水量 0.004 wt%，平均粒径 2.7 μm。','Synthetic anorthite, 0.004 wt% water and mean diameter 2.7 μm.'],
    {map:'plagioclase',condition,fixedP:.3,temperature:[1140,1480],stress:[30,600],rate:[2e-6,1e-3],geo:i?(isWet?'dis958':'dis929'):(isWet?'diff365':'diff336')}));
  for (const dis of [false,true]) {
    const fit=isWet ? power(10**(dis ? .2 : -.7),dis?3:1,dis?345:159,dis?0:3,{r:1,V:38}):
      power(10**(dis?12.7:12.1),dis?3:1,dis?641:460,dis?0:3,{V:24});
    add('an-06-'+condition+'-'+Number(dis),'an',isWet?['湿 · 含 PV','Wet · PV']:['干 · 含 PV','Dry · PV'],
      dis?'dislocation':'diffusion',fit,'R06 BD08','Table 5 · Suppl. Table 1',
      ['重新标定早期钙长石数据，含压力项。湿样用水逸度。','Refit of earlier anorthite experiments with pressure dependence. Wet fits use fugacity.'],{source:'table'});
  }
}
wetAlbite.forEach((term,i)=>add(i?'ab-wet-dis':'ab-wet-diff','ab',['湿 · Ab₁₀₀','Wet · Ab₁₀₀'],null,term,'RD04','Table 1 · p. 175 · Offerhaus et al. (2001)',
  ['0.2 wt% H₂O，含水效应已包含在汇编系数中。原试验范围待核。','Compiled at 0.2 wt% H₂O. Hydration is implicit. Original bounds unverified.'],
  {map:'wet-albite',composition:'Ab100',source:'table',original:i?'log₁₀ A = 3.4 ± 1.0, Q = 332 ± 23 kJ/mol':'log₁₀ A = 3.9 ± 1.1, Q = 193 ± 25 kJ/mol'}));
wetAn60.forEach((law,i)=>add(i?'pl-dis':'pl-diff','pl',['湿 · An₆₀','Wet · An₆₀'],null,law,'RD04','Table 1 · p. 175',
  ['合成拉长石（An₆₀），0.3 wt% H₂O。采用 Rybacki 与 Dresen 汇编的 Dimanov 等未发表数据。水的影响已包含在参数中。',
    'Synthetic labradorite (An₆₀), 0.3 wt% H₂O. Rybacki & Dresen tabulated unpublished data from Dimanov et al. Water content is implicit.'],
  {map:'wet-an60',composition:'An60',source:'table',geo:i?'dis1687':'diff540'}));
add('pl-bai24','pl',['湿 · 天然样品 · Griggs','Wet · natural · Griggs'],'dislocation',
  power(10**(-3.9),3,168),'Bai24','Abstract · wet plagioclase',
  ['天然斜长石加水后约含 0.29 wt% H₂O。Griggs 型装置轴向压缩，1 GPa 为稳定域实验围压。公式和范围据作者摘要，未确认 An 含量。1.5 GPa 涉及分解反应。不可直接与合成 An₆₀ 扩散项配对。',
   'Natural plagioclase with added water (≈0.29 wt% H₂O). Griggs-type axial compression at 1 GPa in the stability field. Equation and bounds from the abstract. An content unconfirmed. Breakdown occurs at 1.5 GPa. Do not pair with the synthetic An₆₀ diffusion fit.'],
  {fixedP:1,temperature:[973.15,1073.15],rate:[1e-6,1e-5]});

clinopyroxene.forEach((law,i)=>add(i?'cpx-dis':'cpx-diff','cpx',['干 · 热压','Dry · hot pressed'],null,law,
  'BM01 BD08','Eq. 5 · Suppl. Table 1',['热压单斜辉石岩的混合拟合，位错项 log₁₀ A = 10.8。','Mixed fit for hot-pressed clinopyroxenite with dislocation log₁₀ A = 10.8.'],
  {map:'clinopyroxene',temperature:[1373,1523],pressure:[.3,.43],source:'table'}));
add('cpx-natural','cpx',['干 · 天然粗粒','Dry · natural coarse'],'dislocation',power(10**9.8,4.7,760),'BM01 WH23',
  'WH23 · Table 1',['天然 Sleaford Bay 单斜辉石岩。','Natural Sleaford Bay clinopyroxenite.'],{temperature:[1373,1523],pressure:[.3,.43],source:'table'});
add('cpx-hm','cpx',['干 · HM05','Dry · HM05'],'diffusion',power(10**23.5,1,760,3),'HM05 BD08',
  'Table 3 · Suppl. Table 1',['原式按剪切模量与参考粒径归一化，取汇编中的 MPa、μm 系数。','The compilation converts the modulus and grain-size normalization to MPa and μm.'],
  {temperature:[1398,1508],pressure:[.1,.3],source:'table'});
wetCpx.forEach((law,i)=>add(i?'cpx-wet-dis':'cpx-wet-diff','cpx',['水饱和','Water saturated'],null,law,
  (i?'CH06':'HM05')+' BD08','BD08 · Suppl. Table 1',
  ['只使用围压与水逸度配对值 150/140 或 300/280 MPa。两组实验独立标定。','Use the paired confinement/fugacity values 150/140 or 300/280 MPa. Fits are independent.'],
  {map:'wet-clinopyroxene',pair:true,temperature:i?[1373,1473]:[1321,1421],stress:i?[34,261]:null,source:'table'}));
for(const [map,terms] of Object.entries(diopside)) for(const law of terms) {
  const w=map==='wet-diopside', dis=law.id==='dislocation';
  add('di-'+(w?'wet':'dry')+(dis?'-dis':'-diff'),'di',w?wet:dry,null,law,
    'DD05 BD08','BD08 · Suppl. Table 1',
    dis?['按汇编取整的应力指数。实验为纯透辉石集合体。','Rounded exponent from the compilation for diopside aggregates.']:
      ['粒径项采用汇编重构值，原实验仅给出原料粒级，粒径效应有不确定性。','Reconstructed grain-size dependence in the compilation. The original particle-size classes add uncertainty.'],
    {map,composition:'DD05',fixedP:.3,temperature:[1323,1523],stress:[20,450],rate:[6.1e-7,7.5e-4],source:'table'});
}
add('di-jiang','di',['湿 · 低铁','Wet · Fe-poor'],'dislocation',power(10**6.9,2.2,442),'J26','Eq. 4 · Table 1',
  ['水饱和，围压约 300 MPa。水逸度范围窄，未单独拟合 r。','Water saturated at about 300 MPa. The narrow fugacity range did not constrain r.'],
  {temperature:[1373,1473],fixedP:.3,stress:[31,202],rate:[3e-6,5.4e-5],original:'log₁₀ A = 6.9 ± 0.5, n = 2.2 ± 0.6, Q = 442 ± 33'});
add('omp','omp',['Di₅₈Jd₄₂','Di₅₈Jd₄₂'],'dislocation',power(.01,3.5,310),'Z06 BD08','Eq. 4 · Suppl. Table 1',
  ['多晶绿辉石，汇编归于湿样。','Polycrystalline omphacite, classified as wet in the compilation.'],{temperature:[1300,1500],fixedP:3,source:'table'});
add('jadeite','jd',wet,'dislocation',power(Math.exp(-3.3),3.7,326),'Or06','Eq. 1 · §36',
  ['湿合成硬玉，原文 ln A = −3.3，按自然对数还原 A。','Wet synthetic jadeite. The original reports ln A = −3.3, so A = exp(−3.3).'],
  {temperature:[1073,1373],fixedP:2.5,rate:[2e-6,4e-4],original:'ln A = −3.3 ± 2.0, n = 3.7 ± 0.4, Q = 326 ± 27'});

for(const constraint of ['rheological','microstructural']) for (const T of [1473,1523]){
  const rheo=constraint==='rheological';
  add('opx-'+(rheo?'r':'m')+T,'opx',[rheo?'干 · 流变约束':'干 · 显微约束',rheo?'Dry · rheological':'Dry · fabric'],null,
    orthopyroxene(T,constraint)[0],'BS14','Table 1 · Eqs. 5, 8',
    ['C(T) 已含温度效应。原作者以 °C + 273 近似换算。两种约束均为估算，分别使用。','C(T) includes temperature. The authors used °C + 273. The constraints are alternative estimates.'],
    {map:'orthopyroxene',constraint,fixedT:T,fixedP:.45,R:8.31446,source:'estimate'});
}
add('opx-dis','opx',['干 · Lawlis','Dry · Lawlis'],null,orthopyroxene(1523,'rheological')[1],'BS14','Table 1 · Eq. 3',
  ['文中转引 Lawlis（1998）。H = 600 kJ/mol，已含压力效应。','Lawlis (1998) as reported by Bruijn and Skemer. H = 600 kJ/mol includes the pressure effect.'],
  {map:'orthopyroxene',temperature:[1473,1523],fixedP:.45,R:8.31446,enthalpy:true,source:'table'});
add('opx-by','opx',['干 · En','Dry · En'],'dislocation',power(10**8.6,3,600),'B16 WH23','WH23 · Table 1',
  ['仅取斜方顽火辉石稳定域。','Only the orthoenstatite stability field.'],{fixedP:.45,temperature:[1473,1573],source:'table'});
add('opx-zhang-diff','opx',['湿 · 实验','Wet · experiments'],null,wetOpx(20)[0],'ZH17','Eq. 2',
  ['含水顽火辉石，平均粒径约 6 μm。水逸度按 MPa 代入。','Hydrous enstatite, mean diameter about 6 μm. Enter fugacity in MPa.'],
  {temperature:[1323,1573],pressure:[3.8,6.3]});
add('opx-zhang-dis','opx',['湿 · 实验','Wet · experiments'],'dislocation',power(1.1e11,3,603),'ZH20 BC21','BC21 · Table S1',
  ['0.3 GPa 水饱和实验的原始拟合，含水效应包含在 A 内。','Original water-saturated fit at 0.3 GPa, with water included in A.'],
  {temperature:[1373,1473],fixedP:.3,source:'table'});
const opxScenario={map:'wet-orthopyroxene',fixedT:1593.15,fixedP:4.6,source:'scenario'};
add('opx-wet-diff','opx',['湿 · H69-15F','Wet · H69-15F'],null,wetOpx(20)[0],'ZH17 BC21','Eq. 2 · Table S1',
  ['H69-15F 的估计水逸度为 100 GPa，换算为 100000 MPa。温度超出原实验。','Estimated fugacity 100 GPa = 100000 MPa. Temperature exceeds the original experiments.'],
  {...opxScenario,fixedF:1e5,temperature:[1323,1573]});
for(const V of [10,20,30]) add('opx-v'+V,'opx',['湿 · 假设 V = '+V,'Wet · assumed V = '+V],null,wetOpx(V)[1],'ZH20 BC21','Fig. 11 · Table S1',
  ['从 0.3 GPa 外推，V 为假设值，温度亦超出原实验。只比较情景，不叠加。','Extrapolated from 0.3 GPa and beyond experimental T. Compare the assumed volumes separately.'],
  {...opxScenario,temperature:[1373,1473]});

const calciteNames=[['扩散项','Diffusion term'],['细粒 · d ≤ 200','Fine · d ≤ 200'],['粗粒 · d ≥ 30','Coarse · d ≥ 30']];
calciteTerms.forEach((term,i)=>add(['cal-diff','cal-fine','cal-coarse'][i],'cal',calciteNames[i],i?'dislocation':'diffusion',term,
  'GH25','Table 5 · Eqs. 6–11',
  ['σ 为等效应力。输入 MgCO₃ 摩尔分数，三项均假定 Q = 200 kJ/mol。30–200 μm 内含两个位错项，端点归入中间段。','Equivalent stress. Enter the MgCO₃ mole fraction. Q = 200 kJ/mol assumed throughout. Both dislocation terms apply from 30 through 200 μm.'],
  {map:'calcite',measure:'equivalent',normalized:true,temperature:[1073,1073],activeSize:[null,[1,200],[30,10000]][i],mgRange:i===2?[.000013,.023974]:[.07,.17]}));

for(const [code,mech,A,n,E,p,V,T,pressure] of [
  ['ltp','ltp',7.44e-41,19.7,233,0,34,773,[3.4,6.6]],
  ['diff','diffusion',9.75e4,1.1,209,3,2,1023,[.76,6.3]],
  ['dis','dislocation',3.81e8,3,410,0,10,1173,[2.9,7.5]]
]) add('mag-'+code,'mag',['内华达','Nevada'],mech,power(A,n,E,p,{V}),'MI19 MG14','Table 4 · Eq. 4',
  ['P 为有效压力，表中单位依式 4 和 m 统一。温压提示对应测定活化体积的实验。','Use effective pressure. Units follow Eq. 4 and m. Window refers to activation-volume experiments.'],
  {temperature:[T,T],pressure,effectiveP:true});
const fixedBrg={map:'bridgmanite',fixedT:1900,fixedP:25};
add('brg-diff','brg',['晶格 + 晶界','Lattice + GB'],'diffusion',{n:1,transport:bridgmaniteDiffusion},'T22 Y00','Eq. 2',
  ['两种扩散通道相加，粒径指数分别为 2 和 3。摩尔体积由 BurnMan 3.2.0 估算。','Sum of two diffusion paths with size exponents 2 and 3. Molar volume estimated using BurnMan 3.2.0.'],fixedBrg);
for(const {n,logA,H} of bridgmaniteFits) add('brg-'+n,'brg',['D111 · n = '+n,'D111 · n = '+n],'dislocation',
  power(10**(logA-3*n),n,H),'T22','Eq. 1 · Tables S1–S2',
  ['同一组 D111 实验的两套拟合。1900 K 高于实验温度，低于 900 MPa 的预测也涉及外推。原式用 GPa，换成 MPa 后 log₁₀ A 减去 3n。','Two fits to the same D111 experiments. The 1900 K slice and stresses below 900 MPa are extrapolations. Subtract 3n from log₁₀ A to convert GPa to MPa.'],
  {...fixedBrg,enthalpy:true,temperature:[1473,1673],pressure:[22.6,27.8],stress:[900,4500],rate:[2.9e-6,1.5e-4],
    original:'log₁₀ A = '+logA+' ± '+(n===3?'2.0':'2.1')+' (GPa⁻ⁿ s⁻¹), H = '+H+' ± '+(n===3?59:64)+' kJ/mol'});
add('anh','anh',['压痕','Indentation'],'bulk',power(4.8e-19*10**(6*3.9),3.9,338),'D14','Eq. 4 · Table 1',
  ['压痕换算单轴参考应力，取式 4 与摘要的 338 kJ/mol。原文结论段数字不一致。','Indentation converted to uniaxial reference stress. Eq. 4 and the abstract give 338 kJ/mol. The conclusion differs.'],
  {measure:'indent',temperature:[981.15,1193.15],stress:[7,30],rate:[6.4e-9,1.2e-4],fixedP:.000101325,original:'A = 4.8 × 10⁻¹⁹ Pa⁻³·⁹ s⁻¹'});

// Natural logarithms in Table 2. Row 12 of the Ji et al. pyroxene group
// labels the jadeite endmember En. The original table identifies it as jd.
for(const [code,mineral,name,lnA,n,Q,T,stress,rate,error] of [
  ['di','di','Di₁₀₀',-29.6,8.1,391,[882,1127],[497,1647],[1.1e-6,7.9e-5],[4.8,1.5,79]],
  ['75','omp','Di₇₅Jd₂₅',-10.3,5.5,414,[887,1114],[450,2024],[1.1e-6,1.5e-5],[3.2,1.9,136]],
  ['50','omp','Di₅₀Jd₅₀',-4.7,3.5,323,[900,1105],[410,2700],[1.1e-6,8.5e-5],[1.1,.2,18]],
  ['jd','jd','Jd₁₀₀',3.5,4.2,413,[907,1108],[50,1037],[1.1e-6,7.5e-5],[6.3,.8,79]]
]) add('mo-'+code,mineral,[name,name],'bulk',power(Math.exp(lnA),n,Q),'Mo10','Eq. 1 · Tables 1–2 · pp. 926, 930, 936',
  ['合成辉石，取表 2 的经验幂律。作者指出不宜可靠外推到地质条件。仅显示实验温度和应力范围内的预测。',
   'Synthetic pyroxene. The authors caution against extrapolating these empirical fits to geological conditions. Predictions are restricted to reported temperatures and stresses.'],
  {temperature:T.map(c=>c+273.15),fixedP:2.5,stress,rate,limitedT:true,limitedStress:true,
    original:'ln A = '+lnA+' ± '+error[0]+', n′ = '+n+' ± '+error[1]+', Q = '+Q+' ± '+error[2]+' kJ/mol'});

// Whole-rock fits are separate from monomineralic terms. A bulk stress
// exponent alone is insufficient evidence to assign a microscopic mechanism.
for(const w of [true,false]) add('qt-koch-'+(w?'wet':'dry'),'qt',w?['湿 · Simpson','Wet · Simpson']:['原样 · Simpson','As received · Simpson'],
  'bulk',w?power(5.05e-6,2.61,145):power(1.16e-7,2.72,134),'Ko89','Abstract · p. 13975',
  ['α 石英稳定域。原文的干样为原样，湿样的水来自围压介质中滑石脱水。采用原文的活化焓和未取整的 n。','α-quartz field. Dry denotes as-received samples. Talc dehydration supplied water to the wet samples. Uses the reported enthalpy and unrounded n.'],
  {enthalpy:true,temperature:[1023.15,1173.15],pressure:[1,1.25],rate:[1e-7,1e-4],
    original:w?'n = 2.61 ± 0.15, H = 145 ± 17 kJ/mol':'n = 2.72 ± 0.19, H = 134 ± 32 kJ/mol'});
// Hansen (1982) gives MPa, seconds and kcal/mol. Eq. 11 pools all three
// isotherms. The similar CT87 and Table 18 coefficients need source review.
for(const [key,material,variant,A,n,Q,eq,temperature,stress,note] of [
  ['gr-h82-dry','gr',['干 · Westerly 全温区','Dry · Westerly pooled'],2.6e-9,3.4,33.3,11,[833.15,1033.15],null,
    ['560、660、760°C 联合拟合，低温偏差较大。表 18 与正文的高温应力指数有差异。','Pooled 560, 660 and 760°C fit with larger deviations at low T. The high-T stress exponent differs between Table 18 and the text.']],
  ['gr-h82-wet','gr',['湿 · Westerly','Wet · Westerly'],2e-4,1.9,33.6,13,[833.15,1033.15],null,
    ['湿样的半脆性蠕变。含水条件隐含在拟合中。','Semibrittle creep of wet specimens. Hydration is implicit in this fit.']],
  ['qt-h82-dry','qt',['干 · Quadrant 与 Sioux','Dry · Quadrant and Sioux'],2.5e-7,2.3,26,14,[838.15,1033.15],null,
    ['合并两种石英岩。标注主要等温组约 565、660、760°C，表 13 另有其他温度的试次，离散较大。','Pooled quartzites. Bounds mark the main isotherms near 565, 660 and 760°C. Table 13 includes additional temperatures. Considerable scatter.']],
  ['dior-h82','dior',['湿 · 滑石脱水','Wet · talc dehydration'],.035,2.3,50.6,16,[1031.15,1319.15],[110,860],
    ['滑石围压介质脱水供水，无包套。最高温 1046°C 试次偏离拟合。','Unjacketed samples with water available from the talc medium. The 1046°C run departs from the fit.']]
]){
  add(key,material,variant,'bulk',power(A,n,Q*4.184),'H82','Eq. '+eq+(eq===11?' · p. 85 · Fig. 20':' · Table 18'),note,
    {composition:key,temperature,stress,fixedP:1,original:'Q = '+Q+' kcal/mol × 4.184'});
}

// Tokle, Hirth & Stünitz (2023), Fig. 15 and p. 14. These are refits
// of earlier mechanical data, independent of the quartz–mica shear tests.
const msScope=['白云母单晶，与 (001) 成 45° 加载，[310] 与 [010] 滑移。','Muscovite single crystals loaded at 45° to (001), [310] and [010] slip. '];
add('ms-power','mica',['白云母 · 高应力幂律','Muscovite · high-stress power law'],'intracrystalline',power(2e-40,25,45),
  'Tok23','p. 14 · Fig. 15a · Mares & Kronenberg (1993)',
  [msScope[0]+'高应力近似。和指数式使用相同数据，不叠加。',msScope[1]+'High-stress approximation. Alternative to the exponential fit to the same data.'],
  {composition:'Ms',temperature:[303.15,673.15]});
for(const [key,variant,C,expSlope,Q,lo,source] of [
  ['ms-exp',['白云母 · 指数式','Muscovite · exponential'],1e-12,.5,47,30,'15a · Mares & Kronenberg (1993)'],
  ['bt-easy',['黑云母 · 易滑方向','Biotite · easy slip'],4e-9,.41,82,20,'15b · Kronenberg et al. (1990)'],
  ['bt-hard',['黑云母 · 难滑方向','Biotite · hard slip'],2e-12,.41,82,20,'15b · Kronenberg et al. (1990)'],
  ['msch-x45z',['天然 · x45z','Natural · x45z'],6e-15,.15,89,25,'15c · Shea & Kronenberg (1992)']
]){
  const rock=key==='msch-x45z',ms=key==='ms-exp';
  add(key,rock?'msch':'mica',variant,rock?'bulk':'intracrystalline',power(C,2,Q,0,{expSlope}),'Tok23','p. 14 · Fig. '+source,
    [(ms?msScope[0]:'')+'图 15 旧数据复拟。温区为图示范围，围压不一。σ² 为前因子，表观应力指数随应力变化。不同取向或拟合不能相加。',
     (ms?msScope[1]:'')+'Refit of earlier data. Temperature span from Fig. 15, with variable confinement. The σ² prefactor does not imply constant stress sensitivity. Do not sum orientations or fits.'],
    {temperature:[lo+273.15,673.15],composition:ms?'Ms':key,original:'C = '+C+' MPa⁻² s⁻¹, α = '+expSlope+' MPa⁻¹'});
}

// Hansen reports the energy in kcal/mol, not kJ/mol. Keep his two-temperature fit separate from the EOS abstract.
add('qt-hansen','qt',['湿 · Quadrant','Wet · Quadrant'],'bulk',power(.035,1.9,41.3*4.184),'H82','p. 140 · Eq. 15 · Tables 18–19',
  ['真空浸水 0.03 wt%。仅用 660 和 760 °C 的数据拟合。560 °C 的实验偏离该关系。','Vacuum impregnated with 0.03 wt% water. Only the 660 and 760 °C data entered this fit. The 560 °C runs depart from it.'],
  {temperature:[933.15,1033.15],limitedT:true,fixedP:1,original:'K = 3.5 × 10⁻² MPa⁻¹·⁹ s⁻¹, Q = 41.3 kcal/mol'});
add('qt-li','qt',['天然 · 崇山剪切带','Natural · Chongshan'],'bulk',power(7.18e-7,4,184),'Li20','Abstract · microboudinage',
  ['由电气石显微布丁构造和变形史反演石英岩强度。300–450 °C 是天然样品的构造背景。','Quartzite inferred from tourmaline microboudins and deformation history. The 300–450 °C range describes the natural setting.'],
  {source:'inversion',temperature:[573.15,723.15],original:'A = 7.180 × 10⁻⁷ MPa⁻⁴ s⁻¹'});
add('qt-hirth','qt',['湿 · 强度剖面','Wet · strength profile'],'dislocation',strengthQuartz,'HT01 BD08','Eq. 2 · Suppl. Table 1',
  ['岩石圈强度剖面固定 fH₂O = 100 MPa。此处用原始 A 并显式乘以水逸度。','The strength profile uses fH₂O = 100 MPa. Here the original A is multiplied by fugacity explicitly.'],
  {strength:true,source:'table'});
for(const high of [true,false]) add(high?'qt-basal':'qt-prism','qt',high?['湿 · 高应力','Wet · high stress']:['湿 · 低应力','Wet · low stress'],
  high?'dislocation':'mixed',high?power(1.1e-12,3,115,0,{r:1.2}):power(1.75e-12,4,125,0,{r:1}),
  'To19','Table 1 · Extrapolated fit',high?['低温高应力端，基面 ⟨a⟩ 组构。','Low T and high stress, basal ⟨a⟩ fabrics.']:
    ['高温低应力端，柱面 ⟨a⟩ 组构。作者讨论了晶界滑移的可能贡献。','High T and low stress, prism ⟨a⟩ fabrics. The study discusses a contribution from sliding.'],
  {geo:high?'dis1103':'dis1131',measure:'equivalent',scenario:true});
for(const drySample of [true,false]) {
  const [id,a,n,kcal]=drySample?['W-292',1.37,2.8,44]:['W-291',.63,2.4,39];
  add('qt-'+id,'qt',drySample?['干 · Heavitree','Dry · Heavitree']:['原样 · Heavitree','As-is · Heavitree'],'bulk',
    power(a*100**(-n),n,kcal*4.184),'Ja84','Table 1 · '+id,
    ['采用单个试样的蠕变拟合，有别于摘要的综合结果。W-292 真空干燥，W-291 未干燥且未加水。','Individual creep fit, distinct from the abstract summary. W-292 was vacuum dried. W-291 was untreated, without added water.'],
    {geo:drySample?'dis1045':'dis1074',fixedP:1.5,temperature:[drySample?973.15:1123.15,1323.15],
      original:'A = '+a+' kbar^−'+n+' s⁻¹, Q = '+kcal+' kcal/mol'});
}
add('qt-gt','qt',['Black Hills · 无熔体','Black Hills · melt-free'],'dislocation',power(1.1e-4,4,223),'GT95','Table 3',
  ['Griggs 熔盐组装，原报告差应力，未作后续修正。','Griggs molten-salt cell. Original differential stress before later corrections.'],{geo:'dis1433',fixedP:1.5});
add('qt-melt','qt',['Black Hills · 含熔体','Black Hills · melt'],'bulk',power(1.8e-8,4,137),'GT95','Table 3 · Fig. 8a',
  ['1–2% 熔体，原报告差应力。','1–2% melt, originally reported differential stress.'],{geo:'dis1461'});
add('qt-corr','qt',['Black Hills · 校正','Black Hills · corrected'],'dislocation',power(5.1e-4,4,223),'HK10 GT95','p. 29',
  ['采用 Holyoke 与 Kronenberg 发表的校正系数。与原拟合共用实验，不可相加。','Published correction by Holyoke and Kronenberg. Shares data with the original fit.'],{geo:'dis1489',fixedP:1.5});
add('dun-aheim','dun',['湿 · Åheim','Wet · Åheim'],'bulk',power(10**2.62,4.48,498),'Ch80 CP81','Eq. 4.1 · Table 4.3 / Abstract',
  ['Åheim 湿纯橄岩，平均粒径 900 μm，恒应变率，高应力段。Q 已含压力项。','Wet Åheim dunite, 900 μm mean grain size, high-stress constant-rate fit. Effective Q includes pressure.'],
  {fixedP:.3,stress:[100,null],original:'log₁₀ A = 2.62 ± 0.18, n = 4.48 ± 0.31, Q = 498 ± 38 kJ/mol (95%)'});
for (const high of [true,false]) add(high?'dun-high':'dun-low','dun',high?['湿 · 高应力','Wet · high stress']:['湿 · 低应力','Wet · low stress'],
  'bulk',high?power(10**3.98,3.35,444):power(10**3.88,2.44,386),'CP81 Ch80','Table IV / Table 4.3 · Anita Bay',
  high?['Anita Bay 纯橄岩，恒应变率实验，约 100 MPa 以上。','Anita Bay, constant-rate tests above about 100 MPa.']:
    ['Anita Bay 纯橄岩，应力松弛实验，约 100 MPa 以下，Q 可能偏高。','Anita Bay, relaxation below about 100 MPa. Q may be high.'],
  {geo:high?'dis1307':'dis1341',fixedP:.3,stress:high?[100,null]:[null,100]});
add('dun-dry','dun',['干 · 两产地','Dry · pooled'],'bulk',power(10**4.46,3.6,535),'CP84','Table 3',
  ['Anita Bay 和 Åheim 两种预干燥样品联合回归。','Pooled regression for predried Anita Bay and Åheim samples.'],{geo:'dis1375',temperature:[1473,1673],fixedP:.3,rate:[1e-6,1e-4]});
add('granite','gr',['干 · Westerly','Dry · Westerly'],'bulk',power(10**-5.7,3.3,186.5),'CT87','Table 4',
  ['Carter 与 Tsenn 汇编的 Westerly 花岗岩干样。数值接近 Hansen（1982）表 18，原始拟合出处待核。','Dry Westerly fit compiled by Carter and Tsenn. Values are close to Hansen (1982) Table 18. The original regression remains to be verified.'],{geo:'dis346'});
add('db-old','db',['Maryland · 原样','Maryland · as received'],'bulk',power(.0612,3.05,276),'C82 CT87','p. 6789 · Table 4',
  ['原样，与严格预干燥的样品分开比较。','As-received specimens. Compare separately with predried material.'],{geo:'dis189',temperature:[1173,1273]});
for (const md of [true,false]) add(md?'db-md':'db-col','db',md?['干 · Maryland','Dry · Maryland']:['干 · Columbia','Dry · Columbia'],
  'dislocation',power(md?8:190,4.7,485),'M98','p. 980',
  ['两种干辉绿岩采用共同的 n 和 Q，A 反映矿物比例等差异。','The dry diabases share n and Q. Their prefactors reflect differences including modal composition.'],
  md?{geo:'dis255'}:{geo:'dis1659',temperature:[1213,1313],pressure:[.4,.45]});
add('gab-wilks','gab',['Stillwater · 微辉长岩','Stillwater · microgabbro'],'bulk',power(5e9,3.4,497),'Wi91 WC90','p. 81 · Fig. 19c · Table 1',
  ['博士论文给出初步稳态拟合。样品含 65% 斜长石、24% 单斜辉石、9% 氧化物及各 1% 黑云母、橄榄石。原图用 H。','Preliminary steady-state fit in the thesis. 65% plagioclase, 24% clinopyroxene, 9% oxides, 1% each biotite and olivine. Energy reported as H.'],
  {enthalpy:true,temperature:[1023.15,1173.15]});
add('gab-he-mid','gab',['攀枝花 · 900–950 °C','Panzhihua · 900–950 °C'],'bulk',power(1.5e8,6.4,720),'He03','p. 733 · Eq. 3 · Table 2',
  ['机械双晶和位错滑移。950 °C 可见少量熔体。摘要和表 2 列 ±61，正文列 ±12，式 3 的中心值为 720 kJ/mol。','Mechanical twinning and glide. Melt detected at 950 °C. The abstract and Table 2 give ±61, the text ±12. Eq. 3 uses 720 kJ/mol.'],
  {fixedP:.45,temperature:[1173.15,1223.15],limitedT:true,stress:[516.90,1317.35],limitedStress:true,rate:[3.1e-6,1e-4]});
add('gab-he-hot','gab',['攀枝花 · 1000–1150 °C','Panzhihua · 1000–1150 °C'],'dislocation',power(5.8e12,4.1,699),'He03','p. 733 · Eq. 4 · Table 2',
  ['位错滑移和攀移，伴少量部分熔融。熔体含量在 1000 °C 低于 0.5%，在 1150 °C 低于 5%。','Glide and climb with minor melting. Melt fractions below 0.5% at 1000 °C and below 5% at 1150 °C.'],
  {fixedP:.5,temperature:[1273.15,1423.15],limitedT:true,stress:[71.5,731],limitedStress:true,rate:[6.3e-6,1e-4],original:'Q = 699 ± 55 kJ/mol'});
add('gab','gab',['干 · 约 1% 熔体','Dry · ~1% melt'],'dislocation',power(10**10.3,4,644),'Z12','Eq. 5 · Table 1',
  ['细粒辉长岩，300 MPa 气体围压。系数已校正随时间增加的熔体效应，代表约 1 vol% 熔体。','Fine-grained gabbro at 300 MPa. Fit corrected for progressive melting and referenced to about 1 vol% melt.'],
  {fixedP:.3,temperature:[1223.15,1423.15],stress:[25,510],rate:[6.7e-8,2.3e-4],original:'log₁₀ A = 10.3 ± 0.4, n = 4.0 ± 0.3, Q = 644 ± 75'});
const fangshan={effectiveP:true,limitedT:true,pressure:[.05,.3],rate:[1e-6,2e-4]};
add('dol-ltp','dol',['房山 · 低温','Fangshan · low T'],'ltp',{lnRate0:-76.66,alpha:.0806},'Li21','Abstract · Regime 1',
  ['房山白云岩，粒径 113 ± 42 μm。指数律不含温度项，仅限 27–500 °C。实验有效围压 50–300 MPa。','Fangshan dolomite, 113 ± 42 μm. Temperature-independent exponential law restricted to 27–500 °C. Effective confinement 50–300 MPa.'],
  {...fangshan,temperature:[300.15,773.15],original:'ln ε̇₀ = −76.66 ± 6.24, α = 0.0806 ± 0.0078 MPa⁻¹'});
add('dol-dis','dol',['房山 · 高温','Fangshan · high T'],'dislocation',power(10**3.48,4.75,436),'Li21','Abstract · Regime 2',
  ['房山白云岩，粒径 113 ± 42 μm，有效围压 50–300 MPa。800 °C 以上的高温拟合。500–800 °C 为过渡区。','Fangshan dolomite, 113 ± 42 μm, effective confinement 50–300 MPa. High-temperature fit from 800 °C. Transitional regime at 500–800 °C.'],
  {...fangshan,temperature:[1073.15,1173.15],original:'log₁₀ A = 3.48 ± 1.41, n = 4.75 ± 0.58, Q = 436 ± 54'});
add('gra-wang12','gra',['基性 · 0.16–0.28 wt% H₂O','Mafic · 0.16–0.28 wt% H₂O'],'dislocation',power(1e-2,3.2,244),'Wa12','Abstract · axial deformation',
  ['重制样品不含含水矿物，辉石与斜长石含溶解水。原文含 14% 斜方辉石。','Reconstituted rock without hydrous minerals. Pyroxene and plagioclase contain dissolved water. Includes 14% orthopyroxene.'],
  {pressure:[1.1,1.2],original:'log₁₀ A = −2.0 ± 1.6, n = 3.2 ± 0.4, Q = 244 ± 35 kJ/mol'});
add('gra-zhou17','gra',['湿 · 1050–1100 °C','Wet · 1050–1100 °C'],'bulk',power(10**1.3,5.7,525),'Zh17','Abstract · MT',
  ['中温段，晶界迁移重结晶。含水约 0.17 wt%。不能外推到高温部分熔融和反应段。','Intermediate regime, grain boundary migration recrystallization. About 0.17 wt% water. Excludes the hotter melting and reaction regime.'],
  {fixedP:.3,temperature:[1323.15,1373.15],limitedT:true,original:'log₁₀ A = 1.3, n = 5.7 ± 0.1, Q = 525 ± 34 kJ/mol'});
add('gra-f','gra',['长英质 · Adirondack','Felsic · Adirondack'],'bulk',power(.008,3.1,243),'WC90','Fig. 6A · Table 2',
  ['天然长英质麻粒岩，稳态数据。','Steady-state data for natural felsic granulite.'],{geo:'dis1573',temperature:[973,1173],fixedP:1});
add('gra-m','gra',['过渡型 · Pikwitonei','Transitional · Pikwitonei'],'bulk',power(1.4e4,4.2,445),'WC90 Wi91','Fig. 6B · Table 2 / Wilks (1991), Fig. 19b',
  ['过渡型偏基性麻粒岩，作者视为初步拟合。约 800 °C 以上可发生应变软化。','Preliminary fit for transitional mafic granulite. Strain softening occurs above about 800 °C.'],{geo:'dis285',pressure:[.8,1]});
add('gra-wen','gra',['长英质 · 合成','Felsic · synthetic'],'bulk',power(10**-4.4,4.2,260),'W21','p. 5 · Table 1',
  ['合成样品含 65% 斜长石。采用原刊系数，GeoParams 指出相对表 1 数据预测约快一倍。','Synthetic sample with 65% plagioclase. Published prefactor retained. GeoParams reports rates about twice the Table 1 data.'],
  {geo:'dis1601',temperature:[1100,1200],fixedP:1});
add('amp','amp',['合成','Synthetic'],'bulk',power(1.1e-4,3.7,244),'HC90','p. 139 · Table 3',
  ['仅限 650–850 °C 塑性段，排除断裂实验。','Plastic regime at 650–850 °C, excluding faulted runs.'],{geo:'dis1715',temperature:[923,1123],fixedP:1});
add('amp-wang','amp',['石榴角闪岩 · 80 wt% Amp','Garnet amphibolite · 80 wt% Amp'],'dislocation',
  power(10**-6.2,3.1,154),'W23','§2.3 · Eq. 1 · Fig. 3',
  ['80 wt% 钙质角闪石（韭闪石）与 20 wt% 石榴子石。轴向压缩，以峰值应力拟合，排除含贯通裂纹的 GA332。与 2026 年表 S1 的 Hbl 模型输入区分。','Axial compression of 80 wt% calcic amphibole (pargasite) and 20 wt% garnet. Peak stresses, excluding fractured GA332. The 2026 Table S1 Hbl model input differs.'],
  {fixedP:1.8,temperature:[1023.15,1173.15],rate:[6e-6,1e-4],original:'log₁₀ A = −6.2 ± 0.7, n = 3.1 ± 0.4, Q = 154 ± 35'});
add('ecl','ecl',dry,'bulk',power(10**3.3,3.5,403,0,{V:27.2}),'ZG07','Table 2 · p. 104',
  ['石榴石 50%、绿辉石 40%、石英 10%。含压力修正。','50% garnet, 40% omphacite, 10% quartz. Includes a pressure term.'],
  {temperature:[1300,1700],pressure:[2.5,3.5],rate:[1e-5,5e-4]});
for(const high of [false,true]) add(high?'salt-fr-hot':'salt-fr-cool','salt',
  high?['合成 · 晶格扩散控制','Synthetic · lattice controlled']:['合成 · 管道扩散控制','Synthetic · pipe controlled'],
  'dislocation',high?power(6.57e7,4.4,227):power(5.75,5.7,129),'Fr94','Abstract · uniaxial compression',
  ['稳态单轴压缩。低温段与高温段分开计算，450–500 °C 之间不插值。','Steady uniaxial compression. The two regimes are evaluated separately without interpolation across the 450–500 °C gap.'],
  {temperature:high?[773.15,1053.15]:[523.15,723.15],limitedT:true,rate:[1e-7,1e-3]});

// Wang & Ji (1999), Eq. 3: exp(40.1) (σ/μ)^3 exp(−32 Tm/T).
// Table 2 temperature bounds include only ductile runs with reported steady flow stress.
for(const [id,zh,en,mu,Tm,temperature] of [
  ['alm','铁铝榴石','Almandine',93,1540,[1373,1473]],
  ['grs','钙铝榴石','Grossular',106,1522,[1398,1473]],
  ['pyr','镁铁铝榴石固溶体','Pyralspite',98,1670,[1473,1528]],
  ['sps','锰铝榴石','Spessartine',96,1470,[1423,1448]],
  ['uv','钙铬榴石','Uvarovite',85,1560,[1373,1423]]
]) add('grt-wj-'+id,'grt',[zh+' · ⟨100⟩',en+' · ⟨100⟩'],'bulk',
  power(Math.exp(40.1)/(mu*1000)**3,3,32*8.314*Tm/1000),'WJ99','pp. 527, 529, 532 · Tables 1–2 · Eq. 3',
  ['常压单晶稳态数据共用归一化拟合，表 1 的 μ 和 Tₘ 决定换算值。温度范围只计表 2 给出流动应力的韧性试次。','Common normalized fit to single-crystal steady flow at ambient pressure. Uses μ and Tₘ from Table 1. Range covers ductile runs with flow stresses in Table 2.'],
  {temperature,original:'ln A₀ = 40.1 ± 5.6, n = 3 ± 0.5, g = 32 ± 2, μ = '+mu+' GPa, Tₘ = '+Tm+' K, A = exp(40.1)/(1000 μ)³, Q = 32 R Tₘ'});
add('salt-low','salt',['低应力','Low stress'],'bulk',power(8.1e-5,3.4,51.6),'C93','Eq. 12',
  ['Avery Island 盐丘，低应力分支。','Lower-stress branch for Avery Island domal salt.'],{geo:'dis1852'});
add('salt-high','salt',['高应力','High stress'],'bulk',power(1.6e-4,5.3,68.1),'C93','Eq. 13',
  ['Avery Island 盐丘，高应力分支，按式 13 取整。','High-stress branch of Avery Island domal salt. Rounded as in Eq. 13.'],{geo:'dis1825',temperature:[323,473]});
add('bs','bs',['钠质角闪石','Sodic amphibole'],null,blueschistLaws[0],'T23','Eq. 5',
  ['σ = 2τ，ε̇ = γ̇/√3。名义围压 1 GPa，实测 1.04–1.09 GPa。长度项是显微布丁构造颈部的算术平均长度，需单独输入。','σ = 2τ and ε̇ = γ̇/√3. Nominal 1 GPa, measured 1.04–1.09 GPa. The size term uses the arithmetic mean microboudin neck length, entered separately.'],
  {geo:'diff569',map:'blueschist',measure:'shear',temperature:[923.15,973.15],stress:[82,502],size:[2,3.2],fixedP:1});
add('gl','gl',['集合体','Aggregates'],null,blueschistLaws[1],'HF26','§4.4 · p. 11 · Fig. 8',
  ['剪切实验约定 σ = 2τ，ε̇ = γ̇/√3。低应力位错蠕变，n 固定为 3。','Shear convention σ = 2τ and ε̇ = γ̇/√3. Low-stress dislocation creep with n fixed at 3.'],
  {geo:'dis1772',map:'blueschist',measure:'shear',temperature:[873,973],stress:[220,1372],fixedP:1});
add('gl-glide','gl',['高应力 · 低温塑性','High stress · LTP'],null,blueschistLaws[2],'HF26','§4.4 · p. 11 · Figs. 8–9',
  ['蓝闪石集合体，σ = 2τ，ε̇ = γ̇/√3。仅 3 次实验、11 个加载阶跃。H、q 达拟合上界。A 用 s⁻¹，应力与剪切模量统一为 MPa。低应力外推不确定。',
   'Glaucophane aggregates, σ = 2τ and ε̇ = γ̇/√3. Only 11 steps from three runs. H and q reach the fitting bounds. A in s⁻¹, stress and modulus in MPa. Low-stress extrapolation is uncertain.'],
  {map:'blueschist',measure:'shear',temperature:[873,948],stress:[1059,2080],fixedP:1,
   original:'log₁₀ A = 38.0181, H = 800 kJ/mol, μ = 60.6 GPa, σₚ = 22 GPa, p = 1, q = 2'});

// Wang et al. (2026), supplemental Table S1 v1. Eq. 4 has no separate
// fugacity or activation-volume multiplier. Preserve the model inputs
// literally, including proxies. Original fits have separate entries.
const s1=[
  ['hbl','Hbl',-6.95,3.1,147,'W23','model',
    'Hbl 端元。此处保留表 S1 采用的数值。2023 年式 1 标定的是石榴角闪岩整体，参数不同。',
    'Hbl endmember as used in Table S1. The 2023 Eq. 1 fit is for bulk garnet amphibolite and has different parameters.'],
  ['ab','Ab',-2.30,2.8,245,'CT87','model',
    '钠长石端元。',
    'Albite endmember.'],
  ['pl','An₅₀Ab₅₀',2.80,4.4,468,'M98 DD05','inversion',
    '拉长石。由辉长质整岩与单斜辉石的流动律经 MPG 两相混合模型反演。',
    'Labradorite inferred by inverting a two-phase MPG model of a gabbroic rock and clinopyroxene.'],
  ['pl','An₃₀Ab₇₀',0.75,4.4,377,'HC90 W23','inversion',
    '中长石。由角闪岩与角闪石的流动律经 MPG 两相混合模型反演。',
    'Andesine inferred by inverting a two-phase MPG model of amphibolite and hornblende.'],
  ['an','An · 700 wt ppm H₂O',2.6,3.0,356,'RD00','model',
    '湿钙长石端元。',
    'Wet anorthite endmember.'],
  ['an','An · 40 wt ppm H₂O',12.70,3.0,641,'RD00','model',
    '干钙长石。表 S1 采用 641 kJ/mol。RD00 原标定采用 648 kJ/mol，分别保留。',
    'Dry anorthite. Table S1 uses 641 kJ/mol. The original RD00 calibration uses 648 kJ/mol.'],
  ['amp','43% Pl + 53% Hbl',-4.00,3.6,235,'HC90','model',
    '反演中长石用的角闪岩参数。与 HC90 的 650–850 °C 塑性段拟合分列。',
    'Amphibolite input to the andesine inversion. Kept separate from the HC90 plastic regime fit at 650–850 °C.'],
  ['gab','70% Pl + 30% Cpx',2.28,4.7,485,'M98','model',
    '反演拉长石用的辉长质整岩，借用干 Columbia 辉绿岩的参数并取整。',
    'Gabbroic input for the labradorite inversion, using rounded parameters of dry Columbia diabase.'],
  ['cpx','Cpx',0.8,5.5,534,'DD05','model',
    '借用湿透辉石的系数。',
    'Uses the wet diopside coefficients.'],
  ['grt','Grt',-5.6,5.5,691,'DD05','proxy',
    '表注 a 采取相对于干透辉石的高黏度假设。该组数值仅用于模型敏感性比较。',
    'Footnote a assumes high viscosity relative to dry diopside. Use only for model sensitivity.'],
  ['qz','Qtz',-11.2,4.0,135,'HT01','model',
    '按表 S1 和式 4，不另乘水逸度项。原 Hirth 石英岩流动律则显式计入水逸度。',
    'Table S1 with Eq. 4 omits a separate fugacity multiplier. The Hirth quartzite law explicitly includes fugacity.'],
  ['ep','Ep',2.70,4.5,471,'In24','proxy',
    '表注 b 根据绿帘石和斜长石相近的强度采用斜长石替代参数。',
    'Footnote b adopts a plagioclase proxy based on the similar strengths of epidote and plagioclase.'],
  ['mica','Mica',-3.2,4.0,135,'Tok23','proxy',
    '表注 c 假定云母比石英弱两个数量级。适用于该模型中的黑云母和白云母。',
    'Footnote c assumes mica is two orders of magnitude weaker than quartz. Applied to biotite and muscovite in the model.'],
];
s1.forEach(([material,phase,logA,n,Q,refs,source,zh,en],i)=>{
  const type=source==='proxy'?['替代','Proxy']:source==='inversion'?['反演','Inferred']:['模型','Model'];
  add('wang-s1-'+(i+1),material,type.map(v=>phase+' · '+v+' S1'),'dislocation',power(10**logA,n,Q),
    'W26s W26 '+refs,'Table S1 · '+phase+' · Eq. 4',[zh,en],
    {measure:'model',source,s1:i+1,original:'log₁₀ A = '+logA});
});

export const flowLaws=entries;
export const byKey=new Map(entries.map(l=>[l.key,l]));
export const derivations={
  fit:['文献拟合与汇编','Literature fits'],
  estimate:['估算','Estimates'],
  scenario:['外推情景','Scenarios'],
  model:['模型输入','Model inputs'],
  inversion:['反演参数','Inversions'],
  proxy:['替代参数','Proxies']
};
export const derivation=l=>l.scenario?'scenario':Object.hasOwn(derivations,l.source)?l.source:'fit';
export const publicationYear=l=>sources[l.refs[0]].year;
// Filter first so searches for earlier experiments and selected rows stay reachable.
// Keep every fit from the latest year, including tied years and distinct water terms.
export function rankedLaws(rows,latest=true) {
  const group=l=>[l.material,l.composition||'',l.mechanism,l.water||(l.r?'fH2O':''),
    l.variant[1].match(/\b(Dry|Wet|As received|As-is|Water saturated)\b/i)?.[0].toLowerCase()||'',
    derivation(l)].join('/');
  const years=new Map();
  for(const l of rows) years.set(group(l),Math.max(years.get(group(l))||0,publicationYear(l)));
  return rows.filter(l=>!latest || (derivation(l)==='fit' && publicationYear(l)===years.get(group(l))))
    .sort((a,b)=>publicationYear(b)-publicationYear(a)||a.material.localeCompare(b.material)||a.mechanism.localeCompare(b.mechanism));
}
export const geoBase='https://github.com/JuliaGeodynamics/GeoParams.jl/blob/bfd43c6bf2e2262a6da90f41e432bb3f1883dc11/src/CreepLaw/Data/';


export function geoURL(law) {
  if(!law.geo) return '';
  const table=law.geo.startsWith('diff')?'Diffusion':'Dislocation';
  return geoBase+table+'Creep.jl#L'+law.geo.replace(/\D/g,'');
}

export const initialConditions={
  T:1223,P:1.5,d:200,stress:10,exponent:-14,COH:1000,Cwt:750,f:100,cpxP:.3,
  Peff:3.5,XMg:.00925,L:10,TMin:900,TMax:1600,stressMin:.1,stressMax:1000
};

// Independent controls are different from fixed experimental conditions.
// An omitted activation volume does not turn a fit into a pressure model.
export function inputs(l) {
  const fields=[];
  if(!l.fixedT) fields.push('T');
  if(l.pair) fields.push('cpxP');
  else if(!l.fixedP && l.V) fields.push(l.effectiveP?'Peff':'P');
  if(l.p || l.transport || l.activeSize) fields.push(l.neck?'L':'d');
  if(l.r && !l.fixedF && !l.pair) fields.push(l.water || 'f');
  if(l.u) fields.push('XMg');
  return fields;
}

function outside(x,bounds,open=false) {
  if(!bounds) return false;
  const [min,max]=bounds;
  return (min!=null && x<min) || (max!=null && (open? x>=max : x>max));
}

// Evaluate in log10 space. Inverse mode fixes ε̇ and solves each independent
// term for σ. A fixed-temperature fit yields exactly one point in that mode.
export function evaluate(l,s,inverse=false) {
  const T=l.fixedT??s.T;
  const P=l.fixedP??(l.pair?s.cpxP:l.V!=null?(l.effectiveP?s.Peff:s.P):null);
  const f=l.r && !l.water ? (l.fixedF??(l.pair?cpxFugacity.get(P):s.f)) : null;
  const COH=l.water==='COH'?s.COH:null;
  const Cwt=l.water==='Cwt'?s.Cwt:null;
  const d=(l.p || l.transport || l.activeSize) && !l.neck ? s.d : null;
  const L=l.neck?s.L:null;
  const XMg=l.u?s.XMg:null;
  const conditions={T,P,d,L,f,COH,Cwt,XMg};
  if(!Object.values(conditions).every(v=>v===null||Number.isFinite(v)) ||
    !(T>0) || (P!=null && P<0) || [d,L,f,COH,Cwt,XMg].some(v=>v!=null && v<=0) ||
    XMg>1 || (inverse?!Number.isFinite(s.exponent):!(Number.isFinite(s.stress)&&s.stress>0)))
    throw new RangeError('Invalid conditions for '+l.key);
  if(outside(d,l.activeSize)) return {...conditions,inactive:true,issues:['d']};
  if(l.limitedT && outside(T,l.temperature)) return {...conditions,inactive:true,issues:['T']};

  let logStress,logRate;
  if(l.expSlope || l.peierls) {
    // Both forms increase monotonically up to the Peierls stress, if present.
    const max=l.peierls?Math.log10(l.peierls):8;
    const at=x=>curvedLogRate(l,T,x);
    if(inverse?s.exponent>at(max):l.peierls && s.stress>l.peierls)
      return {...conditions,inactive:true,issues:['σ']};
    logStress=inverse?root(x=>at(x)-s.exponent,-300,max):Math.log10(s.stress);
    logRate=at(logStress);
  } else if(l.alpha) {
    const stress=inverse?(s.exponent*Math.LN10-l.lnRate0)/l.alpha:s.stress;
    if(stress<=0) throw new RangeError('Stress must be positive');
    logStress=Math.log10(stress);
    logRate=(l.lnRate0+l.alpha*stress)/Math.LN10;
  } else {
    let base;
    if(l.transport) base=Math.log10(bridgmaniteAtOneMPa(d));
    else {
      base=Math.log10(l.C??l.A);
      if(l.C==null) base-=(l.E+(P??0)*(l.V??0))*1000/((l.R??8.314)*T*Math.LN10);
      if(l.p) base-=l.p*Math.log10(L??d);
      if(l.r) base+=l.r*Math.log10(COH??Cwt??f);
      if(l.u) base+=l.u*Math.log10(XMg);
    }
    logStress=inverse?(s.exponent-base)/l.n:Math.log10(s.stress);
    logRate=inverse?s.exponent:base+l.n*logStress;
  }
  const stress=inverse?10**logStress:s.stress;
  const issues=[];
  if(outside(T,l.temperature)) issues.push('T');
  if(P!=null && outside(P,l.pressure,l.upperOpen)) issues.push(l.effectiveP?'Pₑ':'P');
  if(outside(l.neck?L:d,l.size)) issues.push(l.neck?'L':'d');
  if(outside(stress,l.stress)) issues.push('σ');
  if(l.limitedStress && (stress<l.stress[0]*(1-1e-12)||stress>l.stress[1]*(1+1e-12)))
    return {...conditions,inactive:true,issues};
  if(outside(10**logRate,l.rate)) issues.push('ε̇');
  if(outside(COH??Cwt,l.waterRange)) issues.push(l.water);
  if(outside(XMg,l.mgRange)) issues.push('XMg');
  if(l.source==='scenario' || l.scenario) issues.push('scenario');
  return {...conditions,logRate,logStress,issues};
}

// Match the exact calibration or subset in the selected mechanism map.
export function fromMap(s) {
  const keys=entries.filter(l=>l.map===s.mineral &&
    (!l.run||l.run===s.run) && (!l.runs||l.runs.includes(s.run)) &&
    (!l.calibration||l.calibration===s.calibration) &&
    (!l.constraint||l.constraint===s.constraint && l.fixedT===s.T) &&
    (!l.condition||l.condition===s.water) &&
    (l.map!=='wet-orthopyroxene'||l.mechanism==='diffusion'||l.V===s.opxV) &&
    (l.map!=='bridgmanite'||l.transport||l.n===s.n)).map(l=>l.key);
  const conditions={...initialConditions};
  for(const key of Object.keys(conditions)) if(s[key]!=null) conditions[key]=s[key];
  if(s.mineral==='wet-clinopyroxene') conditions.cpxP=s.P;
  if(s.mineral==='bridgmanite') conditions.stressMin=.001;
  conditions.TMin=Math.max(300,Math.floor((s.T-300)/100)*100);
  conditions.TMax=Math.min(2200,conditions.TMin+700);
  if(s.mineral==='an-di') Object.assign(conditions,{stressMin:10,stressMax:1000,TMin:1323,TMax:1523});
  if(s.mineral==='blueschist') Object.assign(conditions,{L:s.d,stressMin:1,stressMax:4000});
  return {keys,conditions};
}

export const bibliography=[...new Set(entries.flatMap(l=>l.refs))]
  .map(id=>({id,...sources[id]})).sort((a,b)=>a.author.localeCompare(b.author,'en'));
