import {wetOlivine,saltEdges,calciteRocks,calciteTwins2013,calciteCell,harmonicOne,perimeterFit,
  feldsparBreak,shearZones,glaucophaneBreak,glaucophaneStrength,amphibole,fractures} from './piezo-protocols.mjs?v=p6';
import {faultSlip,orientation,chemistry} from './piezo-tensors.mjs?v=p6';
import {quartzWattmeters,olivineGrowth,twinCaps,burial,rubySplit,zirconQuartz,quigBand,freeSurface,taylorStrain,cubicHost} from './piezo-methods.mjs?v=review7';
import {gndModels} from './piezo-gnd.mjs?v=p6';
import {olivineCrystal,halite,plattSubgrains,plattAngle,plattGrains,plattDensity,quartzGeometry,
  quartzWork,uhpDensity,calciteTwins} from './piezo-calibrations.mjs?v=p6';
import {twinPrincipal,nearEnd,elasticTensor,olivineSpacing,olivineDensity,haliteDensity,quartzElastic,diamondModel,rubyModel,
  diffraction,twinFits,tectonicModel,styloliteKnown,boudinFits,griggsCorrections} from './piezo-inversions.mjs?v=review7';

// Piezometry inputs are in the displayed units. Stress and pressure outputs are MPa. Other quantities specify units.
export const families = {
  grain: ['再结晶颗粒粒度', 'Recrystallized grain size'],
  subgrain: ['亚颗粒粒度', 'Subgrain size'],
  density: ['位错密度', 'Dislocation density'],
  elastic: ['弹性应力计', 'Elastic stress'],
  twin: ['机械孪晶', 'Mechanical twins'],
  geometry: ['缝合线、布丁与裂隙', 'Stylolites, boudins & fractures'],
  other: ['其他方法', 'Other methods']
};

export const minerals = {
  qz: ['石英', 'Quartz'], ol: ['橄榄石', 'Olivine'], cal: ['方解石', 'Calcite'],
  fs: ['长石', 'Feldspar'], opx: ['斜方辉石', 'Orthopyroxene'], cpx: ['单斜辉石', 'Clinopyroxene'],
  coe: ['柯石英', 'Coesite'], hal: ['岩盐', 'Halite'], hem: ['赤铁矿', 'Hematite'],
  grt: ['石榴子石', 'Garnet'], zrn: ['锆石', 'Zircon'], gl: ['蓝闪石', 'Glaucophane'],
  tour: ['电气石', 'Tourmaline'], ep: ['绿帘石', 'Epidote'], amp: ['角闪石', 'Amphibole'],
  sp: ['尖晶石', 'Spinel'], ruby: ['红宝石', 'Ruby'], rock: ['岩石与通用模型', 'Rocks and general models'], dia: ['金刚石', 'Diamond'],
  ring:['林伍德石','Ringwoodite'], brg:['布里奇曼石','Bridgmanite']
};

const differential = ['差应力', 'Differential stress'];
const equivalent = ['von Mises 等效应力', 'von Mises equivalent stress'];
const residual = ['残余应力', 'Residual stress'];
const pressure = ['捕获压力约束', 'Entrapment pressure constraint'];
const theory = ['模型约束', 'Model constraint'];
const abstract = ['会议摘要', 'Conference abstract'];
const preprint = ['预印本', 'Preprint'];
const field = (label, unit, example) => ({ label, unit, example });
const rms = ['均方根等效圆直径 D', 'RMS equivalent circle diameter D'];
const grainInput = (label = rms, example = 12) => field(label, 'µm', example);
const density = field(['TEM 位错密度 ρ', 'TEM dislocation density ρ'], 'm⁻²', 1e13);
const spacing = field(['算术平均截距 λ', 'Arithmetic mean intercept λ'], 'µm', 5);

// Independent variables, permitted intervals and plotted domains are deliberately separate.
function scalar(input, domain, formula, calculate, bounds = {}) {
  return { fields: [input], domain, formula, calculate, ...bounds };
}
function subgrain(id, phase, material, modulus, burgers, maxLength, stressRange) {
  return {
    id, family:'subgrain', phases:[phase], name:material, output:equivalent, refs:phase==='qz'?['G20','HK10','J26']:['G20','HK10'],
    note:['EBSD 统计取向差 >1° 的亚晶界和晶界，采用二维截距的算术平均值。增加测线直至均值稳定在 ±2.5% 以内，并检验步长及图幅效应。采用式 1，石英标定应力已做 HK10 校正。对数截距为 0.6 ± 0.7，斜率为 −1.2 ± 0.3（95% 置信区间）。式（2）采用未做 HK10 二次校正的石英数据，截距 1.2 ± 1.0，斜率 −1.0 ± 0.4（95% 置信区间），仅供对照。高应力机制转换和退火会影响结果。'+(phase==='qz'?'石英实验为 1.50–1.56 GPa、800–1100 °C。Johnson 等式（28）转引式（2）。':'橄榄石实验为 300 MPa、1150–1250 °C。'),
      'Count both subgrain and grain boundaries >1°. Increase transects until the 2D arithmetic mean stabilizes within ±2.5%. Check step size and map coverage. Equation 1 uses HK10-corrected quartz stresses. The log intercept is 0.6 ± 0.7 and the slope is −1.2 ± 0.3 (95% intervals). Eq. 2 compares the fit without a second HK10 correction to quartz, intercept 1.2 ± 1.0, slope −1.0 ± 0.4 (95% intervals). Check for annealing or high-stress mechanism changes.'+(phase==='qz'?' Quartz at 1.50–1.56 GPa, 800–1100 °C. Johnson et al. Eq. 28 quotes Eq. 2.':' Olivine at 300 MPa, 1150–1250 °C.')],
    model:scalar(spacing,[1,maxLength],
      '(1) λ/b = 10⁰·⁶ (σₑ/μ)⁻¹·²   ·   (2) λ/b = 10¹·² (σₑ/μ)⁻¹   ·   μ = '+modulus+' GPa  ·  b = '+burgers+' nm',
      length => 1000*modulus*(10**0.6*burgers/(1000*length))**(1/1.2),
      {inputRange:[1,maxLength], stressRange,
        fit:([length])=>({title:['式（2）对照 · 石英未做二次校正','Eq. 2 comparison · no second quartz correction'],
          label:'σₑ',value:modulus*10**1.2*burgers/length,unit:'MPa'})})
  };
}

const ramanFields = [
  field(['206 峰位移', '206 band shift'], 'cm⁻¹', 10.78),
  field(['128 峰位移', '128 band shift'], 'cm⁻¹', 2.73),
  field(['464 峰位移', '464 band shift'], 'cm⁻¹', 3.74)
];
// Reynard & Zhong (2023), equations 13–14 and supplementary sheet "Calculation".
// Rationalized quadratic root avoids loss of precision close to ambient pressure.
function quartzRaman(v206, v128, v464) {
  const p = 0.0326*v206 + 0.00046*v206**2;
  const hydro = (a,b) => 2*p/(a+Math.sqrt(a*a+4*b*p));
  return [
    1000*p,
    1500*(v128-hydro(0.127,0.0051))/1.8,
    1500*(v464-hydro(0.107,0.0008))/(-2.7)
  ];
}

const stylolite = {
  fields:[
    field(['交叉长度 L','Crossover length L'],'mm',1),
    field(['杨氏模量 E','Young’s modulus E'],'GPa',73),
    field(['泊松比 ν','Poisson ratio ν'],'',0.258),
    field(['界面能 γ','Interfacial energy γ'],'J/m²',0.27)
  ],
  formula:'σᵥ = √(γE / βαL)   ·   β = ν(1−2ν)/π   ·   α = (1+ν)(1−2ν) / [3(1−ν)]',
  calculate(length, young, nu, energy) {
    const beta = nu*(1-2*nu)/Math.PI;
    const alpha = (1+nu)*(1-2*nu)/(3*(1-nu));
    return Math.sqrt(energy*young/(beta*alpha*length));
  },
  domain:[0.05,10]
};

// Johnson et al. §4.2, Fig. 7. These two wall-spacing mappings share
// the W1025 and W1051 anchors. They are not independent stress observations.
const crossPower=Math.log(2.08/4.61)/Math.log(5.03/18.3);
function wallComparison(perimeter) {
  const [a,p]=perimeter?[1.32,.96]:[1.57,.87];
  return {
    equation:perimeter?'λ ≈ 2/R   ·   λ/b = 10¹·³² (σ/μ)⁻⁰·⁹⁶':
      'λ ≈ 4.61 (D/18.3)^q   ·   q = ln(2.08/4.61)/ln(5.03/18.3)   ·   λ/b ≈ 10¹·⁵⁷ (σ/μ)⁻⁰·⁸⁷',
    compute(x) {
      const spacing=perimeter?2/x:4.61*(x/18.3)**crossPower;
      const stress=42000*(10**a*.00051/spacing)**(1/p);
      if(![spacing,stress].every(v=>v>0&&Number.isFinite(v))) return null;
      return {spacing,stress};
    }
  };
}

export const catalog = [
  {
    id:'qz-slide', family:'grain', phases:['qz'], name:['石英 · EBSD 滑动分辨率','Quartz · sliding-resolution EBSD'],
    output:differential, refs:['Cross17','ST03','Sp22'],
    note:['按晶粒取向展布（GOS）累积分布拐点分离再结晶颗粒，取二维等效圆直径均方根，不做三维校正。粗粒用 1 µm 步长，细粒用 0.2 µm。小于 10 µm 时优先用这组标定。原文给出的对数截距为 4.22 ± 0.51，斜率为 −1.59 ± 0.26。多相岩中需检查应力分配。','Separate recrystallized grains at the knee in cumulative grain orientation spread (GOS). Use 2D RMS equivalent diameters without stereological correction. Use 1 µm steps for coarse and 0.2 µm for fine grains. Preferred below 10 µm. The reported log intercept is 4.22 ± 0.51 and the slope is −1.59 ± 0.26. Check stress partitioning in mixed rocks.'],
    model:scalar(grainInput(),[1,100],'D = 10⁴·²² σ⁻¹·⁵⁹', d => (10**4.22/d)**(1/1.59),{inputRange:[3.53,61],stressRange:[34,189]})
  },
  {
    id:'qz-fixed', family:'grain', phases:['qz'], name:['石英 · EBSD 固定 1 µm','Quartz · fixed 1 µm EBSD'],
    output:differential, refs:['Cross17','ST03','Sp22','J26','G20'],
    note:['GOS 累积分布拐点分离再结晶颗粒，全图步长 1 µm，二维等效圆直径均方根，无三维校正。对数截距 3.91 ± 0.41，斜率 −1.41 ± 0.21。细粒端容易漏检，粒度低于 10 µm 时请复测更高分辨率。','2D RMS equivalent diameters without stereological correction. Separate recrystallized grains at the GOS knee on a fixed 1 µm grid. Log intercept 3.91 ± 0.41, slope −1.41 ± 0.21. Recheck diameters below 10 µm with higher-resolution maps.'],
    model:scalar(grainInput(),[2,100],'D = 10³·⁹¹ σ⁻¹·⁴¹', d => (10**3.91/d)**(1/1.41),{inputRange:[5.03,61],stressRange:[34,189],wall:wallComparison(false)})
  },
  ...quartzGeometry,
  ...quartzWattmeters,
  {
    id:'qz-optical', family:'grain', phases:['qz'], name:['石英 · 光学显微镜','Quartz · optical microscopy'],
    output:differential, refs:['HK10','ST03','St06','GP93','St10','Kid16','So20'],
    note:['Black Hills 石英岩，区 2–3，800–1100 °C、1.5 GPa。二维等效圆直径均方根。直接用 HK10 图 10 的气体装置等效关系，勿再乘 0.73。另列原熔盐读数。Stipp 等（2006）未检出水的独立影响。降应力后泡沫状结构可能记录中间应力，双峰粒径需分群。冷却增应力时可能低估终值。晶界迁移使粒径超过 120 µm 时警惕低估。',
      'Black Hills quartzite, regimes 2–3, 800–1100 °C at 1.5 GPa. Use 2D RMS equivalent diameters. HK10 Fig. 10 already gives gas-equivalent stress. Do not multiply by 0.73 again. Original molten-salt reading shown for comparison. Stipp et al. (2006) detected no separate water effect. Foam textures after stress drops can record intermediate stress. Separate bimodal grains. Cooling ramps and grain boundary migration above 120 µm may lead to underestimates.'],
    model:scalar(grainInput(),[3.2,46],'D = 2451 σ⁻¹·²⁶',d=>(2451/d)**(1/1.26),{inputRange:[3.2,46],
      fit:([d])=>({title:['原熔盐装置读数对照','Original molten-salt comparison'],label:'σMSC',value:(10**3.56/d)**(1/1.26),unit:'MPa'})})
  },
  {
    id:'qz-blg',family:'grain',phases:['qz'],name:['石英 · 高应力晶界膨凸','Quartz · high-stress bulging'],
    output:differential,refs:['HK10','Sp22','ST03','St10','Kid16'],
    note:['区 1，1.5 GPa、700–850 °C，线截距。采用 Holyoke 与 Kronenberg 图 10 对 Bishop（1996）数据的校正拟合，勿重复校正。原始学位论文未核实。','Regime 1 at 1.5 GPa and 700–850 °C. Linear intercepts. Use the corrected fit to Bishop (1996) in Holyoke & Kronenberg Fig. 10 once. Original thesis not verified.'],
    model:scalar(grainInput(['平均线截距 d','Mean linear intercept d'],1.6),[1,2],'d = 39 σ⁻⁰·⁵⁴',d=>(39/d)**(1/.54),{inputRange:[1,2]})
  },
  {
    id:'qz-harmonic', family:'grain', phases:['qz'], name:['石英 · 全颗粒调和平均径 0.2 µm','Quartz · harmonic diameter at 0.2 µm'],
    output:differential, refs:['J26'],
    note:['式（22），对数截距 2.929 ± 0.085，斜率 −0.976 ± 0.084。0.2 µm 步长，≥10° 晶界，剔除触边、索引率低于 50% 及平滑 5 次后直径小于 2 µm 的晶粒。调和平均径为 N/Σ(1/dᵢ)，含残斑。精确周长法见「其他方法」。','Eq. 22, log intercept 2.929 ± 0.085, slope −0.976 ± 0.084. Use 0.2 µm steps and ≥10° boundaries. Exclude border grains, <50% indexed grains and sizes below 2 µm after five smoothing passes. Use N/Σ(1/dᵢ) over all grains including relicts. See Other methods for measured perimeters.'],
    model:scalar(grainInput(['调和平均径 dH','Harmonic diameter dH']),[4,32],'log₁₀ σ = 2.929 − 0.976 log₁₀ dH', d => 10**2.929*d**(-.976),{stressRange:[34,189]})
  },
  harmonicOne,
  {
    id:'calcite', family:'grain', phases:['cal'], name:['方解石 · 联合标定','Calcite · pooled calibration'],
    output:differential, refs:['PD17','Barn04','R95','V15'],
    note:['采用 Platt 与 de Bresser（2017）第 3 节联合拟合，合并 Barnhoorn 数据。500–1000 °C，薄片等效圆直径均方根，无三维校正。排除未重结晶的粗粒。','Pooled fit with Barnhoorn data in Platt & de Bresser (2017), section 3. Thin-section RMS diameters at 500–1000 °C without stereological correction. Exclude coarse relicts.'],
    model:scalar(grainInput(),[2,70],'D = 1243 σ⁻¹·⁰⁹', d => (1243/d)**(1/1.09),{stressRange:[15,291]})
  },
  {
    id:'calcite-peak',family:'grain',phases:['cal'],name:['方解石 · EBSD 峰值','Calcite · EBSD peak'],
    output:['峰值差应力','Peak differential stress'],refs:['V15'],
    note:['Carrara 大理岩，300 MPa，类型 2 结构。晶界 >10°（闭合至 0.5°），平均晶内取向差 <1°。二维等效圆直径按颗数平均。式（3）截距 1.9 ± 0.2，斜率 −0.6 ± 0.1。用表 1 和图 16 所选试样峰值，勿与终值混同。',
      'Carrara marble at 300 MPa. Type 2 only. Boundaries >10° with closure down to 0.5°, mean internal misorientation <1°. Number mean 2D ECD. Intercept 1.9 ± 0.2, slope −0.6 ± 0.1. Peak stresses for samples retained in Fig. 16.'],
    model:scalar(grainInput(['算术平均径 d','Mean ECD d'],9),[5.1,14.8],'d = 10¹·⁹ σₚₑₐₖ⁻⁰·⁶',d=>(10**1.9/d)**(1/.6),{inputRange:[5.1,14.8],stressRange:[24.8,91.4]})
  },
  {
    id:'calcite-torsion',family:'grain',phases:['cal'],name:['方解石 · 大应变扭转','Calcite · large-strain torsion'],
    output:equivalent,refs:['Barn04','PD17'],
    note:['Carrara 大理岩，300 MPa，500、600、727 °C。旋转与晶界迁移再结晶合并，二维等效圆直径按颗数算术平均。双峰分群处理。斜率 −0.82 ± 0.15，截距 2.73 ± 0.11。',
      'Carrara marble at 300 MPa, 500, 600 and 727 °C. Both rotation and migration. Number mean 2D ECD. Separate bimodal populations. Slope −0.82 ± 0.15, intercept 2.73 ± 0.11.'],
    model:scalar(grainInput(['算术平均径 d','Mean ECD d'],6),[2.5,18],'log₁₀ σₑ = 2.73 − 0.82 log₁₀ d',d=>10**2.73*d**(-.82),{
      inputRange:[2.5,18],fit:([d])=>({title:['对应剪应力','Corresponding shear stress'],label:'τ',value:10**2.73*d**(-.82)/Math.sqrt(3),unit:'MPa'})
    })
  },
  ...[false,true].map(migration=>{
    const m=migration ? .89 : .88,c=migration?3.43:2.91,range=migration?[15.8,242]:[3.4,87];
    return {
      id:migration?'calcite-migration':'calcite-rotation',family:'grain',phases:['cal'],refs:['R95'],
      name:migration?['方解石 · 晶界迁移','Calcite · boundary migration']:['方解石 · 亚颗粒旋转','Calcite · subgrain rotation'],
      output:['最大流动应力','Maximum flow stress'],
      note:['Carrara 大理岩，光学平面粒径，不作三维修正。按机制分群。式（1）印作正幂，按图 7 负斜率及表 2 取负号，供历史对照。log₁₀ σ 标准误差 '+(migration?'0.15。另列含 Naxos 天然样品的式（10）。':'0.12。'),
        'Carrara marble. Optical planar diameter without 3D scaling. Separate mechanisms. Historical comparison. Eq. 1 prints a positive power. The negative sign follows Fig. 7 and Table 2. Standard error in log₁₀ σ is '+(migration?'0.15. Eq. 10 also includes natural Naxos samples.':'0.12.')],
      model:scalar(grainInput(['平面平均粒径 d','Mean planar diameter d'],migration?60:10),range,
        'log₁₀ σ = '+c+' − '+m+' log₁₀ d',d=>10**c*d**(-m),{
          inputRange:range,fit:migration?([d])=>({title:['式（10）· 含 Naxos 数据','Eq. 10 · including Naxos'],label:'σ',value:10**(2.22+.37*Math.log10(d)-.30*Math.log10(d)**2),unit:'MPa'}):undefined
        })
    };
  }),
  {
    id:'olivine', family:'grain', phases:['ol'], name:['橄榄石 · 纯橄岩','Olivine · dunite'],
    output:differential, refs:['Wal93','Sp22','Spec20','JK01','Ross80','Ka80'],
    note:['主结果采用 Speciale 等表 1 的对数系数，另列 Van der Wal 等式（1）原值（0.015 m，排除干样回归）。输入已校正的粒径。按该文复算时，中间轴几何平均径乘 1.75，仅做一次。汇总拟合包含 Karato 等的低压结果。1100–1650 °C。超过约 800 ppm H/Si 的橄榄石可能明显偏粗。','The primary fit uses the log intercept from Speciale. The comparison uses the original 0.015 m coefficient from Van der Wal Eq. 1, excluding dry runs. Use the corrected diameter. To reproduce Speciale et al., Table 1 and §3, multiply the geometric mean intermediate axis by 1.75 once. Pooled fit includes Karato et al. at atmospheric pressure. 1100–1650 °C. Olivine above ~800 ppm H/Si may coarsen substantially.'],
    model:scalar(grainInput(['已校正粒径 D','Corrected diameter D'],40),[7,170],'D = 10⁴·¹⁸ σ⁻¹·³³',d=>(10**4.18/d)**(1/1.33),{stressRange:[30,300],fit:([d])=>({title:['原文式（1）· D = 15000 σ⁻¹·³³','Original Eq. 1 · D = 15000 σ⁻¹·³³'],label:'σ',value:(15000/d)**(1/1.33),unit:'MPa'})})
  },
  // Meyers & Kohlstedt (2026), p. 12. Scalar inputs are already corrected.
  ...[
    ['ol-torsion','grain','等效圆径','Equivalent diameter','EA',315,.71,7.3,'4/π',10],
    ['ol-torsion-li','grain','线截距','Linear intercept','LI',992,.92,8.6,'1.5',10],
    ['sg-torsion-li','subgrain','亚颗粒截距','Subgrain intercept','sub,LI',1373,1,6.8,'1.5',1]
  ].map(([id,family,zh,en,symbol,A,p,d,k,angle],i)=>({
    id,family,phases:['ol'],output:equivalent,refs:['MK26','MK26data'],
    name:['橄榄石 · 高应变扭转 · '+zh,'Olivine · high-strain torsion · '+en],
    note:['San Carlos 橄榄石，1250 °C、300 MPa。EBSD 阈值 '+angle+'°，'+(i?'切向截面。':'切向与径向截面联合拟合。')+
      '补图 S2.2 显示中心粗、外缘细，应分区统计。补图 S6 的 2–10° 为制图范围。单值请输入已乘 '+k+' 的算术平均值。逐条输入时自动校正一次。σₑ = √3 τ，采用变形结束时的局部应力。试样外缘终值 141–260 MPa，径向数据还包括较低应力。天然粗粒外推不确定性大。',
      'San Carlos olivine at 1250 °C and 300 MPa. EBSD threshold '+angle+'°, '+(i?'tangential sections.':'tangential and radial sections.')+
      ' Fig. S2.2 shows coarsening toward the axis. Keep radial bins separate. The 2–10° interval in S6 is for mapping. Enter the arithmetic mean after multiplying by '+k+'. Raw lists are corrected once automatically. Final local σₑ = √3 τ. Outer radii reached 141–260 MPa, with lower stresses inward. Extrapolation to coarse natural grains is uncertain.'],
    model:scalar(grainInput(['校正后平均'+zh,'Corrected mean '+en.toLowerCase()],d),[2,25],
      '('+(13+i)+') d'+symbol+' = '+A+' σₑ^(−'+p+')',x=>(A/x)**(1/p),{
        warn:(_, [s])=>s>260||s<141?[i?'超出试样外缘终态应力范围，注意外推。':'超出外缘终值范围。径向数据还含较低应力，低应力外推需谨慎。',
          i?'Outside final rim stresses. Check for extrapolation.':'Outside rim stresses. Radial data also include lower stresses. Extrapolate cautiously.']:null,
        fit:([x])=>({title:['对应剪应力','Corresponding shear stress'],label:'τ',value:(A/x)**(1/p)/Math.sqrt(3),unit:'MPa'})
      })
  })),
  wetOlivine,
  olivineGrowth,
  olivineCrystal[0],
  {
    id:'ol-ross',family:'grain',phases:['ol'],name:['干橄榄石 · Mt. Burnet 纯橄岩','Dry olivine · Mt. Burnet dunite'],
    output:differential,refs:['Ross80','Wal93'],
    note:['仅用于复现原文干样稳态实验。1 GPa、1000–1300 °C，10⁻⁸–10⁻⁴ s⁻¹。原文以 kbar 标定，湿样另有温度效应。常规综合估算优先使用 van der Wal。','Dry steady-state experiments at 1 GPa, 1000–1300 °C and 10⁻⁸–10⁻⁴ s⁻¹. Original kbar scale. Wet samples show a temperature effect. Prefer van der Wal for the pooled calibration.'],
    model:scalar(grainInput(['再结晶粒径 D','Recrystallized diameter D'],70),[8,330],'D = 137 (σ/100)⁻¹·²⁷',d=>100*(137/d)**(1/1.27),{stressRange:[50,1000]})
  },
  {
    id:'fs-combined',family:'grain',phases:['fs'],name:['长石 · 天然与实验联合拟合','Feldspar · combined fit'],
    output:differential,refs:['Sp22','PT99'],
    note:['式 4 合并 8 个天然样品及钠长石实验。天然样品按二维中间轴均方根计，不做几何校正。对数截距 2.59 ± 0.37，p = 1.01 ± 0.19。范围为表 1、2 两组数据的外包范围。','Equation 4 pools eight natural samples and albite experiments. For natural grains use uncorrected RMS intermediate axes. Log intercept 2.59 ± 0.37, p = 1.01 ± 0.19. Bounds enclose both datasets in Tables 1–2.'],
    model:scalar(grainInput(['中间轴均方根 d','RMS intermediate axis d'],8),[1,27],'d = 10²·⁵⁹ σ⁻¹·⁰¹',d=>(10**2.59/d)**(1/1.01),{inputRange:[1,26.9],stressRange:[22,480]})
  },
  {
    id:'pairs',family:'grain',phases:['fs','qz'],name:['长石 · 天然石英–长石对','Feldspar · natural quartz–feldspar pairs'],
    output:differential,refs:['Sp22','ST03'],
    note:['式 2，8 个天然样品，约 400–550 °C。中间轴取长短轴平均值，再取均方根。要求两相近似等应力，排除混相钉扎、后期长大。沿用论文石英应力尺度。对数截距 3.30 ± 0.69，p = 1.47 ± 0.43。','Equation 2, eight natural samples at ~400–550 °C. Take the RMS of (long + short)/2. Requires comparable phase stresses. Exclude pinning and later growth. Retains the paper’s quartz stress scale. Log intercept 3.30 ± 0.69, p = 1.47 ± 0.43.'],
    model:scalar(grainInput(['长石中间轴均方根 d','RMS feldspar intermediate axis d']),[3.4,26.9],'d = 10³·³⁰ σ⁻¹·⁴⁷',d=>(10**3.30/d)**(1/1.47),{inputRange:[3.4,26.9],stressRange:[22,85]})
  },
  {
    id:'feldspar',family:'grain',phases:['fs'],name:['钠长石 · 晶界膨凸','Albitic feldspar · bulging'],
    output:differential,refs:['PT99','Sp22','Lo15'],
    note:['采用随机测线截距的几何平均值（每件 200 或 300 条）。900 °C、1.5 GPa 下低温晶界迁移再结晶，SEM 抛光腐蚀面。系数 55 ± 5，p = 0.66 ± 0.07。范围见 Speciale 等表 1。','Use the geometric mean of 200 or 300 random line intercepts per sample. SEM on polished etched surfaces, low-temperature migration recrystallization at 900 °C and 1.5 GPa. Coefficient 55 ± 5, p = 0.66 ± 0.07. Bounds from Speciale et al., Table 1.'],
    model:scalar(grainInput(['几何平均截距 d','Geometric mean intercept d'],1.5),[1,2.5],'d = 55 σ⁻⁰·⁶⁶',d=>(55/d)**(1/0.66),{inputRange:[1,2.5],stressRange:[130,480]})
  },
  {
    id:'feldspar-new',family:'grain',phases:['fs'],name:['花岗岩 · 长石古应力','Granite · feldspar paleostress'],
    output:differential,refs:['Pl23a','Sp22','PT99'],stage:abstract,
    note:['Platt（2023）报告了用于花岗岩流变和地壳强度估算的新长石应力计。会议记录未提供可核实的完整系数和粒度定义，待进一步核对。','Platt (2023) reported new feldspar paleopiezometry for granite rheology and crustal strength. The conference record lacks verified fit coefficients and a complete size definition.']
  },
  {
    id:'opx-combined',family:'grain',phases:['opx'],name:['斜方辉石 · 天然与实验联合拟合','Orthopyroxene · combined fit'],
    output:differential,refs:['Sp22','Lin14','BS14'],
    note:['式 5，天然样品与 Linckens 等三组实验联合拟合。将中间轴几何平均值乘 1.75 后输入。对数截距 3.80 ± 0.90，p = 1.28 ± 0.45。表中整套实验并非都用于拟合，避免向极端粒径外推。','Equation 5 combines natural samples with three Linckens experiments. Enter 1.75 times the geometric mean intermediate axis. Log intercept 3.80 ± 0.90, p = 1.28 ± 0.45. Only a subset of the experiments was used. Avoid extreme grain sizes.'],
    model:scalar(grainInput(['校正粒径 d','Corrected diameter d'],25),[3,115],'d = 10³·⁸⁰ σ⁻¹·²⁸',d=>(10**3.80/d)**(1/1.28))
  },
  {
    id:'opx-pairs',family:'grain',phases:['opx','ol'],name:['斜方辉石 · 天然橄榄石–斜方辉石对','Orthopyroxene · natural olivine–Opx pairs'],
    output:differential,refs:['Sp22','Wal93'],
    note:['式 3，7 个天然样品，有温度记录者约 600–800 °C。假设两相应力可比，输入中间轴几何平均值 × 1.75。对数截距 5.01 ± 0.89，p = 1.96 ± 0.49。','Equation 3, seven natural samples (~600–800 °C where known). Assumes comparable phase stresses. Enter 1.75 times the geometric mean intermediate axis. Log intercept 5.01 ± 0.89, p = 1.96 ± 0.49.'],
    model:scalar(grainInput(['斜方辉石校正粒径 d','Corrected Opx diameter d'],25),[5.6,115],'d = 10⁵·⁰¹ σ⁻¹·⁹⁶',d=>(10**5.01/d)**(1/1.96),{inputRange:[5.6,115],stressRange:[31,157]})
  },
  {
    id:'opx',family:'grain',phases:['opx'],name:['斜方辉石 · Linckens 线截距','Orthopyroxene · Linckens intercepts'],
    output:differential,refs:['Lin14','Sp22','BS14'],
    note:['Linckens 等式（2），平均线截距乘 1.5 一次，含天然捕虏体点。实验子集约 1 GPa、1400–1550 K，3–10 µm、100–500 MPa。系数 2939（+1673/−1066），指数 −1.308 ± 0.01。另示 Speciale 等表 1 的取整系数对照。1.75 校正的联合标定另列。','Linckens et al., Eq. 2. Multiply the mean intercept by 1.5 once. Includes xenoliths. Experimental subset ~1 GPa, 1400–1550 K, 3–10 µm and 100–500 MPa. Coefficient 2939 (+1673/−1066), exponent −1.308 ± 0.01. Rounded Speciale et al. Table 1 for comparison. Separate pooled fit uses 1.75.'],
    model:scalar(grainInput(['已校正截距粒径 d','Corrected intercept diameter d'],8),[3,54],'σ = 2939 d⁻¹·³⁰⁸',d=>2939*d**-1.308,{
      warn:([d],[s])=>d<3||d>10||s<100||s>500?['超出实验子集，请核对捕虏体资料的适用性。','Outside the experimental subset. Check applicability of the xenolith data.']:null,
      fit:([d])=>({title:['Speciale 等（2022）表 1 对照','Speciale et al. (2022) Table 1 comparison'],label:'σ',unit:'MPa',value:(10**2.65/d)**(1/.76)})})
  },
  ...halite,
  {
    id:'hematite',family:'grain',phases:['hem'],name:['赤铁矿 · 高温扭转','Hematite · high-temperature torsion'],
    output:equivalent,refs:['Si11'],
    note:['高温扭转，限完全再结晶样品。可查摘要显示 D = 1055 σ¹·⁰³，指数符号与文中粒径随等效应力增大而减小的趋势冲突。需复核原图及单位。','Fully recrystallized samples in high-temperature torsion. The indexed abstract displays D = 1055 σ¹·⁰³, inconsistent with the reported decrease in size with equivalent stress. Check the original figure and units.']
  },
  ...plattGrains,
  {
    id:'grain-theory',family:'grain',phases:['qz','ol','cal','fs'],name:['温度与亚晶旋转模型','Temperature and subgrain rotation'],
    output:theory,refs:['Pl23','Sh08','Tw77','So20'],
    note:['从亚晶形成、旋转与晶粒长大分析粒度和应力。先选适合矿物和再结晶机制的参数，检查变形中冷却及后期长大。','Process models connect subgrain formation, rotation and growth. Match the mineral and recrystallization mechanism and assess cooling and post-deformation growth.']
  },
  ...[true,false].map(dry=>({
    id:dry?'sg-dry':'sg-wet',family:'subgrain',phases:['ol'],
    name:dry?['干橄榄石 · 亚颗粒峰值应力','Dry olivine · subgrain peak stress']:['湿橄榄石 · 亚颗粒峰值应力','Wet olivine · subgrain peak stress'],
    output:['峰值差应力','Peak differential stress'],refs:['Ross80','G20'],
    note:['Mt. Burnet 纯橄岩，围压 1 GPa，1000–1300 °C。原文应力为 kbar。仅量取均匀分布的老晶粒内亚晶界。降应力时亚颗粒未随之长大，可能只保留峰值。勿套用 EBSD 1° 截距。','Mt. Burnet dunite, 1 GPa confinement and 1000–1300 °C. Original kbar scale. Use uniformly spaced boundaries in paleoblasts. Subgrains did not coarsen on unloading and may retain only peak stress. Separate from 1° EBSD intercepts.'],
    model:scalar(grainInput(['亚颗粒粒径 d','Subgrain size d'],dry?28:15),[3,46],
      dry?'d = 28 (σ/100)⁻⁰·⁶²':'d = 15 (σ/100)⁻⁰·⁶⁹',d=>100*((dry?28:15)/d)**(1/(dry?0.62:0.69)),{stressRange:[50,1000]})
  })),
  subgrain('sg-quartz','qz',['石英 · EBSD 1°','Quartz · EBSD 1°'],42,0.51,18,[20,240]),
  subgrain('sg-fo90','ol',['橄榄石 Fo90 · EBSD 1°','Olivine Fo90 · EBSD 1°'],77.8,0.5,9,[60,420]),
  subgrain('sg-fo50','ol',['橄榄石 Fo50 · EBSD 1°','Olivine Fo50 · EBSD 1°'],62.6,0.5,9,[60,420]),
  calciteCell,
  {
    id:'sg-custom',family:'subgrain',phases:['rock','fs','opx','qz','ol'],name:['多矿物 · 自定义弹性参数','Other phases · custom material properties'],
    output:equivalent,refs:['G20','God23','Os24'],
    note:['Goddard 等式 1。EBSD 以 1° 为界，含晶界，二维算术平均截距。示例取石英参数。更换矿物须提供对应剪切模量和主滑移系柏氏矢量，确认有足够亚晶界。原标定仅使用石英和橄榄石。','Goddard et al., Eq. 1. Use 2D arithmetic mean intercepts including grain boundaries with a 1° EBSD threshold. Example uses quartz. Supply phase-specific modulus and active Burgers vector. Verify adequate subgrain walls. Only quartz and olivine entered the calibration.'],
    model:{fields:[spacing,field(['剪切模量 μ','Shear modulus μ'],'GPa',42),field(['柏氏矢量 b','Burgers vector b'],'nm',.51)],
      formula:'λ/b = 10⁰·⁶ (σₑ/μ)⁻¹·²',calculate:(length,mu,b)=>1000*mu*(10**.6*b/(1000*length))**(1/1.2),
      warn:()=>['跨矿物使用属于外推。石英与橄榄石请优先使用对应条目检查范围。','Using other minerals is an extrapolation. Use the quartz and olivine entries to check their bounds.']}
  },
  {
    id:'sg-halite',family:'subgrain',phases:['hal'],name:['岩盐 · 亚晶等效圆直径','Halite · subgrain diameter'],
    output:differential,refs:['Ba23','SU05','C93'],
    note:['采用 Barabasch 等式 4 和表 1 的实现。取亚晶截面积的等效圆直径算术平均值。适用于有清晰亚晶界的岩盐，排除包裹体假边界。','Barabasch et al., equation 4 and table 1. Average the equivalent circle diameters of subgrains with clear boundaries. Exclude false boundaries formed by inclusions.'],
    model:scalar(grainInput(['平均亚晶直径 D','Mean subgrain diameter D'],86),[20,500],'σ = 107 D⁻⁰·⁸⁷', d=>107*d**(-0.87))
  },
  {
    id:'sg-median',family:'subgrain',phases:['qz','ol'],name:['EBSD · 2–10° 中位截距','EBSD · median intercept at 2–10°'],
    output:differential,refs:['Si25','G20'],stage:abstract,
    note:['2025 年提出的再标定排除了晶界截距，采用亚晶截距中位数。阈值与统计量都已变化，需查作者完整回归后使用。','This 2025 revision excludes grain-boundary intercepts and uses median subgrain spacing. Both threshold and statistic differ from the 1° method. A full regression is needed.']
  },
  {
    id:'sg-poly',family:'subgrain',phases:['opx','ol'],name:['橄榄石与斜方辉石 · 相应力','Olivine and orthopyroxene · phase stress'],
    output:equivalent,refs:['God23','G20'],stage:preprint,
    note:['多相样品的相应力验证。图 S2 用 ≥1° 标出亚晶界，≥15° 标出晶界。单列表 S4 的说明指向 2° 截距预测及终态应力。缺表 S4 数值与正文，不能把表 S3 的区间均值当作终值。小粒径或低应变的斜方辉石可能缺少亚晶界。',
      'Phase-stress validation. Fig. S2 shows subgrain boundaries at ≥1° and grain boundaries at ≥15°. The separate Table S4 caption refers to predictions at 2° and final stress. S4 values and the manuscript remain unverified. S3 interval averages cannot substitute for final stress. Fine grains or low-strain orthopyroxene may lack subgrain walls.']
  },
  {
    id:'sg-feld',family:'subgrain',phases:['fs','qz'],name:['下地壳长石与石英 · 亚晶截距','Lower crustal feldspar and quartz'],
    output:equivalent,refs:['Os24','G20'],stage:abstract,
    note:['干燥下地壳样品的跨矿物应用。需相应的剪切模量、柏氏矢量和足量的亚晶界。','Cross-mineral application to dry lower crust. Requires phase-specific shear modulus, Burgers vector and sufficient subgrain boundaries.']
  },
  {
    id:'sg-calcite',family:'subgrain',phases:['cal'],name:['方解石 · 光学亚晶粒度','Calcite · optical subgrain size'],
    output:theory,refs:['PD17','V07'],
    note:['图 6a 联合亚晶与新晶粒的斜率不确定性大。核部、边部亚晶要分别检验，避免直接套用再结晶颗粒公式。','Figure 6a pools subgrains and new grains with a poorly constrained slope. Assess core and mantle subgrains separately before interpreting sizes.']
  },
  olivineSpacing,
  olivineCrystal[1],
  ...plattSubgrains,
  plattAngle,
  {
    id:'sg-classic',family:'subgrain',phases:['ol','qz'],name:['光学与 TEM 亚晶间距','Optical and TEM wall spacing'],
    output:theory,refs:['Tw86','Ross80','Ka80','Mer77'],
    note:['早期光学及透射电镜标定按成像方式识别亚晶壁。分辨率、位错排列和截距修正影响可比性。','Earlier optical and TEM measurements resolve different wall populations. Match resolution, dislocation arrangement and intercept corrections.']
  },
  {
    id:'rho-calcite',family:'density',phases:['cal'],name:['方解石单晶 · TEM','Calcite single crystals · TEM'],
    output:['稳态流动应力','Steady flow stress'],refs:['DB96'],
    note:['550–800 °C、3 × 10⁻⁸–3 × 10⁻⁴ s⁻¹ 单轴压缩，式（6），约 2% 应变后 TEM 总位错密度，22 组。对数截距 −6.21 ± 0.86，指数 0.62 ± 0.07。多晶低于 40 MPa 时晶界附近的几何必需位错可造成明显偏离。','Uniaxial single-crystal tests at 550–800 °C, 3 × 10⁻⁸–3 × 10⁻⁴ s⁻¹ with steady total TEM densities after ~2% strain, n = 22. Eq. 6 log intercept −6.21 ± 0.86, exponent 0.62 ± 0.07. Polycrystals may deviate below 40 MPa due to geometrically necessary dislocations near boundaries.'],
    model:scalar(density,[1e11,1e14],'σ = 10⁻⁶·²¹ ρ⁰·⁶²',rho=>10**(-6.21)*rho**0.62,{stressRange:[20,115]})
  },
  ...uhpDensity,
  {
    id:'rho-quartz',family:'density',phases:['qz'],name:['石英糜棱岩 · 位错密度','Quartz mylonites · dislocation density'],
    output:differential,refs:['Ch80','Tw86','KW80'],
    note:['Christie 与 Ord 表 2 对照。输入 TEM 位错密度（m⁻²），内部换算成 cm⁻² 后应用 McCormick 经验式。另列 Weathers 背应力模型，α = 3、G = 44 GPa、b = 0.5 nm。两者记录的应力可能与粒度不同。',
      'Christie & Ord Table 2. TEM density in m⁻² is converted to cm⁻² for the McCormick fit. The Weathers backstress comparison uses α = 3, G = 44 GPa and b = 0.5 nm. Recovery may decouple these stresses from grain size.'],
    model:scalar(field(density.label,'m⁻²',4e12),[1e11,1e14],'σ = 1.64 × 10⁻⁴ (ρ/10⁴)^0.66',rho=>1.64e-4*(rho/1e4)**.66,
      {fit:([rho])=>({title:['Weathers 等 · 背应力模型','Weathers et al. · backstress'],label:'σ',value:3*44e3*.5e-9*Math.sqrt(rho),unit:'MPa'})})
  },
  {
    id:'qz-christie',family:'grain',phases:['qz'],name:['石英糜棱岩 · 三向截距','Quartz mylonites · three directions'],
    output:differential,refs:['Ch80','Mer77','Tw77'],
    note:['历史对照。输入单矿物层三正交方向单位长度晶界交点数的几何平均值 N̄ 所对应的 D = 3/(2N̄)。表 1 的 D 为 22–208 µm。两种估计假定稳态及无后期退火。',
      'Historical comparison for monomineralic layers. D = 3/(2N̄), where N̄ is the geometric mean boundary count per length along three orthogonal axes. Table 1 spans 22–208 µm. Assumes steady state without subsequent annealing.'],
    model:scalar(grainInput(['平均晶粒尺度 D','Mean grain dimension D'],79),[20,220],'Mercier · σ = 381 D⁻⁰·⁷¹',d=>381*d**(-.71),
      {fit:([d])=>({title:['Twiss · 理论估计','Twiss · theoretical estimate'],label:'σ',value:603*d**(-.68),unit:'MPa'})})
  },
  olivineDensity,
  {
    id:'rho-ol',family:'density',phases:['ol'],name:['橄榄石 · 淬火单晶位错密度','Olivine · quenched single crystals'],
    output:differential,refs:['Bai92','KW80','Tw86'],
    note:['Bai 与 Kohlstedt 式（2），San Carlos 橄榄石单晶，1300–1500 °C、16–150 MPa。带载淬火、氧化装饰。按单位体积的位错线总长计，复杂构型须几何校正，避免用退火后的密度或仅用 GND。表 1 的 1 个密度单位为 10⁷ cm⁻²，即 10¹¹ m⁻²。示例 7201 实测 30 MPa。',
      'Bai & Kohlstedt Eq. 2, San Carlos olivine single crystals, 1300–1500 °C and 16–150 MPa. Quenched under load, oxidation decoration. Use line length per volume with geometric correction for complex arrays. Avoid annealed densities and GND-only measurements. Table 1 gives units of 10⁷ cm⁻² = 10¹¹ m⁻². Sample 7201 was run at 30 MPa.'],
    model:scalar(field(['淬火位错密度 ρ','Quenched dislocation density ρ'],'m⁻²',1.8e11),[4e10,2.05e12],
      'ρ b² = 1.74 × 10⁻³ (σ/μ)¹·³⁷   ·   μ = 65 GPa, b = 0.5 nm',
      rho=>65000*(rho*(.5e-9)**2/.00174)**(1/1.37),{inputRange:[4e10,2.05e12],stressRange:[16,150]})
  },
  taylorStrain,
  ...calciteRocks,
  ...saltEdges,
  ...haliteDensity,
  plattDensity,
  {
    id:'taylor',family:'density',phases:['rock'],name:['Taylor 林位错强化关系','Taylor forest hardening'],
    output:['滑移系分切应力','Resolved shear stress'],refs:['Kim24','Tay34','Tw86'],
    note:['按 Kim 等图 3 及方法部分的林位错形式。输入穿过活跃滑移面的位错密度和材料特定的相互作用系数。晚期加工硬化模型，示例仅供演示。原研究对象为胶体晶体，岩石应用需独立约束 α、滑移系和晶向。','Forest-hardening form in Kim et al., Fig. 3 and Methods. Use density piercing active slip planes and a material-specific interaction factor. Late-stage hardening in colloidal crystals. Example values only. Rocks require independent constraints on α, slip systems and orientation.'],
    model:{fields:[field(['林位错密度 ρf','Forest dislocation density ρf'],'m⁻²',1e12),field(['剪切模量 G','Shear modulus G'],'GPa',70),
      field(['柏氏矢量 b','Burgers vector b'],'nm',0.5),field(['相互作用系数 α','Interaction factor α'],'',0.3)],
      domain:[1e10,1e15],formula:'τ = α G b √ρf',calculate:(rho,g,b,alpha)=>alpha*g*b*Math.sqrt(rho)/1e6}
  },
  {
    id:'rho-mantle',family:'density',phases:['ring','brg'],name:['林伍德石与布里奇曼石 · 同载对照','Ringwoodite and bridgmanite · matched loading'],
    output:['同载位错密度对照','Density comparison under matched loading'],refs:['Fei17'],
    note:['约 23.3 GPa、2000 K 后继续加压 0.1 GPa。在同载假设下，TEM 所测林伍德石和布里奇曼石的位错密度分别为 2.65 和 1.83 µm⁻²。压机增压量不能当作样品差应力。没有独立的绝对应力标定。','At ~23.3 GPa and 2000 K, a further 0.1 GPa was applied. Under presumed equal loading, TEM densities were 2.65 and 1.83 µm⁻² in ringwoodite and bridgmanite. The pressure increment cannot provide differential stress. No absolute calibration.']
  },
  {
    id:'gnd',family:'density',phases:['qz','ol'],name:['HR-EBSD · 几何必需位错','HR-EBSD · GND density'],
    output:['局部应力非均匀性','Local stress heterogeneity'],refs:['Wi26','Wa19','Wa17','Wa16'],
    note:['由取向梯度约束 GND 密度下限。步长、图样质量和可用滑移系都会影响反演。GND 只覆盖总位错的一部分。作者预印本式 1 为总密度估计，按所列参数和斜率 0.17 GPa² 复算约 1.96 × 10¹⁵ m⁻²，和表 1 的 6.1 × 10¹⁵ m⁻² 不符。','Orientation gradients constrain a lower bound on GND density. Step size, pattern quality and slip systems matter. GNDs account for only part of the total density. For total density, the preprint’s Eq. 1 at slope 0.17 GPa² gives ~1.96 × 10¹⁵ m⁻² with the stated constants, inconsistent with Table 1 (6.1 × 10¹⁵ m⁻²).']
  },
  ...gndModels,
  ...quartzElastic,
  freeSurface,quigBand,rubySplit,
  ...cubicHost,
  {
    id:'raman',family:'elastic',phases:['qz','grt'],name:['石英包裹体 · 三峰拉曼','Quartz inclusions · three-band Raman'],
    output:residual,refs:['RZ23','Re18'],
    note:['输入相对于常压参照的峰位移。按 2023 年补充表 Calculation，假设 σₐ = σᵦ，保留 σc − σa 的符号。P 为残余平均压力，两个差应力独立报告。','Enter shifts relative to an ambient standard. Follow the 2023 Calculation sheet with equal basal stresses and signed σc − σa. P is residual mean pressure. Compare both stress estimates independently.'],
    model:{
      fields:ramanFields, calculate:quartzRaman,
      outputs:[['残余压力 P₂₀₆','Residual P₂₀₆'],['差应力 σ₁₂₈','Signed σ₁₂₈'],['差应力 σ₄₆₄','Signed σ₄₆₄']],
      formula:'P₂₀₆ = 0.0326 Δν₂₀₆ + 0.00046 Δν₂₀₆² (GPa)\nσᵢ = 1.5 (Δνᵢ − Δνᵢʰ) / kᵢ (GPa)\nk₁₂₈ = 1.8   ·   k₄₆₄ = −2.7   ·   Eq. 13–14'
    }
  },
  {
    id:'radial-xrd',family:'elastic',phases:['rock'],name:['径向衍射 · 多峰平均','Radial XRD · reflection average'],
    output:['轴向差应力','Axial stress difference'],refs:['Sin14','Sin09','Sin98'],
    note:['式 6，轴对称压缩。逐峰拟合 d/dₚ 对 1−3cos²ψ 的斜率，再取平均。使用该压力下的集合体剪切模量，假设各向异性修正 f ≈ 1。若只有一个反射，改用单晶面法。','Equation 6 for axial compression. Average the per-reflection slopes of d/dₚ against 1−3cos²ψ. Use aggregate shear modulus at pressure. Assumes f ≈ 1. For a single reflection use the individual-reflection method.'],
    model:{fields:[field(['多峰平均斜率 ⟨Q⟩','Mean slope ⟨Q⟩'],'',0.001),field(['集合体剪切模量 G','Aggregate shear modulus G'],'GPa',50)],
      formula:'t = 6 G ⟨Q⟩   (GPa)',calculate:(q,g)=>6000*q*g,domain:[1e-5,0.005]}
  },
  ...diffraction,
  {
    id:'hr-ebsd',family:'elastic',phases:['ol','qz','cpx','rock'],name:['HR-EBSD · 弹性畸变','HR-EBSD · elastic distortion'],
    output:['相对残余应力场','Relative residual stress field'],refs:['Wi26','Wa17','V24','Go25'],model:elasticTensor,
    note:['仅进行应变到应力的换算。先用参考花样和自由表面条件恢复完整的相对弹性应变。输入无量纲张量应变（拉伸为正，剪切项无需自行乘 2）。刚度矩阵须与应变同坐标系，顺序 11、22、33、23、13、12。示例用 Gonzalez 等表 S3 的石英晶体刚度，其他矿物或取向请替换。输出为相对参考点的应力变化。','Strain-to-stress conversion only. Recover full relative elastic strain first using reference patterns and the free surface condition. Use dimensionless tensor strains, tension positive, without doubling shear terms. Match stiffness and strain frames. Voigt order 11, 22, 33, 23, 13, 12. Replace the example quartz crystal stiffness (Gonzalez et al., Table S3) for other orientations or minerals. Outputs are stress changes from the reference.']
  },
  {
    id:'quig',family:'elastic',phases:['qz','grt'],name:['石榴子石包石英 · QuiG','Quartz in garnet · QuiG'],
    output:pressure,refs:['Go25','Pum24','Bo19','Th18'],
    note:['用残余应变、主客矿物状态方程与独立温度求捕获压力。2025 年研究单独评估拉张情形。检查裂隙、包裹体形状与距自由表面的距离。','Use residual strain, host and inclusion equations of state and an independent temperature. The 2025 study tests tension. Check cracks, shape and distance to the free surface.']
  },
  {
    id:'quig-stress',family:'elastic',phases:['qz','grt'],name:['石英包裹体应变与石榴子石压溶','Quartz strain and garnet pressure solution'],
    output:['差应力方向与大小约束','Differential stress and orientation constraints'],refs:['V21','Pum24'],stage:abstract,
    note:['将石英包裹体弹性应变与石榴子石的压溶截切和形状优选方位对照。需检查不同显微构造是否同期，并排查包裹体再平衡。','Compare elastic strain in quartz inclusions with pressure-solution truncations and shape fabrics of garnet. Check for contemporaneous structures and inclusion re-equilibration.']
  },
  ...zirconQuartz,
  {
    id:'zircon-quartz',family:'elastic',phases:['qz','zrn'],name:['石英包锆石 · 刚性包裹体','Zircon in quartz · stiff inclusions'],
    output:pressure,refs:['Gb24'],
    note:['2024 年合成实验显示，冷却中石英的非弹性变形可能导致捕获压力高估。锆石在 β 石英中被捕获时，α–β 相变可能重置应变。','In the 2024 synthesis experiments, inelastic deformation of quartz during cooling led to overestimated entrapment pressures. The α–β transition may reset strains of zircon trapped in β-quartz.']
  },
  {
    id:'spinel-olivine',family:'elastic',phases:['sp','ol'],name:['橄榄石包尖晶石 · 地幔捕虏体','Spinel in olivine · mantle xenoliths'],
    output:pressure,refs:['Ha22','Ha22a'],
    note:['图 7a 中正残余压力要求地表热流约高于 45–50 mW/m²。用尖晶石状态方程、残余压力、捕获温度及橄榄石弹性参数约束捕获条件。需按成分修正端元性质，检查裂隙与界面松弛。','Positive residual pressure in Fig. 7a requires surface heat flow above ~45–50 mW/m². Combine the spinel equation of state, residual pressure, entrapment temperature and olivine elasticity. Adjust end-member properties for composition and check for cracks or interfacial relaxation.']
  },
  {
    id:'spinel-opx',family:'elastic',phases:['sp','opx'],name:['斜方辉石包尖晶石','Spinel in orthopyroxene'],
    output:pressure,refs:['Ha22'],
    note:['MgAl₂O₄ 包裹体，图 7b 中正残余压力要求地温线对应的地表热流约高于 50–60 mW/m²。需状态方程、捕获温度和阳离子有序度校正。','For MgAl₂O₄ inclusions, positive residual pressure in Fig. 7b requires geotherms equivalent to surface heat flow above ~50–60 mW/m². Supply equations of state, trapping temperature and a cation-order correction.']
  },
  {
    id:'spinel-host',family:'elastic',phases:['sp','ol','opx','cpx'],name:['尖晶石包橄榄石或辉石','Olivine or pyroxene in spinel'],
    output:pressure,refs:['Ha22'],
    note:['MgAl₂O₄ 为主矿物。图 9 中橄榄石、斜方辉石和单斜辉石包裹体保持正残余压力对应的地表热流分别约低于 50、60 和 70 mW/m²。需主客矿物状态方程和温度约束。','MgAl₂O₄ host. Figure 9 predicts positive residual pressures below surface heat flows of ~50, 60 and 70 mW/m² for olivine, orthopyroxene and clinopyroxene inclusions, respectively. Requires both equations of state and a temperature constraint.']
  },
  {
    id:'ruby',family:'elastic',phases:['ruby'],name:['红宝石 · R₁ 与 R₂ 荧光','Ruby · R₁ and R₂ fluorescence'],
    output:['有符号应力分量','Signed stress components'],refs:['Co19','Co17','Mo84','To08'],model:rubyModel,
    note:['刚玉中 Cr³⁺ 谱线。输入已扣除温度和成分效应的波数位移，压缩为负。σₐ = (σ₁₁ + σ₂₂)/2。双峰可分解两项独立分量。限线性响应，勿代替高压非线性标尺。','Cr³⁺ in corundum. Subtract thermal and composition effects. Wavenumber shifts are negative in compression. σₐ = (σ₁₁ + σ₂₂)/2. Two independent components in the linear regime. Avoid high-pressure nonlinear scales.']
  },
  {
    id:'zig',family:'elastic',phases:['zrn','grt'],name:['石榴子石包锆石 · ZiG','Zircon in garnet · ZiG'],
    output:pressure,refs:['Cam22','Ma19'],
    note:['高温下锆石包裹体应变可重置。高温拉曼位移归零温度（约 ±50 K）约束等容线起点，单独不能确定捕获压力。结合生长环带、热史与弹性松弛评估记录阶段。','Test for high-temperature resetting. Zero Raman shift on heating (±50 K) constrains the isomeke foot, insufficient alone for entrapment pressure. Use growth zoning, thermal history and elastic relaxation to identify which stage is preserved.']
  },
  {
    id:'diamond',family:'elastic',phases:['dia','ol'],name:['金刚石包橄榄石 · 源区压力','Olivine in diamond · source pressure'],
    output:['源区压力 P₀','Source pressure P₀'],refs:['Iz99'],model:diamondModel,
    note:['Izraeli 等的线性近似。输入橄榄石包裹体内压（GPa）和独立温度（°C）。西伯利亚样品约 1200 °C，源区约 4.4–5.2 GPa。该范围为应用实例。','Izraeli et al. linear approximation with olivine inclusion pressure (GPa) and independent temperature (°C). The Siberian example at ~1200 °C gave 4.4–5.2 GPa. This is a case study range.']
  },
  {
    id:'twins',family:'twin',phases:['cal'],name:['方解石 · 孪晶密度 Hill 拟合','Calcite · twin density, Hill fit'],
    output:differential,refs:['Ru22','Ry13'],
    note:['式 3，采用校正倾角后的真实孪晶密度。含室温、围压 225 MPa 的 Carrara 大理岩实验。拟合标准误差约 41 MPa，高密度时趋近饱和。','Equation 3 uses true, inclination-corrected twin density. Includes Carrara marble at room temperature and 225 MPa confinement. Fit standard error ≈41 MPa. Saturates at high densities.'],
    model:scalar(field(['真实孪晶密度 ρ','True twin density ρ'],'mm⁻¹',35),[1,300],
      'σ = 545 / [1 + (71.6/ρ)⁰·⁶⁹]', rho=>545/(1+(71.6/rho)**0.69))
  },
  calciteTwins2013,
  ...twinFits,
  ...calciteTwins,
  ...twinCaps,
  {
    id:'twin-tensor',family:'twin',phases:['cal'],name:['多期方解石孪晶 · 反演后主应力','Polyphase calcite twins · post-inversion stresses'],
    output:['主应力大小','Principal stress magnitudes'],refs:['Ya26','Sh25','Ya15','La92'],model:twinPrincipal,
    note:['先用孪生及未孪生 e 面产状与滑移方向分离各期张量。本步只将单期反演的 k 和 Φ 换算为主应力，压缩为正。需独立确定临界分切应力和平均应力。示例为模拟值。2026 年研究指出 k > 30 时量值精度降低。','First separate stress tensors using twinned and untwinned e-plane orientations and slip directions. This step converts recovered k and Φ for one event to compression-positive magnitudes. Supply independent CRSS and mean stress. Synthetic example. The 2026 study reports reduced accuracy for k > 30.']
  },
  {
    id:'sedimentary',family:'geometry',phases:['cal','rock'],name:['层平行缝合线 · 埋藏应力','Bedding-parallel stylolites · burial'],
    output:['垂向正应力 σᵥ','Vertical normal stress σᵥ'],refs:['Koe26','Be20'],model:stylolite,
    note:['SRIT 式 5–6。仅限单轴应变且面内应力相等的沉积缝合线。交叉长度取自多尺度粗糙度谱。示例弹性常数需按岩性调整。','SRIT equations 5–6 assume uniaxial strain and equal in-plane stresses. Obtain the crossover length from a multiscale roughness spectrum. Replace example constants with rock-specific measurements.']
  },
  {
    id:'tectonic',family:'geometry',phases:['cal','rock'],name:['构造缝合线 · 倾角校正','Tectonic stylolites · tilt correction'],
    output:['主应力大小','Principal stress magnitudes'],refs:['Koe26','Eb10'],model:tectonicModel,
    note:['垂直构造缝合线，σ₁ 垂直于缝合面，θ 为 σ₂ 与铅直的夹角。由式 2–4、9 联立求全压缩解，避免附录角度代换的符号不一致。需要独立垂向应力和面内交叉长度极值。检查齿柱是否垂直于缝合面并恢复后期被动旋转。','Vertical plane with σ₁ normal to it. θ measures the tilt of σ₂ from vertical. Solve the compressive branch of Eqs. 2–4 and 9 directly to avoid inconsistent signs in the appendix. Supply independent overburden stress and in-plane extrema. Check teeth normal to the plane and restore any later passive rotation.']
  },
  styloliteKnown,
  burial,
  ...boudinFits,
  nearEnd,
  amphibole,
  feldsparBreak,
  shearZones,
  glaucophaneBreak,
  glaucophaneStrength,
  faultSlip,
  fractures,
  {
    id:'lamellae',family:'geometry',phases:['qz'],name:['石英变形纹与应力轴','Quartz deformation lamellae'],
    output:['应力轴方向','Stress orientations'],refs:['Sc65'],
    note:['由石英光轴、变形纹极点与褶皱几何重建应力轴。需考虑早期变形纹后期被动旋转和主轴互换。单独使用不约束 MPa 量值。','Use quartz optic axes, lamella poles and fold geometry. Check passive rotation and ambiguity in assigning principal directions. Orientations alone lack a stress scale.']
  },
  ...griggsCorrections,
  ...[0.2,1].map(step=>({
    id:step===1?'perimeter-1':'perimeter-02',family:'other',phases:['qz'],
    name:['石英 · 全颗粒周长密度 '+step+' µm','Quartz · perimeter density '+step+' µm'],
    output:differential,refs:step===1?['J26']:['J26','G20'],
    note:['Black Hills 石英岩。按颗粒数对每粒的周长/面积取平均，包含残斑。≥10° 晶界，排除触边、索引率低于 50% 的颗粒，平滑晶界 5 次并剔除直径小于 2 µm 的颗粒。'+(step===1?'1 µm 高应力端饱和，排除 W1051，残差标准误 0.061（约 15%）。':'0.2 µm 共 9 组，残差标准误 0.055（约 13%）。原文重采样约 200–300 粒趋于稳定，图幅应有代表性。'),'Black Hills quartzite. Average the individual perimeter-to-area ratios by grain count, including relicts. Use ≥10° boundaries. The script excludes edge and <50% indexed grains, smooths boundaries five times and removes grains below 2 µm. '+(step===1?'High-stress saturation excludes W1051. RSE 0.061 (~15%).':'All nine samples. RSE 0.055 (~13%). Resampling stabilized at ~200–300 grains in representative maps.')],
    model:scalar(field(['平均周长密度 R','Mean perimeter density R'],'µm⁻¹',0.5),[0.15,1.2],
      'R = Σ(Pᵢ/Aᵢ)/N   ·   log₁₀σ = 2.24 + '+(step===1?'0.90':'0.99')+' log₁₀R',
      r=>10**2.24*r**(step===1?0.90:0.99),{inputRange:step===1?[.15,.869]:[.188,1.017],stressRange:[34,step===1?149:189],wall:step===.2?wallComparison(true):null,fit:([r])=>perimeterFit(step,r)})
  })),
  orientation,
  chemistry,
  {
    id:'ol-in-situ',family:'density',phases:['ol'],name:['橄榄石 · 高压装置原位应力计','Olivine · in situ high-pressure gauge'],
    output:['装置内应力约束','Stress constraint in a pressure assembly'],refs:['W88','KW80'],
    note:['天然橄榄石自由位错。NaCl 组 2 × 10⁶ cm⁻² 对应 <14 MPa，BN 组约 10⁹ cm⁻² 对应约 300 MPa。两组为不同条件下的观察值，不宜连成标定曲线。','Free dislocations in natural olivine. The NaCl assembly yielded 2 × 10⁶ cm⁻² (<14 MPa) and BN ~10⁹ cm⁻² (~300 MPa). These observations under different conditions do not define a calibration curve.']
  },
  ...quartzWork
];

export function evaluate(entry, values) {
  const {model} = entry;
  if (!model || values.length!==model.fields.length) return null;
  const parsed = values.map((v,i)=>model.fields[i].parse ? model.fields[i].parse(v) : v);
  if (!parsed.every((v,i)=>model.fields[i].matrix ? Array.isArray(v) : Number.isFinite(v))) return null;
  values = parsed;
  if (model.valid) {
    if (!model.valid(values)) return null;
  } else if (entry.id==='raman') {
    if (values[0]<0) return null;
  } else if (values.some(n=>n<=0)) return null;
  if (entry.id==='sedimentary' && values[2]>=0.5) return null;
  const result = model.calculate(...values);
  const outputs = Array.isArray(result) ? result : [result];
  if (!outputs.every(Number.isFinite)) return null;
  if (!Array.isArray(result) && (result<0 || (!result && !model.allowZero))) return null;
  const outside = (x,limits) => limits && (x<limits[0] || x>limits[1]);
  const warnings = [];
  const warning=model.warn?.(values,outputs);
  if(warning) warnings.push(warning);
  if (outside(values[0],model.inputRange) || (!model.inputRange&&outside(outputs[0],model.stressRange))) {
    warnings.push(['超出标定区间，结果为外推。','Outside the calibration range. This estimate is an extrapolation.']);
  }
  if (model.inputRange && !outside(values[0],model.inputRange) && outside(outputs[0],model.stressRange)) {
    warnings.push(['输入在实测范围内，但拟合应力超出实验应力范围。','Measured input is in range, but the fitted stress lies outside the experimental stress range.']);
  }
  if (entry.id==='qz-fixed' && values[0]<10) warnings.push(['细粒样品优先采用滑动分辨率标定。','Prefer the sliding-resolution calibration for fine grains.']);
  if (entry.id==='raman') {
    const [p,s128,s464] = outputs;
    if (p>2000 || Math.max(Math.abs(s128),Math.abs(s464))>600)
      warnings.push(['超出 0–2 GPa 静水或约 0.6 GPa 单轴实验范围。','Outside the 0–2 GPa hydrostatic or ~0.6 GPa uniaxial experimental range.']);
    if (Math.abs(s128-s464)>1000)
      warnings.push(['两峰结果相差超过 1 GPa，按作者标准应剔除。','The two estimates differ by more than 1 GPa. Reject this inclusion following the authors’ criterion.']);
  }
  const estimate={outputs,warnings,fit:model.fit?.(values)};
  if(model.wall&&!outside(values[0],model.inputRange)) estimate.wall=model.wall.compute(values[0]);
  return estimate;
}
