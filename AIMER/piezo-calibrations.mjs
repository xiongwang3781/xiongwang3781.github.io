// Inputs use the units shown beside each field. Stress results are in MPa.
const field = (zh,en,unit,example) => ({label:[zh,en],unit,example});
const differential = ['差应力','Differential stress'];
const axial = ['轴向差应力','Axial differential stress'];
const theory = ['理论估算','Theoretical estimate'];
const R = 8.314462618; // J mol⁻¹ K⁻¹
const temperature = t => field('变形温度','Deformation temperature','°C',t);
const quartzSize = d => field('再结晶粒径 D（二维均方根）','Recrystallized size D (2D RMS)','µm',d);

export const olivineCrystal = [
  {
    id:'ol-crystal',family:'grain',phases:['ol'],refs:['Ka80'],output:axial,
    name:['橄榄石单晶 · 光学截距','Olivine single crystals · optical intercepts'],
    note:['常压单晶压缩，主要为 1923 K、[101]c 取向。约 40–60% 应变后近完全再结晶，用光学截距法测量。系数 (8.3 +5.0/−3.1) × 10³，指数 −1.18 ± 0.11。多晶综合标定另列。',
      'Compression at 1 atm, mainly [101]c at 1923 K. Optical intercepts after near-complete recrystallization at ~40–60% strain. Prefactor (8.3 +5.0/−3.1) × 10³, exponent −1.18 ± 0.11. See the separate polycrystal compilation.'],
    model:{fields:[field('再结晶粒径 dɡ','Recrystallized size dɡ','µm',80)],domain:[29,185],stressRange:[25,120],
      formula:'dɡ = 8300 σ⁻¹·¹⁸',calculate:d=>(8300/d)**(1/1.18)}
  },
  {
    id:'sg-ol-crystal',family:'subgrain',phases:['ol'],refs:['Ka80'],output:axial,
    name:['橄榄石单晶 · 胞壁间距','Olivine single crystals · cell walls'],
    note:['常压高温压缩。动态再结晶后在光学显微镜下量取近等轴胞状结构的壁间距。图 2 包含 1773 和 1923 K 两组实验。分布不均，作者仅作粗估。系数 (2.8 +1.5/−1.0) × 10²，指数 −0.67 ± 0.10。25–120 MPa 为实验应力范围。',
      'High-temperature compression at 1 atm. Optical spacing of approximately equiaxed cell walls after dynamic recrystallization. Fig. 2 includes 1773 and 1923 K. Heterogeneity makes this a rough estimate. Prefactor (2.8 +1.5/−1.0) × 10², exponent −0.67 ± 0.10. Experimental stresses span 25–120 MPa.'],
    model:{fields:[field('胞壁间距 dₛ','Cell wall spacing dₛ','µm',20)],domain:[11,33],stressRange:[25,120],
      formula:'dₛ = 280 σ⁻⁰·⁶⁷',calculate:d=>(280/d)**(1/.67)}
  }
];

// Ter Heege et al., p. 50. Equation 1 has a POSITIVE thermal term.
export const halite = [true,false].map(median=>{
  const [logK,p,Q,r2] = median?[.43,1.40,7700,.85]:[-1.55,1.85,14200,.83];
  const errors=median?'±0.18, ±0.17, ±2.1':'±0.24, ±0.23, ±2.8';
  const discrepancy=median?['p 取 1.40，结论段印作 0.40','p = 1.40, printed as 0.40 in the conclusions']:
    ['log₁₀K 误差取 ±0.24，结论段印作 ±2.8','log₁₀K uncertainty ±0.24, printed as ±2.8 in the conclusions'];
  return {
    id:median?'halite-grain':'halite-mean',family:'grain',phases:['hal'],refs:['TH05','Ba23'],output:['流动应力','Flow stress'],
    name:median?['湿岩盐 · 中位径','Wet halite · median']:['湿岩盐 · 算术平均径','Wet halite · arithmetic mean'],
    note:['全再结晶湿合成岩盐，水含量 >10 ppm（质量），围压 50 MPa，约 75–240 °C。全分布二维等效圆直径，无立体校正。拟合剔除图 6 两个异常点。R² = '+r2+'。按表 2，'+discrepancy[0]+'。log₁₀K、p、ΔQ/a (kJ/mol) 误差依次为 '+errors+'。天然盐须排查溶解沉淀和第二相钉扎。',
      'Fully recrystallized synthetic halite, >10 ppm water by mass, 50 MPa confinement, ~75–240 °C. Full 2D ECD distribution without stereological correction. Two outliers in Fig. 6 omitted. R² = '+r2+'. Table 2 gives '+discrepancy[1]+'. Errors in log₁₀K, p and ΔQ/a (kJ/mol) are '+errors+'. Check natural samples for solution transfer and pinning.'],
    model:{
      fields:[median?field('中位径 d','Median d','µm',173):field('算术平均径 d','Arithmetic mean d','µm',226),temperature(150)],
      formula:'d = 3.99 × 10⁻⁴ · 10^('+logK+') · (σ/15000)^(−'+p+') · exp('+Q+'/(RT))  ·  T = °C + 273.15',
      calculate:(d,t)=>15000*(3.99e-4*10**logK*Math.exp(Q/(R*(t+273.15)))/d)**(1/p),
      domain:median?[95,380]:[145,625],stressRange:[7,22],
      warn:([,t])=>t<75||t>240?['超出论文概述的温度范围（75–240 °C）。','Outside the reported nominal temperatures (75–240 °C).']:null
    }
  };
});

// Platt (2023), Table 2. Keep prefactors in SI. No rounded intercepts in the calculations.
// phase, labels, subgrain exponent, Ksm, Ks10, KDmin
const platt = [
  ['qz','石英','Quartz',-1.065,1006,5531,4.322e9],
  ['ol','橄榄石','Olivine',-1.078,2985,16416,1.043e10],
  ['cal','方解石','Calcite',-1.087,831.9,4575,1.994e9],
  ['fs','长石','Feldspar',-1.093,2384,13114,4.077e9]
];
const subgrainLimit = sigma => sigma<40||sigma>300?
  ['超出理论近似较可靠的 40–300 MPa，低应力下位错分配及高应力下非线性会影响估算。','Outside the approximate 40–300 MPa window. Dislocation partitioning at low stress and nonlinearity at high stress limit accuracy.']:null;

export const plattSubgrains = platt.flatMap(([phase,zh,en,q,km,k10])=>[true,false].map(mean=>{
  const k=mean?km:k10;
  const calculate=d=>(d*1e-6/k)**(1/q)/1e6;
  return {
    id:'sg-platt-'+phase+(mean?'-mean':'-10'),family:'subgrain',phases:[phase],refs:['Pl23'],output:differential,stage:theory,
    name:[zh+' · Platt '+(mean?'1–10° 平均':'10° 亚晶'),en+' · Platt '+(mean?'1–10° mean':'10° subgrains')],
    note:mean?['取 1–10° 亚颗粒的二维数量加权平均尺度。式（15）假定频率与粒径平方成反比。适用于稳态位错蠕变，约 40–300 MPa 为理论近似区间。','Use the number-weighted 2D mean for 1–10° subgrains. Eq. 15 assumes frequency scales as inverse size squared. Steady dislocation creep, approximately 40–300 MPa for the theoretical approximation.']:
      ['仅输入错取向约 10° 的亚颗粒尺度。模型假设接近亚晶旋转成核条件，不能直接代入全体亚颗粒平均值。约 40–300 MPa 为理论近似区间。','Enter only the size at ~10° misorientation near subgrain rotation nucleation. A population mean would bias this result. The theoretical approximation is limited to ~40–300 MPa.'],
    model:{fields:[mean?field('平均亚颗粒粒径 dₘ','Mean subgrain size dₘ','µm',4):field('10° 亚颗粒粒径 d₁₀','10° subgrain size d₁₀','µm',20)],
      formula:(mean?'dₘ':'d₁₀')+' (m) = '+k+' · σ (Pa)^('+q+')',
      domain:mean?[1,25]:[5,125],calculate,warn:([d])=>subgrainLimit(calculate(d))}
  };
}));

export const plattAngle = {
  id:'sg-platt-angle',family:'subgrain',phases:['qz','ol','cal','fs'],refs:['Pl23'],stage:theory,output:differential,
  name:['已知错取向 · Platt 式（14）','Known misorientation · Platt Eq. 14'],
  note:['按指定错取向的亚颗粒尺度估算，内部角度为弧度。适用稳态位错蠕变，约 40–300 MPa。示例为石英。表 2 的 (d꜀ nm, G GPa, b nm) 依次为石英 (528,44.1,0.5)、橄榄石 (743,73,0.5)、方解石 (419,32.23,0.637)、长石 (951,38,0.74)。',
    'Use size at a specified angle, converted to radians. Steady dislocation creep at ~40–300 MPa. Quartz example. Table 2 (dc nm, G GPa, b nm) gives quartz (528,44.1,0.5), olivine (743,73,0.5), calcite (419,32.23,0.637), feldspar (951,38,0.74).'],
  model:{
    fields:[field('亚颗粒尺度 dθ','Subgrain size dθ','µm',10),field('错取向 θ','Misorientation θ','°',5),
      field('初始亚晶壁间距 d꜀','Initial wall spacing dc','nm',528),field('剪切模量 G','Shear modulus G','GPa',44.1),
      field('柏氏矢量 b','Burgers vector b','nm',.5),field('系数 χ','Factor χ','',.5)],
    formula:'dθ = d꜀ θ(rad) [0.901 χG/σ − 6.96 nm/b]',
    calculate:(d,a,dc,G,b,chi)=>.901*chi*G*1000/(1000*d/(dc*a*Math.PI/180)+6.96/b),
    valid:values=>values.every(x=>x>0)&&values[1]<=10,
    reason:['各项须为正，错取向须 ≤ 10°。','Use positive values and a misorientation ≤ 10°.'],
    warn:values=>subgrainLimit(plattAngle.model.calculate(...values)),domain:[1,50]
  }
};

export const plattGrains = platt.map(([phase,zh,en,q,,k10,kMin])=>{
  // Appendix B, step 5. For feldspar retain the author's explicit coefficient in §11.
  const intersection=(kMin/k10)**(1/(q+1.846));
  const k=phase==='fs'?6.11e6:k10*intersection**(q+1.46);
  const source=phase==='fs'?['采用正文给出的长石系数，主要依据斜长石。','Uses the published feldspar prefactor, based mainly on plagioclase.']:
    ['按附录 B，由表 2 的 10° 亚颗粒线与 Dmin 线交点求系数。','Prefactor derived at the intersection of the 10° and Dmin lines in Table 2 following Appendix B.'];
  return {
    id:'grain-platt-'+phase,family:'grain',phases:[phase],refs:['Pl23'],output:differential,stage:theory,
    name:[zh+' · Platt 近似粒径关系',en+' · Platt grain-size approximation'],
    note:[source[0]+' 斜率 −1.46 ± 0.4。仅作动态再结晶机制的近似估算。成核、晶界迁移及后期长大可造成偏离，优先使用实测标定。',
      source[1]+' Slope −1.46 ± 0.4. Approximate dynamic recrystallization estimate. Nucleation mechanism, boundary migration and later growth can shift sizes. Prefer matched experimental fits.'],
    model:{fields:[field('再结晶颗粒粒径 D','Recrystallized grain size D','µm',20)],domain:[2,150],
      formula:'D (m) ≈ '+Number(k.toPrecision(8))+' · σ (Pa)^(−1.46)',
      calculate:d=>(k/(d*1e-6))**(1/1.46)/1e6}
  };
});

export const plattDensity = {
  id:'rho-free',family:'density',phases:['qz','ol','cal','fs','rock'],refs:['Pl23'],stage:theory,output:differential,
  name:['自由位错 · Taylor 差应力','Free dislocations · Taylor differential stress'],
  note:['稳态位错蠕变下的平方律假设。χ 约为 0.5，示例采用石英参数。请区分自由位错、林位错及含缠结的总位错。橄榄石中间应力段、扩散蠕变和 Peierls 蠕变可能偏离此式。',
    'Assumes quadratic scaling in steady dislocation creep with χ ~0.5. Quartz example. Distinguish free dislocations from forest or total densities with tangles. Intermediate stresses in olivine, diffusion creep and Peierls creep can deviate.'],
  model:{fields:[field('自由位错密度 ρ','Free dislocation density ρ','m⁻²',1e14),field('剪切模量 G','Shear modulus G','GPa',44.1),
    field('柏氏矢量 b','Burgers vector b','nm',.5),field('系数 χ','Factor χ','',.5)],
    domain:[1e11,1e15],formula:'σ (MPa) = 10⁻⁶ χ G (GPa) b (nm) √ρ (m⁻²)',calculate:(r,G,b,chi)=>1e-6*chi*G*b*Math.sqrt(r)}
};

const axialEquivalent=['剪切换算的轴向等效应力','Axial equivalent from shear'];
const shear=['剪应力 τ','Shear stress τ'];
const invariant=['von Mises 等效应力 √(3J₂)','von Mises stress √(3J₂)'];
const quartzEnds=d=>[(3589/d)**(1/1.26),(188/d)**(1/.72)];
const mapShear=tau=>10.38*tau**.57;
// Measured ranges from S1, including Cross et al. repeat measurements linked by sample ID.
const geometryWarning=([d],mode)=>{
  const [sigma,tau]=quartzEnds(d);
  const ax=mode!==0&&(d<1.9||d>61||sigma<34||sigma>416);
  const sh=mode!==-1&&(d<1.12||d>9.4||tau<76||tau>1007.5);
  if(!ax&&!sh) return null;
  return [(ax&&sh?'轴压和剪切':ax?'轴压':'剪切')+'的粒径或应力超出表 S1 实测范围，涉及外推。',
    (ax&&sh?'Both geometries':ax?'Axial results':'Shear results')+' extend beyond observed sizes or stresses in Table S1.'];
};
const endMemberNote=[
  '按加载方式选读。表 S1 轴压 36 个读数（含重复测量），D = 1.9–61 µm，σ = 34–416 MPa，750–1100 °C。45° 一般剪切 20 个读数，D = 1.12–9.4 µm，τ = 76–1007.5 MPa，700–1000 °C。用刊出系数在 D = 10 µm 时得到 105.90 MPa，表 3 列 106.33 MPa。表 3 的 5–20 µm 是算例。轴压系数及指数的 95% 置信区间为 1960–6574 和 −1.39 至 −1.14。',
  'Select by geometry. Table S1 has 36 axial size measurements including repeat measurements (1.9–61 µm, 34–416 MPa, 750–1100 °C) and 20 general shear measurements with 45° blocks (1.12–9.4 µm, 76–1007.5 MPa, 700–1000 °C). Eq. 6 matches grain size. At D = 10 µm its printed coefficients give 105.90 MPa versus 106.33 in Table 3. The 5–20 µm values are examples. Axial prefactor and exponent 95% intervals are 1960–6574 and −1.39 to −1.14.'
];

const unifiedFormula='S = √(3J₂) = (D/H)^(1/q), q = −0.72 + 0.54k, h = 188 · 3^0.36, H = h + (h − 3589)k';
function unifiedStress(d,k) {
  const h=188*3**.36;
  return (d/(h+(h-3589)*k))**(1/(-.72+.54*k));
}
const lode=xi=>-(2+9*xi**2)/(2*(1+3*xi**2)**1.5);

export const quartzGeometry = [
  {
    id:'qz-geometry',family:'grain',phases:['qz'],refs:['Jo26'],output:['轴压与一般剪切','Axial and general shear'],
    name:['石英 · 轴压与剪切端元','Quartz · axial and shear end-members'],note:endMemberNote,
    model:{fields:[quartzSize(5)],outputs:[axial,shear,axialEquivalent],warn:geometryWarning,
      formula:'D = 3589 σₐₓ⁻¹·²⁶ = 188 τ⁻⁰·⁷²   ·   σeq = 10.38 τ⁰·⁵⁷',
      calculate:d=>{
        const [sigma,tau]=quartzEnds(d);
        return [sigma,tau,mapShear(tau)];
      }}
  },
  {
    id:'qz-invariants',family:'grain',phases:['qz'],refs:['Jo26'],output:invariant,stage:theory,
    name:['石英 · 已知 Lode 参数','Quartz · known Lode parameter'],
    note:['压缩取负，k = cos(3θ)。轴压 k = −1，简单剪切 k = 0 时 S = √3 τ。中间状态的 q、H 线性插值尚待实验检验。此处输出应力不变量，区别于式（6）的粒径匹配换算。',
      'Compression negative, k = cos(3θ). Axial k = −1. Simple shear k = 0 gives S = √3 τ. Linear interpolation of q and H awaits experimental validation. This invariant differs from the grain-size mapping in Eq. 6.'],
    model:{fields:[quartzSize(10),field('Lode 参数 k','Lode parameter k','',-.5)],domain:[5,50],
      formula:unifiedFormula,calculate:unifiedStress,
      warn:([d,k])=>k===-1||k===0?geometryWarning([d],k):null,valid:([d,k])=>d>0&&k>=-1&&k<=0,
      reason:['粒径须为正，且 −1 ≤ k ≤ 0。','Use D > 0 and −1 ≤ k ≤ 0.']}
  },
  {
    id:'qz-combined',family:'grain',phases:['qz'],refs:['Jo26'],output:invariant,stage:theory,
    name:['石英 · 轴向缩短叠加简单剪切','Quartz · combined axial shortening and shear'],
    note:['仅适用于附录 A.6 的叠加几何。须独立给定剪应力与轴向压缩分量的大小比。按不变量反算两分量，混合加载插值尚待实验检验。简单剪切端元请使用 k = 0。',
      'Only for the superposed geometry in Appendix A.6. Supply an independent magnitude ratio of shear to axial compression. Component inversion uses the invariant. Mixed loading awaits validation. Use k = 0 for the simple-shear limit.'],
    model:{fields:[quartzSize(10),field('分量比 ξ = τ/σ','Component ratio ξ = τ/σ','',1)],
      outputs:[invariant,['轴向压缩分量 σ','Axial compression component σ'],shear],
      formula:'k = −(2 + 9ξ²)/(2(1 + 3ξ²)^(3/2)), '+unifiedFormula+', σ = S/√(1 + 3ξ²), τ = ξσ',
      valid:([d,xi])=>d>0&&xi>=0,reason:['请填写 D > 0 和 ξ ≥ 0。','Enter D > 0 and ξ ≥ 0.'],
      calculate:(d,xi)=>{
        const s=unifiedStress(d,lode(xi));
        const sigma=s/Math.sqrt(1+3*xi**2);
        return [s,sigma,xi*sigma];
      },fit:([,xi])=>({title:['Lode 参数','Lode parameter'],label:'k',value:lode(xi)})}
  }
];

export const quartzWork = [
  {
    id:'qz-map-shear',family:'other',phases:['qz'],output:axialEquivalent,refs:['Jo26'],
    name:['石英 · 剪应力换算为轴向等效应力','Quartz · shear to axial equivalent'],
    note:['相同石英再结晶粒径下的经验映射，不宜用作通用应力变换。95% 置信区间为 B = 9.81–11.01，m = 0.56–0.58。采用式（6）印刷值，复算略偏离表 3。',
      'Empirical mapping at equal recrystallized quartz size. Do not generalize to tensor transformations. 95% intervals for B and m are 9.81–11.01 and 0.56–0.58. Printed Eq. 6 differs slightly from Table 3.'],
    model:{fields:[field('剪应力 τ','Shear stress τ','MPa',154.09)],domain:[76,1007.5],inputRange:[76,1007.5],
      formula:'σeq (MPa) = 10.38 [τ (MPa)]⁰·⁵⁷',calculate:mapShear}
  },
  {
    id:'wattmeter',family:'other',phases:['qz'],output:axial,refs:['Jo26','TH21','AE07'],
    name:['石英 · 稳态轴压功率计','Quartz · steady axial wattmeter'],
    note:['轴压、稳态粒径和位错蠕变。须独立约束轴向应变率与水逸度。表 2 取 β = 1，λ = 0.01，γ = 1 J/m² = 1 MPa·µm，p = 3。示例采用表中温度与逸度，粒径和应变率仅作演示。瞬态及一般剪切需另定参数。',
      'Steady grain size in axial dislocation creep. Independently constrain axial strain rate and water fugacity. Table 2 takes β = 1, λ = 0.01, γ = 1 J/m² = 1 MPa·µm, p = 3. Example T and fugacity follow the table. Size and rate are illustrative. Reassess parameters for transient or shear deformation.'],
    model:{fields:[quartzSize(10),field('轴向应变率 ε̇','Axial strain rate ε̇','s⁻¹',3e-6),
      field('温度 T','Temperature T','K',1173),field('水逸度 fH₂O','Water fugacity fH₂O','MPa',4910)],
      formula:'σ = π γ kɡ exp[−134000/(8.314 T)]/(3 β λ ε̇ D⁴), kɡ = 0.261 fH₂O^1.38 (µm³/s)',
      domain:[5,20],calculate:(d,rate,T,f)=>Math.PI*.261*f**1.38*Math.exp(-134000/(8.314*T))/(3*.01*rate*d**4)}
  }
];

function numbers(row) {
  return row.trim().split(/\s*[,，;；]\s*|\s+/).map(s=>s?Number(s.replace('−','-')):NaN);
}

// Smith–Guttman intercept counts: nm × µm = 10⁻¹¹ cm². Average by foil area before applying the power law.
function temDensity(input) {
  if(typeof input==='number') return input;
  if(typeof input!=='string'||!input.trim()) return NaN;
  const rows=input.trim().split(/\r?\n/).map(numbers);
  if(rows.length===1&&rows[0].length===1) return rows[0][0];
  let sum=0,area=0;
  for(const row of rows) {
    const [n,t,l,a]=row;
    if(row.length!==4||!row.every(Number.isFinite)||!Number.isSafeInteger(n)||n<0||t<=0||l<=0||a<=0) return NaN;
    sum+=2e11*n/(t*l)*a;
    area+=a;
  }
  return sum/area;
}

export const uhpDensity = [true,false].map(coe=>{
  const inputs=coe?[2.4e9,5.4e10]:[1.4e10,3.7e10];
  const uncertainty=coe?'A ±5.80 × 10⁻²², m ±0.64, R² = 0.96':'A ±2.17 × 10⁻³, m ±0.36, R² = 0.78';
  const samples=coe?
    ['3.28–3.35 GPa、900–1100 °C。4 点中含两个热压对照，剪切样品仅 1133 和 1607 MPa。GB347 复算 845 MPa，表 S1 为 906 MPa。',
      '3.28–3.35 GPa, 900–1100 °C. Four points include two hot-pressed controls. Only two sheared samples at 1133 and 1607 MPa. GB347 gives 845 MPa versus 906 in S1.']:
    ['2.53–3.28 GPa、1000–1100 °C，3 点，含 GB343 残余石英。GB348 复算 782 MPa，表 S1 为 813 MPa。',
      '2.53–3.28 GPa, 1000–1100 °C. Three points including remnant quartz in GB343. GB348 gives 782 MPa versus 813 in S1.'];
  return {
    id:coe?'rho-coesite':'rho-quartz-uhp',family:'density',phases:[coe?'coe':'qz'],refs:['Zh26'],output:differential,
    name:coe?['柯石英 · 高压 TEM 总位错','Coesite · high-pressure TEM total']:['石英 · 高压 TEM 总位错','Quartz · high-pressure TEM total'],
    note:['计入自由位错和缠结，排除亚晶界。输入面积加权平均密度（表 1 数值 × 10¹⁰，m⁻² 值 ÷ 10⁴），或每行填交点数、箔厚、测线总长和面积。'+samples[0]+' 采用图 5 刊出系数，表 1 与 S1 不能精确互算。'+uncertainty+'。',
      'Count free dislocations and tangles, excluding subgrain walls. Enter the area-weighted density (Table 1 × 10¹⁰ or m⁻² ÷ 10⁴), or intersections, foil thickness, total line length and area per row. '+samples[1]+' Printed Fig. 5 coefficients and Table 1 do not reproduce S1 exactly. '+uncertainty+'.'],
    model:{
      fields:[{...field('ρ 或每行 N, t(nm), L(µm), A(µm²)','ρ or N, t(nm), L(µm), A(µm²) per row','cm⁻²',coe?4.1e10:2.8e10),parse:temDensity,rows:3}],
      inputRange:inputs,stressRange:coe?[0,1607]:[903,1607],
      formula:(coe?'σ = 3.65 × 10⁻²³ ρ²·³⁹':'σ = 2.51 × 10⁻⁴ ρ⁰·⁶⁴')+'  ·  ρᵢ (cm⁻²) = 2 × 10¹¹ N/(tL), ρ = Σ(Aᵢρᵢ)/ΣAᵢ',
      calculate:rho=>coe?3.65e-23*rho**2.39:2.51e-4*rho**.64,
      fit:([rho])=>({title:['面积加权总密度','Area-weighted total density'],label:'ρ',value:rho,unit:'cm⁻²'}),
      warn:([rho])=>coe&&rho<4.1e10?['低密度端仅有热压对照，低于两个剪切样品。','Below both sheared samples. Only hot-pressed controls constrain low densities.']:null,
      reason:['填正密度（cm⁻²），或每行填 N、t、L、A，用空格或逗号分隔。N 为非负整数，其余须为正。','Enter a positive density (cm⁻²) or four space- or comma-separated values per row. Use integer N ≥ 0 and positive t, L, A.']
    }
  };
});

const strain=d=>.0094*d-.20;
const vector=(zh,en,unit,example,n)=>({
  ...field(zh,en,unit,example),matrix:true,rows:1,
  parse:text=>{
    if(typeof text!=='string') return null;
    const row=numbers(text);
    return row.length===n&&row.every(Number.isFinite)?row:null;
  }
});
function resolved([xx,xy,xz,yy,yz,zz],[a,b,c],[u,v,w]) {
  return a*(xx*u+xy*v+xz*w)+b*(xy*u+yy*v+yz*w)+c*(xz*u+yz*v+zz*w);
}

export const calciteTwins = [
  {
    id:'twin-phase',family:'twin',phases:['cal','rock'],name:['方解石孪晶 · 弹性基质','Calcite twins · elastic matrix'],
    output:differential,refs:['Sa25','Ry13'],
    note:['低温、小应变、基质保持弹性，方解石初始无孪晶。取倾角 >45°、倾斜校正后的试样平均密度（用表 1 数值，表注给出峰分析和离群点剔除说明，补充图原始均值可不同）。17 件砂浆试样，方解石 60–1330 µm。使用整体试样的 E，4.90–11.62 GPa。回归应变的报告误差为 ±0.105 个百分点。',
      'Low temperature, small strain and elastic matrix with initially untwinned calcite. Use tilt-corrected specimen means for lamellae >45° (use Table 1, which notes peak analysis and outlier exclusion for the SD. Raw supplement means can differ). 17 mortars, 60–1330 µm calcite. Use bulk specimen E, 4.90–11.62 GPa. Reported strain uncertainty ±0.105 percentage points.'],
    model:{fields:[field('平均孪晶片密度 Dtw','Mean twin lamella density Dtw','mm⁻¹',43.7),field('试样杨氏模量 E','Specimen Young’s modulus E','GPa',10.38)],
      formula:'ε (%) = 0.0094 Dtw − 0.20   ·   Δσ (MPa) = 10 E (GPa) ε (%)',
      calculate:(d,E)=>10*E*strain(d),inputRange:[27.4,101.2],stressRange:[4.42,58.02],
      valid:([d,E])=>strain(d)>0&&E>0,
      reason:['需 E > 0 且拟合应变为正（Dtw > 0.20/0.0094）。','Use E > 0 and positive fitted strain (Dtw > 0.20/0.0094).'],
      fit:([d])=>({title:['拟合应变','Fitted strain'],label:'ε',value:strain(d),unit:'%'}),
      warn:([,E])=>E<4.90||E>11.62?['试样模量超出表 1 的范围。','Specimen modulus outside Table 1.']:null}
  },
  {
    id:'twin-normalized',family:'twin',phases:['cal'],refs:['Sh25'],output:differential,
    name:['方解石 · 无量纲临界分切应力','Calcite · normalized CRSS'],
    note:['按单期反演得到的 τ̇c = τc/τmax 恢复应力量值。多期张量须先分离。示例取褶皱前 τ̇c = 0.11、粒径 600 µm、应变 5% 下 τc = 7 MPa。临界分切应力依赖晶粒大小和应变。',
      'Recover stresses from τ̇c = τc/τmax for one inverted event. Separate tensors first. Pre-folding example uses τ̇c = 0.11 with 7 MPa CRSS at 600 µm and 5% strain. CRSS depends on grain size and strain.'],
    model:{fields:[field('临界分切应力 τc','Critical resolved shear stress τc','MPa',7),field('无量纲 τ̇c','Normalized τ̇c','',.11)],
      outputs:[['最大剪应力','Maximum shear stress'],differential],
      formula:'τmax = τc / τ̇c   ·   σ₁ − σ₃ = 2 τmax',calculate:(tau,x)=>[tau/x,2*tau/x],
      valid:([tau,x])=>tau>0&&x>0&&x<=1,reason:['需 τc > 0 且 0 < τ̇c ≤ 1。','Use τc > 0 and 0 < τ̇c ≤ 1.']}
  },
  {
    id:'twin-plane',family:'twin',phases:['cal'],refs:['Sh25'],output:['分切应力','Resolved shear stress'],
    name:['方解石 · 单个 e 面相容性','Calcite · single e-plane compatibility'],
    note:['正演检查，压缩为正。按原文坐标系输入对称应力张量、面法线 n 和有向滑移矢量 s。保留符号。τs ≥ τc 与孪生面相容，τs < τc 与未孪生面相容。示例为模拟值。单个面不能独立反演多期张量。',
      'Forward check, compression positive. Use the symmetric tensor, normal n and directed glide s in the paper’s frame. Keep the sign. τs ≥ τc is compatible with twinning, τs < τc with an untwinned plane. Synthetic example. A single plane cannot resolve polyphase tensors.'],
    model:{fields:[vector('应力分量 11,12,13,22,23,33','Stress components 11,12,13,22,23,33','MPa','100 0 0 60 0 20',6),
      vector('单位法线 n','Unit normal n','','0.6 0 0.8',3),vector('单位滑移矢量 s','Unit glide direction s','','0.8 0 -0.6',3),
      field('临界分切应力 τc','CRSS τc','MPa',10)],
      outputs:[['有符号分切应力 τs','Signed resolved shear τs'],['相容性判据 τs − τc','Margin τs − τc']],
      formula:'τs = nᵀΣs   ·   Δτ = τs − τc',
      valid:([,n,s,c])=>c>0&&n[2]>=0&&[n,s].every(v=>Math.abs(Math.hypot(...v)-1)<1e-5)&&Math.abs(n.reduce((sum,x,i)=>sum+x*s[i],0))<1e-5,
      reason:['填六个应力分量、两组互相垂直的三维单位向量（n₃ ≥ 0）及正的 τc。','Enter six stresses, perpendicular unit 3-vectors (n₃ ≥ 0) and positive CRSS.'],
      calculate:(tensor,n,s,c)=>{const tau=resolved(tensor,n,s);return [tau,tau-c];}}
  }
];
