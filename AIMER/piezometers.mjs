// Piezometry inputs are in the displayed units. All numeric outputs are MPa.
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
  sp: ['尖晶石', 'Spinel'], ruby: ['红宝石', 'Ruby'], rock: ['岩石与通用模型', 'Rocks and general models'], dia: ['金刚石', 'Diamond']
};

const differential = ['差应力', 'Differential stress'];
const equivalent = ['von Mises 等效应力', 'von Mises equivalent stress'];
const residual = ['残余应力', 'Residual stress'];
const pressure = ['捕获压力约束', 'Entrapment pressure constraint'];
const relative = ['相对应力', 'Relative stress'];
const tensor = ['应力张量', 'Stress tensor'];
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
    id, family:'subgrain', phases:[phase], name:material, output:equivalent, refs:['G20','HK10'],
    note:['EBSD 取 1° 阈值，计入亚晶界和晶界，使用二维算术平均截距。采用式 1，石英标定应力已做 HK10 校正。对数截距为 0.6 ± 0.7，斜率为 −1.2 ± 0.3（95% 置信区间）。高应力机制转换和退火会影响结果。',
      'EBSD at 1°, counting both subgrain and grain boundaries. Use the 2D arithmetic mean intercept. Equation 1 uses HK10-corrected quartz stresses. The log intercept is 0.6 ± 0.7 and the slope is −1.2 ± 0.3 (95% intervals). Check for annealing or a high-stress mechanism change.'],
    model:scalar(spacing,[1,maxLength],
      'λ/b = 10⁰·⁶ (σₑ/μ)⁻¹·²  ·  μ = '+modulus+' GPa  ·  b = '+burgers+' nm',
      length => 1000*modulus*(10**0.6*burgers/(1000*length))**(1/1.2),
      {inputRange:[1,maxLength], stressRange})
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

export const catalog = [
  {
    id:'qz-slide', family:'grain', phases:['qz'], name:['石英 · EBSD 滑动分辨率','Quartz · sliding-resolution EBSD'],
    output:differential, refs:['Cross17','ST03'],
    note:['按晶粒取向展布（GOS）分离再结晶颗粒。粗粒用 1 µm 步长，细粒用 0.2 µm。小于 10 µm 时优先用这组标定。原文给出的对数截距为 4.22 ± 0.51，斜率为 −1.59 ± 0.26。多相岩中需检查应力分配。','Separate recrystallized grains by grain orientation spread (GOS). Use 1 µm steps for coarse and 0.2 µm for fine grains. Preferred below 10 µm. The reported log intercept is 4.22 ± 0.51 and the slope is −1.59 ± 0.26. Check stress partitioning in mixed rocks.'],
    model:scalar(grainInput(),[1,100],'D = 10⁴·²² σ⁻¹·⁵⁹', d => (10**4.22/d)**(1/1.59))
  },
  {
    id:'qz-fixed', family:'grain', phases:['qz'], name:['石英 · EBSD 固定 1 µm','Quartz · fixed 1 µm EBSD'],
    output:differential, refs:['Cross17','ST03'],
    note:['GOS 分离再结晶颗粒，全图步长 1 µm。对数截距 3.91 ± 0.41，斜率 −1.41 ± 0.21。细粒端容易漏检，粒度低于 10 µm 时请复测更高分辨率。','GOS-separated recrystallized grains on a fixed 1 µm grid. Log intercept 3.91 ± 0.41, slope −1.41 ± 0.21. Recheck diameters below 10 µm with higher-resolution maps.'],
    model:scalar(grainInput(),[2,100],'D = 10³·⁹¹ σ⁻¹·⁴¹', d => (10**3.91/d)**(1/1.41))
  },
  {
    id:'qz-optical', family:'grain', phases:['qz'], name:['石英 · 光学显微镜','Quartz · optical microscopy'],
    output:differential, refs:['HK10','ST03','St06','GP93'],compiled:true,
    note:['Black Hills 石英岩，变形区 2–3，800–1100 °C、1.5 GPa。用 GrainSizeTools 汇编的 HK10 装置校正反算系数。原始粒径范围 3.2–46 µm。切勿重复校正。','Black Hills quartzite, regimes 2–3 at 800–1100 °C and 1.5 GPa. GrainSizeTools inversion with the HK10 apparatus correction. Original diameters span 3.2–46 µm. Apply the correction only once.'],
    model:scalar(grainInput(),[3.2,46],'σ ≈ 490.3 D⁻⁰·⁷⁹', d => 490.3*d**(-0.79),{inputRange:[3.2,46]})
  },
  {
    id:'qz-blg',family:'grain',phases:['qz'],name:['石英 · 晶界膨凸','Quartz · bulging'],
    output:differential,refs:['HK10','ST03','St10'],compiled:true,
    note:['限于变形区 1 的晶界膨凸（BLG）。按 GrainSizeTools 的 Holyoke_BLG 分支估算。使用前核对变形机制、粒度统计和装置校正。','Restricted to regime 1 bulging (BLG). Estimate from the Holyoke_BLG branch of GrainSizeTools. Check the mechanism, size statistic and apparatus correction before applying.'],
    model:scalar(grainInput(rms,3),[1,8],'σ ≈ 883.9 D⁻¹·⁸⁵', d => 883.9*d**(-1.85))
  },
  {
    id:'qz-harmonic', family:'grain', phases:['qz'], name:['石英 · 全颗粒调和平均径','Quartz · all-grain harmonic diameter'],
    output:differential, refs:['J26'],
    note:['2026 年全颗粒周长密度法的等圆近似。调和平均径为 N/Σ(1/dᵢ)，含残斑。精确周长法见「其他方法」。','Circular approximation to the 2026 perimeter-density method. Use N/Σ(1/dᵢ) over all grains including relicts. See Other methods for measured perimeters.'],
    model:scalar(grainInput(['调和平均径 dH','Harmonic diameter dH']),[4,32],'σ ≈ 850 dH⁻⁰·⁹⁸', d => 850*d**(-0.98),{stressRange:[34,189]})
  },
  {
    id:'calcite', family:'grain', phases:['cal'], name:['方解石 · 联合标定','Calcite · pooled calibration'],
    output:differential, refs:['PD17','Barn04','R95','V15'],
    note:['采用 Platt 与 de Bresser（2017）第 3 节联合拟合，合并 Barnhoorn 数据。500–1000 °C，薄片等效圆直径均方根，无三维校正。排除未重结晶的粗粒。','Pooled fit with Barnhoorn data in Platt & de Bresser (2017), section 3. Thin-section RMS diameters at 500–1000 °C without stereological correction. Exclude coarse relicts.'],
    model:scalar(grainInput(),[2,70],'D = 1243 σ⁻¹·⁰⁹', d => (1243/d)**(1/1.09),{stressRange:[15,291]})
  },
  {
    id:'olivine', family:'grain', phases:['ol'], name:['橄榄石 · 纯橄岩','Olivine · dunite'],
    output:differential, refs:['Wal93','JK01','Ross80'],
    note:['天然纯橄岩等实验的综合关系。输入已按 1.5 倍平均线截距校正的粒径，勿重复校正。1100–1650 °C。富水条件另见 Jung 与 Karato。','Combined experiments including natural dunites at 1100–1650 °C. Enter the corrected diameter (1.5 times the mean intercept) once. See Jung & Karato for water effects.'],
    model:scalar(grainInput(['校正粒径 D','Corrected diameter D'],40),[7,170],'D = 1.5 × 10⁴ σ⁻¹·³³',d => (15000/d)**(1/1.33),{stressRange:[30,300]})
  },
  {
    id:'pairs',family:'grain',phases:['fs','opx','qz','ol'],name:['天然糜棱岩 · 长石与斜方辉石','Mylonites · feldspar and orthopyroxene'],
    output:differential,refs:['Sp22','PT99','BS14'],
    note:['Speciale 等以石英–长石和橄榄石–斜方辉石矿物对约束长石和斜方辉石应力计。先检查两相再结晶是否同期、相间应力是否可比。','Speciale et al. used quartz–feldspar and olivine–orthopyroxene pairs to constrain feldspar and orthopyroxene calibrations. Assess whether both phases recrystallized together under comparable stresses.']
  },
  {
    id:'feldspar',family:'grain',phases:['fs'],name:['长石 · 晶界膨凸','Feldspar · bulging'],
    output:differential,refs:['PT99','Lo15'],compiled:true,
    note:['Post 与 Tullis 长石集合体的 BLG 分支。输入二维等效圆直径中位数。采用 GrainSizeTools 汇编的反算系数，谨慎用于反应或破裂产生的细粒。','BLG branch for feldspar aggregates. Use the median 2D equivalent circle diameter. Inverse coefficients from GrainSizeTools. Check for reaction products and fragmentation.'],
    model:scalar(grainInput(['中位径 D₅₀','Median diameter D₅₀'],5),[1,30],'σ ≈ 433.4 D₅₀⁻¹·⁵²',d=>433.4*d**(-1.52))
  },
  {
    id:'feldspar-new',family:'grain',phases:['fs'],name:['花岗岩 · 长石古应力','Granite · feldspar paleostress'],
    output:differential,refs:['Pl23a','Sp22','PT99'],stage:abstract,
    note:['Platt（2023）报告了用于花岗岩流变和地壳强度估算的新长石应力计。会议记录未提供可核实的完整系数和粒度定义，待进一步核对。','Platt (2023) reported new feldspar paleopiezometry for granite rheology and crustal strength. The conference record lacks verified fit coefficients and a complete size definition.']
  },
  {
    id:'opx',family:'grain',phases:['opx'],name:['斜方辉石 · 再结晶粒径','Orthopyroxene · recrystallized grains'],
    output:differential,refs:['BS14'],
    note:['实验粒度约束斜方辉石位错蠕变和扩散蠕变的转换。使用原文的粒径与应力关系，避免把机制图上的场边界本身当作标定。','Experimental grain sizes constrain the transition between dislocation and diffusion creep. Use the paper’s grain-size fit separately from its mechanism boundary.']
  },
  {
    id:'halite-grain',family:'grain',phases:['hal'],name:['湿岩盐 · 动态再结晶','Wet halite · dynamic recrystallization'],
    output:differential,refs:['TH05','Ba23'],
    note:['湿合成多晶盐，需约束温度、应变与重结晶粒群。溶解沉淀或第二相控制的基质粒度可高估应力。','Wet synthetic polycrystals. Constrain temperature, strain and recrystallized population. Solution transfer and second-phase pinning can bias matrix-based stresses high.']
  },
  {
    id:'hematite',family:'grain',phases:['hem'],name:['赤铁矿 · 高温扭转','Hematite · high-temperature torsion'],
    output:['流动应力','Flow stress'],refs:['Si11'],
    note:['高温扭转实验标定。对照原文重结晶颗粒定义、局部扭转应变和应力换算。','High-temperature torsion experiments. Match the grain definition, local torsional strain and stress conversion to the study.']
  },
  {
    id:'grain-theory',family:'grain',phases:['qz','ol','cal'],name:['温度与亚晶旋转模型','Temperature and subgrain rotation'],
    output:theory,refs:['Pl23','Sh08','Tw77','So20'],
    note:['从亚晶形成、旋转与晶粒长大分析粒度和应力。先选适合矿物和再结晶机制的参数，检查变形中冷却及后期长大。','Process models connect subgrain formation, rotation and growth. Match the mineral and recrystallization mechanism and assess cooling and post-deformation growth.']
  },
  subgrain('sg-quartz','qz',['石英 · EBSD 1°','Quartz · EBSD 1°'],42,0.51,18,[20,240]),
  subgrain('sg-fo90','ol',['橄榄石 Fo90 · EBSD 1°','Olivine Fo90 · EBSD 1°'],77.8,0.5,9,[60,420]),
  subgrain('sg-fo50','ol',['橄榄石 Fo50 · EBSD 1°','Olivine Fo50 · EBSD 1°'],62.6,0.5,9,[60,420]),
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
    note:['与原位同步辐射衍射对照的多相验证。斜方辉石低应变时亚晶界稀少，先核实有效截距数量和相内应变。','Multiphase test against in situ diffraction. Orthopyroxene at small strains may lack subgrain walls. Check intercept counts and strain within each phase.']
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
  {
    id:'sg-classic',family:'subgrain',phases:['ol','qz'],name:['光学与 TEM 亚晶间距','Optical and TEM wall spacing'],
    output:theory,refs:['Tw86','Ross80','Ka80','Mer77'],
    note:['早期光学及透射电镜标定按成像方式识别亚晶壁。分辨率、位错排列和截距修正影响可比性。','Earlier optical and TEM measurements resolve different wall populations. Match resolution, dislocation arrangement and intercept corrections.']
  },
  {
    id:'rho-calcite',family:'density',phases:['cal'],name:['方解石单晶 · TEM','Calcite single crystals · TEM'],
    output:['稳态流动应力','Steady flow stress'],refs:['DB96'],
    note:['550–800 °C 单轴压缩，TEM 测量稳态位错密度。多晶低于 40 MPa 时晶界附近的几何必需位错可造成明显偏离。','Uniaxial single-crystal tests at 550–800 °C with steady-state TEM densities. Polycrystals may deviate below 40 MPa due to geometrically necessary dislocations near boundaries.'],
    model:scalar(density,[1e11,1e14],'σ = 10⁻⁶·²¹ ρ⁰·⁶²',rho=>10**(-6.21)*rho**0.62)
  },
  {
    id:'rho-uhp',family:'density',phases:['coe','qz'],name:['柯石英与石英 · 超高压剪切','Coesite and quartz · UHP shear'],
    output:differential,refs:['Zh26'],
    note:['903–1607 MPa 剪切实验。摘要报告柯石英 σ = 3.65 × 10⁻²³ ρ²·³⁹，石英 σ = 2.51 × 10⁻⁴ ρ⁰·⁶⁴。密度归一化和单位仍需核实，请勿直接代入或外推。','Shear experiments at 903–1607 MPa. The abstract gives σ = 3.65 × 10⁻²³ ρ²·³⁹ for coesite and σ = 2.51 × 10⁻⁴ ρ⁰·⁶⁴ for quartz. Density normalization and units still need verification. Do not directly apply or extrapolate.']
  },
  {
    id:'rho-quartz',family:'density',phases:['qz'],name:['石英糜棱岩 · 位错密度','Quartz mylonites · dislocation density'],
    output:['流动应力','Flow stress'],refs:['Ch80','Tw86','KW80'],
    note:['石英糜棱岩的位错密度与再结晶粒度可能记录不同阶段。对比两者时，核对位错回复、后期变形和亚晶壁是否纳入统计。','Dislocation density and recrystallized grain size in quartz mylonites may record different stages. Check recovery, later deformation and whether the count includes wall dislocations.']
  },
  {
    id:'rho-ol',family:'density',phases:['ol'],name:['橄榄石 · 自由位错密度','Olivine · free dislocations'],
    output:['流动应力','Flow stress'],refs:['Bai92','KW80','Tw86'],
    note:['区分自由位错与亚晶壁位错，按晶体方位、滑移系和成像条件选择关系。检查变形后的高温回复。','Distinguish free dislocations from wall dislocations. Match crystal orientation, slip systems and imaging protocol. Check post-deformation recovery.']
  },
  {
    id:'rho-halite',family:'density',phases:['hal'],name:['岩盐 · 位错密度','Halite · dislocation density'],
    output:['流动应力','Flow stress'],refs:['Be88'],
    note:['天然与合成 NaCl 的密度–应力关系。核对样品纯度、测量方式与回复历史。','Natural and synthetic NaCl. Select the experimental series by purity, counting method and recovery history.']
  },
  {
    id:'taylor',family:'density',phases:['rock'],name:['Taylor 位错强化关系','Taylor hardening relation'],
    output:['滑移系剪应力增量','Resolved shear stress increment'],refs:['Tay34','Tw86'],
    note:['需要总位错密度和材料特定的相互作用系数。示例参数仅供演示。换算为宏观差应力需另行约束晶向和滑移系。','Use total dislocation density and a material-specific interaction factor. Example parameters are illustrative. Conversion to differential stress requires independent orientation and slip-system constraints.'],
    model:{fields:[field(['位错密度 ρ','Dislocation density ρ'],'m⁻²',1e12),field(['剪切模量 G','Shear modulus G'],'GPa',70),
      field(['柏氏矢量 b','Burgers vector b'],'nm',0.5),field(['相互作用系数 α','Interaction factor α'],'',0.3)],
      domain:[1e10,1e15],formula:'Δτ = α G b √ρ',calculate:(rho,g,b,alpha)=>alpha*g*b*Math.sqrt(rho)/1e6}
  },
  {
    id:'gnd',family:'density',phases:['qz','ol'],name:['HR-EBSD · 几何必需位错','HR-EBSD · GND density'],
    output:['局部应力非均匀性','Local stress heterogeneity'],refs:['Wi26','Wa19','Wa17','Wa16'],
    note:['由取向梯度约束 GND 密度下限。步长、图样质量和可用滑移系都会影响反演。GND 只覆盖总位错的一部分。','Orientation gradients constrain a lower bound on GND density. Step size, pattern quality and slip systems matter. GNDs account for only part of the total density.']
  },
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
    id:'radial-xrd',family:'elastic',phases:['rock'],name:['径向 X 射线衍射 · 晶格应变','Radial XRD · lattice strain'],
    output:['轴向差应力','Axial stress difference'],refs:['Sin14','Sin09','Sin98'],
    note:['轴对称、小应变下，Q 为 d/dₚ 对 1−3cos²ψ 的无量纲斜率。用对应反射的有效衍射剪切模量。织构与弹性各向异性影响模量。','Axisymmetric small-strain limit. Q is the dimensionless slope of d/dₚ against 1−3cos²ψ. Use the effective diffraction shear modulus for that reflection. Texture and anisotropy affect it.'],
    model:{fields:[field(['衍射斜率 Q','Diffraction slope Q'],'',0.001),field(['衍射剪切模量 G','Diffraction shear modulus G'],'GPa',50)],
      formula:'t = 6 G Q',calculate:(q,g)=>6000*q*g,domain:[1e-5,0.005]}
  },
  {
    id:'hr-ebsd',family:'elastic',phases:['ol','qz','cpx','rock'],name:['HR-EBSD · 弹性畸变','HR-EBSD · elastic distortion'],
    output:['相对残余应力场','Relative residual stress field'],refs:['Wi26','Wa17','V24'],
    note:['用参考花样的互相关求弹性应变，再用旋转后的弹性刚度和自由表面条件求应力。需明确参考点应力。应用实例包括下地壳断层中的透辉石。','Cross-correlate against a reference pattern and apply rotated elastic stiffness and surface boundary conditions. Specify reference stress. Applications include diopside in lower-crustal faults.']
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
  {
    id:'quartz-zircon',family:'elastic',phases:['qz','zrn'],name:['锆石包石英 · 各向异性','Quartz in zircon · anisotropy'],
    output:pressure,refs:['Go21','Ma19'],
    note:['主客矿物均为各向异性，需相对晶向和弹性张量，结合温度约束捕获条件。','Both host and inclusion are anisotropic. Use relative orientation, elastic tensors and a temperature constraint.']
  },
  {
    id:'zircon-quartz',family:'elastic',phases:['qz','zrn'],name:['石英包锆石 · 刚性包裹体','Zircon in quartz · stiff inclusions'],
    output:pressure,refs:['Gb24'],
    note:['2024 年合成实验显示，冷却中石英的非弹性变形可能导致捕获压力高估。锆石在 β 石英中被捕获时，α–β 相变可能重置应变。','In the 2024 synthesis experiments, inelastic deformation of quartz during cooling led to overestimated entrapment pressures. The α–β transition may reset strains of zircon trapped in β-quartz.']
  },
  {
    id:'spinel-olivine',family:'elastic',phases:['sp','ol'],name:['橄榄石包尖晶石 · 地幔捕虏体','Spinel in olivine · mantle xenoliths'],
    output:pressure,refs:['Ha22','Ha22a'],
    note:['用尖晶石状态方程、残余压力、捕获温度及橄榄石弹性参数约束捕获条件。需按成分修正端元性质，检查裂隙与界面松弛。','Combine the spinel equation of state, residual pressure, entrapment temperature and olivine elasticity. Adjust end-member properties for composition and check for cracks or interfacial relaxation.']
  },
  {
    id:'ruby',family:'elastic',phases:['ruby'],name:['红宝石 · 荧光谱线分裂','Ruby · fluorescence splitting'],
    output:['非静水应力约束','Nonhydrostatic stress constraint'],refs:['Mo84','To08'],
    note:['应力引起荧光谱线分裂。需晶向、加载几何、温度与无应力参照谱。常规静水压力标尺不能直接换算差应力。','Stress splits the fluorescence lines. Establish crystal orientation, loading geometry, temperature and an unstressed reference spectrum. A hydrostatic pressure scale alone cannot yield differential stress.']
  },
  {
    id:'zig',family:'elastic',phases:['zrn','grt'],name:['石榴子石包锆石 · ZiG','Zircon in garnet · ZiG'],
    output:pressure,refs:['Cam22','Ma19'],
    note:['锆石包裹体应变可受后期应力重置。结合生长环带、热史与弹性松弛评估记录阶段。','Test for resetting of zircon strain. Use growth zoning, thermal history and elastic relaxation to identify which stage is preserved.']
  },
  {
    id:'diamond',family:'elastic',phases:['dia','ol'],name:['金刚石包裹体 · 拉曼','Diamond-hosted inclusions · Raman'],
    output:pressure,refs:['Iz99'],
    note:['由包裹体残余压力和主客矿物热弹性差约束形成条件，需独立温度和包裹体成分。','Use inclusion pressure and host–inclusion thermoelastic contrast with independent temperature and inclusion chemistry to constrain formation.']
  },
  {
    id:'twins',family:'twin',phases:['cal'],name:['方解石 · 孪晶密度 Hill 拟合','Calcite · twin density, Hill fit'],
    output:differential,refs:['Ru22','Ry13'],
    note:['式 3，采用校正倾角后的真实孪晶密度。含室温、围压 225 MPa 的 Carrara 大理岩实验。拟合标准误差约 41 MPa，高密度时趋近饱和。','Equation 3 uses true, inclination-corrected twin density. Includes Carrara marble at room temperature and 225 MPa confinement. Fit standard error ≈41 MPa. Saturates at high densities.'],
    model:scalar(field(['真实孪晶密度 ρ','True twin density ρ'],'mm⁻¹',35),[1,300],
      'σ = 545 / [1 + (71.6/ρ)⁰·⁶⁹]', rho=>545/(1+(71.6/rho)**0.69))
  },
  {
    id:'twin-phase',family:'twin',phases:['cal','rock'],name:['多矿物岩石 · 方解石孪晶','Calcite twins in polymineralic rocks'],
    output:['应力与应变指标','Stress and strain indicators'],refs:['Sa25','Ry13'],
    note:['按岩性及基质选取方解石孪晶指标。核对粒度、应变及相间应力分配，区别于纯大理岩。','Match the calcite twin indicator to lithology and matrix. Assess grain size, strain and stress partitioning between phases.']
  },
  {
    id:'twin-tensor',family:'twin',phases:['cal'],name:['多期方解石孪晶反演','Polyphase calcite twin inversion'],
    output:['偏应力张量','Deviatoric stress tensor'],refs:['Sh25','Ya15','La92'],
    note:['使用孪生和未孪生的 e 面产状、滑移方向及临界分切应力。2025 年方法联合求解多期偏应力，需检验期次与方向解的稳定性。','Use twinned and untwinned e-plane orientations, slip directions and critical resolved shear stress. The 2025 method estimates multiple deviatoric tensors jointly. Test phase separation and orientation stability.']
  },
  {
    id:'sedimentary',family:'geometry',phases:['cal','rock'],name:['层平行缝合线 · 埋藏应力','Bedding-parallel stylolites · burial'],
    output:['垂向正应力 σᵥ','Vertical normal stress σᵥ'],refs:['Koe26','Be20'],model:stylolite,
    note:['SRIT 式 5–6。仅限单轴应变且面内应力相等的沉积缝合线。交叉长度取自多尺度粗糙度谱。示例弹性常数需按岩性调整。','SRIT equations 5–6 assume uniaxial strain and equal in-plane stresses. Obtain the crossover length from a multiscale roughness spectrum. Replace example constants with rock-specific measurements.']
  },
  {
    id:'tectonic',family:'geometry',phases:['cal','rock'],name:['构造缝合线 · 倾角校正','Tectonic stylolites · tilt correction'],
    output:['主应力大小','Principal stress magnitudes'],refs:['Koe26'],
    note:['采用 2026 年倾斜主应力校正。需要多方向交叉长度、应力轴倾角和独立垂向应力。每条缝合线需检验取样长度效应。','Use the 2026 tilted-axis correction. Supply directional crossover lengths, stress-axis tilt and independent vertical stress. Assess sampling-length sensitivity.']
  },
  {
    id:'boudin-fs',family:'geometry',phases:['fs','qz'],name:['长石显微布丁构造','Feldspar microboudinage'],
    output:differential,refs:['Ji21','Li20','Mat17'],
    note:['统计长石长宽比与发生布丁化的比例。用矿物抗拉强度、基质性质与界面传力模型约束绝对应力。','Measure aspect ratios and boudinaged fractions. Absolute stress requires tensile strength, matrix behavior and an interface load-transfer model.']
  },
  {
    id:'boudin-gl',family:'geometry',phases:['gl','qz'],name:['蓝闪石显微布丁构造','Glaucophane microboudinage'],
    output:differential,refs:['Toy26','Li20'],
    note:['2026 年修订模型用 XZ 面长宽比和分段间距重建应力变化。研究中以石英再结晶粒度独立定标蓝闪石抗拉强度。','The 2026 revision uses XZ aspect ratios and interboudin gaps to infer changes in stress. Recrystallized quartz provided an independent strength calibration in the study.']
  },
  {
    id:'fault-slip',family:'geometry',phases:['rock'],name:['断层滑动资料 · 应力反演','Fault-slip stress inversion'],
    output:relative,refs:['Fa26','Li01'],
    note:['以断层面产状、擦痕方向及运动学指向求主应力轴与应力比。仅有滑动指向时可约束部分解。检查多期活动，确定绝对大小需额外的力学约束。','Use fault planes, slickenlines and slip sense to constrain principal axes and stress ratios. Sense alone can narrow the solution set. Separate reactivation phases and supply independent constraints for absolute magnitudes.']
  },
  {
    id:'fracture',family:'geometry',phases:['rock'],name:['裂隙力学反演','Geomechanical fracture inversion'],
    output:relative,refs:['Mae16'],
    note:['结合裂隙产状、相互作用和边界荷载反演古应力。报告主轴和应力比，绝对大小需要独立尺度。','Invert fracture orientations, interactions and boundary loads for paleostress. Report axes and ratios. Magnitudes require an independent scale.']
  },
  ...[0.2,1].map(step=>({
    id:step===1?'perimeter-1':'perimeter-02',family:'other',phases:['qz'],
    name:['石英 · 全颗粒周长密度 '+step+' µm','Quartz · perimeter density '+step+' µm'],
    output:differential,refs:['J26'],
    note:['Black Hills 石英岩。按颗粒数对每粒的周长/面积取平均，包含残斑。作者脚本排除图边颗粒，平滑晶界 5 次并剔除直径小于 2 µm 的颗粒。','Black Hills quartzite. Average the individual perimeter-to-area ratios by grain count, including relicts. The authors’ script excludes edge grains, smooths boundaries five times and removes grains below 2 µm.'],
    model:scalar(field(['平均周长密度 R','Mean perimeter density R'],'µm⁻¹',0.5),[0.15,1.2],
      'R = Σ(Pᵢ/Aᵢ)/N   ·   log₁₀σ = 2.24 + '+(step===1?'0.90':'0.99')+' log₁₀R',
      r=>10**2.24*r**(step===1?0.90:0.99),{stressRange:[34,189]})
  })),
  {
    id:'orientation',family:'other',phases:['fs','cpx'],name:['成分与晶向耦合应力计','Coupled orientation piezometry'],
    output:tensor,refs:['He24','H26'],
    note:['结合多组分矿物的晶体取向、成分和热力学模型反演应力。需检验平衡、扩散及分析精度。','Invert chemistry and orientation of multicomponent minerals using a thermodynamic model. Check equilibration, diffusion and analytical precision.']
  },
  {
    id:'chemistry',family:'other',phases:['fs','cpx'],name:['成分离散度应力计','Decoupled orientation piezometry'],
    output:differential,refs:['He24','H26'],
    note:['仅用固溶体成分分布，缺少晶向时通常约束差应力大小。须排查成分环带和多阶段生长。','Uses solid-solution chemistry alone. Without orientations it generally constrains differential magnitude. Check zoning and multistage growth.']
  },
  {
    id:'ol-in-situ',family:'other',phases:['ol'],name:['橄榄石 · 高压装置原位应力计','Olivine · in situ high-pressure gauge'],
    output:['装置内应力约束','Stress constraint in a pressure assembly'],refs:['W88','KW80'],
    note:['用于约束高压装置内的样品应力。需核对原实验的加载路径、温度、橄榄石状态及应力定义，避免把装置围压当作差应力。','Constrains sample stress in high-pressure apparatus. Check loading path, temperature, olivine state and stress definition. Keep confining pressure distinct from differential stress.']
  },
  {
    id:'wattmeter',family:'other',phases:['qz'],name:['石英 · 古功率计','Quartz · paleowattmeter'],
    output:['功率密度约束','Work-rate constraint'],refs:['Jo26','TH21','AE07'],
    note:['按 2026 年应力不变量框架对照轴压和一般剪切。需粒度、应变率、温度和晶粒生长律，区分应力口径。','Compare axial and general shear with the 2026 stress-invariant framework. Supply grain size, strain rate, temperature and growth law, with consistent stress measures.']
  }
];

export function evaluate(entry, values) {
  const {model} = entry;
  if (!model || values.length!==model.fields.length || !values.every(Number.isFinite)) return null;
  if (entry.id==='raman') {
    if (values[0]<0) return null;
  } else if (values.some(n=>n<=0)) return null;
  if (entry.id==='sedimentary' && values[2]>=0.5) return null;
  const result = model.calculate(...values);
  const outputs = Array.isArray(result) ? result : [result];
  if (!outputs.every(Number.isFinite)) return null;
  if (entry.id!=='raman' && result<=0) return null;
  const outside = (x,limits) => limits && (x<limits[0] || x>limits[1]);
  const warnings = [];
  if (outside(values[0],model.inputRange) || outside(outputs[0],model.stressRange)) {
    warnings.push(['超出标定区间，结果为外推。','Outside the calibration range. This estimate is an extrapolation.']);
  }
  if (entry.id==='qz-fixed' && values[0]<10) warnings.push(['细粒样品优先采用滑动分辨率标定。','Prefer the sliding-resolution calibration for fine grains.']);
  if (entry.id==='raman') {
    const [p,s128,s464] = outputs;
    if (p>2000 || Math.max(Math.abs(s128),Math.abs(s464))>600)
      warnings.push(['超出 0–2 GPa 静水或约 0.6 GPa 单轴实验范围。','Outside the 0–2 GPa hydrostatic or ~0.6 GPa uniaxial experimental range.']);
    if (Math.abs(s128-s464)>1000)
      warnings.push(['两峰结果相差超过 1 GPa，按作者标准应剔除。','The two estimates differ by more than 1 GPa. Reject this inclusion following the authors’ criterion.']);
  }
  return {outputs,warnings};
}
