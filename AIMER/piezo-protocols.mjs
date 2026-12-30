// Protocol-specific inversions. Temperatures are entered in °C and stresses reported in MPa.
const field=(zh,en,unit,example)=>({label:[zh,en],unit,example});
const differential=['差应力','Differential stress'];
const shear=['剪应力 τ','Shear stress τ'];
const compare=['对照计算','Comparison'];
const equivalentShear=['等效剪应力 τ','Equivalent shear stress τ'];
const temperature=field('温度 T','Temperature T','°C',1200);
const density=field('TEM 总位错密度 ρ','TEM total dislocation density ρ','m⁻²',1e13);
const outside=(x,[a,b])=>x<a||x>b;

// Ross et al. (1980), wet combined fit. Energy in kcal/mol, stress in kbar.
export const wetOlivine={
  id:'ol-ross-wet',family:'grain',phases:['ol'],refs:['Ross80','Wal93'],output:differential,
  name:['湿橄榄石 · Mt. Burnet 温度效应','Wet olivine · Mt. Burnet temperature effect'],
  note:['Mt. Burnet 纯橄岩，外部供水、稳态变形，围压 1 GPa。用薄片光学测量新生晶粒平均直径。按式（2）合并单次与分阶段试验。原文对数截距 3.5 ± 0.7，能量 14.2 ± 2.6 kcal/mol，参数不确定度较大。请区分汇总标定及残余大晶粒中的亚颗粒。',
    'Wet steady-state Mt. Burnet dunite, 1 GPa. Use the optical mean diameter of neoblasts in thin section. Eq. 2 pools single and stepped experiments. Large parameter uncertainties with log intercept 3.5 ± 0.7 and energy 14.2 ± 2.6 kcal/mol. Distinguish this protocol from pooled calibrations and subgrains in relicts.'],
  model:{fields:[field('新生晶粒直径 D','Neoblast diameter D','µm',20),temperature],
    formula:'D = 10³·⁵ exp[−14200/(1.987 T)] (σ/100)⁻⁰·⁸²   ·   T (K), σ (MPa)',
    calculate:(d,t)=>100*(10**3.5*Math.exp(-14200/(1.987*(t+273.15)))/d)**(1/.82),
    stressRange:[50,1000],warn:([,t])=>outside(t,[1000,1300])?['超过原研究的 1000–1300 °C 范围。','Outside 1000–1300 °C in this study.']:null}
};

// The figures give slopes without precise intercepts. Use Table 4 for the
// mean Taylor coefficients, and only an independent observation for power-law scaling.
export const saltEdges=[true,false].map(synthetic=>{
  const alpha=synthetic?2.1:1.3;
  const range=synthetic?[2,20]:[4,10];
  const example=synthetic?4e7:5.7e7;
  return {
    id:synthetic?'hal-edge-syn':'hal-edge-nat',family:'density',phases:['hal'],refs:['Be88'],stage:compare,
    name:synthetic?['合成 NaCl · 刃型位错','Synthetic NaCl · edge dislocations']:['天然岩盐 · 刃型位错','Natural halite · edge dislocations'],output:differential,
    note:[(synthetic?'合成单晶，20–600 °C，α = 2.1 ± 0.5，随应力由 1.4 增至 2.8。':'Lansing 天然单晶，100–300 °C，α = 1.3 ± 0.1。')+
      '恒应力次生蠕变，SEM 统计腐蚀解理面上的刃型位错。依据表 4 的平均 α 作近似估算。不可混用总密度、螺型密度或其他纯度。图 7–8 的幂律另列参照换算。',
      (synthetic?'Synthetic single crystals, 20–600 °C. α = 2.1 ± 0.5, rising from 1.4 to 2.8 with stress. ':'Natural Lansing crystals, 100–300 °C. α = 1.3 ± 0.1. ')+
      'Constant-stress secondary creep. SEM edge counts on etched cleavage surfaces. Estimate using the Table 4 mean α. Avoid total or screw densities and other impurity levels. Separate reference scaling for the power laws in Figs. 7–8.'],
    model:{fields:[field('刃型位错密度 ρₑ','Edge density ρₑ','cm⁻²',example)],
      formula:'σ = α μ b √ρₑ   ·   α = '+alpha+'   ·   μ = 12800 MPa, b = 3.98×10⁻⁸ cm',
      stressRange:range,calculate:r=>alpha*12800*3.98e-8*Math.sqrt(r)}
  };
});

// De Bresser Table 4: the minus sign in Eq. 9 matters at low stress.
// Keep the power fit and stress-offset fit distinct: their parameters are not interchangeable.
export const calciteRocks=[
  ['yule','Yule 大理岩','Yule marble',325,5,-13.41,1.18,2.77,63.3,1.81],
  ['carrara','Carrara 大理岩','Carrara marble',125,11,-18.44,1.53,2.56,88.1,1.57],
  ['solnhofen','Solnhofen 石灰岩','Solnhofen limestone',6,7,-18.62,1.51,3.46,206.5,.81]
].map(([key,zh,en,d,N,K,k,alpha,offset,A])=>({
  id:'rho-'+key,family:'density',phases:['cal'],refs:['DB96','Tw86'],output:differential,
  name:[zh+' · 总位错密度',en+' · total dislocation density'],
  note:['表 4 的多晶汇编，平均粒径 '+d+' µm，n = '+N+'。位错蠕变，含晶界附近几何必需位错。首列为拟合较好的式（9），另列幂律和式（18）。后者仅复现表内平均粒径，勿跨岩性套用。低应力区对密度误差敏感，负应力解不显示。过细晶粒须检查扩散蠕变。',
    'Table 4 polycrystals at mean size '+d+' µm, n = '+N+'. Dislocation creep, including GNDs near boundaries. Eq. 9 gave a better fit than the power law. Eq. 18 is evaluated at the tabulated size only. Sensitive to density errors at low stress. Negative solutions are rejected. Check for diffusion creep in fine grains.'],
  model:{fields:[{...density,example:key==='solnhofen'?2.5e13:1e13}],
    outputs:[['式（9）偏移拟合','Eq. 9 offset fit'],['表 4 幂律对照','Table 4 power fit'],['式（18）粒径项','Eq. 18 size term']],
    formula:'σ₉ = α μ b √ρ − σ₀   ·   σₚ = 10^('+K+') ρ^'+k+'   ·   σ₁₈ = α μ b √ρ − A* μ √(b/D)\nα = '+alpha+', σ₀ = '+offset+' MPa, A* = '+A+', D = '+d+' µm, μ = 25000 MPa, b = 0.637 nm',
    reason:['密度必须为正，且两种偏移模型均须给出正应力。','Use positive density yielding positive stresses for both offset models.'],
    calculate:r=>{
      const s=alpha*25000*6.37e-10*Math.sqrt(r),size=A*25000*Math.sqrt(.000637/d);
      return s>Math.max(offset,size)?[s-offset,10**K*r**k,s-size]:NaN;
    }}
}));

export const calciteTwins2013={
  id:'twin-linear',family:'twin',phases:['cal'],refs:['Ry13','Ru22'],output:differential,
  name:['方解石 · 光学表观孪晶密度','Calcite · apparent optical twin density'],
  note:['Carrara 大理岩半脆性变形，20–350 °C、围压 50–400 MPa。晶粒内沿垂直孪晶迹线的表观长度计数并多点平均，不做倾角校正。优先式（6），σ < 250 MPa、τ < 140 MPa。实际误差约 ±50%。式（7）印作除以 √N，与摘要、式（6）及图 6 相反。式（4）仅供全样本对照。勿将真实密度代入。',
    'Semibrittle Carrara marble, 20–350 °C and 50–400 MPa confinement. Average within-grain counts per apparent length normal to traces over multiple sites, without tilt correction. Prefer Eq. 6 below σ = 250 MPa and τ = 140 MPa. Practical uncertainty ~±50%. Printed Eq. 7 divides by √N, conflicting with the abstract, Eq. 6 and Fig. 6. Eq. 4 compares the entire dataset.'],
  model:{fields:[field('平均表观密度 Nₗ','Mean apparent density Nₗ','mm⁻¹',40)],
    outputs:[['低应力 · 峰值差应力','Low-stress peak differential'],['低应力 · 等效剪应力','Low-stress equivalent shear'],['全样本 · 等效剪应力','All-data equivalent shear']],
    formula:'log₁₀ σ = 1.29 + 0.50 log₁₀ Nₗ   ·   log₁₀ τ = 1.03 + 0.50 log₁₀ Nₗ\nlog₁₀ τₐₗₗ = 1.17 + 0.49 log₁₀ Nₗ',
    calculate:n=>[10**1.29*Math.sqrt(n),10**1.03*Math.sqrt(n),10**1.17*n**.49],
    warn:([n],[s,t])=>s>=250||t>=140?['超出式（5）和（6）低应力拟合。超过 200 mm⁻¹ 时光学漏计风险大。','Outside the low-stress fits of Eqs. 5 and 6. Optical counts are difficult above 200 mm⁻¹.']:null}
};
export const calciteCell={
  id:'cell-calcite',family:'subgrain',phases:['cal'],refs:['Ry13'],output:equivalentShear,
  name:['方解石 · 位错胞尺寸','Calcite · dislocation cell size'],stage:['四点拟合','Four-point fit'],
  note:['据 TEM 观察的位错胞，非 EBSD 亚晶粒。仅 4 个数据点，忽略晶格摩擦。报告剪应力。','Dislocation cells observed by TEM. Four data points only, neglecting lattice friction. Use cell size, not EBSD subgrains. Reports shear stress.'],
  model:{fields:[field('位错胞尺寸 dc','Cell size dc','µm',.4)],formula:'τ = 47.9 / dc',calculate:d=>47.9/d}
};

// Johnson et al. Eqs. 4–7. Report coefficient-only standard error in log10 stress.
export function perimeterFit(step,r) {
  const x=Math.log10(r);
  const [a,b,c]=step===1?[.00159,.00321,.00925]:[.000839,.00185,.00678];
  return {title:['回归参数标准误（不含残差）','Coefficient SE excluding residual scatter'],
    label:'SE(log₁₀ σ)',value:Math.sqrt(a+2*x*b+x*x*c)};
}
export const harmonicOne={
  id:'qz-harmonic-1',family:'grain',phases:['qz'],refs:['J26'],output:differential,
  name:['石英 · 全颗粒调和平均径 1 µm','Quartz · harmonic diameter at 1 µm'],
  note:['表 4 注 a 的 1 µm 步长标定。含残斑，按颗粒数取等效圆直径的调和平均值。≥10° 晶界，剔除触边、索引率低于 50% 及平滑 5 次后直径小于 2 µm 的晶粒。高应力端排除 W1051。样品 70 为外推例，dH = 4.85 µm，表列 175 MPa。',
    'Table 4 note a, 1 µm step. Number-weighted harmonic mean of equivalent diameters including relicts. Use ≥10° boundaries, exclude border grains, <50% indexed grains and sizes below 2 µm after five smoothing passes. W1051 excluded. Sample 70 is extrapolated, with 4.85 µm and 175 MPa tabulated.'],
  model:{fields:[field('调和平均径 dH','Harmonic diameter dH','µm',10)],domain:[4,32],
    formula:'dH = N / Σ(1/dᵢ)   ·   log₁₀ σ = 2.869 − 0.913 log₁₀ dH',
    calculate:d=>10**2.869*d**(-.913),stressRange:[34,149]}
};

const tensile=field('抗拉强度 C','Tensile strength C','MPa',53);
const length=(s,x)=>field(s,s,'µm',x);
export const feldsparBreak={
  id:'boudin-fs',family:'geometry',phases:['fs','qz'],refs:['Ji21','Li20','Mat17'],output:differential,
  name:['长石 · 锥台状显微布丁','Feldspar · tapered microboudins'],
  note:['XZ 面复原断裂时的单个分段，L 为轴长，D₁、D₂ 为小端和大端直径。假定界面无滑移。按作者式（4）–（6），等径时退化为柱体。花岗质糜棱岩中钾长石和钠质斜长石 C 约 50–53 MPa，估算均值 53 ± 6 MPa。强度依赖材料和温压。',
    'Restore a single segment on the XZ section. L is axial length, D₁ and D₂ the smaller and larger end diameters. No interface slip. Published Eqs. 4–6 reduce to a cylinder for equal ends. Estimated C ~50–53 MPa for K-feldspar and sodic plagioclase in granitic mylonites, mean 53 ± 6 MPa. Check material and P–T.'],
  model:{fields:[length('L',120),length('D₁',50),length('D₂',80),tensile],outputs:[differential,shear],
    formula:'τ = C D₂² / [2 L (D₁+D₂)]   ·   Δσ = √3 τ',
    valid:v=>v.every(x=>x>0)&&v[1]<=v[2],
    reason:['各参数须为正，D₁ ≤ D₂。','Use positive parameters with D₁ ≤ D₂.'],
    calculate:(l,d,D,c)=>{const t=c*D*D/(2*l*(D+d));return [Math.sqrt(3)*t,t];}}
};
export const shearZones={
  id:'boudin-zones',family:'geometry',phases:['fs','qz'],refs:['Ji21'],stage:compare,
  name:['长石显微布丁 · 三条剪切带温度拟合','Feldspar microboudins · three shear-zone fits'],output:differential,
  note:['仅复算原文图 16a–c 的区域拟合，分别为高黎贡（97 个）、崇山（96 个）和红河（112 个）显微布丁。原文温度估计误差 ±25 °C。仅用于相应剪切带的韧性变形阶段。温度不能单独标定其他地区的古应力。',
    'Regional regressions only. Fig. 16a–c uses 97 Gaoligong, 96 Chongshan and 112 Red River microboudins in ductile deformation. The reported temperature uncertainty is ±25 °C. Avoid applying these temperature fits to other settings.'],
  model:{fields:[{...temperature,example:400}],outputs:[['高黎贡 GLG','Gaoligong GLG'],['崇山 CS','Chongshan CS'],['红河 RR','Red River RR']],
    formula:'ln σ = a/T − b   ·   T (K)\n(a,b) = (3810.70,2.13), (4245.74,2.80), (4117.97,2.48)',
    calculate:t=>[[3810.7,2.13],[4245.74,2.8],[4117.97,2.48]].map(([a,b])=>Math.exp(a/(273.15+t)-b))}
};
export const glaucophaneBreak={
  id:'boudin-gl',family:'geometry',phases:['gl','qz'],refs:['Toy26','Li20'],output:differential,
  name:['蓝闪石 · 断裂前重建 LJ-T','Glaucophane · pre-break LJ-T'],
  note:['三波川带变硅质岩，XZ 面。按 §3.4.5 恢复断裂前两段长度之和，不含间隙，宽度以段长加权。Σg 为该期及后续间隙之和，ε 只表示断裂后累积应变。按原文取 √2，应力换算依赖假设。C = 1611 MPa 为该区石英独立标定值，勿直接移植。',
    'Sanbagawa metachert, XZ section. Restore both segments per §3.4.5, excluding gaps, with length-weighted width. Sum gaps from this and subsequent breaks for accumulated post-break strain only. The paper assumes √2 scaling. The quartz-based 1611 MPa strength is site-specific.'],
  model:{fields:[length('Lₛ',170),length('Lₗ',321),length('Wₛ',100),length('Wₗ',100),
    {...tensile,example:1611},field('间隙总长 Σg','Summed gaps Σg','µm',49.1)],
    outputs:[differential,shear,['断裂前长宽比','Pre-break aspect ratio'],['累积应变','Accumulated strain']],units:['MPa','MPa','L/W','%'],
    formula:'Lₚ = Lₛ + Lₗ   ·   Wₚ = (LₛWₛ + LₗWₗ)/Lₚ   ·   τ = C Wₚ/(4Lₚ)   ·   Δσ = √2 τ   ·   ε = Σg/Lₚ',
    valid:v=>v.slice(0,5).every(x=>x>0)&&v[0]<=v[1]&&v[5]>=0,
    reason:['0 < Lₛ ≤ Lₗ，宽度和强度须为正，间隙非负。','Require 0 < Lₛ ≤ Lₗ, positive widths and strength and nonnegative gaps.'],
    calculate:(s,l,w,v,c,g)=>{
      const a=(s+l)**2/(s*w+l*v),t=c/(4*a);
      return [Math.SQRT2*t,t,a,100*g/(s+l)];
    },
    warn:(_,[s])=>s>300?['高于 300 MPa，原文提示检查切面效应与异常值。','Above 300 MPa. Check section effects and outliers.']:null}
};
export const glaucophaneStrength={
  id:'boudin-strength',family:'geometry',phases:['gl','qz'],refs:['Toy26','Cross17'],stage:compare,
  name:['蓝闪石 · 石英约束抗拉强度','Glaucophane · quartz-based tensile strength'],
  output:['抗拉强度','Tensile strength'],
  note:['按原文式（9）（10）与 §6.2。r₅₀ 为完整晶粒与末次断裂前复原晶粒的布丁化概率达 50% 的临界长宽比，可粘贴数据拟合。原文 4.91（95% 区间 4.66–5.20）。原文采用 1 µm 步长石英标定，9.96 µm 接近细粒分辨率界限。原文取整后为 1611 MPa，此处保留中间精度得约 1613 MPa。',
    'Eqs. 9–10 and §6.2. Use the logistic 50% threshold for intact and restored pre-break grains at the last event. Paste individual grains to fit. Published r₅₀ = 4.91 (95% interval 4.66–5.20). This study used the 1 µm quartz calibration at 9.96 µm near its resolution limit. Full intermediate precision gives ~1613 MPa compared with the rounded 1611 MPa in the paper.'],
  model:{fields:[field('石英均方根粒径 d','Quartz RMS diameter d','µm',9.96),field('临界长宽比 r₅₀','Critical aspect ratio r₅₀','',4.91)],
    outputs:[['蓝闪石抗拉强度 C','Glaucophane strength C'],['石英差应力','Quartz differential stress'],shear],
    formula:'σ = (10³·⁹¹/d)^(1/1.41)   ·   τ = σ/√2   ·   C = 4 r₅₀ τ',
    calculate:(d,r)=>{const s=(10**3.91/d)**(1/1.41);return [4*r*s/Math.SQRT2,s,s/Math.SQRT2];},
    inputRange:[5.03,61]}
};

// Kimura et al. (2010), Eqs. 20–21. Fit in log(λ²) to resolve narrow minima.
function amphiboleFit(text) {
  if(typeof text!=='string') return NaN;
  const rows=[];
  let intact=0,broken=0,min=Infinity,max=0;
  for(const line of text.trim().split(/\r?\n/)) {
    if(!line.trim()) continue;
    const cells=line.trim().split(/\s*[,，;；]\s*|\s+/);
    const [r,y,n]=cells.map(Number);
    if(cells.length!==3||cells.includes('')||!(r>0&&Number.isFinite(r)&&n>0&&y>=0&&y<=n&&Number.isSafeInteger(y)&&Number.isSafeInteger(n))) return NaN;
    const a=.72*r*(1-1/(6*Math.cosh(.6*r)))**2;
    rows.push([a,y/n,n]);
    min=Math.min(min,a);
    max=Math.max(max,a);
    intact+=n-y;
    broken+=y;
  }
  if(!broken||!intact||!Number.isFinite(40/min)) return NaN;
  function loss(t) {
    const z=Math.exp(t);
    return rows.reduce((s,[a,p,n])=>s+n*(p+Math.expm1(-a*z))**2,0);
  }
  const lower=Math.log(1e-18/max),upper=Math.log(40/min),step=(upper-lower)/256;
  let best=Infinity,center;
  for(let i=0;i<=256;i++) {
    const t=lower+i*step,l=loss(t);
    if(l<best) {center=t;best=l;}
  }
  // Boundary minima cannot constrain a finite, positive strength.
  if(!(best<Math.min(loss(lower),loss(upper)))) return NaN;
  let lo=center-step,hi=center+step;
  for(let i=0;i<78;i++) {
    const a=lo+(hi-lo)/3,b=hi-(hi-lo)/3;
    if(loss(a)<loss(b)) hi=b;
    else lo=a;
  }
  return Math.exp((lo+hi)/4);
}
export const amphibole={
  id:'boudin-amp',family:'geometry',phases:['amp','qz'],refs:['Kim10'],output:differential,
  name:['钠质角闪石 · 分组加权拟合','Sodic amphibole · weighted fit'],
  note:['石英基质。每行输入长宽比组中点 r、断裂颗数 y、总数 N。按式（20）–（21）最小化 ΣN(y/N−G)²。m = 2，Eƒ/Eq = 1.2，A₀ = 0.6。式（35）采用几何平均宽度，参考强度 80 MPa（±25%），疲劳比 0.1。示例为模拟数据。',
    'Quartz matrix. One row per bin with midpoint r, broken count y and total N. Minimize ΣN(y/N−G)² per Eqs. 20–21. Use m = 2, Eƒ/Eq = 1.2 and A₀ = 0.6. Eq. 35 uses geometric mean width, reference strength 80 MPa (±25%) and fatigue ratio 0.1. Synthetic example.'],
  model:{fields:[{...field('r, y, N','r, y, N','','0.5, 1, 30\n2.5, 5, 40\n4.5, 10, 36\n6.5, 16, 40'),parse:amphiboleFit},
      field('几何平均宽度 w','Geometric mean width w','mm',.025)],
    formula:'G = 1 − exp{−0.72 r λ² [1−1/(6 cosh(0.6r))]²}   ·   σ₀ = 8 λ/√w',
    reason:['请输入正宽度和有效分组，须含断裂及完整颗粒，且能拟合有限正值。','Supply positive width and valid bins including both intact and broken grains with a finite positive fit.'],
    calculate:(lambda,w)=>8*lambda/Math.sqrt(w),
    fit:([value])=>({title:['加权最小二乘','Weighted least squares'],label:'λ',value})}
};
export const fractures={
  id:'fracture',family:'geometry',phases:['rock'],refs:['Mae16'],output:['应力比与共轭面夹角','Stress ratios and fracture angle'],
  name:['裂隙 · 反演后的应力体制','Fractures · post-inversion regime'],
  note:['假定一条主轴铅直，输入已反演的主应力，压缩为正。铅直主轴编号 1、2、3 分别对应正断、走滑、逆断。δ 为共轭剪切面与 σ₁ 的锐角。仅做反演后处理，未模拟裂隙相互作用。',
    'Supply inverted principal stresses, compression positive. Vertical axis indices 1, 2 and 3 indicate normal, strike-slip and reverse regimes. δ is the acute angle between either conjugate shear plane and σ₁. Post-processing only, without fracture interactions.'],
  model:{fields:[...['σ₁','σ₂','σ₃'].map((k,i)=>field(k,k,'MPa',[100,60,40][i])),field('铅直主轴编号','Vertical axis index','',2),field('内摩擦角 φ','Internal friction angle φ','°',30)],
    outputs:[['应力比 Φ','Stress ratio Φ'],['体制参数 R','Regime parameter R'],['剪切面倾角 δ（相对 σ₁）','Shear plane angle δ to σ₁']],units:['1','1','°'],
    formula:'Φ = (σ₂−σ₃)/(σ₁−σ₃)   ·   R = Φ, 2−Φ, 2+Φ   ·   δ = 45°−φ/2',
    valid:([a,b,c,i,p])=>a>=b&&b>=c&&a>c&&[1,2,3].includes(i)&&p>=0&&p<90,
    reason:['σ₁ ≥ σ₂ ≥ σ₃，σ₁ > σ₃，编号 1–3，0° ≤ φ < 90°。','σ₁ ≥ σ₂ ≥ σ₃, σ₁ > σ₃, index 1–3, 0° ≤ φ < 90°.'],
    calculate:(a,b,c,i,p)=>{const f=(b-c)/(a-c);return [f,[f,2-f,2+f][i-1],45-p/2];}}
};
