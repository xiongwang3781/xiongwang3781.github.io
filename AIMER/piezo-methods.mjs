import {elasticTensor,matrix6} from './piezo-inversions.mjs?v=p4';

const field=(zh,en,unit,example)=>({label:[zh,en],unit,example});
const differential=['差应力','Differential stress'];
const derived=['模型推算','Model estimate'];
const comparison=['对照计算','Comparison'];
const temperature=field('温度 T','Temperature T','°C',900);
const pressure=field('围压 P','Confining pressure P','GPa',1.5);
const R=8.314; // J mol⁻¹ K⁻¹
const radians=x=>x*Math.PI/180;

// Tokle & Hirth (2021), Table 1 extrapolated fits, Table 3, Eqs. 4, 6 and 7.
// A3 (fugacity) is in m³/mol. The authors' script confirms exp[(Q−Qg)/RT].
function fugacity(t,p,a) {
  return a*5521*Math.exp(-(31280-20090*p)/(R*(t+273.15)));
}
export const quartzWattmeters=[true,false].map(rms=>{
  const lambda=rms ? .015 : .04;
  const bounds=rms?[1.12,19.3]:[.77,6.57];
  return {
    id:rms?'qz-watt-rms':'qz-watt-mean',family:'grain',phases:['qz'],refs:['TH21','Jo26'],stage:derived,
    name:rms?['石英 · 织构功率计（均方根）','Quartz · fabric wattmeters (RMS)']:
      ['石英 · 织构功率计（算术平均）','Quartz · fabric wattmeters (mean)'],
    output:['等效应力','Equivalent stress'],
    note:['加水石英岩，稳态位错蠕变。按 c 轴织构选柱面或底面端元，中间织构可参考两者平均。沿用原文剪切换算 2τ。式（6）与（7）联立及作者脚本均给出负的 (Qg−Q) 项，式（8）印刷符号相反。n=3 时按表 1 取 A=8.3×10⁻¹³，脚本为 8.0×10⁻¹³。表 S1 加水组范围为数据覆盖区间，天然样品需评估外推。',
      'Water-added quartzite, steady dislocation creep. Choose by c-axis fabric. The mean is suggested for intermediate fabrics. Original shear convention 2τ. Eqs. 6–7 and the authors’ script give a negative (Qg−Q) term, opposite to printed Eq. 8. For n=3, A=8.3×10⁻¹³ per Table 1 versus 8.0×10⁻¹³ in the script. Limits reflect the water-added S1 data. Assess extrapolation for natural samples.'],
    model:{
      fields:[rms?field('二维均方根粒径 d','2D RMS size d','µm',10):field('二维算术平均径 d','2D arithmetic mean d','µm',5),
        temperature,pressure,field('水活度 a','Water activity a','',1)],
      outputs:[['柱面 ⟨a⟩ · n = 4','Prism ⟨a⟩ · n = 4'],['底面 ⟨a⟩ · n = 3','Basal ⟨a⟩ · n = 3'],['中间织构 · 参考平均值','Intermediate · mean']],
      formula:'σ = [0.261 π f^(1.38−r) exp((Q−134000)/(RT))/(3 A λ d⁴)]^(1/(n+1)), λ = '+lambda+
        '\nf (MPa) = 5521 a exp[(20090 P − 31280)/(RT)], T (K), P (GPa), R = 8.314\n(n, A, r, Q) = (4, 1.75e−12, 1, 125000), (3, 8.3e−13, 1.2, 115000)',
      calculate:(d,t,p,a)=>{
        const f=fugacity(t,p,a);
        const stress=(n,A,r,Q)=>(.261*Math.PI*f**(1.38-r)*Math.exp((Q-134000)/(R*(t+273.15)))/(3*A*lambda*d**4))**(1/(n+1));
        const prism=stress(4,1.75e-12,1,125000),basal=stress(3,8.3e-13,1.2,115000);
        return prism>0&&basal>0?[prism,basal,(prism+basal)/2]:NaN;
      },
      inputRange:bounds,valid:([d,t,p,a])=>d>0&&t>0&&p>0&&a>0&&a<=1,
      reason:['粒径、摄氏温度和压力须为正，水活度应在 (0, 1]。','Use positive size, °C and pressure, with activity in (0, 1].'],
      fit:([,t,p,a])=>({title:['式（4）水逸度','Water fugacity (Eq. 4)'],label:'f',value:fugacity(t,p,a),unit:'MPa'}),
      warn:([,t,p,a])=>t<700||t>1000||p<1.06||p>1.58||a!==1?
        ['超出表 S1 加水组实验条件（700–1000 °C、1.06–1.58 GPa）或改变了饱和水假设。','Outside the water-added S1 tests (700–1000 °C, 1.06–1.58 GPa) or changed water saturation.']:null
    }
  };
});

// Invert normal growth in SI, retaining the original grain statistic for the initial piezometer.
export const olivineGrowth={
  id:'ol-anneal',family:'grain',phases:['ol'],refs:['Spec20','Wal93','Sp22'],stage:derived,
  name:['橄榄石 · 变形后长大校正','Olivine · post-deformation growth correction'],output:differential,
  note:['已知等温等压退火史时，反推长大前粒径再按 van der Wal 关系估算。输入中间轴几何平均径经 1.75 校正后的值。约 600 ± 300 H/10⁶ Si，实验约 1000–1200 °C、1.4 ± 0.1 GPa，另含 1200–1300 °C、0.3 GPa 数据。Eɢ = 620 ± 145 kJ/mol。仅作情景估算，长大延迟、钉扎或继续变形会破坏假设。',
    'Known isothermal, isobaric annealing history. Undo growth then apply van der Wal to the intermediate-axis geometric mean corrected once by 1.75. ~600 ± 300 H/10⁶ Si at 1000–1200 °C, 1.4 ± 0.1 GPa plus data at 1200–1300 °C, 0.3 GPa. Eɢ = 620 ± 145 kJ/mol. Scenario estimate sensitive to incubation, pinning and continued deformation.'],
  model:{
    fields:[field('已校正终态粒径 df','Corrected final size df','µm',20),{...temperature,example:1100},{...pressure,example:1.4},field('退火时间 t','Annealing time t','s',5000)],
    formula:'d₀³·² = df³·² − 1.8×10³ t exp[−(620000 + 5000 P)/(RT)]  (m, GPa, K)\nd₀ (µm) = 10⁴·¹⁸ σ⁻¹·³³',
    valid:([d,t,p,s])=>d>0&&t>0&&p>0&&s>=0,
    reason:['请检查温压和非负时长。若扣除长大量后 d₀³·² ≤ 0，则无物理解。','Check positive size, temperature and pressure and nonnegative time. No solution if d₀³·² ≤ 0.'],
    calculate:(...v)=>(10**4.18/initialSize(...v))**(1/1.33),stressRange:[30,300],
    fit:v=>({title:['长大前粒径','Pre-growth size'],label:'d₀',value:initialSize(...v),unit:'µm'}),
    warn:([d,t,p,s])=>initialSize(d,t,p,s)<d/2?['反推粒径不足终态的一半，对退火史高度敏感。','Initial size below half the final size. Strong sensitivity to annealing history.']:
      ((t>=1000&&t<=1200&&p>=1.3&&p<=1.5)||(t>=1200&&t<=1300&&p===.3))?null:
        ['温压超出本文实验组合。','Outside the tested P–T combinations.']
  }
};
function initialSize(d,t,p,s) {
  const x=(d*1e-6)**3.2-1800*s*Math.exp(-(620000+5000*p)/(R*(t+273.15)));
  return x>0?1e6*x**(1/3.2):NaN;
}


// Stress from a fitted spherical cap, distinct from the angle of an e-plane.
const crss=field('临界分切应力 τc','Critical resolved shear stress τc','MPa',10);
const scale=phi=>Math.sqrt((phi*phi-phi+1)/3);
const capRatio=(psi,phi)=>1/(scale(phi)*Math.cos(radians(psi)));
const factors=new Map([[75,4.52],[150,5.76],[300,6.82]]);
export const twinCaps=[
  {
    id:'twin-cap',family:'twin',phases:['cal'],refs:['Ya15','Ya26'],output:differential,
    name:['方解石 · 反演球冠半径','Calcite · inverted spherical cap'],
    note:['限 Yamaji 五维应力空间中单期张量的拟合球冠。Ψ 为球冠角半径，不能用薄片上孪晶面夹角代替。Φ = (σ₂−σ₃)/(σ₁−σ₃)。当 Ψ 趋近 90° 时结果极敏感。仅换算已反演结果。',
      'Use the fitted angular radius of a single event in Yamaji’s 5D stress space. A thin-section twin angle is unsuitable. Φ = (σ₂−σ₃)/(σ₁−σ₃). Estimates become sensitive as Ψ approaches 90°. Post-inversion only.'],
    model:{fields:[field('球冠角半径 Ψ','Cap radius Ψ','°',60),field('应力比 Φ','Stress ratio Φ','',.5),crss],
      outputs:[differential,['von Mises 等效应力','von Mises stress']],
      formula:'λ = √[(Φ²−Φ+1)/3]   ·   Δσ = τc/(λ cos Ψ)   ·   σeq = √3 λ Δσ',
      valid:([psi,phi,c])=>psi>=0&&psi<90&&phi>=0&&phi<=1&&c>0&&capRatio(psi,phi)>=2-1e-12,
      reason:['需 0 ≤ Ψ < 90°、0 ≤ Φ ≤ 1、τc > 0，且孪生要求 Δσ ≥ 2τc。','Require 0 ≤ Ψ < 90°, 0 ≤ Φ ≤ 1, positive CRSS and Δσ ≥ 2τc for twinning.'],
      calculate:(psi,phi,c)=>{const d=c*capRatio(psi,phi);return [d,Math.sqrt(3)*scale(phi)*d];},
      warn:([psi,phi])=>capRatio(psi,phi)>7?['D > 7，原方法合成试验显示量值不稳定。','D > 7. Synthetic tests of this inversion show unstable magnitudes.']:null}
  },
  {
    id:'twin-bias',family:'twin',phases:['cal'],refs:['Ya15'],output:differential,stage:comparison,
    name:['方解石 · 霍夫变换偏差校正','Calcite · Hough inversion bias'],
    note:['仅限 2015 年方法与图 6 的均一、随机取向合成试验设定。Dopt 为无量纲反演结果，Ng 为晶粒数。D₀ 约大于 7 时反演不稳定。仅列原文三个样本量，勿套用于其他算法。',
      'Restricted to the 2015 inversion and homogeneous, randomly oriented simulations in Fig. 6. Use normalized Dopt and grain count Ng. Recovery is unstable above D₀ ~7. Only the three reported counts apply. Do not transfer to other algorithms.'],
    model:{fields:[field('归一化 Dopt','Normalized Dopt','',5),field('晶粒数 Ng','Grain count Ng','',300),crss],
      outputs:[['未校正差应力','Uncorrected Δσ'],['合成数据校正后','Simulation-corrected Δσ']],
      formula:'D₀ = 2 × 10^[(Dopt−2)/a]   ·   Δσ₀ = D₀ τc   ·   (Ng,a) = (75,4.52), (150,5.76), (300,6.82)',
      valid:([d,n,c])=>d>=2&&factors.has(n)&&c>0,
      reason:['需 Dopt ≥ 2、Ng = 75、150 或 300，且 τc > 0。','Use Dopt ≥ 2, Ng = 75, 150 or 300 and positive CRSS.'],
      calculate:(d,n,c)=>[c*d,2*c*10**((d-2)/factors.get(n))],
      warn:([d,n])=>2*10**((d-2)/factors.get(n))>7?['校正 D₀ > 7，估计不稳定。','Corrected D₀ > 7. Magnitude is unstable.']:null}
  }
];

export const burial={
  id:'stylolite-depth',family:'geometry',phases:['cal','rock'],refs:['Be20','Koe26'],stage:comparison,
  name:['层平行缝合线 · 古埋深复算','Bedding-parallel stylolites · paleoburial'],output:['垂向应力与埋深','Vertical stress and depth'],
  note:['复算 Bighorn 盆地白云岩，采用 2020 年式（2）的 α。其他研究请先核对新版 SRIT 条目，不能混用系数。假设两水平应力相等，不作孔压扣除。需粗糙度谱有明确交叉点。示例 RM-S1，Madison 组用 E = 29 GPa、ν = 0.20。文中应力及埋深不确定度约 12%。',
    'Reproduce Bighorn Basin dolostones with α from 2020 Eq. 2. Check the newer SRIT entry for other applications. Keep coefficients separate. Equal horizontal stresses, no pore-pressure subtraction. Requires a resolved crossover. Example RM-S1. Madison uses E = 29 GPa and ν = 0.20. Reported uncertainty ~12% in stress and depth.'],
  model:{fields:[field('交叉长度 L','Crossover L','mm',1.466),field('杨氏模量 E','Young’s modulus E','GPa',43),
    field('泊松比 ν','Poisson ratio ν','',.26),field('界面能 γ','Interfacial energy γ','J/m²',.24),field('平均干密度 ρ','Mean dry density ρ','g/cm³',2.4)],
    outputs:[['垂向总应力 σᵥ','Total vertical stress σᵥ'],['古埋深 h','Paleoburial h']],units:['MPa','m'],
    formula:'α = (1−2ν)(1+ν)²/[30π(1−ν)²]   ·   σᵥ = √(γE/(αL))   ·   h (m) = 1000 σᵥ/(9.81 ρ)',
    valid:v=>v.every(x=>x>0)&&v[2]<.5,reason:['需各项为正，ν < 0.5。','Use positive inputs and ν < 0.5.'],
    calculate:(l,e,nu,g,rho)=>{
      const alpha=(1-2*nu)*(1+nu)**2/(30*Math.PI*(1-nu)**2);
      const s=Math.sqrt(g*e/(l*alpha));
      return [s,1000*s/(9.81*rho)];
    }}
};

const angular=(theta,phi)=>Math.abs(Math.cos(radians(theta))*Math.sin(radians(theta))**3*Math.cos(radians(3*phi)));
export const rubySplit={
  id:'ruby-split',family:'elastic',phases:['ruby'],refs:['Mo84'],stage:['单点参照','Single-point scaling'],
  name:['红宝石 · 2 K 下 R₁ 分裂','Ruby · R₁ splitting at 2 K'],output:['单轴压应力大小','Uniaxial compression magnitude'],
  note:['限 2 K 单轴实验。输入同一 R₁ 线的应力诱发分裂幅度，排除 0.38 cm⁻¹ 基态间隔。θ 从 C₃ 轴量起，φ 从文中图 1 的 x₁ 轴量起。原文未给通用 C，以 61°、8°、140 kp/mm² 对应 0.30 cm⁻¹ 归一化。同载下 29°、8° 实测约 0.07 cm⁻¹，角度模型预测约 0.092 cm⁻¹。角度误差约 ±2°。不宜用于室温静水压力。',
    'Uniaxial, 2 K only. Use stress-induced splitting within R₁, excluding the 0.38 cm⁻¹ ground-state separation. θ from C₃, φ from x₁ in Fig. 1. No universal C reported. Scaled to 0.30 cm⁻¹ at 61°, 8° and 140 kp/mm². At 29°, 8° the same load gave ~0.07 cm⁻¹ vs ~0.092 predicted. Angular errors ~±2°. Unsuitable for room-temperature hydrostatic pressure.'],
  model:{fields:[field('R₁ 分裂幅度 δE','R₁ splitting δE','cm⁻¹',.30),field('极角 θ','Polar angle θ','°',61),field('方位角 φ','Azimuth φ','°',8)],
    formula:'F = |cos θ sin³θ cos(3φ)|   ·   P (MPa) = 140 × 9.80665 √[δE F(61°,8°)/(0.30 F)]',
    valid:([de,t,p])=>de>0&&t>0&&t<180&&Math.abs(p)<=360&&angular(t,p)>1e-10,
    reason:['需正分裂量、0° < θ < 180°、|φ| ≤ 360°，角度因子不能为零。','Use positive splitting, 0° < θ < 180°, |φ| ≤ 360° and a nonzero angular factor.'],
    warn:([,t,p])=>Math.abs(t-61)>2||Math.abs(p-8)>2?['偏离参照取向，方向因子接近零时误差会放大。','Away from the reference orientation. Errors grow near angular nodes.']:null,
    calculate:(de,t,p)=>140*9.80665*Math.sqrt(de/.30*angular(61,8)/angular(t,p))}
};


// Gonzalez, Mazzucchelli, Angel & Alvaro (2021), Data Set S2, https://doi.org/10.4121/14537856
// CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ — transcribed to 6 significant digits.
// Orientation order: identity, soft, stiff. Voigt shear entries already use engineering shear.
const relaxation=[
  [
    [0.77231,0.00483289,0.0169566,-0.0368156,8.15842e-7,6.53294e-7],
    [0.00483192,0.77232,0.0169546,0.0368129,2.09573e-7,-5.18642e-7],
    [0.013933,0.0139292,0.767669,0.00000290203,-1.64165e-7,-2.36171e-7],
    [-0.074533,0.0745438,-0.00000571169,0.682295,6.56091e-7,1.20359e-7],
    [7.02226e-7,3.89747e-7,0.0000013523,0.00000105453,0.683326,-0.0713213],
    [0.00000234705,-9.24881e-8,4.77871e-7,0.00000139424,-0.0842672,0.734306]
  ],
  [
    [0.790973,0.0170588,0.0241676,-0.0357851,0.003192,-0.00774996],
    [0.0155684,0.773551,0.0158294,0.0409363,0.00254957,-0.00674202],
    [0.00797682,0.0103114,0.721629,-0.0105403,0.00421708,0.00254046],
    [-0.0799152,0.07821,-0.0202741,0.672513,0.00265713,0.00879592],
    [0.0122508,0.0114599,0.00913201,-0.00112317,0.684837,-0.0750718],
    [-0.0189575,-0.024502,-0.00159954,0.0132658,-0.079013,0.760037]
  ],
  [
    [0.771114,0.0142047,0.0102259,-0.0457647,3.26854e-9,-4.68735e-8],
    [0.0113142,0.791303,0.0226245,0.0254958,-7.07324e-7,-6.50289e-7],
    [0.00242316,0.0151125,0.742117,-0.00983585,3.58909e-7,-2.789e-7],
    [-0.0865368,0.0558805,-0.0178436,0.689105,-4.39158e-7,-5.09461e-7],
    [0.00000253526,5.0734e-7,0.00000174075,9.32793e-7,0.658629,-0.0911969],
    [-6.64486e-8,-8.82172e-7,-0.00000164579,-1.29137e-7,-0.0958488,0.750291]
  ]
];
const labels=['₁₁','₂₂','₃₃','₂₃','₁₃','₁₂'];
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
export function relaxQuartz(index,v) {
  return relaxation[index].map(row=>dot(row,v));
}
function quartzStress([x,y,z,yz,xz,xy]) {
  // Table S2. The sign of C14 requires the authors’ crystal frame.
  const s1=86.1*x+7.2*y+11.7*z+17.7*yz;
  const s2=7.2*x+86.1*y+11.7*z-17.7*yz;
  const s3=11.7*(x+y)+105.6*z;
  return [-(s1+s2+s3)/3,s1,s2,s3,17.7*(x-y)+59.2*yz,59.2*xz+17.7*xy,17.7*xz+39.45*xy].map(s=>1000*s);
}
export const zirconQuartz=[true,false].map(unrelaxed=>{
  const example=[-.009593,-.008198,-.006581,.001024,-.001766,.002438];
  const strain=unrelaxed?example:relaxQuartz(1,example);
  const info=unrelaxed?['输入数据集 S1 格式的未松弛应变，由 S2 的对应矩阵计算松弛。仅限文中三种相对晶向。','Use unrelaxed S1 strains. Apply the corresponding S2 matrix only for the three published orientations.']:
    ['输入已松弛的实测残余应变，不再施加松弛矩阵。','Enter measured residual strains after relaxation. No further relaxation is applied.'];
  return {
    id:unrelaxed?'qz-zrn-relax':'quartz-zircon',family:'elastic',phases:['qz','zrn'],refs:['Go21','Ma19'],
    name:unrelaxed?['锆石包石英 · 晶向松弛','Quartz in zircon · relaxation']:['锆石包石英 · 残余应力','Quartz in zircon · residual stress'],
    output:['残余压力与应力张量','Residual pressure and stress tensor'],
    note:[info[0]+' 采用附表 S2 的常温石英刚度及原文石英晶轴系，工程剪应变 γᵢⱼ = 2εᵢⱼ。拉应力为正，压力以压缩为正。示例为榴辉岩相 soft 取向。求捕获条件还需状态方程和独立约束。附表刚度复算的压力端点与正文相差至多约 1.7 MPa。Gonzalez 等数据按 CC BY 4.0 转录，取六位有效数字。',
      info[1]+' Room-temperature quartz stiffness from Table S2. Use the published quartz axes and engineering shear γᵢⱼ = 2εᵢⱼ. Tension-positive stresses, compression-positive pressure. Soft eclogite example. Entrapment requires equations of state and independent constraints. Pressure endpoints using tabulated stiffnesses differ from the text by up to ~1.7 MPa. Gonzalez et al. data transcribed to six significant digits under CC BY 4.0.'],
    model:{
      fields:[...(unrelaxed?[field('晶向 0 同轴 / 1 软 / 2 硬','Orientation 0 identity / 1 soft / 2 stiff','',1)]:[]),
        ...labels.map((s,i)=>field((i<3?'正应变 ε':'工程剪应变 γ')+s,(i<3?'Normal ε':'Engineering shear γ')+s,'',strain[i]))],
      outputs:[['残余压力 Pinc','Residual Pinc'],...labels.map(s=>['σ'+s,'σ'+s])],
      formula:(unrelaxed?'ε = R ε₀   ·   ':'')+'σ = C ε   ·   Pinc = −tr(σ)/3\n(C₁₁,C₁₂,C₁₃,C₁₄,C₃₃,C₄₄) = (86.1,7.2,11.7,17.7,105.6,59.2) GPa',
      valid:([k])=>!unrelaxed||[0,1,2].includes(k),
      reason:['填齐六个无量纲应变，若需选择晶向，只能输入 0、1 或 2。','Enter all six dimensionless strains. Orientation, if requested, must be 0, 1 or 2.'],
      calculate:(...v)=>quartzStress(unrelaxed?relaxQuartz(v[0],v.slice(1)):v)}
  };
});

export const quigBand={
  id:'quig-464',family:'elastic',phases:['qz','grt'],refs:['Bo19','Go25'],stage:comparison,
  name:['石榴子石包石英 · 464 峰静水对照','Quartz in garnet · 464 hydrostatic check'],
  output:['表观残余压力','Apparent residual pressure'],
  note:['Bonazzi 等作者稿式（1），转引 Schmidt & Ziemann（2000）。用相对无应力石英的峰位差。仅作静水对照，非静水条件须用多峰应变法。示例为表 1a 的 Grt1 I4，表 3a 单峰约 0.43 GPa，多峰约 1.09 GPa。二者均为残余压力。排除裂隙及暴露包裹体。',
    'Author manuscript Eq. 1 citing Schmidt & Ziemann (2000). Use shift relative to free quartz. Hydrostatic comparison only. Use multi-band strain for nonhydrostatic inclusions. Tables 1a and 3a, Grt1 I4 give ~0.43 GPa from one band vs ~1.09 GPa from strains. Both are residual pressures. Exclude cracked or exposed inclusions.'],
  model:{fields:[field('464 峰位移 Δω','464 shift Δω','cm⁻¹',3.791)],
    formula:'Pinc (MPa) = 0.36079 Δω² + 110.86 Δω',calculate:w=>.36079*w*w+110.86*w,
    valid:([w])=>w>=0,allowZero:true,reason:['仅限非负峰位移。','Use nonnegative band shifts.']}
};

// Only the missing isotropic strain is inferred. σ33=0 does not imply zero ε33.
export const freeSurface={
  id:'hr-surface',family:'elastic',phases:['rock','ol','qz'],refs:['Wa17','Go25'],stage:derived,
  name:['HR-EBSD · 自由表面法向约束','HR-EBSD · free-surface constraint'],
  output:['相对应力张量','Relative stresses'],
  note:['试样 3 轴为表面法向。输入去迹相对应变的五个独立分量，剪切用张量分量。输入同一坐标系下的刚度，示例为合成石英算例，橄榄石须更换刚度。只约束 σ₃₃ = 0。按 Wallis 等方法比较图内起伏时，应逐分量减去地图平均值。结果不代表外加差应力。',
    'Sample axis 3 is the surface normal. Enter five independent relative deviatoric strains with tensor shears. Supply stiffness in the same frame. Synthetic quartz example, replace stiffness for olivine. Only σ₃₃ = 0 is imposed. Subtract component-wise map means for Wallis-style fluctuations. These are relative stresses, not applied differential stress.'],
  model:{
    fields:[...['₁₁','₂₂','₂₃','₁₃','₁₂'].map((s,i)=>field('偏应变 e'+s,'Deviatoric strain e'+s,'',[.001,-.0005,0,0,.0003][i])),elasticTensor.fields.at(-1)],
    outputs:elasticTensor.outputs,formula:'e₃₃ = −e₁₁ − e₂₂   ·   h = −(C:e)₃₃ / (C₃₁+C₃₂+C₃₃)   ·   Δσ = C:(e + hI)',
    valid:([,,,,,C])=>Math.abs(C[2][0]+C[2][1]+C[2][2])>1e-10,
    reason:['检查五个偏应变及对称正定的 6×6 刚度矩阵，分母不能为零。','Check five strains and a symmetric positive definite 6×6 stiffness matrix with nonzero denominator.'],
    calculate:(x,y,yz,xz,xy,C)=>{
      const z=-x-y;
      const h=-dot(C[2],[x,y,z,2*yz,2*xz,2*xy])/(C[2][0]+C[2][1]+C[2][2]);
      const s=elasticTensor.calculate(x+h,y+h,z+h,yz,xz,xy,C);
      s[2]=0;
      return s;
    }}
};


// Taylor (1934), pp. 385–387. The fitted variable is shear strain s.
export const taylorStrain={
  id:'taylor-strain',family:'other',phases:['rock','hal'],refs:['Tay34'],stage:['理论模型','Theory'],
  name:['Taylor · 单晶剪切硬化','Taylor · single-crystal shear hardening'],output:['剪切应力 S','Shear stress S'],
  note:['式（25）与（26）。L 是沿滑移面可移动的长度，λ 是滑移一个晶格间距的位移。高于原文 Tᴅ 取 Sᴛ = 0，低温须独立约束单个位错移动的阈值。κ 随位错排列而变，0.2 是作者的量级估计。示例为合成值。不能将剪切应变当作位错密度或将 S 当作差应力。',
    'Eqs. 25–26. L is the available glide length and λ the slip displacement by one lattice spacing. Above the paper’s Tᴅ use Sᴛ = 0. At lower temperature supply an independent threshold for a single dislocation. κ depends on arrangement. Taylor suggested 0.2 for order-of-magnitude estimates. Synthetic example. Input shear strain, output shear stress.'],
  model:{fields:[field('塑性剪切应变 s','Plastic shear strain s','',.1),field('剪切模量 μ','Shear modulus μ','GPa',70),
    field('滑移位移 λ','Slip displacement λ','nm',.5),field('滑移长度 L','Glide length L','µm',20),
    field('排列系数 κ','Arrangement factor κ','',.2),field('阈值 Sᴛ','Threshold Sᴛ','MPa',0)],
    formula:'S = Sᴛ + κ μ √(s λ/L)   ·   λ/L = 10⁻³ λ[nm] / L[µm]',
    valid:([s,g,b,l,k,t])=>s>=0&&g>0&&b>0&&l>0&&k>0&&t>=0,allowZero:true,
    reason:['剪切应变与阈值非负，其余输入须为正。','Use nonnegative strain and threshold, all other inputs positive.'],
    calculate:(s,g,b,l,k,t)=>t+1000*k*g*Math.sqrt(s*b*1e-3/l)}
};

// Mazzucchelli et al. (2019). R is generally non-symmetric, unlike C.
function undoRelaxation(R,v) {
  const M=R.map((r,i)=>[...r,v[i]]);
  for(let j=0;j<6;j++) {
    let p=j;
    for(let i=j+1;i<6;i++) if(Math.abs(M[i][j])>Math.abs(M[p][j])) p=i;
    if(Math.abs(M[p][j])<1e-10) return null;
    [M[j],M[p]]=[M[p],M[j]];
    const d=M[j][j];
    for(let k=j;k<=6;k++) M[j][k]/=d;
    for(let i=0;i<6;i++) if(i!==j) {
      const a=M[i][j];
      for(let k=j;k<=6;k++) M[i][k]-=a*M[j][k];
    }
  }
  return M.map(row=>row[6]);
}
const relaxInput={...field('体系松弛矩阵 R','System relaxation matrix R','',
  labels.map((_,i)=>labels.map((_,j)=>i===j ? .8 : 0).join(' ')).join('\n')),parse:matrix6,matrix:true,rows:6};
const demoMatrix=matrix6(relaxInput.example);
const checkMatrix=values=>{
  const R=values[values.length===6?4:6];
  const demo=R.every((row,i)=>row.every((x,j)=>x===demoMatrix[i][j]));
  return demo?['正在使用合成松弛矩阵 0.8 I。样品计算须替换为实测或模拟矩阵。','Synthetic 0.8 I relaxation matrix in use. Replace it with the matrix for your system.']:null;
};
const convention=[
  '小应变线弹性，按 11、22、33、23、13、12 输入，剪应变用 γ = 2ε。R 可非对称，必须匹配矿物、晶向、形状和坐标系。示例 R = 0.8 I 仅作合成演示，使用前须替换。不能单独确定捕获温压。',
  'Small-strain linear elasticity. Order 11, 22, 33, 23, 13, 12 with engineering shear γ = 2ε. R can be nonsymmetric and must match minerals, orientation, geometry and frame. Replace the synthetic R = 0.8 I before use. Entrapment P–T requires additional constraints.'
];
export const cubicHost=[
  {
    id:'cubic-host',family:'elastic',phases:['grt','qz','zrn','dia','rock'],refs:['Ma19','Go25'],stage:derived,
    name:['立方主矿物 · 包裹体应力正算','Cubic host · forward inclusion stress'],output:['残余压力与应力','Residual pressure and stress'],
    note:['按状态方程输入主矿物体积比（终态/捕获）及自由包裹体三个正交轴的长度比（捕获/终态）。示例刚度为石英，压缩压力为正，拉应力为正。'+convention[0],
      'Supply EoS ratios for host volume (end/trap) and three orthogonal free inclusion lengths (trap/end). Quartz example stiffness. Pressure positive in compression, stresses positive in tension. '+convention[1]],
    model:{
      warn:checkMatrix,fields:[field('主矿物 V终/V捕','Host V end/trap','',1.003),
        ...[1,2,3].map((n,i)=>field('轴 '+n+' 长度比（捕/终）','Axis '+n+' ratio (trap/end)','',i<2?.995:.997)),
        relaxInput,elasticTensor.fields.at(-1)],
      outputs:zirconQuartz[1].model.outputs,
      formula:'ε₀ᵢ = (Vₑ / Vₜ)^(1/3) (lₜᵢ / lₑᵢ) − 1   ·   ε = R ε₀   ·   σ = C ε   ·   Pinc = −tr(σ)/3',
      valid:([v,x,y,z,R])=>[v,x,y,z].every(x=>x>0)&&!!undoRelaxation(R,[0,0,0,0,0,0]),
      reason:['需四个正比值、可逆 6×6 松弛矩阵和对称正定 6×6 刚度矩阵。','Require four positive ratios, invertible 6×6 R and symmetric positive definite 6×6 C.'],
      calculate:(v,x,y,z,R,C)=>{
        const initial=[x,y,z].map(r=>Math.cbrt(v)*r-1).concat(0,0,0);
        const relaxed=R.map(row=>dot(row,initial));
        const stress=C.map(row=>1000*dot(row,relaxed));
        return [-(stress[0]+stress[1]+stress[2])/3,...stress];
      }}
  },
  {
    id:'cubic-inverse',family:'elastic',phases:['grt','qz','zrn','dia','rock'],refs:['Ma19'],stage:['应变反演','Strain inversion'],
    name:['立方主矿物 · 恢复未松弛应变','Cubic host · recover unrelaxed strain'],output:['未松弛应变','Unrelaxed strain'],
    note:['输入已松弛的相对应变。逆算后若剪应变显著，需检查测量误差、晶轴和主矿物假设。'+convention[0],
      'Enter relaxed relative strains. Significant recovered shear calls for checking errors, crystal axes and host assumptions. '+convention[1]],
    model:{
      warn:checkMatrix,fields:[...labels.map((s,i)=>field('已松弛 '+(i<3?'ε':'γ')+s,'Relaxed '+(i<3?'ε':'γ')+s,'',[-.004,-.004,-.002,0,0,0][i])),relaxInput],
      outputs:labels.map((s,i)=>{const x=(i<3?'ε':'γ')+s;return ['未松弛 '+x,'Unrelaxed '+x];}),
      units:labels.map(()=>'µε'),formula:'ε₀ = R⁻¹ ε   ·   1 µε = 10⁻⁶',
      valid:()=>true,reason:['请输入六个无量纲应变及可逆的 6×6 松弛矩阵。','Enter six dimensionless strains and an invertible 6×6 R.'],
      calculate:(...v)=>undoRelaxation(v[6],v.slice(0,6))?.map(x=>x*1e6)??NaN}
  }
];
