// Model-specific units live next to each equation. Every result is in MPa.
// Multivariate inversions are not plotted as univariate calibration curves.
const input=(zh,en,unit,example)=>({label:[zh,en],unit,example});
const allPositive=values=>values.every(x=>x>0);
const differential=['差应力','Differential stress'];
const g=input('剪切模量 G','Shear modulus G','GPa',70);
const b=input('柏氏矢量 b','Burgers vector b','nm',0.5);
const rho=input('位错密度 ρ','Dislocation density ρ','m⁻²',1e12);
const twinDensity=input('真实孪晶密度 ρ','True twin density ρ','mm⁻¹',100);
const young=input('杨氏模量 E','Young’s modulus E','GPa',73);
const poisson=input('泊松比 ν','Poisson ratio ν','',0.258);
const energy=input('界面能 γ','Interfacial energy γ','J/m²',0.27);
const direction=input('平均正应力 P','Mean normal stress P','MPa',45);
const beta=nu=>nu*(1-2*nu)/Math.PI;

// Solve the two directional instances of Eq. 2 and the vertical projection
// (Köhler & Koehn, 2026, Eqs. 3–4 and 9). Avoid division by sin²θ near 0°.
// D = σ1−σ3, rD = σ1−σ2. On the compressive branch P·D = γE/(β Lmin).
function principal(short,long,vertical,tilt,E,nu,gamma) {
  const r=short/long;
  const w=r+(1-r)*Math.sin(tilt*Math.PI/180)**2;
  const a=w-(1+r)/3;
  const c=gamma*E/(beta(nu)*short);
  const disc=vertical**2+4*a*c;
  if(disc<0) return null;
  const delta=2*c/(vertical+Math.sqrt(disc));
  const s1=vertical+w*delta;
  if(s1<delta) return null;
  return [s1,s1-r*delta,s1-delta,delta];
}

export const tectonicModel={
  fields:[input('最短交叉长度','Minimum crossover','mm',0.25),input('最长交叉长度','Maximum crossover','mm',0.75),
    input('垂向应力 σᵥ','Vertical stress σᵥ','MPa',60),input('σ₂ 与铅直夹角 θ','σ₂ tilt from vertical θ','°',20),young,poisson,energy],
  formula:'P (σ₁ − σ₃) = γE / (β Lmin)   ·   P (σ₁ − σ₂) = γE / (β Lmax)\nσᵥ = σ₂ cos²θ + σ₃ sin²θ   ·   P = (σ₁ + σ₂ + σ₃)/3   ·   β = ν(1−2ν)/π',
  outputs:[['最大主应力 σ₁','Maximum σ₁'],['中间主应力 σ₂','Intermediate σ₂'],['最小主应力 σ₃','Minimum σ₃'],differential],
  valid:([lo,hi,v,angle,e,nu,gamma])=>lo<=hi && angle>=0 && angle<=90 && nu<0.5 && allPositive([lo,hi,v,e,nu,gamma]),
  reason:['需 0 < Lmin ≤ Lmax、0–90°、0 < ν < 0.5 及正值参数。若无全压缩实根，请核对垂向应力和交叉长度。','Require 0 < Lmin ≤ Lmax, 0–90°, 0 < ν < 0.5 and positive material properties. Check depth and lengths if no compressive solution exists.'],
  calculate:principal
};

// (σ₁₁+σ₂₂)/2 and σ₃₃ in the crystal frame. Compression is negative here.
export const rubyModel={
  fields:[input('R₁ 波数位移','R₁ shift','cm⁻¹',-1.64),input('R₂ 波数位移','R₂ shift','cm⁻¹',-2.32)],
  outputs:[['基面平均 σₐ','Basal mean σₐ'],['轴向 σc','Axial σc'],['平均应力 σM','Mean σM'],['偏应力分量 σS','Deviatoric σS']],
  formula:'Δν₁ = 5.96 σₐ + 1.64 σc   ·   Δν₂ = 5.28 σₐ + 2.32 σc   (GPa)\nσM = (2σₐ + σc)/3   ·   σS = 2(σc − σₐ)/3',
  valid:()=>true, reason:['输入两个带符号的波数位移。','Enter two signed wavenumber shifts.'],
  calculate:(r1,r2)=>{
    const det=5.96*2.32-5.28*1.64;
    const a=1000*(2.32*r1-1.64*r2)/det, c=1000*(5.96*r2-5.28*r1)/det;
    return [a,c,(2*a+c)/3,2*(c-a)/3];
  }
};

export const diamondModel={
  fields:[input('橄榄石内压 Pᵢ','Olivine internal pressure Pᵢ','GPa',0.4),input('源区温度 T','Source temperature T','°C',1200)],
  formula:'P₀ = (0.0003259 Pᵢ + 0.003285) T + 0.9246 Pᵢ + 0.319   (GPa)',
  calculate:(pi,t)=>1000*((0.0003259*pi+0.003285)*t+0.9246*pi+0.319),
  warn:([pi])=>pi<0.13||pi>0.65?['超出原文三颗金刚石中测得的内压范围 0.13–0.65 GPa。','Outside the 0.13–0.65 GPa internal pressures measured in the three diamonds.']:null
};

const q=input('归一化斜率 Q','Normalized slope Q','',0.001);
const alpha=input('应力连续性权重 α','Stress continuity weight α','',0.75);
const bulkG=input('集合体剪切模量 G','Aggregate shear modulus G','GPa',50);
const axial=['轴向差应力 t','Axial stress difference t'];

export const diffraction=[
  {
    id:'xrd-reflection',name:['径向衍射 · 单个晶面','Radial XRD · individual reflection'],
    note:['同一 hkl 的 d 对 1−3cos²ψ 拟合，Q = 斜率/截距。Gᴿ 为衍射剪切模量，Gⱽ 为 Voigt 模量，均取测量压力下的值。α 随弹性各向异性而变，分母须为正。','For one hkl fit d against 1−3cos²ψ and divide slope by intercept. Use diffraction and Voigt moduli at measurement pressure. Anisotropy affects α. Require positive effective compliance.'],
    model:{fields:[q,input('衍射剪切模量 Gᴿ','Diffraction modulus Gᴿ','GPa',45),input('Voigt 剪切模量 Gⱽ','Voigt modulus Gⱽ','GPa',60),alpha],
      formula:'t = 6 Q / [α / Gᴿ + (1−α) / Gⱽ]   (GPa)',calculate:(v,r,g,a)=>6000*v/(a/r+(1-a)/g)}
  },
  {
    id:'xrd-volume',name:['常规衍射 · 晶胞体积偏差','Axial XRD · cell-volume offset'],
    note:['同压下输入非静水与静水晶胞体积，采用相同体积单位。H 为各反射 1−3sin²θ 的平均值，θ 为布拉格角。接近零时反演不稳定。','Use matching volume units at the same pressure. H averages 1−3sin²θ over reflections, with Bragg angle θ. Near-zero H gives an unstable inversion.'],
    model:{fields:[input('非静水体积 Vₘ','Nonhydrostatic Vₘ','Å³',100.2),input('静水体积 Vₚ','Hydrostatic Vₚ','Å³',100),bulkG,input('角度因子 H','Mean angular factor H','',0.8)],
      formula:'t = 2 G (Vₘ / Vₚ − 1) / H   ·   H = ⟨1−3sin²θ⟩   (GPa)',
      valid:([vm,vp,g,h])=>vm>0&&vp>0&&g>0&&h>=-2&&h<=1&&Math.abs(h)>1e-8,
      reason:['体积和模量应为正，−2 ≤ H ≤ 1，H 远离零，体积差与 H 同号。','Require positive volumes and modulus, −2 ≤ H ≤ 1 away from zero, and a volume offset of the same sign as H.'],
      calculate:(vm,vp,g,h)=>2000*g*(vm/vp-1)/h}
  },
  {
    id:'xrd-gamma',name:['立方晶系 · Γ 图法','Cubic crystals · gamma plot'],
    note:['常规衍射。以 3Γ(hkl)(1−3sin²θ) 为横轴、晶格常数为纵轴拟合。输入斜率/截距及测量压力下的单晶弹性柔度组合。各向同性极限不能反演。','Fit the lattice parameter against 3Γ(hkl)(1−3sin²θ). Use the slope/intercept ratio and the single-crystal compliance combination at pressure. Singular for isotropic elasticity.'],
    model:{fields:[input('斜率比 M₁/M₀','Slope ratio M₁/M₀','',-0.0002),alpha,input('S₁₁ − S₁₂ − S₄₄/2','S₁₁ − S₁₂ − S₄₄/2','GPa⁻¹',0.002)],
      formula:'t = −3 (M₁/M₀) / [α (S₁₁ − S₁₂ − S₄₄/2)]   (GPa)\nΓ = (h²k² + k²l² + l²h²) / (h² + k² + l²)²',
      valid:([m,a,s])=>m*s<0&&a>0,reason:['输入正 α，斜率比和柔度组合须异号且非零。','Use positive α and nonzero slope ratio and compliance combination of opposite signs.'],
      calculate:(m,a,s)=>-3000*m/(a*s)}
  }
].map(e=>({...e,family:'elastic',output:axial,phases:['rock'],refs:['Sin14','Sin98']}));

export const quartzElastic=[
  {
    id:'qz-206',name:['石英 · 206 峰残余压力','Quartz · 206 band residual pressure'],
    refs:['RZ23','Go25'],output:['残余平均压力','Residual mean pressure'],
    note:['用常温常压参照谱求位移。单峰可估计残余平均压力，差应力需要其他峰。只用于压缩，拉张时 206 峰会高估压力绝对值。','Use an ambient reference. A single band estimates mean residual pressure. Differential stress requires other bands. Compression only, as the 206 band overestimates tension.'],
    model:{fields:[input('206 峰位移','206 band shift','cm⁻¹',10.78)],formula:'P = 0.0326 Δν + 0.00046 Δν²   (GPa)',
      valid:([x])=>x>=0,allowZero:true,reason:['压缩条件下 206 峰位移须 ≥ 0。','The 206 shift must be ≥ 0 in compression.'],
      calculate:v=>1000*(.0326*v+.00046*v*v),stressRange:[0,2000]}
  },
  {
    id:'quig-tension',name:['石榴子石包石英 · 拉张估算','Quartz in garnet · tension estimate'],
    refs:['Go25','Pum24'],output:['残余压力','Residual pressure'],
    note:['复现 2025 年补充表 S2。输入相对参照的负位移。两峰结果分别报告。原文仅在其天然样品及合成条件下检验，206 峰不适合这项外推。','Reproduces Table S2 (2025). Supply negative shifts relative to the reference. Keep estimates separate. Tested only for the studied natural and synthetic inclusions. The 206 band is unsuitable here.'],
    model:{fields:[input('128 峰位移','128 band shift','cm⁻¹',-3.573),input('464 峰位移','464 band shift','cm⁻¹',-3.309)],
      formula:'P₁₂₈ = 0.125 Δν + 0.0059 Δν²   ·   P₄₆₄ = 0.118 Δν + 0.00029 Δν²   (GPa)',
      outputs:[['残余压力 P₁₂₈','Residual P₁₂₈'],['残余压力 P₄₆₄','Residual P₄₆₄']],
      valid:([x,y])=>x<=0&&y<=0&&x>-.125/.0118&&y>-.118/.00058,
      reason:['请用拉张条件下的非正位移，且位于两条曲线靠近零的单调区间。','Use nonpositive shifts on the monotonic branches next to zero.'],
      warn:()=>['拉张结果是压缩标定的外推，未做直接拉张标定。','Tensile estimates extrapolate compression calibrations and lack direct tensile calibration.'],
      calculate:(x,y)=>[1000*(.125*x+.0059*x*x),1000*(.118*y+.00029*y*y)]}
  },
  {
    id:'quig-strain',name:['石英包裹体 · 弹性应变张量','Quartz inclusion · elastic strain tensor'],
    refs:['Go25','Go21'],output:['残余压力与差应力','Residual pressure and stress difference'],
    note:['常温石英，主轴与晶轴重合，ε₁ = ε₂，无剪切。输入无量纲应变，伸长为正。刚度单位 GPa，取作者表 S3。输出 P 压缩为正、轴向应力以拉伸为正。不能直接得到捕获压力。','Room-temperature quartz in the crystal frame, ε₁ = ε₂, no shear. Use dimensionless tensile-positive strains and Table S3 stiffnesses in GPa. Pressure is compression-positive, axial stress tension-positive. Entrapment pressure requires separate modeling.'],
    model:{fields:[input('基面应变和 ε₁ + ε₂','Basal sum ε₁ + ε₂','',.0139),input('轴向应变 ε₃','Axial ε₃','',.00069)],
      outputs:[['残余压力 P','Residual P'],['基面 σₐ','Basal σₐ'],['轴向 σc','Axial σc'],['σc − σₐ','σc − σₐ']],
      formula:'σₐ = (C₁₁ + C₁₂) ε₁ + C₁₃ ε₃   ·   σc = 2 C₁₃ ε₁ + C₃₃ ε₃\nP = −(2σₐ + σc)/3   ·   C₁₁ = 86.0810, C₁₂ = 7.2172, C₁₃ = 11.6536, C₃₃ = 105.5843 GPa',
      valid:()=>true,reason:['请输入两个带符号的应变分量。','Enter two signed strain components.'],
      calculate:(sum,z)=>{
        const a=1000*((86.08103144509073+7.217181445090723)*sum/2+11.653648471548792*z);
        const c=1000*(11.653648471548792*sum+105.58432286503637*z);
        return [-(2*a+c)/3,a,c,c-a];
      }}
  }
].map(e=>({...e,family:'elastic',phases:['qz','grt']}));

export const olivineSpacing={
  id:'sg-toriumi',family:'subgrain',phases:['ol'],name:['橄榄石 · 氧化装饰法','Olivine · oxidation decoration'],
  refs:['To79','KG74','Wi26'],output:differential,
  note:['橄榄岩捕虏体与阿尔卑斯型橄榄岩中的天然橄榄石，光学测量亚颗粒。按 Toriumi 原文预填 G = 65 GPa、b = 0.5 nm，可调整。','Optical subgrain sizes in olivine from xenoliths and alpine peridotites. Editable defaults from Toriumi are 65 GPa and 0.5 nm.'],
  model:{fields:[input('亚颗粒粒径 d','Subgrain size d','µm',15),{...g,example:65},b],domain:[2,120],
    formula:'d = 45 G b / σ',calculate:(d,G,b)=>45*G*b/d}
};
export const olivineDensity={
  id:'rho-interior',family:'density',phases:['ol'],name:['橄榄石 · 亚颗粒内部位错','Olivine · subgrain-interior dislocations'],
  refs:['To79','KG74','Wi26'],output:differential,
  note:['Toriumi 正文取 G = 65 GPa，b = 0.5 nm。输入氧化装饰法测得的亚颗粒内部位错密度，排除位错墙。不得以 HR-EBSD 的 GND 下限代入。G 与 b 为可改示例。','Toriumi used G = 65 GPa and b = 0.5 nm. Use oxidation-decorated densities within subgrains, excluding walls. HR-EBSD GND lower bounds are unsuitable. G and b are editable examples.'],
  model:{fields:[rho,{...g,example:65},b],domain:[1e10,1e14],
    formula:'d = 15 / √ρ = 45 G b / σ   ⇒   σ = 3 G b √ρ',calculate:(rho,G,b)=>3*G*b*Math.sqrt(rho)/1e6}
};

// The halite abstract supplies an exponent. A matched measurement supplies the scale.
export const haliteDensity=[false,true].map(natural=>{
  const l=natural ? .58 : .77,[lo,hi]=natural?[4,10]:[2,20];
  return {
    id:natural?'rho-halite-nat':'rho-halite',family:'density',phases:['hal'],refs:['Be88'],output:differential,
    name:[(natural?'天然岩盐':'合成 NaCl')+' · 刃型位错参照换算',(natural?'Natural halite':'Synthetic NaCl')+' · matched edge counts'],
    note:['按式（2）及图 7–8 的斜率，应力为因变量。SEM 统计腐蚀解理面上的刃型位错，需同纯度、同条件独立测定的参照值。'+(natural?'Lansing 天然单晶，100–300 °C。':'合成单晶，20–600 °C。'),
      'Stress is the dependent variable in Eq. 2 and Figs. 7–8. Use SEM edge counts on etched cleavage surfaces with an independent reference of matching purity and conditions. '+(natural?'Natural Lansing crystals, 100–300 °C.':'Synthetic crystals, 20–600 °C.')],
    model:{fields:[input('刃型位错密度 ρ','Edge density ρ','m⁻²',5e11),input('参照刃型密度 ρ₀','Reference edge density ρ₀','m⁻²',4e11),input('参照应力 σ₀','Reference stress σ₀','MPa',5)],
      formula:'σ = σ₀ (ρ/ρ₀)^'+l,stressRange:[lo,hi],requiresReference:true,
      calculate:(r,ref,sigma)=>sigma*(r/ref)**l,
      warn:([,,s])=>s<lo||s>hi?['参照应力超出原实验范围。','Reference stress outside the experimental range.']:null}
  };
});

export const twinFits=[
  {
    id:'twins-size',name:['方解石 · 粒径与孪晶密度','Calcite · size and twin density'],
    output:differential,
    note:['式 2，图 14a。20 °C、围压 225 MPa、应变 ≤4% 的 Carrara 大理岩。面积等效圆直径按图取 µm，正文式后标为 mm，与图示间距不符。使用真密度和常用对数。逐粒回算标准误差约 41 MPa。','Equation 2, Fig. 14a. Carrara marble at 20 °C, 225 MPa confinement, ≤4% strain. Use area-equivalent diameter in µm per figure. The prose says mm, inconsistent with the plotted spacing. True densities, base-10 log. Back-calculation error ≈41 MPa.'],
    model:{fields:[twinDensity,input('面积等效直径 d','Area-equivalent d','µm',150)],
      formula:'σ = 9.52 + 146.9 log₁₀ρ + 0.165 d',calculate:(r,d)=>9.52+146.9*Math.log10(r)+.165*d}
  },
  {
    id:'twins-shear',name:['方解石 · 孪晶面分切应力','Calcite · resolved twin shear stress'],
    output:['分切应力 τ','Resolved shear stress τ'],
    note:['式 1，图 14a。20 °C、225 MPa 围压、应变 ≤4%。粒径按图用 µm（正文式后写作 mm）。结果为孪晶面上的分切应力。回归出现非正结果时请检查适用性。','Equation 1, Fig. 14a. At 20 °C, 225 MPa confinement, ≤4% strain. Diameter in µm per plotted curves despite mm in the prose. Reports resolved shear on the twin plane. Nonpositive regression outputs are rejected.'],
    model:{fields:[twinDensity,input('面积等效直径 d','Area-equivalent d','µm',104)],
      formula:'τ = −375.8 + 190.2 log₁₀ρ + 0.412 d',calculate:(r,d)=>-375.8+190.2*Math.log10(r)+.412*d}
  }
].map(e=>({...e,family:'twin',phases:['cal'],refs:['Ru22'],model:{...e.model,
  reason:['密度和直径应为正，且回归应力须大于零。','Density, diameter and fitted stress must be positive.'],
  warn:([,d])=>d<5||d>370?['超出原样品观察到的 5–370 µm 粒径范围。','Outside the specimen’s observed 5–370 µm range.']:null
}}));

export const styloliteKnown={
  id:'stylolite-mean',family:'geometry',phases:['cal','rock'],name:['缝合线 · 已知平均应力','Stylolite · known mean stress'],
  output:['方向应力差 σ₁ − σₙ','Directional difference σ₁ − σₙ'],refs:['Koe26','Eb10'],
  note:['沿指定剖面测交叉长度，输入独立约束的固体平均应力 P。只有剖面对应最小主应力时，结果才是最大差应力。','Measure crossover along the chosen profile and supply independent mean solid stress P. The result equals the maximum stress difference only in the least principal stress direction.'],
  model:{fields:[input('交叉长度 L','Crossover length L','mm',.5),direction,young,poisson,energy],
    formula:'σ₁ − σₙ = γ E / (β P L)   ·   β = ν (1 − 2ν) / π',
    calculate:(l,p,e,nu,energy)=>energy*e/(beta(nu)*p*l),
    valid:v=>allPositive(v)&&v[3]<.5,reason:['所有输入须为正，且 ν < 0.5。','All entries must be positive with ν < 0.5.']}
};

// Elastic matrix, Matsumura et al. (2017), Eqs. 1, 7, 9 and 11.
// p = 1 - exp(-a λ²). The binomial score in x = λ² decreases strictly.
// The broken and intact counts must both be positive across the population.
function tourmalineFit(text) {
  if(typeof text!=='string' || !text.trim()) return NaN;
  const rows=[];
  let intact=0,broken=0;
  for(const line of text.trim().split(/\r?\n/)) {
    if(!line.trim()) continue;
    const fields=line.trim().split(/\s*[,，;；]\s*|\s+/);
    if(fields.length!==3||fields.some(x=>!/^\d+(?:\.\d+)?$/.test(x))) return NaN;
    const [r,y,n]=fields.map(Number);
    if(!(r>=1&&n>0&&y<=n&&Number.isSafeInteger(y)&&Number.isSafeInteger(n))) return NaN;
    const a=2*r*(1-.5/Math.cosh(.4*r))**2;
    rows.push([a,y]);
    broken+=y;
    intact+=a*(n-y);
  }
  if(!broken || !intact || !Number.isFinite(intact)) return NaN;
  // expm1(a x) >= a x gives a finite upper bound on the root.
  let lo=0,hi=broken/intact;
  for(let i=0;i<90;i++) {
    const mid=(lo+hi)/2;
    let score=-intact;
    for(const [a,y] of rows) if(y) score+=a*y/Math.expm1(a*mid);
    if(score>0) lo=mid;
    else hi=mid;
  }
  return Math.sqrt((lo+hi)/2);
}

const width=input('几何平均宽度 w','Geometric mean width w','mm',0.025);
const fatigue=input('裂纹阈值比 K₀/Kc','Threshold ratio K₀/Kc','',0.1);
export const boudinFits=[
  {
    id:'boudin-fit',name:['柱状矿物 · 已拟合 λ','Columnar minerals · fitted λ'],phases:['tour','ep','amp'],
    note:['完整粒群按弹性基质模型拟合 λ。1 mm 立方体瞬时强度 S 分别取电气石 39、绿帘石 64、角闪石 80 MPa。疲劳比 0.1 为原文试用值。宽度须用 mm。','Use λ fitted to the population with the elastic matrix model. Instantaneous strength S of a 1 mm cube is 39 MPa for tourmaline, 64 for epidote and 80 for amphibole. The fatigue ratio of 0.1 is tentative. Enter width in mm.'],
    model:{fields:[input('应力参数 λ','Stress parameter λ','',.19),width,input('1 mm 立方体强度 S','1 mm cube strength S','MPa',39),fatigue],
      formula:'σ₀ = λ S (K₀/Kc) √(1 mm / w)',calculate:(lambda,w,s,k)=>lambda*s*k/Math.sqrt(w)}
  },
  {
    id:'boudin-tour',name:['电气石 · 粒群最大似然拟合','Tourmaline · population fit'],phases:['tour','qz'],
    note:['石英基质中的电气石。每行输入长宽比 r、断裂颗数 y、总颗数 N，用空格或逗号分隔。按二项似然拟合各组共用的 λ。m = 2、Ef/Eq = 2、A₀ = 0.4、S = 39 MPa。疲劳比 0.1 为试用值。示例为模拟数据。','Tourmaline in quartz. Each row gives aspect ratio r, fractured count y and total N separated by spaces or commas. Fit a common λ by binomial likelihood. m = 2, Ef/Eq = 2, A₀ = 0.4, S = 39 MPa. Trial fatigue ratio 0.1. Synthetic example.'],
    model:{fields:[{...input('长宽比、断裂颗数、总颗数','Aspect ratio, fractured, total','','2, 2, 36\n4, 8, 40\n6, 14, 40\n8, 17, 36'),parse:tourmalineFit},width,fatigue],
      formula:'p(r) = 1 − exp{−2r λ² [1 − 0.5/cosh(0.4r)]²}   ·   y ~ Binomial(N, p)\nσ₀ = 39 λ (K₀/Kc) √(1 mm / w)',
      fit:([lambda])=>({label:'λ',value:lambda}),
      calculate:(lambda,w,k)=>39*k*lambda/Math.sqrt(w),
      valid:v=>allPositive(v)&&v[2]<=1,
      reason:['每行填 r ≥ 1 和两项整数 0 ≤ y ≤ N，N > 0。整批需同时包含断裂和完整颗粒。宽度须为正且阈值比在 (0, 1] 内。','Each row needs r ≥ 1 and integer 0 ≤ y ≤ N with N > 0. Include both fractured and intact grains across rows. Positive width and threshold ratio in (0, 1] required.']}
  }
].map(e=>({...e,output:differential,refs:['Mat17','Kim06','Kim10'],family:'geometry',model:{
  valid:v=>allPositive(v)&&v[3]<=1,
  reason:['输入正值，阈值比 ≤1。','Use positive values and a threshold ratio ≤1.'],
  ...e.model
}}));

export const griggsCorrections=[true,false].map(molten=>({
  id:molten?'griggs-msc':'griggs-ssa',family:'other',phases:['rock'],refs:['HK10'],
  name:molten?['Griggs 装置 · 熔盐校正','Griggs · molten salt correction']:['Griggs 装置 · 固体盐校正','Griggs · solid salt correction'],
  output:['气体装置等效差应力','Gas-apparatus differential stress'],
  note:['适用于 Holyoke 与 Kronenberg 的 Griggs 三轴装置组合，要求装置结构、温压和加载条件相符。仅校正一次。限近稳态大应变，约 6.35 mm 硬质合金活塞，先处理接触后的摩擦。避免低应变瞬态。','Restricted to matching Griggs triaxial assemblies, pressure, temperature and loading protocols in Holyoke & Kronenberg. Apply once near steady state at high strain with comparable ~6.35 mm WC pistons and post-hit friction treatment. Avoid early transients.'],
  model:{fields:[input('装置差应力','Apparatus differential stress','MPa',200)],
    formula:molten?'σ = 0.73 σᴹˢᶜ   (±10 MPa)':'σ = 0.73 σˢˢᴬ − 48   (±30 MPa)',
    calculate:v=>.73*v-(molten?0:48),reason:['输入及校正结果必须为正。','Both input and corrected stress must be positive.']}
}));

// Voigt order 11,22,33,23,13,12. The matrix maps engineering shear
// strain to shear stress. Values below are the quartz example in Go25 S3.
const quartzC = [
  [86.081031445,7.217181445,11.653648472,17.7021,0,0],
  [7.217181445,86.081031445,11.653648472,-17.7021,0,0],
  [11.653648472,11.653648472,105.584322865,0,0,0],
  [17.7021,-17.7021,0,59.17275,0,0],
  [0,0,0,0,59.17275,17.7021],
  [0,0,0,0,17.7021,39.431925]
];

export function matrix6(text) {
  if(typeof text!=='string') return null;
  const rows=text.trim().split(/\r?\n/).filter(row=>row.trim());
  if(rows.length!==6) return null;
  const C=rows.map(row=>row.trim().split(/\s*[,，;；]\s*|\s+/)
    .map(x=>x?Number(x.replace('−','-')):NaN));
  if(C.some(row=>row.length!==6||!row.every(Number.isFinite))) return null;
  return C;
}

function stiffness(text) {
  const C=matrix6(text);
  if(!C) return null;
  // Stable linear elasticity requires a symmetric positive-definite matrix.
  const L=C.map(()=>[]);
  for(let i=0;i<6;i++) for(let j=0;j<=i;j++) {
    if(Math.abs(C[i][j]-C[j][i])>1e-7) return null;
    let x=C[i][j];
    for(let k=0;k<j;k++) x-=L[i][k]*L[j][k];
    if(i===j&&x<=0) return null;
    L[i][j]=i===j?Math.sqrt(x):x/L[j][j];
    if(!Number.isFinite(L[i][j])) return null;
  }
  return C;
}

const components=['₁₁','₂₂','₃₃','₂₃','₁₃','₁₂'];
export const elasticTensor={
  fields:[...components.map((suffix,i)=>input('相对应变 ε'+suffix,'Relative strain ε'+suffix,'',[.001,-.0005,.0002,0,0,.0003][i])),
    {...input('同一坐标系下的刚度矩阵 C','Stiffness matrix C in the same frame','GPa',
       quartzC.map(row=>row.join('  ')).join('\n')),parse:stiffness,matrix:true,rows:6}],
  outputs:components.map(suffix=>['Δσ'+suffix,'Δσ'+suffix]),
  formula:'Δσ = C · (ε₁₁, ε₂₂, ε₃₃, 2ε₂₃, 2ε₁₃, 2ε₁₂)ᵀ   (GPa)',
  valid:()=>true,
  reason:['请填写六个应变分量及对称正定的 6 × 6 刚度矩阵。矩阵每行六项，用空格或逗号分隔。','Enter six strains and a symmetric positive-definite 6 × 6 stiffness matrix. Separate six entries per row with spaces or commas.'],
  calculate:(x,y,z,yz,xz,xy,C)=>C.map(row=>1000*[x,y,z,2*yz,2*xz,2*xy].reduce((s,v,i)=>s+v*row[i],0))
};

// Magnitudes from an already separated tensor, not inversion of pole data.
export const twinPrincipal={
  fields:[input('归一化差应力 k = Δσ/CRSS','Normalized difference k = Δσ/CRSS','',6),
    input('临界分切应力 CRSS','Critical resolved shear stress','MPa',10),
    input('应力比 Φ = (σ₂ − σ₃)/Δσ','Shape Φ = (σ₂ − σ₃)/Δσ','',.5),
    input('平均应力 P','Mean stress P','MPa',80)],
  formula:'Δσ = k · CRSS   ·   σ₃ = P − (1 + Φ) Δσ / 3\nσ₂ = σ₃ + Φ Δσ   ·   σ₁ = σ₃ + Δσ',
  outputs:tectonicModel.outputs,
  valid:([k,c,phi])=>k>0&&c>0&&phi>=0&&phi<=1,
  reason:['输入正 k、正 CRSS、0 ≤ Φ ≤ 1 及独立约束的平均应力。','Enter positive k and CRSS, 0 ≤ Φ ≤ 1 and independently constrained mean stress.'],
  warn:([k])=>k>30?['k > 30，原文合成试验显示差应力量值不可靠。','For k > 30 synthetic tests show unreliable stress magnitudes.']:null,
  calculate:(k,c,phi,p)=>{
    const d=k*c,s3=p-(1+phi)*d/3;
    return [s3+d,s3+phi*d,s3,d];
  }
};

export const nearEnd={
  id:'boudin-near',family:'geometry',phases:['tour','gl','qz','rock'],
  name:['显微布丁 · 近端断裂','Microboudins · near-end fracturing'],
  refs:['Li20','Toy26'],output:['基质流动剪应力 τ','Matrix shear flow stress τ'],
  note:['仅统计界面剪切诱发近端断裂形成的分段，对不等长断裂，旧 LJ 方法以较短分段估算上限。C 为柱状矿物抗拉强度，原文给出的一般范围为 E/1000 至 E/250。该式按 Toyama 与 Michibayashi期刊版式（5）核对。蓝闪石优先采用单独列出的断裂前重建和强度标定。','For unequal fragments the earlier LJ estimate from shorter segments provides an upper constraint. Tensile strength C typically spans E/1000 to E/250. Checked against the published Eq. 5. For glaucophane use the separate pre-break reconstruction and strength calibration.'],
  model:{fields:[input('平均长宽比 L/W','Mean aspect ratio L/W','',5),input('抗拉强度 C','Tensile strength C','MPa',100)],
    domain:[.5,20],formula:'τₑ = τ/C = 0.25 / (L/W)   ·   τ = C / [4 (L/W)]',
    calculate:(ratio,c)=>c/(4*ratio)}
};
