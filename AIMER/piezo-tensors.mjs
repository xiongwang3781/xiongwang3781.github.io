import {orthogonalize} from './piezo-svd.mjs?v=p5';

const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
const sq2=Math.sqrt(2),sq6=Math.sqrt(6);
const components=['S₁₁','S₂₂','S₃₃','S₁₂','S₂₃','S₁₃'].map(s=>[s,s]);
const rows=(label,example,cols,min)=>({label,example,unit:'',matrix:true,rows:6,
  parse(text) {
    if(typeof text!=='string') return null;
    const lines=text.trim().split(/\r?\n/).filter(s=>s.trim());
    if(lines.length<min) return null;
    const result=[];
    for(const line of lines) {
      const cells=line.trim().split(/\s*[,，;；]\s*|\s+/);
      if(cells.length!==(cols??result[0]?.length??cells.length)||cells.includes('')) return null;
      const values=cells.map(Number);
      if(!values.every(Number.isFinite)) return null;
      result.push(values);
    }
    return result;
  }
});

// Traceless basis in the upper-triangular six-vector norm.
const project=([x,y,z,a,b,c])=>[(x-y)/sq2,(x+y-2*z)/sq6,a,b,c];
const expand=([u,v,a,b,c])=>[u/sq2+v/sq6,v/sq6-u/sq2,-2*v/sq6,a,b,c];
function modes(A) {
  const U=A[0].map((_,j)=>A.map(row=>row[j]));
  const V=orthogonalize(U);
  return U.map((u,i)=>({u,v:V[i],d:dot(u,u)})).sort((a,b)=>a.d-b.d);
}
// Closed-form ordered eigenvalues of a traceless real symmetric tensor.
function principal([x,y,z,a,b,c]) {
  const p=Math.sqrt((x*x+y*y+z*z+2*(a*a+b*b+c*c))/6);
  if(!p) return [0,0,0];
  const det=x*y*z+2*a*b*c-x*b*b-y*c*c-z*a*a;
  const t=Math.acos(Math.min(1,Math.max(-1,det/(2*p**3))))/3;
  const high=2*p*Math.cos(t),low=2*p*Math.cos(t+2*Math.PI/3);
  return [high,-high-low,low];
}
function faultSolution(data) {
  const A=[];
  for(const row of data) {
    const n=row.slice(0,3),s=row.slice(3);
    const [x,y,z]=n.map(x=>x/Math.hypot(...n)),[i,j,k]=s.map(x=>x/Math.hypot(...s));
    if(!(Math.abs(x*i+y*j+z*k)<1e-4)) return NaN;
    const b=[y*k-z*j,z*i-x*k,x*j-y*i];
    const [a,c,d]=b.map(v=>v/Math.hypot(...b));
    A.push(project([a*x,c*y,d*z,a*y+c*x,c*z+d*y,a*z+d*x]));
  }
  const m=modes(A);
  if(!(m[1].d-m[0].d>1e-10*m[4].d)) return NaN;
  const S=expand(m[0].v);
  const [p,q,r]=principal(S),f=(q-r)/(p-r);
  return [f,1-f,...S,Math.sqrt(m[0].d/A.length)];
}
export const faultSlip={
  id:'fault-slip',family:'geometry',phases:['rock'],refs:['Fa26','Li01'],
  name:['断层滑动 · 6D 矩法','Fault slip · 6D moment method'],output:['相对偏应力张量','Relative deviatoric tensor'],
  note:['每行给出同一坐标系内的断层法向量和面内擦痕向量，程序归一化。仅适用于同一期应力场。采用 §2 的文字定义，六分量平方和为 1，排印的 0 与单位长度矛盾。无滑动指向时 S 与 −S 均可，需独立运动学判别。Φ 按主值从大到小排序，不提供绝对应力。示例为模拟数据。',
    'Each row gives a fault normal and an in-plane striation in one coordinate frame. Vectors are normalized. Use one stress episode. Following §2, the six-vector has unit length, incompatible with the printed zero sum of squares. Use independent kinematics to select S or −S. Φ uses descending eigenvalues. No absolute magnitude. Synthetic example.'],
  model:{fields:[rows(['n₁ n₂ n₃ s₁ s₂ s₃','n₁ n₂ n₃ s₁ s₂ s₃'],'1 1 0 1 -1 0\n1 0 1 1 0 -1\n0 1 1 0 1 -1\n1 1 1 5 -1 -4\n1 -1 1 5 1 -4',6,4)],
    valid:()=>true,calculate:faultSolution,
    outputs:[['应力比 Φ(S)','Ratio Φ(S)'],['反号解 Φ(−S)','Ratio Φ(−S)'],...components,['垂直分量均方根','Transverse RMS']],units:Array(9).fill('1'),
    formula:'b = (n × s)/|n × s|   ·   min Σ(b·S n)²   ·   tr S = 0, ‖S₆‖ = 1   ·   Φ = (S₂−S₃)/(S₁−S₃)',
    reason:['至少 4 组独立约束，法向与擦痕须非零且正交。请检查秩及解的唯一性。','Supply at least four independent constraints with nonzero perpendicular normals and striations. Check rank and uniqueness.']}
};

// Hess & Ague Eq. 3 for ONE independent endmember exchange. The logarithm
// is monotone, so minimize the centered absolute deviations via ADMM.
function absoluteFit(A,b) {
  const M=modes(A);
  if(!(M[0].d>1e-12*M[4].d)) return null;
  const scale=Math.sqrt(dot(b,b)/b.length)||1;
  const y=b.map(v=>v/scale),dual=y.map(()=>0),z=y.map(()=>0);
  for(let i=0;i<2500;i++) {
    const rhs=y.map((v,j)=>v+z[j]-dual[j]);
    const x=Array(5).fill(0);
    for(const {u,v,d} of M) {
      const t=dot(u,rhs)/d;
      for(let k=0;k<5;k++) x[k]+=v[k]*t;
    }
    let error=0;
    for(let j=0;j<y.length;j++) {
      const r=dot(A[j],x)-y[j],w=r+dual[j];
      const next=Math.sign(w)*Math.max(0,Math.abs(w)-.1);
      error=Math.max(error,Math.abs(next-z[j]),Math.abs(r-next));
      dual[j]+=r-next;
      z[j]=next;
    }
    if(error<1e-8) return x.map(v=>scale*v);
  }
  return null;
}
function coupled(data,T,V) {
  const A=[],b=[];
  for(const [ratio,x,y,z,a,c,d] of data) {
    if(!(ratio>0)) return NaN;
    A.push(project([x,y,z,2*a,2*c,2*d]));
    b.push(8.314462618*T*Math.log(ratio)/V); // J/cm³ = MPa
  }
  const mean=values=>values.reduce((s,v)=>s+v/values.length,0);
  const center=A[0].map((_,j)=>mean(A.map(row=>row[j]))),m=mean(b);
  const X=A.map(row=>row.map((v,j)=>v-center[j])),Y=b.map(v=>v-m);
  const fit=absoluteFit(X,Y);
  if(!fit) return NaN;
  const S=expand(fit),[high,,low]=principal(S);
  return [high-low,...S,V*mean(X.map((row,j)=>Math.abs(dot(row,fit)-Y[j])))];
}
const sample=[[.01,0,0,0,0,0],[0,.01,0,0,0,0],[0,0,.01,0,0,0],
  [.005,.005,0,.005,0,0],[0,.005,.005,0,.005,0],[.005,0,.005,0,0,.005],
  [.005,.005,0,-.005,0,0],[0,.005,.005,0,-.005,0],[.005,0,.005,0,0,-.005]]
  .map(row=>[Math.exp((row[0]-row[2])*100*100/(8.314462618*1000)).toFixed(10),...row].join(' ')).join('\n');
export const orientation={
  id:'orientation',family:'other',phases:['fs','cpx'],refs:['He24','H26'],
  name:['晶向与成分耦合 · 单组端元交换','Coupled orientation · one endmember exchange'],
  output:['偏应力张量','Deviatoric tensor'],stage:['限定反演','Restricted inversion'],
  note:['式（2）–（5）的单组独立交换特例。每行一个晶粒，输入活度比和已旋转至样品坐标的偏摩尔应变（无量纲，张量剪切项）。须自行按矿物热力学模型换算，勿直接输入摩尔分数或欧拉角。假定内平衡、同一温压、参考摩尔体积和均匀应力，忽略柔度的成分依赖。S 拉伸为正，静水压力不可辨。仅 6 行可恰定，建议增加不同取向并检验稳健性。示例模拟差应力 200 MPa。',
    'Single independent exchange in Eqs. 2–5. One grain per row. Supply an activity ratio and dimensionless partial molar strains rotated to sample axes, using tensor shears. Convert using mineral thermodynamics first. Raw mole fractions or Euler angles are insufficient. Assume internal equilibrium, uniform P, T, V₀ and stress, and composition-independent compliance. S is tension positive. Pressure is unresolved. Six rows are just determined. Test more orientations for robustness. Synthetic 200 MPa example.'],
  model:{fields:[rows(['aᵢ/aₖ η₁₁ η₂₂ η₃₃ η₁₂ η₂₃ η₁₃','aᵢ/aₖ η₁₁ η₂₂ η₃₃ η₁₂ η₂₃ η₁₃'],sample,7,6),
      {label:['温度 T','Temperature T'],unit:'K',example:1000},{label:['参考摩尔体积 V₀','Reference molar volume V₀'],unit:'cm³/mol',example:100}],
    outputs:[['差应力','Differential stress'],...components,['平均绝对化学势偏差','Mean absolute potential deviation']],units:[...Array(7).fill('MPa'),'J/mol'],
    formula:'u = RT ln(aᵢ/aₖ) − V₀ η:S   ·   min Σ|u−mean(u)|   ·   tr S = 0   ·   Δσ = max eig(S) − min eig(S)',
    valid:([,T,V])=>T>0&&V>0,calculate:coupled,
    reason:['需正活度比、正绝对温度和正摩尔体积。至少 6 行，须有 5 个独立偏应变约束且拟合收敛。','Require positive ratios, absolute temperature and molar volume, at least six rows, five independent deviatoric constraints and a converged fit.']}
};

function spread(data) {
  const [obs,...grid]=data;
  if(obs.length<3||data.some(row=>row[0]<0||row.slice(1).some(v=>v<0||v>1))) return NaN;
  let best=Infinity,lo,hi,ties=0;
  for(const [s,...ranges] of grid) {
    const cost=ranges.reduce((v,x,i)=>v+Math.log(Math.abs(x-obs[i+1])),0);
    if(cost<best) {best=cost;lo=hi=s;ties=1;}
    else if(cost===best) {lo=Math.min(lo,s);hi=Math.max(hi,s);ties++;}
  }
  return [lo,hi,ties,Number(best===-Infinity)];
}
export const chemistry={
  id:'chemistry',family:'other',phases:['fs','cpx'],refs:['He24','H26'],
  name:['成分离散度 · 正演候选比较','Decoupled orientation · candidate grid'],
  output:['候选差应力','Candidate differential stress'],stage:['限定反演','Restricted inversion'],
  note:['按式（6）比较候选。首行填 0 和实测各端元摩尔分数极差，后续每行填候选差应力（MPa）和同序模拟极差。自行提供同一热力学模型、粒数及随机取向下的平衡正演结果。请检查环带、重平衡和网格边界。仅列最优候选的最小及最大值，不代表置信区间。示例为模拟数据。',
    'Eq. 6 grid comparison. First row starts with 0 followed by measured mole-fraction ranges. Remaining rows give stress (MPa) and simulated ranges in matching order. Supply equilibrium simulations with consistent thermodynamics, grain count and random orientations. Check zoning, equilibration and grid edges. Extrema of best candidates are not confidence bounds. Synthetic example.'],
  model:{fields:[rows(['Δσ, ΔX₁, ΔX₂, …','Δσ, ΔX₁, ΔX₂, …'],'0 .041 .029 .015\n100 .018 .012 .009\n200 .039 .027 .016\n300 .058 .042 .023',null,3)],
    formula:'ΔX = max X − min X   ·   min L = Σ ln |ΔXᵢ(obs) − ΔXᵢ(sim)|',
    outputs:[['最优最小值','Minimum best candidate'],['最优最大值','Maximum best candidate'],['并列数','Tied candidates'],['零差项（1 为有）','Zero mismatch present (1 = yes)']],units:['MPa','MPa','1','1'],
    valid:([data])=>data[0][0]===0,calculate:spread,
    warn:([data],[lo,hi,n,zero])=>zero?['存在 ln(0)，目标函数奇异。所有含零差项的候选并列，勿据此判定唯一解。','Singular ln(0). All exact component matches tie. Avoid claiming a unique solution.']:
      n>1||!data.slice(1).some(r=>r[0]<lo)||!data.slice(1).some(r=>r[0]>hi)?['存在并列或边界最优值，请加密或扩大网格。','Tie or boundary optimum. Refine or extend the grid.']:null,
    reason:['首列为 0 和至少两个非负应力值，其后至少两列极差（0–1）。','Start with 0 and at least two nonnegative candidate stresses. Include at least two range columns in [0,1].']}
};
