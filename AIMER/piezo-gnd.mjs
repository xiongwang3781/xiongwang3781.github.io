// Wallis et al. (2016, 2019). Columns of the six observable Nye components.
// b in nm, l a unit vector, Q maps right-handed crystal coordinates into the sample.
const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const axes=[[1,0,0],[0,1,0],[0,0,1]];
function rotation(text) {
  if(typeof text!=='string') return null;
  const a=text.trim().split(/[\s,，;；]+/).map(Number);
  if(a.length!==9||!a.every(Number.isFinite)) return null;
  const rows=[a.slice(0,3),a.slice(3,6),a.slice(6)];
  const [x,y,z]=rows;
  const cross=[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]];
  return rows.every((v,i)=>rows.every((u,j)=>Math.abs(dot(v,u)-Number(i===j))<1e-5))&&dot(cross,z)>0?rows:null;
}

function systems(quartz,Q,a,c) {
  const rotate=v=>Q.map(r=>dot(r,v));
  function column(b,l,size) {
    const [x,y,z]=rotate(b),[u,v,w]=rotate(l);
    return [x*v,x*w,y*u,y*w,z*w,x*u-y*v].map(n=>n*size);
  }
  const [x,y,z]=axes;
  if(!quartz) return [column(x,z,a),column(x,y,a),column(z,y,c),column(z,x,c),column(x,x,a),column(z,z,c)];
  // x || a1, z || c. Edge lines on {r/z} are perpendicular to <a> in each rhomb.
  const basal=[x,[-.5,Math.sqrt(3)/2,0],[-.5,-Math.sqrt(3)/2,0]];
  const perpendicular=([x,y])=>[-y,x,0];
  const k=Math.sqrt(3)*a/(2*c);
  return [
    ...basal.map(u=>column(u,perpendicular(u),a)),
    ...basal.flatMap(u=>[-k,k].map(s=>column(u,perpendicular(u).map((v,i)=>(s*v+z[i])/Math.hypot(1,s)),a))),
    ...basal.map(u=>column(u,z,a)),...basal.map(u=>column(z,u,c)),
    ...basal.map(u=>column(u,u,a)),column(z,z,c)
  ];
}

// Eq. 4 curvature basis, including the trace correction on both diagonal terms.
const curvature=([a12,a13,a21,a23,a33,delta])=>[(delta-a33)/2,a12,a13,a21,(-delta-a33)/2,a23];

// One-sided Jacobi SVD for the 6 x 6 pinv6 problem. Drop unobservable modes.
function pinv6(A,b) {
  const U=A.map(curvature),target=curvature(b);
  const V=A.map((_,i)=>A.map((_,j)=>Number(i===j)));
  for(let pass=0;pass<50;pass++) {
    let done=true;
    for(let i=0;i<5;i++) for(let j=i+1;j<6;j++) {
      const p=dot(U[i],U[i]),q=dot(U[j],U[j]),r=dot(U[i],U[j]);
      if(Math.abs(r)<=1e-14*Math.sqrt(p*q)) continue;
      const tau=(q-p)/(2*r);
      const t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau));
      const c=1/Math.hypot(1,t),s=t*c;
      for(const M of [U,V]) for(let k=0;k<6;k++) {
        const x=M[i][k],y=M[j][k];
        M[i][k]=c*x-s*y;
        M[j][k]=s*x+c*y;
      }
      done=false;
    }
    if(done) break;
  }
  const d=U.map(v=>dot(v,v)),cutoff=Math.max(...d)*1e-20;
  const coeff=U.map((v,i)=>d[i]>cutoff?dot(v,target)/d[i]:0);
  return V.map((_,i)=>V.reduce((s,v,j)=>s+v[i]*coeff[j],0));
}

// Splitting each signed density into two nonnegative parts gives a linear program.
// An optimum exists on a basis of six distinct columns. Check C(19,6) such bases.
function weightedL1(A,b,nu) {
  let best=Infinity,solution=null;
  const choice=[],M=b.map(()=>new Float64Array(7)),x=new Float64Array(6);
  function solve() {
    for(let i=0;i<6;i++) {
      for(let j=0;j<6;j++) M[i][j]=A[choice[j]][i];
      M[i][6]=b[i];
    }
    for(let i=0;i<6;i++) {
      let p=i;
      for(let j=i+1;j<6;j++) if(Math.abs(M[j][i])>Math.abs(M[p][i])) p=j;
      if(Math.abs(M[p][i])<1e-11) return;
      [M[i],M[p]]=[M[p],M[i]];
      for(let j=i+1;j<6;j++) {
        const f=M[j][i]/M[i][i];
        for(let k=i+1;k<7;k++) M[j][k]-=f*M[i][k];
      }
    }
    let cost=0;
    for(let i=5;i>=0;i--) {
      let y=M[i][6];
      for(let j=i+1;j<6;j++) y-=M[i][j]*x[j];
      x[i]=y/M[i][i];
      cost+=Math.abs(x[i])/(choice[i]<15?1-nu:1);
    }
    if(cost<best) {
      best=cost;
      solution=A.map(()=>0);
      choice.forEach((j,i)=>solution[j]=x[i]);
    }
  }
  function visit(start) {
    if(choice.length===6) return solve();
    for(let j=start;j<=A.length-6+choice.length;j++) {
      choice.push(j);
      visit(j+1);
      choice.pop();
    }
  }
  visit(0);
  return solution;
}

function invert(quartz,Q,a,c,obs,nu) {
  const A=systems(quartz,Q,a,c);
  const rho=quartz?weightedL1(A,obs,nu):pinv6(A,obs);
  if(!rho) return NaN;
  const err=obs.map((v,j)=>A.reduce((s,col,i)=>s+col[j]*rho[i],-v));
  const relative=Math.hypot(...err)/(Math.hypot(...obs)||1);
  if(quartz&&relative>1e-7) return NaN;
  const sum=values=>values.reduce((s,x)=>s+Math.abs(x)*1e9,0);
  let start=0;
  const groups=(quartz?[3,6,3,3,3,1]:[1,1,1,1,1,1]).map(n=>{
    const density=sum(rho.slice(start,start+n));
    start+=n;
    return density;
  });
  return [sum(rho),...groups,100*relative];
}

export const gndModels=[false,true].map(quartz=>{
  const families=quartz?['(c) ⟨a⟩','{r/z} ⟨a⟩','{m} ⟨a⟩','{m} [c]','⟨a⟩','[c]']:
    ['(010)[100]','(001)[100]','(100)[001]','(010)[001]','[100]','[001]'];
  const a=quartz ? .491 : .475,c=quartz ? .54 : .598;
  const method=quartz?['石英 19 种位错，按文中刃螺能量比最小化加权 L1 范数。分组结果可能不唯一。',
    '19 quartz dislocation types. Weighted L1 uses the paper’s edge/screw energy ratio. Family estimates may be nonunique.']:
    ['橄榄石 6 种位错，按式（4）曲率基底取最小范数最小二乘解。部分取向难以分辨各类位错，须检查残差。',
      'Six olivine types. Minimum-norm least squares in the Eq. 4 curvature basis. Some orientations resolve dislocation types poorly. Check the residual.'];
  const total=['GND 密度估计','Estimated GND density'];
  return {
    id:quartz?'gnd-qz':'gnd-ol',family:'density',phases:[quartz?'qz':'ol'],refs:quartz?['Wa19','Wa16']:['Wa16','Wa17'],
    stage:['密度反演','Density inversion'],output:total,
    name:quartz?['HR-EBSD · 石英 GND（L1）','HR-EBSD · quartz GND (L1)']:['HR-EBSD · 橄榄石 GND（pinv6）','HR-EBSD · olivine GND (pinv6)'],
    note:[method[0]+' 输入样品系 Nye 张量的六个观测量，3 轴为表面法向。Q 逐行输入，晶体正交系 x ∥ a（石英 a₁）、z ∥ c。示例为合成数据，晶格参数可改。残差按六个观测量的相对二范数计算。步长与噪声影响密度，仅约束可分辨 GND，不能直接换算绝对古应力。',
      method[1]+' Supply six sample-frame Nye observables with axis 3 normal to the surface. Enter Q by rows, crystal x ∥ a (a₁ for quartz) and z ∥ c. Synthetic example, editable lattice parameters. Relative L2 residual over the six observables. Step size and noise affect resolved GNDs. No direct conversion to absolute paleostress.'],
    model:{
      fields:[{label:['取向矩阵 Q（晶体 → 样品）','Rotation Q (crystal → sample)'],unit:'',example:'1 0 0\n0 1 0\n0 0 1',parse:rotation,matrix:true,rows:3},
        {label:['晶格参数 a','Lattice a'],unit:'nm',example:a},{label:['晶格参数 c','Lattice c'],unit:'nm',example:c},
        ...['α₁₂','α₁₃','α₂₁','α₂₃','α₃₃','α₁₁ − α₂₂'].map((s,i)=>({label:[s,s],unit:'m⁻¹',example:[0,1000*a,0,0,1000*c,0][i]})),
        ...(quartz?[{label:['泊松比 ν','Poisson ratio ν'],unit:'',example:.1}]:[])],
      outputs:[total,...families.map((s,i)=>[s+(i<4?' 刃型':' 螺型'),s+(i<4?' edge':' screw')]),['相对残差','Relative residual']],
      units:[...Array(7).fill('m⁻²'),'%'],
      formula:'α = Σ ρₛ (Q bₛ) ⊗ (Q lₛ)   ·   ρGND = Σ |ρₛ|\n'+
        (quartz?'min Σ wₛ |ρₛ|   ·   wedge = 1/(1−ν), wscrew = 1':'ρ = A⁺ Λ   ·   Λ = (½(α₁₁−α₂₂−α₃₃), α₁₂, α₁₃, α₂₁, −½(α₁₁−α₂₂+α₃₃), α₂₃)'),
      valid:v=>v[1]>0&&v[2]>0&&(!quartz||(v[9]>=0&&v[9]<.5)),
      reason:['Q 须为右手正交矩阵。检查 6 个观测量、正晶格参数及泊松比（若有，0 ≤ ν < 0.5）。','Use a right-handed orthonormal Q, six observables, positive lattice constants and 0 ≤ ν < 0.5 if applicable.'],
      calculate:(Q,a,c,...v)=>invert(quartz,Q,a,c,v.slice(0,6),v[6]),
      warn:(_,out)=>out[7]>1e-5?['观测量不能由所选位错系完全解释，请检查残差、坐标系及噪声。','The selected systems cannot reproduce all observations. Check residual, axes and noise.']:null
    }
  };
});
