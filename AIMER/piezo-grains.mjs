// Local preprocessing for pre-screened EBSD grain tables (one grain per row).
const cross={
  guide:['每行依次填 GOS (°)、等效圆直径 (µm)、是否触边（1 是，0 否）。先清理错误索引、道芬双晶和少于 4 个索引像素的颗粒。按图 2a 取累计颗粒数曲线距首尾连线最远的拐点。仅用 GOS 严格小于阈值的非触边颗粒计算均方根。请核对拐点及分辨率。',
    'One row per grain with GOS (°), equivalent diameter (µm), border flag (1 yes, 0 no). First clean misindexing, Dauphiné twins and grains with <4 indexed pixels. Use the greatest distance from the cumulative endpoints in Fig. 2a. RMS uses interior grains strictly below the GOS threshold. Check the knee and resolution.'],
  example:'0.1 12 0\n0.2 16 0\n0.3 11 1\n0.4 20 0\n2.5 36 0\n5 48 0',
  compute(rows) {
    if(rows.length<3||rows.some(([g,d,b,...rest])=>!(g>=0&&d>0&&[0,1].includes(b))||rest.length)) return null;
    rows.sort((a,b)=>a[0]-b[0]);
    // Coalesce equal values at the right edge of each CDF step.
    const points=rows.map(([g],i)=>[g,i+1]).filter(([g],i)=>rows[i+1]?.[0]!==g);
    const [x,y]=points[0],[u,v]=points.at(-1);
    let knee,max=0,tie=false;
    for(const [g,n] of points) {
      const distance=Math.abs((u-x)*(n-y)-(g-x)*(v-y));
      if(distance>max+1e-12) {max=distance;knee=g;tie=false;}
      else if(Math.abs(distance-max)<=1e-12) tie=true;
    }
    if(!knee||tie) return null;
    const grains=rows.filter(([g,,b])=>g<knee&&!b);
    return {knee,n:grains.length,value:Math.sqrt(grains.reduce((s,[,d])=>s+d*d,0)/grains.length)};
  }
};
const prep=['预先剔除触边、少于 4 像素及索引率低于 50% 的颗粒，平滑 5 次。自动剔除等效圆直径小于 2 µm 的颗粒。',
  'First exclude border grains, grains with <4 pixels or <50% indexed pixels, and smooth five times. Diameters below 2 µm are removed automatically.'];
const perimeter={
  guide:['每行填周长 P (µm) 和面积 A (µm²)。'+prep[0],'Enter perimeter P (µm) and area A (µm²) per row. '+prep[1]],
  example:'28 50\n44 120\n50 170',
  compute(rows) {
    if(rows.some(row=>row.length!==2||row.some(v=>v<=0))) return null;
    const grains=rows.filter(([,area])=>area>=Math.PI);
    return {n:grains.length,value:grains.reduce((s,[p,a])=>s+p/a,0)/grains.length};
  }
};
const harmonic={
  guide:['每行填一个等效圆直径 (µm)。'+prep[0],'Enter one equivalent diameter (µm) per row. '+prep[1]],
  example:'6\n10\n12\n14',
  compute(rows) {
    if(rows.some(row=>row.length!==1||row[0]<=0)) return null;
    const grains=rows.filter(([d])=>d>=2);
    return {n:grains.length,value:grains.length/grains.reduce((s,[d])=>s+1/d,0)};
  }
};
// Fig. 6f. Fit an intercept and slope to individual binary observations.
// With complete or quasi-complete separation no finite threshold is reported.
const boudinage={
  index:1,
  guide:['每行填断裂前长宽比和是否布丁化（1 是，0 否）。用末次断裂前复原晶粒和未断裂晶粒，逐粒拟合逻辑回归。需要两组有重叠、概率随长宽比增加且 50% 阈值落在观测范围内。',
    'Enter aspect ratio and boudinage flag (1 yes, 0 no) per grain. Use restored grains immediately before the final event and intact grains. Requires overlap, a positive logistic slope and an observed range spanning the 50% threshold.'],
  example:'2 0\n3 0\n4 1\n4 0\n6 0\n6 1\n7 1\n8 1',
  compute(rows) {
    let lower=Infinity,upper=0,minBroken=Infinity,maxIntact=0;
    for(const row of rows) {
      const [r,y]=row;
      if(row.length!==2||!(r>0)||![0,1].includes(y)) return null;
      lower=Math.min(r,lower);
      upper=Math.max(r,upper);
      if(y) minBroken=Math.min(r,minBroken);
      else maxIntact=Math.max(r,maxIntact);
    }
    if(minBroken>=maxIntact) return null;
    const mid=(lower+upper)/2,span=upper-lower;
    let a=0,b=0;
    for(let k=0;k<60;k++) {
      let g=0,h=0,A=0,B=0,C=0;
      for(const [r,y] of rows) {
        const x=(r-mid)/span,p=1/(1+Math.exp(-a-b*x)),w=p*(1-p);
        g+=y-p;h+=x*(y-p);
        A+=w;B+=w*x;C+=w*x*x;
      }
      const det=A*C-B*B;
      if(!(det>0)) return null;
      const da=(C*g-B*h)/det,db=(A*h-B*g)/det;
      a+=da;b+=db;
      if(Math.hypot(da,db)<1e-9) {
        const value=mid-span*a/b;
        return b>1e-9&&value>=lower&&value<=upper?{value,n:rows.length}:null;
      }
    }
    return null;
  }
};
// Goddard et al. §§2.2–2.3. Count each 2D intercept exactly once.
const intercepts={
  heading:['从逐条截距计算','Calculate from individual intercepts'],
  guide:['每行一个二维截距（µm）。沿等间距测线记录相邻两处取向差超过 1° 的边界之间的距离，含晶界。请检查步长、测线数量及图幅的代表性。使用算术平均，不乘三维校正系数。',
    'One 2D intercept per line (µm). Use evenly spaced transects. Measure between successive boundaries of misorientation >1°, including grain boundaries. Check step size, number of lines and map coverage. Arithmetic mean without stereological scaling.'],
  example:'2\n4\n9',
  compute(rows) {
    if(rows.some(row=>row.length!==1||row[0]<=0)) return null;
    return {n:rows.length,value:rows.reduce((sum,[length])=>sum+length,0)/rows.length};
  }
};
// MK26 §3.4 takes uncorrected 2D measurements in the paste panel.
function torsionList(kind,angle,factor) {
  return {
    guide:['每行一个未经校正的'+kind[0]+'（µm），EBSD 阈值 '+angle+'°。自动将算术平均值乘 '+(angle===10&&factor!==1.5?'4/π':'1.5')+'。已校正的均值请直接填入单值框。',
      'One raw '+kind[1]+' in µm per line, EBSD threshold '+angle+'°. The arithmetic mean is multiplied by '+(factor===1.5?'1.5':'4/π')+'. Use the single input for corrected means.'],
    example:'4\n5\n6',
    compute(rows) {
      const r=intercepts.compute(rows);
      return r&&{...r,value:r.value*factor};
    }
  };
}
const meanCircle={
  guide:['每行一个已筛选的再结晶颗粒二维等效圆直径（μm），按颗数算术平均，不作三维校正。',
    'Enter one preselected 2D recrystallized grain ECD (µm) per row. Number mean without 3D scaling.'],
  example:'5\n7\n9',
  compute:intercepts.compute
};
export const grainTables={
  'ol-torsion':torsionList(['等效圆直径','equivalent circle diameter'],10,4/Math.PI),
  'ol-torsion-li':torsionList(['线截距','intercept'],10,1.5),
  'sg-torsion-li':torsionList(['亚颗粒截距','subgrain intercept'],1,1.5),
  'calcite-peak':meanCircle,'calcite-torsion':meanCircle,
  'sg-quartz':intercepts,'sg-fo90':intercepts,'sg-fo50':intercepts,'sg-custom':intercepts,
  'boudin-strength':boudinage,'qz-slide':cross,'qz-fixed':cross,'perimeter-02':perimeter,'perimeter-1':perimeter,
  'qz-harmonic':harmonic,'qz-harmonic-1':harmonic};
export function grainStatistic(id,text) {
  if(!text.trim()) return null;
  const rows=text.trim().split(/\r?\n/).filter(x=>x.trim()).map(s=>s.trim().split(/\s*[,，;；]\s*|\s+/).map(v=>v===''?NaN:Number(v)));
  if(rows.some(r=>!r.every(Number.isFinite))) return null;
  const result=grainTables[id].compute(rows);
  return result?.n&&Number.isFinite(result.value)&&result.value>0?result:null;
}
