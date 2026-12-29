// AIMER. Stress in MPa, grain diameter in μm, temperature in K and pressure in GPa.
// A is specific to this unit convention. E in kJ/mol, V in cm³/mol.
export const laws = [
  {id: 'diffusion', A: 10**7.6, n: 1, p: 3, E: 375, V: 6},
  {id: 'gbs', A: 10**4.8, n: 2.9, p: .7, E: 445, V: 15},
  {id: 'dislocation', A: 1.1e5, n: 3.5, p: 0, E: 530, V: 15},
];

// Rutter & Brodie (2004), JSG 26, 2011–2023 and 259–270.
// Water fugacity (MPa) enters only the intracrystalline term.
const quartz = [
  {id:'gss', A:10**(-.4), n:1, p:2, E:220},
  {id:'intracrystalline', A:10**(-4.93), n:2.97, p:0, E:242, r:1}
];
// Rybacki & Dresen (2000), Table 2. Fixed confining pressure, no P·V term.
const anorthite = {
  dry: [
    {id:'diffusion', A:10**12.1, n:1, p:3, E:467},
    {id:'dislocation', A:10**12.7, n:3, p:0, E:648}
  ],
  wet: [
    {id:'diffusion', A:10**1.7, n:1, p:3, E:170},
    {id:'dislocation', A:10**2.6, n:3, p:0, E:356}
  ]
};

// Bystricky & Mackwell (2001), eq. 5. Both terms are for hot-pressed Cpx.
const clinopyroxene = [
  {id:'diffusion', A:10**15.1, n:1, p:3, E:560},
  {id:'dislocation', A:10**10.8, n:4.7, p:0, E:760}
];

export const mapDefaults = {
  olivine: {T:1223, P:1.5, d:200, stress:10},
  quartz: {T:1323, f:300, d:5, stress:10},
  plagioclase: {T:1323, water:'dry', d:3, stress:100},
  clinopyroxene: {T:1473, d:8, stress:100},
  bridgmanite: {T:1900, n:3, d:3000, stress:.1}
};

export function stressDomain(mineral) {
  if (mineral==='bridgmanite') return {minLogStress:-3, maxLogStress:3};
  return {minLogStress:-1, maxLogStress:mineral==='olivine'?2:3};
}

export function creep({mineral='olivine', T, P, f=300, water='dry', n=3}) {
  if (mineral==='bridgmanite') return bridgmanite(T,n);
  const set = {olivine:laws, quartz, clinopyroxene, plagioclase:anorthite[water]}[mineral];
  if (!set || !(T>0) || (mineral==='quartz' && !(f>0)) ||
      (mineral==='olivine' && !(P>=0))) throw RangeError('Invalid creep conditions');
  const pressure = mineral==='olivine' ? P : mineral==='clinopyroxene' ? null : .3;
  const {minLogStress,maxLogStress} = stressDomain(mineral);
  const maxContour = mineral==='olivine' ? -9 : -3;
  // Each log strain rate is an affine plane over log10(d), log10(stress).
  const planes = set.map(({A, E, V=0, n, p, r=0}) => {
    const k = Math.log10(A * f**r) - (E + (pressure??0) * V) * 1000 / (8.314 * T * Math.LN10);
    return ([x, y]) => k + n * y - p * x;
  });
  function at(d, stress) {
    const point = [Math.log10(d), Math.log10(stress)];
    const rates = planes.map(f => 10 ** f(point));
    return {rates, total: rates.reduce((a,b) => a+b), dominant: rates.indexOf(Math.max(...rates))};
  }
  // Clip the viewing rectangle to where this mechanism is faster than every other mechanism.
  const regions = planes.map((f, i) => {
    let polygon = [[0,minLogStress], [4,minLogStress], [4,maxLogStress], [0,maxLogStress]];
    for (const g of planes) {
      if (f !== g) polygon = clip(polygon, point => f(point)-g(point));
    }
    const contours = [];
    for (let level = -18; level <= maxContour; level++) {
      const hits = crossings(polygon, point => f(point)-level);
      if (hits.length === 2) contours.push({level, hits});
    }
    return {polygon, contours, id: set[i].id};
  });
  return {at, regions, laws:set, pressure, minLogStress, maxLogStress, maxContour};
}

// Tsujino et al. (2022), eqs. 1–2, D111 fits in Table S2. The diffusion
// coefficients are for this P–T slice only. Ω approximated using the SLB 2011
// MgSiO3 molar volume at 25 GPa and 1900 K (BurnMan 3.2.0).
function bridgmanite(T,n) {
  if (T!==1900 || ![3,3.5].includes(n)) throw RangeError('Bridgmanite calibration');
  const {minLogStress:lo,maxLogStress:hi}=stressDomain('bridgmanite');
  const [logA,H]=n===3 ? [7.1,385] : [8.5,432];
  const rt=8.314*T;
  // Rates at 1 MPa. Equations 1 and 2 use GPa and Pa respectively.
  const dis=10**(logA-3*n)*Math.exp(-1000*H/rt);
  const diff=d=>{
    const m=d*1e-6;
    return 42e6*2.3306843112737527e-5/(rt*m*m)*(1.6e-19+Math.PI*2e-25/m);
  };
  function at(d,stress) {
    const a=diff(d)*stress, b=dis*stress**n;
    return {rates:[a,b],total:a+b,dominant:a>=b?0:1};
  }
  // Lattice and grain-boundary terms add. The equal-rate curve is not a line.
  const boundary=x=>Math.log10(diff(10**x)/dis)/(n-1);
  const points=(start,end,fn)=>Array.from({length:161},(_,i)=>{
    const x=start+(end-start)*i/160;
    return [x,fn(x)];
  });
  const curve=points(0,4,boundary);
  const diffusion={id:'diffusion',polygon:[[0,lo],[4,lo],...curve.slice().reverse()],contours:[]};
  const dislocation={id:'dislocation',polygon:[...curve,[4,hi],[0,hi]],contours:[]};
  // Find where each isorate meets the boundary. Stop at the plot edges.
  function crossing(fn,value) {
    let a=0,b=4;
    if (value<=fn(a)) return a;
    if (value>=fn(b)) return b;
    for(let i=0;i<50;i++) {
      const mid=(a+b)/2;
      if(fn(mid)<value) a=mid; else b=mid;
    }
    return (a+b)/2;
  }
  for(let level=-20;level<=-4;level+=2){
    const y=(level-Math.log10(dis))/n;
    const line=x=>level-Math.log10(diff(10**x));
    const left=crossing(line,lo), right=crossing(line,Math.min(y,hi));
    if (right>left) diffusion.contours.push({level,hits:points(left,right,line)});
    if (y>=lo && y<=hi && right<4) dislocation.contours.push({level,hits:[[right,y],[4,y]]});
  }
  const regions=[diffusion,dislocation];
  return {at,regions,laws:regions.map(({id})=>({id})),pressure:25,minLogStress:lo,maxLogStress:hi,logA,H};
}

function intersect(a, b, va, vb) {
  return a.map((x,i) => x + va/(va-vb) * (b[i]-x));
}

function clip(points, side, edgesOnly = false) {
  const result = [];
  points.forEach((a,i) => {
    const b = points[(i+1)%points.length];
    const va = side(a), vb = side(b);
    if (!edgesOnly && va >= 0) result.push(a);
    if ((va >= 0) !== (vb >= 0)) result.push(intersect(a,b,va,vb));
  });
  return result;
}
function crossings(points, side) {
  return clip(points, side, true);
}

// Read only two numeric columns. Accept common header variants, including the
// original GrainSize,Stress,Location format. Reject ambiguous units and bad rows.
export function readSamples(text, kind, mineral='olivine') {
  const lines = text.replace(/^\uFEFF/, '').split(/\r\n?|\n/);
  const map = kind === 'map';
  const {minLogStress,maxLogStress}=stressDomain(mineral);
  let columns;
  const samples = [];
  for (let i = 0; i < lines.length; i++) {
    const row = lines[i].trim();
    if (!row) continue;
    const parts = row.split(/[,;\t，]/.test(row) ? /[,;\t，]/ : /\s+/).map(s => s.trim().replace(/^"(.*)"$/, '$1'));
    if (!columns) {
      columns = [0, 1];
      if (parts.some(s => /[a-df-zμµ\u4e00-\u9fff]/i.test(s)) && !parts.slice(0,2).every(s => Number.isFinite(Number(s)))) {
        const names = parts.map(s => s.toLowerCase().replace(/[ ()_\[\]]/g,'').replace(/[μµ]/g,'u'));
        columns = [
          names.findIndex(s => /^(grainsize|diameter|size|d|粒径|粒度)(um)?$/.test(s)),
          names.findIndex(s => (map ? /^(stress|differentialstress|sigma|差应力|应力)(mpa)?$/ : /^(angle|orientation|azimuth|角度|取向)(deg|°|度)?$/).test(s))
        ];
        if (columns.includes(-1)) throw Error('header');
        continue;
      }
      if (parts.length !== 2) throw Error('header');
    }
    const pair = columns.map(c => {
      const token = parts[c] || '';
      return /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(token) ? Number(token) : NaN;
    });
    const [d,b] = pair;
    if (!pair.every(Number.isFinite) || (map ? d<1 || d>10000 || b<10**minLogStress || b>10**maxLogStress : d<.001 || d>1e6 || b<0 || b>180)) {
      throw Error(String(i+1));
    }
    samples.push(pair);
    if (samples.length > (map ? 5000 : 100000)) throw Error('many');
  }
  if (!samples.length) throw Error('empty');
  return samples;
}

export function fabric(rows, bins, sector) {
  const sizes = rows.map(([d]) => d).sort((a,b) => a-b);
  const min = sizes[0], max = sizes.at(-1);
  const lo = Math.max(0, min - (min === max ? min/2 : 0));
  const hi = max + (min === max ? max/2 : 0);
  const widths = Array(bins).fill(0);
  const angles = Array(180/sector).fill(0);
  let x = 0, y = 0, sum = 0;
  for (const [d,a] of rows) {
    widths[Math.min(bins-1,Math.floor((d-lo)/(hi-lo)*bins))]++;
    angles[Math.floor((a%180)/sector)]++;
    x += Math.cos(a * Math.PI / 90);
    y += Math.sin(a * Math.PI / 90);
    sum += d;
  }
  const n = rows.length;
  const R = Math.hypot(x,y)/n;
  return {
    widths, angles, lo, hi, mean: sum/n, median: (sizes[(n-1)>>1]+sizes[n>>1])/2,
    R: Math.min(1, R), direction: R < 1e-10 ? null : (Math.atan2(y,x)*90/Math.PI+180)%180,
  };
}

// Area-preserving plane strain. Shortening is a positive percentage along y.
// F = simple shear × coaxial pure shear. B = F Fᵀ has eigenvalues λ².
export function strain(gamma, shortening) {
  const b = 1-shortening/100;
  const a = 1/b, h = gamma*b;
  const xx = a*a + h*h, xy = h*b, yy = b*b;
  const ratio = (xx+yy+Math.hypot(xx-yy,2*xy))/2;
  const angle = ratio === 1 ? null : Math.atan2(2*xy,xx-yy)*90/Math.PI;
  return {a,b,h,ratio,major: Math.sqrt(ratio),minor: 1/Math.sqrt(ratio),angle};
}
