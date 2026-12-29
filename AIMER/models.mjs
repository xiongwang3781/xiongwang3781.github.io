// AIMER. Stress in MPa, grain diameter in μm, temperature in K and pressure in GPa.
// A is specific to this unit convention. E in kJ/mol, V in cm³/mol.
export const laws = [
  {id: 'diffusion', A: 10**7.6, n: 1, p: 3, E: 375, V: 6},
  {id: 'gbs', A: 10**4.8, n: 2.9, p: .7, E: 445, V: 15},
  {id: 'dislocation', A: 1.1e5, n: 3.5, p: 0, E: 530, V: 15},
];

export function creep({T, P}) {
  // Each log strain rate is an affine plane over log10(d), log10(stress).
  const planes = laws.map(({A, E, V, n, p}) => {
    const k = Math.log10(A) - (E + P * V) * 1000 / (8.314 * T * Math.LN10);
    return ([x, y]) => k + n * y - p * x;
  });
  function at(d, stress) {
    const point = [Math.log10(d), Math.log10(stress)];
    const rates = planes.map(f => 10 ** f(point));
    return {rates, total: rates.reduce((a,b) => a+b), dominant: rates.indexOf(Math.max(...rates))};
  }
  // Clip the viewing rectangle to where this mechanism is faster than both others.
  const regions = planes.map((f, i) => {
    let polygon = [[0,-1], [4,-1], [4,2], [0,2]];
    for (const g of planes) {
      if (f !== g) polygon = clip(polygon, point => f(point)-g(point));
    }
    const contours = [];
    for (let level = -18; level <= -9; level++) {
      const hits = crossings(polygon, point => f(point)-level);
      if (hits.length === 2) contours.push({level, hits});
    }
    return {polygon, contours, id: laws[i].id};
  });
  return {at, regions};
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
export function readSamples(text, kind) {
  const lines = text.replace(/^\uFEFF/, '').split(/\r\n?|\n/);
  const map = kind === 'map';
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
    if (!pair.every(Number.isFinite) || (map ? d<1 || d>10000 || b<.1 || b>100 : d<.001 || d>1e6 || b<0 || b>180)) {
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
