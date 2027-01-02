import {blueschist,ddRuns,tempX,xTemp} from './crust.mjs?v=crust1';
// AIMER. Stress in MPa, grain diameter in μm, temperature in K and pressure in GPa.
// A is specific to this unit convention. E in kJ/mol, V in cm³/mol.
// Warren & Hansen (2023), Table 1. HZK11 diffusion paired with dry GBS.
export const laws = [
  {id: 'diffusion', A: 10**7.6, n: 1, p: 3, E: 375, V: 6},
  {id: 'gbs', A: 10**4.8, n: 2.9, p: .7, E: 445, V: 15},
  {id: 'dislocation', A: 1.1e5, n: 3.5, p: 0, E: 530, V: 15},
];

// Both tables use C_OH in H per 10^6 Si. WH23 updates the FTIR calibration
// (Eq. 5) and the diffusion activation volume. Keep the two fits separate.
export const wetOlivine = {
  WH23: [
    {id:'diffusion', A:2.9e5, n:1, p:3, r:1, E:335, V:1.9},
    {id:'dislocation', A:20, n:3.5, p:0, r:1.2, E:480, V:11}
  ],
  HK03: [
    {id:'diffusion', A:1e6, n:1, p:3, r:1, E:335, V:4},
    {id:'dislocation', A:90, n:3.5, p:0, r:1.2, E:480, V:11}
  ]
};

// Rutter & Brodie (2004), JSG 26, 2011–2023 and 259–270.
// Water fugacity (MPa) enters only the intracrystalline term.
export const quartz = [
  {id:'gss', A:10**(-.4), n:1, p:2, E:220},
  {id:'intracrystalline', A:10**(-4.93), n:2.97, p:0, E:242, r:1}
];
// Hirth et al. (2001). The strength profile fixes water fugacity at 100 MPa.
export const strengthQuartz = {A:10**-11.2,n:4,p:0,r:1,E:135};
// Rybacki & Dresen (2000), Table 2. Fixed confining pressure, no P·V term.
export const anorthite = {
  dry: [
    {id:'diffusion', A:10**12.1, n:1, p:3, E:467},
    {id:'dislocation', A:10**12.7, n:3, p:0, E:648}
  ],
  wet: [
    {id:'diffusion', A:10**1.7, n:1, p:3, E:170},
    {id:'dislocation', A:10**2.6, n:3, p:0, E:356}
  ]
};

// Rybacki & Dresen (2004), Table 1. Synthetic An60 with 0.3 wt% H₂O.
// Water is implicit in the prefactors. No independent pressure term.
export const wetAn60 = [
  {id:'diffusion', A:10**1.1, n:1, p:3, E:153},
  {id:'dislocation', A:10**(-1.5), n:3, p:0, E:235}
];

// Dimanov & Dresen (2005) pure diopside, as compiled by Bürgmann & Dresen
// (2008), supplementary Table 1. The d^-3 term is a reconstruction.
export const diopside = {
  diopside:[
    {id:'diffusion', A:10**14, n:1, p:3, E:528},
    {id:'dislocation', A:10**5.3, n:5.5, p:0, E:691}
  ],
  'wet-diopside':[
    {id:'diffusion', A:10**8.1, n:1, p:3, E:337},
    {id:'dislocation', A:10**.8, n:5.5, p:0, E:534}
  ]
};

// Bystricky & Mackwell (2001), eq. 5. Both terms are for hot-pressed Cpx.
export const clinopyroxene = [
  {id:'diffusion', A:10**15.1, n:1, p:3, E:560},
  {id:'dislocation', A:10**10.8, n:4.7, p:0, E:760}
];

// Water-saturated Sleaford Bay Cpx. Bürgmann & Dresen (2008), supplemental
// Table 1, MPa/μm convention for Hier-Majumder et al. (2005) and Chen et al. (2006).
export const wetCpx = [
  {id:'diffusion', A:10**6.1, n:1, p:3, r:1.4, E:340, V:14},
  {id:'dislocation', A:10**6.7, n:2.7, p:0, r:3, E:670, V:0}
];
export const cpxFugacity = new Map([[.15,140],[.30,280]]); // P (GPa) → fH₂O (MPa)

// Boneh et al. (2021), Table S1. Water is implicit in the dislocation fit.
// These are three extrapolation scenarios, not measured activation volumes.
export function wetOpx(V) {
  if (![10,20,30].includes(V)) throw RangeError('Wet orthopyroxene activation volume');
  return [
    {id:'diffusion', A:32, n:1, p:3, r:.7, E:200, V:14},
    {id:'dislocation', A:9.97e10, n:3, p:0, r:0, E:603-.3*V, V}
  ];
}

// Orthoenstatite, Bruijn & Skemer (2014), Table 1 and Eqs. 5, 8.
// The tabulated C(T) already includes the Arrhenius term. As in the
// authors' data release, use T = °C + 273 and R = 8.31446.
export function orthopyroxene(T, constraint) {
  if (![1473,1523].includes(T) || !['rheological','microstructural'].includes(constraint))
    throw RangeError('Orthopyroxene calibration');
  const rheology = constraint==='rheological';
  const C = rheology ? (T===1473 ? 1.9e-6 : 7e-6) : (T===1473 ? 1.42e-6 : 7.11e-6);
  return [
    {id:'diffusion', C, n:1, p:rheology ? 3 : 2.49},
    {id:'dislocation', A:6.92e8, n:2.9, p:0, E:600}
  ];
}

// Rybacki & Dresen (2004), Table 1. Hydration is implicit.
export const wetAlbite=[
  {id:'diffusion',A:10**3.9,n:1,p:3,E:193},
  {id:'dislocation',A:10**3.4,n:3,p:0,E:332}
];

// Bystricky et al. (2024), Eq. 1 and Tables 2, 6–7. Each map uses
// two terms from ONE run. Temperatures in the published table are °C.
// PI, En vol%, Tmin, Tmax, stress bounds, log A and Q (diff, disl), fixed Qs.
export const enRuns={};
for(const [run,en,lo,hi,min,max,ad,qd,as,qs,fixed=''] of [
  [339,100,1250,1300,65,244,24.4,884,8.5,652],
  [402,100,1299,1299,26,223,24.7,884,8.9,652,'both'],
  [400,75,1200,1297,85,229,16.9,648,4.9,537],
  [343,50,1244,1300,40,260,16.5,640,11.5,732],
  [450,50,1279,1304,52,114,29.8,1046,10.9,732,'disl'],
  [399,25,1200,1300,55,229,11.6,482,8.9,632],
  [453,25,1300,1300,54,108,12.2,482,8.9,632,'both'],
  [512,100,1200,1275,170,430,16.3,613,5.8,561],
  [539,100,1200,1250,111,460,14.4,568,7.1,594],
  [560,75,1150,1250,279,421,11.7,468,6,556],
  [541,40,1200,1250,54,401,18.1,651,2,439],
  [553,25,1225,1250,49,171,23.3,796,9.4,651]
]){
  const proto=run<500;
  enRuns[run]={run,en,proto,map:proto?'protoen-ol':'orthoen-ol',P:proto ? .30 : .45,
    temperature:[lo+273.15,hi+273.15],stress:[min,max],fixed,
    laws:[{id:'diffusion',A:10**ad,n:1,p:3,E:qd},{id:'dislocation',A:10**as,n:3.5,p:0,E:qs}]};
}

// Bystricky et al. (2027), Eq. 1. Scope from the retained steps in Table 3.
// Table 2 diameters are number means for Pl after deformation, in μm.
// Each fit lists n, log A_disl, Q_disl, log A_diff, Q_diff followed by
// their 1σ errors in the same order. Null errors denote fixed parameters.
export const plFits={};
for(const [sample,pl,pressures,d,lo,hi,min,max,table5,table4] of [
  ['All Pl',100,[300,450],[3.5,3.7,4.4],1050,1150,16,299,
    [4.2,11.5,694,10.1,402,1.4,4.4,137,.8,21]],
  ['PI-530',100,[300],[3.5],1050,1150,16,299,
    [4.2,10.1,662,9.4,382,null,8.5,224,1.2,31],
    [5.9,11.7,801,9.3,380,5.6,9.4,499,1.1,28]],
  ['PB-308',100,[300],[4.4],1050,1150,84,265,
    [4.2,11,687,11.5,439,null,4.6,122,1.1,29],
    [3.1,11.4,622,11,428,1.8,4.4,131,2.3,57]],
  ['PB-310',75,[300],[3.9],1050,1150,77,256,
    [4.33,11.4,711,14.8,536,null,.2,null,1.1,30]],
  ['PB-313',75,[300],[4.4],1050,1150,73,295,
    [4.33,11.6,711,18,610,null,.2,null,1.1,31]],
  ['PI-531',50,[300],[3.1],1100,1150,41,279,
    [4.45,11.8,727,26.8,872,null,.1,null,5,137]],
  ['PI-573',50,[400],[2.9],1100,1175,54,341,
    [4.45,14.9,821,17.6,631,null,5.4,148,1.9,53],
    [4,8.5,615,13.3,512,1.1,4.2,122,2.4,64]],
  ['PB-314',50,[300],[3.7],1050,1150,111,296,
    [4.45,11.9,727,18.5,638,null,.1,null,1.1,30]],
  ['PI-586',25,[300,400],[3.9],1150,1175,86,270,
    [4.58,12.5,775,21.4,743,null,7.3,201,4.9,135],
    [3.8,12.6,725,21.9,761,1.1,7.4,208,6.2,170]],
  ['PI-597',25,[300],[3.7],1100,1150,41,245,
    [4.58,15.7,841,18.7,658,null,3.2,86,2.3,62],
    [5.8,14.1,879,18.4,649,1.1,3.5,90,1.8,50]]
]){
  // Both tables repeat All Pl. BM-Syn already exists as clinopyroxene.
  const joint=sample==='All Pl';
  for(const table of table4?[5,4]:[5]){
    const [n,as,qs,ad,qd,dn,das,dqs,dad,dqd]=table===5?table5:table4;
    const run=joint?'all-pl':sample.toLowerCase()+'-t'+table;
    plFits[run]={run,sample,pl,pressures,d,table:joint?'4/5':table,
      map:pl===100?'dry-an55':'pl-cpx',P:pressures.length===1?pressures[0]/1000:null,
      temperature:[lo+273.15,hi+273.15],stress:[min,max],
      laws:[{id:'diffusion',A:10**ad,n:1,p:3,E:qd},
            {id:'dislocation',A:10**as,n,p:0,E:qs}],
      errors:[[dad,null,dqd],[das,dn,dqs]]};
  }
}
export const mapRuns={...enRuns,...plFits,...ddRuns};

export const mapDefaults = {
  olivine: {T:1223, P:1.5, d:200, stress:10},
  'wet-olivine': {T:1223, P:1.5, d:200, stress:10, COH:1000, calibration:'WH23'},
  quartz: {T:1323, f:300, d:5, stress:10},
  plagioclase: {T:1323, water:'dry', d:3, stress:100},
  'wet-an60': {T:1173, d:10, stress:30},
  'an-di': {T:1423,stress:150,run:'an50di35w'},
  blueschist: {T:723.15,d:1000,stress:100},
  'dry-an55': {T:1423.15,d:3.5,stress:150,run:'all-pl',water:'dry'},
  'pl-cpx': {T:1423.15,d:2.9,stress:200,run:'pi-573-t5',water:'dry'},
  'wet-albite': {T:1173, d:10, stress:30},
  'protoen-ol': {T:1523.15,d:7,stress:150,run:343,water:'dry'},
  'orthoen-ol': {T:1523.15,d:8,stress:250,run:541,water:'dry'},
  diopside: {T:1473, d:10, stress:100, water:'dry'},
  'wet-diopside': {T:1473, d:10, stress:100, water:'wet'},
  clinopyroxene: {T:1473, d:8, stress:100},
  'wet-clinopyroxene': {T:1400, P:.3, d:30, stress:100},
  orthopyroxene: {T:1523, d:70, stress:7, constraint:'rheological', contourMode:'total'},
  'wet-orthopyroxene': {T:1593.15, opxV:20, d:20, stress:80},
  calcite: {T:1073, XMg:.00925, d:50, stress:15},
  bridgmanite: {T:1900, n:3, d:3000, stress:.1}
};

export const temperatureLimits = {
  'an-di':[1323,1523], blueschist:[623.15,973.15],
  'dry-an55':[1323.15,1423.15], 'pl-cpx':[1323.15,1448.15],
  'protoen-ol':[1473.15,1577.15], 'orthoen-ol':[1423.15,1548.15],
  diopside:[1323,1523], 'wet-diopside':[1323,1523],
  'wet-clinopyroxene':[1373,1421], // intersection of both experimental intervals
  calcite:[673,1108] // Fig. 5 illustration to the hottest Carrara run in the supplement
};

export function stressDomain(mineral) {
  if (mineral==='blueschist') return {minLogStress:0,maxLogStress:Math.log10(4000)};
  if (mineral==='an-di') return {minLogStress:1,maxLogStress:3};
  if (mineral==='bridgmanite') return {minLogStress:-3, maxLogStress:3};
  return {minLogStress:-1, maxLogStress:mineral==='olivine'?2:3};
}

export function creep({mineral='olivine', T, P, f, water='dry', n=3, COH, opxV, XMg,
                       calibration='WH23', constraint='rheological', contourMode,run}) {
  if (mineral==='bridgmanite') return bridgmanite(T,n);
  const bounds=temperatureLimits[mineral];
  if (!Number.isFinite(T) || T<=0 || (bounds && (T<bounds[0] || T>bounds[1])))
    throw RangeError('Invalid temperature');
  if (mineral==='blueschist') return blueschist(T,stressDomain(mineral));
  const thermal=mineral==='an-di';
  if (mineral==='calcite') return calcite(T,XMg);
  const wet = mineral==='wet-olivine', opx = mineral==='orthopyroxene';
  const hydrousCpx = mineral==='wet-clinopyroxene', hydrousOpx = mineral==='wet-orthopyroxene';
  const totalContours = opx && contourMode!=='dominant';
  const olivine = mineral==='olivine' || wet;
  const defaultRun=mapDefaults[mineral]?.run;
  const fit=defaultRun?mapRuns[run??defaultRun]:null;
  if(defaultRun && fit?.map!==mineral) throw RangeError('Run incompatible with mechanism map');
  let pressure=fit?fit.P:olivine ? P : opx ? .45 : (mineral==='clinopyroxene'||mineral==='wet-an60'||mineral==='wet-albite') ? null : .3;
  let fugacity=mineral==='quartz' ? (f??300) : undefined;
  let set = fit?.laws ?? {
    olivine:laws, 'wet-olivine':wetOlivine[calibration], quartz, clinopyroxene,
    plagioclase:anorthite[water], 'wet-an60':wetAn60, 'wet-albite':wetAlbite, ...diopside
  }[mineral];
  if (opx) set=orthopyroxene(T,constraint);
  if (hydrousCpx) {
    if (!cpxFugacity.has(P)) throw RangeError('Wet clinopyroxene confinement');
    set=wetCpx;
    pressure=P;
    fugacity=cpxFugacity.get(P);
  }
  if (hydrousOpx) {
    if (T!==1593.15 || (P!==undefined && P!==4.6)) throw RangeError('Wet orthopyroxene P–T slice');
    set=wetOpx(opxV);
    pressure=4.6;
    fugacity=100e3; // 100 GPa in Table S1. Zhang et al. (2017), Eq. 2 needs MPa.
  }
  if ((hydrousCpx||hydrousOpx) && f!==undefined && f!==fugacity)
    throw RangeError('Fugacity does not match pressure');
  const hydration = wet ? COH : (fugacity??1);
  if (!Array.isArray(set) || !Number.isFinite(hydration) || hydration<=0 ||
      (olivine && (!Number.isFinite(P) || P<0))) throw RangeError('Invalid creep conditions');
  const R = opx ? 8.31446 : 8.314;
  const {minLogStress,maxLogStress} = stressDomain(mineral);
  const maxContour = mineral==='olivine' ? -9 : -3;
  // The first coordinate is log10(d), or scaled 1/T for the DD05 sieve classes.
  const planes = set.map(({A, C, E, V=0, n, p, r=0}) => {
    if(thermal) return ([x,y])=>Math.log10(A)+n*y-E*1000/(R*xTemp(x)*Math.LN10);
    const k = C!==undefined ? Math.log10(C) :
      Math.log10(A * hydration**r) - (E + (pressure??0) * V) * 1000 / (R * T * Math.LN10);
    return ([x, y]) => k + n * y - p * x;
  });
  function at(d, stress) {
    const point = [thermal?tempX(d??T):Math.log10(d), Math.log10(stress)];
    const rates = planes.map(f => 10 ** f(point));
    const result = {rates, total: rates.reduce((a,b) => a+b), dominant: rates.indexOf(Math.max(...rates))};
    // At the current stress, solve for d where the two power laws are equal.
    if (thermal) result.criticalStress=stress*(rates[0]/rates[1])**(1/(set[1].n-set[0].n));
    else if (fit || mineral==='wet-albite' || wet || opx || hydrousCpx || hydrousOpx || mineral==='wet-an60' || Object.hasOwn(diopside,mineral))
      result.criticalDiameter = d * (rates[0]/rates[1])**(1/set[0].p);
    return result;
  }
  // Clip the viewing rectangle to where this mechanism is faster than every other mechanism.
  const regions = planes.map((f, i) => {
    let polygon = [[0,minLogStress], [4,minLogStress], [4,maxLogStress], [0,maxLogStress]];
    for (const g of planes) {
      if (f !== g) polygon = clip(polygon, point => f(point)-g(point));
    }
    const contours = [];
    if (!totalContours) for (let level = -18; level <= maxContour; level++) {
      const hits = crossings(polygon, point => f(point)-level);
      if (hits.length === 2) contours.push({level, hits});
    }
    return {polygon, contours, id: set[i].id};
  });
  // Draw the continuous total-rate curves after both fields have been filled.
  if (totalContours) regions[1].contours = opxContours(planes,set[0].p,minLogStress,maxLogStress);
  return {at, regions, laws:set, pressure, fugacity, thermal, minLogStress, maxLogStress, maxContour, R};
}

// Gilgannon & Herwegh (2025), Table 5 and Eqs. 6–11. d in μm, equivalent
// stress in MPa. XMg is the molar fraction of MgCO3, not a percentage.
export const calciteTerms = [
  {A:3.40e7, n:1, p:3, u:.8, E:200},
  {A:4e-8, n:7, p:3, u:-2.7, E:200},
  {A:2.16e-8, n:7, p:0, u:-.6, E:200}
];
function calcite(T,XMg) {
  if (!Number.isFinite(XMg) || XMg<.001 || XMg>.17) throw RangeError('Calcite Mg fraction');
  const R=8.314, E=calciteTerms[0].E; // Shared activation energy assumed in the paper.
  const [diff,fine,coarse]=calciteTerms.map(({A,u})=>A*XMg**u*Math.exp(-E*1000/(R*T)));
  const {minLogStress:lo,maxLogStress:hi}=stressDomain('calcite');
  // At 30 and 200 μm we include both terms. The paper uses strict inequalities.
  function at(d,s) {
    const diffusion=diff*s/d**3;
    const fineRate=d<=200 ? fine*s**7/d**3 : 0;
    const coarseRate=d>=30 ? coarse*s**7 : 0;
    const dislocation=fineRate+coarseRate;
    return {rates:[diffusion,dislocation],fineRate,coarseRate,total:diffusion+dislocation,
            dominant:diffusion>=dislocation?0:1,criticalStress:s*(diffusion/dislocation)**(1/6)};
  }
  // The equal-rate stress is independent of T because all three terms share E.
  // Keep separate polylines at the two model cutoffs. Do not interpolate
  // through the jumps caused by adding/removing dislocation terms.
  const cutoffs=[30,200], edges=[1,...cutoffs,10000].map(Math.log10);
  const boundary=[], contours=[];
  for(let band=0;band<3;band++){
    const a=edges[band], b=edges[band+1];
    function terms(x) {
      const ld=Math.log10(diff)-3*x;
      const ls=Math.log10((band<2?fine*10**(-3*x):0)+(band>0?coarse:0));
      return {x,ld,ls};
    }
    // Only the middle band has curvature in log space. In the outer
    // bands the endpoints and the exact mechanism crossover suffice.
    const count=band===1?128:1;
    const nodes=Array.from({length:count+1},(_,i)=>terms(a+(b-a)*i/count));
    function solve(increasing) {
      let left=a,right=b;
      for(let i=0;i<44;i++){
        const mid=(left+right)/2;
        if(increasing(terms(mid))<0) left=mid; else right=mid;
      }
      return (left+right)/2;
    }
    const points=[...nodes];
    for(let level=-18;level<=-3;level++){
      // Use the lower of the two stresses at the requested rate. Insert
      // the corner where they cross in both the contour and the boundary.
      const line=({ld,ls})=>Math.min(level-ld,(level-ls)/7);
      if (line(nodes[0])>=hi || line(nodes.at(-1))<=lo) continue;
      const change=({ld,ls})=>(level-ld)-(level-ls)/7;
      const hits=nodes.map(node=>[node.x,line(node)]);
      if (change(nodes[0])<0 && change(nodes.at(-1))>0) {
        const cross=terms(solve(change));
        points.push(cross);
        hits.push([cross.x,line(cross)]);
      }
      if (line(nodes[0])<lo) hits.push([solve(node=>line(node)-lo),lo]);
      if (line(nodes.at(-1))>hi) hits.push([solve(node=>line(node)-hi),hi]);
      const visible=hits.filter(([,y])=>y>=lo && y<=hi).sort(([x],[u])=>x-u);
      if (visible.length>=2) contours.push({level,hits:visible});
    }
    for (const {x,ld,ls} of points.sort((u,v)=>u.x-v.x)) boundary.push([x,(ld-ls)/6]);
  }
  const regions=[
    {id:'diffusion',polygon:[[0,lo],[4,lo],...boundary.slice().reverse()],contours:[]},
    {id:'dislocation',polygon:[...boundary,[4,hi],[0,hi]],contours}
  ];
  return {at,regions,laws:regions.map(({id},i)=>({id,n:calciteTerms[i].n})),pressure:null,cutoffs,R,E,
          minLogStress:lo,maxLogStress:hi,maxContour:-3};
}

// Bruijn & Skemer (2014), Fig. 3. At fixed d the sum increases strictly
// with stress. Each of the five published levels reaches the right edge
// at both calibration temperatures and for both estimates of C(T).
function opxContours([diff,dis],p,lo,hi) {
  return [-12,-10,-8,-6,-4].map(level=>{
    const target=10**level;
    // At minimum stress, solve C(T) σ d^-p = target − ε̇_dis for log10(d).
    const start=Math.max(0,(diff([0,lo])-Math.log10(target-10**dis([0,lo])))/p);
    const hits=Array.from({length:129},(_,i)=>{
      const x=start+(4-start)*i/128;
      let a=lo,b=hi;
      for(let j=0;j<42;j++){
        const y=(a+b)/2;
        if(10**diff([x,y])+10**dis([x,y])<target) a=y;
        else b=y;
      }
      return [x,(a+b)/2];
    });
    return {level,hits};
  });
}

// Tsujino et al. (2022), eqs. 1–2, D111 fits in Table S2. The diffusion
// coefficients are for this P–T slice only. Ω approximated using the SLB 2011
// MgSiO3 molar volume at 25 GPa and 1900 K (BurnMan 3.2.0).
export const bridgmaniteFits = [{n:3,logA:7.1,H:385},{n:3.5,logA:8.5,H:432}];
export const bridgmaniteDiffusion = {D:1.6e-19,deltaD:2e-25,omega:2.3306843112737527e-5};
export function bridgmaniteAtOneMPa(d) {
  const {D,deltaD,omega}=bridgmaniteDiffusion, m=d*1e-6;
  return 42e6*omega/(8.314*1900*m*m)*(D+Math.PI*deltaD/m);
}
function bridgmanite(T,n) {
  if (T!==1900 || ![3,3.5].includes(n)) throw RangeError('Bridgmanite calibration');
  const {minLogStress:lo,maxLogStress:hi}=stressDomain('bridgmanite');
  const {logA,H}=bridgmaniteFits.find(l=>l.n===n);
  const rt=8.314*T;
  // Rates at 1 MPa. Equations 1 and 2 use GPa and Pa respectively.
  const dis=10**(logA-3*n)*Math.exp(-1000*H/rt);
  const diff=bridgmaniteAtOneMPa;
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
          names.findIndex(s => map && mineral==='an-di'?/^(temperature|t|温度)k?$/.test(s):
            map && mineral==='blueschist'?/^(necklength|neck|l|颈长)(um)?$/.test(s):/^(grainsize|diameter|size|d|粒径|粒度)(um)?$/.test(s)),
          names.findIndex(s => (map ? mineral==='calcite'||mineral==='blueschist' ? /^(stress|equivalentstress|sigma|等效应力|应力)(mpa)?$/ :
            /^(stress|differentialstress|sigma|差应力|应力)(mpa)?$/ : /^(angle|orientation|azimuth|角度|取向)(deg|°|度)?$/).test(s))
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
    if (!pair.every(Number.isFinite) || (map ? (mineral==='an-di'?d<1323||d>1523:d<1||d>(mineral==='blueschist'?1e5:1e4)) || b<10**minLogStress || b>10**maxLogStress : d<.001 || d>1e6 || b<0 || b>180)) {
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
