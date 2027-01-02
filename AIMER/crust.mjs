// Tokle, Hufford et al. (2023), Eq. 5 and Hufford et al. (2026), §4.4.
// Stress in MPa, microboudin neck length in μm. R follows the respective fits.
export const blueschistLaws=[
  {id:'diffusion',A:2.43e11,n:2,p:1,E:384,neck:true},
  {id:'dislocation',A:2.32e10,n:3,p:0,E:450},
  {id:'glide',A:10**38.0181,n:2,p:0,E:800,enthalpy:true,mu:60600,peierls:22000,R:8.3145}
];

// Logarithmic evaluation also keeps the mica exponential finite at large σ.
export function curvedLogRate(l,T,x) {
  const stress=10**x, barrier=l.peierls?(1-stress/l.peierls)**2:1;
  return Math.log10(l.A)+2*(x-Math.log10(l.mu??1))+
    ((l.expSlope??0)*stress-1000*l.E*barrier/((l.R??8.314)*T))/Math.LN10;
}

export function root(f,a,b) {
  for(let i=0;i<60;i++){
    const mid=(a+b)/2;
    if(f(mid)>0) b=mid;
    else a=mid;
  }
  return (a+b)/2;
}

// Fig. 9. At fixed log stress y only the first term varies with log neck
// length x. The other two intersect once in this temperature/stress window.
export function blueschist(T,{minLogStress:lo,maxLogStress:hi}) {
  const [diff,creep,glide]=blueschistLaws;
  const intercept=l=>Math.log10(l.A)-1000*l.E/(8.314*T*Math.LN10);
  const b=intercept(diff), c=intercept(creep);
  const dis=y=>c+3*y, slip=y=>curvedLogRate(glide,T,y);
  const split=root(y=>slip(y)-dis(y),lo,hi);
  const boundary=y=>b+2*y-Math.max(dis(y),slip(y));
  const left=root(y=>-boundary(y),lo,hi);
  const right=root(y=>5-boundary(y),lo,hi);
  const corner=Math.min(5,boundary(right));
  const edge=[[corner,right],[boundary(split),split]];
  for(let j=1;j<=80;j++){
    const y=split+(left-split)*j/80;
    edge.push([Math.max(0,boundary(y)),y]);
  }
  const regions=[
    {id:'diffusion',polygon:[[0,lo],...(right>1e-10?[[5,lo]]:[]),...edge],contours:[]},
    {id:'dislocation',polygon:[edge[0],...(corner<5-1e-10?[[5,lo]]:[]),[5,split],edge[1]],contours:[]},
    {id:'glide',polygon:[...edge.slice(1).reverse(),[5,split],[5,hi],[0,hi]],contours:[]}
  ];
  // Dominant-rate isopleths meet at the diffusion/fastest crystal slip boundary.
  for(let level=-26;level<=-4;level+=2){
    const yDis=(level-c)/3;
    const ySlip=level>slip(hi)?Infinity:root(y=>slip(y)-level,lo,hi);
    const y=Math.min(yDis,ySlip);
    const a=Math.max(0,b+2*lo-level), end=Math.min(5,b+2*Math.min(hi,y)-level);
    if(end>a) regions[0].contours.push({level,hits:[a,end].map(x=>[x,(level-b+x)/2])});
    if(y>=lo&&y<=hi&&end<5) regions[yDis<=ySlip?1:2].contours.push({level,hits:[[Math.max(0,end),y],[5,y]]});
  }
  function at(L,stress){
    const y=Math.log10(stress);
    const rates=[10**(b+2*y)/L,10**dis(y),10**slip(y)];
    return {rates,dominant:rates.indexOf(Math.max(...rates)),total:rates.reduce((a,b)=>a+b),criticalNeck:10**boundary(y)};
  }
  return {laws:blueschistLaws,at,regions,pressure:1,R:8.314,minLogStress:lo,maxLogStress:hi,maxLogSize:5,split,maxContour:-4};
}

// Dimanov & Dresen (2005), Tables 3a,b. The tables use Pa. A sieve class
// has its own diffusion prefactor and shares the composition's dislocation fit.
export const ddTerms={}, ddRuns={};
for(const [id,A,n,Q] of [
  ['Di25W',1.26e-1,1,345],['Di35W',1.08e-1,1,349],['Di45W',3.07e-3,1,318],
  ['An75Di35W',8.47e-3,1,310],['An75Di45W',9.98e-3,1,322],
  ['An50Di35W',1.28e-1,1,316],['An25Di35W',2.89e-2,1,291],['AnW',3.21e-2,1,286],
  ['DiW',5.16e-33,5.52,534],['An75DiW',3.16e-28,5.03,533],
  ['An50DiW',1.54e-17,3.97,556],['An25DiW',5.25e-15,3.01,391],
  ['Di35D',3.19e4,1,528],['An75Di35D',3.81e3,1,485],['An50Di35D',1.21e3,1,436],
  ['An50Di45D',6.79e4,1,496],['An25Di35D',1.32e4,1,453],['An25Di45D',2.95e4,1,454],
  ['DiD',3.01e-28,5.47,691],['An75DiD',3.81e-24,4.96,666],
  ['An50DiD',2.71e-12,4.08,723],['An25DiD',6.15e-4,3.03,701]
]){
  ddTerms[id]={id:n===1?'diffusion':'dislocation',A:A*10**(6*n),n,E:Q,p:0};
}
for(const [sample,term] of Object.entries(ddTerms)){
  const parts=/^(?:An(25|50|75))?Di(25|35|45)([DW])$/.exec(sample);
  if(!parts) continue;
  const run=sample.toLowerCase(), dis=sample.replace(/\d{2}([DW])$/,'$1');
  ddRuns[run]={map:'an-di',run,sample,di:+(parts[1]||100),cutoff:+parts[2],
    water:parts[3]==='W'?'wet':'dry',temperature:[1323,1523],stress:[20,450],P:.3,
    laws:[term,ddTerms[dis]]};
}

// Reciprocal temperature puts both DD05 terms on planes in log stress.
export const tempX=T=>4*(1/1323-1/T)/(1/1323-1/1523);
export const xTemp=x=>1/((1-x/4)/1323+(x/4)/1523);
