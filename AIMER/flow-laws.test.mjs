// Run from the repository root with node --test AIMER/*.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import {creep,mapDefaults,mapRuns,readSamples} from './models.mjs';
import {envelope} from './research.mjs';
import {flowLaws as rows,byKey,materials,mechanisms,measures,initialConditions as defaults,
  inputs,evaluate,fromMap,bibliography,geoURL} from './flow-laws.mjs';
import {sources,referenceRIS,identifier,referenceURL} from './sources.mjs';
import {experiments} from './flow-samples.mjs';
import {series,chart,overview,parameterCSV,curveCSV,scientific,lawName,termUnits} from './flow-plot.mjs';
import {restoreComparison,comparisonHash,compareMap} from './flow-ui.mjs';

const close=(a,b)=>assert.ok(Number.isFinite(a) && Math.abs(a-b)<=1e-10*(Math.abs(b)||1),a+' ≠ '+b);
const calc=(key,extra={},inverse=false)=>evaluate(byKey.get(key),{...defaults,...extra},inverse);
const rate=(key,extra)=>10**calc(key,extra).logRate;
const select=keys=>keys.split(' ').map(key=>byKey.get(key));

test('Identifiers, terms, units, references and fixed conditions are resolvable',()=>{
  assert.equal(rows.length,byKey.size);
  assert.deepEqual(new Set(rows.map(l=>l.material)),new Set(Object.keys(materials)));
  assert.deepEqual(new Set(bibliography.map(b=>b.id)),new Set(Object.keys(sources)));
  assert.equal(new Set(bibliography.map(b=>identifier(b).toLowerCase())).size,bibliography.length);
  for(const t of [zh=>zh,(_,en)=>en]) assert.equal(new Set(rows.map(l=>lawName(l,t))).size,rows.length);
  for(const b of bibliography) {
    if(b.url) assert.match(b.url,/^https:\/\/(hdl\.handle\.net|www\.researchgate\.net)\//);
    else assert.match(b.doi,/^10\.\d{4,9}\/[^\s]+$/);
    assert.match(b.author,/\(\d{4}[ab]?\)/);
    assert.ok(b.title && b.publication);
  }
  for(const l of rows) {
    assert.ok(mechanisms[l.mechanism] && measures[l.measure] && (l.n>0 || l.alpha>0) && l.locator);
    assert.ok(l.note.every(Boolean) && l.variant.every(Boolean));
    assert.ok(l.transport || l.alpha || (l.C>0 && l.fixedT) || (l.A>0 && l.E>0 && l.p>=0));
    if(l.geo) assert.match(geoURL(l),/blob\/[a-f0-9]{40}\/src\/CreepLaw\/Data\/(Dislocation|Diffusion)Creep\.jl#L\d+/);
    assert.ok(inputs(l).every(k=>Object.hasOwn(defaults,k)));
    if(l.fixedT) assert.ok(!inputs(l).includes('T'));
  }
});

test('Primary stress, water and length units reproduce the published equations',()=>{
  const s={T:1473.15,stress:200,COH:200,d:14};
  const exp=Q=>Math.exp(-Q*1000/(8.314*s.T));
  close(rate('di-li24',s),1.9e-3*200**4.3*200**1.2*exp(427));
  close(rate('di-fo21',s),8.01e19*200/14**2*exp(720));
  close(rate('dd05-diw',s),5.16e-33*(200e6)**5.52*exp(534));
  close(rate('pl-lab98',s),1.09e-15*200e6*(14e-6)**(-2.7)*exp(338));
  close(rate('pl-lab22',s),10**9.03*200*exp(433));
  close(rate('ol-ox22',s),10**(-6.7)*200**3/(14e-6)*exp(262));
  for(const k of ['dd05-di35w','pl-lab22','pl-sillab122','pl-sillab522'])
    assert.ok(!inputs(byKey.get(k)).includes('d'));
  const wet='sil22-sc-2-0.7',w={T:1073,stress:70,d:.77,P:10,Cwt:735};
  close(rate(wet,w),45862*70*735**.7/.77**2*Math.exp(-326000/(8.314*1073)));
  close(rate(wet,w),rate(wet,{...w,COH:100}));
  assert.ok(calc(wet,{...w,Cwt:1500}).issues.includes('Cwt'));
  assert.ok(calc('di-li24',{...s,COH:700}).issues.includes('COH'));
  assert.ok(calc('di-li24',{...s,stress:140}).issues.includes('σ'));
});

test('The original step tables stay independent of the model predictions',()=>{
  for(const [key,n] of [['di-li24',37],['di-fo21',38],['ol-zheng26',19],['cpxpl-as',18],['cpxpl-added',24]]){
    const obs=experiments(byKey.get(key));
    assert.equal(obs.length,n);
    for(const o of obs){
      const point=calc(key,o);
      close(10**calc(key,{...o,exponent:point.logRate},true).logStress,o.stress);
      assert.ok(o.rate>0);
      if(key.startsWith('cpxpl-')) assert.equal(point.issues.includes('T'),o.T===(key==='cpxpl-as'?1423:1373));
    }
  }
});

test('Wet An60 selects only the matching plagioclase pair, independently of anorthite',()=>{
  const {keys}=fromMap({mineral:'wet-an60',...mapDefaults['wet-an60']});
  assert.deepEqual(keys,['pl-diff','pl-dis']);
  for(const key of keys){
    const law=byKey.get(key);
    assert.deepEqual(law.refs,['RD04']);
    assert.equal(law.measure,'differential');
    assert.equal(law.fixedP,undefined);
    assert.ok(!inputs(law).includes('f') && !inputs(law).includes('P'));
  }
});

test('Baïsset et al. (2024) wet natural plagioclase is a separate Griggs fit',()=>{
  const l=byKey.get('pl-bai24');
  assert.equal(l.map,undefined);
  assert.deepEqual(inputs(l),['T']);
  assert.deepEqual(l.refs,['Bai24']);
  const sample={T:1023.15,stress:200};
  const result=calc(l.key,sample);
  close(10**result.logRate,2.666337503852106e-6);
  close(10**calc(l.key,{...sample,exponent:result.logRate},true).logStress,200);
  assert.equal(result.P,1);
  assert.deepEqual(result.issues,[]);
  assert.ok(calc(l.key,{T:1173,stress:200}).issues.includes('T'));
  assert.ok(calc(l.key,{T:1023.15,stress:10}).issues.includes('ε̇'));
});

test('Bystricky 2027 pairs never cross samples or regressions and reuse the Cpx end member',()=>{
  const terms=rows.filter(l=>l.refs.includes('By27'));
  assert.equal(terms.length,30);
  assert.equal(terms.filter(l=>l.run==='all-pl').length,2);
  assert.equal(terms.filter(l=>l.material==='cpx').length,0);
  assert.equal(terms.filter(l=>l.material==='pl').length,10);
  assert.equal(terms.filter(l=>l.material==='cpxpl').length,20);
  for(const [mineral,run,wrong] of [['dry-an55','all-pl','pb-314-t5'],['pl-cpx','pi-573-t5','pi-530-t5']]){
    for(const bad of [wrong,'pb-314-t4','pb-312-t5','bm-syn',339])
      assert.throws(()=>creep({mineral,run:bad,T:1423.15}),RangeError);
    assert.ok(restoreComparison('example=by27-'+run+'-diff'));
    assert.equal(comparisonHash(),'#flow-law?example=by27-'+run+'-diff');
  }
  for(const fit of Object.values(mapRuns).filter(f=>f.pl)){
    const model=creep({mineral:fit.map,run:fit.run,T:1423.15});
    const {criticalDiameter}=model.at(fit.d[0],200);
    const {rates}=model.at(criticalDiameter,200);
    close(rates[0],rates[1]);
    close(model.at(2*criticalDiameter,200).rates[0],rates[0]/8);
    assert.equal(model.pressure,fit.pressures.length===1?fit.pressures[0]/1000:null);
  }
  // Table 5, PI-573 and Table 4, PI-573 at identical conditions.
  const s={mineral:'pl-cpx',T:1423.15};
  close(creep({...s,run:'pi-573-t5'}).at(2.9,200).total,3.265911952621278e-5);
  close(creep({...s,run:'pi-573-t4'}).at(2.9,200).total,3.986920474603578e-5);
  close(rate('by27-all-pl-dis',{T:1423.15,stress:300}),2.6960873692115947e-4);
  assert.ok(calc('by27-pi-573-t5-diff',{T:1423.15,d:6.9,stress:411}).issues.includes('d'));
  assert.deepEqual(byKey.get('by27-pi-573-t5-dis').stress,[54,341]);
  assert.deepEqual(byKey.get('by27-pb-314-t5-dis').stress,[111,296]);
});

test('Every term in the mechanism maps uses matching coefficients, conditions and units',()=>{
  const seen=new Set();
  for(const [mineral,set] of Object.entries(mapDefaults)) {
    const variations={
      ...Object.fromEntries(['protoen-ol','orthoen-ol','dry-an55','pl-cpx','an-di'].map(id=>[id,Object.values(mapRuns).filter(f=>f.map===id).map(f=>({run:f.run,T:f.temperature[0]}))])),
      'wet-olivine':[{calibration:'WH23'},{calibration:'HK03',COH:380}],
      plagioclase:[{water:'dry'},{water:'wet'}],
      'wet-clinopyroxene':[{P:.15},{P:.3}],
      orthopyroxene:[1473,1523].flatMap(T=>['microstructural','rheological'].map(constraint=>({T,constraint}))),
      'wet-orthopyroxene':[10,20,30].map(opxV=>({opxV})),
      calcite:[1,29,30,200,201,10000].flatMap(d=>[.00925,.07].map(XMg=>({d,XMg}))),
      bridgmanite:[{n:3},{n:3.5}]
    }[mineral]||[{}];
    for(const extra of variations) {
      const s={mineral,...set,...extra};
      const {keys,conditions}=fromMap(s);
      const {rates,fineRate,coarseRate}=creep(s).at(s.d,s.stress);
      const expected=mineral==='calcite'?[rates[0],fineRate,coarseRate]:rates;
      assert.equal(keys.length,expected.length,mineral);
      keys.forEach((key,i)=>{
        const p=calc(key,conditions);
        seen.add(key);
        if(expected[i]===0) assert.ok(p.inactive);
        else close(10**p.logRate,expected[i]);
      });
    }
  }
  assert.deepEqual(seen,new Set(rows.filter(l=>l.map).map(l=>l.key)));
});

test('Both layers of the existing yield envelope reproduce ductile stress at every depth',()=>{
  const s={moho:35,base:130,tm:600,friction:.6,pore:.4,exponent:-15,mode:'normal'};
  for(const r of envelope(s).rows){
    const p=calc(r.layer==='crust'?'qt-hirth':'ol-dis',{f:100,T:r.temp+273.15,P:r.lith/1000,exponent:s.exponent},true);
    close(10**p.logStress,r.ductile);
  }
});
test('Forward and inverse operators round-trip for all flow laws across the range',()=>{
  for(const l of rows) for(const T of l.limitedT?l.temperature:[300,1234,2200]) for(const stress of l.limitedStress?l.stress:[.001,67,3000]) {
    const p=calc(l.key,{T,stress});
    assert.ok(Number.isFinite(p.logRate),l.key);
    close(10**calc(l.key,{T,exponent:p.logRate},true).logStress,stress);
  }
});
test('Unit conversions and named calibrations follow their original equations',()=>{
  const T=1193.15,stress=15;
  close(rate('anh',{T,stress}),4.8e-19*(15e6)**3.9*Math.exp(-338000/(8.314*T)));
  close(rate('jadeite',{T,stress}),Math.exp(-3.3-326000/(8.314*T))*15**3.7);
  close(rate('brg-3.5',{stress:100}),10**8.5*.1**3.5*Math.exp(-432000/(8.314*1900)));
  close(rate('ol-WH23-1',{COH:200,f:800})/rate('ol-WH23-1',{COH:100}),2**1.2);
  close(rate('qz-ic',{f:200,COH:200})/rate('qz-ic',{f:100,COH:500}),2);
  close(rate('bs',{L:20,d:100})/rate('bs',{L:10,d:500}),.5);
  close(rate('mag-ltp',{Peff:4,P:.2})/rate('mag-ltp',{Peff:3,P:.3}),Math.exp(-34000/(8.314*defaults.T)));
  close(rate('db-col')/rate('db-md'),190/8);
  close(rate('di-jiang',{T:1423,stress:81}),10**6.9*81**2.2*Math.exp(-442000/(8.314*1423)));
  assert.equal(calc('opx-wet-diff').f,100000);
  assert.equal(calc('opx-v20').f,null);
  assert.equal(calc('cpx-wet-dis',{cpxP:.15}).f,140);
});
test('Invalid inputs rejected, extrapolation is distinct from an inactive term',()=>{
  for(const [key,patch] of [['cpx-wet-dis',{cpxP:.5}],['ol-diff',{d:0}],['qt-hirth',{f:0}],['ol-dis',{P:-1}],
    ['cal-fine',{XMg:2}],['jadeite',{T:0}],['bs',{L:-2}],['ol-WH23-0',{COH:NaN}],['ol-dis',{stress:0}]])
    assert.throws(()=>calc(key,patch),RangeError);
  assert.ok(calc('qz-low',{P:.56}).issues.includes('P'));
  assert.ok(!calc('qz-low',{P:.55}).issues.includes('P'));
  assert.ok(calc('opx-v10').issues.includes('scenario'));
  assert.ok(calc('cal-coarse',{d:29}).inactive);
  assert.ok(!calc('cal-coarse',{d:30}).inactive);
  assert.ok(calc('dun-low',{stress:110}).issues.includes('σ'));
  assert.ok(!calc('dun-low',{stress:100}).issues.includes('σ'));
  assert.equal(termUnits(byKey.get('cal-fine')),'s⁻¹');
  assert.deepEqual(calc('brg-3.5',{stress:.1}).issues,['T','σ','ε̇']);
  assert.ok(!calc('brg-3',{stress:1500}).issues.includes('σ'));
});
test('Chart points, intersections and domain flags agree with the evaluator',()=>{
  const data=series(select('ol-diff ol-gbs ol-dis'),defaults,false);
  assert.equal(data.crossings.length,3);
  for(const {i,j,x} of data.crossings){
    const y=k=>calc(data.traces[k].law.key,{stress:10**x}).logRate;
    close(y(i),y(j));
  }
  const other=series(select('opx-r1473 brg-3.5 cal-coarse ol-diff'),{...defaults,d:10},true);
  assert.deepEqual(other.traces.slice(0,3).map(tr=>tr.points.length),[1,1,0]);
  assert.equal(other.traces[1].point.x,1900);
  assert.ok(other.traces[3].points.some(pt=>pt.x===defaults.T));
  assert.equal(series(select('cal-diff ol-dis'),defaults,false).crossings.length,0);
  assert.equal(scientific(-15.00001),'1 × 10⁻¹⁵');
});
test('SVG and both CSV exports contain numbers, provenance and unit metadata',()=>{
  const param=parameterCSV(rows);
  assert.equal(param.trim().split('\r\n').length,rows.length+1);
  assert.match(param,/fixed_f_MPa/);
  assert.match(param,/delta_D_m3_s/);
  for(const l of rows) {
    assert.ok(l.refs.every(id=>param.includes(identifier(sources[id]))));
    for(const inverse of [false,true]) {
      const data=series([l],defaults,inverse);
      const svg=chart(data,defaults,(_,en)=>en,{poster:true});
      const csv=curveCSV(data);
      assert.doesNotMatch(svg+csv,/NaN|undefined|Infinity/);
      assert.ok(l.refs.every(id=>svg.includes(identifier(sources[id])) && csv.includes(identifier(sources[id]))));
    }
  }
});


test('Wang et al. (2023) garnet amphibolite and the 13 inputs in Table S1 (2026) are distinct',()=>{
  const T=1073.15,stress=600;
  close(rate('amp-wang',{T,stress}),10**-6.2*stress**3.1*Math.exp(-154000/(8.314*T)));
  assert.equal(calc('amp-wang',{P:1}).P,1.8);
  const table=[
    [-6.95,3.1,147],[-2.3,2.8,245],[2.8,4.4,468],[.75,4.4,377],[2.6,3,356],
    [12.7,3,641],[-4,3.6,235],[2.28,4.7,485],[.8,5.5,534],[-5.6,5.5,691],
    [-11.2,4,135],[2.7,4.5,471],[-3.2,4,135]
  ];
  assert.equal(rows.filter(l=>l.s1).length,table.length);
  table.forEach(([logA,n,Q],i)=>{
    const l=byKey.get('wang-s1-'+(i+1));
    close(Math.log10(l.A),logA);
    assert.deepEqual([l.n,l.E,l.measure,l.refs[0]],[n,Q,'model','W26s']);
    assert.equal(l.source,[2,3].includes(i)?'inversion':[9,11,12].includes(i)?'proxy':'model');
  });
  close(rate('qt-hirth',{f:250})/rate('wang-s1-11',{f:250}),250);
  assert.equal(byKey.get('an-dry-1').E,648);
});

test('Length conversion and the separate temperature regimes of Fangshan dolomite',()=>{
  const state={T:1423,stress:95,P:3,d:23,f:200};
  close(rate('ol-disgbs',state),10**-4.89*95**3*200**1.25/(23e-6)*Math.exp(-(423+3*17.6)*1000/(8.314*1423)));
  close(rate('dol-ltp',{T:773.15,stress:700}),Math.exp(-76.66+.0806*700));
  const s={...defaults,T:900,TMin:300,TMax:1250,exponent:-5};
  const [cold,hot]=series(select('dol-ltp dol-dis'),s,true).traces;
  assert.ok(cold.point.p.inactive && hot.point.p.inactive);
  assert.equal(cold.points.at(-1).x,773.15);
  assert.equal(hot.points[0].x,1073.15);
  assert.equal(hot.points.at(-1).x,1173.15);
});

test('Forsterite Eq. 4 and stage diameters constrain both the plot and exported points',()=>{
  const law=byKey.get('fo-li26'),s={...defaults,T:1473,d:.78,stress:112.9};
  const data=d=>series([law],{...s,d},false,true);
  close(rate(law.key,s),6.6334835921562385e-6);
  assert.equal(experiments(law).length,37);
  assert.equal(experiments(law).filter(o=>o.P===.28).length,1);
  assert.deepEqual(data(.78).traces[0].samples.map(o=>o.run),['DHPT59']);
  assert.equal(data(1.17).traces[0].samples.length,3);
  assert.equal(data(1.33).traces[0].samples.length,0);
  assert.match(curveCSV(data(.78)),/DHPT59/);
  assert.ok(calc(law.key,{...s,d:2}).issues.includes('d'));
});

test('Zheng Table 2 preserves each bulk fit and its separate end members',()=>{
  const T=1473,stress=350;
  for(const [key,logA,n,Q] of [['ol-zheng26',3,3.9,500],['olcpx-10',1.3,4.3,479],
    ['olcpx-30',1.3,4.1,464],['olcpx-50',2.1,3.4,432],['di-zheng26',-2.5,4.8,399]]) {
    const expected=10**logA*stress**n*Math.exp(-1000*Q/(8.314*T));
    close(rate(key,{stress,T}),expected);
    close(10**calc(key,{exponent:Math.log10(expected),T},true).logStress,stress);
  }
});

test('Experimental overlays use only the correct study, temperature, range and stress–rate view',()=>{
  for(const [key,count,T,n] of [['olcpx-10',12,1473,4],['olcpx-30',12,1473,4],
      ['olcpx-50',14,1473,4],['di-jiang',27,1423,9],['anh',17,1193.15,4],['gab',62,1323.15,16]]) {
    const law=byKey.get(key),s={...defaults,T};
    const all=experiments(law);
    assert.equal(all.length,count);
    const points=(extra={},inverse=false,show=true)=>series([law],{...s,...extra},inverse,show).traces[0].samples;
    assert.equal(points().length,n);
    assert.equal(points({T:T+.01}).length,0);
    assert.equal(points({stressMax:1}).length,0);
    assert.equal(points({},true).length,0);
    assert.equal(points({},false,false).length,0);
    // Regression check on reported points and their units, not a refit.
    for(const o of all) assert.ok(Math.abs(calc(key,o).logRate-Math.log10(o.rate))<.61,key+' '+o.run);
  }
  assert.equal(experiments(byKey.get('di-jiang'),1473).length,11);
  assert.equal(experiments(byKey.get('anh'),1193.15).find(o=>o.run==='AF 4').rate,7.9e-6);
  assert.equal(experiments(byKey.get('wang-s1-8')).length,0);
});

test('Parameter overview keeps exact n, Q pairs together and excludes other formulations',()=>{
  const t=(zh,en)=>en;
  const {points,count,focusPoint}=overview(rows,t,'4.7_485');
  assert.deepEqual(focusPoint.rows.map(l=>l.key),['db-md','db-col','wang-s1-8']);
  assert.equal(count,rows.filter(l=>l.n && l.E && !l.enthalpy && !l.expSlope).length);
  assert.equal(new Set(points.map(p=>p.key)).size,points.length);
  assert.ok(points.every(p=>p.n>=1 && p.n<=25 && p.Q>=0 && p.Q<=1100));
  assert.equal(overview(select('qz-gss opx-r1473 opx-dis brg-diff brg-3.5 dol-ltp'),t).count,0);
});

test('RIS deduplicates sources and preserves each author and DOI',()=>{
  const ids=rows.flatMap(l=>l.refs);
  const records=referenceRIS(ids).trim().split(/ER  -\s*/).filter(Boolean);
  assert.equal(records.length,bibliography.length);
  for(const b of bibliography) {
    const {doi,authors,year,title}=b;
    const matches=records.filter(r=>r.includes('UR  - '+referenceURL(b)+'\r\n'));
    assert.equal(matches.length,1,identifier(b));
    if(doi) assert.ok(matches[0].includes('DO  - '+doi+'\r\n'));
    else assert.ok(!matches[0].includes('DO  - '));
    const [r]=matches;
    assert.ok(r.startsWith('TY  - ') && r.includes('TI  - '+title) && r.includes('PY  - '+year));
    assert.ok(authors.length>0 && authors.every(a=>r.includes('AU  - '+a+'\r\n')));
  }
});

test('Shared plots round-trip without unrelated inputs and reject invalid URL parameters',()=>{
  for(const q of ['example=fo-li26','example=olcpx-10','example=pl-diff','example=pl-bai24','example=amp-wang','example=wang-s1-2&view=stress&T=1050.15',
    'laws=ol-dis%2Cqt-hirth&points=0&P=1.1&stress=120&f=400']) {
    assert.equal(restoreComparison(q),true);
    assert.equal(comparisonHash(),'#flow-law?'+q);
  }
  for(const [mineral,s] of Object.entries(mapDefaults)) {
    compareMap({mineral,...s,rows:[{secret:123}],contours:true});
    const hash=comparisonHash();
    assert.doesNotMatch(hash,/secret|rows|contours/);
    assert.ok(restoreComparison(hash.split('?')[1]));
    assert.equal(comparisonHash(),hash);
  }
  const last=comparisonHash();
  for(const q of ['example=unknown','laws=ol-dis,ol-dis','laws=ol-dis&T=Infinity','laws=ol-dis&stress=0',
    'laws=ol-dis&stressMin=500&stressMax=500','laws=ol-dis&TMin=500&TMax=500.01','laws=amp&cpxP=.5',
    'laws=jadeite,ol-dis,ol-gbs,qz-ic,amp,gab','laws=unknown','laws=__proto__','laws=amp&T=']) {
    assert.equal(restoreComparison(q),false);
    assert.equal(comparisonHash(),last);
  }
});

test('Hansen (1982) conversions keep the pooled Westerly fit separate',()=>{
  for(const [key,A,n,Q] of [
    ['gr-h82-dry',2.6e-9,3.4,33.3],['gr-h82-wet',2e-4,1.9,33.6],
    ['qt-h82-dry',2.5e-7,2.3,26],['dior-h82',.035,2.3,50.6]
  ]){
    const s={T:1033.15,stress:500};
    close(rate(key,s),A*500**n*Math.exp(-Q*4184/(8.314*s.T)));
    assert.equal(calc(key,s).P,1);
  }
  assert.notEqual(byKey.get('granite').n,byKey.get('gr-h82-dry').n);
  assert.equal(rows.filter(l=>l.refs[0]==='H82').length,5);
});

test('Tokle et al. Fig. 15 refits and Hufford et al. glide invert in log space',()=>{
  const s={T:623.15,stress:45};
  close(rate('ms-power',s),2e-40*45**25*Math.exp(-45000/(8.314*s.T)));
  for(const [key,C,a,Q] of [
    ['ms-exp',1e-12,.5,47],['bt-easy',4e-9,.41,82],
    ['bt-hard',2e-12,.41,82],['msch-x45z',6e-15,.15,89]
  ]) {
    const expected=C*45**2*Math.exp(a*45-Q*1000/(8.314*s.T));
    close(rate(key,s),expected);
    close(10**calc(key,{...s,exponent:Math.log10(expected)},true).logStress,45);
    assert.ok(Number.isFinite(calc(key,{...s,stress:4000}).logRate));
  }
  close(rate('gl-glide',{T:948,stress:1059}),3.6778328775489768e-6); // LH116
  close(10**calc('gl-glide',{T:948,exponent:Math.log10(3.6778328775489768e-6)},true).logStress,1059);
  assert.equal(calc('gl-glide',{stress:22001}).inactive,true);
  assert.equal(termUnits(byKey.get('gl-glide')),'s⁻¹');
  const {crossings}=series(select('gl gl-glide'),{...defaults,T:923,stressMin:100,stressMax:4000},false);
  assert.equal(crossings.length,1);
  const at={T:923,stress:10**crossings[0].x};
  close(rate('gl',at),rate('gl-glide',at));
});

test('DD05 sample classes share only matching dislocation terms and use Pa-based A',()=>{
  const fits=Object.values(mapRuns).filter(f=>f.map==='an-di');
  assert.equal(fits.length,13);
  assert.equal(new Set(fits.map(f=>f.laws[1])).size,8);
  assert.ok(!byKey.get('dd05-anw').map);
  const model=creep({mineral:'an-di',T:1423,run:'an50di35w'});
  for(const T of [1323,1423,1523]){
    const {rates,criticalStress}=model.at(T,150);
    close(rates[0],.128*150e6*Math.exp(-316000/(8.314*T)));
    close(rates[1],1.54e-17*(150e6)**3.97*Math.exp(-556000/(8.314*T)));
    const [a,b]=model.at(T,criticalStress).rates;
    close(a,b);
  }
  assert.deepEqual(readSamples('Temperature_K,Stress\n1323,80','map','an-di'),[[1323,80]]);
  assert.throws(()=>readSamples('GrainSize,Stress\n1423,80','map','an-di'));
});

test('Blueschist neck-length fields close and contours trace the dominant mechanism',()=>{
  for(const T of [623.15,723.15,823.15,923.15,973.15]){
    const m=creep({mineral:'blueschist',T});
    let area=0;
    for(const [i,{polygon,contours}] of m.regions.entries()){
      for(const [k,[x,y]] of polygon.entries()){
        const [u,v]=polygon[(k+1)%polygon.length];
        area+=(x*v-y*u)/2;
      }
      for(const {hits,level} of contours) for(const [x,y] of hits) {
        const {rates}=m.at(10**x,10**y);
        close(rates[i],10**level);
        close(Math.max(...rates),rates[i]);
      }
    }
    close(area,5*Math.log10(4000));
    const L=m.at(1,100).criticalNeck;
    const [a,b,c]=m.at(L,100).rates;
    close(a,Math.max(b,c));
  }
  assert.deepEqual(readSamples('NeckLength,EquivalentStress\n2.2,330','map','blueschist'),[[2.2,330]]);
  assert.throws(()=>readSamples('GrainSize,Stress\n2.2,330','map','blueschist'));
});
