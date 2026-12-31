import test from 'node:test';
import assert from 'node:assert/strict';
import {flowLaws,byKey,rankedLaws,publicationYear,derivation,evaluate,initialConditions} from './flow-laws.mjs';
import {series,curveCSV,parameterCSV,chart} from './flow-plot.mjs';
import {quartzRuns,experiments} from './flow-samples.mjs';
import {reviewRows,names,resolvedStatus} from './flow-review.mjs';
import {reading,sources,referenceRIS} from './sources.mjs';
import {quartzSVG,quartzCSV,reviewCSV} from './flow-evidence.mjs';
import {restoreComparison,comparisonHash} from './flow-ui.mjs';

test('Ranking keeps tied fits, distinct water variables and earlier versions on demand',()=>{
  const latest=rankedLaws(flowLaws), all=rankedLaws(flowLaws,false);
  assert.equal(all.length,flowLaws.length);
  for(const rows of [all,latest])
    assert.ok(rows.every((law,i)=>!i||publicationYear(law)<=publicationYear(rows[i-1])));
  const keys=latest.map(l=>l.key);
  assert.ok(latest.every(l=>derivation(l)==='fit'));
  for(const key of ['qz-low','qz-high','ol-dis','ol-WH23-1','ol-f-dis','qt-ghosh','mo-50','mo-75','pl-diff','pl-dis','pl-bai24',
    'fo-li26','olcpx-10','olcpx-30','olcpx-50'])
    assert.ok(keys.includes(key),key);
  for(const key of ['ol-HK03-1','qt-ghosh-r092','wang-s1-1']) {
    assert.ok(!keys.includes(key));
    assert.ok(all.some(l=>l.key===key));
  }
  assert.match(parameterCSV(latest),/publication_year/);
});

test('Ji tables retain page and group numbers without inserting review rows into calculations',()=>{
  assert.deepEqual([2,3].map(i=>reviewRows.filter(o=>o.table===i).length),[91,36]);
  assert.equal(new Set(reviewRows.map(o=>o.id)).size,127);
  for(const o of reviewRows) {
    assert.ok(names[o.name]&&o.A>0&&o.n>0&&o.Q>0&&o.author);
    assert.ok(!byKey.has(o.id));
    if(o.law)assert.ok(byKey.has(o.law),o.id);
    if(o.status==='primary'||o.status==='partial'){
      const l=byKey.get(o.law);
      assert.ok(o.citations.some(c=>c.toLowerCase()===sources[l.refs[0]].doi.toLowerCase()),o.id);
      assert.equal(l.E,o.Q,o.id);
    }
  }
  const row=id=>reviewRows.find(o=>o.id===id);
  assert.equal(row('2.52').label,'En');
  assert.equal(byKey.get(row('2.52').law).material,'jd');
  assert.equal(byKey.get(row('2.74').law).A,1.1e5);
  assert.equal(byKey.get(row('2.83').law).A,90);
  assert.equal(byKey.get(row('2.20').law).n,2.61);
  assert.equal(row('3.36').status,'duplicate');
  assert.equal(row('3.28').law,row('3.36').law);
  assert.equal(byKey.get(row('3.28').law).V,27.2);
  const csv=reviewCSV(reviewRows).trim().split('\r\n');
  assert.equal(csv.length,128);
  assert.ok(csv.slice(1).every(s=>s.endsWith('"false"')));
});

test('Tana Eq. 4 uses fugacity in MPa, independently of confining pressure',()=>{
  const s={...initialConditions,T:1173.15,f:1500,stress:125,P:2};
  for(const [key,A,r] of [['qt-ghosh',1.56e-9,1],['qt-ghosh-r092',2.83e-9,.92]]) {
    const l=byKey.get(key);
    const point=evaluate(l,s);
    const rate=A*125**2*1500**r*Math.exp(-110000/(8.314*s.T));
    assert.ok(Math.abs(10**point.logRate/rate-1)<1e-12);
    assert.equal(point.P,1);
    assert.equal(point.f,1500);
  }
  assert.equal(experiments(byKey.get('qt-ghosh')).length,22);
  assert.equal(experiments(byKey.get('qt-ghosh-r092')).length,0);
  const data=series([byKey.get('qt-ghosh')],{...s,stressMin:15,stressMax:500},false);
  assert.equal(data.traces[0].samples.length,9);
  assert.equal(curveCSV(data).match(/"experiment"/g).length,9);
});

test('Orléans scatter plots and exports preserve source, treatment and correction',()=>{
  assert.equal(quartzRuns.length,66);
  assert.equal(quartzRuns.filter(o=>o.ref==='G24').length,30);
  assert.ok(quartzRuns.every(o=>o.T>=1023.15&&o.T<=1173.15&&o.P===1&&o.rate>0&&o.stress>0));
  assert.ok(!quartzRuns.some(o=>o.run==='OR116'));
  for(const [temp,size] of [[900,47],[850,11],[800,4],[750,4]]) {
    const rows=quartzRuns.filter(o=>o.T===temp+273.15);
    assert.equal(rows.length,size);
    for(const t of [zh=>zh,(_,en)=>en]) {
      const svg=quartzSVG(rows,temp,t,false,true);
      assert.equal(svg.match(/<title>/g).length,size);
      assert.doesNotMatch(svg,/undefined|NaN|Infinity/);
      assert.ok(svg.includes(reading.G24c.doi));
    }
  }
  const csv=quartzCSV(quartzRuns);
  assert.equal(csv.trim().split('\r\n').length,67);
  assert.match(csv,/OR86.*"2a"/);
  assert.match(csv,/OR94.*"2b"/);
  assert.equal(csv.split(reading.G24c.doi).length-1,30);
  const ris=referenceRIS(['G22',...Object.keys(reading)]);
  for(const b of [sources.G22,...Object.values(reading)])assert.ok(ris.includes('DO  - '+b.doi));
});

test('Moghadam Table 2 uses natural logs and clips curves in both directions',()=>{
  const keys=['mo-di','mo-75','mo-50','mo-jd'];
  const laws=keys.map(k=>byKey.get(k));
  assert.deepEqual(laws.map(l=>l.A),[-29.6,-10.3,-4.7,3.5].map(Math.exp));
  const s={...initialConditions,T:1273.15,stress:35,stressMin:35,stressMax:2800,exponent:-5};
  for(const l of laws) {
    assert.ok(evaluate(l,s).inactive);
    assert.ok(evaluate(l,{...s,stress:600,T:850}).inactive);
    assert.ok(evaluate(l,{...s,stress:2800}).inactive);
  }
  for(const inverse of [false,true]) {
    const data=series(laws,s,inverse);
    for(const {points,law} of data.traces) {
      assert.ok(points.length>0);
      assert.ok(points.every(({p})=>p.T>=law.temperature[0]&&p.T<=law.temperature[1]&&
        10**p.logStress>=law.stress[0]-1e-8&&10**p.logStress<=law.stress[1]+1e-8));
    }
    for(const text of [chart(data,s,zh=>zh,{poster:true}),curveCSV(data)])
      assert.doesNotMatch(text,/undefined|NaN|Infinity/);
  }
});

test('Di25Jd75 fails to reproduce all six Table 1 steps and stays out of the model',()=>{
  const row=reviewRows.find(o=>o.id==='2.55');
  assert.equal(row.status,'conflict');
  assert.equal(row.law,null);
  assert.ok(!byKey.has('mo-25'));
  const observations=[[908,1481,1.6e-5],[1012,305,5e-6],[1009,1203,8.5e-5],
    [998,265,1.1e-6],[982,590,2e-5],[1117,293,5.2e-6]];
  for(const [T,stress,rate] of observations) {
    const pred=Math.exp(4.3)*stress**row.n*Math.exp(-1000*row.Q/(8.314*(T+273.15)));
    assert.ok(pred/rate>1500&&pred/rate<9850);
  }
});

test('New comparison presets have stable shareable links',()=>{
  for(const key of ['qt-ghosh','qt-koch-wet','mo-di','qt-hansen','grt-wj-alm','gab-he-hot','salt-fr-cool']) {
    assert.ok(restoreComparison('example='+key));
    assert.equal(comparisonHash(),'#flow-law?example='+key);
  }
});

test('Follow-up keeps the 94 source rows distinct from model, shear and related evidence',()=>{
  const batch=reviewRows.filter(o=>o.locator);
  const resolved=batch.filter(o=>resolvedStatus.has(o.status));
  assert.equal(batch.length,94);
  assert.equal(batch.filter(o=>o.name==='石英').length,26);
  assert.deepEqual(resolved.map(o=>o.id),[
    '2.04','2.09','2.34','2.35','2.37','2.61','2.62','2.63','2.65','2.66','2.76','2.77',
    '3.02','3.04','3.05','3.26','3.27','3.30'
  ]);
  for(const o of batch) {
    assert.ok(o.notes.every(Boolean)&&o.notes.length===2);
    if(o.evidenceURL) assert.match(o.evidenceURL,/^https:\/\//);
    if(o.status==='special') assert.equal(o.law,null);
    else if(resolvedStatus.has(o.status)) assert.ok(byKey.has(o.law));
    if(o.status==='checked') {
      const l=byKey.get(o.law);
      assert.equal(l.n,o.n);
      assert.equal(l.E,o.Q);
      assert.ok(Math.abs(o.A/l.A-1)<.001);
    }
  }
  const csv=reviewCSV(batch);
  assert.match(csv,/additional_evidence_url/);
  assert.equal(csv.split('"incomplete"').length-1,76);
  assert.equal(csv.split('"equation located"').length-1,18);
  const q=reviewRows.find(o=>o.id==='2.04');
  const law=byKey.get(q.law);
  assert.equal(q.A,.316);
  assert.equal(law.A,.035);
  assert.equal(law.E,41.3*4.184);
  assert.ok(evaluate(law,{...initialConditions,T:833.15}).inactive);
  assert.equal(derivation(byKey.get('qt-li')),'inversion');
  assert.equal(byKey.get('salt-fr-hot').E,227);
  for(const key of ['salt-fr-hot','salt-fr-cool'])
    assert.ok(evaluate(byKey.get(key),{...initialConditions,T:748.15}).inactive);
});

test('Chopra Table 4.3 separates wet dunite samples and relaxation from constant-rate fits',()=>{
  for(const [id,logA,n,Q] of [['2.76',2.62,4.48,498],['2.77',3.98,3.35,444],['2.68',3.88,2.44,386]]) {
    const o=reviewRows.find(r=>r.id===id), l=byKey.get(o.law);
    assert.ok(l.refs.includes('Ch80'));
    assert.deepEqual([l.A,l.n,l.E,l.fixedP],[10**logA,n,Q,.3]);
    assert.ok(Math.abs(o.A/l.A-1)<.001);
  }
});

test('Wang & Ji Eq. 3 is invariant under the GPa to MPa and J to kJ conversions',()=>{
  for(const [id,mu,tm] of [['alm',93,1540],['grs',106,1522],['pyr',98,1670],['sps',96,1470],['uv',85,1560]]) {
    const l=byKey.get('grt-wj-'+id);
    const review=reviewRows.find(o=>o.law===l.key);
    assert.equal(review.status,'derived');
    assert.ok(Math.abs(review.A-l.A)<1 && Math.abs(review.Q-l.E)<.5);
    for(const T of l.temperature){
      const p=evaluate(l,{...initialConditions,T,stress:150});
      const original=Math.exp(40.1-32*tm/T)*(.15/mu)**3;
      assert.ok(Math.abs(10**p.logRate/original-1)<1e-12);
    }
  }
});

test('He et al. Table 2 keeps 15 observed rates and separate stress and temperature windows',()=>{
  for(const [key,n,Q,count] of [['gab-he-mid',6.4,720,7],['gab-he-hot',4.1,699,8]]) {
    const l=byKey.get(key);
    assert.deepEqual([l.n,l.E,l.refs[0]],[n,Q,'He03']);
    const points=experiments(l);
    assert.equal(points.length,count);
    for(const o of points) {
      const p=evaluate(l,{...initialConditions,...o});
      assert.equal(p.P,o.P);
      assert.ok(Math.abs(p.logRate-Math.log10(o.rate))<.5,o.run);
    }
    assert.ok(evaluate(l,{...initialConditions,T:1248.15,stress:600}).inactive);
  }
  assert.equal(byKey.get('gab').E,644);
});
