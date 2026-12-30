import test from 'node:test';
import assert from 'node:assert/strict';
import {flowLaws,byKey,rankedLaws,publicationYear,derivation,evaluate,initialConditions} from './flow-laws.mjs';
import {series,curveCSV,parameterCSV,chart} from './flow-plot.mjs';
import {quartzRuns,experiments} from './flow-samples.mjs';
import {reviewRows,names} from './flow-review.mjs';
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
  for(const key of ['qz-low','qz-high','ol-dis','ol-WH23-1','ol-f-dis','qt-ghosh','mo-50','mo-75'])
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
  for(const key of ['qt-ghosh','qt-koch-wet','mo-di']) {
    assert.ok(restoreComparison('example='+key));
    assert.equal(comparisonHash(),'#flow-law?example='+key);
  }
});
