import test from 'node:test';
import assert from 'node:assert/strict';
import {catalog, families, minerals, evaluate} from './piezometers.mjs';
import {references} from './piezo-references.mjs';
import {catalogCSV} from './piezo-ui.mjs';
import {referenceRIS} from './sources.mjs';

const entry=id=>catalog.find(e=>e.id===id);
const run=(id,...values)=>evaluate(entry(id),values);
const near=(actual,expected)=>assert.ok(Math.abs(actual-expected)<1e-7,actual+' vs '+expected);

test('all catalog entries have bilingual metadata and resolvable, unique citations',()=>{
  assert.equal(new Set(catalog.map(e=>e.id)).size,catalog.length);
  for(const e of catalog) {
    const pairs=[e.name,e.output,e.note,families[e.family],...e.phases.map(k=>minerals[k])];
    if(e.stage) pairs.push(e.stage);
    if(e.model) pairs.push(...e.model.fields.map(f=>f.label));
    for(const pair of pairs) assert.ok(pair?.length===2 && pair.every(s=>s.trim().length),e.id);
    assert.ok(e.refs.length);
    for(const key of e.refs) {
      const b=references[key];
      assert.ok(b?.title && b.year && b.authors.every(Boolean),key);
      assert.match(b.doi,/^10\.\d{4,9}\/\S+$/);
    }
  }
  assert.deepEqual(new Set(catalog.map(e=>e.family)),new Set(Object.keys(families)));
  assert.deepEqual(new Set(catalog.flatMap(e=>e.refs)),new Set(Object.keys(references)));
  assert.equal(new Set(Object.values(references).map(b=>b.doi.toLowerCase())).size,Object.keys(references).length);
});

test('calculations require complete finite values and never infer missing inputs',()=>{
  for(const e of catalog) {
    assert.equal(evaluate(e,[]),null);
    if(!e.model) { assert.equal(evaluate(e,[10]),null);continue; }
    const values=e.model.fields.map(f=>f.example);
    const result=evaluate(e,values);
    assert.deepEqual(result.warnings,[],e.id);
    assert.equal(result.outputs.length,e.model.outputs?.length??1);
    assert.ok(result.outputs.every(Number.isFinite));
    for(const bad of [NaN,Infinity,-1,'',null]) assert.equal(evaluate(e,[bad,...values.slice(1)]),null);
    if(e.id!=='raman') {
      for(const x of e.model.domain) assert.ok(Number.isFinite(evaluate(e,[x,...values.slice(1)]).outputs[0]));
      assert.equal(evaluate(e,[0,...values.slice(1)]),null);
    }
  }
});

test('grain statistics, apparatus corrections and EBSD step sizes remain distinct',()=>{
  near(run('qz-slide',10**4.22*100**(-1.59)).outputs[0],100);
  near(run('qz-fixed',10**3.91*100**(-1.41)).outputs[0],100);
  assert.equal(run('qz-fixed',8).warnings.length,1);
  near(run('qz-optical',12).outputs[0],68.850755299);
  near(run('calcite',1243*100**(-1.09)).outputs[0],100);
  near(run('perimeter-02',.5).outputs[0],87.49440947);
  near(run('perimeter-1',.5).outputs[0],93.12644057);
  assert.equal(run('perimeter-1',5).warnings.length,1);
});

test('Goddard Eq. 1 converts µm to nm and GPa to MPa, halite reproduces Barabasch Table 1',()=>{
  near(run('sg-quartz',5).outputs[0],62.67332947);
  near(run('sg-fo90',5).outputs[0],114.19478302);
  near(run('sg-fo50',5).outputs[0],91.88423415);
  assert.ok(run('sg-quartz',19).warnings.length);
  assert.equal(run('sg-halite',86).outputs[0].toFixed(2),'2.22');
});

test('Raman shifts reproduce the three signed results in Reynard & Zhong supplementary Calculation row 8',()=>{
  const expected=[404.883864,-108.05534620205429,-31.90645830499081];
  run('raman',10.78,2.73,3.74).outputs.forEach((v,i)=>near(v,expected[i]));
  run('raman',0,0,0).outputs.forEach(v=>near(v,0));
  assert.ok(run('raman',0,-1,-2).warnings.length);
  assert.ok(run('raman',12,20,22).warnings.length>=2);
});

test('unit conversions and physical domains for other methods',()=>{
  near(run('rho-calcite',1e13).outputs[0],70.794578438);
  near(run('taylor',1e12,70,.5,.3).outputs[0],10.5);
  near(run('twins',71.6).outputs[0],272.5);
  near(run('radial-xrd',.001,50).outputs[0],300);
  near(run('sedimentary',1,73,.258,.27).outputs[0],42.578003497);
  assert.equal(run('sedimentary',1,73,.5,.27),null);
});

test('exports reflect the selected entries, deduplicate shared references and use the right bibliography',()=>{
  const rows=[entry('qz-fixed'),entry('qz-slide')];
  const ris=referenceRIS(rows.flatMap(e=>e.refs),references);
  assert.equal(ris.match(/^TY  - /gm).length,2);
  assert.match(referenceRIS(['Ji21'],references),/Feldspar microboudinage/i);
  assert.match(referenceRIS(['Ji21']),/岩石圈的流变性/);
  const csv=catalogCSV(rows,(zh,en)=>en);
  assert.ok(csv.includes('RMS equivalent circle diameter D (µm)'));
  assert.equal(csv.split('\r\n').length,3);
  assert.ok(csv.includes(references.Cross17.doi));
  assert.doesNotMatch(catalogCSV(catalog,zh=>zh),/undefined|NaN/);
});
