import {test} from 'node:test';
import assert from 'node:assert/strict';
import {slyRows,slyCSV,slyFigure,slyStress} from './flow-sly.mjs';
import {xrd,xrdCSV} from './piezo-diffraction.mjs';

test('Sly Table 2 distinguishes reference stress and all four models of the same indents',()=>{
  assert.equal(slyRows.length,72);
  assert.equal(new Set(slyRows.map(r=>[r.model,r.phase,r.C].join())).size,72);
  assert.ok(slyRows.every(r=>r.mean>0&&r.sd>0));
  assert.deepEqual(slyRows.filter(r=>r.C===23&&r.phase==='Orthoclase').map(r=>r.mean),[8.15,8.14,4.89,3.65]);
  assert.deepEqual(slyRows.at(-1),{model:3,phase:'Quartz',C:500,mean:4.02,sd:.3});
  assert.equal(slyCSV().split('"reference"').length-1,18);
  const plots=Array.from({length:16},(_,i)=>slyFigure(Math.floor(i/4),i%4));
  assert.equal(plots.splice(4,1)[0],'Fig. 4');
  assert.deepEqual(plots,Array.from({length:15},(_,i)=>'Fig. S'+(i+1)));
});

test('Sly Eq. 3 round trip with GPa, kJ/mol and Kelvin on the physical branch',()=>{
  for(const p of [.5,1]) for(const q of [1,2]) {
    const pars={logA:0,H:500,peierls:10,p,q,logRate:-2};
    const stress=slyStress(585.65,pars);
    assert.ok(stress>0&&stress<10);
    assert.ok(slyStress(773.15,pars)<stress);
    const rate=stress**2*Math.exp(-500000/(8.314462618*585.65)*(1-(stress/10)**p)**q);
    assert.ok(Math.abs(rate-.01)<1e-13);
    assert.equal(slyStress(300,{...pars,logRate:2}),10);
    assert.equal(slyStress(300,{...pars,logRate:3}),null);
    assert.throws(()=>slyStress(0,pars),RangeError);
  }
});

test('Goddard S2 and S3 match on sample and reflection with signed values and gaps retained',()=>{
  assert.equal(xrd.length,60);
  assert.equal(new Set(xrd.map(r=>r.run)).size,7);
  assert.equal(new Set(xrd.map(r=>[r.run,r.sample,r.hkl].join())).size,60);
  assert.equal(xrd.filter(r=>r.phase==='Opx').length,21);
  assert.equal(xrd.filter(r=>r.run===409&&r.sample==='Mix-Top'&&r.hkl==='{610}')[0].peak,2910);
  assert.equal(xrd.find(r=>r.run===508&&r.sample==='Mix'&&r.hkl==='{131}').mean,-50);
  assert.ok(xrd.every(r=>r.run!==502||r.sample!=='Mix'||r.phase==='Opx'));
  assert.equal(xrdCSV().trim().split('\n').length,61);
});
