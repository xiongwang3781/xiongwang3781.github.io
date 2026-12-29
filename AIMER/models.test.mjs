// Run from repository root with node --test AIMER/models.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import {creep, fabric, strain, readSamples} from './models.mjs';

const near = (value, expected) => assert.ok(Math.abs(value-expected) <= 1e-10 * (Math.abs(expected)||1), `${value} vs ${expected}`);

test('Reference dry olivine rates at 1223 K and 1.5 GPa, including all three regions',()=>{
  const {at}=creep({T:1223,P:1.5});
  const probe=at(200,10);
  [1.975060163775277e-15,1.3228614153391085e-14,8.772540201942946e-16].forEach((v,i)=>near(probe.rates[i],v));
  near(probe.total,1.6080928337360657e-14);
  assert.deepEqual([at(1,.1),probe,at(10000,100)].map(p=>p.dominant),[0,1,2]);
  const higher=creep({T:1223,P:2.5}).at(200,10);
  near(higher.rates[0]/probe.rates[0],Math.exp(-6000/(8.314*1223)));
});

test('Map polygons cover the log domain and contours represent the fastest rate',()=>{
  for(const T of [800,1223,1800]) for(const P of [0,1.5,6]){
    const {regions,at}=creep({T,P});
    let area=0;
    for(const {polygon,contours} of regions){
      polygon.forEach(([x,y],i)=>{
        const [u,v]=polygon[(i+1)%polygon.length];
        area+=(x*v-u*y)/2;
      });
      for(const {hits,level} of contours) for(const [x,y] of hits){
        near(Math.max(...at(10**x,10**y).rates),10**level);
      }
    }
    near(area,12);
  }
});

test('Axial means wrap at 180°, orthogonal pairs have no mean, uniform diameters stay binned',()=>{
  const f=fabric([[5,179],[10,1],[3,0],[4,180]],4,10);
  near(f.direction,0);
  near(f.median,4.5);
  assert.equal(f.angles[0],3);
  const g=fabric([[15,0],[15,90]],8,15);
  assert.equal(g.direction,null);
  assert.equal(g.widths.reduce((a,b)=>a+b),2);
});

test('Shear principal stretches, signed angle, and constant-area shortening',()=>{
  const simple=strain(1,0);
  near(simple.major,(1+Math.sqrt(5))/2);
  near(simple.angle,31.71747441146);
  near(strain(-1,0).angle,-simple.angle);
  const pure=strain(0,50);
  near(pure.ratio,4);
  near(pure.angle,0);
  assert.equal(strain(0,0).angle,null);
  const both=strain(2,35);
  near(both.major*both.minor,1);
  near(both.h,1.3);
});

test('Read CSV, TSV and original column names. Reject invalid units, blank cells and range errors',()=>{
  assert.deepEqual(readSamples('Location\tStress\tGrainSize\r\nA\t3.2\t10','map'),[[10,3.2]]);
  assert.deepEqual(readSamples('diameter_um,angle_deg\n100,180','grains'),[[100,180]]);
  for(const s of ['0,1','3,','2,1e9','size_mm,stress\n1,3','1,0.01',''] )assert.throws(()=>readSamples(s,'map'));
  assert.throws(()=>readSamples('1,0\n2,181','grains'),/^Error: 2$/);
});

import {envelope,pole,readCtf} from './research.mjs';

test('Moho discontinuity, geothermal endpoints, force and fault regimes',()=>{
  const config={moho:35,base:130,tm:600,friction:.6,pore:.4,exponent:-15,mode:'normal'};
  const {rows,force,transition}=envelope(config);
  assert.equal(rows.length,132);
  near(rows[0].strength,0);
  near(rows[35].temp,600);
  near(rows[36].temp,600);
  near(rows.at(-1).temp,1350);
  near(rows.at(-1).lith,9.81*(35*2.8+95*3.3));
  near(rows[36].lith,rows[35].lith);
  assert.ok(rows[35].strength!==rows[36].strength);
  assert.ok(transition.z>0&&transition.z<35);
  const other=envelope({...config,mode:'reverse'});
  assert.ok(other.force>force);
  near(other.rows[1].strength/rows[1].strength,(Math.sqrt(1.36)+.6)**2);
  near(force,rows.reduce((a,r,i)=>a+r.strength*([0,35,36,131].includes(i)?.5:1),0)/1000);
});
test('Bunge axes, hemisphere folding and equal-area projection',()=>{
  near(pole([0,0,0],0)[0],1);
  near(pole([0,0,0],1)[1],1);
  near(pole([90,90,0],2)[0],1);
  near(pole([0,90,0],2)[1],-1);
  near(pole([0,60,0],2)[1],-Math.SQRT1_2);
  near(pole([0,120,0],2)[1],Math.SQRT1_2);
});
test('EBSD accepts Channel 5 CTF only, including uppercase extensions and Windows line endings',async()=>{
  const scan='Channel Text File\r\nXCells\t12\r\n';
  for(const name of ['example.ctf','EXAMPLE.CTF']){
    assert.equal(await readCtf({name,text:async()=>scan}),scan);
  }
  for(const name of ['sample.ang','sample.csv','sample.ctf.txt','ctf']){
    await assert.rejects(readCtf({name,text:async()=>scan}),/^Error: ctf$/);
  }
  for(const content of ['# GRID: SqrGrid','phi1,Phi,phi2','Channel Text FileX','']){
    await assert.rejects(readCtf({name:'misnamed.ctf',text:async()=>content}),/^Error: ctf$/);
  }
});

import {runs} from './olivine.mjs';
import {readRun} from './research.mjs';
import {vpscFigure} from './figures.mjs';
test('VPSC8 ex09 and simple shear match solver endpoints and preserve mode fractions',()=>{
  runs.forEach((series,path)=>series.forEach((data,i)=>{
    assert.equal(data.length,26);
    near(data.at(-1)[1],[[15.349,26.595],[12.223,19.584]][path][i]);
    const head='Evm,Svm,STRAIN,AVACS,MODE1,MODE2,MODE3'+(i?'':',MODE4,MODE5');
    assert.deepEqual(readRun([head,...data].join('\n')),data);
    const svg=vpscFigure(series,i,25,zh=>zh,!!path);
    assert.doesNotMatch(svg,/NaN|undefined/);
    assert.match(svg,/>M4</);
    assert.equal(svg.includes('>M2<'),!i);
  }));
  assert.throws(()=>readRun('Evm,Svm,STRAIN,AVACS,MODE1,MODE2,MODE3\n0,4,0,3,1,0,0\n0.1,6,0.1,3,1,1,1'));
});

test('Quartz GSS and intracrystalline fits at 1323 K, d = 3 μm, σ = 100 MPa',()=>{
  const config={mineral:'quartz', T:1323, f:300};
  const model=creep(config);
  assert.equal(model.pressure,.3);
  assert.deepEqual(model.laws.map(l=>l.id),['gss','intracrystalline']);
  const {rates}=model.at(3,100);
  near(rates[0],9.10775678216683e-9);
  near(rates[1],8.553435445974576e-7);
  const halved=creep({...config,f:150}).at(3,100);
  near(halved.rates[0],rates[0]);
  near(halved.rates[1],rates[1]/2);
  near(model.at(6,100).rates[0],rates[0]/4);
  assert.throws(()=>creep({...config,f:0}), RangeError);
});

test('Dry and wet anorthite use independent calibrations and no variable pressure',()=>{
  const config={mineral:'plagioclase',T:1323};
  for(const [water,diff,disl] of [['dry',1.697823502292218e-6,1.3024543072701612e-7],
                                 ['wet',3.6013035592451846e-5,3.4987485336189213e-6]]){
    const model=creep({...config,water});
    assert.equal(model.pressure,.3);
    assert.deepEqual(model.laws.map(l=>l.id),['diffusion','dislocation']);
    const {rates,total}=model.at(3,100);
    near(rates[0],diff);
    near(rates[1],disl);
    near(total,diff+disl);
    near(model.at(6,100).rates[0],diff/8);
    near(model.at(6,100).rates[1],disl);
  }
});

test('Two-mechanism maps cover the full domain and contours match the fastest rate',()=>{
  for(const config of [{mineral:'quartz',f:1},{mineral:'quartz',f:300},
                       {mineral:'plagioclase',water:'wet'},{mineral:'plagioclase',water:'dry'}]){
    for(const T of [800,1323,1800]){
      const {regions,at}=creep({...config,T});
      let area=0;
      assert.equal(regions.length,2);
      for(const [index,{polygon,contours}] of regions.entries()){
        polygon.forEach(([x,y],i)=>{
          const [u,v]=polygon[(i+1)%polygon.length];
          area+=(x*v-u*y)/2;
          const {rates}=at(10**x,10**y);
          assert.ok(rates[index]>=Math.max(...rates)*(1-1e-10));
          if((x>0 && x<4)||(y>-1 && y<3))near(rates[0],rates[1]);
        });
        for(const {hits,level} of contours) for(const [x,y] of hits){
          near(Math.max(...at(10**x,10**y).rates),10**level);
        }
      }
      near(area,16);
    }
  }
  assert.deepEqual(readSamples('3,600','map','plagioclase'),[[3,600]]);
  assert.throws(()=>readSamples('3,600','map'));
  assert.throws(()=>readSamples('3,1001','map','plagioclase'));
});

test('Hot-pressed clinopyroxene uses both terms from the mixed fit',()=>{
  const model=creep({mineral:'clinopyroxene',T:1473});
  const {rates}=model.at(8,100);
  near(rates[0],3.4011802284896422e-6);
  near(rates[1],1.77159216963761e-7);
  assert.equal(model.at(8,100).dominant,0);
  assert.equal(model.at(8,500).dominant,1);
  assert.equal(model.pressure,null);
});

test('Bridgmanite combines lattice and grain boundary diffusion, with both D111 fits',()=>{
  for (const [n,expected] of [[3,3.2751420602566877e-16],[3.5,4.198202979301688e-18]]) {
    const model=creep({mineral:'bridgmanite',n,T:1900});
    const {rates}=model.at(3000,.1);
    near(rates[0],1.1030995658522857e-16);
    near(rates[1],expected);
    assert.equal(model.pressure,25);
    assert.equal(model.at(3000,.1).dominant,n===3?1:0);
    for (const [x,y] of model.regions[1].polygon.slice(0,-2)) {
      const [diff,dis]=model.at(10**x,10**y).rates;
      near(diff,dis);
    }
    for(const region of model.regions)for(const {hits,level} of region.contours)for(const [x,y] of hits){
      assert.ok(x>=0 && x<=4 && y>=-3.000001 && y<=3.000001);
      near(Math.max(...model.at(10**x,10**y).rates),10**level);
    }
  }
  assert.throws(()=>creep({mineral:'bridgmanite',T:1800}),RangeError);
  assert.throws(()=>creep({mineral:'bridgmanite',T:1900,n:4}),RangeError);
  assert.deepEqual(readSamples('3000,0.001','map','bridgmanite'),[[3000,.001]]);
  assert.throws(()=>readSamples('3000,0.001','map','quartz'));
});
