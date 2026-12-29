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

import {envelope,pole,readEuler} from './research.mjs';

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
test('Channel 5, ANG and MTEX-style tables use consistent phase and angle conventions',()=>{
  const ctf=readEuler('Channel Text File\nJobMode Grid\nPhase\tX\tY\tBands\tError\tEuler1\tEuler2\tEuler3\n0\t0\t0\t0\t0\t0\t0\t0\n2\t1\t0\t8\t0\t90\t30\t0');
  assert.equal(ctf.excluded,1);
  assert.deepEqual(ctf.phases.get(2),[[90,30,0]]);
  const ang=readEuler('# GRID: SqrGrid\n1.57079632679 0 0 0 0 10 0.9 1 0 0\n0 0 0 0 0 0 -1 1 0 0');
  near(ang.phases.get(1)[0][0],90);
  assert.equal(ang.excluded,1);
  const csv=readEuler('phi1,Phi,phi2,phase\n120,45,10,1\n110,30,0,3');
  assert.equal(csv.phases.size,2);
  assert.throws(()=>readEuler('phi1,Phi,phi2\n0,300,0'));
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
