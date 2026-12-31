// Run from repository root with node --test AIMER/models.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import {creep, fabric, strain, readSamples, mapDefaults} from './models.mjs';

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

test('Wet olivine reproduces the constant-content examples in HK03 Table 1, notes c and e',()=>{
  const s={mineral:'wet-olivine',T:1673,P:1,COH:1000,calibration:'HK03'};
  const {rates,total}=creep(s).at(10000,.3);
  near(rates[0],7.806090169792148e-15);
  near(rates[1],2.4748138964055293e-12);
  assert.deepEqual(rates.map(x=>+x.toPrecision(2)),[7.8e-15,2.5e-12]);
  near(total,rates[0]+rates[1]);
  assert.deepEqual(creep({...s,f:5}).at(10000,.3).rates,rates);
  for(const COH of [0,-1,NaN,Infinity,undefined]) assert.throws(()=>creep({...s,COH}),RangeError);
  assert.throws(()=>creep({...s,calibration:'unknown'}),RangeError);
  assert.throws(()=>creep({...s,P:-1}),RangeError);
});

test('WH23 ppm H/Si uses its own A and V and the tabulated water exponents',()=>{
  const s={mineral:'wet-olivine',...mapDefaults['wet-olivine']};
  const m=creep(s);
  assert.equal(s.calibration,'WH23');
  const {rates,criticalDiameter}=m.at(200,10);
  near(rates[0],1.3462561962051498e-12);
  near(rates[1],1.5653925279467125e-13);
  near(criticalDiameter,409.76181226412155);
  const doubled=creep({...s,COH:2*s.COH}).at(200,10);
  near(doubled.rates[0]/rates[0],2);
  near(doubled.rates[1]/rates[1],2**1.2);
  const deeper=creep({...s,P:s.P+1}).at(200,10);
  near(deeper.rates[0]/rates[0],Math.exp(-1900/(8.314*s.T)));
  near(deeper.rates[1]/rates[1],Math.exp(-11000/(8.314*s.T)));
  assert.equal(m.at(criticalDiameter*.99,10).dominant,0);
  assert.equal(m.at(criticalDiameter*1.01,10).dominant,1);
});

test('Orthoenstatite reproduces Bruijn & Skemer Table 1 and the 7 MPa comparison',()=>{
  const s={mineral:'orthopyroxene',...mapDefaults.orthopyroxene};
  for(const [T,constraint,C,diameter] of [
    [1473,'rheological',1.90e-6,50.481300521566666],
    [1473,'microstructural',1.42e-6,100.27097552700053],
    [1523,'rheological',7.00e-6,45.61181602484424],
    [1523,'microstructural',7.11e-6,100.37091714777925]
  ]) {
    const m=creep({...s,T,constraint});
    assert.equal(m.pressure,.45);
    near(m.at(1,1).rates[0],C);
    const point=m.at(70,7);
    near(point.rates[1],T===1473?1.0338559615265031e-10:5.163735497325793e-10);
    near(point.criticalDiameter,diameter);
    const boundary=m.at(diameter,7);
    near(boundary.rates[0],boundary.rates[1]);
    near(boundary.total,2*point.rates[1]);
    assert.equal(point.dominant,constraint==='rheological'?1:0);
  }
  assert.throws(()=>creep({...s,T:1500}),RangeError);
  assert.throws(()=>creep({...s,constraint:'unknown'}),RangeError);
});

test('Orthoenstatite Fig. 3 contours follow the sum through both mechanism fields',()=>{
  for (const T of [1473,1523]) for (const constraint of ['rheological','microstructural']) {
    const {regions,at}=creep({mineral:'orthopyroxene',T,constraint});
    const contours=regions.flatMap(r=>r.contours);
    assert.deepEqual(contours.map(c=>c.level),[-12,-10,-8,-6,-4]);
    for (const {level,hits} of contours) {
      assert.ok(hits[0][0]===0 || Math.abs(hits[0][1]+1)<1e-10);
      near(hits.at(-1)[0],4);
      for (const [x,y] of hits) {
        assert.ok(x>=0 && x<=4 && y>=-1 && y<=3);
        near(at(10**x,10**y).total,10**level);
      }
    }
  }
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

test('Wet An60 uses the two RD04 Table 1 laws with implicit water content',()=>{
  const model=creep({mineral:'wet-an60',T:1173});
  assert.equal(model.pressure,null);
  assert.equal(model.fugacity,undefined);
  assert.deepEqual(model.laws.map(l=>l.id),['diffusion','dislocation']);
  const {at}=model;
  const {rates,total,criticalDiameter}=at(10,30);
  near(rates[0],5.8031162064063845e-8);
  near(rates[1],2.9258057081220892e-8);
  near(total,8.728921914528474e-8);
  near(at(20,30).rates[0],rates[0]/8);
  near(at(20,30).rates[1],rates[1]);
  near(at(10,60).rates[0],rates[0]*2);
  near(at(10,60).rates[1],rates[1]*8);
  near(criticalDiameter,12.564308599372708);
  const [diff,disl]=at(criticalDiameter,30).rates;
  near(diff,disl);
  assert.equal(at(10,30).dominant,0);
  assert.equal(at(20,30).dominant,1);
  assert.equal(creep({mineral:'wet-an60',T:1323}).at(10,30).dominant,1);
  assert.deepEqual(readSamples('10,30','map','wet-an60'),[[10,30]]);
});

test('En–Ol run pairs cannot cross phase fields and give equal rates at the boundary',()=>{
  for(const [mineral,run,wrong,P] of [['protoen-ol',339,512,.3],['orthoen-ol',512,339,.45]]){
    assert.throws(()=>creep({mineral,run:wrong,T:1523.15}),RangeError);
    const {at,pressure}=creep({mineral,run,T:1523.15});
    assert.equal(pressure,P);
    const d=at(6,200).criticalDiameter;
    const {rates}=at(d,200);
    near(rates[0],rates[1]);
    near(at(d*2,200).rates[0],rates[0]/8);
    near(at(d,400).rates[1],rates[1]*2**3.5);
  }
});

test('Dry and as-received diopside use their own DD05 pairs at 300 MPa',()=>{
  for(const [mineral,d] of [['diopside',67.1128333106539],['wet-diopside',57.816163824165315]]){
    const {at,pressure}=creep({mineral,T:1473});
    assert.equal(pressure,.3);
    near(at(10,100).criticalDiameter,d);
    const {rates}=at(d,100);
    near(rates[0],rates[1]);
    near(at(2*d,100).rates[0],rates[0]/8);
    assert.equal(at(d/2,100).dominant,0);
    assert.equal(at(2*d,100).dominant,1);
    for(const T of [1322,1524]) assert.throws(()=>creep({mineral,T}),RangeError);
  }
});

test('Two-mechanism maps cover the full domain and contours match the fastest rate',()=>{
  for(const config of [{mineral:'quartz',f:1},{mineral:'quartz',f:300},
                       {mineral:'wet-olivine',COH:1,P:0,calibration:'HK03'},
                       {mineral:'wet-olivine',COH:10000,P:6,calibration:'WH23'},
                       {mineral:'orthopyroxene',constraint:'rheological',contourMode:'dominant'},
                       {mineral:'orthopyroxene',constraint:'microstructural',contourMode:'dominant'},
                       {mineral:'clinopyroxene'},{mineral:'wet-an60'},
                       {mineral:'wet-albite',temps:[973,1173,1323]},
                       {mineral:'protoen-ol',temps:[1473.15,1523.15,1577.15]},
                       {mineral:'orthoen-ol',temps:[1423.15,1498.15,1548.15]},
                       {mineral:'diopside',temps:[1323,1473,1523]},
                       {mineral:'wet-diopside',temps:[1323,1473,1523]},
                       {mineral:'wet-clinopyroxene',P:.15,temps:[1373,1421]},
                       {mineral:'wet-clinopyroxene',P:.3,temps:[1373,1421]},
                       ...[10,20,30].map(opxV=>({mineral:'wet-orthopyroxene',opxV,temps:[1593.15]})),
                       {mineral:'plagioclase',water:'wet'},{mineral:'plagioclase',water:'dry'}]){
    for(const T of config.temps??(config.mineral==='orthopyroxene'?[1473,1523]:[800,1323,1800])){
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

test('Wet clinopyroxene compares independent laws at paired pressure and water fugacity',()=>{
  // Bürgmann & Dresen (2008) supplemental Table 1, rates in s⁻¹ at 1400 K.
  const mineral='wet-clinopyroxene', s={mineral,...mapDefaults[mineral]};
  for(const [P,f,diff,dis,critical] of [
    [.15,140,8.106755975557345e-7,3.463179187103884e-7,39.83320951252757],
    [.30,280,1.7862173539607656e-6,2.770543349683107e-6,25.916580930371744]
  ]) {
    const model=creep({...s,P}), probe=model.at(30,100);
    assert.equal(model.pressure,P);
    assert.equal(model.fugacity,f);
    near(probe.rates[0],diff);
    near(probe.rates[1],dis);
    near(probe.criticalDiameter,critical);
    near(model.at(critical,100).total,2*dis);
    assert.equal(probe.dominant,P===.15?0:1);
  }
  for (const bad of [{T:1372},{T:1422},{P:.2},{P:300},{P:.3,f:140}])
    assert.throws(()=>creep({...s,...bad}),RangeError);
});

test('Wet orthopyroxene reproduces the Boneh et al. Table S1 scenarios at 80 MPa',()=>{
  const mineral='wet-orthopyroxene',s={mineral,...mapDefaults[mineral]};
  for(const [opxV,E,dis,critical] of [
    [10,600,3.363454769180084e-5,8.01833961903831],
    [20,597,1.3088589192625557e-6,23.661850093178302],
    [30,594,5.09330967144462e-8,69.82532250226542]
  ]){
    const model=creep({...s,opxV}), rx=model.at(20,80), relict=model.at(2000,80);
    assert.equal(model.pressure,4.6);
    assert.equal(model.fugacity,100000);
    assert.equal(model.laws[1].E,E);
    near(rx.rates[0],2.167449291293148e-6);
    near(rx.rates[1],dis);
    near(rx.criticalDiameter,critical);
    assert.equal(rx.dominant,opxV===10?1:0);
    near(relict.rates[0],rx.rates[0]*1e-6);
    near(relict.rates[1],dis);
    near(model.at(critical,80).total,2*dis);
  }
  for (const bad of [{opxV:0},{opxV:15},{opxV:undefined},{P:.3},{f:100},{T:1320}])
    assert.throws(()=>creep({...s,...bad}),RangeError);
});

test('Calcite Table 5 predictions for published fine and coarse experiments, and a mixed probe',()=>{
  const s={mineral:'calcite',T:1073,XMg:.00925};
  const fine=creep({...s,XMg:.07}).at(14.55,50.4); // Herwegh et al., Mgcc-60_cd-77
  near(fine.total,1.474130711653252e-5);
  assert.equal(fine.coarseRate,0);
  const {at,pressure}=creep(s), coarse=at(272,42); // Rutter, run 37
  assert.equal(pressure,null);
  near(coarse.total,1.51699622934647e-5);
  near(coarse.coarseRate,1.516965511070036e-5);
  assert.equal(coarse.fineRate,0);
  const probe=at(50,15);
  near(probe.rates[0],1.7661822344317638e-8);
  near(probe.fineRate,3.1093390132187834e-9);
  near(probe.coarseRate,1.1242670630922823e-8);
  near(probe.rates[1],probe.fineRate+probe.coarseRate);
  near(probe.criticalStress,15.52786421983263);
  const doubled=creep({...s,XMg:s.XMg*2}).at(50,15);
  near(doubled.rates[0]/probe.rates[0],2**.8);
  near(doubled.fineRate/probe.fineRate,2**-2.7);
  near(doubled.coarseRate/probe.coarseRate,2**-.6);
  for(const bad of [{T:672},{T:1109},{XMg:0},{XMg:.0001},{XMg:.171},{XMg:undefined}])
    assert.throws(()=>creep({...s,...bad}),RangeError);
});

test('Calcite includes both dislocation terms at 30 and 200 μm, with common thermal scaling',()=>{
  const s={mineral:'calcite',...mapDefaults.calcite};
  const {at}=creep(s), cold=creep({...s,T:673});
  for(const d of [1,29.999,30,100,200,200.001,10000]){
    const probe=at(d,10);
    assert.equal(probe.fineRate>0,d<=200);
    assert.equal(probe.coarseRate>0,d>=30);
    near(cold.at(d,10).criticalStress,probe.criticalStress);
    near(cold.at(d,10).total/probe.total,Math.exp(-200000/8.314*(1/673-1/1073)));
    const [diff,dis]=at(d,probe.criticalStress).rates;
    near(diff,dis);
    assert.equal(at(d,probe.criticalStress*.999).dominant,0);
    assert.equal(at(d,probe.criticalStress*1.001).dominant,1);
  }
  assert.deepEqual(readSamples('equivalent_stress_MPa,diameter_um\n42,272','map','calcite'),[[272,42]]);
  assert.deepEqual(readSamples('粒径,等效应力\n1,5','map','calcite'),[[1,5]]);
  assert.throws(()=>readSamples('d,差应力\n20,30','map','calcite'));
  assert.throws(()=>readSamples('d,等效应力\n20,30','map','wet-clinopyroxene'));
});

test('Calcite fields cover the domain and no contour interpolates across a grain-size switch',()=>{
  for(const XMg of [.001,.00925,.07,.17]) for(const T of [673,1073,1108]){
    const {regions,at,cutoffs}=creep({mineral:'calcite',XMg,T});
    const edges=cutoffs.map(Math.log10);
    const interior=x=>edges.every(e=>Math.abs(x-e)>1e-12);
    let area=0;
    for(const {polygon,contours} of regions){
      polygon.forEach(([x,y],i)=>{
        assert.ok(x>=0 && x<=4 && y>=-1 && y<=3);
        const [u,v]=polygon[(i+1)%polygon.length];
        area+=(x*v-u*y)/2;
        if(y>-1 && y<3 && interior(x)) near(10**y,at(10**x,1).criticalStress);
      });
      for(const {hits,level} of contours){
        const left=hits[0][0],right=hits.at(-1)[0];
        assert.ok(edges.every(e=>e<=left+1e-12||e>=right-1e-12));
        for(const [i,[x,y]] of hits.entries()){
          assert.ok(y>=-1 && y<=3);
          if(interior(x)) near(Math.max(...at(10**x,10**y).rates),10**level);
          if(i>0) {
            const [u,v]=hits[i-1];
            const mid=at(10**((x+u)/2),10**((y+v)/2));
            assert.ok(Math.abs(Math.max(...mid.rates)/10**level-1)<.0001);
          }
        }
      }
    }
    near(area,16);
  }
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
