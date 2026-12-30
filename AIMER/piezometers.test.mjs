import test from 'node:test';
import assert from 'node:assert/strict';
import {catalog, families, minerals, evaluate} from './piezometers.mjs';
import {references} from './piezo-references.mjs';
import {audit,evidenceTypes} from './piezo-audit.mjs';
import {catalogCSV} from './piezo-ui.mjs';
import {referenceRIS} from './sources.mjs';

const entry=id=>catalog.find(e=>e.id===id);
const run=(id,...values)=>evaluate(entry(id),values);
const near=(actual,expected)=>assert.ok(Math.abs(actual-expected)<1e-7,actual+' vs '+expected);

test('all catalog entries have bilingual metadata and resolvable, unique citations',()=>{
  assert.equal(new Set(catalog.map(e=>e.id)).size,catalog.length);
  assert.deepEqual(new Set(Object.keys(audit)),new Set(catalog.map(e=>e.id)));
  for(const e of catalog) {
    const {source,level,location,link}=audit[e.id];
    assert.ok(e.refs.includes(source)&&location&&evidenceTypes[level],e.id);
    if(link) assert.match(link,/^https:\/\//);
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
    assert.ok(result,e.id);
    assert.equal(result.warnings.length,['quig-tension','sg-custom'].includes(e.id)?1:0,e.id);
    assert.equal(result.outputs.length,e.model.outputs?.length??1);
    assert.ok(result.outputs.every(Number.isFinite));
    for(let i=0;i<values.length;i++) {
      for(const bad of [NaN,Infinity,'',null]) {
        const invalid=[...values];
        invalid[i]=bad;
        assert.equal(evaluate(e,invalid),null,e.id);
      }
    }
    for(const x of e.model.domain??[]) assert.ok(Number.isFinite(evaluate(e,[x,...values.slice(1)]).outputs[0]),e.id);
    if(!e.model.valid && e.id!=='raman') {
      for(const bad of [-1,0]) assert.equal(evaluate(e,[bad,...values.slice(1)]),null,e.id);
    }
  }
});

test('grain statistics, apparatus corrections and EBSD step sizes remain distinct',()=>{
  near(run('qz-slide',10**4.22*100**(-1.59)).outputs[0],100);
  near(run('qz-fixed',10**3.91*100**(-1.41)).outputs[0],100);
  assert.equal(run('qz-fixed',8).warnings.length,1);
  near(run('qz-optical',10**3.56*100**(-1.26)).outputs[0],73);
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
  assert.equal(ris.match(/^TY  - /gm).length,3);
  assert.match(referenceRIS(['Ji21'],references),/Feldspar microboudinage/i);
  assert.match(referenceRIS(['Ji21']),/岩石圈的流变性/);
  const csv=catalogCSV(rows,(zh,en)=>en);
  assert.ok(csv.includes('RMS equivalent circle diameter D (µm)'));
  assert.equal(csv.split('\r\n').length,3);
  assert.ok(csv.includes(references.Cross17.doi));
  assert.ok(csv.includes('Author abstract') && csv.includes('Table 1'));
  assert.doesNotMatch(catalogCSV(catalog,zh=>zh),/undefined|NaN/);
});

test('published forward fits invert in their own grain statistic and pressure units',()=>{
  for(const [id,B,n,stress] of [
    ['qz-blg',10**1.89,.61,600],['feldspar',55,.66,200],
    ['olivine',10**4.18,1.33,100],['opx',10**2.65,.76,250],
    ['pairs',10**3.30,1.47,40],['fs-combined',10**2.59,1.01,80],
    ['opx-pairs',10**5.01,1.96,65],['opx-combined',10**3.80,1.28,65],
  ]) near(run(id,B/stress**n).outputs[0],stress);
  for(const [id,d] of [['ol-ross',137],['sg-dry',28],['sg-wet',15]]) {
    near(run(id,d).outputs[0],100);
    assert.equal(run(id,d*100).warnings.length,1);
  }
  near(run('griggs-msc',200).outputs[0],146);
  near(run('griggs-ssa',200).outputs[0],98);
  assert.equal(run('griggs-ssa',30),null);
  near(run('sg-custom',5,42,.51).outputs[0],run('sg-quartz',5).outputs[0]);
});

test('Toriumi uses interior dislocations and matched scalings require independent reference pairs',()=>{
  near(run('sg-toriumi',15,70,.5).outputs[0],105);
  near(run('rho-interior',1e12,70,.5).outputs[0],105);
  for(const [id,p,s] of [['rho-ol',1.4,30],['rho-halite',1.3,5]]) {
    assert.ok(entry(id).model.requiresReference);
    near(run(id,1e12*2**p,1e12,s).outputs[0],s*2);
    assert.ok(run(id,1e11,1e12,200).warnings.length);
    assert.equal(run(id,1e12,0,s),null);
  }
});

test('signed quartz pressures, strains, ruby components and diamond entrapment',()=>{
  near(run('qz-206',10.78).outputs[0],404.883864);
  near(run('qz-206',0).outputs[0],0);
  assert.equal(run('qz-206',-.1),null);
  const tensile=run('quig-tension',-3.573,-3.309);
  near(tensile.outputs[0],-371.3036589);
  near(tensile.outputs[1],-387.28665051);
  assert.match(tensile.warnings[0][1],/extrapolate/);
  assert.equal(run('quig-tension',-11,-1),null);
  assert.equal(run('quig-tension',1,-1),null);
  const [p,a,c,d]=run('quig-strain',.0139,.00069).outputs;
  near(p,-(2*a+c)/3);
  near(d,c-a);
  assert.deepEqual([p,a,c,d].map(x=>Math.round(x*1000)),[-515922,656464,234839,-421625]);
  run('ruby',-1.64,-2.32).outputs.forEach((x,i)=>near(x,[0,-1000,-1000/3,-2000/3][i]));
  run('ruby',-7.6,-7.6).outputs.forEach((x,i)=>near(x,[-1000,-1000,-1000,0][i]));
  near(run('diamond',.4,1200).outputs[0],4787.272);
  assert.ok(run('diamond',.7,1200).warnings.length);
});

test('diffraction inversions and singularities',()=>{
  near(run('xrd-reflection',.001,45,60,.75).outputs[0],288);
  near(run('xrd-volume',100.2,100,50,.8).outputs[0],250);
  near(run('xrd-volume',99.8,100,50,-.8).outputs[0],250);
  near(run('xrd-gamma',-.0002,.75,.002).outputs[0],400);
  for(const h of [0,1e-14,1.1,-2.1,-.5]) assert.equal(run('xrd-volume',101,100,50,h),null);
  assert.equal(run('xrd-gamma',-.001,.8,0),null);
  assert.equal(run('xrd-gamma',.001,.8,.001),null);
});

test('Rutter Fig. 14a uses micrometres and true twin density per millimetre',()=>{
  near(run('twins-size',100,150).outputs[0],328.07);
  near(run('twins-size',100,150).outputs[0]-run('twins-size',100,22).outputs[0],21.12);
  near(run('twins-shear',100,104).outputs[0],47.448);
  assert.equal(run('twins-shear',1,104),null);
});

test('known principal stresses recovered at zero and nonzero tilt',()=>{
  const nu=.258, p=220/3, e=73, g=.27;
  const short=e*g*Math.PI/(nu*(1-2*nu)*60*p);
  near(run('stylolite-mean',short,p,e,nu,g).outputs[0],60);
  for(const [v,theta] of [[80,0],[70,30],[40,90]]) {
    const result=run('tectonic',short,3*short,v,theta,e,nu,g);
    result.outputs.forEach((x,i)=>near(x,[100,80,40,60][i]));
  }
  assert.equal(run('tectonic',2,1,70,30,e,nu,g),null);
  assert.equal(run('tectonic',.01,2,1,0,e,nu,g),null);
  assert.equal(run('tectonic',1,2,70,91,e,nu,g),null);
});

test('binomial tourmaline fit recovers analytic single-bin limit and rejects unbounded solutions',()=>{
  const single=run('boudin-tour','6,14,40',.025,.1);
  const lambda=Math.sqrt(-Math.log(.65)/12)/(1-.5/Math.cosh(2.4));
  near(single.fit.value,lambda);
  near(single.outputs[0],run('boudin-fit',lambda,.025,39,.1).outputs[0]);
  near(run('boudin-tour','6，0，26\n6\t14\t14',.025,.1).outputs[0],single.outputs[0]);
  for(const bins of ['3 1 0','2 2 1','3 0 2','6 3 3','6 1.5 5','5,,6','6 1 4\n7 two 5','0 4 6'])
    assert.equal(run('boudin-tour',bins,.025,.1),null);
  const mixed=run('boudin-tour','2 2 36\n4 8 40\n6 14 40\n8 17 36',.025,.1);
  near(mixed.fit.value,.20708640161);
  near(mixed.outputs[0],5.10794467207);
});


test('HR-EBSD imposes symmetric positive-definite stiffness and doubles only tensor shear terms',()=>{
  const matrix=entry('hr-ebsd').model.fields.at(-1).example;
  const quartz=run('quig-strain',.0139,.00069).outputs;
  const stress=run('hr-ebsd',.00695,.00695,.00069,0,0,0,matrix).outputs;
  [quartz[1],quartz[1],quartz[2],0,0,0].forEach((x,i)=>near(stress[i],x));
  const shear=run('hr-ebsd',0,0,0,.001,0,0,matrix).outputs;
  [35.4042,-35.4042,0,118.3455,0,0].forEach((x,i)=>near(shear[i],x));
  for(const bad of ['1 2',matrix.replace('7.217181445','6'),matrix.replace('86.081031445','-1')])
    assert.equal(run('hr-ebsd',0,0,0,.001,0,0,bad),null);
});

test('microboudin shear and normalized twin results retain independent stress scales',()=>{
  near(run('boudin-near',5.30,1741).outputs[0],82.12264150943);
  near(run('boudin-near',.25/.424,250).outputs[0],106);
  run('twin-tensor',6,10,.5,80).outputs.forEach((x,i)=>near(x,[110,80,50,60][i]));
  assert.equal(run('twin-tensor',5,10,1.01,90),null);
  assert.equal(run('twin-tensor',31,10,.5,90).warnings.length,1);
  assert.equal(run('twin-tensor',6,10,0,-20).outputs[2],-40);
});

test('Karato 1980 separates optical grain size and wall spacing on single crystals',()=>{
  near(run('ol-crystal',8300*85**(-1.18)).outputs[0],85);
  near(run('sg-ol-crystal',280*50**(-.67)).outputs[0],50);
  assert.equal(run('ol-crystal',8).warnings.length,1);
});

test('Ter Heege Eq. 1 uses positive activation energy, absolute T and Table 2 statistics',()=>{
  // Table 1 specimen 13RS150. Predictions are from the fit, not its observed 13.3 MPa.
  near(run('halite-grain',173,150).outputs[0],13.666995372);
  near(run('halite-mean',226,150).outputs[0],14.994622692);
  assert.ok(run('halite-grain',173,100).outputs[0]>run('halite-grain',173,200).outputs[0]);
  assert.ok(run('halite-mean',226,250).warnings.length);
  assert.equal(run('halite-grain',173,-273.15),null);
});

test('Platt Table 2 SI lengths at 100 MPa invert for all four minerals and both statistics',()=>{
  for(const [mineral,dMean,d10] of [
    ['qz',3.038071430724431,16.70335296554357],['ol',7.094868255575248,39.01821014523393],
    ['cal',1.67521720346052,9.212788443120433],['fs',4.298394294209214,23.6447746536324]
  ]) {
    near(run('sg-platt-'+mineral+'-mean',dMean).outputs[0],100);
    near(run('sg-platt-'+mineral+'-10',d10).outputs[0],100);
  }
  assert.ok(run('sg-platt-qz-mean',.1).warnings.length);
  assert.equal(run('sg-platt-angle',10,15,528,44.1,.5,.5),null);
  const d=.528*Math.PI/18*(.901*.5*44100/100-6.96/.5);
  near(run('sg-platt-angle',d,10,528,44.1,.5,.5).outputs[0],100);
  near(run('rho-free',1e14,44.1,.5,.5).outputs[0],110.25);
});

test('Platt Appendix B passes through the intersection, with the explicit feldspar exception',()=>{
  for(const [phase,d,stress] of [['qz',50.93973699717,35.09961153673],['ol',117.4591245858,35.9759004797],['cal',38.3736028184,26.9124132171]]) {
    near(run('grain-platt-'+phase,d).outputs[0],stress);
    assert.equal(audit['grain-platt-'+phase].level,'derived');
  }
  near(run('grain-platt-fs',6.11e6*1e8**(-1.46)*1e6).outputs[0],100);
});

test('Zheng Fig. 5 uses total densities in cm⁻², without retuning to Table S1',()=>{
  for(const [key,values] of [
    ['rho-coesite',[[.24,.957189073],[2.5,259.041582879],[4.1,844.979712723],[5.4,1631.976686717]]],
    ['rho-quartz-uhp',[[1.4,781.980033622],[2.8,1218.582288400],[3.7,1456.541371751]]]
  ]) {
    for(const [density,sigma] of values) near(run(key,density*1e10).outputs[0],sigma);
    assert.ok(run(key,1e14).warnings.length);
  }
  assert.ok(run('rho-coesite',2.5e10).warnings.length);
  const weighted=run('rho-coesite','20,100,2,1\n30 100 1 3');
  near(weighted.fit.value,5e10);
  near(weighted.outputs[0],run('rho-coesite','5e10').outputs[0]);
  for(const bad of ['0','1,2,3','1,-1,1,1','1,1,0,1','1.1,2,3,4','5 100 1 2\n0 5 6 0','5,,1,2'])
    assert.equal(run('rho-coesite',bad),null);
});

test('Sakaguchi and Ando use a specimen mean, percent strain and bulk modulus in GPa',()=>{
  const result=run('twin-phase',43.7,10.38);
  near(result.fit.value,.21078);
  near(result.outputs[0],21.878964);
  assert.equal(run('twin-phase',20,10),null);
  assert.ok(run('twin-phase',43.7,13).warnings.length);
  assert.ok(run('twin-phase',26,10).warnings.length);
});

test('Shan and Zheng normalization and signed e-plane test respect the ordered tensor components',()=>{
  const [t,d]=run('twin-normalized',7,.11).outputs;
  near(t,63.6363636364);
  near(d,2*t);
  for(const x of [0,-.1,1.1]) assert.equal(run('twin-normalized',7,x),null);
  const plane=(tensor,n,s)=>run('twin-plane',tensor,n,s,10);
  assert.deepEqual(plane('100 30 0 0 0 0','1 0 0','0 -1 0').outputs,[-30,-40]);
  near(plane('110 0 0 70 0 30','0.6 0 0.8','0.8 0 -0.6').outputs[0],38.4);
  assert.equal(plane('100 30 0 0 0 0','1 0 0','1 0 0'),null);
  assert.equal(plane('1 2 3','1 0 0','0 1 0'),null);
});

test('Johnson and Vel Table 3 end members and printed Eq. 6 are reproducible separately',()=>{
  for(const [d,ax,sh,eq] of [[20,61.50,22.47,61.177290379],[10,106.60,58.84,105.902363053],[5,184.79,154.09,183.324734238]]) {
    const result=run('qz-geometry',d);
    const [a,t,m]=result.outputs;
    assert.equal(+a.toFixed(2),ax);
    assert.equal(+t.toFixed(2),sh);
    near(m,eq);
    near(run('qz-map-shear',t).outputs[0],eq);
    assert.equal(result.warnings.length,d>9.4?1:0);
    near(run('qz-invariants',d,-1).outputs[0],a);
    near(run('qz-invariants',d,0).outputs[0],Math.sqrt(3)*t);
    near(run('qz-combined',d,0).outputs[1],a);
  }
  assert.equal(run('qz-invariants',5,.1),null);
  assert.equal(run('qz-combined',5,-1),null);
  const mixed=run('qz-combined',5,1);
  near(mixed.fit.value,-11/16);
  const [S,s,t]=mixed.outputs;
  near(S,Math.sqrt(s*s+3*t*t));
  near(s,t);
});

test('Johnson and Vel Eq. 10 uses K, MPa fugacity, µm and axial rate',()=>{
  near(run('wattmeter',10,1e-5,1173,4910).outputs[0],36.56095600023);
  near(run('wattmeter',5,2e-5,1173,4910).outputs[0],36.56095600023*8);
  assert.equal(run('wattmeter',10,1e-5,0,4910),null);
});
