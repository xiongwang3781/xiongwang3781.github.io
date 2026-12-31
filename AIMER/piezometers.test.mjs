import test from 'node:test';
import {grainStatistic} from './piezo-grains.mjs';
import assert from 'node:assert/strict';
import {catalog, families, minerals, evaluate} from './piezometers.mjs';
import {references} from './piezo-references.mjs';
import {audit,evidenceTypes} from './piezo-audit.mjs';
import {catalogCSV} from './piezo-ui.mjs';
import {referenceRIS} from './sources.mjs';

const entry=id=>catalog.find(e=>e.id===id);
const run=(id,...values)=>evaluate(entry(id),values);
const near=(actual,expected)=>assert.ok(Math.abs(actual-expected)<1e-7,actual+' vs '+expected);

test('Calcite grain protocols distinguish peak, equivalent and maximum flow stresses',()=>{
  near(run('calcite-peak',10**1.9*50**(-.6)).outputs[0],50);
  near(run('calcite-torsion',10).outputs[0],10**1.91);
  near(grainStatistic('calcite-peak','4\n8').value,6);
  near(run('calcite-rotation',10).outputs[0],10**2.03);
  near(run('calcite-migration',100).outputs[0],10**1.65);
  near(run('calcite-migration',100).fit.value,10**1.76);
  for(const id of ['sg-toriumi','rho-interior'])
    near(run(id,...entry(id).model.fields.map(f=>f.example)).outputs[0],97.5);
});

test('Meyers & Kohlstedt 2026 uses three distinct protocols and one stereological correction',()=>{
  for(const [id,A,p,factor] of [['ol-torsion',315,.71,4/Math.PI],['ol-torsion-li',992,.92,1.5],['sg-torsion-li',1373,1,1.5]]){
    const item=entry(id);
    assert.equal(audit[id].level,'full');
    assert.deepEqual(item.refs.map(id=>references[id].doi.toLowerCase()),['10.1029/2026jb034417','10.5281/zenodo.19289023']);
    const d=A/200**p;
    near(run(id,d).outputs[0],200);
    near(run(id,d).fit.value,200/Math.sqrt(3));
    near(grainStatistic(id,'4\n6').value,5*factor);
    assert.equal(grainStatistic(id,'-4'),null);
    assert.ok(run(id,1000).warnings.length);
  }
});

test('Christie & Ord Table 2 uses cm⁻² for McCormick and m⁻² for the comparison',()=>{
  const sample=run('rho-quartz',4e12);
  assert.equal(Math.round(sample.outputs[0]),78);
  near(sample.fit.value,132);
  assert.equal(Math.round(run('qz-christie',22).outputs[0]),42);
  near(run('olivine',15000).fit.value,1);
});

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
    assert.equal(result.warnings.length,['quig-tension','sg-custom','cubic-host','cubic-inverse'].includes(e.id)?1:0,e.id);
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
  near(run('qz-optical',2451*100**(-1.26)).outputs[0],100);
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
  assert.equal(ris.match(/^TY  - /gm).length,5);
  assert.ok(ris.includes(references.J26.doi)&&ris.includes(references.G20.doi));
  assert.match(referenceRIS(['Ji21'],references),/Feldspar microboudinage/i);
  assert.match(referenceRIS(['Ji21']),/岩石圈的流变性/);
  const csv=catalogCSV(rows,(zh,en)=>en);
  assert.ok(csv.includes('RMS equivalent circle diameter D (µm)'));
  assert.equal(csv.split('\r\n').length,3);
  assert.ok(csv.includes(references.Cross17.doi));
  assert.ok(csv.includes('Article or supplement') && csv.includes('Table 1'));
  assert.doesNotMatch(catalogCSV(catalog,zh=>zh),/undefined|NaN/);
});

test('published forward fits invert in their own grain statistic and pressure units',()=>{
  for(const [id,B,n,stress] of [
    ['qz-blg',39,.54,600],['feldspar',55,.66,200],
    ['olivine',10**4.18,1.33,100],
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
  assert.ok(entry('rho-halite').model.requiresReference);
  near(run('rho-halite',1e12*2**(1/.77),1e12,5).outputs[0],10);
  assert.ok(run('rho-halite',1e11,1e12,200).warnings.length);
  assert.equal(run('rho-halite',1e12,0,5),null);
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

test('Tokle & Hirth steady state matches forward growth and fabric-specific flow laws',()=>{
  const rms=run('qz-watt-rms',10,900,1.5,1);
  near(rms.fit.value,4909.4704216934315);
  const [prism,basal,mean]=rms.outputs;
  near(3197.77657157894*prism**-1.25,10);
  near(1949.70794923787/basal,10);
  near(mean,(prism+basal)/2);
  const m=run('qz-watt-mean',5,900,1.5,1);
  near(m.outputs[1],basal*2*(.015/.04)**.25);
  assert.equal(run('qz-watt-mean',10,600,1,1).warnings.length,2);
  assert.equal(run('qz-watt-rms',10,900,1.5,1.1),null);
});

test('olivine growth uses SI size and rejects impossible annealing histories',()=>{
  const result=run('ol-anneal',20,1100,1.4,5000);
  near(result.fit.value,19.91351398746);
  near(result.outputs[0],run('olivine',result.fit.value).outputs[0]);
  near(run('ol-anneal',20,1100,1.4,0).outputs[0],run('olivine',20).outputs[0]);
  assert.equal(run('ol-anneal',1,1200,1.4,5000),null);
});

test('Yamaji cap and sample correction use fitted parameters and the supplied CRSS',()=>{
  const r=run('twin-cap',60,.5,10);
  near(r.outputs[0],40);
  near(r.outputs[1],20*Math.sqrt(3));
  assert.equal(run('twin-cap',0,0,10),null);
  assert.equal(run('twin-cap',90,.5,10),null);
  near(run('twin-bias',5,300,10).outputs[1],55.0696978449);
  assert.equal(run('twin-bias',5,200,10),null);
  assert.equal(run('twin-bias',6,75,10).warnings.length,1);
});

test('stylolite reference cases use the reported length order and unrounded stress for depth',()=>{
  const r=run('stylolite-depth',1.466,43,.26,.24,2.4);
  near(r.outputs[0],21.83478817763);
  near(r.outputs[1],927.40350737);
  assert.equal(run('stylolite-depth',1,20,.5,.2,2.5),null);
  const t=run('tectonic',.70,.95,6,0,14,.25,.27);
  assert.deepEqual(t.outputs.slice(0,3).map(x=>+x.toFixed(1)),[17.7,6,1.8]);
  const csv=catalogCSV([entry('stylolite-depth'),entry('gnd-qz')],(zh,en)=>en);
  assert.match(csv,/Paleoburial h \(m\)/);
  assert.match(csv,/Estimated GND density \(m⁻²\)/);
});

test('quartz-in-zircon S1 to S3, soft eclogite, with engineering shear and compression-positive pressure',()=>{
  const r=run('qz-zrn-relax',1,-.009593,-.008198,-.006581,.001024,-.001766,.002438);
  const relaxed=run('quartz-zircon',-.00794787442388,-.00657411285478,-.00492214192946,.00096429005908,-.00166516525889,.00239934460944);
  r.outputs.forEach((s,i)=>near(s,relaxed.outputs[i]));
  near(r.outputs[0],719.92165772);
  near(r.outputs[4],32.77039172447);
  assert.equal(run('qz-zrn-relax',3,0,0,0,0,0,0),null);
  near(run('quartz-zircon',.001,.001,.001,0,0,0).outputs[0],-113);
});

test('hydrostatic Raman check and cryogenic ruby splitting use separate reference conventions',()=>{
  near(run('quig-464',3.791).outputs[0],425.455418788);
  assert.equal(run('quig-464',-1),null);
  near(run('ruby-split',.3,61,8).outputs[0],1372.931);
  near(run('ruby-split',.075,61,8).outputs[0],1372.931/2);
  assert.equal(run('ruby-split',.3,61,30),null);
});

test('free-surface HR-EBSD recovers isotropic strain from normal stress, retaining shear',()=>{
  const C='100 20 20 0 0 0\n20 100 20 0 0 0\n20 20 100 0 0 0\n0 0 0 40 0 0\n0 0 0 0 40 0\n0 0 0 0 0 40';
  const r=run('hr-surface',.001,0,.001,-.001,0,C);
  [160,80,0,80,-80,0].forEach((v,i)=>near(r.outputs[i],v));
  assert.equal(run('hr-surface',0,0,0,0,0,'0'),null);
});

test('GND inversion agrees with a NumPy pseudoinverse and a split-variable HiGHS linear program',()=>{
  const Q='.36 -.48 .8\n.8 .6 0\n-.48 .64 .6';
  const obs=[-43,215,-278,2,652,333];
  const r=run('gnd-ol',Q,.475,.598,...obs);
  near(r.outputs[0]/1e12,2.727568760432);
  near(r.outputs.at(-1),41.0599824775);
  assert.equal(r.warnings.length,1);
  const q=run('gnd-qz',Q,.491,.54,...obs,.1).outputs;
  const cost=q.slice(1,5).reduce((s,x)=>s+x,0)/.9+q[5]+q[6];
  near(cost/1e12,3.273645834052);
  near(q.at(-1),0);
  assert.equal(run('gnd-qz',Q,.491,.54,...obs,.5),null);
  assert.equal(run('gnd-ol','1 0 0 0 1 0 0 0 -1',.475,.598,...obs),null);
  const zero=run('gnd-ol',Q,.475,.598,0,0,0,0,0,0);
  assert.ok(zero.outputs.every(x=>x===0));
});


test('Bai & Kohlstedt Table 1 densities use 10⁷ cm⁻² as 10¹¹ m⁻² and Eq. 2 uses the full exponent',()=>{
  near(run('rho-ol',1.8e11).outputs[0],29.1401902293);
  near(run('rho-ol',.00174*(100/65000)**1.37/(.5e-9)**2).outputs[0],100);
  assert.equal(run('rho-ol',1.8e11,1e11,30),null);
  assert.ok(run('rho-ol',2.5e12).warnings.length);
  near(run('opx',8).outputs[0],193.6234183157);
});

test('Taylor strain model includes the threshold and converts glide length independently of displacement',()=>{
  near(run('taylor-strain',.1,70,.5,20,.2,5).outputs[0],27.1359436212);
  near(run('taylor-strain',0,70,.5,20,.2,0).outputs[0],0);
  assert.equal(run('taylor-strain',.1,70,.5,0,.2,0),null);
});

test('Mazzucchelli Eqs. 5–7 use a general R on strain before C, with separately scaled inverse outputs',()=>{
  const R='0.8 0.2 0 0 0 0\n0 0.7 0 0 0 0\n0 0 0.6 0 0 0\n0.1 0 0 0.5 0 0\n0 0 0 0 0.6 0\n0 0 0 0 0 0.9';
  const C='100 20 20 0 0 0\n20 100 20 0 0 0\n20 20 100 0 0 0\n0 0 0 40 0 0\n0 0 0 0 40 0\n0 0 0 0 0 40';
  const host=1.002;
  const forward=run('cubic-host',host**3,.995/host,.99/host,1/host,R,C);
  const relaxed=[-.006,-.007,0,-.0005,0,0];
  const inverse=run('cubic-inverse',...relaxed,R);
  [1820/3,-740,-820,-260,-20,0,0].forEach((s,i)=>near(forward.outputs[i],s));
  [-5000,-10000,0,0,0,0].forEach((s,i)=>near(inverse.outputs[i],s));
  const singular=R.replace('0.9','0');
  assert.equal(run('cubic-inverse',...relaxed,singular),null);
  assert.equal(run('cubic-host',1,.999,1,1,singular,C),null);
});

test('Cross Table 1 and Fig. 2a use a cumulative knee then remove border grains and relicts',()=>{
  const sample='0.1 12 0\n0.2 16 0\n0.3 11 1\n0.4 20 0\n2.5 36 0\n5 48 0';
  const r=grainStatistic('qz-slide',sample.split('\n').reverse().join('\n'));
  assert.equal(r.knee,.4);
  assert.equal(r.n,2);
  near(r.value,Math.sqrt(200));
  for(const bad of ['1 12 0\n2 13 0\n3 9 0',sample+'\n0.6 12 2',sample+'\n.6,,0']) {
    assert.equal(grainStatistic('qz-fixed',bad),null);
  }
  assert.deepEqual(entry('qz-fixed').model.inputRange,[5.03,61]);
  assert.deepEqual(entry('qz-slide').model.inputRange,[3.53,61]);
  assert.equal(run('qz-slide',35).warnings.length,0);
});

test('Johnson all-grain ratios, size cut and coefficient covariance are step specific',()=>{
  const r=grainStatistic('perimeter-1','30 50\n40 100\n2 1');
  assert.equal(r.n,2);
  near(r.value,.5);
  near(grainStatistic('qz-harmonic','1\n6\n12').value,8);
  assert.equal(grainStatistic('perimeter-02','1 0'),null);
  assert.equal(grainStatistic('qz-harmonic-1','1.99'),null);
  near(run('perimeter-02',1).fit.value,Math.sqrt(.000839));
  near(run('perimeter-1',.1).fit.value,Math.sqrt(.00159-.00642+.00925));
  near(run('qz-harmonic',10).outputs[0],10**1.953);
  const c=run('qz-harmonic-1',4.85);
  assert.equal(Math.round(c.outputs[0]),175);
  assert.equal(c.warnings.length,1);
  assert.equal(run('perimeter-1',.973).warnings.length,1);
  assert.equal(run('perimeter-02',.973).warnings.length,0);
  assert.match(run('perimeter-1',.869).warnings[0][1],/input is in range/);
});

test('published quartz refit and orthopyroxene Eq. 2 retain separate comparison readings',()=>{
  near(run('qz-optical',10**3.56*100**(-1.26)).fit.value,100);
  near(run('opx',8).fit.value,(10**2.65/8)**(1/.76));
  assert.ok(run('opx',11).warnings.length);
  const d=10**3.5*Math.exp(-14200/(1.987*1473.15));
  near(run('ol-ross-wet',d,1200).outputs[0],100);
  assert.ok(run('ol-ross-wet',d,1350).warnings.length);
});

test('etched edge densities have separate absolute and matched calibrations',()=>{
  near(run('rho-halite-nat',1e11*2**(1/.58),1e11,5).outputs[0],10);
  near(run('hal-edge-syn',4e7).outputs[0],6.766161071);
  near(run('hal-edge-nat',1e8).outputs[0],6.62272);
  assert.ok(run('rho-halite-nat',1e11,1e11,11).warnings.length);
});

test('de Bresser Table 4 combines rock-specific coefficients with negative offsets',()=>{
  const r=run('rho-solnhofen',2.5e13).outputs;
  near(r[0],69.0025);
  near(r[1],40.821542685);
  near(r[2],66.852149533);
  near(run('rho-yule',1e13).outputs[0],76.1951827148);
  near(run('rho-carrara',2.5e13).outputs[0],115.74);
  assert.equal(run('rho-solnhofen',1e12),null);
  assert.ok(run('rho-calcite',1e14).warnings.length);
});

test('Rybacki apparent linear twin density increases stress, separate from the TEM cell relation',()=>{
  near(run('twin-linear',100).outputs[0],10**2.29);
  near(run('twin-linear',100).outputs[1],10**2.03);
  near(run('twin-linear',100).outputs[2],10**2.15);
  assert.ok(run('twin-linear',200).warnings.length);
  near(run('cell-calcite',.4).outputs[0],119.75);
});

test('feldspar and glaucophane use distinct geometries and stress factors',()=>{
  const f=run('boudin-fs',100,50,50,80).outputs;
  near(f[0],10*Math.sqrt(3));
  near(f[1],10);
  assert.equal(run('boudin-fs',100,60,50,80),null);
  near(run('boudin-zones',400).outputs[1],Math.exp(4245.74/673.15-2.8));
  const g=run('boudin-gl',100,300,20,60,1600,40).outputs;
  [50*Math.SQRT2,50,8,10].forEach((x,i)=>near(g[i],x));
  assert.equal(run('boudin-gl',100,300,20,60,1600,-1),null);
  near(run('boudin-strength',9.96,4.91).outputs[0],1613.2095511);
});

test('Kimura Eqs. 20–21 minimize count-weighted errors, including a half-width first bin',()=>{
  const a=.72*.5*(1-1/(6*Math.cosh(.3)))**2;
  const r=run('boudin-amp','.5, 2, 10\n.5, 13, 20',.04);
  near(r.fit.value,Math.sqrt(Math.LN2/a));
  near(r.outputs[0],40*r.fit.value);
  for(const bad of ['1 0 5','2 4 4','1 4.2 10','2 3 1','1,,2']) assert.equal(run('boudin-amp',bad,.1),null);
});

test('Maerten stress regimes and 6D fault-slip inversion reject degenerate solutions',()=>{
  for(const [i,R] of [[1,.25],[2,1.75],[3,2.25]]) {
    assert.deepEqual(run('fracture',100,40,20,i,30).outputs,[.25,R,30]);
  }
  assert.equal(run('fracture',1,1,1,1,30),null);
  const obs=entry('fault-slip').model.fields[0].example;
  const [f,g,...r]=run('fault-slip',obs).outputs;
  near(Math.min(f,g),1/3);
  near(f+g,1);
  near(r[0]+r[1]+r[2],0);
  near(Math.hypot(...r.slice(0,6)),1);
  near(r[6],0);
  assert.equal(run('fault-slip',obs+'\n1 1 0 1 1 0'),null);
  assert.equal(run('fault-slip','1 1 0 1 -1 0\n'.repeat(5)),null);
});

test('Hess coupled solution uses tensor shears, correct energy units and a free chemical offset',()=>{
  const eta=entry('orientation').model.fields[0].example.split('\n').map(row=>row.split(' ').map(Number).slice(1));
  const data=eta.map(row=>[2*Math.exp(2*row[3]*150*100/(8.314462618*1000)),...row].join(' ')).join('\n');
  const out=run('orientation',data,1000,100).outputs;
  [300,0,0,0,150,0,0,0].forEach((v,i)=>near(out[i],v));
  near(run('orientation',data,500,100).outputs[0],150);
  assert.equal(run('orientation','1 1 0 0 0 0 0\n'.repeat(6),1000,100),null);
  assert.equal(run('orientation',data,1000,0),null);
});

test('decoupled spread comparison reports tied singular log likelihoods explicitly',()=>{
  const r=run('chemistry','0 .1 .2\n100 .1 .4\n200 .3 .2\n300 .2 .3');
  assert.deepEqual(r.outputs,[100,200,2,1]);
  assert.ok(r.warnings.length);
  assert.equal(run('chemistry','0 .1 .2\n10 .1 3\n20 .3 .4'),null);
});

test('last-event glaucophane logistic fits require an observable finite threshold',()=>{
  const id='boudin-strength';
  near(grainStatistic(id,'2 0\n3 0\n4 1\n4 0\n6 0\n6 1\n7 1\n8 1').value,5);
  assert.equal(grainStatistic(id,'2 0\n4 0\n5 1\n6 1'),null);
  assert.equal(grainStatistic(id,'2 1\n3 0\n4 1\n5 0'),null);
});

test('Goddard fits stay distinct and pasted intercepts use a 2D arithmetic mean',()=>{
  for(const [id,mu,b] of [['sg-quartz',42,.51],['sg-fo90',77.8,.5],['sg-fo50',62.6,.5]]) {
    assert.deepEqual(grainStatistic(id,'2\n4\n9'),{n:3,value:5});
    assert.equal(grainStatistic(id,'1\n0'),null);
    assert.equal(grainStatistic(id,'1,2'),null);
    near(run(id,5).fit.value,mu*1000*(10**1.2*b/5000));
  }
  near(run('sg-quartz',5).fit.value,67.896824365);
  near(run('sg-quartz',5).outputs[0],62.67332947);
  assert.equal(run('sg-custom',5,42,.51).fit,undefined);
});

test('Johnson Fig. 7 wall comparisons retain W1025 and W1051 anchors, units and step limits',()=>{
  for(const [d,spacing,stress] of [[18.3,4.61,75.9574310759],[5.03,2.08,189.607213114]]) {
    const w=run('qz-fixed',d).wall;
    near(w.spacing,spacing);
    near(w.stress,stress);
  }
  const w=run('perimeter-02',.413).wall;
  near(w.spacing,4.8426150121);
  near(w.stress,71.6159815826);
  assert.ok(!run('qz-fixed',5).wall&&!run('qz-slide',8).wall);
  assert.ok(!run('perimeter-1',.5).wall&&!run('perimeter-02',.15).wall);
  assert.ok(catalogCSV([entry('qz-fixed')],zh=>zh).includes('W1051'));
});
