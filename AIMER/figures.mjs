import {tempX} from './crust.mjs?v=crust1';
const ink = '#163340', teal = '#08796e', rust = '#b45227';
export function mechanismKey(t, id) {
  const entries = {
    diffusion: [t('扩散蠕变','Diffusion creep'), 'Diffusion', '#98d8cb', '#abdfd4'],
    gbs: [t('晶界滑移','Grain boundary sliding'), 'GBS', '#f2ca86', '#f4d39b'],
    glide: [t('位错滑移','Dislocation glide'), 'Glide', '#f3c28c', '#f9d2a7'],
    dislocation: [t('位错蠕变','Dislocation creep'), 'Dislocation', '#b7b6e1', '#c3c2e6'],
    gss: [t('粒径敏感蠕变','Grain-size-sensitive creep'), 'GSS creep', '#98d8cb', '#abdfd4'],
    intracrystalline: [t('晶内塑性','Intracrystalline plasticity'), 'Intracrystalline', '#b7b6e1', '#c3c2e6']
  };
  const [name,short,color,halo] = entries[id];
  return {name, label:t(name,short), color, halo};
}
const seq = n => Array.from({length:n}, (_,i) => i);
const label = (x,y,text,size=14,extra='',color=ink) =>
  `<text x="${x}" y="${y}" font-size="${size}" fill="${color}" ${extra}>${text}</text>`;
const line = (x,y,X,Y,color,width=1,extra='') =>
  `<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${color}" stroke-width="${width}" ${extra}/>`;
export const pretty = n => Number(n.toPrecision(4)).toString();

function figure(width,height,title,body) {
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" role="img" aria-label="${title}" font-family="Arial, 'Microsoft YaHei', sans-serif" text-anchor="middle" fill="none">
    <title>${title}</title><rect width="100%" height="100%" fill="#fff"/>${body}</svg>`;
}

export function mechanism(s, model, t, compact, mineralLabel) {
  const left = compact ? 53 : 68, top = 12, w = compact ? 334 : 696, h = compact ? 264 : 330;
  const width = left+w+32, height = h+top+(compact?58:62);
  const {minLogStress,maxLogStress} = model;
  const xmax=model.maxLogSize??4, neck=s.mineral==='blueschist';
  const x = lx => left + lx*w/xmax, y = ly => top + (maxLogStress-ly)*h/(maxLogStress-minLogStress);
  const px = d => x(model.thermal?tempX(d):Math.log10(d)), py = stress => y(Math.log10(stress));
  let plot = '';
  const labels = [];
  let lastTickY=-Infinity;
  model.regions.forEach(({polygon,contours,id},i) => {
    const key = mechanismKey(t,id);
    if (polygon.length < 3) return;
    const points = polygon.map(([a,b]) => [x(a),y(b)]);
    plot += `<polygon fill="${key.color}" fill-opacity=".83" stroke="#45656a" stroke-width="1.25" points="${points.join(' ')}"/>`;
    if (s.contours) contours.forEach(({hits,level}) => {
      const [[xa,ya]] = hits, [xb,yb]=hits.at(-1);
      plot += `<polyline stroke="#294b54" stroke-dasharray="5 4" opacity=".58" points="${hits.map(([u,v])=>[x(u),y(v)]).join(' ')}"/>`;
      // Label both ends of the composite contour family, with fewer ticks on mobile.
      if ((i===0 || model.cutoffs) && (!compact || level%4===0) && Math.min(ya,yb)<minLogStress+.01 && Math.abs(xa-xb)>.08) {
        const xx = x(ya<yb?xa:xb);
        if (xx>left+20 && xx<left+w-14) labels.push(label(xx-4,top+h-11,'10'+sup(level),compact?10:12,
          'stroke="#abded4" stroke-width="4" paint-order="stroke"'));
      } else if (i>0 && Math.max(xa,xb)>xmax-.001 && Math.abs(xa-xb)>.6) {
        const yy=y(xa>xb?ya:yb);
        if (yy>top+9 && yy<top+h-15 && Math.abs(yy-lastTickY)>(compact?23:16)) {
          labels.push(label(left+w-6,yy+4,'10'+sup(level),compact?10:12,
            `text-anchor="end" stroke="${key.halo}" stroke-width="4" paint-order="stroke"`));
          lastTickY=yy;
        }
      }
    });
    // Place names inside the region even when the P–T slice changes topology.
    if(neck) {
      const {split}=model;
      const cx=x([1.1,4,3.85][i]), cy=y([.85,split-.54,(split+maxLogStress)/2][i]);
      if(i!==2 || cy-top>9)
        labels.push(label(cx,cy+4,key.label,compact?12:15,
          `font-weight="600" stroke="${key.halo}" stroke-width="4" paint-order="stroke"`));
      return;
    }
    if (model.cutoffs) {
      // The composite calcite law has two discrete switches and nonconvex fields.
      const txt=key.label;
      labels.push(label(left+w*(i ? .74 : .18),top+h*(i ? .22 : .84),txt,compact?14:17,
        `font-weight="600" stroke="${key.halo}" stroke-width="5" paint-order="stroke"`));
      return;
    }
    const [cx,cy] = s.mineral==='bridgmanite'
      ? [left+w*(i ? .68 : .25),top+h*(i ? .21 : .76)]
      : [0,1].map(k => points.reduce((sum,p)=>sum+p[k],0)/points.length);
    const room = Math.min(...points.map(([a,b],j) => {
      const [u,v] = points[(j+1)%points.length];
      return Math.abs((cx-a)*(v-b)-(cy-b)*(u-a))/Math.hypot(u-a,v-b);
    }));
    const extra = `font-weight="600" stroke="${key.halo}" stroke-width="5" stroke-linejoin="round" paint-order="stroke"`;
    if (room > (compact?12:19)) {
      const txt = key.label;
      const size = Math.min(compact?14:17,room*.81);
      const half = size*t(txt.length*.5,txt.length*.28)+5;
      const inside = (xx,yy) => points.every(([a,b],j)=>{
        const [u,v]=points[(j+1)%points.length];
        return (xx-a)*(v-b)-(yy-b)*(u-a)>=0;
      });
      if (size>=11 && [-half,half].every(dx=>[-size/2,size/2].every(dy=>inside(cx+dx,cy+dy)))) {
        labels.push(label(cx,cy+size/3,txt,size,extra));
      }
    }
  });

  for(let i=0;i<=xmax;i++) {
    const tick=model.thermal?1323+i*50:10**i, xx=px(tick);
    if (i!==0 && i!==xmax) plot += line(xx,top,xx,top+h,'#ffffffaa');
    plot += label(xx,top+h+21,tick,compact?13:14);
  }
  for(let j=minLogStress;j<=maxLogStress;j++) {
    const yy=y(j);
    if (j!==minLogStress && j!==maxLogStress) plot += line(left,yy,left+w,yy,'#ffffffaa');
    plot += label(left-10,yy+5,j<-1?'10'+sup(j):10**j,compact?13:14,'text-anchor="end"');
  }
  for (const d of model.cutoffs||[]) {
    plot+=line(px(d),top,px(d),top+h,'#8b531a',1.5,'stroke-dasharray="7 3 1 3"');
    labels.push(label(px(d),top+15,d,compact?11:13,'stroke="#fff6df" stroke-width="4" paint-order="stroke"','#794611'));
  }
  const ylabel=neck?t('剪切实验 σ = 2τ (MPa)','General shear σ = 2τ (MPa)'):s.mineral==='calcite'?t('等效应力 σ (MPa)','Equivalent stress σ (MPa)'):t('差应力 σ (MPa)','Differential stress σ (MPa)');
  plot += labels.join('')+label(left+w/2,top+h+46,model.thermal?t('温度 T (K) · 1/T 刻度','Temperature T (K) · reciprocal scale'):
    neck?t('显微布丁颈长 L (μm)','Microboudin neck length L (μm)'):['dry-an55','pl-cpx'].includes(s.mineral)?t('斜长石粒径 d (μm)','Plagioclase diameter d (μm)'):t('晶粒直径 d (μm)','Grain diameter d (μm)'),15)+
    label(0,0,ylabel,15,`transform="translate(16 ${top+h/2}) rotate(-90)"`);
  plot += `<rect id="plot" x="${left}" y="${top}" width="${w}" height="${h}" stroke="#395761" stroke-width="1.3"/>`;
  plot += s.rows.map(([d,sigma]) => `<circle cx="${px(d)}" cy="${py(sigma)}" r="3.8" fill="#b73b34" stroke="white"/>`).join('');
  const xx=px(s.d??s.T), yy=py(s.stress);
  const dash='stroke-dasharray="3 4"';
  plot += line(xx,top,xx,top+h,ink,1.3,dash)+line(left,yy,left+w,yy,ink,1.3,dash);
  plot += `<circle cx="${xx}" cy="${yy}" r="9" fill="white" stroke="${ink}" stroke-width="1.5"/><circle cx="${xx}" cy="${yy}" r="5" fill="${ink}"/>`;
  return figure(width,height,mineralLabel+t('变形机制图',' deformation mechanism map'),plot);
}

function sup(n) {
  return String(n).split('').map(x=>x==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[x]).join('');
}
export function scientific(n) {
  const [m,e] = n.toExponential(2).split('e');
  return m+' × 10'+sup(+e);
}

export function distributions(s, data, t, compact) {
  const {lo,hi,widths,angles,direction,median} = data;
  const maxCount = Math.max(...angles), peak = Math.max(4,Math.ceil(Math.max(...widths)/4)*4);
  const cx=compact?210:595, cy=compact?490:185, radius=122;
  const X = d => 46 + 333*(d-lo)/(hi-lo), Y = n => 292-226*n/peak;
  let out = label(212,26,t('粒径分布','Grain size distribution'),17,'font-weight="600"');
  for (let i=0;i<=4;i++) {
    const y = Y(peak*i/4), d = lo+(hi-lo)*i/4;
    out += line(46,y,379,y,'#dae3e4')+label(33,y+4,peak*i/4,13,'text-anchor="end"');
    if (i%2===0 || hi < 1000 && lo > 0.01) out += label(X(d),314,pretty(d),13);
  }
  widths.forEach((v,i)=>{
    out+=`<rect x="${46+333*i/s.bins+1}" y="${Y(v)}" width="${333/s.bins-2}" height="${292-Y(v)}" rx="1.5" fill="#38998e"/>`;
  });
  out += line(X(median),55,X(median),292,rust,2,'stroke-dasharray="5 3"')+
    label(X(median),48,'D₅₀',14,'font-weight="600"',rust)+label(211,343,t('晶粒直径 (μm)','Grain diameter (μm)'),15)+
    label(0,0,t('颗粒数','Count'),14,'transform="translate(13 176) rotate(-90)"');
  out += label(cx,cy-159,t('长轴取向','Long-axis orientation'),17,'font-weight="600"');
  for(let i=1;i<=4;i++)out+=`<circle cx="${cx}" cy="${cy}" r="${radius*i/4}" stroke="#dae3e4"/>`;
  const pos = (angle,r) => [cx+r*Math.cos(angle*Math.PI/180),cy-r*Math.sin(angle*Math.PI/180)];
  for(let i=0;i<360;i+=45) {
    const [x,y]=pos(i,radius);
    out+=line(cx,cy,x,y,'#d6e0e0');
    const [tx,ty]=pos(i,radius+18);
    out+=label(tx,ty+5,i+'°',13);
  }
  angles.forEach((count,i) => {
    if (!count) return;
    const r = radius * count/maxCount;
    for(const a of [i*s.sector, i*s.sector+180]) {
      out+=`<path fill="${teal}" fill-opacity=".85" stroke="white" d="M${cx},${cy} L${pos(a,r)} A${r},${r} 0 0 0 ${pos(a+s.sector,r)}Z"/>`;
    }
  });
  if (direction!==null) out+=line(...pos(direction,radius),...pos(direction+180,radius),rust,2,'stroke-dasharray="6 3"');
  out += label(cx,cy+171,t('外圈代表 '+maxCount+' 颗','Outer ring · '+maxCount+' grains'),14);
  return figure(compact?420:790,compact?680:382,t('粒径直方图与轴向玫瑰图','Size histogram and axial rose diagram'),out);
}

export function deformation(s, f, t, compact) {
  const width=compact?408:790, height=compact?321:394;
  const cx=width/2,cy=height/2-3;
  const side=Math.min((width-60)/(f.a+Math.abs(f.h)),height-88);
  const m=side/2, r=m*.8;
  const x=cx-m, y=cy-m;
  let out = line(18,cy,width-24,cy,'#bccacd')+line(cx,18,cx,height-12,'#bccacd');
  out+=label(width-12,cy+4,'X')+label(cx,13,'Y');
  out+=`<rect x="${x}" y="${y}" width="${side}" height="${side}" stroke="#798a92" stroke-dasharray="5 4"/>
    <g transform="translate(${cx} ${cy}) matrix(${f.a} 0 ${-f.h} ${f.b} 0 0)">
    <rect x="${-m}" y="${-m}" width="${side}" height="${side}" fill="#d2ece7" fill-opacity=".64" stroke="${teal}" stroke-width="1.7" vector-effect="non-scaling-stroke"/>`;
  for (let i=1;i<s.grid;i++) {
    const u = side*i/s.grid-m;
    out+=line(u,m,u,-m,'#69afa3',1,'vector-effect="non-scaling-stroke"')+line(m,u,-m,u,'#69afa3',1,'vector-effect="non-scaling-stroke"');
  }
  out += `</g><circle cx="${cx}" cy="${cy}" r="${r}" stroke="#687c84" stroke-dasharray="4 4" stroke-width="1.4"/>
    <g transform="translate(${cx} ${cy}) rotate(${-f.angle})">
    <ellipse rx="${r*f.major}" ry="${r*f.minor}" fill="#efa848" fill-opacity=".2" stroke="${rust}" stroke-width="2.3"/>`;
  if(f.angle!==null) out+=line(-r*f.major,0,r*f.major,0,rust,1.6)+line(0,-r*f.minor,0,r*f.minor,rust,1.6);
  out+='</g>';
  return figure(width,height,t('均匀平面应变','Homogeneous plane strain'),out);
}


export function strengthFigure(s, data, t, compact) {
  const W=compact?420:790, H=compact?425:460;
  const w=W*.54, x0=48, top=55;
  const max=Math.max(50,Math.ceil(data.peak.strength/50)*50);
  const x=r=>x0+w*r/max, y=z=>top+(H-top-28)*z/s.base;
  const xt=temp=>w+76+(W-w-110)*temp/1350;
  let g=label(x0+w/2,16,t('差应力 (MPa)','Differential stress (MPa)'),15)+
    label(0,0,t('深度 (km)','Depth (km)'),14,`transform="translate(13 ${H/2}) rotate(-90)"`)+
    label((xt(0)+xt(1350))/2,16,t('温度 (°C)','Temp. (°C)'),14);
  for(let i=0;i<=4;i++) {
    const v=max*i/4;
    g+=line(x(v),top,x(v),y(s.base),'#dae5e7')+label(x(v),43,v,12);
  }
  for(const v of [0,675,1350]) g+=label(xt(v),43,v,12)+line(xt(v),top,xt(v),y(s.base),'#dae5e7');
  for(let z=0;z<s.base;z+=20) {
    g+=label(38,y(z)+4,z,12)+line(x0,y(z),W-25,y(z),'#dce5e7');
  }
  if(s.base%20===0 || s.base%20>6) g+=label(38,y(s.base)+4,s.base,12);
  g+=line(x0,y(s.base),W-25,y(s.base),'#dce5e7');
  for (const layer of ['crust','mantle']) {
    const rows=data.rows.filter(r=>r.layer===layer);
    const pts=rows.map(r=>[x(r.strength),y(r.z)]).join(' ');
    const color=layer==='crust'?teal:'#695ea7';
    g+=`<polygon points="${x0},${y(rows[0].z)} ${pts} ${x0},${y(rows.at(-1).z)}" fill="${color}" fill-opacity=".22"/><polyline points="${pts}" stroke="${color}" stroke-width="2.4"/>`;
  }
  g+=line(x0,y(s.moho),W-25,y(s.moho),ink,1,'stroke-dasharray="5 4"');
  g+=label(x(max)-4,y(s.moho)-7,'Moho',13,'text-anchor="end"');
  g+=`<polyline points="${data.rows.map(r=>[xt(r.temp),y(r.z)]).join(' ')}" stroke="${rust}" stroke-width="2.5"/>`;
  return figure(W,H,t('岩石圈屈服强度包络线','Lithospheric yield strength envelope'),g);
}

// Count sampled pixels per equal-area bin, without symmetry replication or smoothing.
export function poleFigure(points,axis,step,t) {
  const k=step, list=new Map();
  for(const [x,y] of points) {
    const key=Math.min(k-1,Math.floor((x+1)*k/2))+k*Math.min(k-1,Math.floor((1-y)*k/2));
    list.set(key,(list.get(key)||0)+1);
  }
  const max=Math.max(...list.values());
  const color=v=>`hsl(${177-150*v}, 55%, ${44+6*v}%)`;
  let g='<defs><clipPath id="disk"><circle cx="276" cy="211" r="174"/></clipPath></defs>';
  g+='<circle cx="276" cy="211" r="174" fill="#eef5f5" stroke="#365764" stroke-width="1.5"/>';
  g+=line(102,211,450,211,'#9cb8b7')+line(276,37,276,385,'#9cb8b7');
  g+='<g clip-path="url(#disk)">';
  const cell=348/k;
  for (const [key,n] of list) {
    g+=`<rect x="${102+key%k*cell}" y="${37+Math.floor(key/k)*cell}" width="${cell+.1}" height="${cell+.1}" fill="${color(max===1?0:Math.log(n)/Math.log(max))}"><title>${n}</title></rect>`;
  }
  g+='</g>';
  g+=label(276,24,'+Y',17)+label(476,216,'+X',17)+label(76,216,'−X',17)+label(276,409,'−Y',17);
  g+=label(572,72,t('像素数','Pixels'),17);
  const ticks=[...new Set([1,Math.round(Math.sqrt(max)),max])].reverse();
  ticks.forEach((n,i)=>{
    g+=`<rect x="520" y="${95+i*36}" width="20" height="20" rx="2" fill="${color(max===1?0:Math.log(n)/Math.log(max))}"/>`;
    g+=label(553,111+i*36,n,16,'text-anchor="start"');
  });
  g+=label(568,269,axis,18,'font-weight="bold"')+label(568,296,'+Z ↑',16);
  return figure(665,425,t('上半球等面积投影','Upper hemisphere equal-area projection'),g);
}

export function vpscFigure(series,active,step,t,compact) {
  const width=compact?410:780, left=58, right=width-26, bottom=compact?228:263;
  const all=series.flat(), colors=[teal,'#695ea7'];
  const xMax=Math.max(...all.map(r=>r[0]))*1.02, yMax=Math.max(...all.map(r=>r[1]))*1.1;
  const x=v=>left+v/xMax*(right-left), y=v=>bottom-v/yMax*(bottom-18);
  const row=series[active][step], color=colors[active];
  let body='';
  for(let i=0;i<=4;i++){
    const u=i*xMax/4,v=i*yMax/4;
    body+=line(left,y(v),right,y(v),i?'#dbe5e6':ink)+line(x(u),bottom,x(u),18,i?'#dbe5e6':ink);
    body+=label(left-8,y(v)+5,+v.toPrecision(3),13,'text-anchor="end"')+label(x(u),bottom+20,+u.toPrecision(3),13);
  }
  body+=label(14,bottom/2,'Svm',15,`transform="rotate(-90 14 ${bottom/2})"`)+
    label((left+right)/2,bottom+43,t('等效应变 Evm','Equivalent strain Evm'),15);
  body+=line(x(row[0]),bottom,x(row[0]),18,'#ac7048',1.5,'stroke-dasharray="5 4"');
  series.forEach((data,i)=>{
    body+=`<polyline points="${data.map(([a,b])=>[x(a),y(b)]).join(' ')}" stroke="${colors[i]}" stroke-width="${active===i?3.5:2.2}" stroke-linejoin="round"/>`;
    const [a,b]=data[step];
    body+=`<circle cx="${x(a)}" cy="${y(b)}" r="${active===i?6:4.5}" fill="${colors[i]}" stroke="white" stroke-width="1.5"/>`;
  });
  const acts=row.slice(4), modes=acts.length===5?[1,2,3,4,5]:[1,3,4];
  const col=compact?1:2, w=(width-32)/col, bar=w-117;
  body+=label(18,bottom+77,t('滑移模式相对活动','Relative slip activity')+' · '+t('步','Step ')+step,15,'text-anchor="start" font-weight="600"');
  acts.forEach((v,i)=>{
    const a=18+i%col*w, b=bottom+105+Math.floor(i/col)*27;
    body+=label(a,b,'M'+modes[i],14,'text-anchor="start"')+
      line(a+38,b-5,a+38+bar,b-5,'#e8f0f1',10)+line(a+38,b-5,a+38+bar*v,b-5,color,10)+
      label(a+bar+96,b,(100*v).toFixed(2)+'%',14,'text-anchor="end"');
  });
  return figure(width,bottom+97+Math.ceil(acts.length/col)*27,'VPSC8 · Svm / Evm',body);
}
