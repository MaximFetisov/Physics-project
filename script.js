function physicsModule() {
  // Оси кузова: вперёд и влево. Состояние: X, Y, ψ, v, r, φ, ω.
  const G = 9.81, MASS = 980, CALPHA = 40000, IZ = 1450, ROLL_C = 4500;
  const HRC_F = 0.10, HRC_R = 0.18, SLIDE_USE = 0.90;
  const initialState = () => [0, 0, 0, 0, 0, 0, 0];
  const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  function prepare(p) {
    const lf = p.L * (1 - p.front), lr = p.L * p.front;
    const ca=p.ca??CALPHA, iz=p.iz??IZ, c=p.c??ROLL_C, hf=p.hf??HRC_F, hr=p.hr??HRC_R;
    const hrc = p.front*hf + (1-p.front)*hr;
    return {...p, ca, iz, c, hf, hr, lf, lr, lever:p.h - hrc, delta:Math.atan(p.L/p.R),
      ix:MASS * ((p.width**2 + p.h**2)/12 + (p.h - hrc)**2)};
  }
  function loads(q, ay, phi, omega) {
    const moment = q.k*phi + q.c*omega;
    const axle = (share, track, center, rollShare) => {
      const weight = MASS*G*share;
      const transfer = (MASS*share*ay*center + rollShare*moment)/track;
      const left = clamp(weight/2 - transfer, 0, weight);
      return [left, weight-left];
    };
    return [...axle(q.front,q.tf,q.hf,q.lam), ...axle(1-q.front,q.tr,q.hr,1-q.lam)];
  }
  function calcForces(s,q) {
    const af = Math.atan2(s[3]+q.lf*s[4],q.u)-q.delta;
    const ar = Math.atan2(s[3]-q.lr*s[4],q.u);
    const c = Math.cos(q.delta), sin = Math.sin(q.delta);
    let ay = 0, fz, lateral;
    for (let i=0; i<20; i++) {
      fz = loads(q,ay,s[5],s[6]);
      lateral = fz.map((z,j) => z ? -q.mu*z*Math.tanh(q.ca*(j<2?af:ar)/(q.mu*z)) : 0);
      const next = ((lateral[0]+lateral[1])*c+lateral[2]+lateral[3])/MASS;
      const error = next-ay;
      ay = next;
      if (Math.abs(error)<1e-8) break;
    }
    const ff = lateral[0]+lateral[1], fr = lateral[2]+lateral[3];
    const mz = q.lf*c*ff-q.lr*fr+q.tf/2*sin*(lateral[0]-lateral[1]);
    const use = Math.max(Math.abs(ff)/(q.mu*MASS*G*q.front),Math.abs(fr)/(q.mu*MASS*G*(1-q.front)));
    return {ay,mz,fz,use,af,ar};
  }
  function derivative(s,q) {
    const f = calcForces(s,q);
    return [q.u*Math.cos(s[2])-s[3]*Math.sin(s[2]), q.u*Math.sin(s[2])+s[3]*Math.cos(s[2]),
      s[4],f.ay-q.u*s[4],f.mz/q.iz,s[6],
      (MASS*q.lever*(f.ay+G*s[5])-q.c*s[6]-q.k*s[5])/q.ix];
  }
  function rk4(s,dt,q) {
    const offset = (a,k) => s.map((x,i) => x+k*a[i]);
    const a=derivative(s,q), b=derivative(offset(a,dt/2),q);
    const c=derivative(offset(b,dt/2),q), d=derivative(offset(c,dt),q);
    return s.map((x,i)=>x+dt*(a[i]+2*b[i]+2*c[i]+d[i])/6);
  }
  function events(t,f) {
    return {slide:t>=1.5-1e-9 && f.use>=SLIDE_USE, lift:Math.min(...f.fz)===0,
      roll:(f.fz[0]===0 && f.fz[2]===0)||(f.fz[1]===0 && f.fz[3]===0)};
  }
  function simulate(q) {
    let s=initialState();
    const hits={slide:false,lift:false,roll:false};
    for(let i=1;i<=300;i++) {
      s=rk4(s,.02,q);
      const now=events(i*.02,calcForces(s,q));
      for(const key of Object.keys(hits)) hits[key] ||= now[key];
      if(hits.roll) break;
    }
    return hits;
  }
  function thresholds(p) {
    const q=prepare(p), result={slide:null,lift:null,roll:null}, memo=new Map();
    function at(speed) {
      if(!memo.has(speed)) memo.set(speed,simulate({...q,u:speed/3.6}));
      return memo.get(speed);
    }
    for(let speed=10;speed<=250;speed+=10) {
      const flags=at(speed);
      for(const key of Object.keys(result)) {
        if(result[key]!==null || !flags[key]) continue;
        let lo=Math.max(10,speed-10),hi=speed;
        while(hi-lo>.1) {
          const mid=(lo+hi)/2;
          if(at(mid)[key]) hi=mid; else lo=mid;
        }
        result[key]=hi;
      }
      if(Object.values(result).every(v=>v!==null)) break;
    }
    return result;
  }
  function analytic(q) {
    return {slide:3.6*Math.sqrt(q.mu*G*q.R),roll:3.6*Math.sqrt(G*q.R*(q.front*q.tf+(1-q.front)*q.tr)/(2*q.h))};
  }

  // Установившийся поворот радиуса R: ay = u²/R, r = u/R, ω = 0. Неизвестны угол руля δ и боковая скорость v (метод Ньютона).
  function steady(q,kmh,guess) {
    const u=kmh/3.6, r=u/q.R, phi=MASS*q.lever*u*r/(q.k-MASS*G*q.lever);
    const F=x=>{const f=calcForces([0,0,0,x[1],r,phi,0],{...q,u,delta:x[0]});return {f,res:[(f.ay-u*r)/G,f.mz/(MASS*G*q.L)]};};
    let x=guess?guess.slice():[Math.atan(q.L/q.R),0],a=F(x),n=Math.hypot(...a.res);
    for(let it=0;it<80 && n>1e-7;it++) {
      const e=[1e-6,1e-4],J=[0,1].map(j=>{const y=x.slice();y[j]+=e[j];return F(y).res.map((v,i)=>(v-a.res[i])/e[j]);});
      const det=J[0][0]*J[1][1]-J[1][0]*J[0][1];
      if(!isFinite(det)||Math.abs(det)<1e-14)break;
      const dx=[(-a.res[0]*J[1][1]+a.res[1]*J[1][0])/det,(-a.res[1]*J[0][0]+a.res[0]*J[0][1])/det];
      let moved=false;
      for(let t=1;t>1e-3;t/=2){
        const y=[x[0]+t*clamp(dx[0],-.05,.05),x[1]+t*clamp(dx[1],-1,1)],b=F(y),m=Math.hypot(...b.res);
        if(m<n){x=y;a=b;n=m;moved=true;break;}
      }
      if(!moved)break;
    }
    return n<=1e-7?{ok:true,delta:x[0],f:a.f,g:x}:{ok:false};
  }
  function skidScan(q) {
    const pts=[];let g=null,limit=null;
    const add=(k,s)=>{g=s.g;pts.push({kmh:k,delta:s.delta,ay:s.f.ay,ev:events(2,s.f),g});};
    for(let k=10;k<=250;k+=5){
      const s=steady(q,k,g);
      if(s.ok){add(k,s);continue;}
      let lo=k-5,hi=k;  // граница существования равновесия уточняется делением пополам
      while(hi-lo>.1){const m=(lo+hi)/2,t=steady(q,m,g);if(t.ok){lo=m;add(m,t);}else hi=m;}
      limit=lo;break;
    }
    const th={slide:null,lift:null,roll:null};
    for(const key of Object.keys(th)) {
      const i=pts.findIndex(p=>p.ev[key]);if(i<0)continue;
      let lo=i?pts[i-1].kmh:10,hi=pts[i].kmh,gl=i?pts[i-1].g:null;
      while(hi-lo>.1){const m=(lo+hi)/2,s=steady(q,m,gl);if(!s.ok||events(2,s.f)[key])hi=m;else{lo=m;gl=s.g;}}
      th[key]=hi;
    }
    return {pts:pts.map(({kmh,delta,ay})=>({kmh,delta,ay})),th,limit};
  }
  // Сверка с линейной теорией: δ = L/R + K·ay/g, K = Wf/Cf − Wr/Cr; радиус при фиксированном руле R = (L + K·u²/g)/δ.
  function skidpad(p) {
    const q=prepare(p),scan=skidScan(q),W=MASS*G,Kl=(W*q.front-W*(1-q.front))/(2*q.ca);
    const s0=steady(q,Math.sqrt(.15*G*q.R)*3.6,null);
    const Ks=s0.ok?(s0.delta-q.L/q.R)/(s0.f.ay/G):null;
    const u=60/3.6,qq={...q,u,delta:Math.atan(q.L/q.R)};let s=initialState();
    for(let i=0;i<1200;i++)s=rk4(s,.01,qq);
    return {...scan,Ks,Kl,Rdyn:u/s[4],Rlin:(q.L+Kl*u*u/G)/qq.delta};
  }
  function sensitivity(p) {
    const list=[['Высота ЦМ',f=>({h:p.h*f})],['Высоты центров крена',f=>({hf:p.hf*f,hr:p.hr*f})],['Жёсткость крена',f=>({k:p.k*f})],
      ['Доля жёсткости спереди',f=>({lam:clamp(p.lam*f,.05,.95)})],['Жёсткость увода шины Cα',f=>({ca:p.ca*f})],
      ['Момент инерции рыскания',f=>({iz:p.iz*f})],['Демпфирование крена',f=>({c:p.c*f})]];
    const one=v=>{const th=skidScan(prepare(v)).th;return {slide:th.slide,lift:th.lift,fixed:thresholds(v).slide};};
    return {base:one(p),rows:list.map(([label,ch])=>({label,lo:one({...p,...ch(.8)}),hi:one({...p,...ch(1.2)})}))};
  }
  return { G, MASS, CALPHA, IZ, ROLL_C, HRC_F, HRC_R, SLIDE_USE, initialState, clamp, prepare, loads, calcForces, derivative, rk4, events, simulate, thresholds, analytic, steady, skidScan, skidpad, sensitivity };
}
const { G, MASS, CALPHA, IZ, ROLL_C, HRC_F, HRC_R, SLIDE_USE, initialState, clamp, prepare, loads, calcForces, derivative, rk4, events, simulate, thresholds, analytic, steady, skidScan, skidpad, sensitivity } = physicsModule();

const wheelNames=['FL','FR','RL','RR'];
function sedan() {
  const mesh=[];
  function hull(name, sections, color) {
    for(let i=0;i<sections.length-1;i++) {
      const a=sections[i],b=sections[i+1];
      for(let j=0;j<a.length;j++) {
        const k=(j+1)%a.length;
        const paint=name==='body' && color==='#df8c4e' ? ['#6e503d','#ba7346','#e4a36a','#d78c59'][j] : color;
        const glass=name==='body' && color==='#304f60';
        const roof=glass && j===2 && i>0 && i<3;
        mesh.push({name,color:roof?'#e1a16d':glass&&j===2?'#52717e':paint,pts:[a[j],a[k],b[k],b[j]]});
      }
    }
    for(const ring of [sections[0],sections.at(-1)]) mesh.push({name,color,pts:ring});
  }
  const station=(x,w,z0,z1)=>[[x,-w,z0],[x,w,z0],[x,w,z1],[x,-w,z1]];
  hull('body',[station(-2.158,.77,.39,.80),station(-1.78,.87,.36,.91),station(.83,.87,.36,.92),station(1.86,.85,.39,.80),station(2.089,.78,.42,.71)],'#df8c4e');
  hull('body',[station(-1.54,.78,.87,.89),station(-.96,.68,.89,1.49),station(-.63,.67,.89,1.534),station(.27,.67,.89,1.49),station(.99,.78,.88,.92)],'#304f60');
  for(const side of [-1,1]){
    mesh.push({name:'body',color:'#243740',pts:[[-.44,side*.672,.91],[-.38,side*.672,.91],[-.34,side*.672,1.51],[-.40,side*.672,1.51]]});
  }
  for(const s of [-1,1]) {
    mesh.push({name:'body',color:'#ffd9a1',pts:[[2.09,s*.48,.6],[2.09,s*.76,.6],[2.09,s*.76,.70],[2.09,s*.48,.70]]});
    mesh.push({name:'body',color:'#b34939',pts:[[-2.159,s*.48,.62],[-2.159,s*.76,.62],[-2.159,s*.76,.77],[-2.159,s*.48,.77]]});
  }
  wheelNames.forEach((name,i)=>{
    const x=i<2?1.315:-1.315, y=(i%2?-1:1)*(i<2?1.48:1.47)/2;
    const ring=(dy,r)=>Array.from({length:16},(_,n)=>[x+r*Math.cos(n*Math.PI/8),y+dy,.308+r*Math.sin(n*Math.PI/8)]);
    hull(name,[ring(-.085,.308),ring(.085,.308)],'#273038');
    mesh.push({name,color:'#a8b5b6',pts:ring(Math.sign(y)*.085,.172)});
  });
  return mesh;
}
function bounds(points) {
  const low=[Infinity,Infinity,Infinity], high=[-Infinity,-Infinity,-Infinity];
  for(const pt of points) for(let j=0;j<3;j++){low[j]=Math.min(low[j],pt[j]); high[j]=Math.max(high[j],pt[j]);}
  return {low,high,mid:low.map((v,j)=>(v+high[j])/2)};
}
function measure(mesh) {
  const boxes=wheelNames.map(n=>{
    const pts=mesh.filter(f=>f.name===n).flatMap(f=>f.pts);
    if(!pts.length) throw Error('Отсутствуют грани колеса '+n+'.');
    return bounds(pts);
  });
  const centers=boxes.map(b=>b.mid), [fl,fr,rl,rr]=centers;
  const frontX=(fl[0]+fr[0])/2,rearX=(rl[0]+rr[0])/2;
  const tf=fl[1]-fr[1],tr=rl[1]-rr[1], L=frontX-rearX;
  const body=bounds(mesh.filter(f=>!wheelNames.includes(f.name)).flatMap(f=>f.pts));
  const width=body.high[1]-body.low[1];
  if(!(L>=1 && L<=6 && tf>=.8 && tf<=3 && tr>=.8 && tr<=3 && width>=.8 && width<=3.5))
    throw Error('Проверьте единицы (метры), оси и названия четырёх колёс. Нужна также сетка кузова.');
  if(Math.abs(fl[0]-fr[0])>.15 || Math.abs(rl[0]-rr[0])>.15) throw Error('Колёса одной оси должны находиться на одном уровне по x.');
  return {centers,tf,tr,L,width,frontX,rearX,midY:(fl[1]+fr[1]+rl[1]+rr[1])/4,ground:Math.min(...boxes.map(b=>b.low[2]))};
}
function parseObj(text) {
  const vertices=[],mesh=[];
  let object='body',group='',paint='';
  for(const raw of text.split(/\r?\n/)) {
    const line=raw.split('#')[0].trim();
    if(!line)continue;
    const [tag,...args]=line.split(/\s+/);
    if(tag==='o'){object=args[0]||'body';group='';}
    if(tag==='g') group=args[0]||'';
    if(tag==='usemtl'){const m=/^c_([0-9a-f]{6})$/i.exec(args[0]||'');paint=m?'#'+m[1]:'';}
    if(tag==='v') {
      const v=args.slice(0,3).map(Number);
      if(v.length!==3||!v.every(Number.isFinite))throw Error('Некорректная вершина OBJ.');
      vertices.push(v);
    }
    if(tag==='f') {
      if(args.length<3 || args.length>128)throw Error('Грань должна иметь от 3 до 128 вершин.');
      const pts=args.map(a=>{
        const i=Number(a.split('/')[0]);
        const v=vertices[i<0?vertices.length+i:i-1];
        if(!Number.isInteger(i)||!v)throw Error('Некорректный индекс вершины.');
        return v;
      });
      const name=wheelNames.includes(group)?group:object;
      mesh.push({name,pts,color:paint||(wheelNames.includes(name)?'#303a43':'#dc8b50')});
      if(mesh.length>5000)throw Error('Для интерактивного просмотра используйте сетку до 5000 граней.');
    }
  }
  return mesh;
}

const $=id=>document.getElementById(id);
const fmt=(x,n=2)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n});
const rad=180/Math.PI;
const controls=[
  ['speed','Скорость','км/ч',10,160,1,60,0],['radius','Радиус поворота','м',15,150,1,50,0],
  ['mu','Сцепление μ','',.2,1.2,.05,.8,2],['height','Высота центра масс','м',.4,.95,.01,.55,2],
  ['stiff','Жёсткость крена','кН·м/рад',25,90,1,55,0],['lam','Доля жёсткости спереди','%',30,80,1,55,0],
  ['front','Доля массы спереди','%',40,70,.01,585/980*100,2],['track','Колея к исходной','%',75,125,1,100,0],
  ['dt','Шаг интегрирования','с',.0025,.02,.0025,.01,4]];
controls.forEach(([id,label,unit,min,max,step,value],i)=>{
  $(i<4?'primaryControls':'extraControls').insertAdjacentHTML('beforeend',
    '<label class="ctrl"><span>'+label+' <output id="'+id+'Out"></output></span><input type="range" id="'+id+'" min="'+min+'" max="'+max+'" step="'+step+'" value="'+value+'"></label>');
});
const metricList=[['ay','Боковое ускорение','м/с²'],['roll','Крен кузова','°'],['use','Сцепление оси','%'],['yaw','Рыскание','°/с'],['slip','Увод передней оси','°'],['dev','Отклонение от круга','м'],['peak','Макс. отклонение','м'],['lapFrac','Обход окружности','%']];
for(const [id,title,unit] of metricList)$('metrics').insertAdjacentHTML('beforeend','<div class="tile"><small>'+title+'</small><strong id="'+id+'">—</strong><small>'+unit+'</small></div>');
['Переднее левое','Переднее правое','Заднее левое','Заднее правое'].forEach((label,i)=>{
  $('wheels').insertAdjacentHTML('beforeend','<label>'+label+' <output class="number" id="z'+i+'"></output><progress id="bar'+i+'" max="'+MASS*G+'"></progress></label>');
});
let mesh=sedan(), geometry=measure(mesh), modelName='Dacia Logan I · седан 1.6, 2004';
let q,s,f,time,peak,angle,trail,historyRoll,records,nextRow,nextSample,phase,reason,accum,lastFrame,firstEvents;
const modeHelp={
  fixed:'Остановка в указанную секунду модельного времени.',
  manual:'Опыт идёт без ограничения времени. С паузы можно продолжить.',
  lap:'Остановка после полного оборота фактического положения вокруг центра заданной окружности.',
  loss:'Остановка при первом из событий: порог скольжения оси или полная разгрузка колеса.'};
const eventNames={slide:'порог скольжения оси',lift:'отрыв одного колеса',roll:'отрыв двух колёс одной стороны'};
function parameters() {
  const val=id=>Number($(id).value),track=val('track')/100;
  const front=val('front')===59.69?585/980:val('front')/100;
  return prepare({...geometry,tf:geometry.tf*track,tr:geometry.tr*track,track,front,
    u:val('speed')/3.6,R:val('radius'),mu:val('mu'),h:val('height'),k:val('stiff')*1000,lam:val('lam')/100});
}
function capture(){
  const item=[time,f.ay,s[5]*rad,s[4]*rad,Math.min(...f.fz)];
  if(records.length && Math.abs(records.at(-1)[0]-time)<1e-8)records.pop();
  records.push(item);if(records.length>60)records.shift();
  $('rows').innerHTML=records.map(row=>'<tr>'+row.map((v,i)=>'<td>'+fmt(v,i===4?0:3)+'</td>').join('')+'</tr>').join('');
}
function reset(){
  q=parameters();s=initialState();time=0;peak=0;angle=0;nextRow=2;nextSample=.05;
  f=calcForces(s,q);accum=0;phase='ready';reason='';firstEvents={};records=[];historyRoll=[[0,0]];trail=[[0,0]];
  for(const [id,,unit,,,,,n] of controls) $(id+'Out').textContent=fmt(+$(id).value,n)+' '+unit;
  $('vehicle').textContent=modelName;$('dimensions').textContent='База '+fmt(q.L,3)+' м · колея '+fmt(q.tf,3)+' / '+fmt(q.tr,3)+' м';
  $('modeHelp').textContent=modeHelp[$('mode').value];$('durLabel').hidden=$('mode').value!=='fixed';
  capture();render();
}
function render(){
  const dev=Math.abs(Math.hypot(s[0],s[1]-q.R)-q.R);
  const values=[f.ay,s[5]*rad,f.use*100,s[4]*rad,f.af*rad,dev,peak,angle/(2*Math.PI)*100];
  metricList.forEach(([id],i)=>$(id).textContent=fmt(values[i],i===2||i===7?1:2));
  f.fz.forEach((v,i)=>{$('z'+i).textContent=fmt(v,0)+' Н';$('bar'+i).value=v;});
  let linear=0,realized=0;
  f.fz.forEach((load,i)=>{
    if(load>0){
      const ratio=Math.abs(CALPHA*(i<2?f.af:f.ar))/(q.mu*load);
      linear=Math.max(linear,ratio);realized=Math.max(realized,Math.tanh(ratio));
    }
  });
  $('tireDetail').textContent='Самая нагруженная по сцеплению шина: линейный запрос '+fmt(linear*100,1)+' %, реализовано '+fmt(realized*100,1)+' % предела μFz.';
  $('time').textContent=fmt(time)+' с';
  $('pause').textContent={ready:'Пуск',running:'Пауза',paused:'Продолжить',done:'Повторить'}[phase];
  const stateText={ready:'Готов к пуску',running:'Идёт расчёт',paused:'Пауза',done:'Завершено'}[phase];
  const keys=['roll','lift','slide'].filter(k=>firstEvents[k]!==undefined);
  const note=phase==='done'?reason:keys.length?eventNames[keys[0]]+' при t = '+fmt(firstEvents[keys[0]],3)+' с':'';
  $('status').textContent=stateText+(note?' · '+note:'')+(firstEvents.roll!==undefined?' · Достигнута граница применимости модели.':'');
  $('status').style.borderColor=keys.length?'var(--amber)':'var(--mint)';
  drawRoll();drawScene();
}
function startPause(){
  if(phase==='running'){phase='paused';capture();render();return;}
  if($('mode').value==='fixed' && !$('duration').reportValidity())return;
  if(phase==='done')reset();
  phase='running';accum=0;lastFrame=performance.now();render();
}
function angleStep(a,b,R){
  const ax=a[0],ay=a[1]-R,bx=b[0],by=b[1]-R;
  return Math.atan2(ax*by-ay*bx,ax*bx+ay*by);
}
function advance(dt){
  const mode=$('mode').value,target=+$('duration').value,old=s;
  let h=mode==='fixed'?Math.min(dt,target-time):dt;
  let next=rk4(old,h,q),turn=angleStep(old,next,q.R);
  if(mode==='lap' && angle+turn>=2*Math.PI){
    let lo=0,hi=h;
    for(let i=0;i<18;i++){
      const mid=(lo+hi)/2;
      if(angle+angleStep(old,rk4(old,mid,q),q.R)>=2*Math.PI)hi=mid;else lo=mid;
    }
    h=hi;next=rk4(old,h,q);turn=2*Math.PI-angle;reason='завершён один круг';
  }
  s=next;time+=h;angle+=turn;f=calcForces(s,q);
  peak=Math.max(peak,Math.abs(Math.hypot(s[0],s[1]-q.R)-q.R));
  const flags=events(time,f);
  for(const k of Object.keys(flags))if(flags[k] && firstEvents[k]===undefined)firstEvents[k]=time;
  if(mode==='loss'){
    const key=['roll','lift','slide'].find(k=>flags[k]);if(key)reason=eventNames[key];
  }
  if(mode==='fixed' && time>=target-1e-10){time=target;reason='истекло заданное время';}
  if(time>=nextSample-1e-10){
    historyRoll.push([time,s[5]]);while(historyRoll.length && historyRoll[0][0]<time-20)historyRoll.shift();
    trail.push([s[0],s[1]]);if(trail.length>2400)trail.shift();nextSample+=.05;
  }
  if(reason)phase='done';
  if(time>=nextRow-1e-10 || reason){capture();if(time>=nextRow-1e-10)nextRow+=2;}
}
function frame(now){
  const elapsed=Math.max(0,Math.min(.10,(now-lastFrame)/1000));lastFrame=now;
  if(phase==='running'){
    accum+=elapsed;const h=+$('dt').value;let moved=false;
    while(accum>=h && phase==='running'){advance(h);accum-=h;moved=true;}
    if(moved)render();
  }
  requestAnimationFrame(frame);
}
$('pause').onclick=startPause;$('reset').onclick=reset;
$('mode').onchange=reset;$('duration').required=true;$('duration').oninput=reset;
controls.forEach(([id])=>$(id).oninput=()=>{clearResearch();reset();});
function setMesh(newMesh,name){
  const measured=measure(newMesh);
  mesh=newMesh;geometry=measured;modelName=name;$('track').value=100;clearResearch();reset();
}
let importId=0;
$('obj').onchange=async e=>{
  const file=e.target.files[0],id=++importId;if(!file)return;
  try {
    if(file.size>4*1024*1024)throw Error('Максимальный размер файла — 4 МБ.');
    const data=await file.text();if(id!==importId)return;
    const candidate=parseObj(data);setMesh(candidate,file.name);$('importMsg').textContent='Геометрия применена.';
  }catch(err){$('importMsg').textContent='Ошибка импорта. '+err.message;}
  finally{if(id===importId)e.target.value='';}
};
$('original').onclick=()=>{importId++;setMesh(sedan(),'Dacia Logan I · седан 1.6, 2004');$('importMsg').textContent='Базовая геометрия восстановлена.';};
$('example').onclick=()=>{
  const lines=['# Coordinates: metres, X forward, Y left, Z up'];let index=1;
  for(const face of sedan()){
    lines.push('g '+face.name);
    for(const v of face.pts)lines.push('v '+v.join(' '));
    lines.push('f '+face.pts.map(()=>index++).join(' '));
  }
  const link=document.createElement('a'),url=URL.createObjectURL(new Blob([lines.join('\n')]));
  link.href=url;link.download='sedan.obj';link.click();setTimeout(()=>URL.revokeObjectURL(url),2000);
};

const sceneCanvas=$('scene');
let azimuth=-1.05,elevation=.42,zoom=1,drag=null;
function canvasContext(canvas) {
  const w=canvas.clientWidth,h=canvas.clientHeight,ratio=Math.min(devicePixelRatio||1,2);
  if(canvas.width!==Math.round(w*ratio)||canvas.height!==Math.round(h*ratio)){
    canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
  }
  const ctx=canvas.getContext('2d');ctx.setTransform(ratio,0,0,ratio,0,0);ctx.clearRect(0,0,w,h);
  return {ctx,w,h};
}
function drawScene() {
  const {ctx,w,h}=canvasContext(sceneCanvas);
  const follow=$('view').value==='follow', dir=azimuth+(follow?s[2]:0);
  const ca=Math.cos(dir),sa=Math.sin(dir),ce=Math.cos(elevation),se=Math.sin(elevation);
  const tx=follow?s[0]:0,ty=follow?s[1]:q.R,tz=follow?.55:0;
  const scale=zoom*(follow?Math.min(w/8,h/4.5):Math.min(w,h)/(2.3*q.R));
  const project=([x,y,z])=>{x-=tx;y-=ty;z-=tz;
    const radial=ca*x+sa*y;
    return [w/2+scale*(-sa*x+ca*y),h*.51-scale*(ce*z-se*radial),ce*radial+se*z];};
  function path(points,fill,stroke,close=false) {
    ctx.beginPath();points.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));
    if(close)ctx.closePath();
    if(fill){ctx.fillStyle=fill;ctx.fill();}if(stroke){ctx.strokeStyle=stroke;ctx.stroke();}
  }
  const floor=(x,y)=>project([x,y,0]);
  const extent=follow?20/zoom:q.R*2.7,grid=follow?2:10;
  ctx.lineWidth=.7;
  for(let x=Math.floor((tx-extent)/grid)*grid;x<tx+extent;x+=grid)path([floor(x,ty-extent),floor(x,ty+extent)],null,'#20313a');
  for(let y=Math.floor((ty-extent)/grid)*grid;y<ty+extent;y+=grid)path([floor(tx-extent,y),floor(tx+extent,y)],null,'#20313a');
  const ring=r=>Array.from({length:241},(_,i)=>{const a=i*Math.PI/120;return floor(r*Math.sin(a),q.R-r*Math.cos(a));});
  path([...ring(q.R+3.1),...ring(q.R-3.1).reverse()],'#344148',null,true);
  ctx.setLineDash([6,5]);ctx.lineWidth=1.2;path(ring(q.R),null,'#9badaf');ctx.setLineDash([]);
  ctx.lineWidth=2;path([...trail.map(p=>floor(...p)),floor(s[0],s[1])],null,'#85e1cb');
  const yaw=s[2],cy=Math.cos(yaw),sy=Math.sin(yaw);
  const global=(x,y,z)=>project([s[0]+cy*x-sy*y,s[1]+sy*x+cy*y,z]);
  const cgX=geometry.rearX+q.lr, roll=s[5],cr=Math.cos(roll),sr=Math.sin(roll),rc=q.h-q.lever;
  const cd=Math.cos(q.delta),sd=Math.sin(q.delta);
  const faces=mesh.map(face=>{
    const wheel=wheelNames.indexOf(face.name);
    const pts=face.pts.map(([x,y,z])=>{
      if(wheel!==-1){
        const [cx,wy]=geometry.centers[wheel],dx=x-cx,dy=y-wy;
        if(wheel<2){x=cx+cd*dx-sd*dy;y=wy+sd*dx+cd*dy;}
        y+=(wheel%2?-1:1)*(q.track-1)*(wheel<2?geometry.tf:geometry.tr)/2;
        y-=geometry.midY;z-=geometry.ground;
      }else{
        const oy=y-geometry.midY,oz=z-geometry.ground-rc;
        y=oy*cr-oz*sr;z=rc+oy*sr+oz*cr;
      }
      return global(x-cgX,y,z);
    });
    return {pts,color:face.color,depth:pts.reduce((a,p)=>a+p[2],0)/pts.length};
  }).sort((a,b)=>a.depth-b.depth);
  ctx.lineWidth=follow?.75:.4;
  for(const f of faces)path(f.pts,f.color,'#263039',true);
  const [mx,my]=global(0,-q.lever*sr,rc+q.lever*cr);
  ctx.strokeStyle='#ffd29a';ctx.lineWidth=1.6;ctx.beginPath();ctx.arc(mx,my,5,0,2*Math.PI);ctx.stroke();
  path([[mx-8,my],[mx+8,my]],null,'#ffd29a');path([[mx,my-8],[mx,my+8]],null,'#ffd29a');
  const meter=follow?1:Math.max(1,Math.round(q.R/4));
  const base=h-20;ctx.lineWidth=1;path([[15,base-4],[15,base],[15+meter*scale,base],[15+meter*scale,base-4]],null,'#a9b9ba');
  ctx.fillStyle='#beccca';ctx.font='11px Consolas, monospace';ctx.fillText(meter+' м',15,base-8);
}
sceneCanvas.onpointerdown=e=>{drag=[e.clientX,e.clientY,azimuth,elevation];sceneCanvas.setPointerCapture(e.pointerId);};
sceneCanvas.onpointermove=e=>{if(!drag)return;azimuth=drag[2]-(e.clientX-drag[0])*.009;elevation=clamp(drag[3]+(e.clientY-drag[1])*.007,.13,1.56);drawScene();};
sceneCanvas.onpointerup=sceneCanvas.onpointercancel=()=>{drag=null;};
sceneCanvas.addEventListener('wheel',e=>{e.preventDefault();zoom=clamp(zoom*Math.exp(-e.deltaY*.001),.45,3);drawScene();},{passive:false});
$('view').onchange=()=>{zoom=1;elevation=$('view').value==='track'?1.1:.42;drawScene();};

function plot(canvas,series,x0,x1,y0,y1,xLabel,dots) {
  const {ctx,w,h}=canvasContext(canvas),left=39,right=w-12,top=12,bottom=h-38;
  const X=x=>left+(x-x0)/(x1-x0)*(right-left),Y=y=>bottom-(y-y0)/(y1-y0)*(bottom-top);
  ctx.font='11px Consolas, monospace';ctx.fillStyle='#acbdbd';ctx.lineWidth=1;
  for(let i=0;i<5;i++){
    const y=y0+(y1-y0)*i/4;
    ctx.strokeStyle='#34444b';ctx.beginPath();ctx.moveTo(left,Y(y));ctx.lineTo(right,Y(y));ctx.stroke();
    ctx.fillText(fmt(y,Math.abs(y1-y0)<5?1:0),2,Y(y)+3);
    const x=x0+(x1-x0)*i/4;ctx.textAlign=i===4?'right':i===0?'left':'center';
    ctx.fillText(fmt(x,(x1-x0)<=3?2:0),X(x),bottom+14);ctx.textAlign='left';
  }
  ctx.fillText(xLabel,left,h-3);
  for(const [index,line] of series.entries()){
    ctx.strokeStyle=ctx.fillStyle=line.color;ctx.lineWidth=2;ctx.beginPath();let start=true;
    for(const [x,y] of line.pts){
      if(y===null){start=true;continue;}if(start)ctx.moveTo(X(x),Y(y));else ctx.lineTo(X(x),Y(y));start=false;
    }
    ctx.stroke();
    if(dots)for(const [x,y] of line.pts){if(y===null)continue;const a=X(x),b=Y(y);ctx.beginPath();
      if(index===1)ctx.rect(a-3,b-3,6,6);else if(index===2){ctx.moveTo(a,b-4);ctx.lineTo(a+4,b+3);ctx.lineTo(a-4,b+3);ctx.closePath();}
      else ctx.arc(a,b,3.2,0,2*Math.PI);ctx.fill();}
  }
}
function drawRoll(){
  const pts=historyRoll.map(p=>[p[0],p[1]*180/Math.PI]);
  pts.push([time,s[5]*180/Math.PI]);
  const lo=Math.min(0,...pts.map(p=>p[1])),hi=Math.max(1,...pts.map(p=>p[1]));
  plot($('rollPlot'),[{color:'#85e1cb',pts}],Math.max(0,time-20),Math.max(1,time),Math.floor(lo),Math.ceil(hi),'t, с',false);
}

const axes={
  h:['Высота центра масс, м',.4,.95],track:['Колея к исходной, %',75,125],mu:['Коэффициент сцепления',.2,1.2],
  k:['Жёсткость крена, кН·м/рад',25,90],lam:['Доля жёсткости спереди, %',30,80],
  front:['Доля массы спереди, %',40,70],R:['Радиус, м',15,150]};
for(const [key,[label]] of Object.entries(axes))$('sweep').add(new Option(label,key));
let worker=null,sweepPoints=[],lastSnap=null,skidData=null;
function drawResearch(){
  const [label,lo,hi]=axes[$('sweep').value];
  const colors=['#85e1cb','#f3b778','#ff928d'];
  const series=['slide','lift','roll'].map((key,i)=>({color:colors[i],pts:sweepPoints.map(p=>[p.x,p.hits[key]])}));
  plot($('sweepPlot'),series,lo,hi,0,250,label+'  ·  v, км/ч по вертикали',true);
}
function cancelResearch(){
  worker?.terminate();worker=null;$('crit').disabled=$('build').disabled=$('skid').disabled=$('sens').disabled=false;$('researchStatus').textContent='';
}
function clearResearch(){cancelResearch();sweepPoints=[];skidData=null;$('critOut').textContent='';$('skidOut').innerHTML='';$('sensOut').innerHTML='';drawSkid(null);drawResearch();}
function vary(snapshot,key,x){
  if(key==='track')return {...snapshot,track:x/100,tf:geometry.tf*x/100,tr:geometry.tr*x/100};
  return {...snapshot,[key]:key==='k'?x*1000:['lam','front'].includes(key)?x/100:x};
}
function research(sweep){
  const kind=typeof sweep==='string'?sweep:'';if(kind)sweep=false;
  cancelResearch();
  const key=$('sweep').value,[,lo,hi]=axes[key],snapshot={...q};lastSnap=snapshot;
  const jobs=kind?[{kind,q:snapshot}]:sweep?Array.from({length:9},(_,i)=>{const x=lo+(hi-lo)*i/8;return {x,q:vary(snapshot,key,x)};}):[{q:snapshot}];
  if(sweep){sweepPoints=[];drawResearch();}else if(!kind)$('critOut').textContent='';
  $('crit').disabled=$('build').disabled=$('skid').disabled=$('sens').disabled=true;$('researchStatus').textContent='Выполняется расчёт…';
  // Worker собирается из текста physicsModule: так он работает и при открытии файла с диска.
  const source=`const physicsModule=${physicsModule.toString()};const P=physicsModule();onmessage=e=>{for(const job of e.data){postMessage(job.kind==="skid"?{kind:"skid",...P.skidpad(job.q)}:job.kind==="sens"?{kind:"sens",...P.sensitivity(job.q)}:{x:job.x,hits:P.thresholds(job.q)});}postMessage({done:true});};`;
  const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
  worker=new Worker(url);URL.revokeObjectURL(url);
  worker.onerror=()=>{cancelResearch();$('researchStatus').textContent='Ошибка фонового расчёта.';};
  worker.onmessage=({data})=>{
    if(data.done){cancelResearch();$('researchStatus').textContent='Расчёт завершён.';return;}
    if(data.kind==='skid'){showSkid(data);return;}
    if(data.kind==='sens'){showSens(data);return;}
    if(sweep){
      sweepPoints.push(data);drawResearch();$('researchStatus').textContent='Рассчитано точек: '+sweepPoints.length+' из 9.';
    }else{
      const threshold=v=>v===null?'не обнаружено':(v===10?'≤ ':'')+fmt(v,1)+' км/ч';
      const a=analytic(snapshot);
      $('critOut').innerHTML='<table><thead><tr><th>Событие</th><th>Модель</th><th>Простой ориентир</th></tr></thead><tbody>'+
        [['Скольжение',data.hits.slide,fmt(a.slide,1)+' км/ч'],['Отрыв колеса',data.hits.lift,'—'],
        ['Отрыв двух колёс',data.hits.roll,fmt(a.roll,1)+' км/ч']].map(([label,v,ref])=>'<tr><td>'+label+'</td><td>'+threshold(v)+'</td><td>'+ref+'</td></tr>').join('')+'</tbody></table>';
    }
  };
  worker.postMessage(jobs);
}
$('skid').onclick=()=>research('skid');$('sens').onclick=()=>research('sens');
function drawSkid(d){
  const c=$('skidPlot');if(!d||!d.pts.length){canvasContext(c);return;}
  const x1=Math.max(20,d.pts.at(-1).kmh),d0=Math.atan(lastSnap.L/lastSnap.R)*rad,ys=d.pts.map(p=>p.delta*rad);
  plot(c,[{color:'#85e1cb',pts:d.pts.map((p,i)=>[p.kmh,ys[i]])},{color:'#f3b778',pts:[[10,d0],[x1,d0]]}],10,x1,0,Math.ceil(Math.max(d0,...ys)+1),'Скорость, км/ч · угол руля, ° по вертикали',false);
}
function showSkid(d){
  skidData=d;const a=analytic(lastSnap),dg=x=>fmt(x*rad,2);
  const v=x=>x===null?(d.limit?'равновесия нет выше '+fmt(d.limit,1)+' км/ч':'не обнаружено'):fmt(x,1)+' км/ч';
  const rows=[['Скольжение (90 % оси)',v(d.th.slide),fmt(a.slide,1)+' км/ч, √(μgR)'],['Отрыв колеса',v(d.th.lift),'—'],['Отрыв двух колёс',v(d.th.roll),fmt(a.roll,1)+' км/ч']];
  $('skidOut').innerHTML='<table><thead><tr><th>Событие</th><th>Модель</th><th>Ориентир</th></tr></thead><tbody>'+rows.map(r=>'<tr><td>'+r.join('</td><td>')+'</td></tr>').join('')+'</tbody></table>'+
   '<p class="muted read">Для порога 90 % ожидается около 0,95 от √(μgR). Получено: '+(d.th.slide?fmt(d.th.slide/a.slide,2):'—')+'.</p>'+
   '<p class="muted read">Проверка линейной теории. Градиент недостаточной поворачиваемости: модель '+(d.Ks===null?'—':dg(d.Ks))+' °/g, формула (Wf−Wr)/(2Cα) даёт '+dg(d.Kl)+' °/g. При 60 км/ч и фиксированном руле atan(L/R) радиус по линейной теории '+fmt(d.Rlin,1)+' м, в динамическом расчёте '+fmt(d.Rdyn,1)+' м.</p>';
  drawSkid(d);
}
function showSens(d){
  const f=x=>x===null?'—':fmt(x,1),cell=(r,k)=>'<td>'+f(r.lo[k])+' / '+f(r.hi[k])+'</td>';
  $('sensOut').innerHTML='<table><thead><tr><th>Параметр</th><th>Скольжение, skidpad</th><th>Отрыв колеса, skidpad</th><th>Скольжение, фикс. руль</th></tr></thead><tbody><tr><td>База</td><td>'+f(d.base.slide)+'</td><td>'+f(d.base.lift)+'</td><td>'+f(d.base.fixed)+'</td></tr>'+
   d.rows.map(r=>'<tr><td>'+r.label+'</td>'+['slide','lift','fixed'].map(k=>cell(r,k)).join('')+'</tr>').join('')+'</tbody></table><p class="muted read">Скорости в км/ч в виде «−20 % / +20 %». Прочерк — событие не обнаружено до 250 км/ч. Параметр почти не меняет результат — вывод к нему устойчив.</p>';
}
$('crit').onclick=()=>research(false);$('build').onclick=()=>research(true);
$('sweep').onchange=()=>{cancelResearch();sweepPoints=[];drawResearch();};
reset();drawResearch();lastFrame=performance.now();requestAnimationFrame(frame);
new ResizeObserver(()=>{render();drawResearch();drawSkid(skidData);}).observe(sceneCanvas.parentElement);
