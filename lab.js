'use strict';
const el = id => document.getElementById(id);
const modes = {
  lqr: {name:'LQR', color:'#b54720', dash:''},
  predict: {name:'Predictor', color:'#115989', dash:'8 3'},
  pid: {name:'PID', color:'#14726a', dash:'3 3'},
  open: {name:'Fixed 6 V', color:'#66597d', dash:'9 3 2 3'}
};
const defaults = {delay:6, offset:1, limit:12, noise:0, seed:42};
const inputs = [
  ['delay','Delay',0,30,1,'ms'], ['offset','Initial offset',-3,3,0.25,'mm'],
  ['limit','Voltage limit',7,18,1,'V'], ['noise','Position noise',0,50,1,'µm']
];
const traces = {x:['Gap (mm)',10,.25],i:['Current (A)',1,.1],u:['Voltage (V)',6,1]};
let params = {...defaults}, field='x', active='lqr', visible=new Set(['lqr','predict']);
let runs={}, time=0, frame=0, scale, duration;
const last = m => runs[m].samples.at(-1);
const timeText = t => t.toFixed(Number.isInteger(t) ? 0 : 2)+' ms';
function fillRange(node) {
  node.style.setProperty('--progress', (node.value-node.min)/(node.max-node.min)*100+'%');
}

el('controls').innerHTML = inputs.map(([id,label,min,max,step])=>
  '<div><label for="'+id+'">'+label+' <output for="'+id+'" id="'+id+'Out"></output></label>'+
  '<input type="range" id="'+id+'" min="'+min+'" max="'+max+'" step="'+step+'"></div>').join('');
for (const [id] of inputs) {
  el(id).oninput = () => {params[id] = +el(id).value; calculate();};
}
document.querySelectorAll('[data-delay]').forEach(button => button.onclick = () => {
  params.delay=+button.dataset.delay;
  calculate();
});
document.querySelectorAll('[data-field]').forEach(button=> button.onclick=()=>{
  field=button.dataset.field;
  drawTrace();
});
el('reset').onclick = () => {
  params={...defaults};
  field='x'; active='lqr'; visible=new Set(['lqr','predict']);
  calculate();
};
el('track').onchange = e=>selectMode(e.target.value);

function swatch(m) {
  const pattern = m==='lqr' ? '' : m==='pid' ? 'dotted' : 'dashed';
  return '<span class="swatch '+pattern+'" style="--color:'+modes[m].color+'"></span>'+modes[m].name;
}
for (const m of Object.keys(modes)) {
  const button=document.createElement('button');
  button.innerHTML=swatch(m);
  button.className='legend'; button.id='key-'+m;
  button.title='Show or hide '+modes[m].name;
  button.onclick=()=>{
    if (!visible.has(m)) visible.add(m);
    else if (visible.size>1) visible.delete(m);
    if (!visible.has(active)) selectMode(visible.values().next().value);
    else drawTrace();
  };
  el('key').append(button);
  const tr=document.createElement('tr');
  tr.id='row-'+m;
  tr.innerHTML='<th scope="row"><button class="mode">'+swatch(m)+'</button></th>'+'<td></td>'.repeat(5);
  tr.onclick=()=>selectMode(m);
  el('results').append(tr);
}

function selectMode(m){
  stop();
  active=m;
  visible.add(active);
  el('track').value=active;
  duration=last(active).t;
  el('time').max=Math.ceil(duration);
  for (const id of Object.keys(modes)) {
    const row=el('row-'+id);
    row.classList.toggle('selected',id===m);
    row.querySelector('button').setAttribute('aria-pressed',String(id===m));
  }
  time=0;
  drawTrace();
}

function calculate(){
  for (const [id,,,,,unit] of inputs){
    const val=params[id];
    el(id).value=val;
    const label=(id==='offset'&&val>0?'+':'')+val+' '+unit;
    el(id+'Out').textContent=label;
    el(id).setAttribute('aria-valuetext',label);
    fillRange(el(id));
  }
  document.querySelectorAll('[data-delay]').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.delay===params.delay)));
  for (const m of Object.keys(modes)) {
    const r=Maglev.simulate({...params,mode:m});
    runs[m]=r;
    const vals=r.exit ? ['Exit at '+timeText(last(m).t),'—','—','—','—'] :
      [r.settling===null?'Unsettled':timeText(r.settling),r.rms.toFixed(3)+' mm',
       r.peakCurrent.toFixed(3)+' A',r.energy.toFixed(3)+' J',r.clipped];
    el('row-'+m).querySelectorAll('td').forEach((td,j)=> td.textContent=vals[j]);
  }
  selectMode(active);
  drawPoles();
}

// A shared linear scale keeps the pointer, time scrubber and SVG traces aligned.
function axes(container, end, dx, xlabel, ylabel, low, high, dy, height) {
  const w=Math.max(container.clientWidth,245), left=dy===.025?65:60, right=w-16;
  const x = t=>left+t/end*(right-left);
  const y = v=>height-40-(v-low)/(high-low)*(height-56);
  const label=(cx,cy,text,at='middle')=>'<text x="'+cx+'" y="'+cy+'" text-anchor="'+at+'">'+text+'</text>';
  let html='<svg width="100%" height="'+height+'" viewBox="0 0 '+w+' '+height+'" aria-label="'+ylabel+' versus '+xlabel+'" role="img">';
  for (let t=0;t<=end;t+=dx) {
    html+='<path stroke="#e7ebee" d="M'+x(t)+' 16V'+y(low)+'"/>'+label(x(t),height-23,t);
  }
  for (let j=0;j<=Math.round((high-low)/dy);j++){
    const v=low+j*dy;
    html+='<path stroke="#dbe1e6" d="M'+left+' '+y(v)+'H'+right+'"/>'+label(left-8,y(v)+4,Number(v.toFixed(3)),'end');
  }
  html+='<path stroke="#526072" d="M'+left+' 16V'+y(low)+'H'+right+'" fill="none"/>'+
    '<text text-anchor="middle" class="axis" x="'+x(end/2)+'" y="'+(height-2)+'">'+xlabel+'</text>'+
    '<text class="axis" text-anchor="middle" transform="translate(13 '+(height/2-12)+') rotate(-90)">'+ylabel+'</text>';
  return {x,y,html,w,low,high,left,right,from:pos=>(pos-left)/(right-left)*end};
}

function drawTrace(){
  document.querySelectorAll('[data-field]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.field===field)));
  const [unit,target,minimum]=traces[field];
  let low=target-minimum, high=target+minimum;
  for (const m of Object.keys(modes)) el('key-'+m).setAttribute('aria-pressed',String(visible.has(m)));
  for (const m of visible) for (const s of runs[m].samples){
    low=Math.min(low,s[field]); high=Math.max(high,s[field]);
  }
  const step=[.05,.1,.2,.25,.5,1,2,2.5,4,5,10].find(d=>(high-low)/d<=5.2)||10;
  low=Math.floor((low+.000001)/step)*step;
  high=Math.ceil((high-.000001)/step)*step;
  const h=el('trace').clientWidth<410?214:230;
  const horizon=Math.max(...Array.from(visible,m=>last(m).t));
  const tick=[5,10,20,25,50,100].find(interval=>horizon<=5*interval);
  scale=axes(el('trace'),Math.ceil(horizon/tick)*tick,tick,'Time (ms)',unit,low,high,step,h);
  const {x,y,left,right}=scale;
  let html=scale.html;
  if(field==='x')html+='<rect x="'+left+'" y="'+y(10.05)+'" width="'+(right-left)+'" height="'+(y(9.95)-y(10.05))+'" fill="#125c90" opacity=".08"/>';
  html+='<path stroke="#8395a3" stroke-dasharray="4 4" d="M'+left+' '+y(target)+'H'+right+'"/>';
  for (const m of visible){
    const points=runs[m].samples.map((s,i)=>(i?(field==='u'?'H':'L'):'M')+x(s.t).toFixed(2)+(field==='u'&&i?'V':' ')+y(s[field]).toFixed(2)).join('');
    html+='<path fill="none" stroke="'+modes[m].color+'" stroke-width="'+(m===active?2.1:1.9)+'" stroke-linejoin="round" stroke-dasharray="'+modes[m].dash+'" d="'+points+'"/>';
    if (runs[m].exit) html+='<circle r="3.5" cx="'+x(last(m).t)+'" cy="'+y(last(m)[field])+'" fill="'+modes[m].color+'"/>';
  }
  el('trace').innerHTML=html+'<g id="cursor"></g></svg>';
  seek(time);
}

function drawPoles(){
  const data=MaglevDesign.radii, d=params.delay, color=r=>r<1?'#165e8a':'#b54720';
  const {x,y,html}=axes(el('poles'),30,5,'Feedback delay (ms)','Spectral radius',.925,1.075,.025,226);
  const dots=data.map((r,j)=>'<circle cx="'+x(j)+'" cy="'+y(r)+'" fill="'+color(r)+'" r="3.2"/>').join('');
  el('poles').innerHTML=html+'<path stroke="#26384a" stroke-dasharray="5 4" d="M'+x(0)+' '+y(1)+'H'+x(30)+'"/>'+
    '<polyline points="'+data.map((r,j)=>x(j)+','+y(r)).join(' ')+'" fill="none" stroke="#90a5b1"/>'+dots+
    '<circle cx="'+x(d)+'" cy="'+y(data[d])+'" fill="none" stroke="#18344c" stroke-width="1.6" r="7"/></svg>';
  el('verdict').textContent='At '+d+' ms, ρ = '+data[d].toFixed(5)+'. The equilibrium is locally '+(data[d]<1?'stable.':'unstable.');
  el('poles').onclick=e=>{
    const rect=el('poles').getBoundingClientRect();
    params.delay=Math.max(0,Math.min(30,Math.round((e.clientX-rect.left-x(0))/(x(1)-x(0)))));
    calculate();
  };
}

// The magnet is fixed. The sphere position follows the computed gap at 4 px/mm.
el('turns').innerHTML=Array.from({length:11},(_,n)=>'<use href="#turn" y="'+(29+n*5.36)+'"/>').join('');
el('field').innerHTML=[1,2,3].map(n=>'<path d="M'+(146+n*3)+' 105C'+(84-10*n)+' 139 '+(73-11*n)+' 30 134 16M'+(182-n*3)+' 105C'+(244+10*n)+' 139 '+(255+11*n)+' 30 194 16"/>').join('');
function seek(t){
  time=t>=duration?duration:Math.min(duration,Math.max(0,Math.round(t)));
  const s=time===duration?last(active):runs[active].samples[time];
  const y=106+4*s.x;
  el('sphere').setAttribute('transform','translate(164 '+(y+25)+')');
  el('ballLabel').setAttribute('y',Math.min(247,y+45));
  // Direction markers only. Hide the force arrow at very small gaps or zero current.
  el('attraction').setAttribute('visibility',s.x>5.5 && s.i>0.0001?'visible':'hidden');
  el('magnetic').setAttribute('d','M0 -25v-'+Math.min(29,4*s.x-3));
  el('bar').setAttribute('d','M164 '+y+'H250');
  el('gap').setAttribute('y',(y+106)/2+5);
  el('dim').setAttribute('d','M238 107V'+(y-1));
  el('field').style.opacity=String(Math.min(.78,.45*s.i));
  el('time').value=Math.ceil(time);fillRange(el('time'));
  el('clock').textContent=timeText(time);
  el('time').setAttribute('aria-valuetext',timeText(time));
  const cx=scale.x(time), cy=scale.y(s[field]);
  el('cursor').innerHTML='<path d="M'+cx+' 16V'+scale.y(scale.low)+'" stroke="'+modes[active].color+'" stroke-opacity=".5" stroke-dasharray="2 3"/>'+
    '<circle cx="'+cx+'" cy="'+cy+'" r="4.3" stroke="#fff" stroke-width="1.4" fill="'+modes[active].color+'"/>';
  el('reading').innerHTML='<b>'+modes[active].name+'</b> &nbsp; '+s.x.toFixed(3)+' mm &nbsp; · &nbsp; '+s.i.toFixed(3)+' A &nbsp; · &nbsp; '+s.u.toFixed(2)+' V'+(runs[active].exit?' &nbsp; · &nbsp; Model exit at '+timeText(duration):'');
}

function stop(){
  cancelAnimationFrame(frame);frame=0;
  el('reading').setAttribute('aria-live','polite');
  el('play').setAttribute('aria-label','Play simulation');
  el('play').innerHTML='<svg viewBox="0 0 18 18" aria-hidden="true"><path d="M5 3l10 6-10 6z" fill="currentColor"/></svg>';
}
el('play').onclick=()=>{
  if(frame){stop();return;}
  if(time>=duration) seek(0);
  el('play').setAttribute('aria-label','Pause simulation');
  el('play').innerHTML='<svg viewBox="0 0 18 18" aria-hidden="true"><path d="M6 4v10M12 4v10" style="stroke-width:3"/></svg>';
  el('reading').setAttribute('aria-live','off');
  const start=performance.now()-10*time;
  function tick(now){
    seek((now-start)/10);
    if(time>=duration) stop();
    else frame=requestAnimationFrame(tick);
  }
  frame=requestAnimationFrame(tick);
};
el('time').oninput=e=>{stop();seek(+e.target.value);};
function scrub(e){
  stop();
  seek(scale.from(e.clientX-el('trace').getBoundingClientRect().left));
}
el('trace').onpointerdown=e=>{el('trace').setPointerCapture(e.pointerId);scrub(e);};
el('trace').onpointermove=e=>{if(el('trace').hasPointerCapture(e.pointerId))scrub(e);};

el('export').onclick=()=>{
  const header='controller,delay_ms,offset_mm,limit_V,noise_um,seed,time_ms,gap_mm,velocity_m_s,current_A,voltage_V,terminal_exit';
  const csv=[header];
  for (const [m,r] of Object.entries(runs)){
    for (const s of r.samples){
      csv.push([m,params.delay,params.offset,params.limit,params.noise,params.seed,s.t,s.x,s.v,s.i,s.u,Number(r.exit&&s===last(m))].join(','));
    }
  }
  const a=document.createElement('a');
  a.href=URL.createObjectURL(new Blob([csv.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
  a.download='maglev-'+params.delay+'ms.csv'; a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),1500);
};
calculate();
new ResizeObserver(()=>{drawTrace();drawPoles();}).observe(el('trace'));
window.addEventListener('resize',drawPoles);
