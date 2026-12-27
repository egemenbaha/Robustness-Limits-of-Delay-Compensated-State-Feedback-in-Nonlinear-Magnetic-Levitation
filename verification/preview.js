'use strict';
// A GitHub cover figure built directly from the simulation samples.
const {simulate} = require('../engine.js');
const {writeFileSync} = require('node:fs');
const {join} = require('node:path');
const x=t=>80+1.74*t, y=v=>199-(v-10)*98;
let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="340" viewBox="0 0 1000 340">
<title>Gap from the electromagnet after release, with a six millisecond delay</title>
<rect width="1000" height="340" fill="#fcfcfa"/>
<g fill="#15293c" font-family="Georgia, serif">
<text x="34" y="37" font-size="24">A 1 mm release with 6 ms of feedback delay</text>
<text x="966" y="35" text-anchor="end" font-size="16">Maglev Lab</text>
<path stroke="#20384b" d="M34 54H966"/>
<g font-size="15" font-family="Helvetica,Arial,sans-serif" fill="#4a6074">\n`;
for(let i=0;i<=500;i+=100)svg+='<path stroke="#e0e5e9" d="M'+x(i)+' 76V286"/><text text-anchor="middle" x="'+x(i)+'" y="307">'+i+'</text>\n';
for(let v=9.5;v<11.1;v+=.5)svg+='<path stroke="'+(v===10?'#8a98a4':'#e0e5e9')+'" d="M80 '+y(v)+'H950"/><text text-anchor="end" x="69" y="'+(y(v)+5)+'">'+v.toFixed(1)+'</text>\n';
svg+='<text x="515" y="328" text-anchor="middle">Time (ms)</text><text transform="translate(22 182) rotate(-90)" text-anchor="middle">Gap (mm)</text>\n';
for(const [mode,color,label,left] of [['lqr','#b34520','Delayed LQR',485],['predict','#125584','LQR with state prediction',682]]){
  const r=simulate({mode,delay:6,offset:1,limit:12});
  const d=r.samples.map(s=>x(s.t).toFixed(2)+','+y(s.x).toFixed(2)).join(' ');
  svg+='<g stroke="'+color+'" stroke-width="2.7" fill="none" stroke-linejoin="round"'+(mode==='predict'?' stroke-dasharray="9 3"':'')+'><polyline points="'+d+'"/><path d="M'+left+' 92h34"/></g><text x="'+(left+44)+'" y="97" fill="'+color+'">'+label+'</text>\n';
}
writeFileSync(join(__dirname,'../paper/response.svg'),svg+'</g></g></svg>\n');
