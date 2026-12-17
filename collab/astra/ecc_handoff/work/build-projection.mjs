import { readFileSync as read,writeFileSync as write } from 'node:fs';
import MarkdownIt from 'markdown-it';
import { katex } from '@mdit/plugin-katex';
const s=read('outputs/projection.md','utf8');
const md=new MarkdownIt({html:false,linkify:false,typographer:false});
md.use(katex,{throwOnError:true,logger:()=> 'ignore'});
const headings=[];
let html=md.render(s).replace(/<h([23])>(.*?)<\/h\1>/g,(_,level,label)=>{
 const [ref,...title]=label.split('　'); const id='p'+ref.replace('.','-');
 headings.push({level,ref,id,text:title.join('　')});
 return '<h'+level+' id="'+id+'"><a href="#'+id+'"><span>'+ref+'</span>'+title.join('　')+'</a></h'+level+'>';
}).replaceAll('<table>','<div class="wide"><table>').replaceAll('</table>','</table></div>');
console.log('headings',headings.length,'tables',html.match(/<table>/g)?.length,'math',html.match(/class="katex"/g)?.length,'formulas by delim',((s.match(/\$/g)||[]).length-(s.match(/\$\$/g)||[]).length)/2,'unparsed $',html.match(/\$/g)?.length||0);
if (html.indexOf('$')>=0) console.log(html.match(/.{0,35}\$.{0,45}/g)?.slice(0,10));
const toc=headings.map(h=>'<a class="h'+h.level+'" href="#'+h.id+'"><span>'+h.ref+'</span>'+h.text+'</a>').join('');
let kcss=read('work/node_modules/katex/dist/katex.min.css','utf8');
kcss=kcss.replace(/src:url\(fonts\/([^)]+\.woff2)\)[^}]+/g,(_,font)=>'src:url(data:font/woff2;base64,'+read('work/node_modules/katex/dist/fonts/'+font).toString('base64')+') format("woff2")');
const css=`
:root{--text:#182932;--brand:#09685d;--light:#ebf5f2;--dark:#123947;--border:#cbdedc;--mute:#53696f;--bg:#f5f7f6}
*{box-sizing:border-box}body{background:var(--bg);margin:0;color:var(--text);font-family:-apple-system,'PingFang SC','Noto Sans CJK SC',system-ui,sans-serif;font-size:16px;line-height:1.91}
a{color:var(--brand);text-underline-offset:3px;text-decoration-thickness:1px}a:hover{color:#964019}
header{background:var(--dark);color:#fafdfc;padding:.66rem 5%;letter-spacing:.08em;font-size:13px;display:flex;justify-content:space-between}
main{display:grid;grid-template-columns:255px minmax(0,1fr);gap:25px;max-width:1330px;margin:30px auto 60px;padding:0 24px}
nav{position:sticky;top:24px;max-height:calc(100vh - 48px);align-self:start;overflow:auto;padding:0 4px 18px 0}
nav a{display:flex;font-size:14px;line-height:1.55;gap:.5em;color:var(--text);text-decoration:none;padding:.28em 0}nav .h2{font-size:15px;font-weight:660;margin-top:12px}
nav .h3{font-size:13px;color:var(--mute);padding-left:9px}nav span{min-width:1.7em;color:var(--brand);font-variant-numeric:tabular-nums}nav a:hover{color:var(--brand);text-decoration:underline}
article{background:white;border:1px solid #e4ecea;border-radius:5px;padding:clamp(18px,4vw,59px);min-width:0}
h1{margin:0;line-height:1.35;color:var(--dark);font-size:clamp(25px,3vw,36px);font-family:Georgia,'Songti SC',serif;font-weight:720;letter-spacing:.02em}
h1+p{color:var(--mute);font-size:.875rem;margin:12px 0 1.6rem}
h2,h3{line-height:1.55;scroll-margin:20px}h2{padding-top:1.35rem;border-top:1px solid var(--border);margin:2.4rem 0 1rem;font-size:1.48em}
h2:first-of-type{margin-top:1.5rem}h3{font-size:1.17em;margin:2.1rem 0 .7rem}
h2 a,h3 a{color:var(--dark);text-decoration:none}h2 span,h3 span{font-family:Georgia,serif;color:var(--brand);margin-right:.8rem;letter-spacing:.04em}
p{margin:.9em 0;overflow-wrap:break-word}strong{color:var(--dark)}.wide{overflow-x:auto;padding:0 0 6px;margin:1.1em 0}
table{border-spacing:0;border-collapse:collapse;width:100%;font-size:14.5px;line-height:1.65;font-variant-numeric:tabular-nums}
th,td{padding:10px 13px;text-align:left;border-bottom:1px solid var(--border);vertical-align:middle}
th{background:#e5f1ef;color:var(--dark);white-space:nowrap;border-top:2px solid var(--brand)}tr:nth-child(even) td{background:#f7faf9}
.wide td{min-width:8em;overflow-wrap:anywhere}.wide th{white-space:normal;min-width:6em} code{overflow-wrap:anywhere} .katex-block{scrollbar-width:thin} .wide tr:nth-child(even) td{background:#f9fbfa}
.katex{font-size:1.055em}.katex-block{overflow-x:auto;overflow-y:hidden;padding:.6em 1em;background:#f7faf9;border-left:3px solid #96cbbf}
.katex-display{margin:.23em auto!important;text-align:left;min-width:max-content}
.katex-display>.katex{font-size:1.08em}.katex-display>.katex>.katex-html{white-space:nowrap}
ul{padding-left:1.45em}li{margin-bottom:.45em}code{background:var(--light);padding:.1em .22em;font-size:.92em}
.mobile{display:none}footer{margin-top:3em;font-size:13px;color:var(--mute);border-top:1px solid var(--border);padding-top:1em}footer pre{white-space:pre-wrap;line-height:1.55}
@media(max-width:1050px){main{grid-template-columns:minmax(0,1fr);max-width:920px;padding:0 14px;margin-top:18px}nav{display:none}.mobile{display:block}.mobile summary{cursor:pointer;color:var(--brand)}.mobile a{display:block;font-size:14px}.mobile span{margin-right:1em}.mobile .h3{padding-left:1.4em}}
@media(max-width:640px){body{font-size:15px}main{padding:0;border:0;margin:0 auto 20px}article{padding:23px 16px}h1{text-wrap:balance;margin-top:.5em}h2{font-size:1.3em}header{font-size:11px}table{font-size:13.5px}td,th{padding:9px}.katex-block{padding:.4em .55em}}
@media print{body{font-size:10.5pt;background:white}main{display:block;margin:0;padding:0}article{border:0;padding:0}nav,header,.mobile,footer{display:none}h2,h3{break-after:avoid}tr,.katex-block{break-inside:avoid}.katex-block{font-size:9pt}.wide{overflow:visible}table{font-size:9.25pt}a{text-decoration:none}}
`;
const responsiveCss=`
h1{text-wrap:balance}nav a{overflow-wrap:anywhere}nav span{flex:none}
.wide table td:not(:first-child),.wide table th:not(:first-child){min-width:0;padding:8px 10px}
.mobilekey{display:none}
@media screen and (max-width:680px){
.wide{overflow:visible}table,tbody,tr,td{display:block;width:100%}thead{display:none}tr{border:1px solid var(--border);margin-bottom:14px;border-radius:4px;overflow:hidden}td{border-bottom:1px solid #e4ecea;text-align:left!important;font-size:14px;padding:9px 12px!important}td:last-child{border:0}.mobilekey{display:block;margin:.12em 0 .35em;font-weight:600;color:var(--brand);font-size:12px}td:first-child{background:#e5f1ef!important;color:var(--dark);font-weight:650}td:first-child .mobilekey{display:none}
}
`;
html=html.replace(/<table>[\s\S]*?<\/table>/g,t=>{
 const keys=[...t.matchAll(/<th(?:\s[^>]*)?>(.*?)<\/th>/g)].map(m=>m[1]);
 let j=0;
 return t.replace(/<td(?:\s[^>]*)?>/g,tag=>tag+'<span class="mobilekey">'+keys[j++%keys.length]+'</span>')
});
html=html.replace('href="projection.html#coverage"','href="#coverage"').replace('<h3 id="p1-3"',read('work/direction/chart.html','utf8')+'<h3 id="p1-3"');
const license=read('work/node_modules/katex/LICENSE','utf8');
const out='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>首次重合与生日均值 · 有限平面与受限二元和</title><style>'+kcss+css+responsiveCss+'</style></head><body><header><b>算法与数论　 /　研究笔记</b><span>2026.12.17</span></header><main><nav aria-label="章节目录">'+toc+'</nav><article><details class="mobile"><summary>章节目录</summary>'+toc+'</details>'+html+'<footer><a href="#p1">返回结论</a>　·　公式由 KaTeX 离线排版<details><summary>KaTeX 许可</summary><pre>'+license+'</pre></details></footer></article></main></body></html>';
write('outputs/projection.html',out);
