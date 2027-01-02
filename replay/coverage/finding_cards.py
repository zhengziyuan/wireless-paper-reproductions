"""Render local issue browser from the public, validated CSV. No network calls."""
from base64 import b64encode
from hashlib import sha256
import json

STYLES="""
:root{--ink:#183343;--quiet:#496170;--teal:#05655c;--edge:#d4e0e3;--pale:#e7f3ef;--bg:#f3f7f6}
*{box-sizing:border-box}
body{margin:0;color:var(--ink);background:var(--bg);font:16px/1.65 "Segoe UI","Microsoft YaHei","PingFang SC",system-ui,sans-serif;font-variant-numeric:tabular-nums}
[hidden]{display:none!important} h1,h2,h3,p{margin:0} h1{font-size:clamp(22px,3vw,29px);letter-spacing:.025em}
a{color:var(--teal);text-decoration-color:#8bb9af;text-underline-offset:4px;overflow-wrap:anywhere}
button,input,select{min-width:0;max-width:100%;color:inherit;font:inherit;background:white;border-radius:6px;border:1px solid #a3b8be;padding:7px 11px}
button,select{cursor:pointer}
button:hover,a:hover{color:#004940;background:#e8f3ef}
:focus-visible{outline:3px solid #b14810;outline-offset:2px}
.wrap{max-width:1416px;margin:0 auto;padding:0 clamp(14px,3vw,44px)}
header{border-top:5px solid var(--teal);padding:21px 0 16px;background:#fff;border-bottom:1px solid var(--edge)}
.top,.tools,.nav,.meta,.links{display:flex;align-items:center;flex-wrap:wrap;gap:10px 18px}
.top,.meta{justify-content:space-between}
.nav{font-size:14px;font-weight:600}
.cap{color:var(--teal);font-size:12px;font-weight:750;letter-spacing:.13em}
#overview{font-size:14px;color:var(--quiet);margin-top:5px;max-width:82ch}
.tools{display:grid;grid-template-columns:minmax(164px,1fr) minmax(168px,1fr) minmax(182px,2.1fr) auto;gap:13px;padding:21px 0 18px;align-items:end}
.tools label{font-size:13px;font-weight:700;color:var(--quiet)}
.tools select,.tools input{display:block;margin-top:4px;width:100%;height:44px;font-size:16px;font-weight:450;color:var(--ink)}
.tools button{min-height:44px;font-size:15px;color:var(--teal);font-weight:600}
main{display:grid;grid-template-columns:minmax(285px,29fr) minmax(0,71fr);align-items:start;gap:18px;padding-bottom:32px}
aside,article{border:1px solid var(--edge);border-radius:12px;background:white;min-width:0}
aside{position:sticky;top:12px}
.meta{border-bottom:1px solid var(--edge);padding:11px 14px;color:var(--quiet);font-size:14px}
#hits{color:var(--ink);font-weight:700}
#list{padding:5px;max-height:calc(100vh - 116px);overflow-y:auto;overscroll-behavior:contain}
#list button{display:block;color:var(--ink);border:0;border-inline-start:4px solid transparent;text-align:left;width:100%;border-radius:5px;margin:1px 0;padding:12px 12px 13px;font-weight:600;font-size:15px;line-height:1.54}
#list button[aria-current=true]{background:var(--pale);border-color:var(--teal)}
#list small{font-size:12px;color:var(--quiet);font-weight:500;display:block;line-height:1.6;margin-bottom:4px}
#list .key{color:var(--teal);font-weight:700;margin-right:8px}
article{padding:clamp(16px,3vw,32px);overflow-wrap:anywhere;scroll-margin-top:12px}
h2{font-size:clamp(21px,2.3vw,28px);line-height:1.42;margin:12px 0}
.tag{font-size:14px;font-weight:700;color:var(--teal)}
.badge{display:inline-block;margin-right:12px;padding:2px 9px;border-radius:5px;background:var(--pale)}
.error{color:#8e390f;background:#fff0df}
.note{color:var(--quiet);font-size:14px;margin:5px 0 16px}
.block{border-top:1px solid var(--edge);display:grid;grid-template-columns:112px 1fr;gap:20px;padding:17px 0}
.block p{line-height:1.85}
.block h3{font-size:16px;color:var(--teal);line-height:1.85}
.links{gap:6px 18px;margin:5px 0 14px;font-size:14px;font-weight:600}
figure{margin:22px 0 0;border-top:1px solid var(--edge);padding:18px 0 0}
figcaption{font-size:15px;font-weight:650;margin-bottom:6px}
figure img{width:100%;max-height:1000px;object-fit:contain;display:block}
footer{border-top:1px solid var(--edge);display:flex;justify-content:space-between;align-items:center;gap:12px;padding-top:16px;font-size:14px;color:var(--quiet)}
footer button{font-size:15px}
button:disabled{color:var(--quiet);background:#f0f4f6;cursor:default;border-color:var(--edge)}
@media(max-width:860px){
 .tools{grid-template-columns:1fr 1fr;gap:10px}main{grid-template-columns:minmax(0,1fr)}
 .tools label:nth-child(3){grid-column:1/-1}.tools button{grid-column:1/-1}
 aside{position:static}#list{max-height:29vh}#list button{font-size:14px;padding:9px 10px}
 .block{display:block;padding:13px 0}.block h3{margin-bottom:3px}footer{gap:5px}
}
@media(max-width:415px){.tools select{font-size:14px;padding-left:4px;padding-right:2px}}
@media print{header{border:0}.tools,aside,footer,.nav{display:none}main{display:block}article{border:0;padding:0}figure{break-inside:avoid}.block{break-inside:avoid}}
"""

LAYOUT="""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' file:; base-uri 'none'; form-action 'none'; style-src 'sha256-@STYLE_HASH@'; script-src 'sha256-@CODE_HASH@'">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>实现核查与改进 · 六篇无线通信论文复现</title>
<style>@STYLE@</style>
</head>
<body>
<header>
 <div class="wrap top">
  <div><div class="cap">WIRELESS REPRODUCTIONS &nbsp; / &nbsp; 06 STUDIES</div>
   <h1>实现核查与改进</h1>
   <p id="overview"></p></div>
  <nav class="nav" aria-label="本地文件">
   <a href="explore.html">图表与双语言核查</a><a href="../CORRECTIONS.zh.md">算法说明</a>
   <a href="../THEORY.zh.md">推导</a><a href="findings.csv">CSV</a>
  </nav>
 </div>
</header>
<div class="wrap">
 <div class="tools" role="search" aria-label="查找问题">
  <label>研究<select id="study"><option value="">全部论文</option></select></label>
  <label>类别<select id="kind"><option value="">全部类别</option></select></label>
  <label>关键词或图号<input id="find" type="search" placeholder="例如  图 10 保护、桥径、C-01" autocomplete="off"></label>
  <button type="button" id="reset">清空筛选</button>
 </div>
 <noscript>离线检索需要启用 JavaScript。也可直接阅读<a href="../ISSUES.zh.md">逐项清单</a>。</noscript>
 <main>
  <aside aria-label="匹配条目">
   <div class="meta"><span id="hits" role="status"></span><span>按论文和编号排列</span></div>
   <div id="list"></div>
  </aside>
  <article id="item" tabindex="-1" aria-label="条目详情"></article>
 </main>
</div>
<script id="source" type="application/json">@JSON@</script>
<script>@CODE@</script>
</body></html>
"""

CODE=r"""
'use strict';
const $=id=>document.getElementById(id);
const db=JSON.parse($('source').textContent);
const list=$('list'),item=$('item');
const rows=db.rows;
const fold=s=>s.normalize('NFKC').trim().toLowerCase();
let selected='',visible=[];
function node(parent,tag,text,cls){
  const el=document.createElement(tag);
  if(text!==undefined)el.textContent=text;
  if(cls)el.className=cls;
  parent.append(el);
  return el;
}
function button(parent,title,action){
  const el=node(parent,'button',title);
  el.type='button';
  el.addEventListener('click',action);
  return el;
}
function link(parent,text,path){
  const a=node(parent,'a',text);
  a.href='../'+path;
  return a;
}
for(const [p,name]of Object.entries(db.papers))node($('study'),'option',name).value=p;
for(const label of db.types)node($('kind'),'option',label).value=label;
const errors=rows.filter(r=>r.category===db.types[0]).length;
$('overview').textContent=rows.length+' 项记录，其中 '+errors+' 项可定位到原程序错误。复现过程的核查和勘误单独归类。';
function inside(scope,n){
  if(!scope.includes('图'))return false;
  return [...scope.matchAll(/(\d+)(?:\s*[–—-]\s*(\d+))?/g)].some(m=>n>=Number(m[1])&&n<=Number(m[2]||m[1]));
}
function match(r,search){
  if($('study').value&&$('study').value!==r.paper)return false;
  if($('kind').value&&$('kind').value!==r.category)return false;
  const target=/(?:图|fig(?:ure)?\.?)\s*(\d+)(?!\d)/.exec(search);
  if(target&&!inside(r.scope,Number(target[1])))return false;
  const terms=(target?search.replace(target[0],' '):search).trim().split(/\s+/);
  return terms.every(t=>r.query.includes(t));
}
function show(r,move=false){
  item.replaceChildren();
  if(!r){
    node(item,'h2','没有匹配的条目');
    node(item,'p','清空筛选，或改用较短的关键词。','note');
    return;
  }
  selected=r.id;
  const index=visible.indexOf(r);
  for(const b of list.children)b.setAttribute('aria-current',String(b.dataset.key===selected));
  const header=node(item,'div',undefined,'tag');
  node(header,'span',r.category,r.category===db.types[0]?'badge error':'badge');
  node(header,'span',r.id+'   /   '+db.papers[r.paper]+'   /   '+r.scope);
  node(item,'h2',r.title);
  const about={
    '原程序错误':'能定位到具体代码分支。尚需原始运行记录才能确认它影响过哪些历史图。',
    '复现核查与勘误':'本项针对重建、移植或复评过程。它不归入原程序错误。',
    '参数或版本':'区分版本、单位、几何和输入口径后，再比较性能。',
    '算法与停止条件':'比较同一物理目标下的终点质量、可行性和计算预算。',
    '改进与扩展':'新增实验单独计入计算成本。请按列出的假设解释收益。',
    '解释限制':'这里说明现有证据能支持到哪一步。',
    '公式与推导':'相关推导注明模型假设，结论只在相应条件下使用。'
  };
  node(item,'p',about[r.category],'note');
  for(const [label,body]of [['发现',r.observation],['处理方法',r.action],['结果与限制',r.check]]){
    const block=node(item,'section',undefined,'block');
    node(block,'h3',label);node(block,'p',body);
  }
  const links=node(item,'div',undefined,'links');
  link(links,'查看依据 · '+r.evidence.split('/').pop(),r.evidence);
  node(links,'a','本条链接 ↗').href='#'+r.id;
  if(r.related_plot!=='none'){
    const box=node(item,'figure');
    node(box,'figcaption',r.plot_caption);
    node(box,'p','相关仿真用于理解模型和性能。分支差异及反例请查上方依据。','note');
    const a=link(box,undefined,r.related_plot);
    const img=node(a,'img');
    img.src='../'+r.related_plot;
    img.alt=db.papers[r.paper]+' · '+r.plot_caption;
    const values=node(box,'div',undefined,'links');
    link(values,'打开大图',r.related_plot);
    for(const v of r.related_tables.split(' '))link(values,'数值 · '+v.split('/').pop(),v);
  }
  const nav=node(item,'footer');
  button(nav,'上一项',()=>show(visible[index-1],true)).disabled=index===0;
  node(nav,'span',(index+1)+' / '+visible.length);
  button(nav,'下一项',()=>show(visible[index+1],true)).disabled=index+1===visible.length;
  if(move){
    item.focus({preventScroll:true});
    if(item.getBoundingClientRect().top<0||matchMedia('(max-width:860px)').matches)
      item.scrollIntoView({block:'start'});
  }
  const active=list.children[index];
  if(active){
    const box=list.getBoundingClientRect(),rect=active.getBoundingClientRect();
    if(rect.top<box.top||rect.bottom>box.bottom)list.scrollTop+=rect.top-box.top-5;
  }
}
function refresh(){
  visible=rows.filter(r=>match(r,fold($('find').value)));
  $('hits').textContent=visible.length+' / '+rows.length+' 项';
  list.replaceChildren();
  for(const r of visible){
    const b=button(list,undefined,()=>show(r,true));
    b.dataset.key=r.id;
    const sub=node(b,'small');
    node(sub,'span',r.id,'key');node(sub,'span',db.papers[r.paper]+' · '+r.category);
    node(b,'span',r.title);
  }
  show(visible.find(r=>r.id===selected)||visible[0]);
}
function reset(){
  for(const id of ['study','kind','find'])$(id).value='';
  selected='';
}
function jump(){
  const id=location.hash.slice(1);
  if(id&&id===selected&&visible.some(r=>r.id===id))return;
  reset();
  if(rows.some(r=>r.id===id))selected=id;
  if(Object.hasOwn(db.papers,id))$('study').value=id;
  refresh();
}
for(const r of rows)r.query=fold([db.papers[r.paper],...Object.values(r)].join(' '));
for(const id of ['study','kind','find'])$(id).addEventListener('input',refresh);
$('reset').addEventListener('click',()=>{reset();refresh()});
window.addEventListener('hashchange',jump);
jump();
"""


def digest(s):
    return b64encode(sha256(s.encode('utf8')).digest()).decode('ascii')


def page(rows,studies,categories):
    order=list(studies)
    data=dict(papers=studies,types=categories,
              rows=sorted(rows,key=lambda r:(order.index(r['paper']),int(r['id'].split('-')[-1]))))
    raw=json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    return (LAYOUT.replace('@STYLE_HASH@',digest(STYLES)).replace('@CODE_HASH@',digest(CODE))
            .replace('@STYLE@',STYLES).replace('@CODE@',CODE).replace('@JSON@',raw))
