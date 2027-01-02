"""Build a searchable local view from the verified rows. No server or network."""
from base64 import b64encode
from hashlib import sha256
import json
from pathlib import PurePosixPath
from scope import PAPERS,COLUMNS,need


def render_view(records,display):
    need(len(records)==154 and len(display)==len(PAPERS),'index')
    for r in records:
        for p in r['evidence']:
            f=PurePosixPath(p)
            need(p==f.as_posix() and not f.is_absolute() and '..'not in f.parts and
                 all(c.isascii() and (c.isalnum() or c in '_-/.' )for c in p),'evidence path')
    from gallery import SETS,CN,links
    from labels import MA,COMM
    primary={}
    for item in records:
        if item['kind']!='figure':continue
        p,n=item['paper'],item['number']
        f,zh,_,_,tip=SETS[p]
        img,tab,*_=links(p,n)
        path=f'origins/{f}/'
        need(all(path+x in item['evidence'] for x in (img,tab)),'new chart and table')
        primary[item['id']]=dict(image=path+img,table=path+tab,note=tip,paper=zh,
            title=CN[p][n-(7 if p==COMM else 3 if p==MA else 2)])
    need(len(primary)==150,'primary figure coverage in both records')
    value=dict(names=dict(zip(PAPERS,display,strict=True)),fields=COLUMNS,rows=records,primary=primary)
    data=json.dumps(value,ensure_ascii=False,allow_nan=False,separators=(',',':')).replace('<',r'\u003c')
    digest=b64encode(sha256(CODE.encode()).digest()).decode()
    return PAGE.replace('@HASH@',digest).replace('@STYLE@',STYLE).replace('@CODE@',CODE).replace('@DATA@',data)


PAGE="""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'sha256-@HASH@'; style-src 'unsafe-inline'; img-src 'self' file:; base-uri 'none'; form-action 'none'">
<title>Wireless research · Figure evidence</title>
<style>@STYLE@</style>
</head>
<body>
<header>
<div class="heading">
<div><div class="eyebrow">WIRELESS RESEARCH &nbsp; / &nbsp; 逐图核验</div>
<h1>Figure evidence</h1></div>
<nav aria-label="Data"><a href="GALLERY.md">Gallery</a><a href="RECOMPUTED.zh.md">复算记录</a><a href="changes.html">问题清单</a><a href="../CORRECTIONS.zh.md">修正说明</a><a href="README.md">Guide</a><a href="ledger.csv">CSV</a><a href="ledger.json">JSON</a></nav>
</div>
<p>6 papers &nbsp; · &nbsp; 75 figures &nbsp; · &nbsp; 2 tables &nbsp; · &nbsp; 154 language records</p>
</header>
<main>
<section id="filter" aria-label="Filters">
<label>Paper · 论文<select id="paper"><option value="">All papers</option></select></label>
<label>Evidence · 核验项<select id="stage"><option value="">Any test</option></select></label>
<label>Result · 判定<select id="state"><option value="">Any result</option></select></label>
<label>Search · 检索<input id="text" type="search" placeholder="Figure 10, case 13, MRT…" autocomplete="off"></label>
<button type="button" id="clear">Reset</button>
</section>
<p class="tip">Filters keep an item if either language matches. Choose a test alone to hide inapplicable items. Both records stay visible for comparison. Counts include failed runs.
<span lang="zh">任一语言符合筛选条件即显示。数量包括失败记录，不能当作通过率。</span></p>
<div class="layout">
<aside><div class="aside-head"><strong id="total" aria-live="polite"></strong><a href="#detail">Details ↓</a></div>
<div id="list" aria-label="Figures and tables"></div></aside>
<article id="detail" tabindex="-1" aria-label="Selected item"></article>
</div>
<noscript>Open <a href="README.md">the full table</a> to browse without JavaScript.</noscript>
</main>
<script type="application/json" id="source">@DATA@</script>
<script>@CODE@</script>
</body>
</html>
"""


STYLE="""
:root{color-scheme:light;--ink:#132f40;--muted:#47606e;--line:#d5e1e7;--accent:#00695d}
*{box-sizing:border-box}
body{font:15px/1.52 system-ui,-apple-system,"Segoe UI","Microsoft YaHei",sans-serif;background:#f4f7f8;color:var(--ink);margin:0}
header,main{max-width:1450px;padding:0 clamp(16px,3.4vw,58px);margin:0 auto}
header{padding-top:28px;padding-bottom:20px}
.heading,.aside-head{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
.eyebrow{font-weight:700;font-size:12px;color:var(--accent);letter-spacing:.09em}
a{color:#005976;text-decoration-thickness:1px;text-underline-offset:3px;overflow-wrap:anywhere}
nav{display:flex;gap:20px;font-weight:600}
h1,h2,h3,p{margin:0}
h1{font-size:clamp(28px,3.2vw,40px);letter-spacing:-.028em;line-height:1.3;margin:3px 0}
h2{font-size:clamp(22px,2.2vw,30px);line-height:1.23;margin:8px 0 13px;letter-spacing:-.02em}
h3{font-size:17px;margin-bottom:7px}
header p,.tip,.kind,.unit{color:var(--muted)}
#filter{display:grid;grid-template-columns:1.2fr 1fr 1fr 1.25fr auto;gap:12px;align-items:end}
label{font-size:13px;font-weight:600;min-width:0}
select,input,button{color:var(--ink);font:inherit;cursor:pointer;border:1px solid #adbfc9;background:white;border-radius:6px}
select,input,#clear{display:block;width:100%;height:42px;margin-top:5px;padding:0 10px;font-size:15px;font-weight:400}
input{cursor:text}
#clear{color:#fff;background:var(--accent);font-weight:600;padding:0 19px;border:none}
:focus-visible{outline:3px solid #338fc1;outline-offset:2px}
button:hover,select:hover{background:#ebf3f4}
#clear:hover{background:#075145}
.tip{font-size:13px;margin:15px 0 21px}
.tip span{display:inline-block}
.layout{display:grid;grid-template-columns:minmax(268px,30%) minmax(0,1fr);gap:20px;align-items:start;margin-bottom:40px}
aside,article{background:white;border:1px solid var(--line);border-radius:10px}
aside{overflow:hidden;position:sticky;top:16px}
.aside-head{padding:13px 16px;border-bottom:1px solid var(--line)}
.aside-head a{font-size:13px}
#list{max-height:calc(100vh - 111px);overflow:auto;padding:6px}
#list button{background:white;text-align:left;width:100%;display:block;padding:11px;border:1px solid transparent;border-radius:6px}
#list button:hover{background:#f1f6f9}
#list button[aria-current=true]{background:#e8f5f1;border-color:#83b5aa;box-shadow:inset 3px 0 0 var(--accent)}
#list small{display:block;font-size:12px;font-weight:650;margin-bottom:3px;color:#486475}
#list button[aria-current=true] small{color:var(--accent)}
article{padding:clamp(14px,2.3vw,33px);scroll-margin:12px;min-width:0;overflow-wrap:anywhere}
article:focus{outline:none}
table{width:100%;border-collapse:collapse;table-layout:fixed;margin:6px 0 20px}
th,td{border-bottom:1px solid var(--line);padding:9px 8px;text-align:left;vertical-align:top}
th{font-size:14px;font-weight:600}
thead th{background:#f0f5f8;font-size:15px}
th:first-child{width:28%}
td strong{font-variant-numeric:tabular-nums;display:block;font-size:17px}
.kind,.unit{font-size:13px}
.badge{display:inline-block;padding:2px 9px;border-radius:4px;background:#edf1f4;color:#394e59;font-size:13px;font-weight:600}
.checked{color:#005e4e;background:#dff3eb}
.partial,.conditional{color:#76490c;background:#fff1d6}
.difference{color:#922d23;background:#fde9e6}
.unverified{color:#574884;background:#f0edfe}
article section{margin-top:21px}
article p+p{margin-top:9px}
article p b{margin-right:8px;font-size:14px}
ul{padding-left:19px;margin-bottom:3px}
li{margin:5px 0}
li a{font-size:14px}
.emph{font-weight:650;color:var(--accent);font-size:16px}
.caution{font-size:14px;color:var(--muted);line-height:1.65;margin-bottom:15px}
.dataLink{display:inline-block;margin:.2em 0 1.7em;padding:10px 16px;background:#eef8f6;border:1px solid #a7d7cc;border-radius:5px;text-decoration:none;font-weight:600}
.dataLink:hover{background:#d5eee9}
details.preview{margin:.7em 0;border:1px solid #d8e6e8;border-radius:7px;background:white;overflow:hidden}
.preview summary{padding:11px 14px;cursor:pointer;background:#eef5f6;color:#134557;font-weight:600;line-height:1.5;overflow-wrap:anywhere}
.preview a{display:block;text-align:center;padding:6px 6px 10px;font-size:13px;text-decoration:none}
.preview a img{display:block;width:100%;height:auto;margin-bottom:4px;cursor:zoom-in}
.preview summary:focus-visible,.preview a:focus-visible{outline:3px solid #975f00;outline-offset:-3px}
@media(max-width:940px){#filter{grid-template-columns:repeat(2,minmax(0,1fr))}#clear{width:auto;grid-column:span 2;margin:0}.layout{grid-template-columns:minmax(0,1fr)}aside{position:static}#list{max-height:225px}}
@media(max-width:530px){th,td{padding:8px 3px;overflow-wrap:anywhere}.badge{padding:2px 4px;font-size:12px}td strong{font-size:14px}h1{font-size:28px}#filter{gap:9px}input,select{font-size:14px}body{font-size:14px}}
@media print{aside,#filter,nav,.tip{display:none}.layout{display:block}article{border:0}body{background:white}}
"""

CODE=r"""
'use strict';
const byId=id=>document.getElementById(id);
const db=JSON.parse(byId('source').textContent);
const tags={model:'Model',numerics:'Numerics',physical:'Feasibility',stopping:'Termination',cross_language:'Python vs MATLAB',reference:'Reference'};
const states={checked:'Checked',difference:'Difference',partial:'Partial',conditional:'Conditional',unverified:'Unverified','not applicable':'Not applicable'};
const pairs=[];
const label=r=>r.kind==='figure'?'Figure '+r.number:'Table I';
for(let j=0;j<db.rows.length;j+=2){
  const pair=db.rows.slice(j,j+2);
  if(pair[0].paper!==pair[1].paper||pair[0].number!==pair[1].number||pair[0].language!=='python'||pair[1].language!=='matlab')throw Error('Inconsistent ledger');
  pairs.push(pair);
}
function element(parent,name,text,cls){
  const n=document.createElement(name);
  if(text!==undefined)n.textContent=text;
  if(cls)n.className=cls;
  parent.append(n);return n;
}
for(const [key,options] of [['paper',db.names],['stage',tags],['state',states]]){
  for(const [value,title] of Object.entries(options))element(byId(key),'option',title).value=value;
}
let selected='';
function matches(pair,paper,stage,state,query){
  if(paper&&pair[0].paper!==paper)return false;
  const fields=stage?[stage]:db.fields;
  if(stage&&!state&&!pair.some(r=>r[stage]!=='not applicable'))return false;
  const target=/(?:^|\s)(?:fig(?:ure)?\.?|图)\s*0*(\d+)(?=\s|$)/i.exec(query);
  if(target&&(pair[0].kind!=='figure'||pair[0].number!==Number(target[1])))return false;
  const words=(target?query.replace(target[0],' '):query).trim().toLowerCase().split(/\s+/);
  return pair.some(r=>{
    const main=db.primary[r.id]||{};
    const passage=[main.title,main.paper,main.note,db.names[r.paper],r.paper,label(r),r.title,r.language,r.finding,r.remaining,r.evidence_type,r.unit,...r.evidence].join(' ').toLowerCase();
    return (!state||fields.some(k=>r[k]===state))&&words.every(word=>passage.includes(word));
  });
}
function count(v){return v===null?'?':v.toLocaleString('en-US')}
function inspect(pair){
  const panel=byId('detail');
  panel.replaceChildren();
  if(!pair){element(panel,'h2','No matching item');element(panel,'p','Select another test or clear the filters.');return}
  const r=pair[0];
  selected=r.id;
  for(const button of byId('list').children)button.setAttribute('aria-current',String(button.dataset.key===selected));
  element(panel,'div',db.names[r.paper]+'   /   '+label(r),'eyebrow');
  element(panel,'h2',r.title);
  const links=[...new Set(pair.flatMap(row=>row.evidence))];
  const pictures=links.filter(p=>p.endsWith('.svg'));
  const revised=pictures.filter(p=>p.startsWith('origins/'));
  const primary=db.primary[r.id];
  const order=[...revised,...pictures.filter(p=>!revised.includes(p))];
  if(primary){
    const i=order.indexOf(primary.image);
    if(i<0)throw Error('Missing numerical chart');
    order.splice(i,1);order.unshift(primary.image);
    element(panel,'p',primary.paper+'    /    '+primary.title,'emph');
    element(panel,'p',primary.note,'caution');
  }
  for(const [i,path] of order.entries()){
    const card=element(panel,'details',undefined,'preview');
    const main=primary&&path===primary.image;
    const version=main?'Recomputed figure  ·  本次重算':path.startsWith('origins/')?'Additional evidence  ·  补充对照':'Earlier reconstruction  ·  早期重建';
    const name=path.split('/').pop().slice(0,-4).replaceAll('-',' ');
    element(card,'summary',version+'   /   '+name);
    const a=element(card,'a');
    a.href='../'+path;
    const pic=element(a,'img');
    pic.loading='lazy';pic.alt=r.title+' · '+name;
    pic.src='../'+path;
    a.append('View chart at full size  ·  查看大图');
    card.open=i===0;
  }
  if(primary){
    const direct=element(panel,'a','Open the numerical table    /    对应数表  ·  '+primary.table.split('/').pop(),'dataLink');
    direct.href='../'+primary.table;
    element(panel,'h3','Evidence across studies    /    分项核查');
    element(panel,'p','Counts refer to the studies named below. Some use an earlier model or a different solver budget.  下表沿用各项核查原有的样本量，可能与重算图的样本量不同。','caution');
  }
  const tab=element(panel,'table');
  const head=element(element(tab,'thead'),'tr');
  for(const title of ['Evidence','Python','MATLAB'])element(head,'th',title).scope='col';
  const body=element(tab,'tbody');
  const group=element(body,'tr');
  const title=element(group,'th','Records');title.scope='row';
  element(title,'div',r.unit,'unit');
  for(const lane of pair){
    const td=element(group,'td');
    element(td,'strong',count(lane.observed)+(lane.target===null?'':' / '+count(lane.target)));
    element(td,'div',lane.evidence_type,'kind');
  }
  for(const k of db.fields){
    const row=element(body,'tr');
    element(row,'th',tags[k]).scope='row';
    for(const lane of pair)element(element(row,'td'),'span',states[lane[k]],'badge '+lane[k].replaceAll(' ','-'));
  }
  for(const [field,name]of [['finding','Findings'],['remaining','Remaining work']]){
    const block=element(panel,'section');element(block,'h3',name);
    if(pair[0][field]===pair[1][field])element(block,'p',pair[0][field]);
    else for(const lane of pair){
      const p=element(block,'p');element(p,'b',lane.language==='python'?'Python':'MATLAB');p.append(lane[field]);
    }
  }
  const sources=element(panel,'section');
  element(sources,'h3','Local evidence');
  const files=element(sources,'ul');
  for(const path of links){
    if(pictures.includes(path)||(primary&&path===primary.table))continue;
    const a=element(element(files,'li'),'a',path.replace(/^strict\/validation\//,''));
    a.href='../'+path;
  }
}
function refresh(){
  const found=pairs.filter(pair=>matches(pair,...['paper','stage','state','text'].map(k=>byId(k).value)));
  const list=byId('list');list.replaceChildren();
  byId('total').textContent=found.length+' of '+pairs.length+' items';
  for(const pair of found){
    const r=pair[0],item=element(list,'button');
    item.type='button';item.dataset.key=r.id;
    element(item,'small',db.names[r.paper]+'   ·   '+label(r));item.append(r.title);
    item.addEventListener('click',()=>{
      inspect(pair);
      if(matchMedia('(max-width:940px)').matches)byId('detail').focus();
      else if(byId('detail').getBoundingClientRect().top<0)byId('detail').scrollIntoView({block:'start'});
    });
  }
  inspect(found.find(p=>p[0].id===selected)||found[0]);
  const active=list.querySelector('[aria-current=true]');
  if(active)list.scrollTop=Math.max(0,active.offsetTop-list.offsetTop-36);
}
for(const k of ['paper','stage','state','text'])byId(k).addEventListener('input',refresh);
byId('clear').addEventListener('click',()=>{
  for(const k of ['paper','stage','state','text'])byId(k).value='';
  selected='';refresh();
});
refresh();
"""

