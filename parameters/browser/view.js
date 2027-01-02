'use strict'
const $ = id => document.getElementById(id)
const db = JSON.parse($('source').textContent)
const node = (name, text) => {
    const x = document.createElement(name)
    x.textContent = String(text)
    return x
}
const lower = str => String(str).trim().toLowerCase()
const option = (select, value, text) => {
    const x = node('option', text)
    x.value = value
    select.appendChild(x)
}
const decode = (column, i) => {
    const values = column[0]
    return values.length === 1 ? values[0] : values[column[1] ? column[1][i] : i]
}
function unpack(paper) {
    const lines = Array.from({length:paper.n}, (_,i) => {
        const record = Object.fromEntries(Object.entries(paper.columns).map(([k,c]) => [k,decode(c,i)]))
        const terms = Object.entries(record).filter(([k,v])=>v!=='').map(([k,v])=>k+'='+v)
        return {i, record, text:lower(terms.join(' '))}
    })
    return lines
}
function matches(record, text, tokens) {
    return tokens.every(t => {
        const p = t.indexOf('=')
        if (p < 0) return text.includes(t)
        const field = Object.keys(record).find(k => lower(k) === t.slice(0,p))
        return field !== undefined && lower(record[field]) === t.slice(p+1)
    })
}
let active, group, rows, subset, selected, pinned, buttons = {}
const desc = k => db.labels[k] || k
const page = () => group.figures[$('figure').value]
const short = (txt,n) => txt.length>n ? txt.slice(0,n-1)+'…' : txt
const where = r => '图 '+r.record.figure+'，CSV 第 '+(r.i+2)+' 行'
function selectedName(line) {
    const r = line.record
    const fields = group.show.filter(k => r[k] !== '').map(k => r[k])
    return (line.i+2)+' · '+short(fields.join(' / '),92)
}
function menu() {
    for (const [name,info] of Object.entries(db.papers)) {
        const button = node('button', info.title)
        button.onclick = () => change(name, info.start)
        $('papers').appendChild(button)
        buttons[name]=button
    }
    $('version').textContent = 'GitHub ↗ '+db.revision.slice(0,9)
    $('version').href = db.base+'tree/'+db.revision
}
function points() {
    return rows.filter(line => line.record.figure === $('figure').value)
}
function fieldChoices() {
    $('field').replaceChildren()
    const visible = points()
    for (const key of group.filter) {
        const vals = new Set(visible.map(r => r.record[key]))
        if (vals.size>1 && vals.size<=120) option($('field'),key,desc(key)+' · '+key)
    }
    if (!$('field').children.length) option($('field'),'figure','图号')
    $('field').selectedIndex=0
    values()
}
function values(){
    const s=$('value')
    s.replaceChildren()
    option(s,'','全部取值')
    const list=[...new Set(points().map(r=>r.record[$('field').value]))]
    for(const v of list) option(s,'@'+v,short(v||'空字段',56))
    s.value=''
    filter()
}
function filter(){
    const level = $('value').value
    const query = lower($('query').value).split(/\s+/).filter(Boolean)
    const key = $('field').value
    subset = points().filter(r=>(!level || r.record[key]===level.slice(1)) && matches(r.record,r.text,query))
    const menu=$('row')
    menu.replaceChildren()
    for(const line of subset) option(menu,line.i,selectedName(line))
    if(!subset.length) option(menu,'','没有符合条件的行')
    menu.selectedIndex=0
    draw()
}
function draw(){
    const pos = $('row').selectedIndex
    selected = subset[pos]
    const pair = Boolean(pinned)
    $('row').disabled=!selected
    $('empty').hidden=Boolean(selected)
    $('grid').hidden=!selected
    $('count').textContent=selected ? (pos+1)+' / '+subset.length+' 行' : '0 行'
    $('prev').disabled=pos<=0
    $('next').disabled=pos>=subset.length-1
    $('pin').textContent=pair?'用当前行替换':'固定这行作对照'
    $('pin').disabled=!selected || pinned===selected
    $('drop').hidden=$('compare').hidden=$('fixed').hidden=!pair
    $('fixed').textContent=pair?'对照 · '+(pinned.i+2):''
    $('export').disabled=!selected
    $('properties').replaceChildren()
    $('position').textContent=(selected?where(selected):'')+(pair?'　固定 '+where(pinned):'')
    if(!selected) return
    $('present').textContent='当前 · '+(selected.i+2)
    let different=0
    const order = [...new Set(['figure', ...group.show, ...Object.keys(selected.record)])]
    for (const key of order) {
        if (key==='paper') continue
        const a=selected.record[key]
        const b=pair?pinned.record[key]:''
        if (a==='' && b==='') continue
        const delta=pair && a!==b
        if(delta) different++
        if(pair && !delta && $('only').checked) continue
        const tr=document.createElement('tr')
        if(delta) tr.className='diff'
        const label=node('th',desc(key))
        label.scope='row'
        if(desc(key)!==key) label.appendChild(node('span',key))
        tr.appendChild(label)
        tr.appendChild(node('td',a||'—'))
        if(pair) tr.appendChild(node('td',b||'—'))
        $('properties').appendChild(tr)
    }
    if(pair) $('position').textContent+='　'+different+' 项不同'
}
function picture(){
    $('query').value=''
    const info=page()
    $('focus').textContent=group.title+'　图 '+$('figure').value
    $('topic').textContent=info.label
    $('scope').textContent=group.scope
    const im=$('visual')
    im.alt=group.title+' · '+info.label
    im.hidden=false
    $('large').disabled=false
    $('missing').hidden=true
    im.src=info.image
    const root=db.base+'blob/'+db.revision+'/'
    $('params').href=root+'parameters/'+active+'/README.md#图-'+$('figure').value
    $('sheet').href=root+'replay/'+info.table
    $('allrows').href=root+'parameters/'+active+'/settings.csv'
    $('hint').textContent='在本图的 '+points().length+' 行中查找，空格分隔多个条件。'+
        ($('figure').value===String(group.start)?'可试 '+group.demo:'例如 figure='+$('figure').value)
    fieldChoices()
}
function change(key,fig){
    active=key
    group=db.papers[key]
    rows=unpack(group)
    pinned=null
    $('only').checked=false
    for(const [name,b] of Object.entries(buttons)) b.setAttribute('aria-pressed',String(name===key))
    const select=$('figure')
    select.replaceChildren()
    for(const [n,obj] of Object.entries(group.figures)) option(select,n,'图 '+n+' · '+obj.label)
    select.value=String(fig)
    picture()
}
function navigate(){
    const tokens=location.hash.replace(/^#/,'').split('/')
    const good=Object.hasOwn(db.papers,tokens[0])
    const name=good?tokens[0]:'coop'
    const paper=db.papers[name]
    const fig=good&&Object.hasOwn(paper.figures,tokens[1])?tokens[1]:paper.start
    change(name,fig)
    if(tokens.length===3 && good && /^\d+$/.test(tokens[2])){
        const pos=subset.findIndex(line=>line.i+2===Number(tokens[2]))
        if(pos>=0){$('row').selectedIndex=pos;draw()}
    }
}
function download(){
    if(!subset.length) return
    const obj={publication:db.revision,paper:active,figure:$('figure').value,
               settings:subset.map(({i,record})=>({csv_line:i+2,parameters:record}))}
    const payload=new Blob([JSON.stringify(obj,null,2)+'\n'],{type:'application/json;charset=utf-8'})
    const file=URL.createObjectURL(payload)
    const a=node('a','JSON')
    a.href=file
    a.download=active+'-fig-'+$('figure').value+'.json'
    document.body.appendChild(a)
    a.click()
    a.remove()
    setTimeout(()=>URL.revokeObjectURL(file),1000)
}
$('figure').onchange=picture
$('field').onchange=values
$('value').onchange=filter
$('query').oninput=filter
$('row').onchange=draw
$('prev').onclick=()=>{if($('row').selectedIndex>0){$('row').selectedIndex--;draw()}}
$('next').onclick=()=>{if($('row').selectedIndex<subset.length-1){$('row').selectedIndex++;draw()}}
$('pin').onclick=()=>{if(selected){pinned=selected;draw()}}
$('drop').onclick=()=>{pinned=null;$('only').checked=false;draw()}
$('only').onchange=draw
$('reset').onclick=()=>{$('query').value='';fieldChoices()}
$('large').onclick=()=>{
    $('zoomTitle').textContent=$('focus').textContent+' · '+page().label
    $('big').src=page().image
    $('big').alt=$('visual').alt
    $('zoom').showModal()
}
$('close').onclick=()=>$('zoom').close()
$('visual').onerror=()=>{$('visual').hidden=true;$('missing').hidden=false;$('large').disabled=true}
$('export').onclick=download
window.addEventListener('hashchange',navigate)
menu()
navigate()
