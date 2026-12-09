'use strict';

const $ = selector => document.querySelector(selector);
const all = selector => Array.from(document.querySelectorAll(selector));
const number = new Intl.NumberFormat('ru', { maximumFractionDigits: 4 });
const seconds = value => value == null ? '—' : number.format(value);
const pageSize = 15;
let rows = [];
let page = 0;
let expanded = '';
let sortKey = '';
let direction = 1;

for (const button of all('[data-form]')) {
  button.onclick = () => {
    const sparse = button.dataset.form === 'H_sparse';
    $('.matrix img').src = 'assets/' + button.dataset.form + '.svg';
    $('.matrix img').alt = sparse ? 'Разреженная матрица из 15 циклических блоков' :
      'Проверочная матрица полного ранга, использованная в поиске';
    $('#shape').textContent = sparse ? '93 × 155' : '91 × 155';
    for (const other of all('[data-form]'))
      other.setAttribute('aria-pressed', String(other === button));
  };
}

const notes={
  m4riRW:'dist_m4ri 0.17.5, 10 000 испытаний',
  QDistRndMW:'codeDistance, 10 000 испытаний',
  QDistEvol:'codeDistance, 10 000 испытаний',
  'BP-OSD':'codeDistance, 10 000 испытаний',
  'BP-100':'Отдельная серия, 100 испытаний',
  GEStim:'codeDistance, Stim',CCStim:'codeDistance, Stim',UEStim:'codeDistance, Stim',
  Gurobi:'Та же модель MIP, лимит 5 с','MIP-SCIP':'SCIP, лимит 5 с',
  CLISAT:'CASHWMaxSAT-CorePlus, лимит 5 с',m4riCC:'dist_m4ri, лимит 5 с',
  Magma:'Только данные авторов','GUAVA-paper':'Версия 3.12, команда не указана',GUAVA:'GAP 4.16.1, GUAVA 3.23', 'GUAVA-MW':'GUAVA 3.23, программа на C',
  BZ5:'Algorithm 994, вариант 5, s = 3','BZ-vector':'SSE с исправлениями, Rosetta'
};
const extra={
 m4riCC:'Для каждого завершённого расчёта при отдельной проверке совпали нижняя и верхняя границы. Они сохранены в cc_bounds.json.',
 'BZ-vector':'В исходной SSE-сборке mat016 дал 1 вместо 15. Этот прогон исключён целиком. В повторе исправлены подсчёт веса, выбор ненулевого минимума и чтение следующих блоков SSE. Исправленная сборка совпала с полным перебором на 30 тестах и вернула 15 на mat016. Патч fix_sse.py включён в архив.',
 Gurobi:'Локальная реализация модели с лицензией Gurobi.',
 CLISAT:'Сборка без SCIP и MaxPre.',
 'GUAVA-MW':'Отдельный запуск программы minimum-weight из GUAVA. В статье указана версия пакета, поэтому опубликованное время приводим один раз в строке GUAVA · статья.',
 GUAVA:'В статье указана версия пакета. Точка входа не установлена. Лимит 5 с, на CALGO 30 с, на mat014 до 600 с. У Hernando использована GUAVA 3.12.',
 BZ5:'Скалярный код, один поток. Лимит указан по каждой матрице.',
 'BP-100':'В статье использован другой бюджет. Для сравнения откройте BP-OSD с 10 000 испытаний.',
 'BP-OSD':'Счётчик декодера учитывает вес кандидатов до отдельной проверки синдрома.'
};
const title=m=>({'GUAVA-paper':'GUAVA · статья',GUAVA:'GUAVA · MinimumDistance','GUAVA-MW':'GUAVA · minimum-weight','BP-100':'BP-OSD · 100','BP-OSD':'BP-OSD · 10 000',BZ5:'BZ · скалярный','BZ-vector':'BZ · векторный'}[m]||m);
const exact=m=>['Gurobi','MIP-SCIP','CLISAT','m4riCC','Magma','GUAVA-paper','GUAVA','GUAVA-MW','BZ5','BZ-vector'].includes(m);
const fraction=(a,test)=>a.length?a.filter(test).length+' / '+a.length:'—';
const cell=(tr,v)=>{const td=tr.insertCell();td.textContent=v;return td};
function scores(group){
 for(const b of all('[data-set]')) b.setAttribute('aria-pressed',String(group===b.dataset.set));
 $('#subset').textContent={
 CodeTables:'Для эвристик взят 121 код. Для точных методов взяты 93 кода длины до 100, как в таблице 4 Webster.',
 LDPC:'У 9 кодов известен минимум. Для остальных 10 ориентиром служит опубликованная верхняя граница.',
 Hernando:'У всех 10 кодов известен минимум. В статье сравнивалось время точного вычисления. Дополнительные запуски других методов доступны в каталоге.'
 }[group];
 const pair=rows.filter(r=>r.group===group && ['QDistRndMW','QDistEvol'].every(m=>r.paper[m] && r.local[m]));
 const rate=(key,m)=>{
  const total=pair.reduce((n,r)=>n+r[key][m].trials,0);
  const hits=pair.reduce((n,r)=>n+(r[key][m].weight===r.reference?r[key][m].at_returned_weight:0),0);
  return (100*hits/total).toLocaleString('ru',{maximumFractionDigits:2})+' %';
 };
 $('#frequency').textContent=pair.length?'Как часто встречался целевой вес за весь поиск? Число общих кодов — '+pair.length+'. Доля по счётчику QDistRndMW составила '+rate('paper','QDistRndMW')+' в статье и '+rate('local','QDistRndMW')+' при повторе. Для QDistEvol получилось '+rate('paper','QDistEvol')+' и '+rate('local','QDistEvol')+' соответственно. Это доли по всем итерациям. Итерации одного поиска могут зависеть друг от друга.':'';
 const body=$('.scores tbody');body.replaceChildren();
 for(const m of group==='Hernando'?['Magma','GUAVA-paper','GUAVA','GUAVA-MW','BZ5','BZ-vector']:Object.keys(notes).filter(m=>!['GUAVA-paper','GUAVA','GUAVA-MW','BZ5','BZ-vector'].includes(m))){
  const a=rows.filter(r=>r.group===group && !(group==='CodeTables'&&exact(m)&&r.n>100));
  const pub=a.filter(r=>r.paper[m]), local=a.filter(r=>r.local[m]);
  const hit=key=>r=>r[key][m].weight!=null && r[key][m].weight<=r.reference;
  const tr=body.insertRow(),b=document.createElement('button');
  b.textContent=title(m);tr.insertCell().append(b);
  b.onclick=()=>{$('#method').value=m;reset(group==='CodeTables'&&exact(m)?'short':group);$('#catalog').scrollIntoView();$('#method').focus({preventScroll:true})};
  const paper=cell(tr,fraction(pub,hit('paper')));
  const repeat=cell(tr,fraction(local,hit('local')));
  const small=(td,t)=>{const el=document.createElement('small');el.textContent=t;td.append(el)};
  if(local.length && local.length<a.length){
   small(repeat,'Обработано '+local.length+' из '+a.length);
   if(pub.length)small(paper,'На тех же кодах '+fraction(local.filter(r=>r.paper[m]),hit('paper')));
  }
  cell(tr,exact(m)?(pub.length?pub.filter(r=>r.paper[m].completed).length:'—')+' → '+(local.length?local.filter(r=>r.local[m].status==='completed').length:'—'):'—');
  cell(tr,notes[m]);
  Array.from(tr.cells).forEach((td,i)=>td.dataset.label=['','Статья','Повтор','Доказано (статья → повтор)','Условия'][i]);
 }
}
function variants(){
 const a=rows.find(r=>r.id==='BZ_14');
 ['Базовый','Оптимизированный','Стек','Сохранение сумм','Развёртка цикла'].forEach((name,i)=>{
  const x=a.local['Table1'+(i+1)],p=a.paper['Table1'+(i+1)],tr=$('#variants tbody').insertRow();
  for(const v of [name,seconds(p.seconds),seconds(p.marbore_seconds),seconds(x?.seconds),x?.status==='completed'?'d = '+x.weight:x?'Лимит':'—'])cell(tr,v);
 });
}
function prepare(r){
 const m=$('#method').value,p=r.paper[m],x=r.local[m],weight=x?.weight;
 const name=r.id.startsWith('BZ_')?'mat'+r.id.slice(3).padStart(3,'0'):r.id;
 const status=!x?'absent':weight==null?'empty':r.reference==null?'unknown':weight>r.reference?'miss':r.exact?'hit':'bound';
 return {...r,p,x,name,status,weight,published:p?.weight,seconds:x?.seconds,paperTime:p?.seconds,
 label:r.reference==null?'—':(r.exact?'':'≤ ')+r.reference,
 search:[name,r.id,r.n,name==='PK_31'?'tanner таннер':''].join(' ').toLowerCase()};
}
function matches(r) {
  const set = $('#set').value;
  const status = $('#status').value;
  return (!set || (set === 'short' ? r.group==='CodeTables' && r.n<=100 : set === 'papers' ? r.group !== 'Legacy' : r.group === set))
    && (!status || status === r.status)
    && r.search.includes($('#query').value.trim().toLowerCase());
}

function compare(a,b) {
  if (!sortKey) return 0;
  if (sortKey === 'id') return direction * a.name.localeCompare(b.name, 'en', {numeric:true});
  if (a[sortKey] == null || b[sortKey] == null)
    return Number(a[sortKey] == null) - Number(b[sortKey] == null);
  return direction * (a[sortKey] - b[sortKey]);
}

function details(r){
 const tr=document.createElement('tr');tr.className='detail';
 const td=tr.insertCell();td.colSpan=8;
 const line=t=>{const p=document.createElement('p');p.textContent=t;td.append(p)};
 line(r.group+' · ['+r.n+', '+r.k+'] · H/'+r.id+'.txt');
 for(const [label,x] of [['Статья',r.p],['Повтор',r.x]]){
  if(!x){line(label+' — нет данных.');continue}
  const state={timeout:'истёк лимит',completed:'минимум вычислен',word:'найдено слово',no_word:'слово не найдено'}[x.status] ||
   (x.completed===true?'минимум вычислен':x.completed===false?'без доказательства минимума':'');
  line([label,x.weight?'вес '+x.weight:'без веса',state,seconds(x.seconds)+' с',x.limit?'лимит '+x.limit+' с':'',x.six_seconds?'на шести ядрах '+seconds(x.six_seconds)+' с':''].filter(Boolean).join(' · '));
  if(x.trials)line('Число кандидатов возвращённого веса по счётчику метода — '+x.at_returned_weight+' из '+x.trials+' ('+seconds(100*x.at_returned_weight/x.trials)+' %).');
 }
 if(r.x?.support)line('Синдром проверен и равен нулю. Позиции единиц с нумерацией от 1 — '+r.x.support.join(', ')+'.');
 else if(r.x?.weight)line('Решатель вернул расстояние. Само слово не сохранено.');
 const a=document.createElement('a');a.href='files/benchmarks.zip';a.textContent='Матрицы и проверка · ZIP';td.append(a);
 return tr;
}
function render() {
  const m=$('#method').value;
  $('#methodNote').textContent=notes[m]+'. '+(extra[m]||'');
  $('#caption').textContent=title(m)+' · статья и повтор';
  const filtered = rows.map(prepare).filter(matches).sort(compare);
  const pages = Math.ceil(filtered.length / pageSize);
  page = Math.max(0, Math.min(page, pages - 1));
  $('#count').textContent = 'Матриц в выборке — ' + filtered.length + ' из ' + rows.length;
  $('#page').textContent = pages ? (page + 1) + ' / ' + pages : 'Нет совпадений';
  $('#prev').disabled = page === 0;
  $('#next').disabled = page + 1 >= pages;
  for (const b of all('[data-sort]'))
    b.parentNode.setAttribute('aria-sort', b.dataset.sort === sortKey ?
      (direction === 1 ? 'ascending' : 'descending') : 'none');
  const body = $('#runs tbody');
  body.replaceChildren();
  for (const r of filtered.slice(page*pageSize,(page+1)*pageSize)) {
    const tr = body.insertRow();
    tr.className = r.status;
    tr.id = r.name;
    const toggle = document.createElement('button');
    toggle.textContent = r.name;
    toggle.setAttribute('aria-expanded', String(expanded === r.id));
    tr.insertCell().append(toggle);
    for (const value of [r.n,r.k,r.label,r.published ?? "—",r.weight ?? "—",seconds(r.paperTime),seconds(r.seconds)])
      tr.insertCell().textContent = value;
    if (expanded === r.id) body.append(details(r));
    tr.onclick = () => {
      expanded = expanded === r.id ? '' : r.id;
      render();
      document.getElementById(r.name).querySelector('button').focus({preventScroll:true});
    };
  }
}

function reset(set='') {
  $('#set').value = set;
  $('#status').value = $('#query').value = expanded = sortKey = '';
  page = 0;
  render();
}
function showException() {
  $('#method').value='m4riRW'; reset('Hernando');
  expanded = 'BZ_23';
  render();
  document.getElementById('mat023')?.scrollIntoView({block:'center'});
}
$('#exception').onclick = () => setTimeout(showException,0);
window.addEventListener('hashchange', () => {
  if (location.hash === '#mat023') showException();
});
$('#method').onchange=()=>{page=0;expanded='';render()};
$('#reset').onclick = () => reset();
for (const field of all('.filters input,.filters select'))
  field.oninput = () => { page=0; expanded=''; render(); };
for (const button of all('[data-sort]')) {
  button.onclick = () => {
    direction = sortKey === button.dataset.sort ? -direction : 1;
    sortKey = button.dataset.sort;
    page = 0;
    render();
  };
}
for (const button of [$('#prev'),$('#next')]) {
  button.onclick = () => {
    page += button.id === 'prev' ? -1 : 1;
    expanded = '';
    render();
    $('#runs').scrollIntoView({block:'start'});
  };
}
fetch('files/benchmarks.json',{cache:'no-cache'}).then(r=>r.json()).then(data=>{
  rows=data;
  for(const m of Object.keys(notes)) $('#method').add(new Option(title(m),m));
  for(const b of all('[data-set]')) b.onclick=()=>scores(b.dataset.set);
  scores('CodeTables');
  variants();
  coverage();
  render();
  if(location.hash==='#mat023') showException();
}).catch(e=>{console.error(e);$('#count').textContent='Ошибка загрузки. Данные доступны в архиве.'});

function coverage(){
 const body=$('#coverage tbody');
 for(const m of Object.keys(notes).filter(m=>m!=='GUAVA-paper')){
  const a=rows.filter(r=>r.local[m]);
  const tr=body.insertRow(),b=document.createElement('button');
  b.textContent=title(m);
  b.onclick=()=>{$('#method').value=m;reset();$('#catalog').scrollIntoView();$('#method').focus({preventScroll:true})};
  tr.insertCell().append(b);
  for(const g of ['CodeTables','LDPC','Hernando','Legacy'])
   cell(tr,a.filter(r=>r.group===g).length+' / '+rows.filter(r=>r.group===g).length);
  cell(tr,a.length?a.filter(r=>r.local[m].weight!=null).length:'—');
  cell(tr,a.length&&exact(m)?a.filter(r=>r.local[m].status==='timeout').length:'—');
 }
}
