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

for (const row of all('.summary tbody tr')) {
  Array.from(row.cells).forEach((cell, i) => {
    cell.dataset.label = $('.summary thead tr').cells[i].textContent;
  });
}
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

function prepare(r) {
  const name = r.id.startsWith('BZ_') ? 'mat' + r.id.slice(3).padStart(3, '0') : r.id;
  const status = r.reference == null ? 'unknown' : r.weight > r.reference ? 'miss' :
    r.exact ? 'hit' : 'bound';
  const label = r.reference == null ? '—' : (r.exact ? '' : '≤ ') + r.reference;
  const aliases = name === 'PK_31' ? 'tanner таннер' : '';
  return {...r, name, status, label, search:[name, r.id, aliases, r.n].join(' ').toLowerCase()};
}

function matches(r) {
  const set = $('#set').value;
  const status = $('#status').value;
  return (!set || (set === 'papers' ? r.group !== 'Legacy' : r.group === set))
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

function details(r) {
  const tr = document.createElement('tr');
  tr.className = 'detail';
  const td = tr.insertCell();
  td.colSpan = 7;
  const group = r.group === 'Legacy' ? 'Дополнительная серия' : r.group;
  const status = {hit:'Достигнут точный минимум',bound:'Достигнута опубликованная верхняя граница',
    miss:'Превышение над минимумом на ' + (r.weight-r.reference),unknown:'Эталон отсутствует'};
  const lines = [
    group + ' · ' + status[r.status] + '.',
    'Время запуска — ' + seconds(r.seconds) + ' с.' +
      (r.paper_rw_weight == null ? '' : ' У Webster вес ' + r.paper_rw_weight + ', время ' + seconds(r.paper_rw_seconds) + ' с.'),
    'Единицы стоят в позициях ' + r.support_1_based.join(', ') + '. Нумерация с 1.',
    'Синдром равен нулю. Матрица в архиве — H/' + r.id + '.txt.'
  ];
  for (const line of lines) {
    const p = document.createElement('p');
    p.textContent = line;
    td.append(p);
  }
  const link = document.createElement('a');
  link.href = 'files/distance.zip';
  link.textContent = 'Скачать матрицы и скрипт проверки';
  td.append(link);
  return tr;
}

function render() {
  const filtered = rows.filter(matches).sort(compare);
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
    for (const value of [r.n,r.k,r.label,r.weight,seconds(r.paper_rw_seconds),seconds(r.seconds)])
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
  reset('Hernando');
  expanded = 'BZ_23';
  render();
  document.getElementById('mat023')?.scrollIntoView({block:'center'});
}
$('#exception').onclick = () => setTimeout(showException,0);
window.addEventListener('hashchange', () => {
  if (location.hash === '#mat023') showException();
});
for (const link of all('[data-set]')) link.onclick = () => reset(link.dataset.set);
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
fetch('files/results.jsonl')
  .then(response => {
    if (!response.ok) throw Error(response.status);
    return response.text();
  })
  .then(text => {
    rows = text.trim().split(/\r?\n/).map(line => prepare(JSON.parse(line)));
    render();
    if (location.hash === '#mat023') showException();
  })
  .catch(() => { $('#count').textContent = 'Не удалось загрузить таблицу. Данные доступны в архиве.'; });
