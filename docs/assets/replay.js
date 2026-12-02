"use strict";
const byId=id=>document.getElementById(id);
const set=(id,text)=>{byId(id).textContent=text;};
const reduceMotion=matchMedia("(prefers-reduced-motion: reduce)");
const chartBins=new Map();
let axisKey,heatmapKey;
const language = "ru-RU";
const number = new Intl.NumberFormat(language);
const short = new Intl.NumberFormat(language, {maximumFractionDigits: 2});
const ms = new Intl.NumberFormat(language, {maximumFractionDigits: 1});
const integer = value => Number.isInteger(value);
const finite = value => Number.isFinite(value);
const duration = seconds => !finite(seconds) ? "—" : seconds < 0.1 ? `${ms.format(seconds * 1000)} мс` : `${short.format(seconds)} с`;
function paintMatrix(matrix, values) {
  const ready = Boolean(matrix && Array.isArray(values) && values.length === matrix.rows);
  byId("matrix-body").hidden = !ready;
  byId("matrix-empty").hidden = ready;
  byId("matrix-density").hidden = !ready;
  if (!ready) {
    heatmapKey = null;
    set("matrix-meta", "Двоичный линейный код");
    return;
  }
  const key = matrix.sha256 || `${matrix.rows}/${matrix.columns}/${matrix.seed}`;
  if (key === heatmapKey) return;
  heatmapKey = key;
  const {rows, columns} = matrix;
  const canvas = byId("matrix-canvas");
  const cell = 7;
  canvas.width = columns * cell;
  canvas.height = rows * cell;
  canvas.style.width = `min(90%, ${columns*19}px, ${172*columns/rows}px)`;
  const context = canvas.getContext("2d");
  let ones = 0;
  if (context) {
    context.fillStyle = "#131725";
    context.fillRect(0, 0, canvas.width, canvas.height);
  }
  for (let r = 0; r < rows; r++) {
    for (let c = 0; c < columns; c++) {
      const bit = values[r][c];
      ones += bit;
      if (!context) continue;
      context.fillStyle = bit ? "#ffd36e" : "#694994";
      context.fillRect(c*cell, r*cell, cell-1, cell-1);
    }
  }
  const density = new Intl.NumberFormat(language, {style:"percent", maximumFractionDigits:1}).format(ones/(rows*columns));
  set("matrix-meta", `${rows} × ${columns} · F₂ · код [${columns}, ${columns-rows}]`);
  set("matrix-density", `Плотность ${density}`);
  canvas.setAttribute("aria-label", `Матрица H, ${rows} строк, ${columns} столбцов, единиц ${ones}`);
}

function histogram(values) {
  const counts = new Map();
  for (const value of values) {
    if (integer(value)) counts.set(value, (counts.get(value) || 0) + 1);
  }
  return counts;
}

function chartWeights(exact, found) {
  const present = [...new Set([...exact.keys(), ...found.keys()])].sort((a,b) => a-b);
  if (!present.length) return [];
  const min = Math.max(1, present[0]-1);
  const max = present.at(-1)+1;
  if (max - min > 20) return present;
  return Array.from({length:max-min+1}, (_,i) => min+i);
}

function renderAxes(maxCount) {
  const tickStep = Math.max(1, Math.ceil(maxCount/5));
  const top = Math.max(4, Math.ceil(Math.max(maxCount+0.7,maxCount*1.08)/tickStep) * tickStep);
  const key = `${top}/${tickStep}`;
  if (axisKey !== key) {
    axisKey = key;
    const labels = document.createDocumentFragment(), lines = document.createDocumentFragment();
    for (let count = 0; count <= top; count += tickStep) {
      const position = (100*count/top)+"%";
      const label = document.createElement("span");
      label.className = "y-label";
      label.style.bottom = position;
      label.textContent = number.format(count);
      labels.append(label);
      const line = document.createElement("span");
      line.className = "grid-line";
      line.style.bottom = position;
      lines.append(line);
    }
    byId("y-labels").replaceChildren(labels);
    byId("grids").replaceChildren(lines);
  }
  return top;
}

function newBin(weight) {
  const node = document.createElement("div");
  node.className = "bin";
  node.setAttribute("role", "img");
  node.tabIndex = 0;
  const bars = document.createElement("div");
  bars.className = "bin-bars";
  const makeBar = style => {
    const bar = document.createElement("div");
    bar.className = "bar " + style + " is-zero";
    const label = document.createElement("span");
    label.className = "bar-num";
    bar.append(label);
    bars.append(bar);
    return {bar, label};
  };
  const exact = makeBar("exact"), found = makeBar("found");
  const tick = document.createElement("span");
  tick.className = "bin-tick";
  tick.textContent = weight;
  node.append(bars,tick);
  return {node, exact, found};
}

function updateBar(item, count, top) {
  item.bar.classList.toggle("is-zero", count === 0);
  item.label.textContent = count || "";
  item.bar.style.height = `${100*count/top}%`;
}

function renderChart(exactValues, results, foundLabel) {
  const exact = histogram(exactValues);
  const found = histogram(results.map(item => item.weight));
  const weights = chartWeights(exact, found);
  const top = renderAxes(Math.max(0, ...exact.values(), ...found.values()));
  const plot = byId("bins");
  plot.style.setProperty("--bins", Math.max(1,weights.length));
  byId("chart").style.minWidth = `${Math.max(0, weights.length*28)}px`;
  byId("empty").hidden = weights.length > 0;
  for (const [weight, item] of chartBins) {
    if (weights.includes(weight)) continue;
    item.node.remove();
    chartBins.delete(weight);
  }
  weights.forEach((weight, i) => {
    const isNew = !chartBins.has(weight);
    if (isNew) chartBins.set(weight, newBin(weight));
    const item = chartBins.get(weight);
    if (plot.children[i] !== item.node) plot.insertBefore(item.node,plot.children[i] || null);
    if (isNew && !reduceMotion.matches) item.node.getBoundingClientRect();
    const a = exact.get(weight) || 0, b = found.get(weight) || 0;
    const label = `Вес ${weight}. Точный эталон ${a}. ${foundLabel} ${b}.`;
    item.node.title = label;
    item.node.setAttribute("aria-label", label);
    updateBar(item.exact, a, top);
    updateBar(item.found, b, top);
  });
}


async function read(path) {
  const response=await fetch(path);
  if (!response.ok) throw new Error(response.statusText);
  return response.json();
}
async function loadReplay() {
  const [matrix,series]=await Promise.all([read("assets/matrix_40x80.json"),read("assets/replay.json")]);
  paintMatrix({rows:40,columns:80,seed:7},matrix);
  function paint() {
    const method=byId("method").value, run=series[byId("width").value];
    const summary=run.summary[method], rows=run.results;
    renderChart(rows.map(r=>r.exact_weight),rows.map(r=>r[method]),"Поиск");
    set("exact-min",10);set("exact-meta","Глобальное расстояние");
    set("found-min",summary.best_weight);set("found-meta",duration(summary.seconds)+" суммарно");
    set("hits",summary.optimal+" / 40");set("hit-meta","Точный ответ для фиксированной координаты");
    const table=document.createDocumentFragment();
    for(const result of rows) {
      const line=document.createElement("tr"), answer=result[method];
      for(const value of [result.bit,result.exact_weight,answer.weight,duration(answer.seconds),answer.witness_hex]) {
        const cell=document.createElement("td");cell.textContent=value;line.append(cell);
      }
      table.append(line);
    }
    byId("results").replaceChildren(table);
  }
  for(const id of ["width","method"]) byId(id).addEventListener("change",paint);
  paint();
}
loadReplay().catch(error=>set("chart-footnote","Ошибка чтения данных: "+error.message));
