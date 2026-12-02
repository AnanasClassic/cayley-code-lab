"use strict";
window.beamTraceView = (() => {
  const el = id => document.getElementById("trace-" + id);
  const menu = el("case"), slider = el("range"), inspector = el("inspect"), picture = el("picture");
  let trace, graph, context, selected = "", menuKey = "", exampleLabel = "Сохранённый пример", generation = 0;

  function weight(word) {
    let result = 0;
    while (word) { word &= word - 1n; result++; }
    return result;
  }
  const hex = word => "0x" + word.toString(16);

  function svg(tag, attrs, label, parent = picture) {
    const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
    if (label !== undefined) node.textContent = label;
    parent.append(node);
    return node;
  }

  function createGraph(data) {
    const path = data.path.map(p => BigInt(p.word));
    if (!Number.isSafeInteger(data.n) || data.n < 1 || !path.length) throw Error("invalid cube");
    const limit = 1n << BigInt(data.n);
    for (let i = 1; i < path.length; i++) {
      const move = data.path[i].move;
      if (!Number.isInteger(move) || move < 1 || move > data.n ||
          (path[i] ^ path[i - 1]) !== (1n << BigInt(move - 1))) throw Error("invalid path edge");
    }
    const samples = data.layers.map(layer => new Set(layer.sample.map(BigInt)));
    const words = new Set(path);
    for (const layer of samples) for (const word of layer) words.add(word);
    const whole = data.n <= 4;
    if (whole) for (let word = 0n; word < limit; word++) words.add(word);
    const levels = new Map();
    for (const word of words) {
      if (word < 0n || word >= limit) throw Error("invalid vertex");
      const level = weight(word);
      if (!levels.has(level)) levels.set(level, []);
      levels.get(level).push(word);
    }
    const low = Math.min(...levels.keys()), high = Math.max(...levels.keys());
    const width = Math.max(400, 72 + 22 * Math.max(...Array.from(levels.values(), row => row.length)));
    const dy = whole ? 50 : 32, height = 76 + (high - low) * dy;
    const coord = new Map(), edges = [];
    for (const [level, row] of levels) {
      row.sort((a, b) => a < b ? -1 : a > b ? 1 : 0);
      const y = 36 + (high - level) * dy;
      row.forEach((word, index) => {
        coord.set(word, {x:32 + (index + 1) * (width - 48) / (row.length + 1), y, level});
        // Each cover of word in the Boolean lattice clears exactly one set bit.
        let bits = word;
        while (bits) {
          const bit = bits & -bits, neighbor = word ^ bit;
          if (words.has(neighbor)) edges.push([word, neighbor]);
          bits ^= bit;
        }
      });
    }
    return {path, samples, coord, edges, low, high, width, height, dy, whole};
  }

  function line(a, b, fill, thickness, extra = {}) {
    const from = graph.coord.get(a), to = graph.coord.get(b);
    return svg("line", {x1:from.x, y1:from.y, x2:to.x, y2:to.y, stroke:fill,
      "stroke-width":thickness, "stroke-linecap":"round", "data-from":hex(a), "data-to":hex(b), ...extra});
  }

  function renderGraph(step) {
    const g = graph, current = g.path[step];
    const sample = g.samples[step] || new Set();
    const prefix = new Set(g.path.slice(0, step + 1));
    picture.replaceChildren();
    picture.setAttribute("viewBox", `0 0 ${g.width} ${g.height}`);
    picture.style.minWidth = Math.max(280, g.width * .65) + "px";
    svg("title", {}, `Куб размерности ${trace.n}. Показано вершин: ${g.coord.size}. Текущая вершина ${hex(current)}.`);
    svg("text",{x:6,y:14,fill:"#9baebd","font-size":11},"Вес");
    for (let w = g.low; w <= g.high; w++) {
      const y = 36 + (g.high - w) * g.dy;
      svg("path",{d:`M32 ${y}H${g.width-10}`,fill:"none",stroke:"#1d2d39","stroke-dasharray":"3 5"});
      svg("text",{x:15,y:y+4,"text-anchor":"middle",fill:"#94a8b7","font-size":12},w);
    }
    for (const [a,b] of g.edges) line(a,b,"#3d5362",1);
    for (let i = 1; i <= step; i++) line(g.path[i-1],g.path[i],"#a5e5cc",3.4,{"data-step":i});
    for (const [word, p] of g.coord) {
      const here = word === current;
      const dot = svg("g", {"data-word":hex(word)});
      const radius = here ? 6.5 : 4.6;
      if (here) svg("circle", {cx:p.x,cy:p.y,r:10,fill:"#0b1720",stroke:"#a5e5cc","stroke-width":2},undefined,dot);
      svg("circle",{cx:p.x,cy:p.y,r:radius,fill:sample.has(word) ? "#8cdbff" : prefix.has(word) ? "#a5e5cc" : "#657988",
        stroke:"#0b1720","stroke-width":.8},undefined,dot);
      svg("circle",{cx:p.x,cy:p.y,r:9,fill:"transparent"},undefined,dot);
      if (g.whole) svg("text",{x:p.x,y:p.y+18,"text-anchor":"middle",fill:"#aebeca","font-size":10},
        word.toString(2).padStart(trace.n,"0"),dot);
      svg("title",{},`x = ${hex(word)}, вес ${p.level}`,dot);
    }
    const focus = svg("circle", {id:"trace-focus",r:12,fill:"none",stroke:"#ffc098",
      "stroke-width":1.6,"stroke-dasharray":"3 2","pointer-events":"none"});
    focus.setAttribute("visibility","hidden");
  }

  function renderBits() {
    if (!trace) return;
    const step = Number(slider.value), moving = trace.path[step];
    const word = inspector.value === "current" ? graph.path[step] : BigInt(inspector.value);
    const focus = el("focus");
    if (focus) {
      const p = graph.coord.get(word);
      focus.setAttribute("cx",p.x); focus.setAttribute("cy",p.y);
      focus.setAttribute("visibility",word === graph.path[step] ? "hidden" : "visible");
    }
    const bits = el("bits"), fragment = document.createDocumentFragment();
    for (let first = 1; first <= trace.n; first += 8) {
      const last = Math.min(first + 7, trace.n);
      const chunk = document.createElement("div"), range = document.createElement("small"), cells = document.createElement("div");
      chunk.className = "trace-byte"; range.textContent = first + "–" + last;
      for (let j = first; j <= last; j++) {
        const cell = document.createElement("b"), on = ((word >> BigInt(j-1)) & 1n) === 1n;
        const changed = word === graph.path[step] && moving.move === j;
        cell.textContent = on ? "1" : "0";
        cell.classList.toggle("one",on); cell.classList.toggle("changed",changed);
        cell.title = `x${j} = ${cell.textContent}${changed ? " · изменённый бит" : ""}`;
        cell.setAttribute("aria-label",cell.title);
        cells.append(cell);
      }
      chunk.append(range,cells); fragment.append(chunk);
    }
    bits.replaceChildren(fragment);
  }

  function renderStep() {
    if (!trace) return;
    const step = Number(slider.value), path = trace.path, current = path[step];
    const layer = trace.layers[step];
    const atGoal = trace.status === "goal" && step === path.length - 1;
    const anchored = selected === "example" ? trace.task === "minimum" : !context.syndrome;
    inspector.value = "current";
    renderGraph(step);
    renderBits();
    el("step").textContent = "Шаг " + step + " из " + (path.length - 1);
    el("move").textContent = current.move
      ? `Координата ${current.move}: ${Number((graph.path[step-1] >> BigInt(current.move-1)) & 1n)} → ${Number((graph.path[step] >> BigInt(current.move-1)) & 1n)}.`
      : anchored ? "Начальная единица в фиксированной координате." : "Начальная поправка равна нулю.";
    el("residual").textContent = `x = ${current.word} · wt(x) = ${weight(graph.path[step])} · ${anchored ? "Hx" : "s ⊕ Hx"} = ${current.syndrome}`;
    el("counts").textContent = layer ? `В луче ${layer.retained}. В выборке слоя ${layer.sample.length}.`
      : atGoal ? "Нулевой остаток найден при раскрытии предыдущего слоя." : "";
    const optimum = Number.isInteger(trace.exact_weight) ? ` Вес ${weight(graph.path[step])} · точный минимум ${trace.exact_weight}.` : "";
    el("outcome").textContent = atGoal ? "Достигнут нулевой остаток." + optimum : trace.status === "goal" ? ""
      : (trace.status === "depth_limit" ? "Достигнут предел глубины." : "Продолжения исчерпаны.") +
        " Маршрут ведёт к первому сохранённому состоянию последнего слоя.";
    el("prev").disabled = step === 0;
    el("next").disabled = step === path.length - 1;
  }

  function show(data) {
    const geometry = createGraph(data);
    trace = data; graph = geometry;
    const example = selected === "example";
    const method = example ? data.method || "popcount" : context.method;
    const scorer = method === "mse_resmlp" ? "ResMLP по точному расстоянию" : method === "rank_resmlp"
      ? "ResMLP с ранжированием" : method === "popcount" || method === "plain" ? "вес синдрома" : "оценка сети";
    if (example) {
      exampleLabel = `Пример · ${data.rows} × ${data.n}`;
      menu.options[0].text = exampleLabel;
    }
    const query = example ? (trace.query == null ? "" : ` · запрос ${trace.query}`)
      : (context.syndrome ? ` · запрос ${selected}` : ` · координата ${selected}`);
    el("title").textContent = "Путь в булевом кубе Q" + String(data.n).replace(/\d/g,d => "₀₁₂₃₄₅₆₇₈₉"[Number(d)]);
    el("source").textContent = `Матрица ${trace.rows} × ${trace.n} · seed ${example ? trace.matrix_seed : context.seed}${query} · луч ${example ? trace.width : context.width} · ${scorer}`;
    el("description").textContent = `Вершина — поправка из ${trace.n} битов. ${graph.whole ? "Показан весь куб." :
      "Показаны путь и выборки слоёв луча."} Уровень равен числу единиц. Ребро соединяет слова, различающиеся в одной координате.`;
    inspector.replaceChildren(new Option("Текущая вершина маршрута","current"));
    const sorted = [...graph.coord].sort((a,b) => a[1].level - b[1].level || a[1].x - b[1].x);
    for (const [word,p] of sorted) inspector.add(new Option(`${hex(word)} · вес ${p.level}`,hex(word)));
    slider.max = trace.path.length-1;
    slider.value = Math.min(2, Number(slider.max));
    inspector.disabled = slider.disabled = false;
    renderStep();
  }

  async function load() {
    const request = ++generation;
    selected = menu.value; trace = null; graph = null;
    picture.replaceChildren(); inspector.replaceChildren(); el("bits").replaceChildren();
    [slider, inspector, el("prev"), el("next")].forEach(node => node.disabled = true);
    ["step","move","residual","counts","outcome"].forEach(id => el(id).textContent = "");
    el("source").textContent = "Загрузка маршрута…";
    const url = selected === "example" ? "assets/beam_example.json" : "/api/beam-trace/" + context.run + "/" + selected;
    try {
      const response = await fetch(url, {cache:"no-store"});
      if (!response.ok) throw Error();
      const data = await response.json();
      if (request === generation) show(data);
    } catch {
      if (request === generation) el("source").textContent = "Не удалось загрузить маршрут. Выберите доступный запрос.";
    }
  }

  function update(matrix, search) {
    const run = search?.trace_run || "";
    const cases = (search?.results || []).filter(result => result.trace_key !== undefined);
    const key = run + "/" + cases.map(row => row.trace_key).join(",");
    if (key === menuKey) return;
    const lastRun = context?.run;
    const firstLive = cases.length && (!context?.hasCases || lastRun !== run);
    const current = menu.value;
    context = {run, hasCases:Boolean(cases.length), syndrome:matrix?.task === "syndrome",
      seed:matrix?.seed, method:search?.method, width:search?.width};
    menuKey = key;
    menu.replaceChildren(new Option(exampleLabel, "example"));
    cases.forEach(row => menu.add(new Option(
      (context.syndrome ? "Запрос " : "Координата ") + row.trace_key,String(row.trace_key))));
    menu.value = firstLive ? String(cases[0].trace_key)
      : [...menu.options].some(o => o.value === current) ? current : "example";
    if (selected !== menu.value || lastRun !== run) load();
  }

  menu.addEventListener("change",load);
  slider.addEventListener("input",renderStep);
  inspector.addEventListener("change",renderBits);
  picture.addEventListener("click",event => {
    const node = event.target.closest("[data-word]");
    if (node) { inspector.value = node.dataset.word; renderBits(); }
  });
  el("prev").addEventListener("click", () => { slider.stepDown(); renderStep(); });
  el("next").addEventListener("click", () => { slider.stepUp(); renderStep(); });
  return {update};
})();
