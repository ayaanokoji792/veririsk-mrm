/* Draws the page from the published files. Every total shown comes from a file; the few
   numbers derived here (class split, rolling counts, grid readings) are cross-checked at the
   bottom of the page against the files they must agree with. */
(function () {
  "use strict";
  var $ = function (id) { return document.getElementById(id); }, D, M = Model, charts = {}, S = {
    mMeasure: "VaR", mHorizon: "overlap", mBook: "trading", copula: "gaussian", cMeasure: "EC", history: "main", tests: "FAIL",
    day: 1000, rate: 0, spread: 1, spot: 0, vol: 1, corr: 0 };
  var C = { blue: "#338ced", orange: "#e76624", aqua: "#00a888", grey: "#6b7684", ink: "#e8ebef", soft: "#a3adb9", line: "#2a323d", bad: "#dc3c3d", good: "#0aac23", warn: "#fbb315" };
  var LABEL = { ir: "Rates", cr: "Credit spreads", eq: "Equity", vol: "Volatility" };
  var COPULA = { gaussian: { name: "Gaussian", color: C.blue }, student_t4: { name: "Student-t", color: C.orange } };
  var ROOT10 = Math.sqrt(10);

  /* ---------- text helpers */
  function num(v, d) { return Math.abs(v).toLocaleString("en-US", { minimumFractionDigits: d, maximumFractionDigits: d }); }
  function m(v, d) { d = d === undefined ? 1 : d; var t = num(v / 1e6, d); return (v < 0 && Number(t.replace(/,/g, "")) !== 0 ? "−" : "") + t; }
  function usd(v, d) { return (v < 0 ? "−" : "") + "$" + num(v / 1e6, d === undefined ? 1 : d) + "m"; }
  function pct(v, d) { return (v < 0 ? "−" : "") + num(100 * v, d || 0) + "%"; }
  function day(iso) { return new Date(iso + "T12:00:00Z").toLocaleDateString("en-GB", { day: "numeric", month: "short", year: "numeric", timeZone: "UTC" }); }
  function el(tag, text, cls) { var e = document.createElement(tag); if (text !== undefined && text !== null) e.textContent = text; if (cls) e.className = cls; return e; }
  function fill(node, kids) { node.replaceChildren.apply(node, kids); return node; }
  function table(id, head, rows, textCols) {
    var t = el("table"), h = el("tr"), body = el("tbody");
    head.forEach(function (x, i) { h.append(el("th", x, textCols && textCols.includes(i) ? "text" : "")); });
    rows.forEach(function (r) { var tr = el("tr"); r.forEach(function (x, i) {
      var td = el("td", x instanceof Node ? null : x, textCols && textCols.includes(i) ? "text" : ""); if (x instanceof Node) td.append(x); tr.append(td); }); body.append(tr); });
    var top = el("thead"); top.append(h); t.append(top, body); fill($(id), [t]);
  }
  function kpis(id, items) {
    fill($(id), items.map(function (k) { var d = el("div"); d.append(el("dt", k[0]), el("dd", k[1], "v"), el("dd", k[2] || "", "d")); return d; }));
  }
  function find(rows, q) { var r = rows.find(function (x) { return Object.keys(q).every(function (k) { return x[k] === q[k]; }); }); if (!r) throw new Error("missing row " + JSON.stringify(q)); return r; }
  function pick(rows, q) { return rows.filter(function (x) { return Object.keys(q).every(function (k) { return x[k] === q[k]; }); }); }
  function test(id) { return find(D.validation.tests, { id: id }); }

  /* ---------- chart helpers */
  /* Reference lines with their name and number, value labels and shaded bands. */
  var marks = { id: "marks",
    beforeDatasetsDraw: function (ch, a, o) { (o.bands || []).forEach(function (b) {
      var x = ch.scales.x, y = ch.scales.y, r = ch.chartArea, g = ch.ctx, v = b.axis === "x";
      var p = v ? x.getPixelForValue(b.from) : r.left, q = v ? x.getPixelForValue(b.to) : r.right;
      var t = v ? r.top : Math.max(r.top, y.getPixelForValue(b.to)), u = v ? r.bottom : Math.min(r.bottom, y.getPixelForValue(b.from));
      g.save(); g.fillStyle = b.color; g.fillRect(p, t, q - p, u - t); g.restore(); }); },
    afterDatasetsDraw: function (ch, a, o) {
      var g = ch.ctx, r = ch.chartArea; g.save(); g.font = "13px system-ui,sans-serif";
      (o.lines || []).forEach(function (l) {
        var v = l.axis === "x", p = ch.scales[l.axis].getPixelForValue(l.at);
        if (v ? p < r.left || p > r.right : p < r.top || p > r.bottom) return;
        g.strokeStyle = l.color || C.soft; g.lineWidth = 1.5; g.setLineDash([6, 4]); g.beginPath();
        if (v) { g.moveTo(p, r.top); g.lineTo(p, r.bottom); } else { g.moveTo(r.left, p); g.lineTo(r.right, p); }
        g.stroke(); g.setLineDash([]); g.fillStyle = C.ink;
        var w = g.measureText(l.text).width, flip = v && (l.left || p + w + 8 > r.right);
        g.textBaseline = "top";
        if (v) g.fillText(l.text, flip ? p - w - 6 : p + 6, r.top + 2 + (l.row || 0) * 17); else g.fillText(l.text, r.right - w - 4, p + 4);
      });
      if (o.labels) ch.data.datasets.forEach(function (d, i) { if (d.text && ch.isDatasetVisible(i)) ch.getDatasetMeta(i).data.forEach(function (bar, k) {
        var t = d.text[k]; if (!t) return; g.fillStyle = C.ink; var w = g.measureText(t).width;
        if (ch.options.indexAxis === "y") { g.textBaseline = "middle"; var e = Math.max(bar.x, bar.base); g.fillText(t, Math.min(e + 6, ch.width - w - 2), bar.y); }
        else { g.textBaseline = "bottom"; g.fillText(t, bar.x - w / 2, Math.min(bar.y, bar.base) - 4); } }); });
      g.restore(); } };

  function axis(o) {
    return Object.assign({ grid: { color: C.line, drawTicks: false }, border: { color: "#465160" }, ticks: { color: C.soft, padding: 6, maxRotation: 0, autoSkipPadding: 14 } }, o || {});
  }
  function title(t) { return { display: true, text: t, color: C.soft, font: { size: 13 } }; }
  function draw(id, type, data, o) {
    var plugins = { legend: { display: !!o.legend, position: "top", align: "start", labels: { color: C.ink, boxWidth: 14, boxHeight: type === "line" ? 2 : 12, filter: o.legendFilter } },
      tooltip: Object.assign({ backgroundColor: "#0b0e12", borderColor: "#465160", borderWidth: 1, padding: 10, bodyColor: C.ink, titleColor: C.soft }, o.tooltip), marks: o.marks || {} };
    var opt = Object.assign({ responsive: true, maintainAspectRatio: false, animation: false, interaction: { mode: "index", intersect: false }, plugins: plugins, scales: o.scales }, o.extra || {});
    if (charts[id]) { charts[id].data = data; charts[id].options = opt; charts[id].update("none"); return; }
    charts[id] = new Chart($(id), { type: type, data: data, options: opt, plugins: [marks] });
  }
  var bar = { maxBarThickness: 48, borderRadius: 4, categoryPercentage: 0.8, barPercentage: 0.92 }, noX = { grid: { display: false } }, allTicks = { grid: { display: false }, ticks: { color: C.soft, autoSkip: false, maxRotation: 0, padding: 6 } };

  /* ---------- 1. VaR and ES */
  function scen(book, h) { return pick(D.scenarios, { book: book, horizon: h }); }
  function drawMarket() {
    var k = S.mMeasure, bp = k === "VaR" ? 9900 : 9750, name = k === "VaR" ? "VaR" : "ES";
    var use = { overlap: { rows: scen(S.mBook, 10), scale: 1, color: C.blue, name: "Overlapping 10-day" }, sqrt: { rows: scen(S.mBook, 1), scale: ROOT10, color: C.orange, name: "1-day × √10" } };
    Object.keys(use).forEach(function (h) { var u = use[h]; u.w = M.waterfall(u.rows, k, u.scale); u.t = M.tailShares(u.rows, k, u.scale);
      u.total = u.scale * find(D.market_risk, { book: S.mBook, horizon: h === "overlap" ? 10 : 1, measure: k, alpha_bp: bp }).value; });
    var on = S.mHorizon === "both" ? ["overlap", "sqrt"] : [S.mHorizon], a = use.overlap, b = use.sqrt, gap = b.total / a.total - 1;
    var other = k === "VaR" ? "ES" : "VaR", obp = k === "VaR" ? 9750 : 9900;
    var og = ROOT10 * find(D.market_risk, { book: S.mBook, horizon: 1, measure: other, alpha_bp: obp }).value / find(D.market_risk, { book: S.mBook, horizon: 10, measure: other, alpha_bp: obp }).value - 1;
    var dir = function (g) { return pct(Math.abs(g), 1) + (g < 0 ? " lower" : " higher"); };
    $("market-lead").textContent = "The " + S.mBook + " book's 10-day " + name + " is " + usd(a.total, 2) + " from real 10-day moves. Scaling the 1-day number by √10 gives " + usd(b.total, 2) + ", " + dir(gap) +
      ". For " + other + " the same shortcut comes out " + dir(og) + "." + (gap * og < 0 ? " The window holds only about 50 independent 10-day periods, too few to establish either gap. The model uses real 10-day moves because they assume nothing about how one day follows another." : " Scaling assumes independent days and a linear book, and neither holds here.");
    var labels = [["Rates"], ["Credit", "spreads"], ["Equity"], ["Vol"], ["Diversifi-", "cation"], ["Total", name]];
    draw("c-waterfall", "bar", { labels: labels, datasets: on.map(function (h) { var u = use[h];
      return Object.assign({ label: u.name, data: u.w.bars.map(function (q) { return [q[0] / 1e6, q[1] / 1e6]; }), text: u.w.parts.concat(u.w.diversification, u.w.total).map(function (v) { return m(v); }),
        backgroundColor: labels.map(function (_, i) { return i === 4 ? u.color + "66" : u.color; }), borderSkipped: false }, bar); }) },
      { legend: on.length > 1, marks: { labels: true }, scales: { x: axis(allTicks), y: axis({ beginAtZero: true, grace: "8%" }) },
        tooltip: { callbacks: { title: function (q) { return LABEL[M.CLASSES[q[0].dataIndex]] || ["Diversification", "Total " + name][q[0].dataIndex - 4]; }, label: function (q) { return m(1e6 * (q.dataIndex === 4 ? q.raw[0] - q.raw[1] : q.raw[1] - q.raw[0]), 2) + "  " + q.dataset.label; } } } });
    var head = ["USD millions"], rows = M.CLASSES.map(function (c) { return [LABEL[c]]; }).concat([["Diversification"], ["Cross effects"], ["Total"]]);
    on.forEach(function (h) { var u = use[h]; head.push("Standalone, " + u.name, "Share of the tail, " + u.name);
      M.CLASSES.forEach(function (c, i) { rows[i].push(m(u.w.parts[i], 2), m(u.t.parts[i], 2)); });
      rows[4].push(m(u.w.diversification, 2), ""); rows[5].push("", m(u.t.cross, 2)); rows[6].push(m(u.w.total, 2), m(u.t.total, 2)); });
    table("t-waterfall", head, rows);

    var width = 1e6, all = on.map(function (h) { return use[h].rows.map(function (r) { return -r.pnl * use[h].scale; }); }), flat = all.flat();
    var lo = Math.floor(Math.min.apply(null, flat) / width) * width, bins = Math.ceil((Math.max.apply(null, flat) + 1) / width) - lo / width;
    var x = Array.from({ length: bins }, function (_, i) { return (lo + i * width) / 1e6; });
    draw("c-scen", "bar", { labels: x, datasets: on.map(function (h, i) { return { label: use[h].name, data: M.histogram(all[i], lo, width, bins), backgroundColor: use[h].color, borderRadius: 2, categoryPercentage: 0.95, barPercentage: 0.92 }; }) },
      { legend: on.length > 1, scales: { x: axis({ grid: { display: false }, title: title("10-day loss, USD millions (a gain is negative)") }), y: axis({ beginAtZero: true }) },
        marks: { lines: on.map(function (h, i) { return { axis: "x", at: use[h].total / width - lo / width - 0.5, text: name + " " + m(use[h].total, 2), color: on.length > 1 ? use[h].color : C.ink, row: i }; }) },
        tooltip: { callbacks: { title: function (q) { var v = Number(q[0].label); return "Loss " + v + " to " + (v + 1) + "m"; }, label: function (q) { return q.raw + " scenarios"; } } } });
  }

  /* ---------- 2 and 3. Credit */
  /* Gaussian totals and shares come from the importance-sampled run in the contract files. The t copula has no such run. */
  function credit(measure, copula) {
    return find(D.credit, { measure: measure, copula: copula, scenario: "base", method: copula === "gaussian" ? "is" : "naive" });
  }
  function drawCredit() {
    var g = credit(S.cMeasure, "gaussian"), cur = credit(S.cMeasure, S.copula), sum = find(D.copula_summary, { measure: S.cMeasure, copula: S.copula });
    var what = S.cMeasure === "EC" ? "economic capital" : "incremental risk charge", col = COPULA[S.copula].color;
    var exact = function (c) { return find(D.fourier_vs_simulation, { measure: S.cMeasure, copula: c, scenario: "base" }).fourier_var; };
    $("credit-lead").textContent = "With the " + COPULA[S.copula].name + " copula the 99.9% loss is " + usd(cur.var_9990) + " and the " + what + " is " + usd(cur.capital) + ". Moving from Gaussian to Student-t raises the 99.9% loss by " + pct(test(S.cMeasure === "EC" ? "CRD-07" : "CRD-16").value - 1) +
      ", while the mean loss stays near " + usd(g.el) + ". A second method that needs no simulation puts the rise at " + pct(find(D.copula_uplift, { measure: S.cMeasure, df: 4 }).uplift_var) + ". The size depends on how heavy the tail is: " + pct(find(D.copula_uplift, { measure: S.cMeasure, df: 10 }).uplift_var) + " with 10 degrees of freedom, " + pct(find(D.copula_uplift, { measure: S.cMeasure, df: 3 }).uplift_var) + " with 3. No data here settles which is right.";
    var h = pick(D.copula_hist, { measure: S.cMeasure, copula: S.copula }).slice(0, 65), n = sum.n;
    draw("c-loss", "bar", { labels: h.map(function (r) { return r.bin_lo / 1e6; }), datasets: [
      { label: "Rating changes only", data: h.map(function (r) { return 100 * (r.count - r.count_default) / n; }), backgroundColor: C.grey, stack: "a", categoryPercentage: 1, barPercentage: 0.88 },
      { label: "At least one default", data: h.map(function (r) { return 100 * r.count_default / n; }), backgroundColor: col, stack: "a", categoryPercentage: 1, barPercentage: 0.88 }] },
      { legend: true, scales: { x: axis({ stacked: true, grid: { display: false }, title: title("Loss, USD millions") }), y: axis({ stacked: true, beginAtZero: true }) },
        marks: { lines: [{ axis: "x", at: (cur.el + 1e7) / 2e6 - 0.5, text: "Mean " + m(cur.el) }, { axis: "x", at: (cur.var_9990 + 1e7) / 2e6 - 0.5, text: "99.9% loss " + m(cur.var_9990), left: true, row: 1 }] },
        tooltip: { callbacks: { title: function (q) { var v = Number(q[0].label); return "Loss " + v + " to " + (v + 2) + "m"; }, label: function (q) { return q.raw.toFixed(3) + "%  " + q.dataset.label; } } } });
    $("loss-note").textContent = pct(sum.p_any_default) + " of paths hold at least one default. Defaults make up " + usd(sum.mean_default, 2) + " of the " + usd(sum.mean_loss, 2) + " mean loss, and rating changes the rest.";
    var x, sets = ["gaussian", "student_t4"].map(function (c) {
      var r = pick(D.copula_hist, { measure: S.cMeasure, copula: c }), q = find(D.copula_summary, { measure: S.cMeasure, copula: c }), e = M.exceedance(r.map(function (z) { return z.count; }), q.above, q.n);
      x = r.map(function (z) { return z.bin_lo / 1e6; });
      return { label: COPULA[c].name, data: e.map(function (p, i) { return p >= 2e-5 ? { x: x[i], y: p } : { x: x[i], y: null }; }), borderColor: c === S.copula ? COPULA[c].color : COPULA[c].color + "80", borderWidth: c === S.copula ? 2.5 : 1.5, pointRadius: 0, pointHoverRadius: 4 }; });
    draw("c-exceed", "line", { datasets: sets }, { legend: true, scales: {
        x: axis({ type: "linear", min: 0, max: 200, grid: { display: false }, title: title("Loss, USD millions") }),
        y: axis({ type: "logarithmic", min: 1e-5, max: 1, ticks: { color: C.soft, padding: 6, callback: function (v) { return Math.abs(Math.log10(v) % 1) < 1e-9 ? Number((100 * v).toPrecision(1)) + "%" : ""; } } }) },
      marks: { lines: [{ axis: "y", at: 0.001, text: "0.1%, the 99.9% loss" }] },
      tooltip: { callbacks: { title: function (q) { return "Loss of " + q[0].parsed.x + "m or more"; }, label: function (q) { return (100 * q.parsed.y).toPrecision(3) + "%  " + q.dataset.label; } } } });
    var rowsOf = function (f) { return ["gaussian", "student_t4"].map(function (c) { return f(credit(S.cMeasure, c), find(D.copula_summary, { measure: S.cMeasure, copula: c })); }); };
    table("t-copula", ["USD millions", "Gaussian", "Student-t"], [
      ["99.9% loss"].concat(rowsOf(function (r) { return m(r.var_9990); })), ["The same without simulation"].concat(["gaussian", "student_t4"].map(function (c) { return m(exact(c)); })), ["99.9% expected shortfall"].concat(rowsOf(function (r) { return m(r.es_9990); })),
      ["Expected loss"].concat(rowsOf(function (r) { return m(r.el, 2); })), ["Capital"].concat(rowsOf(function (r) { return m(r.capital); })),
      ["Standard error of the 99.9% loss"].concat(rowsOf(function (r) { return m(r.se, 2); })), ["Paths with a default"].concat(rowsOf(function (r, q) { return pct(q.p_any_default, 1); }))]);
    drawNames(cur);
  }
  function drawNames(cur) {
    var src = S.copula === "gaussian" ? pick(D.credit_contrib, { measure: S.cMeasure }) : pick(D.copula_contrib, { measure: S.cMeasure, copula: S.copula });
    var c = src.slice().sort(function (a, b) { return b.es_9990 - a.es_9990; }), es = c.reduce(function (s, r) { return s + r.es_9990; }, 0), top = c.slice(0, 10), rest = c.slice(10);
    var two = (c[0].es_9990 + c[1].es_9990) / es, col = COPULA[S.copula].color, restSum = rest.reduce(function (s, r) { return s + r.es_9990; }, 0);
    $("names-lead").textContent = c[0].issuer + " and " + c[1].issuer + " carry " + pct(two) + " of the " + (S.cMeasure === "EC" ? "economic capital" : "incremental risk") + " tail under the " + COPULA[S.copula].name +
      " copula. " + (two > 0.5 ? "A tail this narrow is about whether two companies default, so averages over many names say little about it." : "The extreme losses come from many names failing together, so limits on single names alone would not contain them.");
    var parts = S.cMeasure === "EC" ? [["Expected loss", cur.el, "#46525f"], ["Economic capital", cur.capital, col], ["Average loss beyond it", cur.es_9990 - cur.var_9990, "#8a3f1f"]]
      : [["Incremental risk charge", cur.capital, col], ["Average loss beyond it", cur.es_9990 - cur.var_9990, "#8a3f1f"]];
    if (S.copula !== "gaussian") parts[parts.length - 1][2] = "#7a2d3a";
    fill($("build"), parts.map(function (p) { var d = el("div"); d.style.background = p[2]; d.style.width = Math.max(9, 100 * p[1] / cur.es_9990) + "%"; d.append(el("b", m(p[1])), p[0]); return d; }));
    $("build-title").firstChild.textContent = "From expected loss to the 99.9% expected shortfall of " + usd(cur.es_9990);
    var bars = top.concat({ issuer: "Other " + rest.length + " names, net", es_9990: restSum });
    draw("c-names", "bar", { labels: bars.map(function (r) { return r.issuer; }), datasets: [Object.assign({ label: "ES contribution", data: bars.map(function (r) { return r.es_9990 / 1e6; }), text: bars.map(function (r) { return pct(r.es_9990 / es, 1); }),
      backgroundColor: bars.map(function (_, i) { return i < 2 ? col : C.grey; }) }, bar, { maxBarThickness: 22 })] },
      { extra: { indexAxis: "y" }, marks: { labels: true }, scales: { x: axis({ beginAtZero: true, grace: "14%" }), y: axis(allTicks) },
        tooltip: { callbacks: { label: function (q) { return m(q.raw * 1e6, 2) + "m, " + pct(q.raw * 1e6 / es, 1) + " of the tail"; } } } });
    var books = S.cMeasure === "EC" ? ["trading", "banking"] : ["trading"], run = 0;
    table("t-names", ["Issuer", "Rating", "Sector", "Net exposure", "Share", "Running total"], top.map(function (r) {
      var i = find(D.portfolio.issuers, { id: r.issuer }), net = 0; run += r.es_9990;
      D.portfolio.positions.forEach(function (p) { if (p.issuer === r.issuer && books.includes(p.book)) net += p.type === "BOND" ? p.notional : -p.notional; });
      return [r.issuer, i.rating, i.sector, m(net), pct(r.es_9990 / es, 1), pct(run / es, 1)]; }), [0, 1, 2]);
  }

  /* ---------- 4. Stress */
  var grids = {}, PRESETS = [["Reset", 0, 1, 0, 1, 0], ["Rates up 200 bp", 200, 1, 0, 1, 0], ["Volatility spike", 0, 1, -15, 2, 30], ["Credit crunch", -100, 3, -30, 2, 50]];
  function drawStress() {
    var g = function (b, k, x, y) { return grids[b][k](x, y); }, books = ["trading", "banking"], lam = S.corr / 100;
    var rs = books.map(function (b) { return g(b, "rate_spread", S.rate, S.spread); }), sv = books.map(function (b) { return g(b, "spot_vol", S.spot, S.vol); });
    var total = rs[0] + rs[1] + sv[0] + sv[1], curve = {}, at = {};
    var add = function (k, rows, x, y) { curve[k] = { x: rows.map(function (r) { return r[x]; }), y: rows.map(function (r) { return r[y]; }) }; at[k] = M.linear(curve[k].x, curve[k].y, lam); };
    add("var", pick(D.class_corr_grid, { horizon: 10 }), "lambda", "var_9900");
    ["EC", "IRC"].forEach(function (q) { add(q, pick(D.credit_corr_grid, { measure: q }), "lambda", "var_9990"); });
    $("o-rate").textContent = (S.rate > 0 ? "+" : S.rate < 0 ? "−" : "") + Math.abs(S.rate) + " bp"; $("o-spread").textContent = "× " + S.spread.toFixed(2);
    $("o-spot").textContent = (S.spot > 0 ? "+" : S.spot < 0 ? "−" : "") + Math.abs(S.spot) + "%"; $("o-vol").textContent = "× " + S.vol.toFixed(2); $("o-corr").textContent = S.corr + "%";
    var up = function (k) { var r = at[k] / curve[k].y[0] - 1; return lam ? "+" + num(100 * r, 0) + "% on base" : "Base"; };
    kpis("stress-kpis", [["Whole-book P&L", usd(total), "Trading " + usd(rs[0] + sv[0]) + ", banking " + usd(rs[1] + sv[1])], ["Trading 10-day VaR", usd(at["var"]), up("var")], ["99.9% loss, both books", usd(at.EC), up("EC")], ["Incremental risk charge", usd(at.IRC), up("IRC")]]);
    draw("c-stress", "bar", { labels: ["Trading", "Banking"], datasets: [
      Object.assign({ label: "Rates and spreads", data: rs.map(function (v) { return v / 1e6; }), text: rs.map(function (v) { return m(v); }), backgroundColor: C.blue }, bar),
      Object.assign({ label: "Equity and volatility", data: sv.map(function (v) { return v / 1e6; }), text: sv.map(function (v) { return m(v); }), backgroundColor: C.orange }, bar)] },
      { legend: true, extra: { indexAxis: "y" }, marks: { labels: true }, scales: { x: axis({ suggestedMin: -20, suggestedMax: 20, grace: "12%" }), y: axis(allTicks) }, tooltip: { callbacks: { label: function (q) { return m(q.raw * 1e6, 2) + "m  " + q.dataset.label; } } } });
    var profile = function (id, k, now, xs, f, color, unit) {
      draw(id, "line", { datasets: [{ label: "P&L", data: xs.map(function (x) { return { x: x, y: f(x) / 1e6 }; }), borderColor: color, borderWidth: 2, pointRadius: 0, pointHoverRadius: 4 }, { label: "Now", data: [{ x: now, y: f(now) / 1e6 }], borderColor: C.ink, backgroundColor: color, pointRadius: 6, borderWidth: 2, showLine: false }] },
        { scales: { x: axis({ type: "linear", min: xs[0], max: xs[xs.length - 1], grid: { display: false }, title: title(unit) }), y: axis({}) }, extra: { interaction: { mode: "nearest", axis: "x", intersect: false } },
          tooltip: { callbacks: { title: function (q) { return q[0].parsed.x + " " + (k === "rate" ? "bp" : "%"); }, label: function (q) { return m(q.parsed.y * 1e6, 2) + "m"; } } } }); };
    var xr = grids.trading.rate_spread.xs, xs = grids.trading.spot_vol.xs;
    profile("c-prate", "rate", S.rate, xr, function (x) { return g("trading", "rate_spread", x, S.spread) + g("banking", "rate_spread", x, S.spread) + sv[0] + sv[1]; }, C.blue, "Rates, bp");
    profile("c-pspot", "spot", S.spot, xs, function (x) { return g("trading", "spot_vol", x, S.vol) + g("banking", "spot_vol", x, S.vol) + rs[0] + rs[1]; }, C.orange, "Equity prices, %");
    draw("c-corr", "line", { datasets: [["Trading 10-day VaR", "var", C.blue], ["99.9% loss, both books", "EC", C.orange], ["Incremental risk charge", "IRC", C.aqua]].map(function (q) { var k = curve[q[1]];
      return { label: q[0], data: k.x.map(function (x, i) { return { x: 100 * x, y: k.y[i] / k.y[0] }; }).filter(function (p) { return p.x <= 90; }), borderColor: q[2], borderWidth: 2, pointRadius: 0, pointHoverRadius: 4 }; }) },
      { legend: true, scales: { x: axis({ type: "linear", min: 0, max: 90, grid: { display: false }, title: title("Move toward 1, %") }), y: axis({ min: 1, ticks: { color: C.soft, padding: 6, callback: function (v) { return v.toFixed(2) + "×"; } } }) },
        marks: { lines: [{ axis: "x", at: S.corr, text: "Now " + S.corr + "%" }] }, tooltip: { callbacks: { title: function (q) { return "Correlation moved " + q[0].parsed.x.toFixed(0) + "%"; }, label: function (q) { return q.parsed.y.toFixed(2) + "×  " + q.dataset.label; } } } });
  }
  function drawScenarios() {
    var bookOf = {}; D.portfolio.positions.forEach(function (p) { bookOf[p.id] = p.book; });
    var base = credit("EC", "gaussian").var_9990, b0 = find(D.class_corr_stress, { scenario: "none", horizon: 10 }).var_9900;
    table("t-scen", ["Scenario", "Trading P&L", "Banking P&L", "10-day VaR, stressed class correlation", "99.9% loss, stressed copula"], ["gfc_2008", "covid_2020"].map(function (s) {
      var p = { trading: 0, banking: 0 }; pick(D.stress_positions, { scenario: s }).forEach(function (r) { p[bookOf[r.id]] += r.pv_stress - r.pv_base; });
      var v = find(D.class_corr_stress, { scenario: s, horizon: 10 }).var_9900, e = find(D.credit, { measure: "EC", copula: "gaussian", scenario: s, method: "is" }).var_9990;
      return [s === "gfc_2008" ? "2008-style credit crisis" : "2020-style liquidity shock", m(p.trading), m(p.banking), m(v) + " (" + (v / b0).toFixed(2) + "×)", m(e) + " (" + (e / base).toFixed(2) + "×)"]; }));
  }

  /* ---------- 5. Backtest */
  var LAMP = { green: C.good, yellow: C.warn, red: C.bad };
  function drawBacktest() {
    var rows = pick(D.backtest, { history: S.history }), hit = M.exceptions(rows), roll = M.rolling(hit, 250), end = S.day, x = roll[end - 1], z = M.basel(x), all = hit.filter(Boolean).length, dates = rows.map(function (r) { return r.next_date; });
    var pre = S.history === "main" ? "BTM-0" : "BTN-0", kup = test(pre + 1), cc = test(pre + 2), pairs = hit.filter(function (h, i) { return h && hit[i - 1]; }).length;
    $("bt-lead").textContent = "The 99% VaR was exceeded on " + all + " of " + rows.length + " days, against " + Math.round(rows.length / 100) + " expected, so the average is " + (kup.status === "PASS" ? "right" : "wrong") + " (Kupiec p = " + kup.value.toFixed(2) + "). " +
      (cc.status === "FAIL" ? "But " + pairs + " times an exception came the day after another, and the clustering test rejects the model (p = " + cc.value.toFixed(4) + "). Plain historical simulation reacts too slowly when volatility jumps."
        : "Exceptions do not cluster either (p = " + cc.value.toFixed(2) + "). This history has no volatility regimes, so a sound model should pass on it, and it does.");
    $("o-day").textContent = day(dates[end - 1]);
    draw("c-bt", "bar", { labels: dates, datasets: [
      { type: "line", label: "Exception", data: rows.map(function (r, i) { return hit[i] ? r.pnl / 1e6 : null; }), showLine: false, pointRadius: 5, pointHoverRadius: 7, pointBackgroundColor: C.bad, pointBorderColor: "#151a21", pointBorderWidth: 2, borderColor: C.bad, backgroundColor: C.bad },
      { type: "line", label: "99% VaR limit", data: rows.map(function (r) { return -r.var_9900 / 1e6; }), borderColor: C.blue, backgroundColor: C.blue, borderWidth: 2, pointRadius: 0 },
      { label: "Daily P&L", data: rows.map(function (r) { return r.pnl / 1e6; }), backgroundColor: C.grey, categoryPercentage: 1, barPercentage: 1 }] },
      { legend: true, marks: { bands: [{ axis: "x", from: end - 250, to: end - 1, color: "rgba(51,140,237,.10)" }] }, scales: { x: axis({ grid: { display: false }, ticks: { color: C.soft, maxRotation: 0, autoSkip: true, maxTicksLimit: 7, callback: function (v) { return dates[v].slice(0, 7); } } }), y: axis({}) },
        tooltip: { callbacks: { title: function (q) { return day(q[0].label); }, label: function (q) { return q.raw === null ? null : m(q.raw * 1e6, 2) + "m  " + q.dataset.label; } }, filter: function (q) { return q.raw !== null; } } });
    draw("c-roll", "line", { labels: dates.slice(249), datasets: [{ label: "Exceptions in 250 days", data: roll.slice(249), borderColor: C.ink, borderWidth: 2, pointRadius: 0, stepped: true }] },
      { marks: { bands: [{ from: 0, to: 4.5, color: "rgba(10,172,35,.16)" }, { from: 4.5, to: 9.5, color: "rgba(251,179,21,.16)" }, { from: 9.5, to: 13, color: "rgba(220,60,61,.20)" }], lines: [{ axis: "x", at: end - 250, text: x + " (" + z.zone + ")" }] },
        scales: { x: axis({ grid: { display: false }, ticks: { color: C.soft, maxRotation: 0, maxTicksLimit: 5, callback: function (v) { return dates[v + 249].slice(0, 7); } } }), y: axis({ min: 0, max: 12, ticks: { color: C.soft, stepSize: 4, padding: 6 } }) }, tooltip: { callbacks: { title: function (q) { return "Window ending " + day(q[0].label); }, label: function (q) { return q.raw + " exceptions, " + M.basel(q.raw).zone + " zone"; } } } });
    var kids = [el("div", String(x), "big"), el("p", "exceptions in the 250 days to " + day(dates[end - 1]))];
    [["green", "0 to 4"], ["yellow", "5 to 9"], ["red", "10 or more"]].forEach(function (q) { var d = el("div", null, "lamp" + (q[0] === z.zone ? " on" : "")), i = el("i"); d.style.setProperty("--c", LAMP[q[0]]); d.append(i, q[0][0].toUpperCase() + q[0].slice(1) + ", " + q[1]); kids.push(d); });
    kids.push(el("p", "Capital multiplier for this count: " + z.varMult.toFixed(2) + " on VaR (current US rule), " + z.esMult.toFixed(2) + " on ES (Basel MAR32)."));
    fill($("lights"), kids); $("lights").setAttribute("aria-live", "polite");
    table("t-exc", ["Date", "Loss", "VaR", "Loss / VaR"], rows.filter(function (_, i) { return hit[i]; }).reverse().map(function (r) { return [day(r.next_date), m(-r.pnl, 2), m(r.var_9900, 2), (-r.pnl / r.var_9900).toFixed(2) + "×"]; }));
  }

  /* ---------- 6. Validation */
  function plain(v) { return v === null ? "" : v !== 0 && (Math.abs(v) < 0.0001 || Math.abs(v) >= 1e5) ? v.toExponential(1).replace("e-", "e−") : String(Number(v.toPrecision(4))).replace("-", "−"); }
  function drawTests() {
    var t = D.validation.tests, s = D.validation.summary, show = t.filter(function (r) { return S.tests === "all" || r.status === S.tests || r.kind === S.tests; });
    $("val-lead").textContent = "Of " + t.length + " tests, " + s.integrity_failed + " integrity tests failed and " + s.findings + " findings stand. A failed integrity test means the software is wrong and stops the build. A finding means the model misses something real, so it is recorded and the build goes on.";
    table("t-tests", ["Id", "Test", "Result", "Limit", "Status", "Note"], show.map(function (r) {
      return [r.id, r.title, plain(r.value), r.op === "none" ? "" : (r.op === "<=" ? "at most " : "at least ") + plain(r.threshold), el("span", r.status === "FAIL" ? "Finding" : r.status === "PASS" ? "Pass" : "Info", "tag " + r.status), r.note]; }), [0, 1, 4, 5]);
  }

  /* ---------- cross-checks: what this page derives against what the files say */
  function crossChecks() {
    var near = function (a, b) { return Math.abs(a - b) <= 1e-3 + 1e-7 * Math.abs(b); }, out = [];
    ["trading", "banking"].forEach(function (b) { [1, 10].forEach(function (h) { [["VaR", 9900], ["ES", 9750]].forEach(function (q) {
      out.push([b + " " + h + "-day " + q[0] + " from scenarios", near(M.measure(q[0], scen(b, h).map(function (r) { return -r.pnl; })), find(D.market_risk, { book: b, horizon: h, measure: q[0], alpha_bp: q[1] }).value)]); }); }); });
    [["main", "BTM-05"], ["null", "BTN-05"]].forEach(function (q) { out.push([q[0] + " history, exceptions in the last 250 days", M.rolling(M.exceptions(pick(D.backtest, { history: q[0] })), 250).pop() === test(q[1]).value]); });
    ["EC", "IRC"].forEach(function (k) {
      out.push([k + " issuer shares add up to the ES", near(pick(D.credit_contrib, { measure: k }).reduce(function (s, r) { return s + r.es_9990; }, 0), credit(k, "gaussian").es_9990)]);
      out.push([k + " correlation curve starts at the base number", near(find(D.credit_corr_grid, { measure: k, lambda: 0 }).var_9990, credit(k, "gaussian").var_9990)]);
      ["gaussian", "student_t4"].forEach(function (c) { out.push([k + " " + COPULA[c].name + " histogram run", near(find(D.copula_summary, { measure: k, copula: c }).var_9990, find(D.credit, { measure: k, copula: c, scenario: "base", method: "naive" }).var_9990)]); }); });
    return out;
  }

  /* ---------- page */
  function header() {
    var v = find(D.market_risk, { book: "trading", horizon: 10, measure: "VaR", alpha_bp: 9900 }), e = find(D.market_risk, { book: "trading", horizon: 10, measure: "ES", alpha_bp: 9750 }), ec = credit("EC", "gaussian"), irc = credit("IRC", "gaussian"), z = M.basel(test("BTM-05").value), s = D.validation.summary;
    var c = pick(D.credit_contrib, { measure: "EC" }).sort(function (a, b) { return b.es_9990 - a.es_9990; }), run = D.manifest.source === "run";
    $("context").textContent = "Trading and banking book, " + D.portfolio.positions.length + " positions in " + D.portfolio.issuers.length + " issuers, as of " + day(D.manifest.asof) + ". All data is synthetic.";
    $("source").textContent = run ? "Source: engine run" : "Source: reference results, no engine run yet"; $("source").className = "badge" + (run ? "" : " ref");
    $("headline").textContent = "Two names carry " + pct((c[0].es_9990 + c[1].es_9990) / ec.es_9990) + " of the capital tail, a Student-t copula would raise the 99.9% loss by " + pct(test("CRD-07").value - 1) + ", and the backtest sits in the " + z.zone + " zone.";
    kpis("kpis", [["10-day VaR, 99%", usd(v.value, 2), "95% interval " + m(v.ci_lo) + " to " + m(v.ci_hi)], ["10-day ES, 97.5%", usd(e.value, 2), "Trading book"], ["Economic capital, 99.9%", usd(ec.capital), "Both books, after " + usd(ec.el) + " expected loss"], ["Incremental risk charge", usd(irc.capital), "Trading book, 99.9%"],
      ["Basel zone", z.zone[0].toUpperCase() + z.zone.slice(1), test("BTM-05").value + " exceptions in 250 days"], ["Validation", s.findings + " findings", s.integrity_failed + " integrity failures"]]);
    var checks = crossChecks(), bad = checks.filter(function (q) { return !q[1]; });
    var f = [el("p", bad.length ? bad.length + " of " + checks.length + " cross-checks between this page and its files failed:" : "All " + checks.length + " cross-checks between this page and its files agree.")];
    if (bad.length) { var ul = el("ul"); bad.forEach(function (q) { ul.append(el("li", q[0])); }); f.push(ul); }
    f.push(el("p", "The contract files hold no Student-t histogram and no curve against correlation, so those come from dashboard/tools/supplement.py. Each run or curve must reproduce the contract number it shares, and the build stops if one does not. A demonstration on synthetic data, not a capital calculation."));
    fill($("foot"), f);
  }
  var SCOPE = { mMeasure: drawMarket, mHorizon: drawMarket, mBook: drawMarket, copula: drawCredit, cMeasure: drawCredit, history: drawBacktest, tests: drawTests };
  function press(key) { document.querySelectorAll("[data-key=" + key + "] button").forEach(function (b) { b.setAttribute("aria-pressed", String(b.value === S[key])); }); }
  function wire() {
    Object.keys(SCOPE).forEach(function (key) { press(key); document.querySelectorAll("[data-key=" + key + "] button").forEach(function (b) { b.type = "button"; b.addEventListener("click", function () { S[key] = b.value; press(key); SCOPE[key](); }); }); });
    ["rate", "spread", "spot", "vol", "corr"].forEach(function (k) { var i = $("s-" + k); i.value = S[k]; i.addEventListener("input", function () { S[k] = Number(i.value); drawStress(); }); });
    $("s-day").value = S.day; $("s-day").addEventListener("input", function () { S.day = Number(this.value); drawBacktest(); });
    fill($("presets"), PRESETS.map(function (p) { var b = el("button", p[0]); b.type = "button"; b.addEventListener("click", function () { ["rate", "spread", "spot", "vol", "corr"].forEach(function (k, i) { S[k] = p[i + 1]; $("s-" + k).value = S[k]; }); drawStress(); }); return b; }));
  }
  function start(d) {
    D = d;
    ["trading", "banking"].forEach(function (b) { grids[b] = {}; ["spot_vol", "rate_spread"].forEach(function (g) { grids[b][g] = M.bilinear(pick(D.ladder, { book: b, grid: g })); }); });
    Chart.defaults.font.family = "system-ui,-apple-system,'Segoe UI',Roboto,sans-serif"; Chart.defaults.font.size = 13;
    header(); $("main").hidden = false; wire();
    drawMarket(); drawCredit(); drawStress(); drawScenarios(); drawBacktest(); drawTests();
    document.documentElement.dataset.ready = "1";
  }
  Data.load().then(start).catch(function (e) {
    console.error(e); $("context").textContent = "The results could not be loaded."; $("foot").prepend(el("p", String(e.message || e), "error"));
  });
})();
