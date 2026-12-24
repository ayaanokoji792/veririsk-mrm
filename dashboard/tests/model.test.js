/* node dashboard/tests/model.test.js   No packages needed. */
"use strict";
const assert = require("node:assert/strict"), fs = require("node:fs"), path = require("node:path"), test = require("node:test");
const M = require("../js/model.js"), Data = require("../js/data.js");
const dir = path.join(__dirname, "../data"), manifest = JSON.parse(fs.readFileSync(path.join(dir, "manifest.json")));
const texts = { "manifest.json": JSON.stringify(manifest) };
for (const f of Object.keys(manifest.files)) texts[f] = fs.readFileSync(path.join(dir, f), "utf8");
const D = Data.build(texts), near = (a, b, t = 1e-7) => assert.ok(Math.abs(a - b) <= 1e-3 + t * Math.abs(b), a + " is not " + b);
const scen = (book, h) => D.scenarios.filter(r => r.book === book && r.horizon === h);

test("rank rule uses n + 1", () => { assert.equal(M.varRank(500, 9900), 496); assert.equal(M.varRank(500, 9750), 489); });
test("VaR and ES from scenarios equal market_risk.csv", () => {
  for (const r of D.market_risk) { const L = scen(r.book, r.horizon).map(s => -s.pnl); near((r.measure === "VaR" ? M.valueAtRisk : M.expectedShortfall)(L, r.alpha_bp), r.value); }
});
test("waterfall closes and tail shares add up", () => {
  for (const b of ["trading", "banking"]) for (const h of [1, 10]) for (const k of ["VaR", "ES"]) {
    const w = M.waterfall(scen(b, h), k, 1), t = M.tailShares(scen(b, h), k, 1);
    near(w.sum + w.diversification, w.total); near(t.parts.reduce((a, c) => a + c, 0) + t.cross, w.total); near(t.total, w.total);
  }
});
test("exceptions match the validation file, with a known answer for the zones", () => {
  for (const [h, id] of [["main", "BTM-"], ["null", "BTN-"]]) {
    const hit = M.exceptions(D.backtest.filter(r => r.history === h)), find = i => D.validation.tests.find(t => t.id === id + i);
    assert.equal(M.rolling(hit, 250).at(-1), find("05").value);
    assert.equal(hit.filter(Boolean).length, Number(find("01").note.split(" ")[0]));
  }
  assert.deepEqual([0, 4, 5, 9, 10, 30].map(x => M.basel(x).zone), ["green", "green", "yellow", "yellow", "red", "red"]);
  assert.equal(M.basel(6).varMult, 3.5); assert.equal(M.basel(12).varMult, 4);
});
test("rolling count", () => assert.deepEqual(M.rolling([true, false, true, true, false], 3), [null, null, 2, 2, 2]));
test("grid lookup hits every node, is linear between nodes, and is zero at the base", () => {
  for (const b of ["trading", "banking"]) for (const g of ["spot_vol", "rate_spread"]) {
    const rows = D.ladder.filter(r => r.book === b && r.grid === g), f = M.bilinear(rows);
    for (const r of rows) near(f(r.x, r.y), r.pnl, 1e-12);
    assert.ok(Math.abs(f(0, 1)) < 1e-3);
    near(f((f.xs[0] + f.xs[1]) / 2, f.ys[0]), (f(f.xs[0], f.ys[0]) + f(f.xs[1], f.ys[0])) / 2);
  }
});
test("exceedance starts at the share above the first bin and crosses 0.1% at the published quantile", () => {
  for (const s of D.copula_summary) {
    const h = D.copula_hist.filter(r => r.measure === s.measure && r.copula === s.copula), e = M.exceedance(h.map(r => r.count), s.above, s.n);
    assert.equal(Math.round(e[0] * s.n) + s.below, s.n);
    const k = h.findIndex(r => r.bin_lo <= s.var_9990 && s.var_9990 < r.bin_hi);
    assert.ok(e[k] >= 0.001 && e[k + 1] <= 0.001);
  }
});
test("bundle.js holds the same bytes as the files", () => {
  const w = {}; new Function("window", fs.readFileSync(path.join(dir, "bundle.js"), "utf8"))(w);
  for (const f of Object.keys(manifest.files)) assert.equal(w.VERIRISK_BUNDLE[f], texts[f]);
});
test("page makes no outside request", () => {
  for (const f of ["index.html", "css/style.css", "js/app.js", "js/data.js", "js/model.js"]) assert.doesNotMatch(fs.readFileSync(path.join(__dirname, "..", f), "utf8"), /https?:\/\//);
});
