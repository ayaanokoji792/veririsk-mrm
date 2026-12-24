/* Pure functions: no DOM, no charts. Tested by tests/model.test.js.
   They select, add and interpolate published numbers. They never simulate or reprice. */
var Model = (function () {
  "use strict";
  var CLASSES = ["ir", "cr", "eq", "vol"];

  /* Rank rules of SPEC section 4, in integers so that 0.99 x 500 cannot round the wrong way. */
  function varRank(n, bp) { return Math.floor(((n + 1) * bp + 9999) / 10000); }
  function sorted(x) { return Float64Array.from(x).sort(); }
  function valueAtRisk(loss, bp) { return sorted(loss)[varRank(loss.length, bp) - 1]; }
  function expectedShortfall(loss, bp) {
    var s = sorted(loss), n = s.length, k = Math.floor((n * bp + 9999) / 10000), sum = 0;
    for (var i = n - 1; i >= k; i--) sum += s[i];
    return (sum + (k - n * bp / 1e4) * s[k - 1]) / (n * (1 - bp / 1e4));
  }
  function measure(kind, loss) { return kind === "VaR" ? valueAtRisk(loss, 9900) : expectedShortfall(loss, 9750); }

  /* Standalone measure per class, then the diversification that takes their sum down to the total. */
  function waterfall(rows, kind, scale) {
    var total = scale * measure(kind, rows.map(function (r) { return -r.pnl; }));
    var parts = CLASSES.map(function (c) { return scale * measure(kind, rows.map(function (r) { return -r["pnl_" + c]; })); });
    var sum = parts.reduce(function (a, b) { return a + b; }, 0), run = 0;
    var bars = parts.map(function (p) { var b = [run, run + p]; run += p; return b; });
    bars.push([total, sum], [0, total]);
    return { parts: parts, sum: sum, diversification: total - sum, total: total, bars: bars };
  }

  /* Each class's share of the total: the class P&L in the scenarios that make up the tail.
     Shares and the cross term add up to the total exactly. */
  function tailShares(rows, kind, scale) {
    var o = rows.slice().sort(function (a, b) { return b.pnl - a.pnl; }), n = o.length, w = [];
    if (kind === "VaR") w = [[varRank(n, 9900) - 1, 1]];
    else {
      var k = Math.floor((n * 9750 + 9999) / 10000), d = n * 0.025;
      w.push([k - 1, (k - n * 0.975) / d]);
      for (var i = k; i < n; i++) w.push([i, 1 / d]);
    }
    var add = function (f) { return scale * w.reduce(function (s, q) { return s - q[1] * f(o[q[0]]); }, 0); };
    var parts = CLASSES.map(function (c) { return add(function (r) { return r["pnl_" + c]; }); });
    var total = add(function (r) { return r.pnl; });
    return { parts: parts, cross: total - parts.reduce(function (a, b) { return a + b; }, 0), total: total };
  }

  function histogram(x, lo, width, bins) {
    var h = new Array(bins).fill(0);
    x.forEach(function (v) { h[Math.max(0, Math.min(bins - 1, Math.floor((v - lo) / width)))]++; });
    return h;
  }

  function linear(xs, ys, x) {
    if (x <= xs[0]) return ys[0];
    for (var i = 1; i < xs.length; i++) if (x <= xs[i]) {
      var a = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
      return (1 - a) * ys[i - 1] + a * ys[i];
    }
    return ys[ys.length - 1];
  }
  /* rows: {x, y, pnl} on a full rectangle. Returns f(x, y), bilinear, held flat outside. */
  function bilinear(rows) {
    var num = function (a, b) { return a - b; }, uniq = function (v) { return Array.from(new Set(v)).sort(num); };
    var xs = uniq(rows.map(function (r) { return r.x; })), ys = uniq(rows.map(function (r) { return r.y; })), z = {};
    rows.forEach(function (r) { z[r.x + "|" + r.y] = r.pnl; });
    if (rows.length !== xs.length * ys.length) throw new Error("revaluation grid is not a full rectangle");
    var f = function (x, y) { return linear(ys, ys.map(function (q) { return linear(xs, xs.map(function (p) { return z[p + "|" + q]; }), x); }), y); };
    f.xs = xs; f.ys = ys;
    return f;
  }

  /* An exception is a loss strictly above the VaR of the day before. */
  function exceptions(rows) { return rows.map(function (r) { return -r.pnl > r.var_9900; }); }
  function rolling(flags, width) {
    var out = [], s = 0;
    flags.forEach(function (f, i) { s += f; if (i >= width) s -= flags[i - width]; out.push(i >= width - 1 ? s : null); });
    return out;
  }
  var VAR_MULT = [3, 3, 3, 3, 3, 3.4, 3.5, 3.65, 3.75, 3.85], ES_MULT = [1.5, 1.5, 1.5, 1.5, 1.5, 1.7, 1.76, 1.83, 1.88, 1.92];
  function basel(x) {
    return { zone: x <= 4 ? "green" : x <= 9 ? "yellow" : "red", varMult: x > 9 ? 4 : VAR_MULT[x], esMult: x > 9 ? 2 : ES_MULT[x] };
  }

  /* P(loss >= edge) at each lower bin edge, from counts plus the paths above the last bin. */
  function exceedance(counts, above, n) {
    var out = new Array(counts.length), s = above;
    for (var i = counts.length - 1; i >= 0; i--) { s += counts[i]; out[i] = s / n; }
    return out;
  }

  return { CLASSES: CLASSES, varRank: varRank, valueAtRisk: valueAtRisk, expectedShortfall: expectedShortfall, measure: measure,
    waterfall: waterfall, tailShares: tailShares, histogram: histogram, linear: linear, bilinear: bilinear,
    exceptions: exceptions, rolling: rolling, basel: basel, exceedance: exceedance };
})();
if (typeof module !== "undefined") module.exports = Model;
