/* Loads the repository's CSV and JSON outputs from data/. Over http(s) it fetches the files.
   Opened from disk, where browsers block fetch, it reads the same bytes from data/bundle.js. */
var Data = (function () {
  "use strict";
  function parseCsv(text) {
    var lines = text.trim().split("\n"), head = lines[0].split(",");
    return lines.slice(1).map(function (line) {
      var cells = line.split(","), row = {};
      if (cells.length !== head.length) throw new Error("bad row: " + line);
      head.forEach(function (h, i) { var v = cells[i]; row[h] = v !== "" && isFinite(v) ? Number(v) : v; });
      return row;
    });
  }
  function build(texts) {
    var d = {};
    Object.keys(texts).forEach(function (name) {
      var key = name.replace(/\.\w+$/, "");
      d[key] = /\.csv$/.test(name) ? parseCsv(texts[name]) : JSON.parse(texts[name]);
    });
    return d;
  }
  function get(name) {
    return fetch("data/" + name, { cache: "no-cache" }).then(function (r) {
      if (!r.ok) throw new Error("data/" + name + ": HTTP " + r.status);
      return r.text();
    });
  }
  function fromFiles() {
    return get("manifest.json").then(function (text) {
      var names = Object.keys(JSON.parse(text).files), texts = { "manifest.json": text };
      return Promise.all(names.map(function (n) { return get(n).then(function (t) { texts[n] = t; }); })).then(function () { return texts; });
    });
  }
  function fromBundle() {
    return new Promise(function (resolve, reject) {
      var s = document.createElement("script");
      s.src = "data/bundle.js";
      s.onload = function () { window.VERIRISK_BUNDLE ? resolve(window.VERIRISK_BUNDLE) : reject(new Error("data/bundle.js is empty")); };
      s.onerror = function () { reject(new Error("no data: run make dashboard-golden, or make dashboard after an engine run")); };
      document.head.appendChild(s);
    });
  }
  function load() {
    var first = location.protocol === "file:" ? fromBundle() : fromFiles().catch(fromBundle);
    return first.then(build);
  }
  return { load: load, build: build, parseCsv: parseCsv };
})();
if (typeof module !== "undefined") module.exports = Data;
