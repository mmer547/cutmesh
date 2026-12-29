// meshDict form: builds the form from window.MESHDICT_SCHEMA (generated from cutmesh/schema.py),
// keeps the meshDict being edited in `state`, and shows it as JSON with the problems found.
// No libraries, no network: STL and meshDict files are read in the browser only.
(function () {
  "use strict";
  var S = window.MESHDICT_SCHEMA, EXAMPLES = window.MESHDICT_EXAMPLES || {};
  var P = S.properties;
  var STORE = "cutmesh.meshdict.v1";

  // Text for controls and messages that are built by this script.
  var messages = {
    required: ["必須", "Required"],
    advanced: ["詳細", "Advanced"],
    defaultLabel: ["既定: ", "Default: "],
    unknownValue: ["{0}（不明な値）", "{0} (unknown value)"],
    rowName: ["{0} の名前", "{0} name"],
    solidName: ["solid 名", "Solid name"],
    patchName: ["パッチ名", "Patch name"],
    level: ["レベル", "Level"],
    removeRow: ["この行を消す", "Remove this row"],
    removeNamed: ["{0} を消す", "Remove {0}"],
    addRow: ["＋ 行を足す", "＋ Add row"],
    addSolids: ["＋ STL の solid をすべて足す", "＋ Add all STL solids"],
    allWalls: ["空欄: wall のパッチすべて", "Blank selects all wall patches"],
    commaSeparated: ["名前をカンマ区切りで", "Comma-separated names"],
    disableNull: [" null（無効）", " null (disabled)"],
    defaultOption: ["既定（{0}）", "Default ({0})"],
    unused: ["使わない", "Off"],
    useDefaults: ["true（既定値で使う）", "true (use defaults)"],
    customValues: ["値を指定する", "Set values"],
    perPatch: ["パッチごとに指定する", "Set per patch"],
    entryName: ["項目 {0}", "Entry {0}"],
    addEntry: ["＋ 項目を足す", "＋ Add entry"],
    blockName: ["ブロック {0}", "Block {0}"],
    addBlock: ["＋ ブロックを足す", "＋ Add block"],
    namedRegion: ["領域 {0}{1}", "Region {0}{1}"],
    addNamedRegion: ["＋ 領域を足す", "＋ Add region"],
    curvatureName: ["曲率 {0}", "Curvature {0}"],
    addPoint: ["＋ 点を足す", "＋ Add point"],
    pointName: ["点 {0}", "Point {0}"],
    distance: ["距離", "Distance"],
    faceName: ["{0} の面の名前", "Name of face {0}"],
    numbers: ["数をカンマ区切りで", "Comma-separated numbers"],
    enable: [" 使う", " Enable"],
    remove: ["消す", "Remove"],
    addZone: ["＋ 回転ゾーンを足す", "＋ Add rotating zone"],
    addRegion: ["＋ 細分化領域を足す", "＋ Add refinement region"],
    addBand: ["＋ 距離帯を足す", "＋ Add distance band"],
    zoneShape: ["ゾーンの形", "Zone shape"],
    shape: ["形:", "Shape"],
    cylinder: [" 円筒", " Cylinder"],
    closedSTL: [" 閉じた STL", " Closed STL"],
    zoneName: ["ゾーン {0}{1}", "Zone {0}{1}"],
    inParens: ["（{0}）", " ({0})"],
    regionName: ["領域 {0}", "Region {0}"],
    manual: ["マニュアル", "Manual"],
    allAdvanced: [
      "この欄の項目はすべて詳細な設定です（「詳細な設定も表示」で表示）。",
      "This section contains advanced settings. Select “Show advanced settings” to see them."
    ],
    hiddenAdvanced: ["ほかに詳細な設定が {0} 項目あります。", "Hidden advanced settings ({0})."],
    otherKeys: ["そのほかのキー", "Other keys"],
    extraKeysHelp: [
      "コメント（_ や // で始まるキー）と、cutmesh の知らないキーはそのまま書き出します: ",
      "Comments (keys starting with _ or //) and unknown keys are carried over as entered. "
    ],
    typeNames: [
      {"null": "null", "boolean": "true / false", "integer": "整数", "number": "数", "string": "文字列", "array": "リスト [...]", "object": "オブジェクト {...}"},
      {"null": "null", "boolean": "true / false", "integer": "an integer", "number": "a number", "string": "a string", "array": "a list [...]", "object": "an object {...}"}
    ],
    or: [" か ", " or "],
    badJSON: ["{0}: JSON として読めません", "{0} contains invalid JSON."],
    invalidType: ["{0} は{1}にしてください（いま {2}）", "{0} must be {1} (entered {2})."],
    invalidOption: ["{0} は {1} のどれかです（いま {2}）", "{0} must be one of {1} (entered {2})."],
    minimum: ["{0} は {1} 以上です（いま {2}）", "{0} must be at least {1} (entered {2})."],
    exclusiveMinimum: [
      "{0} は {1} より大きくしてください（いま {2}）",
      "{0} must be greater than {1} (entered {2})."
    ],
    maximum: ["{0} は {1} 以下です（いま {2}）", "{0} must be at most {1} (entered {2})."],
    exclusiveMaximum: ["{0} は {1} より小さくしてください（いま {2}）", "{0} must be less than {1} (entered {2})."],
    empty: ["{0} が空です", "{0} is empty."],
    length: ["{0} は {1} 個の数です", "{0} must contain {1} numbers."],
    missing: ["{0} が必要です", "{0} is required."],
    unknownKey: ["{0} は cutmesh の知らないキーです（無視されます）", "cutmesh ignores unknown key {0}."],
    zeroLength: [
      "{0}: point1 と point2 が同じです（軸の長さが 0）",
      "{0} has identical endpoints (zero-length axis)."
    ],
    zoneGeometry: [
      "{0}: cylinder か stl のどちらか一方を書きます",
      "{0} requires exactly one of cylinder and stl."
    ],
    duplicateZone: ["{0}: ゾーン名 {1} が重複しています", "{0} has a duplicate zone name, {1}."],
    zeroAxis: ["{0}.axis が 0 ベクトルです", "{0}.axis must be a nonzero vector."],
    amiNeedsConforming: [
      "{0}: \"ami\": true は \"conforming\": false と一緒に使えません",
      "{0} cannot use \"ami\": true with \"conforming\": false."
    ],
    coreAndBlocks: [
      "baseMesh: core と blocks は両方書くか、両方書かないかです",
      "Specify both baseMesh core and blocks, or omit both."
    ],
    automaticOnly: [
      "baseMesh: rOuter と cellSize は自動配置（core と blocks なし）のときだけ使えます",
      "baseMesh rOuter and cellSize require automatic layout. Omit core and blocks to use them."
    ],
    ignoredBaseMesh: [
      "baseMesh: type が cylindrical でないので、ほかの値は使われません",
      "The other baseMesh settings apply only when type is cylindrical."
    ],
    nzWins: [
      "baseMesh: nz と dz の両方があるときは nz が使われます",
      "baseMesh uses nz when both nz and dz are set."
    ],
    unknownSolid: [
      "{0} の {1} は STL の solid にありません（無視されます）",
      "cutmesh ignores {1} in {0} because that solid is missing from the STL."
    ],
    amiDialect: [
      "スライディングメッシュ（ami）は openfoam の書き方を選べます（既定は com = openfoam.com）",
      "Choose an openfoam dialect for sliding meshes (ami). The default is com for openfoam.com."
    ],
    valid: ["問題は見つかりませんでした", "No issues found"],
    downloadWithErrors: ["エラーがありますが、書き出せます", "Download is available despite validation errors"],
    stlHeaderMissing: ["STL ではありません（84 バイトのヘッダーがない）", "Invalid STL. The 84-byte header is missing."],
    stlTruncated: ["バイナリ STL が途中で切れています", "The binary STL is truncated."],
    stlNoTriangles: ["三角形がありません", "The STL contains no triangles."],
    binary: ["バイナリ", "Binary"],
    file: ["ファイル", "File"],
    stlSummary: ["（{0}、{1} 三角形）", " ({0}, {1} triangles)"],
    solids: ["solid（パッチ）", "Solids (patches)"],
    binarySolids: ["（バイナリ STL は solid が 1 つだけ）", " (Binary STL has just one solid)"],
    bounds: ["外接箱", "Bounding box"],
    boundsSeparator: ["] 〜 [", "] to ["],
    dimensions: ["大きさ", "Dimensions"],
    levelZero: ["レベル 0 の格子", "Level 0 grid"],
    cells: [" セル", " cells"],
    bboxEstimate: [
      "（外接箱いっぱいの数。STL の外は捨てられ、細分化で増えます）",
      " (Full bounding box before STL clipping and refinement)"
    ],
    sizeSuggestions: ["baseCellSize の目安: ", "Suggested baseCellSize values "],
    longestEdge: ["最長辺の 1/{0}", "1/{0} of the longest edge"],
    loadedSTL: ["読み込んだ STL", "Loaded STL"],
    close: ["閉じる", "Close"],
    closeSTL: ["STL の情報を閉じる", "Close STL information"],
    fileBadJSON: ["{0}: JSON として読めません: {1}", "Could not read {0} as JSON. {1}"],
    fileNotObject: [
      "{0}: meshDict は JSON のオブジェクト {...} です",
      "{0} must contain a meshDict JSON object {...}."
    ],
    replaceExample: ["いまの入力を例題 {0} で置き換えますか？", "Replace your current settings with {0}?"],
    clearConfirm: ["入力をすべて消しますか？", "Clear all settings?"],
    copied: ["コピーしました", "Copied"],
    copy: ["コピー", "Copy"],
  };
  var language = document.documentElement.lang === "en" ? 1 : 0;
  var ui = {};
  Object.keys(messages).forEach(function (key) { ui[key] = messages[key][language]; });

  function msg(template) {
    var args = arguments;
    return template.replace(/\{(\d+)\}/g, function (_, index) { return args[Number(index) + 1]; });
  }

  var state = {};            // the meshDict being edited (only keys the user set)
  var stl = null;            // {file, format, solids (by domain as it is), ntri, lo, hi, parts}
  var showAdvanced = false, withDefaults = false;

  // ---------------------------------------------------------------- small helpers
  function el(tag, attrs) {
    var e = document.createElement(tag);
    if (attrs) {
      for (var k in attrs) {
        var v = attrs[k];
        if (v == null || v === false) continue;
        if (k === "text") e.textContent = v;
        else if (k === "class") e.className = v;
        else if (k.slice(0, 2) === "on") e.addEventListener(k.slice(2), v);
        else e.setAttribute(k, v === true ? "" : v);
      }
    }
    for (var i = 2; i < arguments.length; i++) {
      var c = arguments[i];
      if (c == null || c === false) continue;
      if (Array.isArray(c)) c.forEach(function (x) { if (x) e.appendChild(x); });
      else e.appendChild(typeof c === "string" ? document.createTextNode(c) : c);
    }
    return e;
  }
  function types(p) { return Array.isArray(p.type) ? p.type : [p.type]; }
  function isObj(v) { return v !== null && typeof v === "object" && !Array.isArray(v); }
  function isComment(k) { return k.charAt(0) === "_" || k.slice(0, 2) === "//"; }
  function clone(v) { return v === undefined ? undefined : JSON.parse(JSON.stringify(v)); }
  function same(a, b) { return JSON.stringify(a) === JSON.stringify(b); }
  function show(v) { return v === undefined ? "" : JSON.stringify(v); }
  function pathName(path) {
    return path.map(function (k, i) {
      return typeof k === "number" ? "[" + k + "]" : (i ? "." : "") + k;
    }).join("");
  }
  function getAt(path) {
    var v = state;
    for (var i = 0; i < path.length; i++) {
      if (v == null || typeof v !== "object") return undefined;
      v = v[path[i]];
    }
    return v;
  }
  function setAt(path, val) {
    var v = state;
    for (var i = 0; i < path.length - 1; i++) {
      if (v[path[i]] == null || typeof v[path[i]] !== "object") {
        v[path[i]] = typeof path[i + 1] === "number" ? [] : {};
      }
      v = v[path[i]];
    }
    var last = path[path.length - 1];
    if (val === undefined) {
      if (Array.isArray(v)) v.splice(last, 1); else delete v[last];
    } else {
      v[last] = val;
    }
  }
  // "0.01" -> 0.01, "" -> undefined, "abc" -> "abc" (kept, so that the check reports it)
  function parseNum(s) {
    s = s.trim();
    if (s === "") return undefined;
    if (/^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/.test(s)) return Number(s);
    return s;
  }
  function fmtNum(x) {
    if (!isFinite(x)) return String(x);
    var a = Math.abs(x);
    return a !== 0 && (a < 1e-3 || a >= 1e6) ? x.toExponential(3) : String(+x.toPrecision(6));
  }

  // ---------------------------------------------------------------- changes
  var saveTimer = null;
  function saveState() {
    clearTimeout(saveTimer);
    saveTimer = null;
    try { localStorage.setItem(STORE, JSON.stringify(state)); } catch (e) { /* storage off */ }
  }
  function changed() {
    update();
    clearTimeout(saveTimer);
    saveTimer = setTimeout(saveState, 300);
  }
  window.addEventListener("pagehide", function () { if (saveTimer !== null) saveState(); });
  function rerender() { render(); changed(); }

  // ---------------------------------------------------------------- form
  function visible(p, path) {
    return showAdvanced || !p["x-advanced"] || getAt(path) !== undefined;
  }

  function label(key, p, required) {
    return el("div", { class: "mdf-label" },
      el("code", { text: key }),
      required ? el("span", { class: "mdf-req", text: ui.required }) : null,
      p["x-advanced"] ? el("span", { class: "mdf-adv", text: ui.advanced }) : null);
  }
  function help(p) {
    var bits = [p.description || ""];
    if (p["x-unit"] && p["x-unit"] !== "1") bits.push("［" + p["x-unit"] + "］");
    var t = el("div", { class: "mdf-help" }, bits.join(" "));
    if ("default" in p && !(isObj(p.default) && !Object.keys(p.default).length) &&
        !(Array.isArray(p.default) && !p.default.length)) {
      t.appendChild(el("span", { class: "mdf-default" }, ui.defaultLabel, el("code", { text: show(p.default) })));
    }
    return t;
  }
  function row(key, p, path, required, input) {
    return el("div", { class: "mdf-field", "data-path": pathName(path) },
      label(key, p, required), el("div", { class: "mdf-input" }, input), help(p));
  }

  function textInput(path, p, opts) {
    opts = opts || {};
    var v = getAt(path);
    return el("input", {
      type: "text", class: "mdf-text" + (opts.num ? " mdf-num" : ""),
      inputmode: opts.num ? "decimal" : null, list: opts.list || null,
      value: v === undefined || v === null ? "" : (typeof v === "string" ? v : String(v)),
      placeholder: opts.placeholder != null ? opts.placeholder :
        ("default" in p && p.default !== null && typeof p.default !== "object" ? String(p.default) : ""),
      "aria-label": pathName(path),
      oninput: function (e) {
        var s = e.target.value;
        setAt(path, opts.num ? parseNum(s) : (s === "" ? undefined : s));
        changed();
      }
    });
  }

  function selectInput(path, p, options) {
    // options: [[value, label]]; the first option (value undefined) keeps the default
    var v = getAt(path);
    var sel = el("select", {
      "aria-label": pathName(path),
      onchange: function (e) {
        var o = options[e.target.selectedIndex];
        setAt(path, clone(o[0]));
        changed();
      }
    });
    var found = false;
    options.forEach(function (o, i) {
      var opt = el("option", { text: o[1] });
      if ((v === undefined && o[0] === undefined) || (v !== undefined && same(v, o[0]))) {
        opt.selected = true; found = true;
      }
      sel.appendChild(opt);
    });
    if (!found && v !== undefined) {        // a value the list does not have (from a loaded file)
      options.push([v, msg(ui.unknownValue, show(v))]);
      sel.appendChild(el("option", { text: msg(ui.unknownValue, show(v)), selected: true }));
    }
    return sel;
  }

  function vecInput(path, p, n) {
    var v = getAt(path);
    var box = el("div", { class: "mdf-vec" });
    var names = n === 3 ? ["x", "y", "z"] : ["z0", "z1"];
    var dflt = Array.isArray(p.default) ? p.default : null;
    for (var i = 0; i < n; i++) {
      (function (i) {
        box.appendChild(el("input", {
          type: "text", class: "mdf-text mdf-num", inputmode: "decimal",
          "aria-label": pathName(path) + " " + names[i], placeholder: dflt ? String(dflt[i]) : names[i],
          value: Array.isArray(v) && v[i] !== undefined && v[i] !== null ? String(v[i]) : "",
          oninput: function () {
            var vals = Array.prototype.map.call(box.querySelectorAll("input"), function (x) {
              return parseNum(x.value);
            });
            setAt(path, vals.every(function (x) { return x === undefined; }) ? undefined :
              vals.map(function (x) { return x === undefined ? null : x; }));
            changed();
          }
        }));
      })(i);
    }
    return box;
  }

  function jsonInput(path, p) {
    var v = getAt(path);
    var ta = el("textarea", {
      class: "mdf-textarea", rows: 4, spellcheck: "false", "aria-label": pathName(path),
      placeholder: p.type === "array" ? '[{"rOuter": 0.06, "nr": 2}]' : '{"halfWidth": 0.0375, "n": 6}',
      oninput: function () {
        var s = ta.value.trim();
        if (s === "") { setAt(path, undefined); ta.classList.remove("mdf-bad"); changed(); return; }
        try { setAt(path, JSON.parse(s)); ta.classList.remove("mdf-bad"); }
        catch (e) { setAt(path, { "!json": s }); ta.classList.add("mdf-bad"); }
        changed();
      }
    });
    ta.value = v === undefined ? "" : (isObj(v) && "!json" in v ? v["!json"] : JSON.stringify(v));
    return ta;
  }

  // the solids before patchNames: the STL's, and with externalFlow the faces of the box
  // (externalFlow.names); cutmesh renames them all by patchNames (external.domain_solids)
  function solidNames() {
    var out = [], seen = {};
    function add(n) { if (n && !seen[n]) { seen[n] = true; out.push(n); } }
    (stl ? stl.solids : []).forEach(add);
    var ef = state.externalFlow;
    if (isObj(ef)) {
      var nm = isObj(ef.names) ? ef.names : {};
      ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"].forEach(function (f) {
        add(typeof nm[f] === "string" && nm[f] ? nm[f] : f);
      });
    }
    return out;
  }

  // the patch names the other keys use: those solids after patchNames (solids given one name
  // make one patch)
  function patchNames() {
    var out = [], seen = {};
    var pn = isObj(state.patchNames) ? state.patchNames : {};
    solidNames().forEach(function (s) {
      var n = typeof pn[s] === "string" && pn[s].trim() ? pn[s].trim() : s;
      if (!seen[n]) { seen[n] = true; out.push(n); }
    });
    return out;
  }

  // buttons, one per name, pressed when the name is in use: the same row of buttons for every
  // key that names patches (lists and patch name -> value)
  function chipRow(names, isOn, toggle) {
    var box = el("div", { class: "mdf-chips" });
    names.forEach(function (n) {
      box.appendChild(el("button", {
        type: "button", class: "mdf-chip", "aria-pressed": isOn(n) ? "true" : "false",
        onclick: function () { toggle(n); }
      }, n));
    });
    return box;
  }

  // patch name -> value: surfaceRefinement, featureRefinement (solidLevels), patchTypes
  // (solidTypes), patchGroups (solidGroups: a list of group names), and solid name -> patch name
  // (patchNames: solidNames, keyed by the solids before renaming)
  function mapInput(path, p, widget) {
    var box = el("div", { class: "mdf-map" });
    var levels = widget === "solidLevels", groups = widget === "solidGroups", renames = widget === "solidNames";
    function candidates() { return renames ? solidNames() : patchNames(); }
    function initial(cur, k) {
      if (levels) return "default" in cur && typeof cur["default"] === "number" ? cur["default"] : 1;
      if (groups) return [];
      if (renames) return k;
      return "patch";
    }
    function shown(v) {
      if (v === undefined) return "";
      return groups && Array.isArray(v) ? v.join(", ") : String(v);
    }
    function parse(text) {
      if (levels) { var n = parseNum(text); return n === undefined ? "" : n; }
      if (groups) return text.split(",").map(function (x) { return x.trim(); }).filter(Boolean);
      return text.trim();
    }
    // a new patch name changes the buttons of the other keys: draw the form again once the
    // name is complete (on change, not on every key)
    function settled() { if (renames) rerender(); else changed(); }
    function draw() {
      box.textContent = "";
      var m = getAt(path) || {};
      var cand = candidates();
      if (cand.length) {
        box.appendChild(chipRow(cand, function (n) { return n in m; }, function (n) {
          var cur = getAt(path) || {};
          if (n in cur) delete cur[n]; else cur[n] = initial(cur, n);
          setAt(path, Object.keys(cur).length ? cur : undefined); draw(); settled();
        }));
      }
      Object.keys(m).forEach(function (k) {
        var name = el("input", {
          type: "text", class: "mdf-text", value: k, "aria-label": msg(ui.rowName, pathName(path)),
          placeholder: ui.solidName,
          onchange: function (e) {
            var nk = e.target.value.trim();
            var cur = getAt(path) || {};
            if (!nk || nk === k || nk in cur) { e.target.value = k; return; }
            var out = {};
            Object.keys(cur).forEach(function (kk) { out[kk === k ? nk : kk] = cur[kk]; });
            setAt(path, out); draw(); settled();
          }
        });
        var val = el("input", {
          type: "text", class: "mdf-text" + (levels ? " mdf-num" : ""),
          inputmode: levels ? "numeric" : null,
          list: widget === "solidTypes" ? "mdf-ptypes" : null,
          placeholder: levels ? ui.level : groups ? ui.commaSeparated : renames ? ui.patchName : "wall",
          value: shown(m[k]), "aria-label": pathName(path) + "." + k,
          oninput: function (e) {
            var cur = getAt(path) || {};
            cur[k] = parse(e.target.value);
            setAt(path, cur); changed();
          },
          onchange: function () { if (renames) rerender(); }
        });
        var del = el("button", {
          type: "button", class: "mdf-x", title: ui.removeRow, "aria-label": msg(ui.removeNamed, k),
          onclick: function () {
            var cur = getAt(path) || {};
            delete cur[k];
            setAt(path, Object.keys(cur).length ? cur : undefined); draw(); settled();
          }
        }, "×");
        box.appendChild(el("div", { class: "mdf-maprow" + (groups ? " mdf-wide" : "") }, name, val, del));
      });
      // a name that is not a button: "default", a pair of solids, or any name without an STL
      var add = el("div", { class: "mdf-mapadd" },
        el("button", {
          type: "button", class: "mdf-link", onclick: function () {
            var cur = getAt(path) || {};
            var nk = levels && !("default" in cur) ? "default" : "", i = 1;
            if (!nk) {
              var unused = candidates().filter(function (s) { return !(s in cur); });
              nk = unused.length ? unused[0] : "patch";
              while (nk in cur) nk = "patch" + (i++);
            }
            cur[nk] = initial(cur, nk);
            setAt(path, cur); draw(); settled();
            var ins = box.querySelectorAll(".mdf-maprow input");
            if (ins.length) ins[ins.length - 2].focus();
          }
        }, ui.addRow));
      if (levels && cand.length) {
        var missing = cand.filter(function (s) { return !(s in m); });
        if (missing.length) {
          add.appendChild(el("button", {
            type: "button", class: "mdf-link", onclick: function () {
              var cur = getAt(path) || {};
              if (!("default" in cur)) cur["default"] = 1;
              missing.forEach(function (s) { cur[s] = cur["default"]; });
              setAt(path, cur); draw(); changed();
            }
          }, ui.addSolids));
        }
      }
      box.appendChild(add);
    }
    draw();
    return box;
  }

  // a list of names: patches (solidList: nonRotatingPatches, addLayers.patches, the patches of
  // distanceRefinement and curvatureRefinement) with a button per patch, or STL files (stlList:
  // externalFlow.bodies) typed in
  function listInput(path, p, files) {
    var v = getAt(path);
    var box = el("div", { class: "mdf-list" });
    function current() {
      return inp.value.split(",").map(function (s) { return s.trim(); }).filter(Boolean);
    }
    var inp = el("input", {
      type: "text", class: "mdf-text", "aria-label": pathName(path),
      placeholder: files ? "body.stl" : p.default === null ? ui.allWalls : ui.commaSeparated,
      value: Array.isArray(v) ? v.join(", ") : "",
      oninput: function () { sync(); }
    });
    function sync() {
      var names = current();
      setAt(path, names.length ? names : undefined);
      changed(); chips();
    }
    var chipBox = el("div");
    function chips() {
      chipBox.textContent = "";
      var cand = files ? [] : patchNames();
      if (!cand.length) return;
      chipBox.appendChild(chipRow(cand, function (n) { return current().indexOf(n) >= 0; }, function (n) {
        var names = current(), i = names.indexOf(n);
        if (i >= 0) names.splice(i, 1); else names.push(n);
        inp.value = names.join(", "); sync();
      }));
    }
    box.appendChild(inp); box.appendChild(chipBox); chips();
    return box;
  }

  // externalFlow.names: a name per face of the box (empty: the face keeps its own name)
  function boxNamesInput(path) {
    var box = el("div", { class: "mdf-map" });
    ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"].forEach(function (f) {
      var m = getAt(path) || {};
      box.appendChild(el("div", { class: "mdf-maprow" },
        el("code", { class: "mdf-rowkey", text: f }),
        el("input", {
          type: "text", class: "mdf-text", placeholder: f, value: typeof m[f] === "string" ? m[f] : "",
          "aria-label": msg(ui.faceName, f),
          oninput: function (e) {
            var cur = getAt(path) || {}, v = e.target.value.trim();
            if (v) cur[f] = v; else delete cur[f];
            setAt(path, Object.keys(cur).length ? cur : undefined); changed();
          },
          // the face names are patch names: draw the patch buttons again once the name is done
          onchange: function () { rerender(); }
        })));
    });
    return box;
  }

  // a list of rows of numbers: the points of a line (3 per row) or the [distance, level] pairs
  // of a distance band (2 per row)
  function rowsInput(path, n) {
    var box = el("div", { class: "mdf-map" });
    var heads = n === 3 ? ["x", "y", "z"] : [ui.distance, ui.level];
    function draw() {
      box.textContent = "";
      var a = getAt(path);
      if (!Array.isArray(a)) a = [];
      a.forEach(function (r, i) {
        var cells = el("div", { class: "mdf-vec" + (n === 2 ? " mdf-pair" : "") });
        for (var j = 0; j < n; j++) {
          (function (j) {
            cells.appendChild(el("input", {
              type: "text", class: "mdf-text mdf-num", inputmode: "decimal", placeholder: heads[j],
              value: Array.isArray(r) && r[j] !== undefined && r[j] !== null ? String(r[j]) : "",
              "aria-label": pathName(path) + "[" + i + "] " + heads[j],
              oninput: function (e) {
                var cur = getAt(path);
                if (!Array.isArray(cur[i])) cur[i] = [];
                var v = parseNum(e.target.value);
                cur[i][j] = v === undefined ? null : v;
                setAt(path, cur); changed();
              }
            }));
          })(j);
        }
        var name = n === 3 ? msg(ui.pointName, i + 1) : String(i + 1);
        box.appendChild(el("div", { class: "mdf-rowline" }, cells, el("button", {
          type: "button", class: "mdf-x", title: ui.removeRow, "aria-label": msg(ui.removeNamed, name),
          onclick: function () {
            var cur = getAt(path); cur.splice(i, 1);
            setAt(path, cur.length ? cur : undefined); draw(); changed();
          }
        }, "×")));
      });
      box.appendChild(el("div", { class: "mdf-mapadd" }, el("button", {
        type: "button", class: "mdf-link", onclick: function () {
          var cur = getAt(path); if (!Array.isArray(cur)) cur = [];
          var row = []; for (var j = 0; j < n; j++) row.push(null);
          cur.push(row);
          if (n === 3 && cur.length < 2) cur.push(row.slice());      // a line needs two points
          setAt(path, cur); draw(); changed();
          var ins = box.querySelectorAll("input");
          if (ins.length) ins[ins.length - n].focus();
        }
      }, n === 3 ? ui.addPoint : ui.addRow)));
    }
    draw();
    return box;
  }

  // numbers, comma-separated (baseMesh.blocks[].radii)
  function numListInput(path, p) {
    var v = getAt(path);
    return el("input", {
      type: "text", class: "mdf-text", placeholder: ui.numbers, "aria-label": pathName(path),
      value: Array.isArray(v) ? v.join(", ") : "",
      oninput: function (e) {
        var parts = e.target.value.split(",").map(function (x) { return x.trim(); }).filter(Boolean);
        var nums = parts.map(function (x) { var n = parseNum(x); return n === undefined ? x : n; });
        setAt(path, nums.length ? nums : undefined); changed();
      }
    });
  }

  // patch name -> settings (addLayers.patchLayers): a button per patch adds or removes its
  // settings, each a card with the fields of one patch
  function patchSettingsInput(key, p, path) {
    var wrap = el("div", { class: "mdf-field mdf-listfield", "data-path": pathName(path) });
    wrap.appendChild(el("div", { class: "mdf-subhead" }, label(key, p, false)));
    wrap.appendChild(help(p));
    var m = getAt(path) || {};
    var cand = patchNames();
    if (cand.length) {
      wrap.appendChild(chipRow(cand, function (n) { return n in m; }, function (n) {
        var cur = getAt(path) || {};
        if (n in cur) delete cur[n]; else cur[n] = {};
        setAt(path, Object.keys(cur).length ? cur : undefined); rerender();
      }));
    }
    Object.keys(m).forEach(function (k) {
      if (isComment(k)) return;
      var card = el("div", { class: "mdf-card" });
      card.appendChild(el("div", { class: "mdf-cardhead" }, el("strong", { text: k }),
        el("button", {
          type: "button", class: "mdf-x", title: ui.remove, "aria-label": msg(ui.removeNamed, k),
          onclick: function () {
            var cur = getAt(path) || {}; delete cur[k];
            setAt(path, Object.keys(cur).length ? cur : undefined); rerender();
          }
        }, "×")));
      if (!isObj(m[k])) { var cur = getAt(path); cur[k] = {}; setAt(path, cur); }
      fields(p.additionalProperties.properties, path.concat([k]), [], card);
      wrap.appendChild(card);
    });
    // a patch that is not a button (no STL read yet): typed in
    var name = el("input", { type: "text", class: "mdf-text", placeholder: ui.patchName, "aria-label": msg(ui.rowName, pathName(path)) });
    wrap.appendChild(el("div", { class: "mdf-mapadd" }, name, el("button", {
      type: "button", class: "mdf-link", onclick: function () {
        var n = name.value.trim(); if (!n) { name.focus(); return; }
        var cur = getAt(path) || {}; if (!(n in cur)) cur[n] = {};
        setAt(path, cur); rerender();
      }
    }, ui.addRow)));
    return wrap;
  }

  // a nullable number whose default is not null: input + "null" switch
  function nullableNum(path, p) {
    var v = getAt(path);
    var box = el("div", { class: "mdf-inline" });
    var inp = textInput(path, p, { num: true });
    var cb = el("input", {
      type: "checkbox", checked: v === null,
      onchange: function (e) {
        inp.disabled = e.target.checked;
        if (e.target.checked) { inp.value = ""; setAt(path, null); } else setAt(path, undefined);
        changed();
      }
    });
    inp.disabled = v === null;
    box.appendChild(inp);
    box.appendChild(el("label", { class: "mdf-check" }, cb, ui.disableNull));
    return box;
  }

  // one surface file, or several separated by commas (domain: one file per boundary, a list).
  // A list stays a list, one file too (["inlet.stl"] names its patch by the file, "inlet.stl"
  // by the solid in it), until the field is cleared; a comma makes one
  function filesInput(path) {
    var v = getAt(path), list = Array.isArray(v);
    return el("input", {
      type: "text", class: "mdf-text", "aria-label": pathName(path), placeholder: "model.stl",
      value: list ? v.join(", ") : v === undefined || v === null ? "" : String(v),
      oninput: function () {
        var names = this.value.split(",").map(function (s) { return s.trim(); }).filter(Boolean);
        if (!names.length) list = false;
        else if (names.length > 1 || this.value.indexOf(",") >= 0) list = true;
        setAt(path, !names.length ? undefined : list ? names : names[0]);
        changed();
      }
    });
  }

  function scalarField(key, p, path, required) {
    var t = types(p), w = p["x-widget"];
    if (w === "vec3") return row(key, p, path, required, vecInput(path, p, 3));
    if (w === "numList") return row(key, p, path, required, numListInput(path, p));
    if (t[0] === "array" && p.items && p.items.type === "number" && p.minItems && p.minItems === p.maxItems) {
      return row(key, p, path, required, vecInput(path, p, p.minItems));
    }
    if (w === "solidLevels" || w === "solidTypes" || w === "solidGroups" || w === "solidNames") {
      return row(key, p, path, required, mapInput(path, p, w));
    }
    if (w === "solidList" || w === "stlList") return row(key, p, path, required, listInput(path, p, w === "stlList"));
    if (w === "boxNames") return row(key, p, path, required, boxNamesInput(path));
    if (w === "points") return row(key, p, path, required, rowsInput(path, 3));
    if (w === "pairs") return row(key, p, path, required, rowsInput(path, 2));
    if (w === "json") return row(key, p, path, required, jsonInput(path, p));
    if (w === "stl" && t.indexOf("array") >= 0) return row(key, p, path, required, filesInput(path));
    if (w === "stl") return row(key, p, path, required, textInput(path, p, { placeholder: "model.stl" }));
    if (p["enum"]) {
      var opts = [[undefined, msg(ui.defaultOption, show(p.default))]];
      p["enum"].forEach(function (x) { opts.push([x, typeof x === "string" ? x : show(x)]); });
      return row(key, p, path, required, selectInput(path, p, opts));
    }
    if (t[0] === "boolean" && t.length === 1) {
      return row(key, p, path, required, selectInput(path, p, [
        [undefined, msg(ui.defaultOption, show(p.default))], [true, "true"], [false, "false"]]));
    }
    if (t.indexOf("number") >= 0 || t.indexOf("integer") >= 0) {
      if (t.indexOf("null") >= 0 && p.default !== null && "default" in p) {
        return row(key, p, path, required, nullableNum(path, p));
      }
      return row(key, p, path, required, textInput(path, p, { num: true }));
    }
    return row(key, p, path, required, textInput(path, p));
  }

  function fields(props, path, required, box) {
    Object.keys(props).forEach(function (k) {
      var p = props[k], sub = path.concat([k]);
      if (!visible(p, sub)) return;
      box.appendChild(field(k, p, sub, required.indexOf(k) >= 0));
    });
    return box;
  }

  // an object that may be left out: a switch, then its fields.  null (allowed for addLayers,
  // baseMesh, ...) means off as well, and stays null until the switch is used: {} would turn
  // the setting on with its defaults
  function optionalObject(key, p, path, required) {
    var v = getAt(path);
    var on = isObj(v);
    var t = types(p);
    var wrap = el("div", { class: "mdf-field mdf-sub", "data-path": pathName(path) });
    var head = el("div", { class: "mdf-subhead" }, label(key, p, required));
    if (t.indexOf("boolean") >= 0) {        // autoGapRefinement: off / true / settings
      var modes = [[undefined, ui.unused], [true, ui.useDefaults], [{}, ui.customValues]];
      if (t.indexOf("array") >= 0 && p.items) modes.push([[{ cellsAcross: 3 }], ui.perPatch]);
      var cur = v === undefined || v === null ? 0 : v === true ? 1 : isObj(v) ? 2 :
        Array.isArray(v) && modes.length > 3 ? 3 : -1;
      var sel = el("select", { "aria-label": pathName(path), onchange: function (e) {
        var i = e.target.selectedIndex;
        if (i < modes.length) { setAt(path, clone(modes[i][0])); rerender(); }
      } });
      modes.forEach(function (m, i) { sel.appendChild(el("option", { text: m[1], selected: i === cur })); });
      if (cur < 0) sel.appendChild(el("option", { text: msg(ui.unknownValue, show(v)), selected: true }));
      head.appendChild(sel);
      on = isObj(v);
    } else if (!required) {
      head.appendChild(el("label", { class: "mdf-check" }, el("input", {
        type: "checkbox", checked: on,
        onchange: function (e) { setAt(path, e.target.checked ? {} : undefined); rerender(); }
      }), ui.enable));
    }
    wrap.appendChild(head);
    wrap.appendChild(help(p));
    if (Array.isArray(v) && p.items && p.items.properties) {
      wrap.appendChild(objectList(key, p, path, true));
      return wrap;
    }
    if (on || required) {
      if (!isObj(getAt(path))) setAt(path, {});      // required: always an object
      wrap.appendChild(fields(p.properties, path, p.required || [], el("div", { class: "mdf-subbody" })));
    }
    return wrap;
  }

  // what each list of objects calls its items, its add button and what a new item holds
  var LISTS = {
    rotatingZones: [function (z, i) { return msg(ui.zoneName, i + 1, isObj(z) && z.name ? msg(ui.inParens, z.name) : ""); },
      "addZone", function (a) { return { name: "rotor" + (a.length ? a.length : ""), cylinder: {} }; }],
    refinementRegions: [function (r, i) { return msg(ui.regionName, i + 1); },
      "addRegion", function () { return { cylinder: {}, level: 1 }; }],
    distanceRefinement: [function (r, i) { return String(i + 1); },
      "addBand", function () { return { patches: [], levels: [] }; }],
    curvatureRefinement: [function (r, i) { return msg(ui.curvatureName, i + 1); },
      "addEntry", function () { return { angle: 10, maxLevel: 2 }; }],
    regions: [function (r, i) { return msg(ui.namedRegion, i + 1, isObj(r) && r.name ? msg(ui.inParens, r.name) : ""); },
      "addNamedRegion", function (a) { return { name: "solid" + (a.length + 1) }; }],
    blocks: [function (r, i) { return msg(ui.blockName, i + 1); }, "addBlock", function () { return {}; }],
    autoGapRefinement: [function (r, i) { return msg(ui.entryName, i + 1); },
      "addEntry", function () { return { cellsAcross: 3 }; }]
  };

  // bare: only the items and the add button (autoGapRefinement's list, under its own heading)
  function objectList(key, p, path, bare) {
    var spec = LISTS[key] || [function (r, i) { return msg(ui.entryName, i + 1); }, "addEntry", function () { return {}; }];
    var itemTitle = spec[0];
    var wrap = el("div", { class: bare ? "mdf-subbody" : "mdf-field mdf-listfield", "data-path": bare ? null : pathName(path) });
    if (!bare) {
      wrap.appendChild(el("div", { class: "mdf-subhead" }, label(key, p, false)));
      wrap.appendChild(help(p));
    }
    var arr = getAt(path);
    if (!Array.isArray(arr)) arr = [];
    arr.forEach(function (item, i) {
      var ip = path.concat([i]);
      var card = el("div", { class: "mdf-card" });
      var title = itemTitle(item, i);
      card.appendChild(el("div", { class: "mdf-cardhead" }, el("strong", { text: title }),
        el("button", {
          type: "button", class: "mdf-x", title: ui.remove, "aria-label": msg(ui.removeNamed, title),
          onclick: function () {
            var a = getAt(path); a.splice(i, 1);
            setAt(path, a.length ? a : undefined); rerender();
          }
        }, "×")));
      if (key === "rotatingZones") card.appendChild(zoneShape(ip));
      var props = {};
      Object.keys(p.items.properties).forEach(function (k) {
        if (key === "rotatingZones") {
          var useStl = isObj(item) && "stl" in item;
          if (k === "cylinder" && useStl) return;
          if ((k === "stl" || k === "origin" || k === "axis") && !useStl) return;
        }
        props[k] = p.items.properties[k];
      });
      var req = (p.items.required || []).slice();
      if (key === "rotatingZones") req.push(isObj(item) && "stl" in item ? "stl" : "cylinder");
      fields(props, ip, req, card);
      wrap.appendChild(card);
    });
    wrap.appendChild(el("button", {
      type: "button", class: "btn mdf-small", onclick: function () {
        var a = getAt(path); if (!Array.isArray(a)) a = [];
        a.push(spec[2](a));
        setAt(path, a); rerender();
      }
    }, ui[spec[1]]));
    return wrap;
  }

  function zoneShape(ip) {
    var item = getAt(ip) || {};
    var useStl = "stl" in item;
    var name = "shape-" + ip.join("-");
    function pick(stlMode) {
      var cur = getAt(ip) || {};
      if (stlMode) { delete cur.cylinder; if (!("stl" in cur)) cur.stl = ""; }
      else { delete cur.stl; delete cur.origin; delete cur.axis; if (!("cylinder" in cur)) cur.cylinder = {}; }
      setAt(ip, cur); rerender();
    }
    return el("div", { class: "mdf-shape", role: "radiogroup", "aria-label": ui.zoneShape },
      el("span", { class: "mdf-shape-label", text: ui.shape }),
      el("label", { class: "mdf-check" }, el("input", { type: "radio", name: name, checked: !useStl,
        onchange: function () { pick(false); } }), ui.cylinder),
      el("label", { class: "mdf-check" }, el("input", { type: "radio", name: name, checked: useStl,
        onchange: function () { pick(true); } }), ui.closedSTL));
  }

  function field(key, p, path, required) {
    var t = types(p);
    if (p["x-widget"] === "json") return scalarField(key, p, path, required);
    if (p["x-widget"] === "patchSettings") return patchSettingsInput(key, p, path);
    if (t[0] === "array" && p.items && p.items.type === "object" && p.items.properties) {
      return objectList(key, p, path);
    }
    if (t.indexOf("object") >= 0 && p.properties) {
      return optionalObject(key, p, path, required);
    }
    return scalarField(key, p, path, required);
  }

  function render() {
    var form = document.getElementById("mdf-form");
    form.textContent = "";
    S["x-groups"].forEach(function (g) {
      var keys = Object.keys(P).filter(function (k) { return P[k]["x-group"] === g.key; });
      var sec = el("section", { class: "mdf-group", id: "g-" + g.key },
        el("h2", {}, g.title, " ", el("a", { class: "mdf-doc", href: "manual.html#" + g.doc, text: ui.manual })));
      var shown = 0, hidden = 0;
      keys.forEach(function (k) {
        if (!visible(P[k], [k])) { hidden++; return; }
        sec.appendChild(field(k, P[k], [k], S.required.indexOf(k) >= 0));
        shown++;
      });
      if (!shown) {
        sec.appendChild(el("p", { class: "mdf-hidden-note" },
          ui.allAdvanced));
      } else if (hidden) {
        sec.appendChild(el("p", { class: "mdf-hidden-note" },
          msg(ui.hiddenAdvanced, hidden)));
      }
      form.appendChild(sec);
    });
    var extra = Object.keys(state).filter(function (k) { return !(k in P); });
    if (extra.length) {
      form.appendChild(el("section", { class: "mdf-group" }, el("h2", { text: ui.otherKeys }),
        el("p", { class: "mdf-help" }, ui.extraKeysHelp,
          extra.map(function (k) { return el("code", { text: k }); }).reduce(function (a, c) {
            if (a.length) a.push(document.createTextNode(", ")); a.push(c); return a;
          }, []))));
    }
    updateDatalists();
  }

  function updateDatalists() {
    var dl = document.getElementById("mdf-ptypes");
    dl.textContent = "";
    S["x-patchTypes"].forEach(function (n) { dl.appendChild(el("option", { value: n })); });
  }

  // ---------------------------------------------------------------- checks
  function typeOk(v, t) {
    switch (t) {
      case "null": return v === null;
      case "boolean": return typeof v === "boolean";
      case "integer": return typeof v === "number" && isFinite(v) && Math.floor(v) === v;
      case "number": return typeof v === "number" && isFinite(v);
      case "string": return typeof v === "string";
      case "array": return Array.isArray(v);
      case "object": return isObj(v);
    }
    return true;
  }
  function check(v, p, path, out) {
    var name = pathName(path);
    if (isObj(v) && "!json" in v) { out.push(["error", msg(ui.badJSON, name)]); return; }
    var allowed = types(p);
    if (!allowed.some(function (x) { return typeOk(v, x); })) {
      var expected = allowed.map(function (x) { return ui.typeNames[x]; }).join(ui.or);
      out.push(["error", msg(ui.invalidType, name, expected, show(v))]);
      return;
    }
    if (p["enum"] && !p["enum"].some(function (x) { return same(x, v); })) {
      out.push(["error", msg(ui.invalidOption, name, p["enum"].map(show).join(", "), show(v))]);
    }
    if (typeof v === "number") {
      if ("minimum" in p && v < p.minimum) out.push(["error", msg(ui.minimum, name, p.minimum, v)]);
      if ("exclusiveMinimum" in p && v <= p.exclusiveMinimum) out.push(["error", msg(ui.exclusiveMinimum, name, p.exclusiveMinimum, v)]);
      if ("maximum" in p && v > p.maximum) out.push(["error", msg(ui.maximum, name, p.maximum, v)]);
      if ("exclusiveMaximum" in p && v >= p.exclusiveMaximum) out.push(["error", msg(ui.exclusiveMaximum, name, p.exclusiveMaximum, v)]);
    }
    if (typeof v === "string" && p.minLength && v.length < p.minLength) out.push(["error", msg(ui.empty, name)]);
    if (Array.isArray(v)) {
      if (p.minItems === p.maxItems && p.minItems !== undefined && v.length !== p.minItems) {
        out.push(["error", msg(ui.length, name, p.minItems)]);
      }
      if (p.items) v.forEach(function (x, i) {
        if (x === null && p.items.type === "number") out.push(["error", msg(ui.empty, name + "[" + i + "]")]);
        else check(x, p.items, path.concat([i]), out);
      });
    }
    if (isObj(v)) {
      (p.required || []).forEach(function (k) {
        if (!(k in v)) out.push(["error", msg(ui.missing, (name ? name + ": " : "") + k)]);
      });
      Object.keys(v).forEach(function (k) {
        var sub = path.concat([k]);
        if (p.properties && k in p.properties) check(v[k], p.properties[k], sub, out);
        else if (isComment(k)) { /* comment */ }
        else if (isObj(p.additionalProperties)) check(v[k], p.additionalProperties, sub, out);
        else if (p.additionalProperties === false) {
          out.push(["warn", msg(ui.unknownKey, pathName(sub))]);
        }
      });
    }
  }

  // the checks of config.validate_config that the schema does not express
  function crossChecks(cfg, out) {
    function cyl(c, name) {
      if (isObj(c) && Array.isArray(c.point1) && Array.isArray(c.point2) && same(c.point1, c.point2)) {
        out.push(["error", msg(ui.zeroLength, name)]);
      }
    }
    (Array.isArray(cfg.refinementRegions) ? cfg.refinementRegions : []).forEach(function (r, i) {
      if (isObj(r)) cyl(r.cylinder, "refinementRegions[" + i + "].cylinder");
    });
    var seen = {};
    (Array.isArray(cfg.rotatingZones) ? cfg.rotatingZones : []).forEach(function (z, i) {
      if (!isObj(z)) return;
      var nm = "rotatingZones[" + i + "]";
      if (("cylinder" in z) === ("stl" in z)) out.push(["error", msg(ui.zoneGeometry, nm)]);
      if (typeof z.name === "string" && z.name) {
        if (seen[z.name]) out.push(["error", msg(ui.duplicateZone, nm, show(z.name))]);
        seen[z.name] = true;
      }
      cyl(z.cylinder, nm + ".cylinder");
      if (Array.isArray(z.axis) && z.axis.every(function (x) { return x === 0; })) {
        out.push(["error", msg(ui.zeroAxis, nm)]);
      }
      if (z.ami === true && z.conforming === false) {
        out.push(["error", msg(ui.amiNeedsConforming, nm)]);
      }
    });
    var bm = cfg.baseMesh;
    if (isObj(bm) && bm.type === "cylindrical") {
      if (("core" in bm) !== ("blocks" in bm)) out.push(["error", ui.coreAndBlocks]);
      if ("core" in bm && ("rOuter" in bm || "cellSize" in bm)) {
        out.push(["error", ui.automaticOnly]);
      }
    }
    if (isObj(bm) && bm.type !== "cylindrical" && Object.keys(bm).some(function (k) { return k !== "type"; })) {
      out.push(["warn", ui.ignoredBaseMesh]);
    }
    if (isObj(bm) && "nz" in bm && "dz" in bm) out.push(["warn", ui.nzWins]);
    if (stl && stl.solids.length) {       // config.check_names (on the names after patchNames)
      var have = {};
      patchNames().forEach(function (s) { have[s] = true; });
      function names(list, where) {
        list.forEach(function (k) {
          if (!isComment(k) && !have[k]) out.push(["warn", msg(ui.unknownSolid, where, show(k))]);
        });
      }
      function list(v) { return Array.isArray(v) ? v : []; }
      if (isObj(cfg.surfaceRefinement)) names(Object.keys(cfg.surfaceRefinement).filter(function (k) { return k !== "default"; }), "surfaceRefinement");
      if (isObj(cfg.featureRefinement)) {
        Object.keys(cfg.featureRefinement).forEach(function (k) {
          if (k !== "default" && !isComment(k)) names(k.split("/").filter(Boolean), "featureRefinement");
        });
      }
      if (isObj(cfg.patchTypes)) names(Object.keys(cfg.patchTypes), "patchTypes");
      if (isObj(cfg.patchGroups)) names(Object.keys(cfg.patchGroups), "patchGroups");
      if (isObj(cfg.patchNames)) {
        Object.keys(cfg.patchNames).forEach(function (k) {
          if (!isComment(k) && solidNames().indexOf(k) < 0) out.push(["warn", msg(ui.unknownSolid, "patchNames", show(k))]);
        });
      }
      list(cfg.rotatingZones).forEach(function (z, i) {
        if (isObj(z)) names(list(z.nonRotatingPatches), "rotatingZones[" + i + "].nonRotatingPatches");
      });
      if (isObj(cfg.addLayers)) {
        names(list(cfg.addLayers.patches), "addLayers.patches");
        if (isObj(cfg.addLayers.patchLayers)) names(Object.keys(cfg.addLayers.patchLayers), "addLayers.patchLayers");
      }
      list(cfg.distanceRefinement).forEach(function (d, i) {
        if (isObj(d)) names(list(d.patches), "distanceRefinement[" + i + "].patches");
      });
      list(cfg.curvatureRefinement).forEach(function (c, i) {
        if (isObj(c)) names(list(c.patches), "curvatureRefinement[" + i + "].patches");
      });
    }
    var zs = Array.isArray(cfg.rotatingZones) ? cfg.rotatingZones : [];
    if (zs.some(function (z) { return isObj(z) && z.ami === true; }) && !("openfoam" in cfg)) {
      out.push(["info", ui.amiDialect]);
    }
  }

  // ---------------------------------------------------------------- output
  function ordered(v, p) {
    if (Array.isArray(v)) return v.map(function (x) { return ordered(x, p && p.items); });
    if (!isObj(v)) return v;
    var keys = Object.keys(v), props = (p && p.properties) || {};
    var known = Object.keys(props).filter(function (k) { return k in v; });
    var comments = keys.filter(function (k) { return !(k in props) && isComment(k); });
    var rest = keys.filter(function (k) { return !(k in props) && !isComment(k); });
    var out = {};
    comments.concat(known, rest).forEach(function (k) {
      out[k] = ordered(v[k], props[k] || (isObj(p && p.additionalProperties) ? p.additionalProperties : null));
    });
    return out;
  }
  function output() {
    var cfg = clone(state);
    if (withDefaults) {
      Object.keys(P).forEach(function (k) {
        if (!(k in cfg) && "default" in P[k]) cfg[k] = clone(P[k]["default"]);
      });
    }
    return ordered(cfg, S);
  }
  // JSON in the style of the examples: short objects and lists on one line
  function flat(v) {
    if (Array.isArray(v)) return "[" + v.map(flat).join(", ") + "]";
    if (isObj(v)) {
      var ks = Object.keys(v);
      return ks.length ? "{ " + ks.map(function (k) { return JSON.stringify(k) + ": " + flat(v[k]); }).join(", ") + " }" : "{}";
    }
    return JSON.stringify(v);
  }
  function pretty(v, ind, keyLen) {
    var f = flat(v);
    if (ind && ind.length + (keyLen || 0) + f.length <= 96) return f;
    var ni = ind + "  ";
    if (Array.isArray(v)) {
      return "[\n" + v.map(function (x) { return ni + pretty(x, ni, 0); }).join(",\n") + "\n" + ind + "]";
    }
    if (isObj(v)) {
      var ks = Object.keys(v);
      if (!ks.length) return "{}";
      return "{\n" + ks.map(function (k) {
        var kk = JSON.stringify(k) + ": ";
        return ni + kk + pretty(v[k], ni, kk.length);
      }).join(",\n") + "\n" + ind + "}";
    }
    return f;
  }
  function jsonText() { return pretty(output(), "", 0) + "\n"; }

  function update() {
    var text = jsonText();
    document.getElementById("mdf-json").textContent = text;
    var out = [];
    var cfg = output();
    check(cfg, S, [], out);
    crossChecks(cfg, out);
    var ul = document.getElementById("mdf-issues");
    ul.textContent = "";
    var nerr = out.filter(function (x) { return x[0] === "error"; }).length;
    if (!out.length) ul.appendChild(el("li", { class: "mdf-ok", text: ui.valid }));
    out.forEach(function (x) { ul.appendChild(el("li", { class: "mdf-" + x[0], text: x[1] })); });
    document.getElementById("mdf-download").title = nerr ? ui.downloadWithErrors : "";
    stlInfo();
  }

  // ---------------------------------------------------------------- STL
  // bytes -> text as cutmesh/geometry.py reads STL files: bytes.decode(errors="ignore")
  function utf8(bytes) { return new TextDecoder("utf-8").decode(bytes).replace(/\uFFFD/g, ""); }

  function parseSTL(buf, fileName) {
    var bytes = new Uint8Array(buf);
    var head = String.fromCharCode.apply(null, bytes.subarray(0, 5)).toLowerCase();
    var binary = true;
    if (head === "solid") {
      binary = bytes.length >= 84 && 84 + 50 * new DataView(buf).getUint32(80, true) === bytes.length;
    }
    var lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    var solids = [], ntri = 0;
    function pt(x, y, z) {
      if (x < lo[0]) lo[0] = x; if (x > hi[0]) hi[0] = x;
      if (y < lo[1]) lo[1] = y; if (y > hi[1]) hi[1] = y;
      if (z < lo[2]) lo[2] = z; if (z > hi[2]) hi[2] = z;
    }
    if (binary) {
      if (bytes.length < 84) throw new Error(ui.stlHeaderMissing);
      var dv = new DataView(buf), n = dv.getUint32(80, true);
      if (84 + 50 * n > bytes.length) throw new Error(ui.stlTruncated);
      for (var i = 0; i < n; i++) {
        var o = 84 + 50 * i + 12;
        for (var j = 0; j < 3; j++, o += 12) pt(dv.getFloat32(o, true), dv.getFloat32(o + 4, true), dv.getFloat32(o + 8, true));
      }
      ntri = n;
      var h80 = bytes.subarray(0, 80), end = h80.indexOf(0);
      var name = utf8(end >= 0 ? h80.subarray(0, end) : h80).replace(/solid/g, "").trim();
      solids = [name || "walls"];
    } else {
      var text = utf8(bytes);
      var re = /^[ \t]*(solid|vertex)(?![^ \t\r\n])[ \t]*([^\r\n]*)/gim, m, nv = 0;
      while ((m = re.exec(text))) {
        if (m[1].toLowerCase() === "solid") {
          var nm = m[2].trim().split(/\s+/)[0] || "walls";
          if (solids.indexOf(nm) < 0) solids.push(nm);
        } else {
          var c = m[2].trim().split(/\s+/).map(Number);
          pt(c[0], c[1], c[2]); nv++;
        }
      }
      ntri = Math.floor(nv / 3);
    }
    if (!ntri) throw new Error(ui.stlNoTriangles);
    return { file: fileName, format: binary ? ui.binary : "ASCII", solids: solids, ntri: ntri, lo: lo, hi: hi };
  }

  function stlInfo() {
    var box = document.getElementById("mdf-stlinfo");
    if (!stl) { box.hidden = true; return; }
    box.hidden = false;
    box.textContent = "";
    var size = [0, 1, 2].map(function (i) { return stl.hi[i] - stl.lo[i]; });
    var L = Math.max.apply(null, size);
    var h = typeof state.baseCellSize === "number" && state.baseCellSize > 0 ? state.baseCellSize : null;
    var pad = typeof state.padding === "number" ? state.padding : P.padding["default"];
    var dl = el("dl", { class: "mdf-facts" },
      el("dt", { text: ui.file }), el("dd", {}, el("code", { text: stl.file }), msg(ui.stlSummary, stl.format, stl.ntri.toLocaleString())),
      el("dt", { text: ui.solids }), el("dd", {}, stl.solids.map(function (s, i) {
        return el("span", {}, i ? ", " : "", el("code", { text: s }));
      }), stl.format === ui.binary && !stl.several ? el("span", { class: "mdf-muted", text: ui.binarySolids }) : null),
      el("dt", { text: ui.bounds }), el("dd", { text: "[" + stl.lo.map(fmtNum).join(", ") + ui.boundsSeparator + stl.hi.map(fmtNum).join(", ") + "]" }),
      el("dt", { text: ui.dimensions }), el("dd", { text: size.map(fmtNum).join(" × ") }));
    if (h) {
      var n = size.map(function (s) { return Math.ceil(s / h) + 2 * pad; });
      var cells = n[0] * n[1] * n[2];
      dl.appendChild(el("dt", { text: ui.levelZero }));
      dl.appendChild(el("dd", {}, n.join(" × ") + " = " + cells.toLocaleString() + ui.cells,
        el("span", { class: "mdf-muted", text: ui.bboxEstimate })));
    }
    var sugg = el("div", { class: "mdf-sugg" }, el("span", { text: ui.sizeSuggestions }));
    [20, 40, 80].forEach(function (k) {
      var v = +(L / k).toPrecision(2);
      sugg.appendChild(el("button", {
        type: "button", class: "mdf-chip", "aria-pressed": h === v ? "true" : "false",
        title: msg(ui.longestEdge, k), onclick: function () { state.baseCellSize = v; rerender(); }
      }, fmtNum(v) + msg(ui.inParens, "1/" + k)));
    });
    box.appendChild(el("div", { class: "mdf-stlhead" }, el("strong", { text: ui.loadedSTL }),
      el("button", { type: "button", class: "mdf-x", title: ui.close, "aria-label": ui.closeSTL,
        onclick: function () { stl = null; rerender(); } }, "×")));
    box.appendChild(dl);
    box.appendChild(sugg);
  }

  // the name of a surface file without its extensions (inlet.stl.gz: inlet), as external.file_stem
  function fileStem(name) {
    return name.replace(/\.gz$/i, "").replace(/\.[^.]*$/, "");
  }

  // one STL, or several, one per boundary (domain as a list, v2.13.0).  The patch names follow
  // domain as it is when they are read, as external.read_domain: with a list, a file with one
  // solid names its patch by the file name; with one file name, the solids name them
  function loadSTLs(files) {
    files = Array.prototype.slice.call(files);
    if (!files.length) return;
    Promise.all(files.map(function (f) { return f.arrayBuffer(); })).then(function (bufs) {
      var parts = [];
      for (var i = 0; i < files.length; i++) {
        try { parts.push(parseSTL(bufs[i], files[i].name)); }
        catch (e) { alert(files[i].name + ": " + e.message); return; }
      }
      var lo = parts[0].lo.slice(), hi = parts[0].hi.slice(), ntri = 0;
      parts.forEach(function (q) {
        for (var k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], q.lo[k]); hi[k] = Math.max(hi[k], q.hi[k]); }
        ntri += q.ntri;
      });
      var formats = parts.map(function (q) { return q.format; });
      stl = { file: parts.map(function (q) { return q.file; }).join(", "), ntri: ntri, lo: lo, hi: hi, parts: parts,
              format: formats.filter(function (f, k) { return formats.indexOf(f) === k; }).join(" / "),
              several: parts.length > 1 };
      Object.defineProperty(stl, "solids", { get: function () {
        var list = Array.isArray(state.domain), solids = [];
        parts.forEach(function (q) {
          (list && q.solids.length === 1 ? [fileStem(q.file)] : q.solids).forEach(function (n) {
            if (solids.indexOf(n) < 0) solids.push(n);
          });
        });
        return solids;
      } });
      if (!state.domain) state.domain = parts.length === 1 ? files[0].name : files.map(function (f) { return f.name; });
      rerender();
    });
  }
  function loadJSON(text, what) {
    var cfg;
    try { cfg = JSON.parse(text.replace(/^﻿/, "")); }
    catch (e) { alert(msg(ui.fileBadJSON, what, e.message)); return; }
    if (!isObj(cfg)) { alert(msg(ui.fileNotObject, what)); return; }
    state = cfg;
    rerender();
  }

  // ---------------------------------------------------------------- page
  function init() {
    try {
      var saved = localStorage.getItem(STORE);
      if (saved) { var v = JSON.parse(saved); if (isObj(v)) state = v; }
    } catch (e) { /* storage off */ }

    var exSel = document.getElementById("mdf-example");
    Object.keys(EXAMPLES).forEach(function (k) { exSel.appendChild(el("option", { value: k, text: k })); });
    exSel.addEventListener("change", function () {
      if (!exSel.value) return;
      if (Object.keys(state).length && !confirm(msg(ui.replaceExample, exSel.value))) {
        exSel.value = ""; return;
      }
      state = clone(EXAMPLES[exSel.value]);
      exSel.value = "";
      rerender();
    });
    document.getElementById("mdf-stl").addEventListener("change", function (e) {
      loadSTLs(e.target.files);
      e.target.value = "";
    });
    document.getElementById("mdf-open").addEventListener("change", function (e) {
      var f = e.target.files[0];
      if (!f) return;
      f.text().then(function (t) { loadJSON(t, f.name); });
      e.target.value = "";
    });
    document.getElementById("mdf-clear").addEventListener("click", function () {
      if (Object.keys(state).length && !confirm(ui.clearConfirm)) return;
      state = {}; rerender();
    });
    document.getElementById("mdf-advanced").addEventListener("change", function (e) {
      showAdvanced = e.target.checked; render();
    });
    document.getElementById("mdf-defaults").addEventListener("change", function (e) {
      withDefaults = e.target.checked; update();
    });
    document.getElementById("mdf-copy").addEventListener("click", function (e) {
      var btn = e.target, text = jsonText();
      function done() { btn.textContent = ui.copied; setTimeout(function () { btn.textContent = ui.copy; }, 1500); }
      if (navigator.clipboard && window.isSecureContext) {
        navigator.clipboard.writeText(text).then(done, function () { fallbackCopy(text); done(); });
      } else { fallbackCopy(text); done(); }
    });
    document.getElementById("mdf-download").addEventListener("click", function () {
      var a = el("a", { href: URL.createObjectURL(new Blob([jsonText()], { type: "application/json" })),
        download: "meshDict.json" });
      document.body.appendChild(a); a.click(); a.remove();
      setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
    });
    document.addEventListener("dragover", function (e) { e.preventDefault(); });
    document.addEventListener("drop", function (e) {
      e.preventDefault();
      var stls = [];
      Array.prototype.forEach.call(e.dataTransfer.files, function (f) {
        if (/\.stl$/i.test(f.name)) stls.push(f);
        else f.text().then(function (t) { loadJSON(t, f.name); });
      });
      loadSTLs(stls);
    });
    render();
    update();
  }
  function fallbackCopy(text) {
    var ta = el("textarea", { style: "position:fixed;left:-9999px" });
    ta.value = text; document.body.appendChild(ta); ta.select();
    try { document.execCommand("copy"); } catch (e) { /* ignore */ }
    ta.remove();
  }

  window.cutmeshMeshDict = { parseSTL: parseSTL, check: check, crossChecks: crossChecks,
    pretty: function (v) { return pretty(v, "", 0); }, schema: S };
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
