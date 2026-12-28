"""Offline Interactive 3D NOESY Studio HTML Generator (`np-nmr-pub-kit` v1.2.0).

Supports TWO modes from one shared, zero-dependency, 100% offline engine:
  1. Compound-bound mode (`standalone=False`): preloaded with a compound's 3D conformer,
     NOESY correlations, and PyMOL round-trip JSON export.
  2. Standalone shareable web app (`standalone=True`): drag-and-drop / upload ANY
     .pdb, .sdf, .mol (V2000/V3000), .mol2, .xyz, or .cif 3D structure right in the browser,
     auto-infer bonds & optional explicit 3D hydrogens, toggle any H, draw/edit/undo/delete
     NOESY arrows, save/load project JSON, and 1-click export 600-dpi PNG, layered SVG,
     or clean 1-slide native editable PPTX (3D NOESY panel only).
"""

from __future__ import annotations
import json


def render_studio_html(payload: dict, title: str, standalone: bool = False) -> str:
    payload_out = dict(payload)
    payload_out["standalone"] = bool(standalone)
    data_json = json.dumps(payload_out, ensure_ascii=False).replace("</", "<\\/")
    return _TEMPLATE.replace("__TITLE__", title).replace("__DATA__", data_json)


_TEMPLATE = r'''<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
*{box-sizing:border-box;margin:0;padding:0;font-family:Arial,"Microsoft YaHei","PingFang SC",sans-serif}
body{background:#f3f5f8;color:#1f2328;display:flex;flex-direction:column;height:100vh;overflow:hidden;user-select:none}
header{background:#162d4c;color:#fff;padding:8px 14px;display:flex;align-items:center;justify-content:space-between;gap:10px;flex-shrink:0;flex-wrap:wrap}
.h-left{display:flex;align-items:center;gap:10px;flex-wrap:wrap}
header h1{font-size:14px;font-weight:700;letter-spacing:.2px}
.style-pill{display:flex;background:rgba(255,255,255,.14);border-radius:6px;padding:2px;gap:2px}
.style-pill button{background:transparent;color:#d9e5f5;border:none;padding:4px 10px;border-radius:4px;font-size:12px;font-weight:700;cursor:pointer}
.style-pill button.active{background:#fff;color:#162d4c}
.h-actions{display:flex;align-items:center;gap:6px;flex-wrap:wrap}
.hbtn{background:rgba(255,255,255,.16);color:#fff;border:1px solid rgba(255,255,255,.28);border-radius:6px;padding:4px 10px;font-size:12px;font-weight:600;cursor:pointer}
.hbtn:hover{background:rgba(255,255,255,.28)}
.hbtn.accent{background:#009e73;border-color:#009e73}
.hbtn.accent:hover{background:#008560}
.toolbar{background:#fff;border-bottom:1px solid #d8dee6;padding:6px 14px;display:flex;align-items:center;gap:5px;flex-wrap:wrap;flex-shrink:0}
.tbtn{padding:5px 9px;border:1px solid #cfd7e0;border-radius:6px;background:#fff;color:#24292f;font-size:12px;font-weight:600;cursor:pointer;display:inline-flex;align-items:center;gap:4px;transition:.12s}
.tbtn:hover:not(:disabled){background:#f0f4f8}
.tbtn:disabled{opacity:.42;cursor:not-allowed}
.tbtn.active{background:#162d4c;color:#fff;border-color:#162d4c}
.tbtn.beta.active{background:#d62728;border-color:#d62728;color:#fff}
.tbtn.alpha.active{background:#1f77b4;border-color:#1f77b4;color:#fff}
.tbtn.inter.active{background:#e67e22;border-color:#e67e22;color:#fff}
.tbtn.hmode.active{background:#009e73;border-color:#009e73;color:#fff}
.tbtn.danger{color:#c0392b;border-color:#e6b8b3}
.tbtn.danger:hover:not(:disabled){background:#fdecea;border-color:#c0392b}
.sep{width:1px;height:20px;background:#d8dee6;margin:0 2px}
.status-bar{font-size:11.5px;color:#4a5568;margin-left:auto}
.main{display:flex;flex:1;min-height:0}
#wrap{flex:1;position:relative;background:#fff;overflow:hidden}
#wrap.grab{cursor:grab}
#wrap.grab:active{cursor:grabbing}
#wrap.cross{cursor:crosshair}
#wrap.pointer{cursor:pointer}
#drop-overlay{position:absolute;inset:12px;border:2.5px dashed #1f77b4;border-radius:12px;background:rgba(240,247,255,.92);display:none;align-items:center;justify-content:center;flex-direction:column;gap:8px;z-index:30;pointer-events:none;color:#162d4c;font-size:16px;font-weight:700}
#empty-state{position:absolute;inset:0;display:none;align-items:center;justify-content:center;flex-direction:column;gap:12px;background:#fafbfd;z-index:15;text-align:center;padding:24px}
#empty-state h2{font-size:18px;color:#162d4c}
#empty-state p{font-size:13px;color:#52606d;max-width:460px;line-height:1.55}
.empty-btns{display:flex;gap:10px;margin-top:4px}
canvas{width:100%;height:100%;display:block}
#tip{position:absolute;pointer-events:none;background:rgba(22,45,76,.93);color:#fff;padding:5px 9px;border-radius:5px;font-size:11.5px;display:none;z-index:20;white-space:nowrap}
#legend-bar{position:absolute;left:14px;bottom:12px;background:rgba(255,255,255,.92);border:1px solid #dce2ea;border-radius:7px;padding:5px 11px;display:flex;align-items:center;gap:14px;font-size:11.5px;font-weight:700;pointer-events:none}
.lg-item{display:flex;align-items:center;gap:6px}
aside{width:354px;background:#f8fafc;border-left:1px solid #d8dee6;padding:10px;display:flex;flex-direction:column;gap:9px;overflow-y:auto;flex-shrink:0}
.card{background:#fff;border:1px solid #dfe5ec;border-radius:8px;padding:10px}
.card h2{font-size:12.5px;color:#162d4c;margin-bottom:7px;padding-bottom:4px;border-bottom:1px solid #edf1f6;display:flex;justify-content:space-between;align-items:center}
.row-btns{display:grid;grid-template-columns:repeat(4,1fr);gap:4px;margin-bottom:7px}
.sbtn{padding:4px 5px;border:1px solid #cfd7e0;border-radius:5px;background:#f7f9fb;color:#24292f;font-size:11px;font-weight:600;cursor:pointer}
.sbtn:hover{background:#e7edf5}
input.search{width:100%;padding:5px 8px;border:1px solid #cfd7e0;border-radius:5px;font-size:12px;margin-bottom:6px;user-select:text}
.h-list{max-height:165px;overflow-y:auto;border:1px solid #edf1f6;border-radius:6px;padding:4px}
.h-grp{display:flex;align-items:center;flex-wrap:wrap;gap:5px;padding:3px 4px;border-bottom:1px dashed #eef2f6;font-size:11.5px}
.h-grp:last-child{border-bottom:none}
.h-parent{font-weight:700;color:#4a5568;min-width:44px}
.h-chip{display:inline-flex;align-items:center;gap:3px;background:#f3f6fa;border:1px solid #d8dee6;border-radius:4px;padding:2px 5px}
.h-chip.on{background:#e6f7f2;border-color:#009e73}
.h-chip input[type=checkbox]{cursor:pointer}
.h-chip input[type=text]{width:48px;border:none;background:transparent;font-size:11px;font-weight:700;color:#1f2328;outline:none;user-select:text}
.n-list{max-height:180px;overflow-y:auto;display:flex;flex-direction:column;gap:5px}
.n-item{border:1px solid #e2e8f0;border-radius:6px;padding:5px 7px;background:#fafbfd;font-size:11.5px;cursor:pointer}
.n-item.sel{border-color:#162d4c;background:#eef4fc}
.n-top{display:flex;align-items:center;justify-content:space-between;gap:4px}
.n-lbl{font-weight:700;color:#1a202c}
.n-dist{font-size:10.5px;color:#52606d;margin-left:3px}
.n-dist.warn{color:#c05621;font-weight:700}
.cat-pills{display:inline-flex;gap:2px}
.cp{border:1px solid #cbd5e1;background:#fff;border-radius:4px;padding:1px 5px;font-size:10.5px;font-weight:700;cursor:pointer;color:#4a5568}
.cp.b.on{background:#d62728;color:#fff;border-color:#d62728}
.cp.a.on{background:#1f77b4;color:#fff;border-color:#1f77b4}
.cp.i.on{background:#e67e22;color:#fff;border-color:#e67e22}
.del-btn{border:none;background:transparent;color:#9aa5b1;font-weight:700;cursor:pointer;padding:0 4px;font-size:13px}
.del-btn:hover{color:#d62728}
.n-slider{display:flex;align-items:center;gap:6px;margin-top:4px;font-size:10.5px;color:#52606d}
.n-slider input{flex:1}
.exp-grid{display:grid;grid-template-columns:1fr 1fr;gap:6px}
.bp{padding:7px 9px;border:none;border-radius:6px;background:#162d4c;color:#fff;font-size:12px;font-weight:700;cursor:pointer}
.bp:hover{background:#21426e}
.bp.ppt{background:#c0392b;grid-column:1 / -1}
.bp.ppt:hover{background:#a93226}
.bp.sec{background:#eef2f6;color:#1f2328;border:1px solid #cfd7e0;grid-column:1 / -1}
.bp.sec:hover{background:#e2e8f0}
.opt-row{display:flex;gap:10px;font-size:11.5px;margin-bottom:7px;align-items:center;flex-wrap:wrap}
.opt-row label{display:inline-flex;align-items:center;gap:4px;cursor:pointer}
#toast{font-size:11.5px;color:#00875a;font-weight:700;min-height:16px;margin-top:5px}
.hint-mini{font-size:10.5px;color:#64748b;line-height:1.4;margin-top:4px}
.warn-box{background:#fff8e6;border:1px solid #f0c36d;border-radius:6px;padding:6px 8px;font-size:11px;color:#8a5300;margin-bottom:6px;display:none;line-height:1.4}
.warn-box button{margin-top:4px;padding:3px 8px;font-size:11px;font-weight:700;border:none;border-radius:4px;background:#d97706;color:#fff;cursor:pointer}
.name-row{display:flex;align-items:center;gap:6px;margin-bottom:6px;font-size:11.5px}
.name-row input{flex:1;padding:3px 6px;border:1px solid #cfd7e0;border-radius:4px;font-size:11.5px;font-weight:700;user-select:text}
</style>
</head>
<body>
<header>
  <div class="h-left">
    <h1 id="pageTitle">__TITLE__</h1>
    <div class="style-pill" title="一键切换发表配色风格">
      <button id="stJACS">JACS风</button>
      <button id="stJNP">JNP风</button>
    </div>
  </div>
  <div class="h-actions">
    <input type="file" id="fileInput" accept=".pdb,.ent,.sdf,.mol,.mol2,.xyz,.cif,.json" style="display:none">
    <button class="hbtn accent" id="btnImport" title="支持拖拽或选择 .pdb / .sdf / .mol / .mol2 / .xyz / .cif 或工程 .json">📂 导入 3D 结构</button>
    <button class="hbtn" id="btnDemo" style="display:none">🧪 加载示例</button>
    <button class="hbtn" id="btnSaveProj" title="保存当前视角、氢显隐、箭头与标签，下次可直接载入继续编辑">💾 保存工程</button>
  </div>
</header>

<div class="toolbar">
  <button class="tbtn active" id="mView">↻ 旋转 / 拖标签</button>
  <button class="tbtn beta" id="mBeta">➕ 连 β-face</button>
  <button class="tbtn alpha" id="mAlpha">➕ 连 α-face</button>
  <button class="tbtn inter" id="mInter" title="复杂多环跨结构域时按需使用；未添加时不显示在图例中">➕ 跨环 (可选)</button>
  <button class="tbtn hmode" id="mToggleH">👁 点原子显隐 H</button>
  <div class="sep"></div>
  <button class="tbtn" id="btnUndo" disabled title="撤回上一步编辑 (Ctrl+Z)">↶ 撤回</button>
  <button class="tbtn" id="btnRedo" disabled title="重做 (Ctrl+Y)">↷ 重做</button>
  <button class="tbtn danger" id="btnDelSel" disabled title="删除当前选中的 NOESY 箭头 (Delete 键)">🗑 删除选中</button>
  <div class="sep"></div>
  <button class="tbtn" id="btnResetView">重置视角</button>
  <button class="tbtn" id="btnResetLbls">重置标签</button>
  <span class="status-bar" id="statusBar">提示：拖拽画布旋转 3D，拖 H- 标签调位，点箭头选中后按 Delete 删除，Ctrl+Z 可多步撤回</span>
</div>

<div class="main">
  <div id="wrap" class="grab">
    <canvas id="cv"></canvas>
    <div id="tip"></div>
    <div id="legend-bar"></div>
    <div id="drop-overlay"><div>📂 松开鼠标即可导入 3D 分子文件</div><div style="font-size:12.5px;font-weight:400">支持 .pdb / .sdf / .mol / .mol2 / .xyz / .cif 及工程 .json</div></div>
    <div id="empty-state">
      <h2>3D NOESY 交互绘图与一键 PPT 工作台（全离线免费版）</h2>
      <p>直接把 <b>.pdb / .sdf / .mol / .mol2 / .xyz / .cif</b> 文件拖进此窗口，或点击下方按钮导入；即可自由显隐任意氢、绘制 β/α 曲线双箭头、多步撤回，并一键导出 <b>600 dpi 高清图 / 矢量 SVG / 原生可编辑 PPT (.pptx)</b>。</p>
      <div class="empty-btns">
        <button class="bp" id="btnEmptyImport">📂 选择 3D 分子文件</button>
        <button class="bp" style="background:#009e73" id="btnEmptyDemo">🧪 加载示例分子 ((-)-薄荷醇)</button>
      </div>
    </div>
  </div>
  <aside>
    <div class="card">
      <h2><span>1. 氢原子显隐与标注</span><span id="hCount" style="font-weight:400;color:#64748b"></span></h2>
      <div class="warn-box" id="noHBox">
        检测到当前文件不含显式氢原子（建议导出含氢的 3D 文件）。您也可以先用内置近似几何自动补氢：
        <br><button id="btnAddH">⚡ 自动补全缺失 3D 氢原子（近似）</button>
      </div>
      <div class="row-btns">
        <button class="sbtn" id="hLinked">仅连线H</button>
        <button class="sbtn" id="hDefault">默认关键H</button>
        <button class="sbtn" id="hAll">全部H</button>
        <button class="sbtn" id="hNone">全隐藏</button>
      </div>
      <input class="search" id="hSearch" type="text" placeholder="搜索碳号或氢标签，如 9、14、OH...">
      <div class="h-list" id="hList"></div>
    </div>

    <div class="card">
      <h2><span>2. NOESY 箭头列表</span><span id="nCount" style="font-weight:400;color:#64748b"></span></h2>
      <div class="n-list" id="nList"></div>
      <div class="hint-mini">点选箭头可切换 <b>β / α / 跨环</b>、拖弧度滑块或按 <b>Delete</b> 删除；距离 &gt; 4.0 Å 自动标橙提醒。</div>
    </div>

    <div class="card">
      <h2><span>3. 一键导出（仅 3D NOESY 图）</span></h2>
      <div class="name-row">
        <span>编号/文件名</span>
        <input type="text" id="compNameInp" value="">
      </div>
      <div class="opt-row">
        <label><input type="checkbox" id="optTrans"> PNG 透明底</label>
        <label><input type="checkbox" id="optLeg" checked> 导出含图例</label>
        <label><input type="checkbox" id="optShowL" checked> 显示 H- 标签</label>
      </div>
      <div class="exp-grid">
        <button class="bp" id="expPng">⬇ 导出高清 PNG</button>
        <button class="bp" id="expSvg">⬇ 导出矢量 SVG</button>
        <button class="bp ppt" id="expPptx">⬇ 一键导出原生可编辑 PPT (.pptx)</button>
        <button class="bp sec" id="expJson">📋 导出配置 JSON（升级 PyMOL 600 dpi 底图）</button>
      </div>
      <div id="toast"></div>
      <div class="hint-mini">导出的 PPT 为清爽单页 3D NOESY 图，全部箭头与 H- 文本框均可直接在 PowerPoint/WPS 中拖拽编辑。</div>
    </div>
  </aside>
</div>

<script>
let D = __DATA__;

// Mutable runtime state
let curStyle = D.style || 'JACS风';
let R = JSON.parse(JSON.stringify(D.R_init || [[1,0,0],[0,1,0],[0,0,1]]));
let zoom = D.zoom_init || 1.0;
let panX = 0, panY = 0;
let mode = 'view'; // 'view' | 'add_beta' | 'add_alpha' | 'add_inter' | 'toggle_h'
let pickStartIdx = null;
let selNoesyIdx = null;
let hVisible = [];
let hLabels = [];
let labelOff = {};
let noesyList = [];

// Multi-step Undo / Redo history stack (up to 60 snapshots)
const MAX_HIST = 60;
let undoStack = [];
let redoStack = [];

const RAD = {C:0.37, O:0.34, N:0.35, Br:0.44, Cl:0.40, F:0.32, S:0.41, P:0.41, I:0.47, Si:0.43, B:0.35, H:0.265};
const COV_R = {H:0.31, B:0.84, C:0.76, N:0.71, O:0.66, F:0.57, Si:1.11, P:1.07, S:1.05, Cl:1.02, Br:1.20, I:1.39};

function snapState() {
  return {
    hVisible: hVisible.slice(),
    hLabels: hLabels.slice(),
    labelOff: JSON.parse(JSON.stringify(labelOff)),
    noesyList: noesyList.map(n => ({ i: n.i, j: n.j, cat: n.cat, bulge: n.bulge })),
    selNoesyIdx
  };
}
function applySnap(st) {
  hVisible = st.hVisible.slice();
  hLabels = st.hLabels.slice();
  labelOff = JSON.parse(JSON.stringify(st.labelOff));
  noesyList = st.noesyList.map(n => ({ i: n.i, j: n.j, cat: n.cat, bulge: n.bulge }));
  selNoesyIdx = (st.selNoesyIdx !== null && st.selNoesyIdx < noesyList.length) ? st.selNoesyIdx : null;
  pickStartIdx = null;
  renderHList(); renderNoesyList(); updateHistoryButtons(); draw();
}
function pushUndo() {
  undoStack.push(snapState());
  if (undoStack.length > MAX_HIST) undoStack.shift();
  redoStack = [];
  updateHistoryButtons();
}
function doUndo() {
  if (!undoStack.length) return;
  redoStack.push(snapState());
  applySnap(undoStack.pop());
  showToast('↶ 已撤回一步');
}
function doRedo() {
  if (!redoStack.length) return;
  undoStack.push(snapState());
  applySnap(redoStack.pop());
  showToast('↷ 已重做一步');
}
function deleteSelectedNoesy() {
  if (selNoesyIdx === null || selNoesyIdx < 0 || selNoesyIdx >= noesyList.length) return;
  pushUndo();
  const rm = noesyList[selNoesyIdx];
  const msg = `${hLabels[rm.i]} ↔ ${hLabels[rm.j]}`;
  noesyList.splice(selNoesyIdx, 1);
  selNoesyIdx = null;
  renderNoesyList(); updateHistoryButtons(); draw();
  showToast(`🗑 已删除 ${msg}（Ctrl+Z 可撤回）`);
}
function updateHistoryButtons() {
  const bU = document.getElementById('btnUndo');
  const bR = document.getElementById('btnRedo');
  const bD = document.getElementById('btnDelSel');
  bU.disabled = undoStack.length === 0;
  bU.textContent = undoStack.length ? `↶ 撤回 (${undoStack.length})` : '↶ 撤回';
  bR.disabled = redoStack.length === 0;
  bD.disabled = (selNoesyIdx === null || selNoesyIdx < 0 || selNoesyIdx >= noesyList.length);
}

function loadMoleculeData(newD, resetHistory = true) {
  D = Object.assign({ presets: D.presets, standalone: D.standalone }, newD);
  curStyle = D.style || curStyle || 'JACS风';
  R = JSON.parse(JSON.stringify(D.R_init || [[1,0,0],[0,1,0],[0,0,1]]));
  zoom = D.zoom_init || 1.0;
  panX = 0; panY = 0;
  pickStartIdx = null; selNoesyIdx = null;
  hVisible = (D.atoms || []).map(a => a.el === 'H' ? !!a.keyH : true);
  hLabels = (D.atoms || []).map(a => a.h_lbl || a.jnp || a.name);
  labelOff = {};
  if (D.label_offsets) {
    for (const [k, v] of Object.entries(D.label_offsets)) labelOff[Number(k)] = [v[0], v[1]];
  }
  noesyList = (D.noesy || []).map(n => ({
    i: n.i, j: n.j, cat: n.cat || 'beta',
    bulge: (typeof n.bulge === 'number') ? n.bulge : null
  }));
  if (resetHistory) { undoStack = []; redoStack = []; }
  document.getElementById('compNameInp').value = D.compound || 'Molecule';
  const hasAtoms = D.atoms && D.atoms.length > 0;
  document.getElementById('empty-state').style.display = hasAtoms ? 'none' : 'flex';
  const hCount = (D.atoms || []).filter(a => a.el === 'H').length;
  document.getElementById('noHBox').style.display = (hasAtoms && hCount === 0) ? 'block' : 'none';
  if (D.standalone) {
    document.getElementById('btnDemo').style.display = 'inline-block';
    document.getElementById('pageTitle').textContent = hasAtoms ? `${D.compound} — 3D NOESY Studio` : '3D NOESY Studio（独立离线网页版）';
  }
  updateStyleButtons();
  renderHList();
  renderNoesyList();
  updateHistoryButtons();
  draw();
}

function getPreset() {
  return (D.presets && D.presets[curStyle]) || (D.presets && D.presets['JACS风']);
}
function rgbArrToHex(arr) {
  if (!arr) return '#A6A6A6';
  return '#' + arr.map(v => Math.max(0, Math.min(255, Math.round(v * 255))).toString(16).padStart(2, '0')).join('');
}
function getAtomHex(el) {
  const pc = getPreset().panel_b.pymol_colors;
  return rgbArrToHex(pc[el] || [0.65, 0.65, 0.65]);
}
function getNoesyStyle(cat) {
  const ns = getPreset().panel_b.noesy_styles;
  return ns[cat] || ns.beta;
}
function activeCategories() {
  const s = new Set(noesyList.map(n => n.cat));
  return ['beta', 'alpha', 'interdomain'].filter(c => s.has(c));
}
function dist3D(i, j) {
  const a = D.atoms[i].xyz, b = D.atoms[j].xyz;
  return Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}
function curSafeId() {
  const raw = (document.getElementById('compNameInp').value || D.safe_id || D.compound || 'molecule').trim();
  return raw.replace(/[^A-Za-z0-9._\u4e00-\u9fa5-]+/g, '_') || 'molecule';
}

// 3x3 matrix helpers
const mm = (A, B) => {
  const C = [[0,0,0],[0,0,0],[0,0,0]];
  for (let i=0;i<3;i++) for (let j=0;j<3;j++) for (let k=0;k<3;k++) C[i][j] += A[i][k]*B[k][j];
  return C;
};
const rx = a => [[1,0,0],[0,Math.cos(a),-Math.sin(a)],[0,Math.sin(a),Math.cos(a)]];
const ry = a => [[Math.cos(a),0,Math.sin(a)],[0,1,0],[-Math.sin(a),0,Math.cos(a)]];
const ap = (M, v) => [
  M[0][0]*v[0]+M[0][1]*v[1]+M[0][2]*v[2],
  M[1][0]*v[0]+M[1][1]*v[1]+M[1][2]*v[2],
  M[2][0]*v[0]+M[2][1]*v[1]+M[2][2]*v[2]
];
function shadeHex(hex, p) {
  const n = parseInt(hex.slice(1), 16);
  const r = (n>>16)&255, g = (n>>8)&255, b = n&255;
  const f = c => Math.min(255, Math.max(0, Math.round(c + (p>0 ? (255-c)*p : c*p))));
  return `rgb(${f(r)},${f(g)},${f(b)})`;
}

// =========================================================================
// MULTI-FORMAT 3D FILE PARSERS (.pdb / .sdf / .mol / .mol2 / .xyz / .cif)
// =========================================================================
function normElem(raw) {
  const s = String(raw || '').trim().replace(/[^A-Za-z]/g, '');
  if (!s) return 'C';
  const two = s.slice(0, 2);
  const twoFmt = two[0].toUpperCase() + (two[1] ? two[1].toLowerCase() : '');
  if (['Br','Cl','Si','Na','Mg','Fe','Cu','Zn','Se','Ca','Al','Li'].includes(twoFmt)) return twoFmt;
  return s[0].toUpperCase();
}
function inferBondsByDist(atoms) {
  const bonds = [];
  const n = atoms.length;
  // First connect heavy-heavy bonds, then connect each H to its single nearest valid heavy neighbor
  for (let i = 0; i < n; i++) {
    if (atoms[i].el === 'H') continue;
    for (let j = i + 1; j < n; j++) {
      if (atoms[j].el === 'H') continue;
      const d = Math.hypot(atoms[i].xyz[0]-atoms[j].xyz[0], atoms[i].xyz[1]-atoms[j].xyz[1], atoms[i].xyz[2]-atoms[j].xyz[2]);
      const rSum = (COV_R[atoms[i].el] || 0.77) + (COV_R[atoms[j].el] || 0.77);
      if (d > 0.45 && d <= rSum + 0.40) {
        let bo = 1;
        const pair = [atoms[i].el, atoms[j].el].sort().join('-');
        if (pair === 'C-O' && d < 1.27) bo = 2;
        else if (pair === 'C-C' && d < 1.37) bo = 2;
        else if (pair === 'C-N' && d < 1.31) bo = 2;
        bonds.push([i, j, bo]);
      }
    }
  }
  for (let i = 0; i < n; i++) {
    if (atoms[i].el !== 'H') continue;
    let bestJ = -1, bestD = 1.38;
    for (let j = 0; j < n; j++) {
      if (atoms[j].el === 'H') continue;
      const d = Math.hypot(atoms[i].xyz[0]-atoms[j].xyz[0], atoms[i].xyz[1]-atoms[j].xyz[1], atoms[i].xyz[2]-atoms[j].xyz[2]);
      const maxD = (COV_R[atoms[j].el] || 0.77) + 0.31 + 0.36;
      if (d > 0.4 && d <= Math.min(bestD, maxD)) { bestD = d; bestJ = j; }
    }
    if (bestJ >= 0) bonds.push([bestJ, i, 1]);
  }
  return bonds;
}
function keepLargestComponent(atoms, bonds) {
  const adj = atoms.map(() => []);
  for (const [i, j] of bonds) { adj[i].push(j); adj[j].push(i); }
  const seen = new Uint8Array(atoms.length);
  let bestComp = [];
  for (let i = 0; i < atoms.length; i++) {
    if (seen[i]) continue;
    const comp = []; const q = [i]; seen[i] = 1;
    while (q.length) {
      const u = q.pop(); comp.push(u);
      for (const v of adj[u]) if (!seen[v]) { seen[v] = 1; q.push(v); }
    }
    if (comp.length > bestComp.length) bestComp = comp;
  }
  if (bestComp.length === atoms.length || bestComp.length < 4) return { atoms, bonds };
  bestComp.sort((a, b) => a - b);
  const remap = new Map(bestComp.map((oldI, newI) => [oldI, newI]));
  const nAtoms = bestComp.map(i => atoms[i]);
  const nBonds = bonds.filter(([i, j]) => remap.has(i) && remap.has(j)).map(([i, j, bo]) => [remap.get(i), remap.get(j), bo]);
  return { atoms: nAtoms, bonds: nBonds };
}
function finalizeImportedMol(rawAtoms, rawBonds, name, stripSolvent = false) {
  let atoms = rawAtoms.map((a, idx) => ({
    name: a.name || `${a.el}${idx+1}`,
    jnp: a.jnp || a.name || `${a.el}${idx+1}`,
    el: normElem(a.el),
    xyz: a.xyz.slice(),
    keyH: false, parent: null, h_lbl: null
  }));
  let bonds = (rawBonds && rawBonds.length) ? rawBonds : inferBondsByDist(atoms);
  if (stripSolvent) {
    const res = keepLargestComponent(atoms, bonds);
    atoms = res.atoms; bonds = res.bonds;
  }
  // Auto-number carbons cleanly if raw labels are generic element symbols
  let cNum = 1;
  const heavyNumMap = new Map();
  atoms.forEach((a, idx) => {
    if (a.el === 'H') return;
    if (/^[A-Za-z]+$/.test(a.jnp)) {
      a.jnp = (a.el === 'C') ? String(cNum++) : `${a.el}${idx+1}`;
    } else if (/^C\d+/.test(a.jnp)) {
      a.jnp = a.jnp.slice(1);
    }
    heavyNumMap.set(idx, a.jnp);
  });
  // Group H's by parent heavy atom & assign crisp H- labels
  const parentHs = new Map();
  for (const [i, j] of bonds) {
    if (atoms[i].el === 'H' && atoms[j].el !== 'H') { if (!parentHs.has(j)) parentHs.set(j, []); parentHs.get(j).push(i); }
    if (atoms[j].el === 'H' && atoms[i].el !== 'H') { if (!parentHs.has(i)) parentHs.set(i, []); parentHs.get(i).push(j); }
  }
  const hasH = atoms.some(a => a.el === 'H');
  for (const [pi, his] of parentHs.entries()) {
    const pa = atoms[pi];
    const pDisp = pa.el === 'C' ? `C-${pa.jnp}` : `${pa.el}(${pa.jnp})`;
    his.forEach((hi, rank) => {
      atoms[hi].parent = pDisp;
      if (pa.el !== 'C') atoms[hi].h_lbl = `${pa.el}H`;
      else if (his.length === 1) atoms[hi].h_lbl = `H-${pa.jnp}`;
      else if (his.length === 2) atoms[hi].h_lbl = `H-${pa.jnp}${'ab'[rank]}`;
      else atoms[hi].h_lbl = `H3-${pa.jnp}`;
      atoms[hi].jnp = atoms[hi].h_lbl;
      // Show all H's initially if small molecule (<= 35 H), else show methines + heteroatom H's
      atoms[hi].keyH = (atoms.filter(x => x.el === 'H').length <= 36) || (his.length === 1) || (pa.el !== 'C');
    });
  }
  // Center molecule at bounding-box midpoint
  const xs = atoms.map(a => a.xyz[0]), ys = atoms.map(a => a.xyz[1]), zs = atoms.map(a => a.xyz[2]);
  const cx = 0.5*(Math.min(...xs)+Math.max(...xs)), cy = 0.5*(Math.min(...ys)+Math.max(...ys)), cz = 0.5*(Math.min(...zs)+Math.max(...zs));
  atoms.forEach(a => a.xyz = [Number((a.xyz[0]-cx).toFixed(4)), Number((a.xyz[1]-cy).toFixed(4)), Number((a.xyz[2]-cz).toFixed(4))]);
  // Mild oblique starting view so rings look 3D immediately
  const R_init = mm(rx(0.42), ry(-0.55));
  return { compound: name, safe_id: name.replace(/[^A-Za-z0-9._-]+/g, '_'), R_init, zoom_init: 1.0, atoms, bonds, noesy: [], label_offsets: {} };
}

function parseSDForMOL(text, name) {
  const lines = text.replace(/\r/g, '').split('\n');
  const atoms = [], bonds = [];
  if (text.includes('V3000')) {
    let inA = false, inB = false;
    for (const ln of lines) {
      if (ln.includes('BEGIN ATOM')) { inA = true; continue; }
      if (ln.includes('END ATOM')) { inA = false; continue; }
      if (ln.includes('BEGIN BOND')) { inB = true; continue; }
      if (ln.includes('END BOND')) { inB = false; continue; }
      if (inA && ln.startsWith('M  V30')) {
        const ps = ln.trim().split(/\s+/);
        atoms.push({ name: `${ps[3]}${ps[2]}`, jnp: ps[3], el: ps[3], xyz: [parseFloat(ps[4]), parseFloat(ps[5]), parseFloat(ps[6])] });
      } else if (inB && ln.startsWith('M  V30')) {
        const ps = ln.trim().split(/\s+/);
        const bo = Math.min(3, Math.max(1, parseInt(ps[3], 10) === 4 ? 2 : parseInt(ps[3], 10)));
        bonds.push([parseInt(ps[4], 10) - 1, parseInt(ps[5], 10) - 1, bo]);
      }
    }
  } else {
    const cLine = lines[3] || '';
    const nA = parseInt(cLine.slice(0, 3), 10);
    const nB = parseInt(cLine.slice(3, 6), 10);
    for (let i = 0; i < nA; i++) {
      const ln = lines[4 + i] || '';
      const x = parseFloat(ln.slice(0, 10)), y = parseFloat(ln.slice(10, 20)), z = parseFloat(ln.slice(20, 30));
      const el = ln.slice(31, 34).trim() || ln.trim().split(/\s+/)[3];
      atoms.push({ name: `${el}${i+1}`, jnp: el, el, xyz: [x, y, z] });
    }
    for (let i = 0; i < nB; i++) {
      const ln = lines[4 + nA + i] || '';
      const a1 = parseInt(ln.slice(0, 3), 10) - 1, a2 = parseInt(ln.slice(3, 6), 10) - 1;
      const rawBo = parseInt(ln.slice(6, 9), 10);
      const bo = rawBo === 4 ? 2 : Math.min(3, Math.max(1, rawBo || 1));
      if (a1 >= 0 && a2 >= 0) bonds.push([a1, a2, bo]);
    }
  }
  return finalizeImportedMol(atoms, bonds, name, false);
}

function parsePDB(text, name) {
  const lines = text.replace(/\r/g, '').split('\n');
  const atoms = [], bonds = [], serialMap = new Map();
  for (const ln of lines) {
    if (ln.startsWith('ATOM  ') || ln.startsWith('HETATM')) {
      const ser = parseInt(ln.slice(6, 11), 10);
      const aname = ln.slice(12, 16).trim();
      const x = parseFloat(ln.slice(30, 38)), y = parseFloat(ln.slice(38, 46)), z = parseFloat(ln.slice(46, 54));
      let el = ln.slice(76, 78).trim();
      if (!el) el = normElem(aname.replace(/^\d+/, ''));
      serialMap.set(ser, atoms.length);
      atoms.push({ name: aname || `${el}${atoms.length+1}`, jnp: aname || el, el, xyz: [x, y, z] });
    } else if (ln.startsWith('CONECT')) {
      const s0 = parseInt(ln.slice(6, 11), 10);
      const i0 = serialMap.get(s0);
      if (i0 === undefined) continue;
      for (let pos = 11; pos < ln.length; pos += 5) {
        const s1 = parseInt(ln.slice(pos, pos + 5), 10);
        const i1 = serialMap.get(s1);
        if (i1 !== undefined && i0 < i1) bonds.push([i0, i1, 1]);
      }
    }
  }
  // If CONECT is missing or sparse, infer full bonds (including double bonds) cleanly
  const finalBonds = (bonds.length >= atoms.length * 0.7) ? bonds : inferBondsByDist(atoms);
  return finalizeImportedMol(atoms, finalBonds, name, false);
}

function parseMOL2(text, name) {
  const lines = text.replace(/\r/g, '').split('\n');
  const atoms = [], bonds = [];
  let sec = null;
  for (const raw of lines) {
    const s = raw.trim();
    if (s === '@<TRIPOS>ATOM') { sec = 'A'; continue; }
    if (s === '@<TRIPOS>BOND') { sec = 'B'; continue; }
    if (s.startsWith('@<TRIPOS>')) { sec = null; continue; }
    if (!s) continue;
    const ps = s.split(/\s+/);
    if (sec === 'A' && ps.length >= 6) {
      const el = normElem(ps[5].split('.')[0]);
      atoms.push({ name: ps[1], jnp: ps[1], el, xyz: [parseFloat(ps[2]), parseFloat(ps[3]), parseFloat(ps[4])] });
    } else if (sec === 'B' && ps.length >= 4) {
      const bType = ps[3].toLowerCase();
      const bo = (bType === '2' || bType === 'ar') ? 2 : (bType === '3' ? 3 : 1);
      bonds.push([parseInt(ps[1], 10) - 1, parseInt(ps[2], 10) - 1, bo]);
    }
  }
  return finalizeImportedMol(atoms, bonds, name, false);
}

function parseXYZ(text, name) {
  const rawLines = text.replace(/\r/g, '').split('\n');
  let idx0 = 0;
  while (idx0 < rawLines.length && !rawLines[idx0].trim()) idx0++;
  const n = parseInt((rawLines[idx0] || '').trim(), 10);
  const hasHeader = /^\d+$/.test((rawLines[idx0] || '').trim()) && Number.isFinite(n);
  const start = hasHeader ? (idx0 + 2) : idx0;
  const atoms = [];
  for (let i = start; i < rawLines.length; i++) {
    const s = rawLines[i].trim();
    if (!s) continue;
    const ps = s.split(/\s+/);
    if (ps.length >= 4 && !isNaN(parseFloat(ps[1])) && !isNaN(parseFloat(ps[2])) && !isNaN(parseFloat(ps[3]))) {
      const el = normElem(ps[0]);
      atoms.push({ name: `${el}${atoms.length+1}`, jnp: el, el, xyz: [parseFloat(ps[1]), parseFloat(ps[2]), parseFloat(ps[3])] });
    }
  }
  return finalizeImportedMol(atoms, null, name, false);
}

function parseCIF(text, name) {
  const getVal = (key) => {
    const m = text.match(new RegExp('^' + key + '\\s+([0-9.\\-]+)', 'm'));
    return m ? parseFloat(m[1]) : null;
  };
  const a = getVal('_cell_length_a'), b = getVal('_cell_length_b'), c = getVal('_cell_length_c');
  const al = (getVal('_cell_angle_alpha') || 90) * Math.PI / 180;
  const be = (getVal('_cell_angle_beta') || 90) * Math.PI / 180;
  const ga = (getVal('_cell_angle_gamma') || 90) * Math.PI / 180;
  if (!a || !b || !c) throw new Error('CIF 缺少晶胞参数 _cell_length');
  const v = Math.sqrt(Math.max(1e-9, 1 - Math.cos(al)**2 - Math.cos(be)**2 - Math.cos(ga)**2 + 2*Math.cos(al)*Math.cos(be)*Math.cos(ga)));
  const M = [
    [a, b*Math.cos(ga), c*Math.cos(be)],
    [0, b*Math.sin(ga), c*(Math.cos(al) - Math.cos(be)*Math.cos(ga))/Math.sin(ga)],
    [0, 0, c*v/Math.sin(ga)]
  ];
  const lines = text.replace(/\r/g, '').split('\n');
  const atoms = [];
  for (let i = 0; i < lines.length; i++) {
    if (lines[i].trim() !== 'loop_') continue;
    const cols = [];
    let j = i + 1;
    while (j < lines.length && lines[j].trim().startsWith('_')) { cols.push(lines[j].trim()); j++; }
    if (cols.includes('_atom_site_label') && cols.includes('_atom_site_fract_x')) {
      const iL = cols.indexOf('_atom_site_label');
      const iT = cols.indexOf('_atom_site_type_symbol');
      const iX = cols.indexOf('_atom_site_fract_x'), iY = cols.indexOf('_atom_site_fract_y'), iZ = cols.indexOf('_atom_site_fract_z');
      const iOcc = cols.indexOf('_atom_site_occupancy');
      const iDis = cols.indexOf('_atom_site_disorder_group');
      const pf = s => parseFloat(String(s).split('(')[0]);
      while (j < lines.length) {
        const s = lines[j].trim();
        if (!s || s.startsWith('loop_') || s.startsWith('_') || s.startsWith('#')) break;
        const ps = s.split(/\s+/);
        if (ps.length > Math.max(iL, iX, iY, iZ)) {
          if (iDis >= 0 && ps[iDis] === '2') { j++; continue; }
          if (iOcc >= 0 && pf(ps[iOcc]) < 0.45) { j++; continue; }
          const fx = pf(ps[iX]), fy = pf(ps[iY]), fz = pf(ps[iZ]);
          if (!isNaN(fx) && !isNaN(fy) && !isNaN(fz)) {
            const lbl = ps[iL];
            const el = normElem(iT >= 0 ? ps[iT] : lbl);
            const xyz = ap(M, [fx, fy, fz]);
            atoms.push({ name: lbl.replace(/'/g, 'p'), jnp: lbl, el, xyz });
          }
        }
        j++;
      }
      break;
    }
  }
  if (!atoms.length) throw new Error('CIF 中未找到原子坐标表');
  return finalizeImportedMol(atoms, null, name, true);
}

// Approximate 3D explicit hydrogen builder for heavy-atom-only files
function addApproximateHydrogens() {
  if (!D.atoms || !D.atoms.length) return;
  const maxVal = {C:4, N:3, O:2, S:2, P:3, B:3};
  const adj = D.atoms.map(() => []);
  const bondOrderSum = new Array(D.atoms.length).fill(0);
  for (const [i, j, bo] of D.bonds) {
    adj[i].push(j); adj[j].push(i);
    bondOrderSum[i] += bo; bondOrderSum[j] += bo;
  }
  const newAtoms = D.atoms.map(a => Object.assign({}, a, { xyz: a.xyz.slice() }));
  const newBonds = D.bonds.map(b => b.slice());
  const normV = v => { const l = Math.hypot(v[0],v[1],v[2]) || 1; return [v[0]/l, v[1]/l, v[2]/l]; };
  const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];

  for (let i = 0; i < D.atoms.length; i++) {
    const a = D.atoms[i];
    const targetV = maxVal[a.el];
    if (!targetV) continue;
    const nh = Math.max(0, targetV - bondOrderSum[i]);
    if (nh === 0) continue;
    const nbs = adj[i].map(j => normV([D.atoms[j].xyz[0]-a.xyz[0], D.atoms[j].xyz[1]-a.xyz[1], D.atoms[j].xyz[2]-a.xyz[2]]));
    const bl = a.el === 'C' ? 1.09 : 0.98;
    const dirs = [];
    if (nh === 1 && nbs.length >= 1) {
      const s = nbs.reduce((acc, v) => [acc[0]+v[0], acc[1]+v[1], acc[2]+v[2]], [0,0,0]);
      dirs.push(normV([-s[0], -s[1], -s[2]]));
    } else if (nh === 2 && nbs.length === 2) {
      const bis = normV([-(nbs[0][0]+nbs[1][0]), -(nbs[0][1]+nbs[1][1]), -(nbs[0][2]+nbs[1][2])]);
      const perp = normV(cross(nbs[0], nbs[1]));
      const c55 = Math.cos(0.955), s55 = Math.sin(0.955);
      dirs.push(normV([bis[0]*c55+perp[0]*s55, bis[1]*c55+perp[1]*s55, bis[2]*c55+perp[2]*s55]));
      dirs.push(normV([bis[0]*c55-perp[0]*s55, bis[1]*c55-perp[1]*s55, bis[2]*c55-perp[2]*s55]));
    } else if (nh >= 1 && nbs.length === 1) {
      const u = [-nbs[0][0], -nbs[0][1], -nbs[0][2]];
      const ref = Math.abs(u[0]) < 0.8 ? [1,0,0] : [0,1,0];
      const e1 = normV(cross(u, ref)), e2 = normV(cross(u, e1));
      const c70 = Math.cos(1.23), s70 = Math.sin(1.23);
      for (let k = 0; k < nh; k++) {
        const ang = (2 * Math.PI * k) / Math.max(nh, 1);
        dirs.push(normV([
          u[0]*c70 + s70*(Math.cos(ang)*e1[0] + Math.sin(ang)*e2[0]),
          u[1]*c70 + s70*(Math.cos(ang)*e1[1] + Math.sin(ang)*e2[1]),
          u[2]*c70 + s70*(Math.cos(ang)*e1[2] + Math.sin(ang)*e2[2])
        ]));
      }
    }
    const pDisp = a.el === 'C' ? `C-${a.jnp}` : `${a.el}(${a.jnp})`;
    dirs.forEach((d, rank) => {
      const hi = newAtoms.length;
      const lbl = a.el !== 'C' ? `${a.el}H` : (dirs.length === 1 ? `H-${a.jnp}` : (dirs.length === 2 ? `H-${a.jnp}${'ab'[rank]}` : `H3-${a.jnp}`));
      newAtoms.push({
        name: `H_${a.name}_${rank+1}`, jnp: lbl, h_lbl: lbl, el: 'H', parent: pDisp, keyH: true,
        xyz: [Number((a.xyz[0]+d[0]*bl).toFixed(4)), Number((a.xyz[1]+d[1]*bl).toFixed(4)), Number((a.xyz[2]+d[2]*bl).toFixed(4))]
      });
      newBonds.push([i, hi, 1]);
    });
  }
  loadMoleculeData(Object.assign({}, D, { atoms: newAtoms, bonds: newBonds, R_init: R, zoom_init: zoom }), true);
  showToast('✓ 已自动补全近似 3D 氢原子（注：精确键角仍优先推荐单晶 CIF / DFT 含氢文件）');
}

function handleFileText(filename, text) {
  const ext = (filename.split('.').pop() || '').toLowerCase();
  const baseName = filename.replace(/\.[^.]+$/, '');
  try {
    if (ext === 'json') {
      const obj = JSON.parse(text);
      if (obj.atoms && obj.bonds) {
        loadMoleculeData(obj, true);
        showToast(`✓ 已载入工程文件 ${filename}`);
        return;
      }
      throw new Error('JSON 不是有效的 3D NOESY 工程文件');
    }
    let parsed;
    if (ext === 'sdf' || ext === 'mol') parsed = parseSDForMOL(text, baseName);
    else if (ext === 'pdb' || ext === 'ent') parsed = parsePDB(text, baseName);
    else if (ext === 'mol2') parsed = parseMOL2(text, baseName);
    else if (ext === 'xyz') parsed = parseXYZ(text, baseName);
    else if (ext === 'cif') parsed = parseCIF(text, baseName);
    else throw new Error(`暂不支持 .${ext} 格式（支持 pdb / sdf / mol / mol2 / xyz / cif）`);
    loadMoleculeData(parsed, true);
    const nH = parsed.atoms.filter(a => a.el === 'H').length;
    showToast(`✓ 已导入 ${filename}（${parsed.atoms.length} 原子，含 ${nH} 个氢）`);
  } catch (err) {
    showToast(`导入失败：${err.message}`, true);
  }
}

// =========================================================================
// SCENE PROJECTION & RENDERING
// =========================================================================
function computeScene(W, H, usePan = true) {
  if (!D.atoms || !D.atoms.length) return { proj: [], arrows: [], labels: [], scaleRef: 1 };
  const maxR = Math.max(2.8, ...D.atoms.map(a => Math.hypot(a.xyz[0], a.xyz[1], a.xyz[2])));
  const sc = Math.min(W, H) * 0.35 / maxR * zoom;
  const dist = maxR * 4.8;
  const cx = W * 0.5 + (usePan ? panX : 0);
  const cy = H * 0.5 + (usePan ? panY : 0);
  const proj = D.atoms.map((a, idx) => {
    const p = ap(R, a.xyz);
    const ps = dist / (dist - p[2]);
    return {
      i: idx, x: cx + p[0]*sc*ps, y: cy - p[1]*sc*ps, z: p[2],
      r: (RAD[a.el] || 0.34) * sc * ps, a, v: hVisible[idx]
    };
  });
  let mcx = 0, mcy = 0, mc = 0;
  for (const p of proj) { if (p.a.el !== 'H') { mcx += p.x; mcy += p.y; mc++; } }
  mcx /= Math.max(1, mc); mcy /= Math.max(1, mc);

  const scaleRef = Math.min(W, H) / 600.0;
  const arrows = [];
  noesyList.forEach((n, nIdx) => {
    const p1 = proj[n.i], p2 = proj[n.j];
    if (!p1 || !p2 || !p1.v || !p2.v) return;
    const dx = p2.x - p1.x, dy = p2.y - p1.y, L = Math.hypot(dx, dy);
    if (L < 2) return;
    const ux = dx / L, uy = dy / L;
    const nx = uy, ny = -ux;
    const mx = 0.5 * (p1.x + p2.x), my = 0.5 * (p1.y + p2.y);
    let bPx;
    if (n.bulge !== null && n.bulge !== undefined) {
      bPx = n.bulge * scaleRef;
    } else {
      let sgn;
      if (n.cat === 'beta') sgn = (ny > 0 ? -1 : 1);
      else if (n.cat === 'alpha') sgn = (ny > 0 ? 1 : -1);
      else sgn = ((mx - mcx)*nx + (my - mcy)*ny >= 0 ? 1 : -1);
      const bAuto = sgn * Math.min(58, Math.max(26, 0.34 * (L / scaleRef)));
      n.bulge = Math.round(bAuto);
      bPx = bAuto * scaleRef;
    }
    const qx = mx + 1.35 * bPx * nx, qy = my + 1.35 * bPx * ny;
    let t0x = qx - p1.x, t0y = qy - p1.y; const l0 = Math.hypot(t0x, t0y) || 1; t0x /= l0; t0y /= l0;
    let t3x = qx - p2.x, t3y = qy - p2.y; const l3 = Math.hypot(t3x, t3y) || 1; t3x /= l3; t3y /= l3;
    const pad = 4.2 * scaleRef;
    const s0x = p1.x + t0x * (p1.r + pad), s0y = p1.y + t0y * (p1.r + pad);
    const s3x = p2.x + t3x * (p2.r + pad), s3y = p2.y + t3y * (p2.r + pad);
    const c1x = s0x + 0.58 * (qx - s0x), c1y = s0y + 0.58 * (qy - s0y);
    const c2x = s3x + 0.58 * (qx - s3x), c2y = s3y + 0.58 * (qy - s3y);
    arrows.push({ nIdx, n, s0:[s0x,s0y], c1:[c1x,c1y], c2:[c2x,c2y], s3:[s3x,s3y] });
  });

  const linkedHs = new Set();
  for (const n of noesyList) { linkedHs.add(n.i); linkedHs.add(n.j); }
  const seenMethylLbl = new Set();
  const labels = [];
  for (const p of proj) {
    if (!p.v || p.a.el !== 'H') continue;
    if (!linkedHs.has(p.i)) continue;
    const lblTxt = hLabels[p.i];
    if (/^H3-/.test(lblTxt)) {
      if (seenMethylLbl.has(lblTxt)) continue;
      seenMethylLbl.add(lblTxt);
    }
    let dxN, dyN;
    if (labelOff[p.i]) {
      [dxN, dyN] = labelOff[p.i];
    } else {
      let vx = p.x - mcx, vy = p.y - mcy;
      const vl = Math.hypot(vx, vy) || 1;
      vx /= vl; vy /= vl;
      dxN = vx * 28; dyN = vy * 24;
    }
    labels.push({ i: p.i, text: lblTxt, x: p.x + dxN * scaleRef, y: p.y + dyN * scaleRef, linked: true });
  }
  return { proj, arrows, labels, scaleRef };
}

function drawDoubleArrowOnCtx(c, ar, col, dashArr, lw, scaleRef, isSelected) {
  const [s0x, s0y] = ar.s0, [c1x, c1y] = ar.c1, [c2x, c2y] = ar.c2, [s3x, s3y] = ar.s3;
  const hl = 10.5 * scaleRef, hw = hl * 0.37;
  let u0x = s0x - c1x, u0y = s0y - c1y; const l0 = Math.hypot(u0x, u0y) || 1; u0x /= l0; u0y /= l0;
  let u3x = s3x - c2x, u3y = s3y - c2y; const l3 = Math.hypot(u3x, u3y) || 1; u3x /= l3; u3y /= l3;
  const sh0x = s0x - u0x * hl * 0.72, sh0y = s0y - u0y * hl * 0.72;
  const sh3x = s3x - u3x * hl * 0.72, sh3y = s3y - u3y * hl * 0.72;

  c.save();
  if (isSelected) {
    c.strokeStyle = 'rgba(255, 215, 0, 0.78)';
    c.lineWidth = lw + 5.2 * scaleRef;
    c.lineCap = 'round';
    c.beginPath(); c.moveTo(sh0x, sh0y); c.bezierCurveTo(c1x, c1y, c2x, c2y, sh3x, sh3y); c.stroke();
  }
  c.strokeStyle = 'rgba(255,255,255,0.88)';
  c.lineWidth = lw + 2.4 * scaleRef;
  c.lineCap = 'round';
  c.beginPath(); c.moveTo(sh0x, sh0y); c.bezierCurveTo(c1x, c1y, c2x, c2y, sh3x, sh3y); c.stroke();

  c.strokeStyle = col;
  c.lineWidth = lw;
  if (dashArr && dashArr.length) c.setLineDash(dashArr.map(v => v * 1.9 * scaleRef));
  c.beginPath(); c.moveTo(sh0x, sh0y); c.bezierCurveTo(c1x, c1y, c2x, c2y, sh3x, sh3y); c.stroke();
  c.setLineDash([]);

  for (const [tx, ty, ux, uy] of [[s0x,s0y,u0x,u0y],[s3x,s3y,u3x,u3y]]) {
    const px = -uy, py = ux;
    const bcx = tx - ux * hl, bcy = ty - uy * hl;
    const ntx = tx - ux * hl * 0.72, nty = ty - uy * hl * 0.72;
    c.fillStyle = col;
    c.beginPath();
    c.moveTo(tx, ty);
    c.lineTo(bcx + px * hw, bcy + py * hw);
    c.lineTo(ntx, nty);
    c.lineTo(bcx - px * hw, bcy - py * hw);
    c.closePath(); c.fill();
  }
  c.restore();
}

function drawFormattedLabel(c, text, x, y, fontPx) {
  c.save();
  c.textBaseline = 'middle';
  const halo = Math.max(2.5, fontPx * 0.28);
  c.lineJoin = 'round';
  if (/^H3-/.test(text)) {
    const rest = text.slice(2);
    c.font = `700 ${fontPx}px Arial`;
    const wH = c.measureText('H').width, wR = c.measureText(rest).width;
    c.font = `700 ${fontPx * 0.72}px Arial`;
    const w3 = c.measureText('3').width;
    const sx = x - 0.5 * (wH + w3 + wR);
    c.textAlign = 'left';
    const drawParts = (stroke) => {
      c.font = `700 ${fontPx}px Arial`;
      if (stroke) c.strokeText('H', sx, y); else c.fillText('H', sx, y);
      c.font = `700 ${fontPx * 0.72}px Arial`;
      if (stroke) c.strokeText('3', sx + wH, y + fontPx * 0.22); else c.fillText('3', sx + wH, y + fontPx * 0.22);
      c.font = `700 ${fontPx}px Arial`;
      if (stroke) c.strokeText(rest, sx + wH + w3, y); else c.fillText(rest, sx + wH + w3, y);
    };
    c.strokeStyle = 'rgba(255,255,255,0.94)'; c.lineWidth = halo; drawParts(true);
    c.fillStyle = '#1A1A1A'; drawParts(false);
  } else {
    c.font = `700 ${fontPx}px Arial`;
    c.textAlign = 'center';
    c.strokeStyle = 'rgba(255,255,255,0.94)'; c.lineWidth = halo; c.strokeText(text, x, y);
    c.fillStyle = '#1A1A1A'; c.fillText(text, x, y);
  }
  c.restore();
}

function render3DBaseToCtx(c, W, H, scene, transparent = true) {
  c.clearRect(0, 0, W, H);
  if (!transparent) { c.fillStyle = '#FFFFFF'; c.fillRect(0, 0, W, H); }
  const { proj } = scene;
  if (!proj.length) return;
  const items = [];
  for (const [i, j, bo] of D.bonds) {
    if (proj[i] && proj[j] && proj[i].v && proj[j].v) {
      items.push({ t:'b', z: 0.5*(proj[i].z + proj[j].z), p1: proj[i], p2: proj[j], bo });
    }
  }
  for (const p of proj) if (p.v) items.push({ t:'a', z: p.z, p });
  items.sort((a, b) => a.z - b.z);

  for (const o of items) {
    if (o.t === 'b') {
      const { p1, p2, bo } = o;
      const dx = p2.x - p1.x, dy = p2.y - p1.y, L = Math.hypot(dx, dy) || 1;
      const nx = -dy / L, ny = dx / L;
      const w = (p1.a.el === 'H' || p2.a.el === 'H') ? Math.max(2.0, p1.r * 0.42) : Math.max(3.2, p1.r * 0.54);
      const offs = bo === 2 ? [-w * 0.52, w * 0.52] : (bo === 3 ? [-w*0.8, 0, w*0.8] : [0]);
      const bw = bo >= 2 ? w * 0.64 : w;
      for (const off of offs) {
        const x1 = p1.x + nx*off, y1 = p1.y + ny*off, x2 = p2.x + nx*off, y2 = p2.y + ny*off;
        const xm = 0.5*(x1+x2), ym = 0.5*(y1+y2);
        c.lineCap = 'round';
        c.strokeStyle = '#2B2B2B'; c.lineWidth = bw + Math.max(1.4, bw * 0.34);
        c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2, y2); c.stroke();
        c.strokeStyle = getAtomHex(p1.a.el); c.lineWidth = bw;
        c.beginPath(); c.moveTo(x1, y1); c.lineTo(xm, ym); c.stroke();
        c.strokeStyle = getAtomHex(p2.a.el);
        c.beginPath(); c.moveTo(xm, ym); c.lineTo(x2, y2); c.stroke();
      }
    } else {
      const p = o.p;
      const col = getAtomHex(p.a.el);
      const g = c.createRadialGradient(p.x - p.r*0.32, p.y - p.r*0.32, p.r*0.08, p.x, p.y, p.r);
      g.addColorStop(0, shadeHex(col, 0.72));
      g.addColorStop(0.52, col);
      g.addColorStop(1, shadeHex(col, -0.36));
      c.beginPath(); c.arc(p.x, p.y, p.r, 0, Math.PI*2);
      c.fillStyle = g; c.fill();
      c.strokeStyle = (pickStartIdx === p.i) ? '#FFD700' : '#2B2B2B';
      c.lineWidth = (pickStartIdx === p.i) ? Math.max(2.5, p.r * 0.25) : Math.max(0.9, p.r * 0.08);
      c.stroke();
    }
  }
}

function renderFullSceneToCtx(c, W, H, opts = {}) {
  const { transparent = false, showArrows = true, showLabels = true, showLegend = false, highlightSel = false, usePan = true } = opts;
  const scene = computeScene(W, H, usePan);
  render3DBaseToCtx(c, W, H, scene, transparent);

  if (showArrows) {
    const lw = 2.1 * scene.scaleRef;
    for (const ar of scene.arrows) {
      const st = getNoesyStyle(ar.n.cat);
      const dash = Array.isArray(st.mpl_ls) ? st.mpl_ls : [];
      drawDoubleArrowOnCtx(c, ar, st.color, dash, lw, scene.scaleRef, highlightSel && selNoesyIdx === ar.nIdx);
    }
  }
  if (showLabels) {
    const fpx = (getPreset().panel_b.label_font_pt || 6.5) * 1.65 * scene.scaleRef;
    for (const lb of scene.labels) drawFormattedLabel(c, lb.text, lb.x, lb.y, fpx);
  }
  if (showLegend) {
    const cats = activeCategories();
    if (cats.length) {
      const yL = H - 28 * scene.scaleRef;
      const fpx = 13 * scene.scaleRef;
      c.save();
      c.strokeStyle = '#D8D8D8'; c.lineWidth = 1.0 * scene.scaleRef;
      c.beginPath(); c.moveTo(28*scene.scaleRef, yL - 18*scene.scaleRef); c.lineTo(W - 28*scene.scaleRef, yL - 18*scene.scaleRef); c.stroke();
      const itemW = (W - 80 * scene.scaleRef) / cats.length;
      cats.forEach((cat, idx) => {
        const st = getNoesyStyle(cat);
        const xl = 44 * scene.scaleRef + idx * itemW;
        const fakeAr = {
          s0:[xl, yL+2*scene.scaleRef], c1:[xl+14*scene.scaleRef, yL-8*scene.scaleRef],
          c2:[xl+30*scene.scaleRef, yL-8*scene.scaleRef], s3:[xl+44*scene.scaleRef, yL+2*scene.scaleRef]
        };
        drawDoubleArrowOnCtx(c, fakeAr, st.color, Array.isArray(st.mpl_ls)?st.mpl_ls:[], 1.9*scene.scaleRef, scene.scaleRef*0.78, false);
        c.font = `700 ${fpx}px Arial`; c.fillStyle = '#1A1A1A'; c.textAlign = 'left'; c.textBaseline = 'middle';
        c.fillText(st.legend, xl + 52 * scene.scaleRef, yL);
      });
      c.restore();
    }
  }
  return scene;
}

// =========================================================================
// INTERACTIVE CANVAS + SIDEBAR UI
// =========================================================================
const cv = document.getElementById('cv'), ctx = cv.getContext('2d');
const wrap = document.getElementById('wrap'), tip = document.getElementById('tip');
const toast = document.getElementById('toast'), statusBar = document.getElementById('statusBar');
let lastScene = null;

function resize() {
  const dpr = window.devicePixelRatio || 1;
  const r = wrap.getBoundingClientRect();
  cv.width = Math.max(10, Math.round(r.width * dpr));
  cv.height = Math.max(10, Math.round(r.height * dpr));
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  draw();
}
window.addEventListener('resize', resize);

function draw() {
  const W = wrap.clientWidth, H = wrap.clientHeight;
  const showL = document.getElementById('optShowL').checked;
  lastScene = renderFullSceneToCtx(ctx, W, H, {
    transparent: false, showArrows: true, showLabels: showL, showLegend: false, highlightSel: true, usePan: true
  });
  updateLegendOverlay();
}

function updateLegendOverlay() {
  const bar = document.getElementById('legend-bar');
  const cats = activeCategories();
  if (!cats.length) { bar.style.display = 'none'; return; }
  bar.style.display = 'flex';
  bar.innerHTML = cats.map(cat => {
    const st = getNoesyStyle(cat);
    const dash = cat === 'alpha' ? 'stroke-dasharray="5,3"' : (cat === 'interdomain' ? 'stroke-dasharray="6,2,1.5,2,1.5,2"' : '');
    return `<div class="lg-item"><svg width="32" height="12"><path d="M2,8 Q16,1 30,8" fill="none" stroke="${st.color}" stroke-width="2" ${dash}/></svg><span>${st.legend}</span></div>`;
  }).join('');
}

function updateStyleButtons() {
  document.getElementById('stJACS').classList.toggle('active', curStyle === 'JACS风');
  document.getElementById('stJNP').classList.toggle('active', curStyle === 'JNP风');
  draw();
  renderNoesyList();
}

function setMode(m) {
  mode = m; pickStartIdx = null;
  ['mView','mBeta','mAlpha','mInter','mToggleH'].forEach(id => document.getElementById(id).classList.remove('active'));
  const mapId = { view:'mView', add_beta:'mBeta', add_alpha:'mAlpha', add_inter:'mInter', toggle_h:'mToggleH' };
  document.getElementById(mapId[m]).classList.add('active');
  wrap.className = m === 'view' ? 'grab' : (m === 'toggle_h' ? 'pointer' : 'cross');
  const hints = {
    view: '拖拽旋转 3D，拖 H- 标签调位，点箭头选中后按 Delete 删除，Ctrl+Z 多步撤回',
    add_beta: '【连 β-face】请依次点击两个白色氢球（若未显示目标氢，请先在右侧勾选或点原子显隐 H）',
    add_alpha: '【连 α-face】请依次点击两个白色氢球建立虚线 NOESY 箭头',
    add_inter: '【连 跨环/Interdomain】请依次点击两个跨结构域氢球（可选第三色组）',
    toggle_h: '【显隐氢模式】点击任意碳/杂原子切换其全部氢的显示，或点击单个白氢隐藏它'
  };
  statusBar.textContent = hints[m];
  draw();
}

function renderHList() {
  const q = (document.getElementById('hSearch').value || '').trim().toLowerCase();
  const groups = new Map();
  let visCnt = 0, totH = 0;
  (D.atoms || []).forEach((a, idx) => {
    if (a.el !== 'H') return;
    totH++;
    if (hVisible[idx]) visCnt++;
    const pk = a.parent || 'Other';
    if (!groups.has(pk)) groups.set(pk, []);
    groups.get(pk).push(idx);
  });
  document.getElementById('hCount').textContent = `已显 ${visCnt} / ${totH}`;
  const container = document.getElementById('hList');
  container.innerHTML = '';
  for (const [pk, idxs] of groups.entries()) {
    const matchGrp = !q || pk.toLowerCase().includes(q) || idxs.some(i => hLabels[i].toLowerCase().includes(q) || D.atoms[i].name.toLowerCase().includes(q));
    if (!matchGrp) continue;
    const row = document.createElement('div'); row.className = 'h-grp';
    const pl = document.createElement('span'); pl.className = 'h-parent'; pl.textContent = pk.replace(/'/g, '′');
    row.appendChild(pl);
    for (const hi of idxs) {
      const chip = document.createElement('span'); chip.className = 'h-chip' + (hVisible[hi] ? ' on' : '');
      const cb = document.createElement('input'); cb.type = 'checkbox'; cb.checked = hVisible[hi];
      cb.addEventListener('change', () => { pushUndo(); hVisible[hi] = cb.checked; chip.classList.toggle('on', cb.checked); draw(); updateHCountOnly(); });
      const inp = document.createElement('input'); inp.type = 'text'; inp.value = hLabels[hi]; inp.title = `${D.atoms[hi].name}（可改名）`;
      inp.addEventListener('focus', () => { inp._prev = hLabels[hi]; });
      inp.addEventListener('change', () => { if (inp._prev !== hLabels[hi]) { const cur = hLabels[hi]; hLabels[hi] = inp._prev; pushUndo(); hLabels[hi] = cur; } });
      inp.addEventListener('input', () => { hLabels[hi] = inp.value || D.atoms[hi].name; draw(); renderNoesyList(); });
      chip.appendChild(cb); chip.appendChild(inp); row.appendChild(chip);
    }
    container.appendChild(row);
  }
}
function updateHCountOnly() {
  let v = 0, t = 0;
  (D.atoms || []).forEach((a, i) => { if (a.el === 'H') { t++; if (hVisible[i]) v++; } });
  document.getElementById('hCount').textContent = `已显 ${v} / ${t}`;
}

function renderNoesyList() {
  const box = document.getElementById('nList');
  document.getElementById('nCount').textContent = `${noesyList.length} 条`;
  box.innerHTML = '';
  if (!noesyList.length) {
    box.innerHTML = '<div style="font-size:11.5px;color:#94a3b8;padding:6px">暂无 NOESY 箭头，点击上方「➕ 连 β-face / α-face」即可添加。</div>';
    updateHistoryButtons();
    return;
  }
  noesyList.forEach((n, idx) => {
    const d = dist3D(n.i, n.j);
    const el = document.createElement('div'); el.className = 'n-item' + (selNoesyIdx === idx ? ' sel' : '');
    el.addEventListener('click', (e) => { if (e.target.tagName !== 'BUTTON' && e.target.tagName !== 'INPUT') { selNoesyIdx = idx; renderNoesyList(); updateHistoryButtons(); draw(); } });
    const top = document.createElement('div'); top.className = 'n-top';
    const lbl = document.createElement('span');
    lbl.innerHTML = `<span class="n-lbl">${hLabels[n.i]} ↔ ${hLabels[n.j]}</span><span class="n-dist ${d>4.0?'warn':''}">(${d.toFixed(2)} Å)</span>`;
    const right = document.createElement('span'); right.style.display = 'inline-flex'; right.style.alignItems = 'center'; right.style.gap = '3px';
    const pills = document.createElement('span'); pills.className = 'cat-pills';
    for (const [catKey, shortTxt, cls] of [['beta','β','b'],['alpha','α','a'],['interdomain','跨环','i']]) {
      const b = document.createElement('button'); b.className = `cp ${cls}` + (n.cat === catKey ? ' on' : '');
      b.textContent = shortTxt;
      b.addEventListener('click', (ev) => { ev.stopPropagation(); pushUndo(); n.cat = catKey; n.bulge = null; selNoesyIdx = idx; draw(); renderNoesyList(); });
      pills.appendChild(b);
    }
    const del = document.createElement('button'); del.className = 'del-btn'; del.textContent = '✕'; del.title = '删除此条 NOESY';
    del.addEventListener('click', (ev) => { ev.stopPropagation(); selNoesyIdx = idx; deleteSelectedNoesy(); });
    right.appendChild(pills); right.appendChild(del);
    top.appendChild(lbl); top.appendChild(right); el.appendChild(top);
    if (selNoesyIdx === idx) {
      const sl = document.createElement('div'); sl.className = 'n-slider';
      sl.innerHTML = `<span>弧度</span><input type="range" min="-150" max="150" step="2" value="${n.bulge||0}"><span>${Math.round(n.bulge||0)}</span>`;
      const rng = sl.querySelector('input'), valSp = sl.querySelectorAll('span')[1];
      rng.addEventListener('pointerdown', () => pushUndo());
      rng.addEventListener('input', () => { n.bulge = Number(rng.value); valSp.textContent = rng.value; draw(); });
      el.appendChild(sl);
    }
    box.appendChild(el);
  });
  updateHistoryButtons();
}

// Mouse hit-testing & interactions
let dragKind = null; // 'rot' | 'pan' | 'label'
let dragLblIdx = null;
let dragLblSnapDone = false;
let lx = 0, ly = 0, moved = false;

function hitTestLabel(mx, my) {
  if (!lastScene || !document.getElementById('optShowL').checked) return null;
  for (const lb of lastScene.labels) {
    if (Math.abs(mx - lb.x) < 26 && Math.abs(my - lb.y) < 12) return lb.i;
  }
  return null;
}
function hitTestAtom(mx, my, onlyH = false) {
  if (!lastScene) return null;
  let best = null, bz = -1e9;
  for (const p of lastScene.proj) {
    if (!p.v) continue;
    if (onlyH && p.a.el !== 'H') continue;
    if (Math.hypot(p.x - mx, p.y - my) <= Math.max(p.r + 5, 11) && p.z > bz) { bz = p.z; best = p; }
  }
  return best;
}
function hitTestArrow(mx, my) {
  if (!lastScene) return null;
  let best = null, bd = 14;
  for (const ar of lastScene.arrows) {
    for (let t = 0.1; t <= 0.9; t += 0.1) {
      const mt = 1 - t;
      const bx = mt*mt*mt*ar.s0[0] + 3*mt*mt*t*ar.c1[0] + 3*mt*t*t*ar.c2[0] + t*t*t*ar.s3[0];
      const by = mt*mt*mt*ar.s0[1] + 3*mt*mt*t*ar.c1[1] + 3*mt*t*t*ar.c2[1] + t*t*t*ar.s3[1];
      const d = Math.hypot(mx - bx, my - by);
      if (d < bd) { bd = d; best = ar.nIdx; }
    }
  }
  return best;
}

cv.addEventListener('contextmenu', e => e.preventDefault());
cv.addEventListener('mousedown', e => {
  const rect = cv.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;
  lx = e.clientX; ly = e.clientY; moved = false;

  if (mode === 'view') {
    const li = hitTestLabel(mx, my);
    if (li !== null && e.button === 0) {
      dragKind = 'label'; dragLblIdx = li; dragLblSnapDone = false; return;
    }
    dragKind = (e.button === 2 || e.shiftKey) ? 'pan' : 'rot';
  }
});

window.addEventListener('mousemove', e => {
  const rect = cv.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;
  if (dragKind) {
    const dx = e.clientX - lx, dy = e.clientY - ly;
    if (Math.hypot(dx, dy) > 2) moved = true;
    lx = e.clientX; ly = e.clientY;
    if (dragKind === 'rot') {
      R = mm(rx(dy * 0.008), mm(ry(dx * 0.008), R)); draw();
    } else if (dragKind === 'pan') {
      panX += dx; panY += dy; draw();
    } else if (dragKind === 'label' && lastScene) {
      if (!dragLblSnapDone) { pushUndo(); dragLblSnapDone = true; }
      const p = lastScene.proj[dragLblIdx];
      labelOff[dragLblIdx] = [(mx - p.x) / lastScene.scaleRef, (my - p.y) / lastScene.scaleRef];
      draw();
    }
    return;
  }
  if (mx >= 0 && mx <= rect.width && my >= 0 && my <= rect.height) {
    const h = hitTestAtom(mx, my, false);
    if (h) {
      tip.style.display = 'block';
      tip.style.left = (mx + 14) + 'px'; tip.style.top = (my - 12) + 'px';
      const lbl = h.a.el === 'H' ? hLabels[h.i] : `${h.a.el}-${h.a.jnp}`;
      tip.textContent = `${lbl} (${h.a.name}, ${h.a.el})`;
    } else tip.style.display = 'none';
  }
});

window.addEventListener('mouseup', () => { dragKind = null; dragLblIdx = null; dragLblSnapDone = false; });

cv.addEventListener('click', e => {
  if (moved) return;
  const rect = cv.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;

  if (mode === 'view') {
    const ai = hitTestArrow(mx, my);
    selNoesyIdx = ai;
    renderNoesyList(); draw();
    return;
  }
  if (mode === 'toggle_h') {
    const hit = hitTestAtom(mx, my, false);
    if (!hit) return;
    pushUndo();
    if (hit.a.el === 'H') {
      hVisible[hit.i] = false;
    } else {
      const attached = [];
      for (const [i, j] of D.bonds) {
        if (i === hit.i && D.atoms[j].el === 'H') attached.push(j);
        if (j === hit.i && D.atoms[i].el === 'H') attached.push(i);
      }
      if (attached.length) {
        const anyOff = attached.some(idx => !hVisible[idx]);
        attached.forEach(idx => hVisible[idx] = anyOff);
      }
    }
    renderHList(); draw();
    return;
  }
  if (mode.startsWith('add_')) {
    const hit = hitTestAtom(mx, my, true);
    if (!hit) { showToast('请点击白色氢球（如目标氢未显示，请先勾选显示）', true); return; }
    if (pickStartIdx === null) {
      pickStartIdx = hit.i;
      statusBar.textContent = `已选起点 ${hLabels[hit.i]}，请点击第二个氢球完成连线...`;
      draw();
    } else if (pickStartIdx === hit.i) {
      pickStartIdx = null; setMode(mode);
    } else {
      pushUndo();
      const cat = mode === 'add_beta' ? 'beta' : (mode === 'add_alpha' ? 'alpha' : 'interdomain');
      const dup = noesyList.findIndex(n => (n.i===pickStartIdx && n.j===hit.i) || (n.i===hit.i && n.j===pickStartIdx));
      if (dup >= 0) {
        noesyList[dup].cat = cat; selNoesyIdx = dup;
        showToast(`已更新 ${hLabels[pickStartIdx]} ↔ ${hLabels[hit.i]} 类型`);
      } else {
        hVisible[pickStartIdx] = true; hVisible[hit.i] = true;
        noesyList.push({ i: pickStartIdx, j: hit.i, cat, bulge: null });
        selNoesyIdx = noesyList.length - 1;
        const d = dist3D(pickStartIdx, hit.i);
        showToast(`已添加 ${hLabels[pickStartIdx]} ↔ ${hLabels[hit.i]} (${d.toFixed(2)} Å)`);
      }
      pickStartIdx = null;
      renderHList(); renderNoesyList(); draw();
    }
  }
});

cv.addEventListener('wheel', e => {
  e.preventDefault();
  zoom = Math.min(2.8, Math.max(0.45, zoom * (e.deltaY < 0 ? 1.08 : 0.92)));
  draw();
}, { passive: false });

// Keyboard shortcuts: Ctrl+Z / Ctrl+Y / Delete / Escape
window.addEventListener('keydown', e => {
  if (e.target && (e.target.tagName === 'INPUT' || e.target.tagName === 'TEXTAREA')) return;
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') {
    e.preventDefault();
    if (e.shiftKey) doRedo(); else doUndo();
  } else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'y') {
    e.preventDefault(); doRedo();
  } else if (e.key === 'Delete' || e.key === 'Backspace') {
    if (selNoesyIdx !== null) { e.preventDefault(); deleteSelectedNoesy(); }
  } else if (e.key === 'Escape') {
    pickStartIdx = null; setMode('view');
  }
});

// Drag-and-drop file import onto canvas
const dropOverlay = document.getElementById('drop-overlay');
wrap.addEventListener('dragover', e => { e.preventDefault(); dropOverlay.style.display = 'flex'; });
wrap.addEventListener('dragleave', e => { if (!wrap.contains(e.relatedTarget)) dropOverlay.style.display = 'none'; });
wrap.addEventListener('drop', e => {
  e.preventDefault(); dropOverlay.style.display = 'none';
  const file = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
  if (!file) return;
  const r = new FileReader();
  r.onload = () => handleFileText(file.name, r.result);
  r.readAsText(file);
});

function showToast(msg, isWarn = false) {
  toast.style.color = isWarn ? '#c05621' : '#00875a';
  toast.textContent = msg;
  clearTimeout(showToast._t);
  showToast._t = setTimeout(() => toast.textContent = '', 3800);
}

// =========================================================================
// EXPORT 1: HIGH-RES PNG (2400 x 2100, 3D NOESY ONLY)
// =========================================================================
function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a'); a.href = url; a.download = filename;
  document.body.appendChild(a); a.click(); document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

function renderOffscreenBasePNG(W = 2000, H = 1750) {
  const c = document.createElement('canvas'); c.width = W; c.height = H;
  const g = c.getContext('2d');
  const scene = computeScene(W, H, false);
  render3DBaseToCtx(g, W, H, scene, true);
  return { dataUrl: c.toDataURL('image/png'), scene, W, H };
}

document.getElementById('expPng').addEventListener('click', () => {
  if (!D.atoms || !D.atoms.length) return showToast('请先导入 3D 分子文件', true);
  const W = 2400, H = 2100;
  const c = document.createElement('canvas'); c.width = W; c.height = H;
  const g = c.getContext('2d');
  renderFullSceneToCtx(g, W, H, {
    transparent: document.getElementById('optTrans').checked,
    showArrows: true,
    showLabels: document.getElementById('optShowL').checked,
    showLegend: document.getElementById('optLeg').checked,
    highlightSel: false, usePan: false
  });
  c.toBlob(blob => {
    downloadBlob(blob, `${curSafeId()}_3D_NOESY_${curStyle}.png`);
    showToast('✓ 已导出 2400×2100 高清 PNG（仅 3D NOESY 图）！');
  }, 'image/png');
});

// =========================================================================
// EXPORT 2: EDITABLE LAYERED VECTOR SVG (3D NOESY ONLY)
// =========================================================================
function escXml(s) {
  return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}

document.getElementById('expSvg').addEventListener('click', () => {
  if (!D.atoms || !D.atoms.length) return showToast('请先导入 3D 分子文件', true);
  const { dataUrl, scene, W, H } = renderOffscreenBasePNG(1800, 1575);
  const parts = [];
  parts.push(`<?xml version="1.0" encoding="UTF-8"?>`);
  parts.push(`<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${W/3}" height="${H/3}" viewBox="0 0 ${W} ${H}">`);
  if (!document.getElementById('optTrans').checked) parts.push(`<rect width="${W}" height="${H}" fill="#FFFFFF"/>`);
  parts.push(`<g id="Layer_3D_Base"><image href="${dataUrl}" x="0" y="0" width="${W}" height="${H}"/></g>`);
  parts.push(`<g id="Layer_NOESY_Arrows">`);
  const lw = (2.1 * scene.scaleRef).toFixed(2);
  const hl = 10.5 * scene.scaleRef, hw = hl * 0.37;
  for (const ar of scene.arrows) {
    const st = getNoesyStyle(ar.n.cat);
    const [s0x,s0y] = ar.s0, [c1x,c1y] = ar.c1, [c2x,c2y] = ar.c2, [s3x,s3y] = ar.s3;
    let u0x = s0x-c1x, u0y = s0y-c1y; const l0 = Math.hypot(u0x,u0y)||1; u0x/=l0; u0y/=l0;
    let u3x = s3x-c2x, u3y = s3y-c2y; const l3 = Math.hypot(u3x,u3y)||1; u3x/=l3; u3y/=l3;
    const sh0x = s0x-u0x*hl*0.72, sh0y = s0y-u0y*hl*0.72;
    const sh3x = s3x-u3x*hl*0.72, sh3y = s3y-u3y*hl*0.72;
    const dashAttr = Array.isArray(st.mpl_ls) ? ` stroke-dasharray="${st.mpl_ls.map(v=>(v*1.9*scene.scaleRef).toFixed(1)).join(',')}"` : '';
    const dPath = `M ${sh0x.toFixed(1)},${sh0y.toFixed(1)} C ${c1x.toFixed(1)},${c1y.toFixed(1)} ${c2x.toFixed(1)},${c2y.toFixed(1)} ${sh3x.toFixed(1)},${sh3y.toFixed(1)}`;
    parts.push(`<path d="${dPath}" fill="none" stroke="#FFFFFF" stroke-width="${(2.1*scene.scaleRef+2.4*scene.scaleRef).toFixed(2)}" stroke-linecap="round" opacity="0.85"/>`);
    parts.push(`<path d="${dPath}" fill="none" stroke="${st.color}" stroke-width="${lw}" stroke-linecap="round"${dashAttr}/>`);
    for (const [tx,ty,ux,uy] of [[s0x,s0y,u0x,u0y],[s3x,s3y,u3x,u3y]]) {
      const px = -uy, py = ux;
      const pts = `${tx.toFixed(1)},${ty.toFixed(1)} ${(tx-ux*hl+px*hw).toFixed(1)},${(ty-uy*hl+py*hw).toFixed(1)} ${(tx-ux*hl*0.72).toFixed(1)},${(ty-uy*hl*0.72).toFixed(1)} ${(tx-ux*hl-px*hw).toFixed(1)},${(ty-uy*hl-py*hw).toFixed(1)}`;
      parts.push(`<polygon points="${pts}" fill="${st.color}"/>`);
    }
  }
  parts.push(`</g>`);
  if (document.getElementById('optShowL').checked) {
    const fpx = (13.5 * scene.scaleRef).toFixed(1);
    parts.push(`<g id="Layer_H_Labels" font-family="Arial" font-weight="700" font-size="${fpx}" text-anchor="middle" dominant-baseline="central">`);
    for (const lb of scene.labels) {
      let inner = escXml(lb.text);
      if (/^H3-/.test(lb.text)) inner = `H<tspan font-size="${(13.5*0.72*scene.scaleRef).toFixed(1)}" dy="${(3.2*scene.scaleRef).toFixed(1)}">3</tspan><tspan dy="${(-3.2*scene.scaleRef).toFixed(1)}">${escXml(lb.text.slice(2))}</tspan>`;
      parts.push(`<text x="${lb.x.toFixed(1)}" y="${lb.y.toFixed(1)}" stroke="#FFFFFF" stroke-width="${(3.4*scene.scaleRef).toFixed(1)}" paint-order="stroke" fill="#1A1A1A">${inner}</text>`);
    }
    parts.push(`</g>`);
  }
  parts.push(`</svg>`);
  downloadBlob(new Blob([parts.join('\n')], { type: 'image/svg+xml;charset=utf-8' }), `${curSafeId()}_3D_NOESY_${curStyle}.svg`);
  showToast('✓ 已导出分层矢量 SVG（仅 3D NOESY 图）！');
});

// =========================================================================
// EXPORT 3: PURE-JS ZERO-DEPENDENCY 1-SLIDE NATIVE EDITABLE PPTX (3D NOESY ONLY)
// =========================================================================
const CRC_TBL = (() => {
  const t = new Uint32Array(256);
  for (let n = 0; n < 256; n++) {
    let c = n;
    for (let k = 0; k < 8; k++) c = (c & 1) ? (0xEDB88320 ^ (c >>> 1)) : (c >>> 1);
    t[n] = c >>> 0;
  }
  return t;
})();
function crc32(bytes) {
  let c = 0xFFFFFFFF;
  for (let i = 0; i < bytes.length; i++) c = CRC_TBL[(c ^ bytes[i]) & 0xFF] ^ (c >>> 8);
  return (c ^ 0xFFFFFFFF) >>> 0;
}
function strToBytes(s) { return new TextEncoder().encode(s); }
function b64ToBytes(dataUrl) {
  const b64 = dataUrl.includes(',') ? dataUrl.split(',')[1] : dataUrl;
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}
function makeZip(entries) {
  const locals = [], centrals = [];
  let offset = 0;
  for (const { name, data } of entries) {
    const nb = strToBytes(name);
    const db = (typeof data === 'string') ? strToBytes(data) : data;
    const crc = crc32(db);
    const lh = new Uint8Array(30 + nb.length);
    const lv = new DataView(lh.buffer);
    lv.setUint32(0, 0x04034B50, true);
    lv.setUint16(4, 20, true);
    lv.setUint16(6, 0x0800, true);
    lv.setUint16(8, 0, true);
    lv.setUint32(14, crc, true);
    lv.setUint32(18, db.length, true);
    lv.setUint32(22, db.length, true);
    lv.setUint16(26, nb.length, true);
    lh.set(nb, 30);
    locals.push(lh, db);

    const ch = new Uint8Array(46 + nb.length);
    const cvv = new DataView(ch.buffer);
    cvv.setUint32(0, 0x02014B50, true);
    cvv.setUint16(4, 20, true);
    cvv.setUint16(6, 20, true);
    cvv.setUint16(8, 0x0800, true);
    cvv.setUint16(10, 0, true);
    cvv.setUint32(16, crc, true);
    cvv.setUint32(20, db.length, true);
    cvv.setUint32(24, db.length, true);
    cvv.setUint16(28, nb.length, true);
    cvv.setUint32(42, offset, true);
    ch.set(nb, 46);
    centrals.push(ch);
    offset += lh.length + db.length;
  }
  const cdSize = centrals.reduce((s, a) => s + a.length, 0);
  const eocd = new Uint8Array(22);
  const ev = new DataView(eocd.buffer);
  ev.setUint32(0, 0x06054B50, true);
  ev.setUint16(8, entries.length, true);
  ev.setUint16(10, entries.length, true);
  ev.setUint32(12, cdSize, true);
  ev.setUint32(16, offset, true);
  const out = new Uint8Array(offset + cdSize + 22);
  let pos = 0;
  for (const b of locals) { out.set(b, pos); pos += b.length; }
  for (const b of centrals) { out.set(b, pos); pos += b.length; }
  out.set(eocd, pos);
  return out;
}

function buildEditablePptxBytes(panelBDataUrl, sceneB, WB, HB) {
  // Clean 1-slide editable PPTX containing ONLY the 3D NOESY figure (+ optional editable bottom legend)!
  const EMU = 914400, EPT = 12700;
  const SLIDE_W = 8.0, SLIDE_H = 5.6;
  let sidCounter = 100;
  const nextId = () => (++sidCounter);

  const picXml = (rId, xIn, yIn, wIn, hIn, name) =>
    `<p:pic><p:nvPicPr><p:cNvPr id="${nextId()}" name="${escXml(name)}"/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>` +
    `<p:blipFill><a:blip r:embed="${rId}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>` +
    `<p:spPr><a:xfrm><a:off x="${Math.round(xIn*EMU)}" y="${Math.round(yIn*EMU)}"/><a:ext cx="${Math.round(wIn*EMU)}" cy="${Math.round(hIn*EMU)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>`;

  const bezXml = (ptsIn, hex, lwPt, dash, headType, tailType, name) => {
    const xs = ptsIn.map(p => p[0]), ys = ptsIn.map(p => p[1]);
    const x0 = Math.min(...xs) - 0.02, x1 = Math.max(...xs) + 0.02;
    const y0 = Math.min(...ys) - 0.02, y1 = Math.max(...ys) + 0.02;
    const bw = Math.max(x1 - x0, 0.05), bh = Math.max(y1 - y0, 0.05);
    const lp = ptsIn.map(p => [Math.round((p[0]-x0)/bw*10000), Math.round((p[1]-y0)/bh*10000)]);
    const col = hex.replace('#', '').toUpperCase();
    return `<p:sp><p:nvSpPr><p:cNvPr id="${nextId()}" name="${escXml(name)}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>` +
      `<p:spPr><a:xfrm><a:off x="${Math.round(x0*EMU)}" y="${Math.round(y0*EMU)}"/><a:ext cx="${Math.round(bw*EMU)}" cy="${Math.round(bh*EMU)}"/></a:xfrm>` +
      `<a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l="0" t="0" r="10000" b="10000"/>` +
      `<a:pathLst><a:path w="10000" h="10000" fill="none"><a:moveTo><a:pt x="${lp[0][0]}" y="${lp[0][1]}"/></a:moveTo>` +
      `<a:cubicBezTo><a:pt x="${lp[1][0]}" y="${lp[1][1]}"/><a:pt x="${lp[2][0]}" y="${lp[2][1]}"/><a:pt x="${lp[3][0]}" y="${lp[3][1]}"/></a:cubicBezTo>` +
      `</a:path></a:pathLst></a:custGeom><a:noFill/>` +
      `<a:ln w="${Math.round(lwPt*EPT)}" cap="rnd"><a:solidFill><a:srgbClr val="${col}"/></a:solidFill><a:prstDash val="${dash}"/>` +
      `<a:headEnd type="${headType}" w="med" len="med"/><a:tailEnd type="${tailType}" w="med" len="med"/></a:ln></p:spPr></p:sp>`;
  };

  const tbXml = (cxIn, cyIn, text, fPt, align = 'ctr', wIn = 0.78, hIn = 0.24, color = '1A1A1A', bold = 1) => {
    const x0 = cxIn - 0.5 * wIn, y0 = cyIn - 0.5 * hIn;
    const sz = Math.round(fPt * 100);
    const mkRun = (t, baseAttr = '') =>
      `<a:r><a:rPr lang="en-US" sz="${sz}" b="${bold}"${baseAttr}><a:solidFill><a:srgbClr val="${color}"/></a:solidFill><a:latin typeface="Arial"/><a:ea typeface="SimSun"/></a:rPr><a:t>${escXml(t)}</a:t></a:r>`;
    let runs;
    if (/^H3-/.test(text)) runs = mkRun('H') + mkRun('3', ' baseline="-25000"') + mkRun(text.slice(2));
    else runs = mkRun(text);
    return `<p:sp><p:nvSpPr><p:cNvPr id="${nextId()}" name="Text_${escXml(text)}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>` +
      `<p:spPr><a:xfrm><a:off x="${Math.round(x0*EMU)}" y="${Math.round(y0*EMU)}"/><a:ext cx="${Math.round(wIn*EMU)}" cy="${Math.round(hIn*EMU)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/></p:spPr>` +
      `<p:txBody><a:bodyPr wrap="none" lIns="0" tIns="0" rIns="0" bIns="0" anchor="ctr"/><a:lstStyle/><a:p><a:pPr algn="${align}"/>${runs}</a:p></p:txBody></p:sp>`;
  };

  const cats = activeCategories();
  const showLeg = document.getElementById('optLeg').checked && cats.length > 0;
  const hB = showLeg ? 4.45 : 4.95;
  const wB = Math.min(7.2, hB * (WB / HB));
  const hReal = wB * (HB / WB);
  const bx = 0.5 * (SLIDE_W - wB), by = 0.22;
  const sx = wB / WB, sy = hReal / HB;

  const pbCfg = getPreset().panel_b || {};
  const pptLw = Math.round(((pbCfg.arrow_lw_pt || 0.84) * (hReal / 2.95) * 1.15) * 100) / 100;
  const pptFpt = Math.round(((pbCfg.label_font_pt || 6.5) * (hReal / 2.95)) * 10) / 10;
  const shapes = [picXml('rId2', bx, by, wB, hReal, '3D_Structure_Base')];
  for (const ar of sceneB.arrows) {
    const st = getNoesyStyle(ar.n.cat);
    const pts = [ar.s0, ar.c1, ar.c2, ar.s3].map(p => [bx + p[0]*sx, by + p[1]*sy]);
    shapes.push(bezXml(pts, st.color, pptLw, st.ppt_dash || 'solid', 'triangle', 'triangle', `NOESY_${ar.n.cat}_${hLabels[ar.n.i]}_${hLabels[ar.n.j]}`));
  }
  if (document.getElementById('optShowL').checked) {
    for (const lb of sceneB.labels) {
      shapes.push(tbXml(bx + lb.x*sx, by + lb.y*sy, lb.text, pptFpt, 'ctr', 0.68, 0.22));
    }
  }
  if (showLeg) {
    const yL = SLIDE_H - 0.36;
    shapes.push(bezXml([[0.45,yL-0.20],[2.8,yL-0.20],[5.2,yL-0.20],[SLIDE_W-0.45,yL-0.20]], '#D8D8D8', 0.75, 'solid', 'none', 'none', 'Legend_Line'));
    const span = Math.min(SLIDE_W - 1.2, cats.length * 2.25);
    const xStart = 0.5 * (SLIDE_W - span);
    const step = span / cats.length;
    cats.forEach((cat, idx) => {
      const st = getNoesyStyle(cat);
      const xl = xStart + idx * step + 0.15;
      shapes.push(bezXml([[xl,yL+0.02],[xl+0.12,yL-0.06],[xl+0.26,yL-0.06],[xl+0.38,yL+0.02]], st.color, 1.4, st.ppt_dash||'solid', 'triangle', 'triangle', `Leg_${cat}`));
      shapes.push(tbXml(xl + 1.25, yL, st.legend, 9.5, 'l', 1.65, 0.24));
    });
  }

  const slideXml = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>` +
    `<p:sld xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">` +
    `<p:cSld><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>` +
    `<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>` +
    shapes.join('') + `</p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>`;

  const s1Rels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">` +
    `<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>` +
    `<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../media/image1.png"/>` +
    `</Relationships>`;

  const contentTypes = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">` +
    `<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>` +
    `<Default Extension="xml" ContentType="application/xml"/>` +
    `<Default Extension="png" ContentType="image/png"/>` +
    `<Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presentation.main+xml"/>` +
    `<Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideMaster+xml"/>` +
    `<Override PartName="/ppt/slideLayouts/slideLayout1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideLayout+xml"/>` +
    `<Override PartName="/ppt/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>` +
    `<Override PartName="/ppt/slides/slide1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slide+xml"/>` +
    `</Types>`;

  const rootRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">` +
    `<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="ppt/presentation.xml"/>` +
    `</Relationships>`;

  const presXml = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><p:presentation xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">` +
    `<p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>` +
    `<p:sldIdLst><p:sldId id="256" r:id="rId2"/></p:sldIdLst>` +
    `<p:sldSz cx="${Math.round(SLIDE_W*EMU)}" cy="${Math.round(SLIDE_H*EMU)}" type="custom"/><p:notesSz cx="6858000" cy="9144000"/></p:presentation>`;

  const presRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">` +
    `<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="slideMasters/slideMaster1.xml"/>` +
    `<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="slides/slide1.xml"/>` +
    `</Relationships>`;

  const masterXml = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><p:sldMaster xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">` +
    `<p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>` +
    `<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr></p:spTree></p:cSld>` +
    `<p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>` +
    `<p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/></p:sldLayoutIdLst>` +
    `<p:txStyles><p:titleStyle/><p:bodyStyle/><p:otherStyle/></p:txStyles></p:sldMaster>`;

  const masterRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">` +
    `<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout1.xml"/>` +
    `<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="../theme/theme1.xml"/>` +
    `</Relationships>`;

  const layoutXml = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><p:sldLayout xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" type="blank" preserve="1">` +
    `<p:cSld name="Blank"><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr></p:spTree></p:cSld>` +
    `<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sldLayout>`;

  const layoutRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">` +
    `<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="../slideMasters/slideMaster1.xml"/>` +
    `</Relationships>`;

  const themeXml = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><a:theme xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" name="SimpleTheme"><a:themeElements>` +
    `<a:clrScheme name="Simple"><a:dk1><a:srgbClr val="000000"/></a:dk1><a:lt1><a:srgbClr val="FFFFFF"/></a:lt1><a:dk2><a:srgbClr val="1F2328"/></a:dk2><a:lt2><a:srgbClr val="F3F5F8"/></a:lt2>` +
    `<a:accent1><a:srgbClr val="1F77B4"/></a:accent1><a:accent2><a:srgbClr val="D62728"/></a:accent2><a:accent3><a:srgbClr val="009E73"/></a:accent3><a:accent4><a:srgbClr val="E67E22"/></a:accent4><a:accent5><a:srgbClr val="9E1FA8"/></a:accent5><a:accent6><a:srgbClr val="555555"/></a:accent6>` +
    `<a:hlink><a:srgbClr val="0047E0"/></a:hlink><a:folHlink><a:srgbClr val="7A1EA1"/></a:folHlink></a:clrScheme>` +
    `<a:fontScheme name="Arial"><a:majorFont><a:latin typeface="Arial"/><a:ea typeface="SimSun"/><a:cs typeface="Arial"/></a:majorFont><a:minorFont><a:latin typeface="Arial"/><a:ea typeface="SimSun"/><a:cs typeface="Arial"/></a:minorFont></a:fontScheme>` +
    `<a:fmtScheme name="Basic"><a:fillStyleLst><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:fillStyleLst>` +
    `<a:lnStyleLst><a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="19050"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="28575"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln></a:lnStyleLst>` +
    `<a:effectStyleLst><a:effectStyle><a:effectLst/></a:effectStyle><a:effectStyle><a:effectLst/></a:effectStyle><a:effectStyle><a:effectLst/></a:effectStyle></a:effectStyleLst>` +
    `<a:bgFillStyleLst><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:bgFillStyleLst>` +
    `</a:fmtScheme></a:themeElements></a:theme>`;

  return makeZip([
    { name: '[Content_Types].xml', data: contentTypes },
    { name: '_rels/.rels', data: rootRels },
    { name: 'ppt/presentation.xml', data: presXml },
    { name: 'ppt/_rels/presentation.xml.rels', data: presRels },
    { name: 'ppt/slideMasters/slideMaster1.xml', data: masterXml },
    { name: 'ppt/slideMasters/_rels/slideMaster1.xml.rels', data: masterRels },
    { name: 'ppt/slideLayouts/slideLayout1.xml', data: layoutXml },
    { name: 'ppt/slideLayouts/_rels/slideLayout1.xml.rels', data: layoutRels },
    { name: 'ppt/theme/theme1.xml', data: themeXml },
    { name: 'ppt/slides/slide1.xml', data: slideXml },
    { name: 'ppt/slides/_rels/slide1.xml.rels', data: s1Rels },
    { name: 'ppt/media/image1.png', data: b64ToBytes(panelBDataUrl) },
  ]);
}

document.getElementById('expPptx').addEventListener('click', () => {
  if (!D.atoms || !D.atoms.length) return showToast('请先导入 3D 分子文件', true);
  const { dataUrl, scene, W, H } = renderOffscreenBasePNG(2000, 1750);
  const bytes = buildEditablePptxBytes(dataUrl, scene, W, H);
  downloadBlob(new Blob([bytes], { type: 'application/vnd.openxmlformats-officedocument.presentationml.presentation' }), `${curSafeId()}_3D_NOESY_Editable_${curStyle}.pptx`);
  showToast('✓ 已一键导出单页原生可编辑 3D NOESY PPT！');
});

// =========================================================================
// EXPORT 4: PYMOL 600-DPI OVERRIDES JSON + SAVE/LOAD PROJECT JSON
// =========================================================================
document.getElementById('expJson').addEventListener('click', () => {
  if (!D.atoms || !D.atoms.length) return showToast('请先导入 3D 分子文件', true);
  const RT = [R[0][0],R[1][0],R[2][0], R[0][1],R[1][1],R[2][1], R[0][2],R[1][2],R[2][2]].map(v => Number(v.toFixed(5)));
  const keepHs = D.atoms.filter((a, i) => a.el === 'H' && hVisible[i]).map(a => a.name);
  const customNoesy = noesyList.map(n => ({
    name1: D.atoms[n.i].name, name2: D.atoms[n.j].name,
    h1: hLabels[n.i], h2: hLabels[n.j], category: n.cat, bulge_studio: n.bulge
  }));
  const lblOffByName = {};
  for (const [k, v] of Object.entries(labelOff)) {
    const idx = Number(k);
    if (D.atoms[idx]) lblOffByName[hLabels[idx]] = [Number((v[0]*2.6).toFixed(1)), Number((v[1]*2.6).toFixed(1))];
  }
  const ov = { style: curStyle, pymol_R_T: RT, zoom: Number(zoom.toFixed(2)), keep_hs: keepHs, custom_noesy: customNoesy, fig1b_label_offsets: lblOffByName };
  const txt = JSON.stringify(ov, null, 2);
  downloadBlob(new Blob([txt], { type: 'application/json;charset=utf-8' }), `${curSafeId()}_layout_overrides.json`);
  if (navigator.clipboard) navigator.clipboard.writeText(txt).catch(() => {});
  showToast('✓ 已导出 PyMOL 升级配置 JSON！');
});

document.getElementById('btnSaveProj').addEventListener('click', () => {
  if (!D.atoms || !D.atoms.length) return showToast('当前没有可保存的分子', true);
  const projObj = {
    compound: document.getElementById('compNameInp').value || D.compound,
    safe_id: curSafeId(), style: curStyle, R_init: R, zoom_init: zoom,
    atoms: D.atoms.map((a, i) => Object.assign({}, a, { keyH: hVisible[i], h_lbl: hLabels[i] })),
    bonds: D.bonds, noesy: noesyList, label_offsets: labelOff
  };
  downloadBlob(new Blob([JSON.stringify(projObj, null, 2)], { type: 'application/json;charset=utf-8' }), `${curSafeId()}_NOESY_Project.json`);
  showToast('✓ 已保存工程 .json（下次直接拖回本页即可继续编辑）');
});

// Wire all buttons
const fileInput = document.getElementById('fileInput');
fileInput.addEventListener('change', e => {
  const f = e.target.files && e.target.files[0];
  if (!f) return;
  const r = new FileReader();
  r.onload = () => handleFileText(f.name, r.result);
  r.readAsText(f);
  fileInput.value = '';
});
document.getElementById('btnImport').addEventListener('click', () => fileInput.click());
document.getElementById('btnEmptyImport').addEventListener('click', () => fileInput.click());
const loadDemoFn = () => {
  if (D.demo_molecule) { loadMoleculeData(D.demo_molecule, true); showToast('✓ 已加载内置 (-)-薄荷醇 示例分子，试着旋转、连线和导出 PPT 吧！'); }
};
document.getElementById('btnDemo').addEventListener('click', loadDemoFn);
document.getElementById('btnEmptyDemo').addEventListener('click', loadDemoFn);
document.getElementById('btnAddH').addEventListener('click', addApproximateHydrogens);

document.getElementById('stJACS').addEventListener('click', () => { curStyle = 'JACS风'; updateStyleButtons(); });
document.getElementById('stJNP').addEventListener('click', () => { curStyle = 'JNP风'; updateStyleButtons(); });
document.getElementById('mView').addEventListener('click', () => setMode('view'));
document.getElementById('mBeta').addEventListener('click', () => setMode('add_beta'));
document.getElementById('mAlpha').addEventListener('click', () => setMode('add_alpha'));
document.getElementById('mInter').addEventListener('click', () => setMode('add_inter'));
document.getElementById('mToggleH').addEventListener('click', () => setMode('toggle_h'));
document.getElementById('btnUndo').addEventListener('click', doUndo);
document.getElementById('btnRedo').addEventListener('click', doRedo);
document.getElementById('btnDelSel').addEventListener('click', deleteSelectedNoesy);
document.getElementById('btnResetView').addEventListener('click', () => { R = JSON.parse(JSON.stringify(D.R_init || [[1,0,0],[0,1,0],[0,0,1]])); zoom = D.zoom_init || 1.0; panX = 0; panY = 0; draw(); });
document.getElementById('btnResetLbls').addEventListener('click', () => { pushUndo(); labelOff = {}; draw(); });
document.getElementById('hSearch').addEventListener('input', renderHList);
document.getElementById('optShowL').addEventListener('change', draw);
document.getElementById('hLinked').addEventListener('click', () => {
  pushUndo();
  const lnk = new Set(); noesyList.forEach(n => { lnk.add(n.i); lnk.add(n.j); });
  D.atoms.forEach((a, i) => { if (a.el === 'H') hVisible[i] = lnk.has(i); });
  renderHList(); draw();
});
document.getElementById('hDefault').addEventListener('click', () => {
  pushUndo();
  D.atoms.forEach((a, i) => { if (a.el === 'H') hVisible[i] = !!a.keyH; });
  renderHList(); draw();
});
document.getElementById('hAll').addEventListener('click', () => {
  pushUndo();
  D.atoms.forEach((a, i) => { if (a.el === 'H') hVisible[i] = true; });
  renderHList(); draw();
});
document.getElementById('hNone').addEventListener('click', () => {
  pushUndo();
  D.atoms.forEach((a, i) => { if (a.el === 'H') hVisible[i] = false; });
  renderHList(); draw();
});

// Init
loadMoleculeData(D, true);
resize();
</script>
</body>
</html>
'''
