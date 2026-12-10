"""
html_view.py - self-contained interactive 3Dmol.js page for one or many ligand poses in one protein.

render_pose.py builds one pose payload (pose_payload) from the live PyMOL scene; grid_poses.py collects
one payload per cell and writes a single page with a pose switcher. The page loads 3Dmol.js from cdnjs.
"""
import json
import math

import numpy as np


def quat_from_pymol_view(view):
    """PyMOL view -> (center, quaternion x,y,z,w) for three.js / 3Dmol (cam = Q (p - center))"""
    v = np.asarray(view, float)
    R = v[:9].reshape(3, 3).T          # PyMOL: cam = (p - o) @ rot  ->  column form: cam = rot.T (p - o)
    t = np.trace(R)
    if t > 0:
        s = math.sqrt(t + 1.0) * 2
        w, x, y, z = 0.25 * s, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
        w, x, y, z = (R[2, 1] - R[1, 2]) / s, 0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
        w, x, y, z = (R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
        w, x, y, z = (R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s
    return [float(c) for c in v[12:15]], [float(x), float(y), float(z), float(w)]


def _hex(h):
    return "#" + str(h).replace("0x", "").replace("#", "")


def page(common, poses, title):
    data = dict(common)
    data["poses"] = poses
    data["title"] = title
    return TEMPLATE.replace("__TITLE__", title.replace("<", "&lt;")).replace("__DATA__", json.dumps(data))


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"></script>
<style>
:root{--bg:#fff;--fg:#1c1c1c;--sub:#6b6b70;--line:#e4e4e8;--chip:#f2f3f5;--acc:#2A9D8F}
body.dark{--bg:#14171c;--fg:#eceef1;--sub:#9aa0a8;--line:#2c313a;--chip:#232831}
*{box-sizing:border-box}html,body{margin:0;height:100%;background:var(--bg);color:var(--fg);
font:14px/1.4 system-ui,-apple-system,"Segoe UI",sans-serif}
#app{display:grid;grid-template-columns:1fr 340px;grid-template-rows:auto 1fr;height:100vh}
header{grid-column:1/3;display:flex;flex-wrap:wrap;gap:10px 18px;align-items:center;padding:10px 16px;border-bottom:1px solid var(--line)}
h1{font-size:16px;margin:0 8px 0 0;font-weight:650}
#v{position:relative;min-height:300px}
aside{border-left:1px solid var(--line);overflow:auto;padding:12px 14px}
.grp{display:flex;gap:6px;align-items:center;flex-wrap:wrap}
label.tg{display:inline-flex;align-items:center;gap:5px;padding:3px 9px;border-radius:999px;background:var(--chip);cursor:pointer;user-select:none;font-size:13px}
label.tg input{margin:0}
.sw{width:12px;height:12px;border-radius:3px;display:inline-block}
button,select{font:inherit;color:var(--fg);background:var(--chip);border:1px solid var(--line);border-radius:7px;padding:4px 10px;cursor:pointer}
select{max-width:260px}
h2{font-size:12px;text-transform:uppercase;letter-spacing:.06em;color:var(--sub);margin:14px 0 6px}
h2:first-child{margin-top:0}
.big{font-size:18px;font-weight:650}
table{border-collapse:collapse;width:100%;font-size:13px}
td,th{padding:4px 6px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
th{color:var(--sub);font-weight:600}
tr.hl td{background:color-mix(in srgb,var(--acc) 14%,transparent)}
.note{color:var(--sub);font-size:12px;margin-top:10px}
@media (max-width:800px){#app{grid-template-columns:1fr;grid-template-rows:auto 60vh auto}aside{border-left:0;border-top:1px solid var(--line)}}
</style></head>
<body><div id="app">
<header>
  <h1 id="title"></h1>
  <div class="grp" id="posebox" style="display:none">
    <button id="prev" title="previous (←)">‹</button><select id="pose"></select><button id="next" title="next (→)">›</button>
  </div>
  <div class="grp" id="toggles"></div>
  <div class="grp" id="itypes"></div>
  <div class="grp"><button id="reset">Reset view</button><button id="png">Save PNG</button></div>
</header>
<div id="v"></div>
<aside>
  <h2>Pose</h2><div id="pinfo"></div>
  <h2>Interactions</h2><table id="ctab"><thead><tr><th>type</th><th>residue</th><th>atoms</th><th>Å</th></tr></thead><tbody></tbody></table>
  <div id="extra"></div>
  <div class="note">Drag to rotate · scroll to zoom · right-drag to move. Click a row to center on it.</div>
</aside>
</div>
<script>
const D = __DATA__;
const ST = D.style;
document.getElementById("title").textContent = D.title;
let dark = ST.dark;
if (dark) document.body.classList.add("dark");
const v = $3Dmol.createViewer("v", {backgroundColor: ST.bg});
const prot = v.addModel(D.protein, "pdb");
const off = D.off ? v.addModel(D.off.pdb, "pdb") : null;
let lig = null, ref = null, cur = 0;
const T = {clip: true, cartoon: true, pocket: true, surface: false, labels: true, ref: true, off: !!D.off, hydrophobic: false};
const types = {};
D.poses.forEach(p => p.contacts.forEach(c => { if (!(c.kind in types)) types[c.kind] = {on: c.kind !== "hydrophobic", color: c.color}; }));

function elemMap(c) { return {prop: "elem", map: {C: c, N: "#3050F8", O: "#E8212F", S: "#E6C229", F: "#2BB673", Cl: "#2BB673", Br: "#A52A2A", I: "#940094", P: "#FF8000", H: "#FFFFFF"}}; }
function resSel(list) { return list.length ? {or: list.map(r => ({chain: r.chain, resi: parseInt(r.resi)}))} : {resi: -99999}; }
const noBB = {not: {or: [{atom: ["N", "C", "O"]}, {elem: "H"}]}};

function toggle(id, text, key, swatch) {
  const l = document.createElement("label"); l.className = "tg";
  const i = document.createElement("input"); i.type = "checkbox"; i.checked = key in T ? T[key] : types[key].on;
  i.onchange = () => { if (key in T) { T[key] = i.checked; draw(); } else { types[key].on = i.checked; show(cur); } };
  l.appendChild(i);
  if (swatch) { const s = document.createElement("span"); s.className = "sw"; s.style.background = swatch; l.appendChild(s); }
  l.appendChild(document.createTextNode(text));
  document.getElementById(id).appendChild(l);
}
toggle("toggles", "Clip front", "clip"); toggle("toggles", "Cartoon", "cartoon"); toggle("toggles", "Pocket", "pocket"); toggle("toggles", "Surface", "surface");
toggle("toggles", "Labels", "labels");
if (D.poses.some(p => p.ref)) toggle("toggles", D.ref_label || "Reference", "ref");
if (D.off) toggle("toggles", D.off.name, "off");
Object.keys(types).forEach(k => toggle("itypes", k, k, types[k].color));
{ const l = document.createElement("label"); l.className = "tg"; const i = document.createElement("input"); i.type = "checkbox"; i.checked = dark;
  i.onchange = () => { dark = i.checked; document.body.classList.toggle("dark", dark); v.setBackgroundColor(dark ? ST.bg_dark : ST.bg_light); draw(); };
  l.appendChild(i); l.appendChild(document.createTextNode("Dark")); document.getElementById("toggles").appendChild(l); }

if (D.poses.length > 1) {
  document.getElementById("posebox").style.display = "";
  const s = document.getElementById("pose");
  D.poses.forEach((p, i) => { const o = document.createElement("option"); o.value = i; o.textContent = `#${i + 1} ${p.name}${p.value != null ? "  ·  " + p.value : ""}`; s.appendChild(o); });
  s.onchange = () => show(+s.value);
  document.getElementById("prev").onclick = () => show((cur - 1 + D.poses.length) % D.poses.length);
  document.getElementById("next").onclick = () => show((cur + 1) % D.poses.length);
  document.addEventListener("keydown", e => { if (e.target.tagName === "SELECT") return;
    if (e.key === "ArrowRight") show((cur + 1) % D.poses.length); if (e.key === "ArrowLeft") show((cur - 1 + D.poses.length) % D.poses.length); });
}

function draw() {
  const P = D.poses[cur];
  const cartoonCol = dark ? ST.cartoon_dark : ST.cartoon;
  prot.setStyle({}, T.cartoon ? {cartoon: {color: cartoonCol, opacity: 0.55}} : {});
  if (T.cartoon && D.chain_colors) for (const [ch, c] of Object.entries(D.chain_colors)) prot.setStyle({chain: ch}, {cartoon: {color: c[0], opacity: 0.6}});
  if (T.pocket) {
    for (const r of P.pocket) {
      const col = (D.chain_colors && D.chain_colors[r.chain]) ? D.chain_colors[r.chain][1] : (dark ? ST.res_dark : ST.res);
      prot.setStyle({chain: r.chain, resi: parseInt(r.resi), ...noBB}, {stick: {radius: 0.14, colorscheme: elemMap(col)}}, true);
    }
    for (const r of P.backbone || []) prot.setStyle({chain: r.chain, resi: parseInt(r.resi), atom: ["N", "CA", "C", "O"]}, {stick: {radius: 0.14, colorscheme: elemMap(dark ? ST.res_dark : ST.res)}}, true);
  }
  if (off) {
    off.setStyle({}, {});
    if (T.off) for (const r of D.off.diff) off.setStyle({chain: r.chain, resi: parseInt(r.resi), ...noBB}, {stick: {radius: 0.15, colorscheme: elemMap(r.clash ? ST.clash : ST.off_c)}}, true);
  }
  if (lig) v.removeModel(lig); if (ref) v.removeModel(ref); lig = ref = null;
  if (P.ref && T.ref) { ref = v.addModel(P.ref, "sdf"); ref.setStyle({not: {elem: "H"}}, {stick: {radius: 0.12, opacity: 0.75, colorscheme: elemMap(ST.ref_c)}}); }
  lig = v.addModel(P.mol, "sdf");
  lig.setStyle({or: [{not: {elem: "H"}}, {elem: "H", bonds: [1]}]}, {});
  lig.setStyle({not: {elem: "H"}}, {stick: {radius: 0.24, colorscheme: elemMap(ST.lig_c)}});
  v.removeAllShapes(); v.removeAllLabels(); v.removeAllSurfaces();
  for (const p of P.changed || []) v.addSphere({center: {x: p[0], y: p[1], z: p[2]}, radius: 0.75, color: ST.hl, opacity: 0.45});
  for (const c of P.contacts) {
    if (!types[c.kind] || !types[c.kind].on) continue;
    const rad = c.kind === "hydrophobic" ? 0.04 : 0.07;
    const seg = (a, b) => v.addCylinder({start: {x: a[0], y: a[1], z: a[2]}, end: {x: b[0], y: b[1], z: b[2]}, radius: rad, dashed: true, dashLength: 0.25, gapLength: 0.2, fromCap: 1, toCap: 1, color: c.color});
    if (c.pw) { seg(c.p1, c.pw); seg(c.pw, c.p2); v.addSphere({center: {x: c.pw[0], y: c.pw[1], z: c.pw[2]}, radius: 0.25, color: "#E8212F"}); }
    else seg(c.p1, c.p2);
  }
  if (T.labels) for (const L of P.labels) v.addLabel(L.text, {position: {x: L.pos[0], y: L.pos[1], z: L.pos[2]}, fontColor: (dark && L.color.toLowerCase() === ST.label.toLowerCase()) ? "#F2F2F2" : L.color, fontSize: 13, backgroundColor: dark ? ST.bg_dark : ST.bg_light, backgroundOpacity: 0.65, borderThickness: 0, inFront: true, alignment: "center"});
  applySlab();
  if (T.surface) v.addSurface($3Dmol.SurfaceType.VDW, {opacity: 0.5, color: dark ? "#3A404A" : "#E8E8E8"}, {model: prot, ...resSel(P.pocket_surface || P.pocket)});
  v.render();
}

function applySlab() {
  if (T.clip && D.view.slab_near != null) v.setSlab(D.view.slab_near, 80); else v.setSlab(-500, 500);
}

function setInitialView() {
  const P = D.poses[cur];
  v.zoomTo({model: lig});
  const cv = v.getView();
  const c = D.view.center, q = D.view.quat;
  v.setView([-c[0], -c[1], -c[2], cv[3], q[0], q[1], q[2], q[3]]);
  v.zoom(D.view.zoom || 0.85);
  applySlab();
  v.render();
}

function show(i) {
  cur = i;
  const P = D.poses[i];
  if (D.poses.length > 1) document.getElementById("pose").value = i;
  const info = [`<div class="big">${P.name}</div>`];
  if (P.value != null) info.push(`<div>${D.value_label || "value"}: <b>${P.value}</b></div>`);
  for (const [k, val] of P.data || []) info.push(`<div>${k}: <b>${val}</b></div>`);
  if (P.diff_note) info.push(`<div style="margin-top:6px">${P.diff_note}</div>`);
  document.getElementById("pinfo").innerHTML = info.join("");
  const tb = document.querySelector("#ctab tbody"); tb.innerHTML = "";
  P.contacts.filter(c => c.kind !== "hydrophobic" || (types.hydrophobic && types.hydrophobic.on)).forEach(c => {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td><span class="sw" style="background:${c.color}"></span> ${c.type}</td><td>${c.res}</td><td>${c.atoms}</td><td>${c.dist}</td>`;
    tr.onclick = () => { document.querySelectorAll("#ctab tr").forEach(x => x.classList.remove("hl")); tr.classList.add("hl");
      v.center({x: (c.p1[0] + c.p2[0]) / 2, y: (c.p1[1] + c.p2[1]) / 2, z: (c.p1[2] + c.p2[2]) / 2}, 400); };
    tb.appendChild(tr);
  });
  const ex = document.getElementById("extra"); ex.innerHTML = "";
  if (D.off && D.off.rows) {
    ex.innerHTML = `<h2>${D.off.name}: differing pocket residues</h2><table><tr><th>${D.off.target}</th><th>${D.off.name}</th><th>to ligand</th></tr>` +
      D.off.rows.map(r => `<tr><td>${r.t}</td><td>${r.o}${r.clash ? " ⚠" : ""}</td><td>${r.d} Å</td></tr>`).join("") + "</table>";
  }
  draw();
}

document.getElementById("reset").onclick = setInitialView;
document.getElementById("png").onclick = () => { const a = document.createElement("a"); a.href = v.pngURI(); a.download = (D.poses[cur].name || "pose").replace(/[^\w.-]+/g, "_") + ".png"; a.click(); };
window.addEventListener("resize", () => v.resize());
show(0);
setInitialView();
</script></body></html>
"""
