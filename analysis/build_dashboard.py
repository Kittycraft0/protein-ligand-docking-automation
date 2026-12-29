#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
build_dashboard.py -- one page that holds every number this pipeline produces.

Merges, per candidate:
  * the docking score against each receptor structure, as a difference from ABA
  * the consensus-triage axes and the go/no-go verdict
  * vendor pricing, split into "any pack" and "gram scale"
  * the off-target margin (alpha-tubulin, PDB 7CNO chain B -- NOT hERG; the
 *   receptor file was mislabelled, see analysis/verify_receptors.py)
  * molecular-dynamics results where they exist (MM-GBSA, pose retention,
    Lys59 salt-bridge occupancy)
  * a 2-D depiction, drawn in the browser from SMILES

The output is a single self-contained HTML file with the data embedded, so it
can be emailed, opened offline, or dropped on a shared drive.

Usage
-----
  python analysis/build_dashboard.py --triage reports/trial4/candidates_full.csv \
      --md Molecular_Dynamics/tierA_implicit/tierA_results.csv \
      --out reports/trial4/dashboard.html
"""

from __future__ import annotations

import argparse
import json
import math
import re
from datetime import date
from pathlib import Path

import pandas as pd

PALETTE = {
    "s1": "#257de0", "s2": "#f47230", "s3": "#00b894", "s4": "#f2a600",
    "s5": "#ee7fac", "s6": "#008a17", "s7": "#6a4ce2", "s8": "#ec4647",
    "good": "#0aac23", "warning": "#fbb315", "serious": "#f18a59",
    "critical": "#dc3c3d",
}

RECEPTOR_ORDER = [
    "PYR1_3K3K2_DOCK", "PYR1_3QN12_DOCK",
    "PYL1_3JRS2-1_DOCK", "PYL1_3JRS2-2_DOCK", "PYL1_3JRS2-3_DOCK",
    "PYL2_3KDI2_DOCK", "PYL2_4LG52_DOCK", "PYL2_4LGA2_DOCK", "PYL2_4LGB2_DOCK",
    "PYL3_4DS82_DOCK", "PYL3_4DSC2-1_DOCK", "PYL3_4DSC2-2_DOCK",
    "PYL5_4JDL2_DOCK",
]


def short_receptor(name):
    m = re.match(r"^(PY[RL]\d)_([0-9A-Z-]+?)2?(-\d)?_DOCK$", name)
    if m:
        return f"{m.group(1)} {m.group(2)}{m.group(3) or ''}"
    return name.replace("_DOCK", "")


def nn(v, digits=2):
    """None for NaN, rounded float otherwise -- JSON-safe."""
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if math.isnan(f) or math.isinf(f):
        return None
    return round(f, digits)


def ii(v, default=0):
    """Int or default -- NaN-safe."""
    f = nn(v, 0)
    return default if f is None else int(f)


def ss(v):
    if v is None:
        return ""
    if isinstance(v, float) and math.isnan(v):
        return ""
    return str(v)


def md_key(ligand_folder):
    """'CFABMN0888' -> 'CFABMN.xaa_0888' to match the triage key."""
    m = re.match(r"^([A-Z]{6})(\d+)$", str(ligand_folder))
    return f"{m.group(1)}.xaa_{m.group(2)}" if m else str(ligand_folder)


def load_md(path):
    """tierA_results.csv -> {ligand_key: {receptor: {...}}}"""
    out = {}
    if not path or not Path(path).exists():
        return out
    df = pd.read_csv(path)
    for _, r in df.iterrows():
        key = md_key(r.get("ligand", ""))
        rec = r.get("receptor", "")
        out.setdefault(key, {})[rec] = {
            "dg": nn(r.get("dG_MMGBSA_mean_kcal")),
            "sem": nn(r.get("dG_MMGBSA_sem_kcal")),
            "rmsd": nn(r.get("ligand_rmsd_mean_A")),
            "rmsd_max": nn(r.get("ligand_rmsd_max_A")),
            "retained": bool(str(r.get("pose_retained", "")).lower() in ("true", "1", "yes")),
            "ns": nn(r.get("production_ns"), 1),
            "smiles": ss(r.get("ligand_smiles")),
        }
    return out


def load_md_analysis(path):
    """md_analysis_tierA.csv (or .json) -> {ligand_key: {receptor: {...}}}

    MD7 writes a CSV; earlier revisions wrote JSON. Accept both so the dashboard
    does not care which one is lying in `reports/md/`.
    """
    out = {}
    if not path or not Path(path).exists():
        return out
    p = Path(path)
    if p.suffix.lower() == ".json":
        rows = json.loads(p.read_text())
    else:
        rows = pd.read_csv(p).to_dict("records")
    for r in rows:
        key = md_key(r.get("ligand", ""))
        rec = r.get("receptor", "")
        out.setdefault(key, {})[rec] = {
            # Occupancy over formally anionic ligand atoms only: a polar contact
            # with the lysine is not a salt bridge, and the two are reported
            # separately because neutral sulfonamide mimics score zero on the
            # first by construction.
            "lys_occ": nn(r.get("lys_saltbridge_occupancy")),
            "lys_polar": nn(r.get("lys_polar_contact_occupancy")),
            "n_anion": nn(r.get("n_ligand_anionic_atoms"), 0),
            "lys_res": ss(r.get("pocket_lysine")),
            "gate_occ": nn(r.get("gate_hbond_occupancy")),
            "gate_res": ss(r.get("gate_hydroxyl")),
            "gate_latch": nn(r.get("gate_latch_dist_mean_A")),
            "bb_rmsd": nn(r.get("backbone_rmsd_mean_A")),
            "contacts": nn(r.get("heavy_contacts_mean"), 1),
        }
    return out


def build_rows(triage: pd.DataFrame, md, mdan, receptors, top):
    rows = []
    for _, r in triage.iterrows():
        key = r["ligand"]
        deltas = {}
        scores = {}
        for rec in receptors:
            d = r.get(f"delta_{rec}")
            s = r.get(f"score_{rec}")
            if pd.notna(d):
                deltas[rec] = nn(d)
            if pd.notna(s):
                scores[rec] = nn(s)
        rows.append({
            "id": key,
            "zinc": ss(r.get("zinc_id")),
            "smiles": ss(r.get("smiles_canonical")) or ss(r.get("smiles")),
            "promise": nn(r.get("promise_score"), 1),
            "gate": bool(r.get("gate_pass")),
            "why": ss(r.get("gate_fail_reasons")),
            "anchor": ss(r.get("pharm_anchor_class")),
            "anchorGroups": ss(r.get("pharm_anchor_groups")),
            "dMean": nn(r.get("delta_mean_primary")),
            "nBeat": ii(r.get("n_beat_aba_primary")),
            "nPrimary": ii(r.get("n_primary"), 5),
            "sBest": nn(r.get("score_best")),
            "sMean": nn(r.get("score_mean")),
            "sel": nn(r.get("selectivity_margin_kcal")),
            "herg": nn(r.get("antitarget_best_score")),
            "mw": nn(r.get("mw"), 1),
            "clogp": nn(r.get("clogp")),
            "tpsa": nn(r.get("tpsa"), 1),
            "hbd": nn(r.get("hbd"), 0),
            "hba": nn(r.get("hba"), 0),
            "rotb": nn(r.get("rotb"), 0),
            "qed": nn(r.get("qed")),
            "charge": nn(r.get("formal_charge"), 0),
            "pains": ss(r.get("pains_alert")),
            "brenk": ss(r.get("brenk_alert")),
            "liab": ss(r.get("liability_groups")),
            "price": nn(r.get("price_per_gram_usd")),
            "priceG": nn(r.get("price_per_gram_gramscale_usd")),
            "pack": ss(r.get("pack_size")),
            "packG": ss(r.get("pack_size_gramscale")),
            "vendor": ss(r.get("vendor")),
            "vendorG": ss(r.get("vendor_gramscale")),
            "nQuotes": ii(r.get("n_vendor_quotes")),
            "deltas": deltas,
            "scores": scores,
            "md": md.get(key, {}),
            "mdan": mdan.get(key, {}),
        })
    # Ligands that have MD results but are absent from this triage table --
    # typically because they were carried forward from an earlier sweep on a
    # price-first selection. Drop them silently and the dashboard would quietly
    # lose simulation data that cost hours of GPU time, so emit a stub row.
    known = {r["id"] for r in rows}
    for key, per_rec in md.items():
        if key in known:
            continue
        smi = next((m.get("smiles", "") for m in per_rec.values() if m.get("smiles")), "")
        rows.append({
            "id": key, "zinc": "", "smiles": smi, "promise": None, "gate": False,
            "why": "not present in this docking sweep; molecular-dynamics data only",
            "anchor": "", "anchorGroups": "", "dMean": None, "nBeat": 0, "nPrimary": 5,
            "sBest": None, "sMean": None, "sel": None, "herg": None,
            "mw": None, "clogp": None, "tpsa": None, "hbd": None, "hba": None,
            "rotb": None, "qed": None, "charge": None,
            "pains": "", "brenk": "", "liab": "",
            "price": None, "priceG": None, "pack": "", "packG": "",
            "vendor": "", "vendorG": "", "nQuotes": 0,
            "deltas": {}, "scores": {},
            "md": per_rec, "mdan": mdan.get(key, {}),
        })

    rows.sort(key=lambda x: (-(x["promise"] if x["promise"] is not None else -1)))
    return rows[:top] if top else rows


HTML = """<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<meta name="claude:search" content="An interactive candidate browser for a plant-hormone receptor virtual screen. Each abscisic-acid analogue is a card showing its drawn chemical structure, docking score against thirteen PYR/PYL receptor structures as a small bar chart, Lys59 anchor class, hERG selectivity, vendor price per gram and molecular properties. Readers filter, sort, search and switch between card and table views in light or dark mode. Also known as a compound triage dashboard or a hit-selection table.">
<script src="https://unpkg.com/smiles-drawer@2.0.1/dist/smiles-drawer.min.js"></script>
<style>
:root{
  color-scheme: light;
  --surface-1:#ffffff; --plane:#f9f9f9;
  --ink:#191919; --ink-2:#666666;
  --grid:#e7e7e7; --axis:#c2c2c2; --ring:rgba(11,11,11,.10);
  --s1:#257de0; --s2:#f47230; --s3:#00b894; --s4:#f2a600;
  --good:#0aac23; --warning:#fbb315; --serious:#f18a59; --critical:#dc3c3d;
  --success-text:#006c10;
}
:root[data-theme="dark"]{
  color-scheme: dark;
  --surface-1:#191919; --plane:#0b0b0b;
  --ink:#efefef; --ink-2:#9c9c9c;
  --grid:#303030; --axis:#474747; --ring:rgba(255,255,255,.10);
  --s1:#338ced; --s2:#e76624; --s3:#00a888; --s4:#d28e05;
  --success-text:#53c556;
}
*{box-sizing:border-box}
body{margin:0;background:var(--plane);color:var(--ink);
  font-family:system-ui,-apple-system,"Segoe UI",sans-serif;font-size:14px;line-height:1.5}
header{padding:28px 32px 18px;border-bottom:1px solid var(--ring);background:var(--surface-1)}
h1{margin:0 0 6px;font-size:22px;font-weight:650;letter-spacing:-.01em}
.sub{color:var(--ink-2);font-size:13px;max-width:78ch}
main{padding:24px 32px 60px;max-width:1700px;margin:0 auto}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(168px,1fr));gap:12px;margin-bottom:24px}
.tile{background:var(--surface-1);border:1px solid var(--ring);border-radius:10px;padding:14px 16px}
.tile .v{font-size:26px;font-weight:650;letter-spacing:-.02em}
.tile .l{color:var(--ink-2);font-size:12px;margin-top:2px}
.tile .n{color:var(--ink-2);font-size:11px;margin-top:6px}
.bar{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:18px;
  background:var(--surface-1);border:1px solid var(--ring);border-radius:10px;padding:10px 14px}
.bar label{color:var(--ink-2);font-size:12px;margin-right:4px}
select,input[type=search]{font:inherit;font-size:13px;padding:5px 8px;border-radius:7px;
  border:1px solid var(--axis);background:var(--surface-1);color:var(--ink)}
button{font:inherit;font-size:13px;padding:5px 11px;border-radius:7px;border:1px solid var(--axis);
  background:var(--surface-1);color:var(--ink);cursor:pointer}
button[aria-pressed=true]{background:var(--s1);border-color:var(--s1);color:#fff}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(360px,1fr));gap:16px}
.card{background:var(--surface-1);border:1px solid var(--ring);border-radius:12px;padding:14px;
  display:flex;flex-direction:column;gap:10px}
.card.fail{opacity:.72}
.card h3{margin:0;font-size:15px;font-weight:620;display:flex;justify-content:space-between;
  align-items:baseline;gap:8px}
.zinc{font-size:11px;color:var(--ink-2);font-family:ui-monospace,Consolas,monospace}
.depict{height:170px;display:flex;align-items:center;justify-content:center;
  border:1px solid var(--grid);border-radius:8px;background:var(--surface-1)}
.depict canvas{max-width:100%;max-height:168px}
.pills{display:flex;flex-wrap:wrap;gap:6px}
.pill{font-size:11px;padding:2px 8px;border-radius:999px;border:1px solid var(--ring);
  color:var(--ink-2);white-space:nowrap;display:inline-flex;align-items:center;gap:4px}
.pill.ok{color:var(--success-text);border-color:color-mix(in srgb,var(--good) 40%,transparent)}
.pill.bad{color:var(--critical);border-color:color-mix(in srgb,var(--critical) 40%,transparent)}
.pill.warn{color:var(--ink);border-color:color-mix(in srgb,var(--warning) 55%,transparent)}
.pill.md{color:var(--s1);border-color:color-mix(in srgb,var(--s1) 40%,transparent)}
.kv{display:grid;grid-template-columns:auto 1fr;gap:2px 10px;font-size:12.5px}
.kv dt{color:var(--ink-2)}
.kv dd{margin:0;font-variant-numeric:tabular-nums}
.spark{display:flex;gap:2px;align-items:flex-end;height:44px;margin-top:2px}
.spark .b{flex:1;min-width:5px;border-radius:3px 3px 0 0;position:relative}
.spark .b.neg{background:var(--s1)}
.spark .b.pos{background:var(--axis)}
.axislab{display:flex;gap:2px;font-size:9px;color:var(--ink-2);margin-top:3px}
.axislab span{flex:1;min-width:5px;text-align:center;overflow:hidden;white-space:nowrap}
.sect{font-size:11px;text-transform:uppercase;letter-spacing:.06em;color:var(--ink-2);
  border-top:1px solid var(--grid);padding-top:8px;margin-top:2px}
.why{font-size:11.5px;color:var(--critical)}
table{border-collapse:collapse;width:100%;font-size:12.5px;background:var(--surface-1)}
th,td{padding:6px 10px;border-bottom:1px solid var(--grid);text-align:right;
  font-variant-numeric:tabular-nums;white-space:nowrap}
th:first-child,td:first-child{text-align:left;font-variant-numeric:normal}
th{color:var(--ink-2);font-weight:550;text-align:right;position:sticky;top:0;background:var(--surface-1)}
th:first-child{text-align:left}
.tablewrap{max-height:760px;overflow:auto;border:1px solid var(--ring);border-radius:10px}
.hidden{display:none}
footer{color:var(--ink-2);font-size:12px;padding:20px 32px 40px;max-width:1700px;margin:0 auto}
.tooltip{position:fixed;pointer-events:none;background:var(--surface-1);color:var(--ink);
  border:1px solid var(--ring);border-radius:8px;padding:6px 9px;font-size:12px;
  box-shadow:0 6px 18px rgba(0,0,0,.14);opacity:0;transition:opacity .08s;z-index:50}
</style>
</head>
<body>
<header>
  <h1>__TITLE__</h1>
  <div class="sub">__SUBTITLE__</div>
</header>
<main>
  <div class="tiles" id="tiles"></div>

  <div class="bar">
    <label for="view">View</label>
    <button id="btnCards" aria-pressed="true">Cards</button>
    <button id="btnTable" aria-pressed="false">Table</button>
    <span style="width:14px"></span>
    <label for="filt">Show</label>
    <select id="filt">
      <option value="gate">Passes all gates</option>
      <option value="all">Every ligand</option>
      <option value="md">Has MD data</option>
      <option value="anchor">Has a Lys59 anchor</option>
      <option value="priced">Has a gram-scale quote</option>
    </select>
    <label for="sort">Sort by</label>
    <select id="sort">
      <option value="promise">Promise score</option>
      <option value="dMean">Score advantage over ABA</option>
      <option value="mdg">MM-GBSA (MD)</option>
      <option value="sel">off-target margin (α-tubulin)</option>
      <option value="priceG">Gram-scale price</option>
      <option value="mw">Molecular weight</option>
    </select>
    <input type="search" id="q" placeholder="Search id, ZINC, SMILES, vendor...">
    <span style="flex:1"></span>
    <span id="count" style="color:var(--ink-2);font-size:12px"></span>
    <button id="theme">Dark</button>
  </div>

  <div id="cards" class="grid"></div>
  <div id="table" class="tablewrap hidden"></div>
</main>
<footer id="foot"></footer>
<div class="tooltip" id="tip"></div>

<script id="payload" type="application/json">__DATA__</script>
<script>
const DATA = JSON.parse(document.getElementById('payload').textContent);
const RECS = DATA.receptors, ROWS = DATA.rows, META = DATA.meta;
const tip = document.getElementById('tip');

function fmt(v, d=2, dash='--'){ return (v===null||v===undefined) ? dash : (+v).toFixed(d); }
function money(v){
  if(v===null||v===undefined) return null;
  if(v<10) return '$'+v.toFixed(2)+'/g';
  if(v<1e6) return '$'+Math.round(v).toLocaleString()+'/g';
  return '$'+v.toExponential(1)+'/g';
}
function bestMD(r){
  let best=null;
  for(const k in r.md){ const m=r.md[k]; if(m.dg!==null && (best===null||m.dg<best.dg)) best={...m,rec:k}; }
  return best;
}

function tiles(){
  const all=ROWS.length, gated=ROWS.filter(r=>r.gate).length;
  const anch=ROWS.filter(r=>r.anchor==='anionic'||r.anchor==='anion_mimic').length;
  const md=ROWS.filter(r=>Object.keys(r.md).length).length;
  const sels=ROWS.map(r=>r.sel).filter(v=>v!==null).sort((a,b)=>a-b);
  const medSel=sels.length?sels[Math.floor(sels.length/2)]:null;
  const t=[
    {v:all, l:'ligands with docking scores', n:RECS.length+' receptor structures'},
    {v:anch, l:'carry a Lys59 anchor', n:(100*anch/all).toFixed(0)+'% - the rest cannot activate the receptor'},
    {v:gated, l:'clear every go/no-go gate', n:'mechanism, safety, selectivity, breadth'},
    {v:md, l:'have molecular dynamics', n:META.md_note},
    {v:medSel===null?'--':('+'+medSel.toFixed(2)), l:'median off-target margin (kcal/mol)', n:'vs α-tubulin; positive favours the receptor'},
  ];
  document.getElementById('tiles').innerHTML = t.map(x=>
    `<div class="tile"><div class="v">${x.v}</div><div class="l">${x.l}</div><div class="n">${x.n}</div></div>`).join('');
}

function spark(r){
  const vals = RECS.map(rec=>r.deltas[rec]);
  const present = vals.filter(v=>v!==null&&v!==undefined);
  if(!present.length) return '<div class="n" style="color:var(--ink-2);font-size:12px">no per-receptor data</div>';
  const mx = Math.max(0.35, ...present.map(Math.abs));
  const bars = RECS.map((rec,i)=>{
    const v = vals[i];
    if(v===null||v===undefined) return '<div class="b" style="height:2px;background:var(--grid)"></div>';
    const h = Math.max(3, Math.round(40*Math.abs(v)/mx));
    const cls = v<=0 ? 'neg':'pos';
    return `<div class="b ${cls}" style="height:${h}px" data-tip="${META.short[rec]}: ${v>0?'+':''}${v.toFixed(2)} kcal/mol vs ABA"></div>`;
  }).join('');
  const labs = RECS.map(rec=>`<span>${META.tick[rec]}</span>`).join('');
  return `<div class="spark">${bars}</div><div class="axislab">${labs}</div>`;
}

// Drift away from the docked pose is only a failure if the compound is not
// doing something better. A ligand that leaves a rigid-receptor pose and then
// holds the invariant-lysine salt bridge has found the productive pose that
// docking missed, and calling that 'lost' would discard the best candidates.
function poseVerdict(m, an){
  const held = an && an.lys_occ !== null && an.lys_occ >= 0.25;
  if(m.retained) return held ? 'retained, salt bridge held' : 'retained';
  if(held) return '<span style="color:var(--good)">moved to the salt-bridged pose</span>';
  return '<span style="color:var(--critical)">lost</span>';
}

function card(r){
  const m = bestMD(r);
  const an = r.mdan && m ? (r.mdan[m.rec]||null) : null;
  const pills = [];
  if(r.anchor==='anionic') pills.push('<span class="pill ok">carboxylate / tetrazole</span>');
  else if(r.anchor==='anion_mimic') pills.push('<span class="pill ok">sulfonamide-type mimic</span>');
  else if(r.anchor==='weak_mimic') pills.push('<span class="pill warn">weak anchor</span>');
  else pills.push('<span class="pill bad">no Lys59 anchor</span>');
  pills.push(`<span class="pill">${r.nBeat}/${r.nPrimary||5} paralogues beat ABA</span>`);
  if(r.sel!==null) pills.push(`<span class="pill ${r.sel>0?'ok':'bad'}" title="margin against the α-tubulin anti-target (PDB 7CNO chain B), not hERG">off-tgt ${r.sel>0?'+':''}${r.sel.toFixed(1)}</span>`);
  if(r.pains) pills.push(`<span class="pill bad">PAINS</span>`);
  if(r.liab) pills.push(`<span class="pill warn">${r.liab.split(';')[0].replace(/_/g,' ')}</span>`);
  if(m) pills.push(`<span class="pill md">MD ${m.ns} ns</span>`);

  const priceLine = r.priceG!==null
    ? `${money(r.priceG)} <span style="color:var(--ink-2)">(${r.packG}, ${r.vendorG})</span>`
    : (r.price!==null
        ? `${money(r.price)} <span style="color:var(--ink-2)">(${r.pack} sample only &mdash; not a scale price)</span>`
        : '<span style="color:var(--ink-2)">no vendor quote; retrosynthesis required</span>');

  let mdBlock = '';
  if(m){
    mdBlock = `<div class="sect">Molecular dynamics &middot; ${META.short[m.rec]||m.rec}</div>
      <dl class="kv">
        <dt>MM-GBSA</dt><dd>${fmt(m.dg,1)} &plusmn; ${fmt(m.sem,1)} kcal/mol</dd>
        <dt>pose RMSD</dt><dd>${fmt(m.rmsd,2)} &Aring; mean, ${fmt(m.rmsd_max,2)} max &mdash; ${poseVerdict(m,an)}</dd>
        ${an&&an.lys_occ!==null?`<dt>${an.lys_res||'Lys'} salt bridge</dt><dd>${an.n_anion?`<b>${(100*an.lys_occ).toFixed(0)}% of frames</b>`:'none \u2014 no anionic atom'}</dd>`:''}
        ${an&&an.lys_polar!==null?`<dt>${an.lys_res||'Lys'} polar contact</dt><dd>${(100*an.lys_polar).toFixed(0)}% of frames</dd>`:''}
        ${an&&an.gate_occ!==null?`<dt>gate H-bond</dt><dd>${(100*an.gate_occ).toFixed(0)}% of frames</dd>`:''}
        ${an&&an.bb_rmsd!==null?`<dt>backbone RMSD</dt><dd>${fmt(an.bb_rmsd,2)} &Aring;</dd>`:''}
      </dl>`;
  }

  return `<article class="card ${r.gate?'':'fail'}">
    <h3><span>${r.id}</span><span style="color:var(--ink-2);font-weight:500">${fmt(r.promise,1)}</span></h3>
    <div class="zinc">${r.zinc||'&nbsp;'}</div>
    <div class="depict"><canvas data-smiles="${r.smiles}"></canvas></div>
    <div class="pills">${pills.join('')}</div>
    <div class="sect">Docking, per receptor (bar below axis = better than ABA)</div>
    ${spark(r)}
    <dl class="kv">
      <dt>mean vs ABA</dt><dd>${r.dMean===null?'--':(r.dMean>0?'+':'')+r.dMean.toFixed(2)} kcal/mol</dd>
      <dt>best score</dt><dd>${fmt(r.sBest,1)} kcal/mol</dd>
      <dt>price</dt><dd>${priceLine}</dd>
      <dt>properties</dt><dd>MW ${fmt(r.mw,0)} &middot; cLogP ${fmt(r.clogp,1)} &middot; TPSA ${fmt(r.tpsa,0)} &middot; QED ${fmt(r.qed,2)}</dd>
    </dl>
    ${mdBlock}
    ${r.gate?'':`<div class="why">Gated out: ${r.why}</div>`}
  </article>`;
}

function table(rows){
  const head = ['ligand','ZINC','promise','vs ABA','n beat','anchor','off-target sel.','MM-GBSA','pose RMSD','MW','cLogP','TPSA','QED','$/g (gram scale)','gate'];
  const body = rows.map(r=>{
    const m=bestMD(r);
    return `<tr>
      <td>${r.id}</td><td class="zinc">${r.zinc}</td><td>${fmt(r.promise,1)}</td>
      <td>${r.dMean===null?'--':(r.dMean>0?'+':'')+r.dMean.toFixed(2)}</td>
      <td>${r.nBeat}/${r.nPrimary||5}</td><td style="text-align:left">${r.anchor.replace(/_/g,' ')}</td>
      <td>${r.sel===null?'--':(r.sel>0?'+':'')+r.sel.toFixed(2)}</td>
      <td>${m?fmt(m.dg,1):'--'}</td><td>${m?fmt(m.rmsd,2):'--'}</td>
      <td>${fmt(r.mw,0)}</td><td>${fmt(r.clogp,1)}</td><td>${fmt(r.tpsa,0)}</td><td>${fmt(r.qed,2)}</td>
      <td>${r.priceG===null?'--':Math.round(r.priceG).toLocaleString()}</td>
      <td>${r.gate?'pass':'<span style="color:var(--critical)">fail</span>'}</td></tr>`;
  }).join('');
  return `<table><thead><tr>${head.map(h=>`<th>${h}</th>`).join('')}</tr></thead><tbody>${body}</tbody></table>`;
}

let drawer=null;
function depict(){
  if(!window.SmilesDrawer) return;
  if(!drawer) drawer = new SmilesDrawer.Drawer({width:320,height:168,terminalCarbons:true,
     compactDrawing:false, bondThickness:1.1});
  const theme = document.documentElement.dataset.theme==='dark' ? 'dark':'light';
  document.querySelectorAll('canvas[data-smiles]').forEach(c=>{
    const s=c.dataset.smiles; if(!s) return;
    try{ SmilesDrawer.parse(s, t=>drawer.draw(t,c,theme,false)); }catch(e){}
  });
}

function current(){
  const f=document.getElementById('filt').value;
  const s=document.getElementById('sort').value;
  const q=document.getElementById('q').value.trim().toLowerCase();
  let rows=ROWS.filter(r=>{
    if(f==='gate'&&!r.gate) return false;
    if(f==='md'&&!Object.keys(r.md).length) return false;
    if(f==='anchor'&&!(r.anchor==='anionic'||r.anchor==='anion_mimic')) return false;
    if(f==='priced'&&r.priceG===null) return false;
    if(q){
      const hay=(r.id+' '+r.zinc+' '+r.smiles+' '+r.vendor+' '+r.vendorG).toLowerCase();
      if(!hay.includes(q)) return false;
    }
    return true;
  });
  const key={promise:r=>-(r.promise??-1e9), dMean:r=>(r.dMean??1e9),
    mdg:r=>{const m=bestMD(r); return m?m.dg:1e9;}, sel:r=>-(r.sel??-1e9),
    priceG:r=>(r.priceG??1e12), mw:r=>(r.mw??1e9)}[s];
  rows.sort((a,b)=>key(a)-key(b));
  return rows;
}

function render(){
  const rows=current();
  document.getElementById('count').textContent=rows.length+' of '+ROWS.length+' ligands';
  document.getElementById('cards').innerHTML=rows.map(card).join('');
  document.getElementById('table').innerHTML=table(rows);
  depict();
}

document.getElementById('filt').onchange=render;
document.getElementById('sort').onchange=render;
document.getElementById('q').oninput=render;
document.getElementById('btnCards').onclick=()=>{
  document.getElementById('cards').classList.remove('hidden');
  document.getElementById('table').classList.add('hidden');
  document.getElementById('btnCards').ariaPressed='true';
  document.getElementById('btnTable').ariaPressed='false';};
document.getElementById('btnTable').onclick=()=>{
  document.getElementById('cards').classList.add('hidden');
  document.getElementById('table').classList.remove('hidden');
  document.getElementById('btnCards').ariaPressed='false';
  document.getElementById('btnTable').ariaPressed='true';};
document.getElementById('theme').onclick=()=>{
  const d=document.documentElement.dataset.theme==='dark';
  document.documentElement.dataset.theme=d?'light':'dark';
  document.getElementById('theme').textContent=d?'Dark':'Light';
  depict();};

document.addEventListener('mouseover',e=>{
  const t=e.target.closest('[data-tip]');
  if(!t){tip.style.opacity=0;return;}
  tip.textContent=t.dataset.tip; tip.style.opacity=1;
  const r=t.getBoundingClientRect();
  tip.style.left=Math.min(window.innerWidth-tip.offsetWidth-8, r.left)+'px';
  tip.style.top=Math.max(8, r.top-tip.offsetHeight-8)+'px';
});

document.getElementById('foot').innerHTML = META.footer;
tiles(); render();
</script>
</body>
</html>
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--triage", required=True, help="candidates_full.csv")
    ap.add_argument("--md", default=None, help="tierA_results.csv")
    ap.add_argument("--md-analysis", default=None,
                    help="reports/md/md_analysis_tierA.csv (or the older .json)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=0, help="limit rows (0 = all)")
    ap.add_argument("--title", default="ABA analogue candidates")
    args = ap.parse_args()

    triage = pd.read_csv(args.triage)
    receptors = [r for r in RECEPTOR_ORDER if f"score_{r}" in triage.columns]
    if not receptors:
        receptors = sorted(c[6:] for c in triage.columns if c.startswith("score_"))

    md = load_md(args.md)
    mdan = load_md_analysis(args.md_analysis)
    rows = build_rows(triage, md, mdan, receptors, args.top)

    # Two independent MD sources feed the page: --md (tierA_results.csv, written
    # per run by the MD driver) and --md-analysis (md_analysis_tierA.csv, the
    # aggregated table).  Report both counts: a run that passes only one of them
    # still produces a page full of simulation data, and a single number here
    # previously read as "no MD" when in fact 31 rows carried it.
    n_md = sum(1 for r in rows if r["md"])
    n_mdan = sum(1 for r in rows if r["mdan"])
    ns = {m.get("ns") for r in rows for m in r["md"].values() if m.get("ns")}
    md_note = (f"{sorted(ns)[0]:g} ns implicit solvent, MM-GBSA" if ns
               else "not run yet")

    meta = {
        "short": {r: short_receptor(r) for r in receptors},
        "tick": {r: short_receptor(r).split()[0].replace("PYL", "L").replace("PYR", "R")
                 for r in receptors},
        "md_note": md_note,
        "footer": (
            "Generated by <code>analysis/build_dashboard.py</code> on "
            f"{date.today().isoformat()}. "
            "Docking scores are AutoDock Vina, exhaustiveness 40, rigid receptor; "
            "differences are against abscisic acid docked in the identical box. "
            "MM-GBSA values are single-trajectory interaction energies with no "
            "entropy term and Gasteiger ligand charges &mdash; they rank, they do "
            "not measure. Prices marked &lsquo;sample only&rsquo; are per-gram "
            "conversions of milligram research packs and are not achievable at "
            "scale. Nothing here has been tested in a plant. "
            "An ABA agonist does not make a plant grow better &mdash; under good "
            "conditions it does the opposite, because the receptor&rsquo;s job is "
            "to close stomata and slow growth. The claim is drought "
            "<em>survival</em>, conditional on drought, with a yield cost when "
            "water is available. The eight purchasable compounds, what each is "
            "predicted to do and what would falsify the filter are written down "
            "in advance in <code>reports/validation_protocol.md</code>."
        ),
    }

    payload = {"receptors": receptors, "rows": rows, "meta": meta}
    html = (HTML
            .replace("__TITLE__", args.title)
            .replace("__SUBTITLE__",
                     f"{len(rows)} ligands &middot; {len(receptors)} PYR/PYL receptor structures "
                     f"&middot; docking, mechanism, cost, off-target and molecular-dynamics "
                     f"evidence in one place. Every number is a prediction.")
            .replace("__DATA__", json.dumps(payload, separators=(",", ":"))))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"wrote {out}  ({len(rows)} ligands, {n_md} from --md, "
          f"{n_mdan} from --md-analysis, {out.stat().st_size/1024:.0f} kB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
