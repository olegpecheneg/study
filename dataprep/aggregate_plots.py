"""One offline report across all matched pairs and equally weighted sample means."""
import csv
from html import escape
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy import stats

if __package__:
    from .stats_utils import fit_gpd_to_left_tail, fit_gpd_to_tail
else:
    from stats_utils import fit_gpd_to_left_tail, fit_gpd_to_tail

CHANNELS = ("Energy", "EnergyLeft", "EnergyRight")
LEVELS = ("Construct pairs", "Sample means")
COLUMNS = ("REF", "ALT", "ALT − REF")


def describe(values):
    x = np.asarray(values, dtype=float)
    q = np.percentile(x, [0, 5, 25, 50, 75, 95, 99, 99.9, 100])
    spread = q[-1] > q[0]
    row = dict(n=len(x), mean=float(x.mean()), sd=float(x.std()),
               median=q[3], iqr=q[4]-q[2], mad=np.median(np.abs(x-q[3])),
               skew=stats.skew(x, bias=False) if spread and len(x) >= 3 else None,
               excess=stats.kurtosis(x, bias=False) if spread and len(x) >= 4 else None)
    row.update(zip(("min", "p05", "p25", "p50", "p75", "p95", "p99", "p99.9", "max"), q))
    row["AD_p"] = (stats.anderson(x, method="interpolate").pvalue
                   if spread and len(x) >= 10 else None)
    for side, fit in (("lower", fit_gpd_to_left_tail), ("upper", fit_gpd_to_tail)):
        result = fit(x)
        for key in ("threshold", "exceedances_count", "shape", "scale", "error"):
            row[f"{side}_{key}"] = result.get(key)
    return {k: None if isinstance(v, float) and not np.isfinite(v) else v for k, v in row.items()}


def load_samples(paths):
    data = {channel: [] for channel in CHANNELS}
    sites = set()
    reasons = set()
    for path in paths:
        records = json.loads(path.read_text())
        groups = {c: [] for c in CHANNELS}
        for p in records:
            groups[p["energy_type"]].append((p["ref_energy"], p["alt_energy"]))
        for channel, pairs in groups.items():
            if not pairs or not np.isfinite(pairs).all():
                raise ValueError(f"Missing or nonfinite {channel} pairs in {path}")
            data[channel].append(np.asarray(pairs, dtype=float))
        positions = {p.get("snp") for p in records}
        if len(positions) != 1 or None in positions or any(
                p.get("variant_count", 1) != 1 or not p.get("alt_allele") for p in records):
            reasons.add("Variant plots require exactly one substitution per sample.")
        elif positions & sites:
            reasons.add("Repeated positions would merge distinct samples in the variant plots.")
        sites.update(positions)
    if len(paths) < 2:
        reasons.add("Cross-variant plots require at least two samples.")
    if any(len(x) < 3 for group in data.values() for x in group):
        reasons.add("The group tests require at least three matched constructs per sample.")
    return data, sorted(reasons)


def levels(samples):
    return np.concatenate(samples), np.array([s.mean(axis=0) for s in samples])


def display(x):
    return "—" if x is None else escape(f"{x:.5g}" if isinstance(x, float) else str(x))


def distributions(data, output):
    rows = []
    sections = []
    for channel, samples in data.items():
        sections.append(f"<h2>{channel}</h2>")
        for label, pairs in zip(LEVELS, levels(samples)):
            ref, alt = pairs.T
            diff = alt - ref
            p = None
            if len(diff) >= 10 and np.any(diff):
                p = float(stats.wilcoxon(diff).pvalue)
            fig = make_subplots(rows=2, cols=3, subplot_titles=COLUMNS, vertical_spacing=.14)
            start = len(rows)
            for i, (name, x, color) in enumerate(zip(COLUMNS, (ref, alt, diff),
                                                    ("#305d91", "#168277", "#ac5629")), 1):
                row = dict(channel=channel, level=label, series=name, **describe(x))
                row["paired_Wilcoxon_p"] = p if i == 3 else None
                rows.append(row)
                counts, edges = np.histogram(x, bins=min(70, max(1, int(np.sqrt(len(x))))))
                fig.add_bar(x=(edges[:-1]+edges[1:])/2, y=counts, width=np.diff(edges),
                            marker_color=color, row=1, col=i)
                values, freq = np.unique(x, return_counts=True)
                fig.add_scatter(x=values, y=freq.cumsum()/len(x), mode="lines+markers",
                                line_shape="hv", line_color=color, row=2, col=i)
            fig.update_yaxes(title_text="Count", row=1, col=1)
            fig.update_yaxes(title_text="Empirical CDF", row=2, col=1)
            fig.update_yaxes(range=[0, 1.05], row=2)
            fig.update_layout(height=450, template="plotly_white", showlegend=False,
                              margin=dict(t=45, b=35, l=50, r=20))
            sections += [f"<h3>{label} · n = {len(diff)}</h3>",
                         fig.to_html(full_html=False, include_plotlyjs=False),
                         "<table><tr><th>Statistic</th><th>REF</th><th>ALT</th><th>ALT − REF</th></tr>"]
            for key in list(rows[start])[3:]:
                cells = "".join(f"<td>{display(row[key])}</td>" for row in rows[start:])
                sections.append(f"<tr><th>{key}</th>{cells}</tr>")
            sections.append("</table>")
    with (output / "statistics.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    (output / "statistics.json").write_text(json.dumps(rows, indent=2, allow_nan=False))
    return sections


def aggregate(root, samples):
    paths = [root / name / f"{name}_master_data.json" for name in samples]
    data, notes = load_samples(paths)
    with tempfile.TemporaryDirectory(dir=root.parent) as temp:
        stage = Path(temp)
        output = stage / "output"
        output.mkdir()
        sections = distributions(data, output)
        group = output / "group"
        if not notes:
            source = stage / "samples"
            source.mkdir()
            for path in paths:
                os.link(path, source / path.name)
            subprocess.run([sys.executable, str(Path(__file__).with_name("run_all_analysis.py")),
                            str(source), "-o", str(group), "--test", "wilcoxon",
                            "--fdr-alpha", "0.05", "--no-png"], check=True,
                           env={**os.environ, "MITO_PLOTLY_JS": "../../../../plotly.min.js"})
            if not list(group.rglob("*heatmap.html")):
                notes.append("Heatmap omitted. No substitution type has three distinct variant sites.")
            for channel in CHANNELS:
                for sign in ("positive", "negative"):
                    if not (group / "extreme_analysis" / channel / f"bar_plot_{sign}.html").exists():
                        notes.append(f"{channel}: no {sign} mean changes.")
        page = ['''<!doctype html><meta charset="utf-8"><title>DIID | Cohort</title>
<script src="../plotly.min.js"></script>
<style>body{max-width:1120px;margin:2rem auto;font:16px/1.5 system-ui;color:#162c3c;padding:0 2rem}
a{color:#00685e}h2{border-top:1px solid #aac;padding-top:1em}table{border-collapse:collapse;width:100%;font-size:14px}
th,td{text-align:right;border-bottom:1px solid #dee5eb;padding:4px}th:first-child{text-align:left}
ul{columns:2}li{break-inside:avoid}h3{margin-top:2rem;color:#005d58}</style>
<a href="../index.html">All samples</a> · <a href="statistics.csv">CSV</a> · <a href="statistics.json">JSON</a>
<h1>Energy distributions across samples</h1>
<p>Energy in kcal/mol. Differences use ALT − REF. Construct pairs give more weight to samples with more matches.
Sample means give each sample one vote. Each sample represents one variant only in single-substitution panels.</p>
<p>SD uses the population denominator. AD is the Anderson–Darling normality test. Paired Wilcoxon and AD require
at least ten observations here. Dashes indicate unavailable estimates. Overlapping constructs are dependent.
Treat p-values as exploratory. Group test threshold: FDR 0.05.</p><h2>Cross-variant plots</h2>''']
        page.extend(f"<p>{escape(note)}</p>" for note in notes)
        page.append("<ul>")
        for path in sorted(group.rglob("*")):
            if path.suffix in (".html", ".csv"):
                page.append(f'<li><a href="{path.relative_to(output).as_posix()}">{path.parent.name} · {path.name}</a></li>')
        page += ["</ul>", *sections]
        (output / "index.html").write_text("\n".join(page), encoding="utf8")
        target = root / "_cohort"
        if target.exists():
            if not (target / "statistics.json").is_file():
                raise ValueError("Reserved report name: _cohort")
            target.rename(stage / "previous")
        output.rename(target)


if __name__ == "__main__":
    import argparse
    from plotly.offline import get_plotlyjs
    parser = argparse.ArgumentParser()
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("-o", "--output_dir", type=Path, required=True)
    parser.add_argument("--no-png", action="store_true")
    args = parser.parse_args()
    files = sorted(args.data_dir.rglob("*_master_data.json"))
    if not files:
        parser.error("No master JSON files")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    values, _ = load_samples(files)
    body = distributions(values, args.output_dir)
    (args.output_dir / "plotly.min.js").write_text(get_plotlyjs(), encoding="utf8")
    (args.output_dir / "index.html").write_text(
        '<!doctype html><meta charset="utf-8"><script src="plotly.min.js"></script>' + "".join(body),
        encoding="utf8")
