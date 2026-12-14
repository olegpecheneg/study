"""Interactive and tabular exports for verified construct pairs."""
from collections import defaultdict
import csv
from html import escape
import json
from pathlib import Path
from statistics import mean

import plotly.graph_objects as go

from .colors import generate_distinct_colors
from .html_builder import generate_plotly_html_from_master_json
from .io import write_outlier_stats
from .main import analyze_mutation_energy_distribution
from .plot_export import plot_energy_comparison


def export_sample(folder, sample, points, energies):
    by_type = defaultdict(list)
    for point in points:
        by_type[point["energy_type"]].append(point)
    # Attach the three measurements to the same construct for the click panel.
    triplets = defaultdict(dict)
    for point in points:
        triplets[point["construct_id"]][point["energy_type"]] = [point["ref_energy"], point["alt_energy"]]
    for point in points:
        point["paired_energies"] = triplets[point["construct_id"]]
    stats = {}
    for energy in energies:
        group = by_type[energy]
        snps = [p["snp"] for p in group]
        positions = sorted({s for s in snps if s is not None})
        colors = dict(zip(positions, generate_distinct_colors(len(positions)))) if positions else {}
        result = plot_energy_comparison(
            [p["ref_energy"] for p in group], [p["alt_energy"] for p in group],
            snps, colors, energy, str(folder), sample, group)
        for key in ("search_data_file", "detailed_data_file"):
            if not result[key] or not Path(result[key]).is_file():
                raise RuntimeError(f"Missing {key} for {sample} / {energy}")
        for point, detail in zip(group, result.pop("point_records"), strict=True):
            point.update(detail)
        stats[energy] = result
    write_outlier_stats(stats, str(folder), sample)
    master = folder / f"{sample}_master_data.json"
    with master.open("w") as stream:
        json.dump(points, stream, allow_nan=False)
    charts = generate_plotly_html_from_master_json(str(master), str(folder))
    if set(charts) != set(energies):
        raise RuntimeError(f"Incomplete interactive charts for {sample}")
    if len(by_type["Energy"]) >= 10:
        analysis = analyze_mutation_energy_distribution(str(master), str(folder.parent))
        for energy in energies:
            if set(analysis.get(energy, {})) != {"ref", "alt", "diff"}:
                raise RuntimeError(f"Incomplete analysis for {sample} / {energy}")
    rows = []
    for energy in energies:
        group = by_type[energy]
        delta = [p["alt_energy"] - p["ref_energy"] for p in group]
        rows.append(dict(sample=sample, energy=energy, n=len(group), mean_alt_minus_ref=mean(delta),
                         minimum=min(delta), maximum=max(delta)))
    return rows


def write_summary(root, rows, energies):
    with (root / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    fig = go.Figure()
    for energy in energies:
        subset = [r for r in rows if r["energy"] == energy]
        fig.add_bar(name=energy, x=[r["sample"] for r in subset], y=[r["mean_alt_minus_ref"] for r in subset])
    fig.update_layout(template="plotly_white", yaxis_title="Mean ALT − REF (kcal/mol)", xaxis_type="category")
    page = ['<!doctype html><meta charset="utf-8"><title>DIID | Energy comparisons</title>',
            '<style>body{font:16px/1.5 system-ui;color:#162c3c;max-width:1180px;margin:3rem auto;padding:0 2rem}table{border-collapse:collapse;width:100%}td,th{padding:.6rem;text-align:left;border-bottom:1px solid #ccd8dc}a{color:#00685e}</style>',
            '<h1>DIID · Энергии конструкций</h1><p><a href="_cohort/guide.html">Как читать каждый показатель</a></p><p><a href="_cohort/robust/index.html">Энергии, изменения и ранги по конструктам</a></p><p><a href="_cohort/index.html">Распределения и сравнение образцов</a></p><p>По вертикали — среднее ΔG = ALT − REF, ккал/моль. Отрицательные значения означают снижение энергии.</p>',
            fig.to_html(full_html=False, include_plotlyjs="plotly.min.js"),
            '<p><a href="summary.csv">Сводка CSV</a> · Нажми точку на диаграмме для просмотра конструкта. Распределения строятся от 10 пар.</p>',
            '<table><tr><th>Sample</th><th>Energy</th><th>Pairs</th><th>Mean ALT − REF</th><th>Scatter</th><th>Distributions</th></tr>']
    for row in rows:
        sample, energy = row["sample"], row["energy"]
        links = " / ".join(f'<a href="{sample}/{energy}/{sample}_{energy}_{kind}_analysis.html">{kind}</a>'
                           for kind in ("ref", "alt", "diff")) if row["n"] >= 10 else "n < 10"
        page.append(f'<tr><td><a href="{sample}/comparison.html">{escape(sample)}</a></td><td>{energy}</td>'
                    f'<td>{row["n"]}</td><td>{row["mean_alt_minus_ref"]:.4g}</td>'
                    f'<td><a href="{sample}/{energy}_comparison_interactive.html">Interactive</a> / '
                    f'<a href="{sample}/{energy}_comparison.png">PNG</a></td><td>{links}</td></tr>')
    page.append("</table>")
    (root / "index.html").write_text("\n".join(page), encoding="utf8")
