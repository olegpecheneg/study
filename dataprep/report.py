"""Pair upstream results by construct ID within a center, independent of row order."""
from hashlib import sha256
import csv
import json
import math
from pathlib import Path
import re

import plotly.graph_objects as go

ENERGIES = ("EnergyLeft", "EnergyRight", "Energy")


def rows(path, prefix):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream, skipinitialspace=True)
        if "ConstructID" not in (table.fieldnames or []):
            raise ValueError(f"No ConstructID column in {path}")
        result = {}
        for row in table:
            cid = row["ConstructID"]
            key = cid.removeprefix(prefix)
            if not key.startswith("-CGS-") or key in result:
                raise ValueError(f"Unexpected or duplicate construct {cid} in {path}")
            result[key] = row
        return result


def compare(run, reference, sample):
    relative = f"{reference}-{sample}"
    ref_dir = run / "Energies" / reference
    alt_dir = run / "Energies" / relative
    centers = sorted(ref_dir.glob("*-EF.csv"))
    if not centers:
        raise ValueError(f"No reference energies in {ref_dir}")
    expected = {relative + p.name.removeprefix(reference) for p in centers}
    if expected != {p.name for p in alt_dir.glob("*-EF.csv")}:
        raise ValueError(f"Missing or unexpected energy files for {sample}")
    from Bio import SeqIO
    references = json.loads((run / "Sequences/reference_sequence_information.json").read_text())
    path = references[reference.split("-")[1]]["Path"]
    sequence = SeqIO.read(run / "Sequences" / path, "fasta").seq
    variants = set()
    substitutions = {}
    with (run / "Sequences/Relative" / f"{sample}.csv").open() as stream:
        for record in csv.reader(stream):
            pos = int(record[0])
            variants.add(pos)
            if record[1] == "S":
                substitutions[pos] = [sequence[pos-1], record[2]]
    from .mt_coding import annotate, reference_ok
    annotation = dict(consequence="unclassified", coding_genes="", codon_changes="")
    if len(variants) == len(substitutions) == 1 and reference_ok(sequence):
        pos, (before, after) = next(iter(substitutions.items()))
        if after in set("ACGT") and before != after:
            annotation = annotate(sequence, pos, before, after)
    for path in centers:
        base = relative + path.name.removeprefix(reference).removesuffix("-EF.csv")
        ref = rows(path, reference)
        alt = rows(alt_dir / f"{base}-EF.csv", relative)
        details = rows(run / "Constructs" / relative / f"{base}-CF.csv", relative)
        ref_file = run / "Constructs" / reference / path.name.replace("-EF.csv", "-CF.csv")
        original = rows(ref_file, reference) if ref_file.exists() else {}
        scores = run / "Fragility" / relative / f"{base}-FF.csv"
        with scores.open() as stream:
            score_rows = list(csv.DictReader(stream))
        if len(score_rows) != len(ref) or sum(r["ContainsVariant"] == "True" for r in score_rows) != len(alt):
            raise ValueError(f"Incomplete scores for {base}")
        if alt.keys() != details.keys() or not alt.keys() <= ref.keys():
            raise ValueError(f"Unmatched construct in {base}")
        for key in sorted(alt):
            detail = details[key]
            starts = [int(detail[f"Arm{i}Start"]) for i in range(1, 5)]
            windows = [detail[f"SequenceWindow{i}"] for i in range(1, 7)]
            positions = sorted(pos for pos in variants if any(
                start <= pos < start + len(seq) for start, seq in zip(starts, (windows[2], windows[0], windows[1], windows[3]), strict=True)))
            pair = substitutions.get(positions[0], (None, None)) if len(positions) == 1 else (None, None)
            for energy in ENERGIES:
                x, y = float(ref[key][energy]), float(alt[key][energy])
                if not math.isfinite(x) or not math.isfinite(y):
                    raise ValueError(f"Nonfinite energy in {base}")
                start = {"EnergyLeft": 1, "EnergyRight": 3, "Energy": 5}[energy]
                inputs = [r[f"SequenceWindow{i}"] for r in (original[key], detail)
                          for i in (start, start+1)] if original else []
                window_pair = sha256("|".join(inputs).encode()).hexdigest() if inputs else None
                topology = {}
                if energy == "Energy" and "Duplex" in ref[key]:
                    for side, data in (("ref", ref[key]), ("alt", alt[key])):
                        topology[side+"_pairs_i"] = int(data["PairsI"])
                        topology[side+"_pairs_d"] = int(data["PairsD"])
                        topology[side+"_duplex"] = data["Duplex"]
                    if "energy_ii_only" in ref[key]:
                        for name in ("EnergyLeft", "EnergyRight", "energy_ii_only", "energy_dd_only"):
                            for side, data in (("ref",ref[key]),("alt",alt[key])):
                                topology[side+"_"+name] = float(data[name])
                            topology["delta_"+name] = round(topology["alt_"+name]-topology["ref_"+name], 12)
                yield dict(**topology, **annotation, channel_input_changed=inputs[:2] != inputs[2:] if inputs else None,
                           window_pair=window_pair, construct_id=relative + key, individual_id=sample, energy_type=energy,
                           ref_energy=x, alt_energy=y, center_position=int(detail["CenterPosition"]),
                           alleles={str(k): substitutions[k] for k in positions if k in substitutions},
                           ref_allele=pair[0], alt_allele=pair[1], variant_count=len(variants),
                           snp=positions[0] if positions else None, positions=positions,
                           **{f"arm{i}_start": v for i, v in enumerate(starts, 1)},
                           **{f"sequence_window{i}": v for i, v in enumerate(windows, 1)})


def report(run):
    run = Path(run)
    manifest = json.loads((run / "manifest.json").read_text())
    reference = "SEQ-" + "-".join(manifest["reference"])
    if not manifest["samples"] or not re.fullmatch(r"SEQ-\w+-\w+", reference):
        raise ValueError("Invalid run manifest")
    from .exports import export_sample, write_summary
    from plotly.offline import get_plotlyjs
    (run / "report").mkdir(exist_ok=True)
    (run / "report/plotly.min.js").write_text(get_plotlyjs(), encoding="utf8")
    summary = {}
    totals = []
    contacts = []
    for sample in manifest["samples"]:
        if not re.fullmatch(r"[a-zA-Z0-9_]+", sample):
            raise ValueError(f"Invalid ID {sample}")
        points = list(compare(run, reference, sample))
        if not points:
            raise ValueError(f"No variant-bearing constructs for {sample} in {reference}")
        if manifest.get("model") == "oriented":
            fields = ("individual_id", "construct_id", "ref_energy", "alt_energy",
                      "ref_pairs_i", "ref_pairs_d", "alt_pairs_i", "alt_pairs_d",
                      "ref_duplex", "alt_duplex")
            if any("ref_energy_ii_only" in p for p in points):
                fields += tuple(side+"_"+name for name in ("EnergyLeft","EnergyRight","energy_ii_only","energy_dd_only")
                                for side in ("ref","alt","delta"))
            contacts.extend({k: p[k] for k in fields} for p in points if p["energy_type"]=="Energy")
        folder = run / "report" / sample
        folder.mkdir(parents=True, exist_ok=True)
        totals.extend(export_sample(folder, sample, points, ENERGIES))
        fig = go.Figure()
        for energy in ENERGIES:
            subset = [p for p in points if p["energy_type"] == energy]
            fig.add_scattergl(name=energy, mode="markers", opacity=0.65,
                              x=[p["ref_energy"] for p in subset], y=[p["alt_energy"] for p in subset],
                              text=[p["construct_id"] for p in subset])
        fig.update_layout(title=f"{sample} · {reference}", xaxis_title="Reference energy",
                          yaxis_title="Sample energy", template="plotly_white")
        fig.write_html(folder / "comparison.html", include_plotlyjs="../plotly.min.js")
        summary[sample] = len(points) // len(ENERGIES)
    from .aggregate_plots import aggregate
    aggregate(run / "report", summary)
    write_summary(run / "report", totals, ENERGIES)
    if contacts:
        with (run / "report/contacts.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(contacts)
        index = run / "report/index.html"
        from html import escape
        parameters = escape(manifest.get("parameters", "RNA Turner 2004"))
        temperature = float(manifest.get("temperature_c", 37))
        label = f"""<section><h2>Спаривание в объединённом канале</h2>
<p>Модель oriented · {parameters} · {temperature:g} °C. Разрешены контакты плеч 2–3 (I) и 1–4 (D).
Достаточно одного типа взаимодействия. Для каждого конструкта приведён один оптимальный дуплекс.</p>
<p><a href="contacts.csv">Скачать пары оснований и структуры REF и ALT для затронутых конструктов</a></p></section>"""
        if "ref_energy_ii_only" in fields:
            label += """<p>В contacts.csv EnergyLeft и EnergyRight рассчитаны на отдельных окнах II и DD.
Минимумы energy_ii_only и energy_dd_only сохраняют границу с NNN в объединённом дуплексе.
Префиксы ref, alt и delta обозначают REF, ALT и ALT − REF в ккал/моль.</p>"""
        index.write_text(index.read_text().replace("</h1>", "</h1>"+label, 1))
    (run / "report/summary.json").write_text(json.dumps(summary, indent=2))
    print("Paired constructs:", summary)
