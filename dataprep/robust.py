"""Descriptive two-sided effects, one reference population per sample and channel."""
import csv
import json
from collections import defaultdict
from html import escape
from math import ceil

import numpy as np
from scipy.stats import rankdata
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# Iglewicz–Hoaglin convention for two legacy CSV counters only.
LEGACY_Z_LIMIT = 3.5
NORMAL_MAD = 0.6744897501960817


def deviations(delta):
    return np.round(delta - np.median(delta), 12)


def standardize(delta, peers=()):
    residual = deviations(np.asarray(delta, float))
    mad = float(np.median(abs(residual)))
    scale, source = mad, "local"
    if not mad:
        source = "peer"
        scale = float(np.median(np.concatenate(peers))) if len(peers) else 0
    if not scale:
        return None, mad, None, "undefined"
    return residual / (scale / NORMAL_MAD), mad, scale / NORMAL_MAD, source


def score(records, peers=()):
    ref, alt = (np.array([r[f"{a}_energy"] for r in records], float) for a in ("ref", "alt"))
    if not len(ref) or not np.isfinite([ref, alt]).all():
        raise ValueError("Expected finite paired energies")
    d = np.round(alt - ref, 12)
    z, mad, scale, source = standardize(d, peers)
    rr, ra = rankdata(ref), rankdata(alt)
    shift = ra - rr
    n = len(d)
    k = ceil(n / 100)
    info = {key: records[0].get(key) for key in ("individual_id", "energy_type", "consequence", "coding_genes", "codon_changes")}
    for key in ("snp", "ref_allele", "alt_allele"):
        info[key] = records[0].get(key) if all(r.get("variant_count", 1) == 1 and
                    r.get(key) == records[0].get(key) for r in records) else None
    summary = dict(info, n=n, k=k, median_delta=float(np.median(d)), mad=mad, scale=scale,
                   scale_source=source, mean_delta=float(d.mean()), mean_abs_delta=float(abs(d).mean()),
                   n_lower=int(sum(d < 0)), n_equal=int(sum(d == 0)), n_higher=int(sum(d > 0)),
                   n_z_negative=int(sum(z < -LEGACY_Z_LIMIT)) if z is not None else None,
                   n_z_positive=int(sum(z > LEGACY_Z_LIMIT)) if z is not None else None)
    pairs = defaultdict(list)
    for r, value in zip(records, d):
        pairs[r.get("window_pair")].append(value)
    summary["unique_pairs"] = len(pairs) if None not in pairs else None
    summary["unique_mean_delta"] = float(np.mean([np.mean(v) for v in pairs.values()])) if None not in pairs else None
    weight = (abs(ref) + abs(alt)) / 2
    changed = [r.get("channel_input_changed") for r in records]
    summary["n_changed_inputs"] = sum(changed) if None not in changed else None
    active = {r["window_pair"]:float(value) for r,value in zip(records,d)
              if r.get("channel_input_changed") and r.get("window_pair") is not None}
    vals = np.array(list(active.values()))
    known = None not in pairs and None not in changed
    summary["unique_changed_inputs"] = len(vals) if known else None
    summary["unique_changed_zeros"] = int(sum(vals==0)) if known else None
    summary["unique_changed_mad"] = float(np.median(abs(deviations(vals)))) if known and len(vals) else None
    summary["distinct_deltas"] = len(set(d))
    rows = [dict(info, channel_input_changed=changed[i], pair_mean_abs_energy=float(weight[i]),
                 construct_id=r.get("construct_id", str(i)), window_pair=r.get("window_pair"),
                 ref_energy=float(ref[i]), alt_energy=float(alt[i]), ref_rank=float(rr[i]),
                 alt_rank=float(ra[i]), scale_source=source)
            for i, r in enumerate(records)]
    for name, values in (("delta", d), ("robust_z", z), ("rank_change", shift),
                         ("weighted_delta", np.round(d * weight, 10))):
        for i, row in enumerate(rows):
            row[name] = float(values[i]) if values is not None else None
            row["abs_" + name] = abs(row[name]) if values is not None else None
        for label, sign in (("min", -1), ("max", 1), ("max_abs", 0)):
            field = f"{label}_{name}"
            tail = {1: "top", -1: "bottom", 0: "top_abs"}[sign] + "_1_percent_" + name
            extreme = mean = None
            key = last = None
            if values is not None:
                key = values * sign if sign else abs(values)
                last = np.sort(key)[-k:]
                extreme = float(last[-1]) * (sign or 1)
                mean = float(last.mean()) * (sign or 1)
            summary[field] = extreme
            summary[tail + "_mean"] = mean
            for i, row in enumerate(rows):
                row[tail] = bool(key[i] >= last[0]) if values is not None else None
                row["is_" + field] = bool(key[i] == last[-1]) if values is not None else None
    for side, energy in (("ref", ref), ("alt", alt)):
        for label, sign in (("bottom", -1), ("top", 1)):
            tail = f"{label}_1_percent_{side}_energy"
            extreme = np.sort(energy * sign)[-k:]
            summary[tail + "_mean"] = float(extreme.mean() * sign)
            for row, hit in zip(rows, energy * sign >= extreme[0]):
                row[tail] = bool(hit)
        for label, value in (("best", energy.min()), ("worst", energy.max())):
            mask = energy == value
            name = f"{label}_{side}"
            summary[name + "_energy"] = float(value)
            summary[name + "_rank_change"] = float(shift[mask].mean())
            summary[name + "_abs_rank_change"] = float(abs(shift[mask]).mean())
            for row, hit in zip(rows, mask):
                row["is_" + name] = bool(hit)
    return summary, rows


def analyze(paths, channel):
    groups = []
    for path in paths:
        records = [r for r in json.loads(path.read_text()) if r["energy_type"] == channel]
        for r in records:
            r.setdefault("individual_id", path.name.removesuffix("_master_data.json"))
        if records:
            d = np.round([r["alt_energy"] - r["ref_energy"] for r in records], 12)
            groups.append((records, abs(deviations(d))))
    # Avoid repeated concatenations if all groups have strictly more than half zeros.
    degenerate = all(np.count_nonzero(v) * 2 < len(v) for _, v in groups)
    for i, (records, residuals) in enumerate(groups):
        others = [v for j, (_, v) in enumerate(groups) if j != i] if not degenerate and not np.median(residuals) else []
        yield score(records, others)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


METRICS = {"delta": "ΔG · ккал/моль", "robust_z": "Z · отклонение от медианы", "rank_change": "ΔR · изменение ранга"}


def figure(groups, channel, sites=False):
    """Show frequencies at true positions. Compress large distinct supports into bins."""
    metrics = [m for m in METRICS if any(s["max_abs_"+m] is not None for s, _ in groups)]
    fig = make_subplots(rows=len(metrics), cols=1, vertical_spacing=.14,
                        subplot_titles=[METRICS[m] for m in metrics])
    for panel, metric in enumerate(metrics, 1):
        for j, (s, rows) in enumerate(groups):
            pos = s["snp"] if sites else j
            if s["max_abs_"+metric] is None:
                continue
            values = np.array([r[metric] for r in rows])
            y, counts = np.unique(values, return_counts=True)
            labels = [f"{v:.6g}" for v in y]
            if len(y) > 160:
                counts, edges = np.histogram(values, bins=80)
                y = (edges[1:] + edges[:-1])/2
                labels = [f"{a:.5g} … {b:.5g}" for a,b in zip(edges, edges[1:])]
            hits = np.where(counts > 0)[0]
            fig.add_scatter(x=[pos]*len(hits), y=y[hits], mode="markers",
                            text=[f"{escape(str(s['individual_id']))} · {labels[i]}<br>Конструктов {counts[i]}" for i in hits],
                            hovertemplate="%{text}<extra></extra>",
                            marker=dict(size=6+20*np.sqrt(counts[hits]/len(rows)), color="#106e78",opacity=.75),
                            row=panel,col=1)
    fig.update_xaxes(tickmode="array",tickvals=[s["snp"] if sites else j for j,(s,_) in enumerate(groups)],
                     ticktext=[str(s["snp"] if sites else s["individual_id"]) for s,_ in groups])
    missing = sum(s["scale"] is None for s,_ in groups)
    note = f" · Z недоступен для {missing} из {len(groups)}" if missing else ""
    fig.update_layout(height=320*len(metrics)+80,template="plotly_white", showlegend=False,
                      title=channel + " · размер точки растёт с долей наблюдений" + note +
                      "<br><sup>При более чем 160 разных значениях показаны центры 80 интервалов. Наведи для подсчёта.</sup>")
    return fig


def fmt(x):
    return "—" if x is None else f"{x:.5g}" if isinstance(x,float) else escape(str(x))


def table(headers, rows):
    return ('<div class="scroll"><table><thead><tr>' + ''.join(f'<th>{v}</th>' for v in headers)
            + '</tr></thead><tbody>' + ''.join('<tr>'+''.join(f'<td>{fmt(v)}</td>' for v in row)
            +'</tr>' for row in rows) + '</tbody></table></div>')


def short(r):
    return r["construct_id"] if "-CEN-" not in r["construct_id"] else "CEN-"+r["construct_id"].split("-CEN-")[-1]


def frequencies(rows, key):
    """Use one chart type. Retain exact categories on small discrete supports."""
    x = np.asarray([r[key] for r in rows if r[key] is not None])
    if not len(x):
        return '<p>Здесь MAD = 0. Другие образцы тоже не дали положительного делителя для Z. Все изменения видны слева.</p>'
    values, counts = np.unique(x, return_counts=True)
    if len(values) == 1:
        return f'<p>У всех {len(x)} конструктов одно значение <b>{fmt(values[0])}</b>.</p>'
    exact = len(values) <= 24
    if exact:
        labels = [f"{v:.6g}" for v in values]
        ticks = [f"{v:.4g}" for v in values]
    else:
        counts, edges = np.histogram(x, bins=min(18, int(np.sqrt(len(x)))))
        labels = [f"[{a:.6g}, {b:.6g}{']' if i == len(counts)-1 else ')'}"
                  for i,(a,b) in enumerate(zip(edges,edges[1:]))]
        ticks = [f"{a:.3g}" for a in edges[:-1]]
    fig = go.Figure(go.Bar(x=list(range(len(counts))), y=counts, marker_color="#13776e",
                           customdata=labels, text=counts, textposition="outside", textangle=0,
                           cliponaxis=False, hovertemplate="%{customdata}<br>Конструктов %{y}<extra></extra>"))
    fig.update_layout(template="plotly_white",height=264,margin=dict(l=44,r=10,t=14,b=78),
                      bargap=.2 if exact else .04,showlegend=False)
    fig.update_yaxes(rangemode="tozero",range=[0,float(counts.max())*1.23],title_text="Число пар",
                     tickformat="d",dtick=1 if counts.max()<6 else None)
    step = 1 if len(counts) <= 16 else 2
    fig.update_xaxes(tickvals=list(range(0,len(counts),step)),ticktext=ticks[::step],tickangle=-60,
                     title_text="Значение" if exact else "Левая граница интервала")
    return (f'<div class="scroll"><div style="min-width:0">'+
            fig.to_html(full_html=False,include_plotlyjs=False,config=dict(displayModeBar=False))+'</div></div>')


def sample_block(s, rows, idx):
    n = s["n"]
    title = fmt(s["individual_id"]) + (f' · {s["snp"]}{s["ref_allele"] or ""}→{s["alt_allele"] or ""}' if s["snp"] else "")
    m = s["median_delta"]
    scale = s["scale"]
    parts = [f'<article id="s{idx}" data-median="{m}" data-scale="{scale or 0}"><h3>{title}</h3>',
             f'<p>Из {n} конструктов энергия снизилась у {s["n_lower"]}, осталась прежней у {s["n_equal"]}, выросла у {s["n_higher"]}.</p>',
             f'<p>Аннотация SNV по rCRS — {fmt(s["consequence"])} {fmt(s["codon_changes"] or "")}. Изменился вход канала у {fmt(s["n_changed_inputs"])} из {n} конструктов.</p>',
             f'<p>Максимум |W| равен {fmt(s["max_abs_weighted_delta"])} (ккал/моль)². W = ΔG × (|REF| + |ALT|) / 2. Знак показывает направление изменения. В CSV приведены оба множителя и W для каждого конструкта.</p>',
             f'<p>Различных ΔG по всем строкам — {s["distinct_deltas"]}. После отбора изменённых входов и удаления повторов осталось {fmt(s["unique_changed_inputs"])} пар, у {fmt(s["unique_changed_zeros"])} из них ΔG = 0. MAD на этой подвыборке — {fmt(s["unique_changed_mad"])} ккал/моль. Z по-прежнему рассчитан по полной выборке, когда доступна оценка разброса.</p>',
             '<h4>Какой результат ищем?</h4><p>В каждой строке свой критерий. Нажми на число конструктов, чтобы увидеть все пары, достигшие указанного значения. При отборе по модулю учитываются оба знака.</p>',
             '<div class="scroll"><table><thead><tr><th>Критерий</th><th>Значение</th><th>Число конструктов</th></tr></thead><tbody>']
    for key, name, unit in (("ref_energy","Самая низкая энергия REF","ккал/моль"),
                            ("alt_energy","Самая низкая энергия ALT","ккал/моль"),
                            ("delta","Самое большое изменение энергии · max |ΔG|","ккал/моль"),
                            ("robust_z","Самое далёкое от медианы изменение · max |Z|",""),
                            ("rank_change","Самое большое изменение ранга · max |ΔR|","")):
        absolute = key in METRICS
        extreme = s["max_abs_"+key] if absolute else s["best_"+key]
        if extreme is None:
            continue
        hits = sum((abs(r[key]) if absolute else r[key])==extreme for r in rows)
        parts.append(f'<tr><td>{name}</td><td><strong>{fmt(extreme)}</strong> {unit}</td>'
                     f'<td><button onclick="selectRows({idx},{FIELDS.index(key)},{extreme},{int(absolute)})">Показать {hits} из {n}</button></td></tr>')
    parts.append('</tbody></table></div>')
    if scale:
        r = next(r for r in rows if r["is_max_abs_robust_z"])
        count = sum(t["robust_z"]==r["robust_z"] for t in rows)
        diff = r["delta"]-m
        source = (f'Медиана расстояний до неё (MAD) равна {fmt(s["mad"])} ккал/моль. '
                  f'Одна единица Z равна {fmt(s["mad"])} / 0,67449 ≈ {fmt(scale)} ккал/моль.'
                  if s["scale_source"] == "local" else
                  f'MAD равен нулю. По остальным образцам этого канала одна единица Z равна {fmt(scale)} ккал/моль.')
        parts.append(f'<h4>Откуда взялся Z у {escape(short(r))}</h4>'
                     f'<p>Медиана ΔG равна {fmt(m)} ккал/моль. {source}</p>'
                     f'<p>У этого конструкта ΔG = {fmt(r["delta"])} ккал/моль. '
                     f'Разность с медианой равна {fmt(r["delta"])} − ({fmt(m)}) = {fmt(round(diff,12))} ккал/моль. '
                     f'<b>Z = {fmt(round(diff,12))} / {fmt(scale)} ≈ {fmt(r["robust_z"])}</b>. '
                     f'Число конструктов с таким Z в этом образце — {count} из {n}.</p>')
    parts.append(f'''<details id="all{idx}"><summary>Энергии и ранги отдельных конструктов</summary>
<p>Выбери ID в таблице для пошагового расчёта. Поиск по ID просматривает все {n} пар.</p>
<input placeholder="Часть ID" oninput="searchRows({idx},this.value)">
<button onclick="selectRows({idx})">Сбросить</button>
<button onclick="turn({idx},-1)">Назад</button><button onclick="turn({idx},1)">Вперёд</button>
<span id="count{idx}"></span><div class="scroll"><table><thead><tr>''')
    parts.extend(f'<th><button onclick="sortRows({idx},{j})">{label}</button></th>' for j,label in enumerate(HEAD))
    parts.append(f'</tr></thead><tbody id="rows{idx}"></tbody></table></div><div class="calc" id="calc{idx}"></div></details>')
    parts.append('<h4>Частоты для всех пар</h4><p>Высота столбца показывает число конструктов. '
                 'ΔG и Z дают одинаковые частоты при одинаковой группировке, потому что каждое ΔG переводится в Z по одной формуле. '
                 'Для длинных рядов границы интервалов видны при наведении.</p><div class="grid">')
    parts.extend(f'<section><b>{label}</b>{frequencies(rows,key)}</section>' for key,label in METRICS.items())
    parts.append('</div><details><summary>Средние значения и разброс ΔG · ккал/моль</summary>')
    parts.append(table(["Разных входов","Среднее ΔG","По разным входам","Медиана ΔG","MAD","Ккал/моль на единицу Z"],
                       [[s["unique_pairs"],s["mean_delta"],s["unique_mean_delta"],m,s["mad"],scale]]))
    parts.append('</details>')
    parts.append(f'<details><summary>Оба хвоста · средние по {s["k"]} из {n} наблюдений</summary>')
    parts.append(table(["Показатель","Минимум","Максимум","Нижний 1%","Верхний 1%","1% по модулю"],
                       [[label,s["min_"+k],s["max_"+k],*[s[t+"_1_percent_"+k+"_mean"] for t in ("bottom","top","top_abs")]]
                        for k,label in METRICS.items()]))
    parts.append('</details>')
    data = [[r[f] for f in FIELDS] for r in rows]
    return ''.join(parts)+'</article>', data


FIELDS = ["construct_id","ref_energy","alt_energy","delta","robust_z","ref_rank","alt_rank","rank_change"]
HEAD = ["ID","REF","ALT","ΔG","Z","Ранг REF","Ранг ALT","ΔR"]


def export(paths, output, channels):
    from .guide import STYLE, SCRIPT, write_guide
    output.mkdir()
    write_guide(output.parent)
    page = ['<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>DIID · Конструкты</title><script src="../../plotly.min.js"></script>',STYLE,
            '''<nav><a href="../../index.html">Все отчёты</a> · <a href="../index.html">Когорта</a> · <a href="../guide.html">Словарь показателей</a> · <a href="summary.csv">Сводка CSV</a> · <a href="constructs.csv">Конструкты CSV</a> · <a href="summary.json">JSON</a></nav>
<h1>Как изменились энергия и ранг</h1>
<p><b>ΔG = ALT − REF.</b> На сколько ккал/моль изменилась энергия одного конструкта. Минус означает снижение энергии, плюс — рост.</p>
<p><b>Z = (ΔG − медиана ΔG) / s.</b> На сколько единиц разброса это изменение выше или ниже медианы в том же образце и канале. При Z = 0 изменение совпало с медианой. При ΔG = 0 энергия сохранилась.</p>
<p><b>ΔR = ранг ALT − ранг REF.</b> Как изменилось место среди конструктов. Самая низкая энергия получает место 1. При ΔR &gt; 0 номер места увеличился.</p>
<details><summary>Как вычисляется одна единица Z и что означают вертикальные черты</summary>
<p>Для каждой пары берём расстояние от ΔG до медианы ΔG. Медиана этих расстояний — MAD. Делитель s = MAD / 0,67449. Число 0,67449 — 75-й процентиль стандартного нормального распределения. Такая поправка приводит MAD к шкале стандартного отклонения для нормальных данных.</p>
<p>При MAD = 0 берём медиану абсолютных отклонений других образцов от их собственных медиан в этом канале. Если и она равна нулю или других образцов нет, Z пропускается.</p>
<p>|Z| — модуль Z. У −4 и +4 одинаковый модуль 4. Максимум по модулю выбирает наибольшее расстояние в любую сторону. В таблице пар сохраняется знак.</p></details>''']
    summaries, points, data = [], [], []
    page.append("<nav>Каналы · " + " · ".join(f'<a href="#{c}">{c}</a>' for c in channels) + "</nav>")
    for channel in channels:
        page.append(f'<h2 id="{channel}">{channel}</h2>')
        for s,rows in analyze(paths,channel):
            html, values = sample_block(s,rows,len(data))
            page.append(html)
            data.append(values)
            summaries.append(s)
            points.extend(rows)
    write_csv(output / "summary.csv", summaries)
    write_csv(output / "constructs.csv", points)
    (output / "summary.json").write_text(json.dumps(summaries,allow_nan=False,indent=2))
    page.append("<script>const data="+json.dumps(data,allow_nan=False,ensure_ascii=False).replace("<",r"\u003c")+";"+SCRIPT+"</script></html>")
    (output / "index.html").write_text("\n".join(page),encoding="utf8")
