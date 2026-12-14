import pandas as pd
import plotly.io as pio
from pathlib import Path
import json

def generate_html_report(mutation_id, energy_type, data_type,
                        plot_fig, table_fig, energies,
                        distribution_stats, gpd_result_right, gpd_result_left,
                        survival_data, wilcoxon_results, output_dir):  # параметр output_dir
    """Генерирует HTML отчет."""
    
    # Исправляем: используем output_dir вместо output_path
    html_path = output_dir / f"{mutation_id}_{energy_type}_{data_type}_analysis.html"
    
    plot_html = pio.to_html(plot_fig, full_html=False, include_plotlyjs='../../plotly.min.js' if (output_dir.parent.parent / 'plotly.min.js').exists() else True)
    table_html = pio.to_html(table_fig, full_html=False, include_plotlyjs=False)
    
    from .guide import STYLE
    from html import escape
    notes = []
    for name, result in [("Нижний",gpd_result_left),("Верхний",gpd_result_right)]:
        if "shape" in result:
            note = f"порог {result['threshold']:.5g}, превышений {result['exceedances_count']}. Бирюзовый график показывает наблюдения, оранжевый — модель."
        elif len(energies)<50:
            note = f"всего {len(energies)} наблюдений, в программе требуется от 50 и минимум 10 за порогом."
        else:
            note = escape(result.get("error","нет оценки"))
        notes.append(f"{name} хвост — {note}")
    axis = "ΔG = ALT − REF" if data_type=="diff" else data_type.upper()
    full_html = f"""<!doctype html><meta charset="utf-8"><title>{energy_type} · {axis}</title>{STYLE}
    <a href="../../index.html">Все отчёты</a> · <a href="../../_cohort/guide.html">Словарь</a> ·
    <a href="../../_cohort/robust/index.html#{energy_type}">Z и ранги по конструктам</a>
    <h1>{escape(mutation_id)} · {energy_type} · {axis}</h1>
    <p>{len(energies)} наблюдений, разных значений {len(set(energies))}. Верхний левый график показывает частоты.
    Справа бирюзовая линия показывает долю значений до порога включительно, оранжевая — строго выше.
    Нижний ряд показывает отклонения от нормального распределения и значения по порядку.</p>
    <div style="overflow:auto"><div style="min-width:800px">{plot_html}</div></div>
    <h3>Модель Парето (GPD)</h3><p>{"<br>".join(notes)}</p>
    <p>Вилкоксон сравнивает пары ALT и REF. Для всех трёх представлений канала это одна проверка. Перекрытия окон ограничивают интерпретацию p.</p>
    {table_html}"""
    with open(html_path, 'w', encoding='utf-8') as f:
        f.write(full_html)
    
    return html_path

def save_json_results(mutation_id: str, energy_type: str, data_type: str,
                     distribution_stats: dict, gpd_result_right: dict, gpd_result_left: dict,
                     survival_data: dict, wilcoxon_results: dict, output_path: Path):
    """Сохраняет результаты в JSON (с двумя GPD результатами)."""
    
    json_results = {
        'mutation_id': mutation_id,
        'energy_type': energy_type,
        'data_type': data_type, 'difference_order': 'ALT - REF',
        'distribution_stats': distribution_stats,
        'gpd_analysis_right': gpd_result_right,  # Правый хвост
        'gpd_analysis_left': gpd_result_left,    # Левый хвост
        'survival_analysis': survival_data,
        'wilcoxon_analysis': wilcoxon_results,
        'generated_at': pd.Timestamp.now().isoformat()
    }
    
    json_path = output_path / f"{mutation_id}_{energy_type}_{data_type}_full_results.json"
    with open(json_path, 'w', encoding='utf-8') as f:
        json.dump(json_results, f, indent=2, ensure_ascii=False)
    
    return json_path