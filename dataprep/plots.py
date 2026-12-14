import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.stats import probplot, genpareto
from .stats_utils import fit_gpd_to_tail, fit_gpd_to_left_tail


def create_interactive_analysis_plot(energy_type, data_type, energies, individual_id,
                                     paired_data=None, wilcoxon_results=None):
    x = np.asarray(energies, dtype=float)
    values, freq = np.unique(x, return_counts=True)
    tails = [(direction,fit(x)) for direction,fit in
             (("Нижний",fit_gpd_to_left_tail),("Верхний",fit_gpd_to_tail))]
    fits = [(name,res) for name,res in tails if "shape" in res]
    titles = ["Число наблюдений","Доля значений ≤ x и > x",
              "Q–Q · сравнение с нормальным рядом","От минимума до максимума"]
    for name,_ in fits:
        titles += [name+" хвост · плотность",name+" хвост · накопленная доля"]
    fig = make_subplots(rows=2+len(fits), cols=2,subplot_titles=titles,
                        vertical_spacing=.27/(2+len(fits)), horizontal_spacing=.13)
    def line(xx,yy,r,c,name,color="#116c72",shape="linear"):
        fig.add_scatter(x=xx,y=yy,mode="lines",line=dict(color=color,shape=shape),
                        name=name,hovertemplate=name+"<br>%{x:.5g} · %{y:.5g}<extra></extra>",row=r,col=c)
    if len(values)<=12:
        fig.add_bar(x=[f"{v:.6g}" for v in values],y=freq,text=freq,textposition="auto",
                    marker_color="#17766c",hovertemplate="%{x} · %{y} шт.<extra></extra>",row=1,col=1)
        fig.update_xaxes(type="category",row=1,col=1)
    else:
        fig.add_histogram(x=x,nbinsx=min(60,int(np.sqrt(len(x)))+2),marker_color="#17766c",row=1,col=1)
    cdf=freq.cumsum()/len(x)
    xx=np.r_[values[0],values]
    line(xx,np.r_[0,cdf],1,2,"≤ x",shape="hv")
    line(xx,np.r_[1,1-cdf],1,2,"> x","#ad5226","hv")
    fig.update_yaxes(range=[-.04,1.04],row=1,col=2)
    q,y=probplot(x,fit=False)
    fig.add_scatter(x=q,y=y,mode="markers",marker=dict(size=5,color="#146a75"),row=2,col=1)
    if len(values)>1:
        ends=np.array([q[0],q[-1]])
        line(ends,np.polyval(np.polyfit(q,y,1),ends),2,1,"Ориентир","#ad5226")
    line(np.arange(1,len(x)+1),np.sort(x),2,2,"Значение",shape="hv")
    for row,(name,result) in enumerate(fits,3):
        d=(x-result["threshold"])*(-1 if name=="Нижний" else 1)
        d=d[d>0]
        grid=np.linspace(0,max(d),200)
        model=genpareto(result["shape"],scale=result["scale"])
        fig.add_histogram(x=d,histnorm="probability density",marker_color="#a2caca",row=row,col=1)
        line(grid,model.pdf(grid),row,1,"Плотность GPD","#ad5226")
        v,n=np.unique(d,return_counts=True)
        line(np.r_[0,v],np.r_[0,n.cumsum()/len(d)],row,2,"Наблюдения",shape="hv")
        line(grid,model.cdf(grid),row,2,"CDF GPD","#ad5226")
        fig.update_xaxes(title_text="Расстояние за порогом · ккал/моль",row=row)
    axis = "ΔG = ALT − REF" if data_type=="diff" else data_type.upper()
    fig.update_xaxes(title_text=axis+" · ккал/моль",row=1)
    fig.update_xaxes(title_text="Теоретический квантиль",row=2,col=1)
    fig.update_xaxes(title_text="Номер после сортировки",row=2,col=2)
    fig.update_yaxes(title_text=axis+" · ккал/моль",row=2)
    fig.update_layout(height=335*(2+len(fits)),showlegend=False,template="plotly_white",
                      margin=dict(l=70,r=20,t=55,b=65))
    return fig


def create_statistics_table(energy_type: str, data_type: str,
                           distribution_stats: dict, 
                           gpd_result_right: dict,  # Правый хвост
                           gpd_result_left: dict,   # Левый хвост
                           survival_data: dict, 
                           wilcoxon_results=None):
    """Создает таблицу со статистикой, включая оба хвоста."""
    
    stats = {
        'Количество точек': distribution_stats.get('count', 0),
        'Среднее': f"{distribution_stats.get('mean', 0):.3f}",
        'Стандартное отклонение': f"{distribution_stats.get('std', 0):.3f}",
        'Минимум': f"{distribution_stats.get('min', 0):.3f}",
        'Максимум': f"{distribution_stats.get('max', 0):.3f}",
        'Медиана': f"{distribution_stats.get('median', 0):.3f}",
        'Асимметрия': f"{distribution_stats.get('skewness', 0):.3f}",
        'Эксцесс': f"{distribution_stats.get('kurtosis', 0):.3f}"
    }
    
    # Перцентили
    percentiles = distribution_stats.get('percentiles', {})
    for p_key in ['95', '99', '99.9']:
        if p_key in percentiles:
            stats[f'{p_key}%-й перцентиль'] = f"{percentiles[p_key]:.3f}"
    
    # GPD статистика для ПРАВОГО хвоста
    if 'shape' in gpd_result_right:
        stats['Правый хвост - порог (95%-й)'] = f"{gpd_result_right['threshold']:.3f}"
        stats['Правый хвост - форма (ξ)'] = f"{gpd_result_right['shape']:.4f}"
        stats['Правый хвост - масштаб (σ)'] = f"{gpd_result_right['scale']:.4f}"
        stats['Правый хвост - точек'] = gpd_result_right['exceedances_count']
        stats['Правый хвост - тип'] = gpd_result_right.get('tail_behavior', 'N/A')
    
    # GPD статистика для ЛЕВОГО хвоста
    if 'shape' in gpd_result_left:
        stats['Левый хвост - порог (5%-й)'] = f"{gpd_result_left['threshold']:.3f}"
        stats['Левый хвост - форма (ξ)'] = f"{gpd_result_left['shape']:.4f}"
        stats['Левый хвост - масштаб (σ)'] = f"{gpd_result_left['scale']:.4f}"
        stats['Левый хвост - точек'] = gpd_result_left['exceedances_count']
        stats['Левый хвост - тип'] = gpd_result_left.get('tail_behavior', 'N/A')
    elif 'error' in gpd_result_left:
        stats['Левый хвост - статус'] = gpd_result_left['error']
    
    # Wilcoxon статистика
    if wilcoxon_results and 'error' not in wilcoxon_results:
        stats['Wilcoxon p-value'] = f"{wilcoxon_results['wilcoxon_p_value']:.4g}"
        stats['Wilcoxon статистика'] = f"{wilcoxon_results['wilcoxon_statistic']:.2f}"
        stats['Количество пар'] = wilcoxon_results['n_pairs']
        stats['Средняя разность (ALT − REF)'] = f"{wilcoxon_results['mean_difference']:.3f}"
        stats['Медианная разность'] = f"{wilcoxon_results['median_difference']:.3f}"
        stats['Станд. отклонение разности'] = f"{wilcoxon_results['std_difference']:.3f}"
        stats['Среднее ref'] = f"{wilcoxon_results['ref_mean']:.3f}"
        stats['Среднее alt'] = f"{wilcoxon_results['alt_mean']:.3f}"
        stats['Направление эффекта'] = wilcoxon_results.get('ref_vs_alt', 'N/A')
        stats['Статистическая значимость'] = 'ДА' if wilcoxon_results.get('is_significant', False) else 'НЕТ'
    
    # Создание таблицы
    fig = go.Figure(data=[go.Table(
        header=dict(
            values=['<b>Параметр</b>', '<b>Значение</b>'],
            fill_color='lightgrey', align='center',
            font=dict(size=14, color='black')
        ),
        cells=dict(
            values=[list(stats.keys()), list(stats.values())],
            fill_color='white', align=['left', 'right'],
            font=dict(size=12)
        )
    )])
    
    fig.update_layout(
        title=dict(
            text=f"Статистика {energy_type} ({data_type})",
            x=0.5, font=dict(size=16)
        ),
        height=400 + len(stats) * 25,
        margin=dict(l=20, r=20, t=60, b=20)
    )
    
    return fig