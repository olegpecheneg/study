"""Offline glossary and construct inspector."""
from html import escape

STYLE = """<style>
body{max-width:1180px;margin:2rem auto;padding:0 2rem;font:16px/1.5 system-ui;color:#183346}
h1{line-height:1.15}h2{border-top:2px solid #17766c;padding-top:1rem;margin-top:3rem;color:#00665f}
h3{font-size:21px;margin-bottom:0}h4{margin-bottom:0}p{max-width:96ch}article{padding:0 0 2rem;border-bottom:1px solid #bbcdd0}
a,button,summary{color:#00665f;cursor:pointer}button,input{background:white;border:1px solid #b6ced0;border-radius:4px;padding:5px;font:inherit}
table{width:100%;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}th,td{text-align:right;border-bottom:1px solid #dfe7ea;padding:7px;white-space:nowrap}th:first-child,td:first-child{text-align:left}
th{background:#eff5f5}tr:hover{background:#f5f9fa}.scroll{overflow:auto}summary{font-weight:600;margin:1rem 0}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(315px,100%),1fr));gap:16px}
section,.calc{padding:14px;background:#f4f8f8;min-width:0}section>b{display:block;margin-bottom:12px}
.freq{display:grid;grid-template-columns:74px 1fr 54px;align-items:center;font-size:14px;font-variant-numeric:tabular-nums}
.freq i{height:10px;background:#17766c}.freq b{text-align:right}.calc{overflow-wrap:anywhere}nav{line-height:2}
#terms td{white-space:normal;text-align:left;overflow-wrap:anywhere}#terms td:first-child{width:32%;font-family:monospace}
@media(max-width:700px){body{padding:0 12px}h1{font-size:25px}}
</style>"""

SCRIPT = """
const observer=new ResizeObserver(entries=>entries.forEach(e=>{const p=e.target.firstElementChild;if(p && p._fullLayout && Math.abs(p._fullLayout.width-e.contentRect.width)>1)Plotly.Plots.resize(p)}));
document.querySelectorAll(".grid .js-plotly-plot").forEach(p=>observer.observe(p.parentElement));
const el=id=>document.getElementById(id), states=[], number=v=>v==null?'—':Number(v.toPrecision(6));
function explain(i,r){
 const box=el('calc'+i), group=el('s'+i).dataset;
 box.replaceChildren();
 function line(tag,txt){const e=document.createElement(tag);e.textContent=txt;box.append(e)}
 line('strong','Расчёт для '+(r[0].includes('-CEN-')?'CEN-'+r[0].split('-CEN-').pop():r[0]));
 line('p',(r[3]===0?'Энергия не изменилась. ':'Изменение энергии. ')+'ΔG = '+r[2]+' − ('+r[1]+') = '+r[3]+' ккал/моль.');
 if(r[4]!=null)line('p','Отклонение от медианы. Z = ('+r[3]+' − ('+group.median+')) / '+number(+group.scale)+' ≈ '+number(r[4])+'.');
 for(const k of [1,2]){
  const below=data[i].filter(t=>t[k]<r[k]).length;
  const equal=data[i].filter(t=>t[k]===r[k]).length;
  line('p',(k===1?'До замены':'После замены')+'. Конструктов с энергией ниже '+r[k]+' ккал/моль — '+below+'. '+
   (equal===1?'Поэтому ранг равен '+(below+1)+'.':
   'Одинаковая энергия у '+equal+' конструктов. Они делят места '+(below+1)+'–'+(below+equal)+'. Средний ранг = ('+(below+1)+' + '+(below+equal)+') / 2 = '+r[k+4]+'.'));
 }
 line('p','Изменение ранга. ΔR = '+r[6]+' − '+r[5]+' = '+r[7]+'. '+(r[7]===0?'Место сохранилось.':r[3]===0?'Место изменилось из-за изменения энергий других конструктов.':r[7]>0?'Номер места увеличился.':'Номер места уменьшился.'));
 const more=document.createElement('details'), title=document.createElement('summary');
 title.textContent='Полный ID';more.append(title,document.createTextNode(r[0]));box.append(more);
}
function draw(i){
 const s=states[i], body=el('rows'+i), shown=s.rows.slice(s.start,s.start+20);
 body.replaceChildren();
 el('count'+i).textContent=shown.length?(s.start+1)+'–'+(s.start+shown.length)+' из '+s.rows.length:'Нет совпадений';
 el('calc'+i).textContent='';
 if(shown.length) explain(i,shown[0]);
 for(const r of shown){
  const tr=body.insertRow(), b=document.createElement('button');
  b.textContent=r[0].includes('-CEN-')?'CEN-'+r[0].split('-CEN-').pop():r[0];
  b.title=r[0];b.onclick=()=>explain(i,r);tr.insertCell().append(b);
  r.slice(1).forEach(v=>tr.insertCell().textContent=number(v));
 }
}
function selectRows(i,k,v,absolute=false){
 const block=el('all'+i);block.open=true;block.querySelector('input').value='';
 states[i]={rows:data[i].filter(r=>k==null||(absolute?Math.abs(r[k]):r[k])===v),start:0};draw(i);block.scrollIntoView({block:'start'});
}
function searchRows(i,v){states[i]={rows:data[i].filter(r=>r[0].toLowerCase().includes(v.toLowerCase())),start:0};draw(i)}
function turn(i,d){const s=states[i],next=s.start+20*d;if(next>=0&&next<s.rows.length){s.start=next;draw(i)}}
function sortRows(i,k){const s=states[i];s.dir=s.key===k?-s.dir:1;s.key=k;s.start=0;
 s.rows.sort((a,b)=>s.dir*(k===0?a[k].localeCompare(b[k]):a[k]-b[k]));draw(i)}
data.forEach((g,i)=>{el('all'+i).ontoggle=()=>{if(!states[i])searchRows(i,'')}})
"""

TERMS = """Единицы наблюдения
sample individual_id mutation_id|Имя входной последовательности. Один образец может содержать несколько замен. Здесь два FASTA, по одной замене в каждом.
energy energy_type channel|EnergyLeft использует окна 1 и 2, EnergyRight — 3 и 4, Energy — 5 и 6. Общая энергия считается отдельно. Складывать левую и правую нельзя.
snp position positions ref_allele alt_allele alleles variant_count gene|Координата от 1, список позиций, исходная и новая буквы, их соответствие, число вариантов в образце и аннотация региона. Таблица генов неполная. Для нескольких замен нет однозначной привязки эффекта к одной замене.
construct_id center_position arm1_start arm2_start arm3_start arm4_start|ID сопоставленной структуры, центр и начала четырёх плеч. CEN/CON — сокращение ID в таблицах. Полная строка доступна по клику и в CSV.
point_index window1 window2 window3 window4 window5 window6|Порядковый номер точки от нуля и последовательности шести окон ALT. Номер точки не равен позиции или рангу.
min_diff max_diff|Минимальная и максимальная ΔG среди пар одной позиции.
outlier_status upper_outliers lower_outliers|Верхний выброс означает ΔG выше среднего на более чем два стандартных отклонения, нижний — ниже на более чем два. Эта подсветка в PNG и TXT отличается от порога робастного Z.
difference_order generated_at|Порядок вычитания и время генерации. В этой версии все парные разности ALT − REF. Прежние файлы diff и TXT имели обратный знак.
window_pair unique_pairs|Хеш четвёрки последовательностей REF и ALT для канала и число разных хешей. Повтор входа может дать те же энергии. Разные хеши ещё не гарантируют независимость.
level series data_type|Construct pairs — все сопоставленные пары. Sample means — сначала среднее внутри каждого образца, затем по одному наблюдению на образец. Серия — REF, ALT или их разность.
n count n_pairs|Число наблюдений на выбранном уровне. Два образца по 10 000 пар дают 20 000 пар и два средних. Число ненулевых пар для Вилкоксона может быть меньше.
Окна и повторяемость
ref_EnergyLeft alt_EnergyLeft delta_EnergyLeft|Энергии отдельных окон плеч 2 и 3 (II) и их разность ALT − REF.
ref_EnergyRight alt_EnergyRight delta_EnergyRight|Энергии отдельных окон плеч 1 и 4 (DD) и их разность ALT − REF.
ref_energy_ii_only alt_energy_ii_only delta_energy_ii_only|Только II в контексте объединённых строк, с соседними NNN. REF, ALT и разность.
ref_energy_dd_only alt_energy_dd_only delta_energy_dd_only|Только DD в контексте объединённых строк, с соседними NNN. REF, ALT и разность.
unique_changed_inputs unique_changed_zeros unique_changed_mad|Число уникальных наборов последовательностей REF и ALT, у которых вход канала изменился, число нулевых ΔG среди них и MAD по этому набору. Повторы считаются один раз. Перекрытия сохраняются.
distinct_deltas|Число различных значений ΔG во всех строках канала.
Спаривание в объединённом канале
ref_pairs_i alt_pairs_i|Число пар оснований между плечами 2 и 3 в оптимальном объединённом дуплексе REF и ALT.
ref_pairs_d alt_pairs_d|Число пар оснований между плечами 1 и 4. Ноль означает, что эти плечи не спарились в выбранном оптимуме.
ref_duplex alt_duplex|Структуры REF и ALT. Знак & разделяет W1–NNN–W3 и W4–NNN–W2. Скобки обозначают спаренные позиции, точки — свободные. При равной энергии показан один оптимум.
Аннотация и взвешенная разность
consequence coding_genes codon_changes|Класс одиночной замены, гены и изменения кодонов по rCRS. synonymous сохраняет аминокислоту во всех перекрытых рамках, mixed означает разные последствия, outside_CDS — вне белок-кодирующих областей, unclassified — нет применимой аннотации.
channel_input_changed n_changed_inputs|Поменялась ли хотя бы одна из двух строк на входе канала и у скольких конструктов это произошло. Сводка рассчитана по всем n строкам.
pair_mean_abs_energy|Полусумма модулей энергий REF и ALT в ккал/моль. При равной разности больший вес получит пара с большими по модулю энергиями.
weighted_delta abs_weighted_delta|W = ΔG × pair_mean_abs_energy и модуль W в (ккал/моль)². Исследовательский показатель. Отрицательный знак означает снижение энергии, положительный — рост.
Энергия и направление
ref_energy alt_energy|Предсказанная энергия в ккал/моль. Меньшее, более отрицательное значение соответствует более выгодному связыванию в модели. Минимум ALT отвечает на вопрос, какая структура имеет самую низкую конечную энергию.
delta diff differences mean_alt_minus_ref|ΔG = ALT − REF для той же пары. Отрицательная разность означает снижение энергии. differences — массив, mean_alt_minus_ref — его среднее.
abs_delta abs_differences|Модуль изменения игнорирует знак. Переходы −40 → −44 и −44 → −40 оба дают 4.
mean_delta mean_diff mean_difference|Среднее ΔG, каждый конструкт имеет одинаковый вес. Противоположные сдвиги могут компенсироваться.
mean_abs_delta|Среднее модулей ΔG. Характеризует типичный размер воздействия без взаимного погашения знаков.
unique_mean_delta|Сначала усреднить внутри одинакового window_pair, затем между группами. Показывает чувствительность среднего к повторяющимся последовательностям.
n_lower n_equal n_higher|Сколько пар имеют ΔG ниже, равно или выше нуля. Сумма равна n в таблице по конструктам.
effect_sign ref_vs_alt|Знак разности каждой пары (−1, 0, +1) и соотношение средних REF и ALT. По знаку энергии нельзя установить вред или пользу варианта.
Положение и необычность
ref_rank alt_rank|Место по возрастанию энергии среди n конструктов этого образца и канала. Ранг = число строго меньших энергий + (число равных + 1)/2. У двух наблюдений на местах 35 и 36 ранг 35,5.
rank_change abs_rank_change|Ранг ALT минус ранг REF и модуль сдвига. Плюс означает больший номер места. Энергия может остаться постоянной, пока другие конструкты меняют места. Сопоставляй группы близкого размера.
mad|Медиана расстояний до медианы в единицах серии. В robust это MAD для ΔG. Ноль возможен при редких ненулевых эффектах. Не путай с медианой модулей исходных значений.
scale scale_source|Масштаб Z = MAD / 0,67448975. local использует свой MAD. При нуле peer берёт медиану абсолютных отклонений остальных образцов того же канала от их собственных медиан и делит на 0,67448975. Вес зависит от числа пар. undefined означает отсутствие положительного масштаба. Это эвристика, зависящая от состава панели.
robust_z abs_robust_z|Z = (ΔG − медиана ΔG) / масштаб. Модуль измеряет необычность, знак показывает сторону от медианы. При медиане −2 и MAD 0,1 нулевой сдвиг даёт +13,49. У Z нет единиц. Это не вероятность.
n_z_negative n_z_positive|Число Z строго ниже −3,5 и выше +3,5. Порог предложили Iglewicz и Hoaglin для предварительного поиска выбросов. Для DIID его не калибровали. Он используется только в этих двух счётчиках. На ранжирование, Z и отбор по модулю не влияет. Пропуск означает, что Z недоступен.
Экстремумы и совпадения
min max minimum maximum|Крайние значения той серии, к которой относится столбец. В корневом summary.csv это ΔG. В статистике REF и ALT — сами энергии.
k|Округлённая вверх сотая доля числа пар. Для 36 пар k = 1, для 10 000 пар k = 100. Это число наблюдений в хвостовом среднем.
best_ref_energy worst_ref_energy best_alt_energy worst_alt_energy|Минимум (best) и максимум (worst) соответствующей энергии. Названия описывают порядок чисел. Биологическую оценку по ним давать нельзя.
ties|Несколько равных значений. Число конструктов включает все пары с выбранным значением. Для максимума по модулю учитываются оба знака. В расчёте места равенство проверяется по энергии. В старом точечном графике m совпадений равномерно распределялись от −0,325 до +0,325 относительно центра группы. При m = 1 точка оставалась в центре. Смещение не имело физического смысла.
Описательная статистика
mean ref_mean alt_mean|Арифметическое среднее выбранной серии. Зависит от крайних значений и повторов.
median median_delta median_diff median_difference ref_median alt_median|Медиана, середина упорядоченных значений. При чётном n берётся среднее двух центральных. Медиана разностей может отличаться от разности медиан.
std sd std_diff std_difference|Стандартное отклонение, корень из среднего квадрата отклонений от среднего. В сводке делитель n. Единицы те же, что у исходной величины. Это разброс наблюдений.
p05 p25 p50 p75 p95 p99 p99.9 percentiles|Процентили с линейной интерполяцией. P95 — граница, ниже или на которой находится примерно 95% наблюдений. При совпадениях доля может быть выше. P50 — медиана.
iqr|P75 − P25. Ширина центральной половины распределения, устойчива к отдельным выбросам.
skew skewness|Асимметрия. Плюс обычно указывает на протяжённый правый хвост, минус на левый. При постоянном ряде не определена.
excess kurtosis|Эксцесс относительно нормального распределения с ориентиром 0. Высокое значение чувствительно к крайним наблюдениям. При малом n нестабилен.
energies cdf survival|Отсортированные значения, доля значений ≤ x и доля > x. Шаг эмпирической функции равен доле совпадений. В энергетике survival не относится к выживаемости пациентов.
Хвосты и проверки гипотез
threshold threshold_percentile exceedances_count|Граница моделируемого хвоста, её процентиль и число наблюдений строго за ней. lower — ниже P5, upper — выше P95. При равенстве с порогом точка в хвост не входит.
exceedances mean_exceedance|Положительные расстояния за порогом и их среднее. Слева вычитается значение из порога, справа порог из значения.
shape tail_behavior distribution_type tail_direction|Параметр ξ обобщённого распределения Парето (GPD), описание формы и сторона. ξ < 0 соответствует ограниченному хвосту модели, 0 — экспоненциальному, > 0 — тяжёлому. Оценка зависит от выбора порога.
GPD scale|Масштаб превышений σ > 0 в единицах серии. Отдельная величина от масштаба Z. Модель описывает только превышения порога.
error|Причина пропуска оценки. Для GPD в коде выбраны минимумы 50 наблюдений в ряду и 10 строгих превышений. Для постоянных превышений оценка пропускается. Это правила реализации.
AD_p|p-значение критерия Андерсона — Дарлинга для нормальности. Малое значение указывает на расхождение с нормальной моделью. Большое не доказывает нормальность.
Q–Q|Слева направо — теоретические нормальные квантили, по вертикали — упорядоченные наблюдения. Ступени означают повторы. Линия служит ориентиром.
wilcoxon_statistic|Двусторонний критерий Вилкоксона для пар. Берётся меньшая из сумм рангов положительных и отрицательных ненулевых разностей. При симметрии разностей проверяет отсутствие сдвига центра.
paired_Wilcoxon_p wilcoxon_p_value p_value|Вероятность результата не менее экстремального при нулевой гипотезе и выполнении предпосылок. Одна проверка относится ко всей группе пар. Перекрытия окон нарушают независимость. В сводке по образцам проверяются средние.
ranks c_values log_c_values|Служебные ранги модулей ΔG среди всех пар, включая нули. c = max(1 − ранг/n, 10⁻¹⁰), log_c = −log₁₀(c). Это прежняя описательная шкала, не p-значения и не ранги энергий.
fdr_qvalue significant is_significant|q — поправка Бенджамини — Хохберга среди проверенных позиций одного канала. significant — решение по FDR. В индивидуальном JSON is_significant использует исходное p < 0,05. Поправка не устраняет зависимость конструктов.
neg_log10_p neg_log10_q|Минус десятичный логарифм p или q. Чем меньше исходная величина, тем выше точка. Например, q = 0,01 даёт 2. На volcano одна точка на вариант, по X среднее ΔG.
"""

def write_guide(output):
    from .robust import METRICS
    terms = TERMS.splitlines()+["Имена полей CSV"]
    metrics = {**METRICS, "weighted_delta": "взвешенная разность W"}
    for key,label in {**metrics,"ref_energy":"энергия REF","alt_energy":"энергия ALT"}.items():
        if key in metrics:
            for prefix,meaning in (("min","Минимум"),("max","Максимум"),("max_abs","Максимальный модуль")):
                terms.append(f"{prefix}_{key} is_{prefix}_{key}|{meaning} показателя «{label}». Поле is_ отмечает все строки, достигшие экстремума.")
        for prefix,meaning in (("bottom","наименьших"),("top","наибольших"),("top_abs","наибольших по модулю")):
            if key not in metrics and prefix=="top_abs":
                continue
            field = f"{prefix}_1_percent_{key}"
            terms.append(f"{field}_mean {field}|Среднее k {meaning} значений «{label}»{' после взятия модуля' if prefix=='top_abs' else ' с исходным знаком'}. Флаг без _mean отмечает все совпадения на границе. Их может быть больше k.")
    for side in ("ref","alt"):
        for edge,word in (("best","минимальной"),("worst","максимальной")):
            name = edge+"_"+side
            terms.append(f"is_{name} {name}_rank_change {name}_abs_rank_change|Флаг принадлежности к группе с {word} энергией {side.upper()}, средний сдвиг ранга в этой группе и средний модуль сдвига.")
    for side in ("lower","upper"):
        terms.append(" ".join(side+"_"+f for f in ("threshold","exceedances_count","shape","scale","error"))+
                     "|Порог, число превышений, форма, масштаб и причина пропуска GPD для "+("левого" if side=="lower" else "правого")+" хвоста.")
    page = ['<!doctype html><meta charset="utf-8"><title>DIID · Словарь</title>',STYLE,
            '<a href="../index.html">Все отчёты</a> · <a href="robust/index.html">Конструкты</a><h1>Как читать показатели DIID</h1><p>Ищи имя столбца или часть определения. Прочерк и пустая ячейка означают отсутствие оценки. Ноль — рассчитанное значение.</p><input style="width:90%" placeholder="Например, rank_change" oninput="document.querySelectorAll(&quot;#terms tr&quot;).forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(this.value.toLowerCase()))"><table id="terms">']
    for line in terms:
        a,sep,b = line.partition('|')
        page.append(f'<tr><td>{escape(a)}</td><td>{escape(b)}</td></tr>' if sep else f'<tr><th colspan="2">{escape(a)}</th></tr>')
    (output/"guide.html").write_text(''.join(page)+'</table><p>Методика · <a href="https://www.itl.nist.gov/div898/handbook/eda/section3/eda35h.htm">NIST, модифицированный Z</a> · <a href="https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.median_abs_deviation.html">SciPy, нормировка MAD</a></p>',encoding='utf8')
