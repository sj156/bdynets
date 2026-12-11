from pathlib import Path
import base64
import csv
import hashlib
import html
import json
import math
import shutil
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/eda_crime_gls_pilot_20261211'

def rows(name):
    with (OUT / 'tables' / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def f(row, key):
    return float(row[key])

def table(headers, data):
    return '<div class="scroll"><table><thead><tr>' + ''.join('<th>' + html.escape(str(h)) + '</th>' for h in headers) + '</tr></thead><tbody>' + ''.join('<tr>' + ''.join('<td>' + html.escape(str(v)) + '</td>' for v in r) + '</tr>' for r in data) + '</tbody></table></div>'

def fig(name, caption):
    data = base64.b64encode((OUT / 'figures' / name).read_bytes()).decode('ascii')
    return f'<figure><img alt="{html.escape(caption)}" src="data:image/png;base64,{data}"><figcaption>{caption}</figcaption></figure>'

summary = json.loads((OUT / 'summary.json').read_text(encoding='utf-8-sig'))
scope, annual, region = rows('scope_period_summary'), rows('annual_summary'), rows('region_summary')
lag, design = rows('training_lag_summary'), rows('training_design_rank')
wide = rows('wide_discount_prediction_context')
period_names = {'history': '2010 历史输入', 'train': '2011–2013 训练', 'validation': '2014 验证', 'test': '2015 探索性测试'}

# Independent calculations from the exported long count panel; no fitted GLS output is used here.
long = rows('counts_long')
names = [r['region'] for r in region]
dates = sorted({r['date'] for r in long})
assert len(long) == 864 and len(dates) == 72 and len(names) == 12
lookup = {(r['date'], r['region']): int(r['count']) for r in long}
assert len(lookup) == 864
Y = np.array([[lookup[d, n] for n in names] for d in dates], dtype=float)
tr = np.arange(12, 48)
assert int(Y[tr].sum()) == 317 and int(Y[60:].sum()) == 50
assert np.all(np.isfinite(Y)) and np.all(Y >= 0) and np.all(Y == np.floor(Y))
assert math.isclose(Y[tr].mean(), summary['training_mean'], abs_tol=1e-12)
assert math.isclose(np.mean(Y[tr] == 0), summary['training_zero_fraction'], abs_tol=1e-12)
m = np.arange(13, 49)
Z = np.column_stack([np.ones(36), (m - 30) / 18, np.sin(2 * np.pi * m / 12), np.cos(2 * np.pi * m / 12)])
def residualize(a):
    return a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
response = np.log1p(Y[tr])
res = residualize(response)
lag_errors = []
for r in rows('training_lag_associations'):
    i, j, h = names.index(r['target']), names.index(r['source']), int(r['lag'])
    x = np.log1p(Y[tr - h, j])
    raw = np.corrcoef(response[:, i], x)[0, 1]
    adj = np.corrcoef(res[:, i], residualize(x))[0, 1]
    lag_errors += [abs(raw - f(r, 'pearson_raw')), abs(adj - f(r, 'partial_after_calendar'))]
assert len(lag_errors) == 252 and max(lag_errors) < 1e-10
spatial = rows('contemporaneous_spatial_correlations')
A = np.zeros((12, 12))
spatial_errors = []
for r in spatial:
    i, j = names.index(r['region_i']), names.index(r['region_j'])
    if r['neighbor'].lower() == 'true':
        A[i, j] = A[j, i] = 1
    spatial_errors.append(abs(np.corrcoef(res[:, i], res[:, j])[0, 1] - f(r, 'calendar_adjusted_correlation')))
assert len(spatial) == 66 and A.sum() == 30 and max(spatial_errors) < 1e-10
W = A / A.sum(axis=1, keepdims=True)
def moran(v):
    z = v - v.mean()
    return len(z) / W.sum() * (z @ W @ z) / (z @ z)
moran_errors = []
for k, r in enumerate(rows('training_spatial_Moran')):
    moran_errors += [abs(moran(response[k]) - f(r, 'raw_logcount_Moran')), abs(moran(res[k]) - f(r, 'calendar_adjusted_Moran'))]
assert max(moran_errors) < 1e-10
assert all(int(r['rank']) == int(r['static_design_columns']) for r in design)
assert [int(r['total']) for r in annual] == [133, 131, 106, 80, 68, 50]
source_checks = {}
for p, expected in summary['source_md5'].items():
    actual = hashlib.md5(Path(p).read_bytes()).hexdigest()
    assert actual == expected
    source_checks[p] = actual

parts = ['''<!DOCTYPE html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Chicago burglary：GLS pilot EDA</title><style>
body{font:16px/1.8 "Microsoft YaHei","Noto Sans CJK SC",sans-serif;color:#172b3a;background:#f4f7fa;margin:0}
main{max-width:1120px;margin:auto;padding:38px 28px;background:white}h1{font-size:29px;line-height:1.4}h2{font-size:23px;margin-top:42px;border-bottom:2px solid #d8e5ef;padding-bottom:8px}
p{margin:14px 0}a{color:#006ca8}figure{margin:24px 0}img{max-width:100%;height:auto}figcaption,.muted{font-size:14px;color:#516575}table{border-collapse:collapse;width:100%;font-size:14px;margin:16px 0}th,td{border-bottom:1px solid #dce5eb;padding:9px 11px;text-align:right;white-space:nowrap}th{background:#eef5fa}td:first-child,th:first-child{text-align:left}.scroll{overflow:auto}.callout{background:#eef6fc;padding:18px 22px;border-left:4px solid #0072b2}.note{background:#fff6e5;padding:14px 20px}code{font-family:Consolas,monospace;font-size:13px;overflow-wrap:anywhere}li{margin-bottom:8px}@media print{main{padding:0}body{background:white}figure{break-inside:avoid}}
</style><main><h1>Chicago burglary 数据探索：当前 GLS pilot</h1><p class="muted">2026-12-11 · 12 区域为主，144 / 552 区域作背景参照 · lag {1, 3, 12} · 本次仅分析已有数据与已保存预测，不重新拟合模型</p>
<div class="callout"><strong>主要发现</strong><p>这个 pilot 的主要困难是计数稀疏、水平下降，以及有限训练时间内较弱的滞后关联。12 区域样本比完整数据更稀疏，不能据此判断 GLS 在整个数据集上是否适合。设计矩阵没有显示严重数值共线性；当前预测高估还受到后验预测极端尾部和采样混合不足的影响。</p></div>
<h2>1. 数据、切分与质量</h2><p>原始文件为 PNAR 的 Chicago burglary 月度计数矩阵（72 个月 × 552 区域），另有邻接权重矩阵。当前分析对象是现有 benchmark 中的 12 区域图子集。区域编号为原始列索引，并非已核实的行政区名称。本次没有发现缺失、非有限值、负数、非整数计数或重复 pilot 区域编号；与 benchmark 的训练数据和真实历史输入逐项一致。</p>
<p>2010 年是实际观测历史，给 2011 年起的 lag 12 特征提供输入；不作为训练响应。训练、验证和测试按时间固定切分。所有 lag 和空间相关分析仅使用 2011–2013 的同一组 36 个训练月份。</p>''']
parts.append(table(['区间', '月份数', '区域月单元', '总计数', '均值', '零计数比例', '最大值'], [[period_names[r['period']], r['months'], r['cells'], r['total'], f"{f(r,'mean'):.3f}", f"{f(r,'zero_fraction'):.1%}", r['max']] for r in scope if r['scope'] == 'pilot12']))
parts += ['''<p class="note">2015 年已在先前 benchmark 和本次 EDA 中查看，应称为探索性测试集。如果依据这些结果继续选择模型或先验，不能再将同一段 2015 年结果视为未触碰的最终验证。</p><h2>2. 水平下降与零计数</h2><p>训练均值为 0.734 次/区域月，2014 年为 0.472，2015 年为 0.347；2015 年比训练期低 52.7%。12 个区域中 11 个下降、1 个持平。零计数比例从训练期的 53.7% 增至 2015 年的 72.9%。在这种环境下，维持训练期平均水平的预测容易整体偏高，但这不能单独解释 GLS 的全部误差。</p>''']
parts.append(fig('overview.png', '图 1｜左上：三个数据规模的年度均值；右上：pilot 月总数；左下：训练/验证/测试计数分布；右下：各区域训练零比例与固定均值 Poisson 的 exp(−mean) 对照。虚线是参考线，并非拟合优度检验。'))
parts.append(table(['年份', '角色', '总计数', '均值', '零比例', '最大计数'], [[r['year'], '历史' if r['year']=='2010' else '训练' if r['year'] in ['2011','2012','2013'] else '验证' if r['year']=='2014' else '探索性测试', r['total'], f"{f(r,'mean'):.3f}", f"{f(r,'zero_fraction'):.1%}", r['max']] for r in annual]))
parts += ['''<p>训练期每区域方差/均值比的中位数为 1.19，提示轻度的描述性过度离散；整体零比例与低均值有直接关系。趋势、区域异质性和时间相关也会影响离散程度。不能仅凭“零多”认定需要零膨胀模型；这里未做条件 Poisson 或零膨胀检验。</p><h2>3. pilot 的代表性与图边界</h2><p>12 区域由图遍历规则选取，是相邻区域子图，并非随机区域样本。其训练均值比完整 552 区域均值低约 44.4%。更关键的是，完整数据在 2014–2015 年平均水平几乎持平（0.813 → 0.809），pilot 则继续下降（0.472 → 0.347）；小样本预测困难不能直接推广到整体。</p>''']
parts.append(table(['区域数', '训练均值', '训练零比例', '2014 均值', '2015 均值', '2015 零比例'], [[str(n), *[f"{f(next(r for r in scope if r['scope']==s and r['period']==p), k):.{prec}{typ}}" for p,k,prec,typ in [('train','mean',3,'f'),('train','zero_fraction',1,'%'),('validation','mean',3,'f'),('test','mean',3,'f'),('test','zero_fraction',1,'%')]]] for s,n in [('pilot12',12),('panel144',144),('full552',552)]]))
parts += ['''<p>当前子图有 15 条无向邻接边。6 个区域存在被截断的外部邻居；按邻接端点数计算，子图保留了原完整图中这些区域邻接关系的 68.2%。边界截断可能削弱可观察的邻域信号，但本次没有估计这种影响大小。144 区域同样是现有图子集，不能当成独立随机重复样本。</p><h2>4. 区域差异、趋势与季节性</h2><p>各区域训练均值从 0.222 到 1.472 不等；每区域 36 个月中，仅 6–25 个月出现非零计数。三个训练年的归一化月度曲线差异明显，只有三个年度周期，难以从该 pilot 确定稳定的区域级季节形状。年度 sin/cos 可以作为简约候选，但本次 EDA 不支持进一步增加季节参数。</p>''']
parts.append(fig('trend_and_seasonality.png', '图 2｜月总数热图越深表示越高（用于相对比较）；各区域分期均值；训练方差与均值；三个训练年的归一化季节曲线。'))
parts.append(fig('region_series.png', '图 3｜12 区域完整序列。灰底为 2010 历史，白底为 2011–2013 训练，黄底为 2014 验证，蓝底为 2015 探索性测试。灰线/点为实际计数，蓝线为仅使用当前及过去数据的 6 月移动平均；所有小图使用相同纵轴。'))
parts.append(table(['区域', '训练均值', '2015 均值', '训练非零月份', '静态设计列数', '条件数'], [[r['region'], f"{f(r,'training_mean'):.3f}", f"{f(r,'test_mean'):.3f}", r['training_positive_months'], d['static_design_columns'], f"{f(d,'condition_number'):.2f}"] for r,d in zip(region,design)]))
parts += ['''<h2>5. lag {1, 3, 12} 关联与设计信息</h2><p>对每个允许的自滞后/一阶邻接关系，计算 log(1+count) 的 Pearson 相关，以及移除截距、线性趋势、年度 sin/cos 后的相关。调整采用训练期 OLS 投影，同时残差化响应和 lag 特征；这不是 GLS 拟合残差分析。每个 lag 都有 12 个自关系和 30 个有向邻接关系，各项共用 36 个训练响应月份，历史输入来自真实 2010 年观测。</p>''']
parts.append(table(['lag', '关系', '项数', '原始相关中位数', '调整后相关中位数', '|调整后相关|中位数'], [[r['lag'], '自身' if r['pair_class']=='self' else '一阶邻居', r['terms'], f"{f(r,'median_raw'):.3f}", f"{f(r,'median_adjusted'):.3f}", f"{f(r,'median_abs_adjusted'):.3f}"] for r in lag]))
parts += ['''<p>lag 12 自相关中位数从 0.099 降至约 0.002；邻居各 lag 的调整后相关中位数都接近零。存在个别中等关联，但没有普遍强正向滞后信号。弱的单变量相关并不能排除联合、非线性或区域异质性预测价值，也不能据此直接删除某个 lag。</p><p>各区域静态设计含截距、3 个日历变量及候选关系的三个 lag，共 10–22 列；全部满列秩，条件数约 2.8–8.5，因此没有发现严重数值共线性。当前模型另有动态载荷、共同潜在状态和收缩超参数，复杂度高于该静态矩阵；36 个训练月份中可辨识的局部信号有限。零计数仍然提供似然信息，不能把非零月份数当作样本量或参数个数上限。</p>''']
parts.append(fig('lag_dependence.png', '图 4｜raw 为训练期原始相关，adjusted 为移除趋势及年度 sin/cos 后相关；左下为同一区域不同 lag 特征间相关；右下对照非零月份和静态设计列数，虚线为训练长度 36。'))
parts += ['''<h2>6. 空间相关</h2><p>去除趋势和年度项后，15 个邻接区域对的同期相关中位数为 −0.032，51 个非邻接区域对为 −0.008，没有观察到明显的整体正向邻接相关。两组相关共享区域和月份，不能作为相互独立样本简单做组间检验。</p><p>训练月份的 Moran I 均值为原始 −0.104、调整后 −0.137。12 节点随机重排参照期望为 −1/(12−1)=−0.091；负值本身不表示显著负空间依赖。此处仅画描述统计，未做置换检验或显著性推断。检验假设及图权重影响参见 <a href="https://r-spatial.github.io/spdep/reference/moran.test.html">spdep 官方 Moran 检验说明</a>。</p>''']
parts.append(fig('spatial_structure.png', '图 5｜左上为图结构示意，不代表地理位置，点大小随训练均值变化；右上蓝色为正相关、红色为负相关，× 标记邻接；左下为区域对相关分布；右下虚线为随机重排期望 −1/11。图中的 calendar-adjusted 均来自 OLS 残差化。'))
parts += ['''<h2>7. 已有预测诊断：与原始数据 EDA 分开解释</h2><p>以下仅引用已完成的预测结果，未在本次重新估计。当前 discount 为 0.50–0.99 的 10 点等距网格、均匀先验，lag 仍为 {1,3,12}，χ 每外层迭代更新 5 次。</p>''']
parts.append(table(['当前预测', '2015 实际均值', '预测均值的整体平均', '最大单元预测均值'], [[r['model'], f"{f(r,'observed_mean'):.3f}", f"{f(r,'prediction_mean'):.3f}", f"{f(r,'max_prediction'):.3f}"] for r in wide]))
parts += ['''<p>原始 pilot 六年最大计数为 7，2015 年最大仅为 2；当前 GLS 的最大单元预测均值为 21.326。因此，极端预测来自预测分布本身，而非原始数据中存在相应的大计数。</p><p>已保存的 2014 验证尾部审计发现：115,200 个强度抽样中，有 1 个到达 exp(12)≈162,755 的上限。最极端单元的强度中位数约 0.453，95% 分位约 1.354，但预测均值达到 204.265。这说明极少数尾部抽样可以主导均值。该 204.265 属于 <strong>2014 验证</strong>，与上表 <strong>2015 测试</strong>的 21.326 是不同结果。</p><p>当前 χ 的 R̂≈1.192、bulk ESS≈15.3，尚不能视为混合充分。数据稀疏、非平稳性、后验尾部和采样问题均需分开排查；不能凭 EDA 将误差全部归因于 discount 网格，也不能由此断言某个 lag 必须去掉。</p><h2>8. 对后续分析的建议</h2><ol><li><strong>先解决预测均值尾部和采样混合。</strong>对照强度分位数、链间差异以及均值/中位数在对应损失下的表现，检查日历外推和动态载荷；避免用截断预测值掩盖问题。</li><li><strong>做简约结构的验证期消融。</strong>比较日历基线、静态收缩与完整动态模型；考察跨区域共享/收缩日历效应，而非直接在弱信号样本继续增加 lag。模型选择仍应使用验证期，并明确 2015 已被查看。</li><li><strong>扩大样本以检验可推广性。</strong>采样与尾部诊断可靠后，再用固定的 144 区域及预先指定的多个子图比较；不要依据预测成绩挑选区域。完整数据计数更高，但每区域仍只有 36 个训练月份，区域增多不会自动解决时间维度的识别问题。</li></ol><p>这些是下一步实验假设。本次没有改动 discount、lag、先验或模型配置，也没有启动新一轮拟合。</p><h2>9. 可复现文件与核验</h2><p>所有图均内嵌在此 HTML 中，可离线打开。统计表、计算代码和原始文件校验信息保存在同一目录。独立 Python 核验从导出的 864 条计数重新计算训练总量、全部 126 项 lag 相关、66 对同期相关和 36 个月 Moran I，与 R 输出一致（误差 &lt;10⁻¹⁰）。原始文件 MD5 与运行时记录一致。</p>''']
links = [(p.relative_to(OUT).as_posix(), p.name) for p in sorted((OUT / 'tables').glob('*.csv'))]
links += [('summary.json', '主要统计 JSON'), ('audit.json', '独立核验 JSON'), ('code/eda_crime_gls_pilot.R', 'R 数据分析代码'), ('code/build_crime_eda_report.py', '报告与独立核验代码'), ('manifest_sha256.json', '输出 SHA256 清单')]
parts.append('<ul>' + ''.join(f'<li><a href="{href}">{html.escape(label)}</a></li>' for href,label in links) + '</ul>')
parts.append('<p class="muted">数据源文件：<code>results/pnar_crime_pilot_20261211/data/crime.rda</code> 与 <code>crime_W.rda</code>；pilot 输入：<code>results/gls_pilot_benchmarks_20261211/input.rds</code>；144 区域索引：<code>results/pnar_crime_lag3_long_20261211/prepared_input.rds</code>。各规模均使用相同 2011–2013 训练期统计。</p></main></html>')
report = '\n'.join(parts)
assert report.count('src="data:image/png;base64,') == 5
(OUT / 'eda_report.html').write_text(report, encoding='utf-8')
audit = {'status':'PASS', 'count_cells':len(long), 'training_total':int(Y[tr].sum()), 'test_total':int(Y[60:].sum()), 'lag_terms_checked':126, 'spatial_pairs_checked':66, 'Moran_months_checked':36, 'max_lag_correlation_error':max(lag_errors), 'max_spatial_correlation_error':max(spatial_errors), 'max_Moran_error':max(moran_errors), 'source_md5_verified':source_checks, 'report_embedded_figures':5, 'missing_negative_noninteger_counts':0}
(OUT / 'audit.json').write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding='utf-8')
for p in [ROOT / 'scripts/eda_crime_gls_pilot.R', Path(__file__)]:
    shutil.copy2(p, OUT / 'code' / p.name)
manifest = {p.relative_to(OUT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.rglob('*')) if p.is_file() and p.name != 'manifest_sha256.json'}
(OUT / 'manifest_sha256.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
print(json.dumps(audit, ensure_ascii=False, indent=2))
print('Report:', OUT / 'eda_report.html')
