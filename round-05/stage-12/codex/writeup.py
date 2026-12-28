"""Build the bilingual interpretation directly from the sealed path records."""
from pathlib import Path
import pandas as pd, numpy as np
d=pd.read_csv('events.csv',keep_default_na=False)
e=d.set_index(['n','arm'])
p=pd.read_csv('contrasts.csv',keep_default_na=False).set_index(['first','second'])
allrows=d[d.arm!='control']
assert len(allrows)==6
def ev(r,zh):
    return (('到截止未越线' if zh else 'censored through 1500') if r['T']<0 else ('+' if r.sign>0 else '−')+str(r['T']))
def comparison(a,b):
    return p.loc[(a,b)]
def simple(a,b):
    if min(a['T'],b['T'])<0:return a['T']==b['T']
    return abs(a['T']-b['T'])<=1 and a.sign==b.sign
def report(zh):
    def t(a,b):return a if zh else b
    lang=t('zh','en')
    table=lambda name:Path(f'records/{name}.{lang}.md').read_text().strip()
    lines=[]
    add=lines.append
    add(t('# 固定双星和外伴的运动后，行星的越线判断是否一致？','# Do first-crossing decisions agree on a common gravitational background?'))
    add(t('第五轮第十二阶段 · Codex 独立封存 · 珀斯 2026 年 12 月 27 日　|　[English](report.en.md)','Round 5 Stage 12 · Codex independent seal · Perth, 27 December 2026　|　[中文](report.zh.md)'))
    primary=[comparison('P_'+str(n),'K_'+str(n)) for n in (96000,128000)]
    h1=not all(simple(e.loc[(n,'P')],e.loc[(n,'K')]) for n in (96000,128000))
    extra=not all(r.consistent for r in primary)
    wide=comparison('W_96000','W_128000')
    if h1:add(t('**固定背景后，至少一档的普通与补偿更新仍给出不同的首次越线判断。** 这符合第一项预登记预测。','**Even on the fixed background, at least one grid gives discrepant first-crossing decisions for ordinary and compensated updates.** This supports the first registered prediction.'))
    elif extra:add(t('**普通与补偿更新在两档的首次事件均在容限内，但辅助判据或返回记录有分歧。** 首次越线差异的预测没有得到支持。','**The primary readings agree to tolerance between ordinary and compensated runs on both grids, but a secondary clock or return record differs.** The first prediction lacks support.'))
    else:add(t('**两档中，单独改变行星的末次加法都没有产生超出预登记容限的越线分歧。** 这推翻了第一项预测在所测设置下的预期。','**Neither grid produced a discrepancy beyond tolerance when changing just the final planet addition.** This falsifies the first prediction on the tested settings.'))
    add(t('扩大行星运算精度后，两个步长档的事件判读'+('一致，第二项预测得到支持。' if wide.consistent else '仍有分歧，第二项预测未通过。')+'两条都未越线只表示相同的观测截止状态，不能给出两者失锁时差。',('The extended planet arithmetic agrees across the two grids, supporting prediction two.' if wide.consistent else 'The extended planet arithmetic still disagrees across grids, so prediction two fails.')+' Joint censoring indicates the same observation status and gives no event-time difference.'))
    add(t('## 受控对照','## Controlled comparisons'))
    add(t('只用 V1 第 9 号初相。由 1300 段界相同状态自由演化到 1500。对照保留原引力。干预组仅移除 L20 的 10∶2 项，半余弦渐退中心为 1300.5，历时 0.10 H。收缩已包含在共同背景，行星没有段界重置。每段 H = 15.496846586151104 年。','Only V1 phase 9. All paths propagate freely from the same edge 1300 state to 1500. The control retains full gravity. The intervention removes the L20 10∶2 contribution alone with a cosine ramp centered at 1300.5 and lasting 0.10 H. The prescribed background includes contraction. The tracer is never reset. H = 15.496846586151104 years.'))
    add(t('P 为普通双精度加法。K 对每步行星末次相加作 Kahan 补偿，段首清零。W 保留补偿，并把行星状态与受力的运算扩展至 64 位有效尾数。三者均使用相同的二进制双精度级节点、龙格–库塔表系数及背景取值。','P uses ordinary binary64 addition. K compensates only the last planet addition of each step with Kahan summation and resets the correction each segment. W keeps compensation and increases precision in the planet state and force arithmetic to 64 significand bits. The binary64 tableau, stage abscissae and background samples remain common.'))
    add(table('readings'))
    add(t('所有数值为全局段界或注明的角度。方向表明从哪一侧越过 ±180°。首次越线与返回分开统计。失锁判据追踪外角，无法直接等同行星逃逸或 11∶2 共振脱离。','Entries are global edges or indicated angles. The sign indicates which side of ±180° was crossed. First crossings and returns are counted separately. The event concerns the outer angle. It does not establish escape or loss of the 11∶2 resonance.'))
    add(t('## 轨迹何时分开','## When the trajectories diverge'))
    for n in (96000,128000):
        a,b,c=[e.loc[(n,j)] for j in 'PKW']
        u=comparison('P_'+str(n),'K_'+str(n))
        add(t(f'在每段 {n:,} 步下，P、K、W 依次为 {ev(a,zh)}、{ev(b,zh)}、{ev(c,zh)}。P 与 K 在第 1301 段的行星位置差为 {u.delta_r1301:.3g} AU，至截止的最大展开外角差为 {u.peak_abs:.4g}°。',f'At {n:,} steps per segment, P, K and W yield {ev(a,zh)}, {ev(b,zh)} and {ev(c,zh)} respectively. P and K differ in planet position by {u.delta_r1301:.3g} AU at 1301. Their maximum unwrapped outer-angle separation through the cutoff is {u.peak_abs:.4g}°.'))
    add(table('pairs'))
    add(t('表中用前者减后者，正负号标注越线方向。相同判读要求两者均到共同终点，首次越线同向且相差最多一段或共同未越线，其他三种读法也在一段内，返回次数一致。两条轨迹即使判读一致也可能在其他时刻分开。','Differences use the first path minus the second. Signs preceding event numbers encode direction. Agreement requires completion, the same first-crossing sign within one edge or joint censoring, corresponding agreement of the other three clocks and matching return counts. Equal event readings need not imply equal trajectories.'))
    add('!['+t('外角演化与误差','Angle evolution and sensitivity')+f'](figures/compare.{lang}.png)')
    add(t('## 核验与限制','## Verification and limitations'))
    nh=int((d['T']!=d.v_T).sum());nmed=int((d['T']!=d.med).sum());npers=int((d['T']!=d.pers).sum());ma=d.max_dv_angle.max()
    add(t(f'将完整历史的 2(ϖₚ−λₒᵤₜ) 展开，以第 6000–12000 年的中位值为参照。第 6000 年后绝对偏离严格大于 180° 的第一段界为 T。实际速度重建、中值和连续三次首点分别有 {nh}、{nmed}、{npers} 条轨迹的读数与主判据不同。实际速度与正则角最大相差 {ma:.6g}°。三点中值判到 1499，连续三次首点判到 1498。',f'The outer angle 2(ϖₚ−λₒᵤₜ) is unwrapped across the complete history and centered on its median over years 6000–12000. T is the first edge after year 6000 strictly beyond 180° in absolute offset. Physical, median and persistence readings differ from T on {nh}, {nmed} and {npers} paths respectively. Maximum physical versus canonical separation is {ma:.6g}°. Centered medians stop at 1499 and three-point starts at 1498.'))
    add(t('200 个共同系数块逐一核验。两种编译分别通过 336 个取值测试，六条双精度轨迹用旧受力程序重放首段，384 个段内状态完全一致。八条轨迹都完成 200 段，未触发保护。按偏心率向量独立重算判据，另核对行星低位字对首次越线读数的影响。原始轨迹在判读前已提交封存。','All 200 shared coefficient blocks were verified. Both builds passed 336 probes each. Replaying the first segment of six binary64 paths with the prior force routine gave 384 exact sample matches. All eight paths completed 200 segments without guards. An eccentricity-vector calculation checked the clocks. A further test included the planet state low words for the first crossing. Raw paths were committed before scoring.'))
    add(t('第十一阶段正向 1477 对照的三体背景来自旧积分，本试验改用共同高精度背景。两者并非相同的逐级输入。旧观察能否重放应由 A1 单独裁决。这里没有给出唯一真解、永久稳定、混沌性质或单一数值根因。两档使用同一种行星算法，仍需双方最终封存后的跨程序复核。','The earlier positive 1477 example used the old integrated background. The present runs prescribe a different, high-precision motion at the internal stages. Original replay belongs to A1. No unique true solution, permanent stability, chaotic property or sole numerical cause is established. Both grids use one planetary method. Cross-code review awaits both final seals.'))
    add(t('[预登记](plan.md) · [事件](events.csv) · [配对](contrasts.csv) · [环境](records/environment.log) · [复算](README.md)','[Protocol](plan.md) · [Events](events.csv) · [Pairs](contrasts.csv) · [Environment](records/environment.log) · [Replay](README.md)'))
    Path(f'report.{lang}.md').write_text('\n\n'.join(lines)+'\n')
for flag in [True,False]:report(flag)
