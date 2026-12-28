"""Private paired tables, effect paths and language-matched reports."""
from pathlib import Path
import pandas as pd,numpy as np
E=pd.read_csv('events.csv',float_precision='round_trip',keep_default_na=False,dtype={'back':str,'crossings':str}).set_index('id')
P=pd.read_csv('pairs.csv',float_precision='round_trip',keep_default_na=False).set_index(['left','right'])
V=pd.read_csv('restarts.csv',keep_default_na=False)
C=pd.read_csv('contrasts.csv',float_precision='round_trip')
def k(seed,addition,n=128000):return f'{seed}_{addition}_{n}'
def event(s,add,n=128000):return E.loc[k(s,add,n)]
def pair(a,b,n=128000):return P.loc[a+'_'+str(n),b+'_'+str(n)]
def hit(r):
    return ('+' if r.sign==1 else '−')+str(int(r['T'])) if r['T']>=0 else '>'+str(int(r.stop))
def words(zh,en):return zh if lang=='zh' else en
def index(v):return str(int(v)) if int(v)>=0 else '—'
def status(t):
    if t is None:return words('证据不足','undetermined')
    return words('支持','supported') if t else words('未获支持','unsupported')
def line(txt=''):report.append(txt)
def table(cols,rows):
    line();line('| '+' | '.join(cols)+' |');line('|'+'---|'*len(cols))
    for r in rows:line('| '+' | '.join(map(str,r))+' |')
    line()
seeds=['CP','CK','NP','NK']
ns=[96000,128000]
replay=bool(V[['edge_bits','dense_bits','telemetry_bits']].to_numpy(dtype=bool).all() and (V.stop==1500).all())
full=bool((E.stop==1500).all() and not E.guard.any() and not E.timeout.any())
def changed(x,y):
    return None if x['T']<0 or y['T']<0 else x['T']!=y['T']
cp=event('CP','P');np0=event('NP','P');ck=event('CK','K');cpk=event('CP','K');ckp=event('CK','P')
h1=changed(cp,np0);h2=changed(cp,cpk)
kg=E[E['add']=='K']
h3=bool(((kg.sign==-1)&(abs(kg['T']-1423)<=1)&(kg.returns==0)&(kg.v_returns==0)).all()) if full else None
def phrase(a,b):
    if a is None or b is None:return words('有删失，无法据此固定首次越线差。','Censoring limits conclusions about first-edge differences.')
    z={(False,False):('两种单独改动都保留了这个首次段界。其他交接状态及两因素联动仍需单列。','Both individual changes preserve this first edge. Other handoffs and joint effects require separate checks.'),
       (True,False):('在这两个对照中，换入 NP 改变了首次段界，保留 CP 只换加法则没有改变。','In these two contrasts, substituting NP changed the first edge. Changing only the addition on CP preserved it.'),
       (False,True):('在这两个对照中，保留 CP 只换加法改变了首次段界，普通加法下改用 NP 则没有改变。','In these two contrasts, changing the addition alone on CP changed the first edge. Substituting NP with plain updates preserved it.'),
       (True,True):('在这两个对照中，换入 NP 或只改变后续加法都能各自改变首次段界。','In these contrasts, substituting NP and changing the subsequent update can each shift the first edge.')}
    return words(*z[bool(a),bool(b)])
for lang in ('zh','en'):
    report=[]
    line(words('# 交换第 1301 段行星状态后，越线读数随什么改变？','# What moves the first crossing after the edge 1301 handoff?'))
    line()
    line(words('第五轮第十三阶段 · Codex 独立封存 · 珀斯 2026 年 12 月 28 日　|　[English](report.en.md)','Round 05 Stage 13 · Codex independent seal · Perth, 28 December 2026　|　[中文](report.zh.md)'))
    line()
    line(words(f'**每段 128,000 步时，沿用 CP 起点和普通加法得到 {hit(cp)}。只换到 NP 起点得到 {hit(np0)}。保留 CP 而把后续加法改为补偿得到 {hit(cpk)}。** ',f'**At 128,000 steps per segment, CP with plain updates gives {hit(cp)}. Substituting NP alone gives {hit(np0)}. Keeping CP and switching to compensation gives {hit(cpk)}.** ')+phrase(h1,h2))
    line()
    line(words('所有新轨迹都由同一套 Codex DOP853 计算。C 与 N 仅指交接前产生状态的旧程序，来自上一阶段封存。完整跨程序比较留待双方最终封存。','All new paths here use Codex DOP853. C and N identify only the program that produced the incoming state in the previous archive. The full cross-code comparison awaits both final seals.'))
    if not replay:
        line();line(words('**自重启核验未完全通过。限制归因，详见逐位核验表。**','**Native restart checks were incomplete or inexact. Attribution is limited. See the bitwise table.**'))
    line()
    line(words('## 1　交接之后的四种起点','## 1　Four inputs at each resolution'))
    line()
    line(words('每个起点同时交换 x、y、px、py。CP 和 CK 分别来自我方普通和补偿轨迹，NP 与 NK 分别来自 Neon 第十二阶段显式 RK8 的普通和补偿轨迹。箭头后为接手后的加法。P 指普通，K 指每步末次加法用 Kahan 补偿，补偿量每段清零。','Each handoff transfers x, y, px, py together. CP and CK are the old plain and compensated Codex paths. NP and NK are the old plain and compensated Neon explicit RK8 paths. After the arrow, P indicates plain updates and K indicates Kahan compensation of the final addition, reset each segment.'))
    table([words('每段步数','Steps/H'),words('起点','Seed'),'→ P','→ K',words('1423 外角 P / K','Offsets at 1423, P / K'),words('返回 P / K','Returns P / K')],[[n,s,hit(a),hit(b),f'{a.a1423:+.3f}° / {b.a1423:+.3f}°',f"{a.back or '—'} / {b.back or '—'}"] for n in ns for s in seeds for a,b in [(event(s,'P',n),event(s,'K',n))]])
    line(words('正负号表示首次越线方向，右删失用大于号。第十二阶段原生路径在 128k 的 CP → P 为负向 1424，CK → K 为负向 1423。把两次改变拆开时，中间两条路径尤其重要。','Signs show the crossing side. A greater-than sign denotes right censoring. The native 128k paths in Stage 12 had CP → P at negative 1424 and CK → K at negative 1423. The two intermediate paths separate the two changes.'))
    line()
    line('!['+words('同一续算器的交接对照','Handoffs with one continuing solver')+'](figures/compare.'+lang+'.png)')
    line()
    line(words('## 2　检验预测和两种改变的先后顺序','## 2　Predictions and the order of the two changes'))
    line()
    for en,zh,flag in [('P1 · CP vs NP at fixed plain 128k changes the exact first index','P1 · 128k 普通续算只换 CP 与 NP 会改变首次段界',h1),('P2 · CP at 128k with plain vs compensated continuation changes the exact first index','P2 · 128k 固定 CP 只换后续加法会改变首次段界',h2),('P3 · Every K continuation crosses negatively within one edge of 1423 with no returns through 1500','P3 · 两档所有 K 续算在 1423 前后一段内负向越线且至 1500 无返回',h3)]:
        line('- '+words(zh,en)+'　**'+status(flag)+'**')
    line()
    line(words(f'固定 128k，按两条路线从 {hit(cp)} 走到 {hit(ck)}。先改后续加法经过 CP → K 的 {hit(cpk)}，先改输入经过 CK → P 的 {hit(ckp)}。下表中起点从第一行名改到第二行名，加法从 P 改到 K，时间均取改变后减改变前。',f'At 128k the endpoints are {hit(cp)} and {hit(ck)}. Changing the continuing update first goes via CP → K at {hit(cpk)}. Substituting the input first goes via CK → P at {hit(ckp)}. Table entries are later-setting minus prior-setting first indices. Change the row from the first named seed to the second or the update from P to K.'))
    table([words('起点变化','Seed change'),words('P 下换起点','Swap under P'),words('K 下换起点','Swap under K'),words('起点一改加法','Change at first'),words('起点二改加法','Change at second'),words('交互项','Interaction')],[[r.seed0+' → '+r.seed1]+[f'{float(getattr(r,w)):+.0f}' if r.complete_matching else '—' for w in ['seed_P','seed_K','update_u','update_w','interaction']] for r in C[(C.n==128000)&(C.variable=='T')].itertuples()])
    line(words('交互项为两行加法效应之差。它检验两个因素在这一对起点、这一档步长和这个离散判据下是否可加。即便为零，也不能推出连续角度误差没有交互。起点差包含位置和动量的联合变化。','The interaction is the difference between the two update effects. It tests additivity for a selected pair of inputs, one grid and a discrete readout. A zero cannot establish additivity of the continuous angular differences. Changing the input jointly changes position and momentum.'))
    line()
    primary=pair('CP_P','NP_P');same=pair('CP_P','CP_K')
    altpath=pair('CP_K','CK_K')
    line(words(f'在 128k 普通加法下，从 CP 换到 NP 时，第 1301 段初始位置相差 {primary.dr1301:.3g} AU，动量相差 {primary.dp1301:.3g} AU/年。第 1423 段的外角读数为 {cp.a1423:+.4f}° 与 {np0.a1423:+.4f}°。如果固定 CP，换成补偿续算后的读数是 {cpk.a1423:+.4f}°。这里比较的是同一判据在同一时刻的连续数值，可以分辨整段计时所掩盖的差别。',f'At 128k with plain continuation, the CP and NP positions at 1301 differ by {primary.dr1301:.3g} AU and their momenta by {primary.dp1301:.3g} AU/yr. At 1423 the two offsets are {cp.a1423:+.4f}° and {np0.a1423:+.4f}°. Retaining CP and switching to compensation gives {cpk.a1423:+.4f}°. The offsets expose differences hidden by the discrete index.'))
    line()
    line(words(f'对 128k 的 CP 和 CK，沿用同一种后续加法时，可直接考查小于 2 × 10⁻¹¹ AU 的这对旧位置差。在普通加法下两次判读为 {hit(cp)}、{hit(ckp)}，在补偿加法下为 {hit(cpk)}、{hit(ck)}。',f'The 128k CP and CK positions are less than 2 × 10⁻¹¹ AU apart. Holding the subsequent rule fixed gives {hit(cp)} and {hit(ckp)} under plain addition and {hit(cpk)} and {hit(ck)} under compensation. ')+ (words('这一对输入在固定后续加法下仍出现了段界差异，足以反驳仅凭位置间距保证同段的说法。','A difference survives at fixed subsequent arithmetic. This refutes an exact-index guarantee based on positional closeness alone.') if changed(cp,ckp) or changed(cpk,ck) else words('这两个固定加法的对照没有给出更强的同段保证，也没有证明这样的保证适用于其他状态。','These fixed-update comparisons cannot establish an exact-index guarantee for other states.')) +words('本实验没有测量相对真解的绝对误差。',' No absolute error against a true trajectory was measured.'))
    line()
    line(words('## 3　首次越线和轨迹分离','## 3　Crossing time and trajectory separation'))
    table([words('步数','Steps'),words('对照','Pair'),'Δr 1301 (AU)','Δp 1301 (AU/yr)','>1°','>10°','>90°',words('最大角差','Peak gap')],[[n,a+' / '+b,f'{r.dr1301:.3g}',f'{r.dp1301:.3g}',index(r.over1),index(r.over10),index(r.over90),f'{r.peak:.2f}°'] for n in ns for a,b in [('CP_P','NP_P'),('CP_K','NP_K'),('CP_P','CP_K'),('NP_P','NP_K'),('CP_P','CK_P'),('CP_K','CK_K')] for r in [pair(a,b,n)]])
    line(words('下划线后的字母为续算加法。角差取连续展开后再相减的绝对值，保留累计绕转，仅在共同有效段界查找首次严格越线。破折号代表该时限内未见。图中浅色带为 1422–1425，画图下限为 10⁻¹³ 度，表格保留零。','The suffix after the underscore specifies the subsequent update. Differences preserve accumulated turns. Thresholds are strict on the common edge domain. Dashes mean no exceedance by the cutoff. Shading marks edges 1422–1425. The plot floor is 10⁻¹³ degrees. Tables retain exact zeros.'))
    line()
    line('!['+words('角差放大','Angle separation')+'](figures/growth.'+lang+'.png)')
    line()
    line(words('## 4　核验与边界','## 4　Verification and scope'))
    line()
    num=int((V.edge_bits & V.dense_bits & V.telemetry_bits & (V.stop==1500)).sum())
    agree=int(((E['T']==E.med)&(E['T']==E.pers)&(E['T']==E.v_T)&(E.sign==E.v_sign)&(E.back==E.v_back)).sum())
    line(words(f'原生重启逐位通过 {num}/4。每条完整路径对比 200 个交接至终点的状态、12,736 个段内采样及每段步数和保护记录。{sum(E.stop==1500)}/16 条完成，{sum(E.guard>0)} 条触发保护，{sum(E.timeout)} 条超时。四种读法对首次段界、方向和返回检查通过 {agree}/16。最大独立角度残差 {E.max_alternate_gap.max():.3g}°。',f'Native restarts passed bitwise checks in {num}/4 cases. Each complete replay covers 200 edge states including the handoff, 12,736 interior samples and per-segment telemetry. {sum(E.stop==1500)}/16 finished, with {sum(E.guard>0)} guards and {sum(E.timeout)} timeouts. Event-clock, sign and return comparisons agreed in {agree}/16 cases. Largest alternate angle discrepancy {E.max_alternate_gap.max():.3g}°.'))
    line()
    line(words('只研究 V1 第 9 号初相。双星和外伴为同一指定星历，已包含收缩。共同节点测试及 200 个系数块经校验。第 1301 段起保持 10∶2 项完全移除，每段 H = 15.496846586151104 年，共 199 段。行星所受作用随时间改变，不能用行星开普勒能量恒定作为验收要求。','Only V1 phase 9 is studied. The common ephemeris already includes contraction. The common sampler tests and 200 coefficient hashes were checked. The 10∶2 term stays fully removed for 199 segments from 1301, each H = 15.496846586151104 yr. The imposed time-dependent force does not conserve the planet’s Kepler energy.'))
    line()
    line(words('沿共同历史展开两倍近日点方向与外伴平经度之差，以 6000 至 12000 年的中位值为基准。6000 年后首次严格超出 ±180° 为越线，返回另记。中值与连续三次首点分别预留一段和两段。实际速度另行重建。一个段界的差异只描述采样结果，不能精确测出连续时间差。外角读数不能证明逃逸或 11∶2 共振解除。位置间距不提供相对真解的误差界。两档起点也不同。','Unwrap twice the difference between the planet’s periapsis longitude and the companion’s mean longitude over the full history. Use the median from years 6000 to 12000. Take the first strict exit from ±180° after year 6000. Record returns separately. Reserve one and two edges for centered median and persistence onset. Reconstruct physical velocity separately. One sampled edge of difference cannot measure an exact continuous-time lag. Outer-angle crossings cannot establish escape or release from 11∶2. Pair distance supplies no absolute error bound. Inputs differ across grids.'))
    line()
    line(words('[预登记](plan.md) · [自重启](restarts.csv) · [事件](events.csv) · [段界细表](selected-edges.csv) · [配对](pairs.csv) · [交互项](contrasts.csv) · [复算](README.md)','[Protocol](plan.md) · [Native restarts](restarts.csv) · [Events](events.csv) · [Selected edges](selected-edges.csv) · [Pairs](pairs.csv) · [Interactions](contrasts.csv) · [Reproduction](README.md)'))
    Path('report.'+lang+'.md').write_text('\n'.join(report)+'\n')
