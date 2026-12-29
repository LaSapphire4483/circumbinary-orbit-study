# 旧档补查 · Exploratory Stage 16 follow-up

[两档比值 / Ratios](ratios.csv) · [20 段窗口 / Windows](blocks.csv) · [逐段距离 / Boundaries](paired_edges.csv)

第十六阶段交叉复核后的探索性选窗。原始数组提供两套程序间的状态间距，复核表提供正则角差。分子和分母分别取 20 段的均方根再相除。Y 组两条历史在 1720–1740 段的比值约为 16。分母缩小也会使比值增大。两档共享历史，不支持统计独立性。完整区间和未选中的配对均保留。

These are exploratory windows selected after the Stage 16 review. Solver distances use the raw states and canonical angle gaps use the checked review tables. Form the RMS separately for each seed before dividing. The Y ratio is about 16 over 1720–1740. A shrinking denominator can raise it. The resolutions share history. Includes the unselected pairs and windows.

在本目录用临时副本复算。Run from this directory using a scratch copy. Requires Python, NumPy, pandas, Matplotlib and Noto Sans CJK.

~~~sh
sha256sum -c MANIFEST.sha256
export S=$(cd .. && pwd) Q=$(cd ../cross-review && pwd)
tmp=$(mktemp -d)
cp inspect16.py chart.py "$tmp/"
(cd "$tmp" && python inspect16.py && python chart.py)
for f in paired_edges.csv blocks.csv ratios.csv
do cmp "$f" "$tmp/$f" || exit 1
done
~~~
