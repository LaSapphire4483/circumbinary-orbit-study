# 计数修正 / Counting correction

src/score.py 首次运行将含空值的 object 列中的 numpy.bool_ 相加，四个真值的和仍返回布尔真，与 3 比较后误报未通过。旧脚本、日志与判定保留。src/score_checked.py 对四组逐项转整数计数，并用两误差向量直接比较核验。门槛、轨迹、Q1 和 Q4 以及扩展条件未变。

The first score.py summed numpy.bool_ values in a nullable object column. Four true flags summed to boolean True, failing the comparison with 3. Original source, log and decision retained. score_checked.py counts individual integer flags and independently verifies them against the two error arrays. No threshold, trajectory, Q1, Q4 or extension gate changed.
