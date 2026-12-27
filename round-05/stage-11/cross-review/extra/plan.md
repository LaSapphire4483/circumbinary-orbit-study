# Post-exchange checks / 双方解封后的核验
Neon's results had already been seen. These tests are exploratory and outside the independent seals.
Use the unchanged Codex fixed DOP853 flow for m=0.5025625 and 0.502625, both at N=96000 and 128000, plus two contested early timing points 0.497, 0.498 at 128000. Compare to the published Stage 10 0.497 at 96000. Use the same state history and endpoint. No tuning.
At m=0.50, w=0.10, vary only the last vector addition in each DOP853 step using Kahan compensation for the massive bodies, the tracer or all four. Reset compensation at each segment boundary. Test N=96000 and 128000 against the archived regular updates. This is a sensitivity check, no algorithm here is a reference solution. Keep all outcomes.
已看过对方结果。事后复算两个相邻时刻和两个较早的争议点。对宽度 0.10 的案例仅改变每步末次状态相加的舍入处理，分别对有质量天体、行星、全系统使用补偿加法。任何分支都不充当真解。
