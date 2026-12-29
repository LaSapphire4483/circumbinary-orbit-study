# 第十七阶段 · 共同输入 / Stage 17 common inputs

[第十六阶段归档](../../stage-16/README.md) · [交接行](starts.csv) · [微扰行](perturbed.csv) · [每方实验清单](plan.csv)

来源固定为 6823085bdf3bfd39706551ad0fc30fde175c77d6。只用 Y。C128 和 N96 是第 1500 段历史标识。through_edge_solver 指第十六阶段从 1500 续到 1720 或 1800 的程序，C 为 Codex、N 为 Neon，两者均取每段 128,000 步。第三个选择是新续算程序。两方各自执行同一张清单。native_for 只指定谁应核验原生逐位对照。

两个二进制文件均为小端 binary64，偏移按字节计，每行 32 字节。次序为惯性 x、y、pₓ、pᵧ，AU 和 AU/年，动量按单位质量计。starts.bin 有 8 行，对应旧档段界与每段第 256 个右端。perturbed.bin 有 64 行，仅在 1720 改动一项，每行两档共用。长度尺度 0.3，速度尺度 2π/√0.3。未引入任何新积分输出。

Use Stage 16 archive 6823085bdf3bfd39706551ad0fc30fde175c77d6, Y only. C128 and N96 identify the histories at 1500. The source C or N then continued at 128,000 steps per segment to the indicated epoch. Each new solver runs the full table. The native_for column indicates who checks the old trajectory bitwise.

The binary files contain little-endian binary64 rows in inertial x, y, pₓ, pᵧ order with AU and AU/year units and specific momenta. Offsets count bytes. Eight rows in starts.bin match both the original edges and the 256th sample. For the 64 perturbed.bin rows change only one coordinate at 1720, scaling with 0.3 and 2π/√0.3. Both resolutions share the same perturbed starts. No new integrations are included.

从本目录校验。复建扰动使用临时目录。Use this directory for validation and a temporary directory to reconstruct perturbations.

~~~sh
sha256sum -c MANIFEST.sha256
python verify_starts.py ../../stage-16
tmp=$(mktemp -d)
cp starts.bin starts.csv design.py "$tmp/"
(cd "$tmp" && python design.py)
for f in plan.csv perturbed.bin perturbed.csv
do cmp "$f" "$tmp/$f" || exit 1
done
~~~
