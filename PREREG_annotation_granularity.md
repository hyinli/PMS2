# P1 注释粒度敏感性审计预注册（写于任何本项结果之前）

时间：2026-12-04 11:27。冻结后不得更换数据、模块、粒度定义、分组、评分或检验。

## 数据
- CELLxGENE IBD and HC（9bfecd44-e6b5-4072-9b64-cb7f0a117f88），46,700 细胞，18 供体；raw counts → CPM10k + log1p。
- 对比：Crohn disease vs normal（主要）、ulcerative colitis vs normal（次要），各 6 供体。

## 固定注释粒度（三档，均由同一对象的 `cell_type` 定义）
1. **G0_不分型**：全部细胞。
2. **G2_免疫二分**：immune = {T cell of anorectum, myeloid cell, plasma cell}；non_immune = {colon epithelial cell, stromal cell of lamina propria of colon}。
3. **G5_原始五分型**：保留原始 5 个 `cell_type` 标签。

## 固定分析
- 10 个模块沿用 `PREREG_multimodule.md`。
- 每组：细胞级 Mann–Whitney U（对照）+ 供体级汇总均值后 Mann–Whitney U（主分析），双侧 α=0.05；每组供体数 ≥3 方可判定。
- 模块评分、归一化与统计实现与 `PREREG_second_cohort.md` 完全一致。

## 主要终点
1. **结论一致率**：对每个模块，以 G0 的供体级显著性判定为参照，计算 G2/G5 各层与 G0 判定一致的比例（分子为同判断模块数，分母为 10）。
2. **方向一致率**：G0 供体级效应符号与 G2/G5 各层符号一致的比例。
3. 报告各层的显著性保留率（细胞级显著中供体级保留比例）作为次要终点。

## 预先固定的限制
- 三档粒度来自同一注释体系的分层/合并，**不是独立研究间的注释冲突**；不能当作跨数据集标签映射证据。
- 分层后某些组可能供体不足；按停止规则只报告描述统计，不进入主要终点分母。
- 不写论文 Results/Conclusions，不外推疾病机制。

## 禁止
- 禁止因结果调整 immune 组成、粒度档数、模块或检验。
