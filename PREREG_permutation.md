# P1 供体级精确置换检验预注册（写于任何置换结果之前）

时间：2026-12-04 15:15。冻结后不得更换数据、模块、评分、统计量或检验。

## 数据
- A：TAURUS ILC（Zenodo 14007626），CD 16 供体 vs Healthy 3 供体，10 个固定模块。
- B：CELLxGENE IBD and HC（9bfecd44…），CD 6 vs normal 6、UC 6 vs normal 6，10 个固定模块。
- 模块评分沿用 `PREREG_multimodule.md` 与 `PREREG_second_cohort.md`：A 为源对象 log1p 尺度，B 为 CPM10k + log1p；供体级评分取该供体所有细胞模块评分均值。

## 检验（固定）
- 供体级精确置换检验：穷举所有将供体分配到两组的组合（A：C(19,3)=969；B：C(12,6)=924），统计量为两组供体评分中位数之差。
- 双侧 p = (#|permuted effect| ≥ |observed effect|) / 总组合数，包含观察值本身。
- 对照：供体级 Mann–Whitney U（双侧，α=0.05），与此前结果一致。
- 效应量：Cliff's delta（供体级）。
- 每组供体数 <3 不进入判定；不做细胞级置换。

## 主要终点
1. 精确置换 p 与 Mann–Whitney p 的判定一致率（α=0.05）。
2. 两种检验下的显著性保留率：细胞级 p<0.05 的模块中供体级 p<0.05 的比例。
3. 精确置换 p 的敏感性：与 MWU p 差异最大的模块。

## 限制与禁止
- 小样本供体（A 组 3 例）导致 p 值离散，最小可达 p 有限；不得把 p=0.05 附近差异解释为稳定结论。
- TAURUS 健康供体仅 3 例；B 队列疾病与正常供体各 6 例。
- 不写论文 Results/Conclusions；禁止因结果更换统计量或组合数。
