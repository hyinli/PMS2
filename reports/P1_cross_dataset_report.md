# P1 跨数据集方向翻转审计报告

日期：2026-12-04。数据状态：REAL_DATA_CROSS_DATASET。本文是分析结果记录，不是论文 Results/Conclusions。

## 预注册与数据
- `PREREG_cross_dataset.md`，写于结果计算前；10 个模块沿用 `PREREG_multimodule.md`。
- A：TAURUS ILC（CD 16 / Healthy 3 供体，log1p）。B：CELLxGENE IBD（Crohn 6 / normal 6 供体，raw counts → CPM10k + log1p）。
- 供体级中位数差（疾病 − 正常）符号用于方向判定；Mann–Whitney U 双侧。

## 主要终点
- 方向翻转率 = 4/10 = **0.400**（预注册定义，未做事后剔除）。
- 两套数据均显著（p<0.05）的模块：**0/10**；均显著且同向：0/10。

## 关键限定（必须随主要终点一起报告）
1. 4 个"翻转"全部由 B 侧效应精确为 0 触发（Cytotoxicity、ILC2、ILC3_Th17、Tissue_residency），并非两个方向相反的显著效应。
2. 敏感性描述（不改主要终点）：仅 3 个模块在两套数据中效应均非零（IFN_I、AntigenPresentation、ILC1_Th1），其中翻转 **0/3**。
3. 因此 0.400 不能解释为"40% 的跨队列结论方向错误"；它主要反映零效应与低功效。
4. 仅 A 中 IFN_I（p=0.017）和 Tissue_residency（p=0.015）供体级显著，B 中均不显著；A 的 Healthy 仅 3 例供体。

## 标签映射审计
- A 的 `bucket/major/minor` 均为单一 ILC 标签，无亚型注释；B 有 5 种细胞类型（T cell、myeloid cell、plasma cell、colon epithelial cell、stromal cell）。
- 严格可映射的细胞类型对 = 0；**标签映射一致性不可评估**。这是数据注释粒度的限制，不是方法失败。

## 判读边界
- A 为纯化 ILC，B 为混合细胞；本比较是粗粒度跨组成审计，不能作为同细胞类型复现。
- 平台、组织构成、年龄、处理流程均不同；方向差异不能归因于生物学。
- 未写论文 Results/Conclusions，未提出机制解释。

## 产物
- `PREREG_cross_dataset.md`、`scripts/p1_cross_dataset_flip.py`
- `results/P1_cross_dataset_result.json/.csv`、`results/P1_cross_dataset_stdout.txt`
- 第二数据源清单：`reports/P1_second_source_report.md`、`results/P1_second_source_candidates.json/.csv`
