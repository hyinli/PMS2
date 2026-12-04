# P1 注释粒度敏感性审计报告

日期：2026-12-04。数据状态：REAL_DATA_ANNOTATION_GRANULARITY。分析记录，不是论文 Results/Conclusions。

## 预注册与设计
- `PREREG_annotation_granularity.md`，写于结果计算前。
- 同一 CELLxGENE IBD 队列，三档粒度：G0 不分层、G2 免疫/非免疫、G5 原始五分型。
- 10 个固定模块；供体级均值 + Mann–Whitney U；以 G0 判定为参照。

## 主要终点
结论一致率 / 方向一致率（相对 G0）：

| 对比 | 分层 | 结论一致率 | 方向一致率 | 供体级显著数（层 / 参照） |
|---|---|---:|---:|---:|
| CD vs HC | immune | 0.70 | 0.80 | 1 / 4 |
| CD vs HC | non_immune | 0.50 | 0.90 | 1 / 4 |
| CD vs HC | T cell | 0.50 | 0.70 | 1 / 4 |
| CD vs HC | colon epithelial | 0.60 | 0.90 | 4 / 4 |
| CD vs HC | myeloid | 0.80 | 0.80 | 2 / 4 |
| CD vs HC | plasma cell | 0.40 | 0.90 | 2 / 4 |
| CD vs HC | stromal | 0.60 | 0.40 | 0 / 4 |
| UC vs HC | immune | 0.50 | 0.40 | 3 / 2 |
| UC vs HC | non_immune | 0.60 | 0.70 | 2 / 2 |
| UC vs HC | T cell | 0.80 | 0.50 | 4 / 2 |
| UC vs HC | colon epithelial | 0.80 | 0.70 | 0 / 2 |
| UC vs HC | myeloid | 0.50 | 0.90 | 5 / 2 |
| UC vs HC | plasma cell | 0.70 | 0.50 | 1 / 2 |
| UC vs HC | stromal | 0.60 | 0.40 | 2 / 2 |

## 判读
1. 仅改变细胞类型粒度（不换数据、基因、检验），CD vs HC 的供体级显著性结论一致率降至 0.40–0.80，UC vs HC 为 0.50–0.80。
2. 方向一致率也并非稳定为 1：stromal 层在两个对比中分别为 0.40，说明同一模块的方向可随所分析的细胞群体改变。
3. 供体级显著模块数变化明显（如 UC vs HC 的 myeloid 层 5 个 vs G0 的 2 个），说明"以何种细胞类型作为分析单位"直接影响结论数量。
4. 这些分层来自同一注释体系，是**粒度敏感性**证据，不是跨研究标签映射冲突的证据；不能回答"两个研究是否用同一名字指同一状态"。

## 产物
- `PREREG_annotation_granularity.md`、`scripts/p1_annotation_granularity.py`
- `results/P1_annotation_granularity_result.json/.csv`、`results/P1_annotation_granularity_stdout.txt`
