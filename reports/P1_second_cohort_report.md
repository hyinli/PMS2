# P1 独立队列供体级审计报告

日期：2026-12-04。数据状态：REAL_DATA_SECOND_COHORT。分析记录，不是论文 Results/Conclusions。

## 预注册与数据
- `PREREG_second_cohort.md`，写于结果计算前；10 个模块固定。
- CELLxGENE IBD and HC：46,700 细胞，18 供体（CD 6、UC 6、normal 6），raw counts → CPM10k + log1p。
- 供体级主要评分改为每供体细胞评分均值（预注册固定；中位数为敏感性）。

## 实现修正
- 首次运行误用供体内配对逻辑；该队列供体与疾病完全绑定，导致 60/60 模块被判 NOT_EVALUABLE。
- 预注册规定的主分析本就是组间 Mann–Whitney（供体先汇总），已修正为组间比较后重跑；未改动终点、模块、归一化或分组。

## 主要结果（显著性保留率）
| 分析 | 细胞级显著 | 供体级保留 | 保留率 | BH 后保留率 |
|---|---:|---:|---:|---:|
| 全细胞 CD vs HC（主要） | 10/10 | 4 | **0.400** | 0.400 |
| 全细胞 UC vs HC | 8/10 | 2 | **0.250** | 0.000 |
| T cell CD vs HC | 10/10 | 4 | 0.400 | 0.400 |
| T cell UC vs HC | 8/10 | 2 | 0.250 | 0.000 |
| myeloid CD vs HC | 10/10 | 4 | 0.400 | 0.400 |
| myeloid UC vs HC | 8/10 | 2 | 0.250 | 0.000 |

## 判读
1. 独立队列再次显示以细胞为独立单位会显著增加"显著"结论数量；CD vs HC 中 60% 的细胞级显著模块未在供体级保留。
2. UC vs HC 更严格：BH 校正后无一模块在两级均显著。
3. 三个细胞类型分层的供体级结论完全相同，提示该队列中供体间差异主导模块排序；分层未改变主要终点。
4. 供体数每组仅 6 例；保留率是比例估计，置信区间宽，不可与 TAURUS ILC 的 0.714 直接作统计比较（细胞组成、组织与平台均不同）。

## 产物
- `PREREG_second_cohort.md`、`scripts/p1_second_cohort_audit.py`
- `results/P1_second_cohort_result.json/.csv`、`results/P1_second_cohort_stdout.txt`
