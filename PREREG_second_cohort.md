# P1 独立队列供体级审计预注册（写于任何本队列显著性结果之前）

时间：2026-12-04 11:09。冻结后不得更换数据、模块、归一化、分组、评分或检验。

## 数据
- CELLxGENE dataset `9bfecd44-e6b5-4072-9b64-cb7f0a117f88`（IBD and HC 10x），46,700 细胞，18 供体：Crohn disease 6、ulcerative colitis 6、normal 6。
- X 为 raw counts；按细胞总 counts 归一化至 10,000 后 log1p（与 `PREREG_cross_dataset.md` 一致）。
- 可用 obs：`donor_id`、`disease`、`cell_type`、`assay`、`tissue`。

## 固定分析
- 模块：沿用 `PREREG_multimodule.md` 的 10 个功能模块。
- 主要对比：Crohn disease vs normal；次要对比：ulcerative colitis vs normal。
- 供体级主要评分：每供体所有细胞模块评分的**均值**；中位数作为预先定义的敏感性分析（不用于主要终点）。理由：该队列为稀疏 counts，供体级中位数常为 0，无法形成有效秩次。
- 细胞级对照：Mann–Whitney U 双侧；供体级主分析：Mann–Whitney U 双侧，每组供体数 ≥3。
- 多重比较：10 模块 BH 校正为次要终点；主要终点使用未校正 α=0.05。

## 主要终点
1. 各对比的显著性保留率 = 细胞级 p<0.05 的模块中供体级 p<0.05 的比例。
2. 全部模块中供体级显著比例。
3. BH 校正后保留率（次要）。

## 分层（次要，预先固定）
- 仅在免疫细胞类型内重复主要终点：T cell of anorectum、myeloid cell。
- 分层结果不得替代全细胞主分析；细胞类型间不可直接比较效应大小。

## 禁止
- 不因结果更换归一化、模块、评分统计量或分组。
- 不把本队列结果外推为疾病机制；不写论文 Results/Conclusions。
