# P1 第二阶段：第二数据源发现报告

日期：2026-12-04。状态：METADATA_ONLY（仅元数据，未下载任何候选文件）。

## 方法
- 数据源：CELLxGENE curation API `/curation/v1/datasets`，一次拉取全部公开数据集元数据（n=2,302），响应 SHA-256 `573cab0d…448f05f`。
- 硬筛选：H5AD ≤500 MB、细胞数 ≤100,000、供体数 ≥3、细胞类型数 ≥5；排除 tombstone 与非 PUBLIC。
- 命中 409 个候选；按肠道/肝/免疫/IBD 关键词优先排序。结果见 `results/P1_second_source_candidates.json/.csv`。
- 本步骤**不构成数据集下载或分析**，不据此得出任何生物学结论。

## 推荐优先级（用于后续方向翻转与标签映射审计）
1. **`9bfecd44-e6b5-4072-9b64-cb7f0a117f88`**：IBD and HC 10x Single-cell transcriptomics data；183.7 MB、46,700 细胞、18 供体、5 种细胞类型；DOI 10.1038/s41467-023-40156-6。理由：独立 IBD 队列，含 HC 对照，疾病情境与 TAURUS 可比。
2. **`6cf3634d-e911-44ad-bf52-c747a9af3c01`**：colon stromal；189.7 MB、39,433 细胞、34 供体、7 类型；DOI 10.1016/j.immuni.2023-01-002。理由：供体数大、IBD/Crohn 标签；细胞类型是基质，与 ILC 不重叠，只适合细胞类型特异的效应方向比较。
3. **`8e47ed12-c658-4252-b126-381df8d52a3d`**：Paediatric Human Gut；211.6 MB、22,502 细胞、15 供体、31 类型；DOI 10.1016/j.devcel.2020-11-010。理由：类型多，适合标签本体映射；但为儿童发育队列，疾病情境不可比。
4. 同一研究的 CELLxGENE 派生对象（Extended - Myeloid cells，375.9 MB，223 供体，12 类型）可作为"同研究不同区室/注释"的对照，但**不是独立数据源**，不能用于独立队列泛化主张。

## 关键限制
- CELLxGENE 元数据中的 `donor_id` 数量是供体上限，实际可用数需在下载后核验。
- 候选对象的 obs 字段命名不统一；是否含有 Disease/Treatment/细胞类型标签必须下载后确认。
- 下载稳定性未知；TAURUS 大文件此前出现 curl 中断，优先从 183.7 MB 候选开始。

## 产物
- `scripts/p1_find_second_source.py`
- `results/P1_second_source_candidates.json/.csv`
- `results/P1_second_source_stdout.txt`
