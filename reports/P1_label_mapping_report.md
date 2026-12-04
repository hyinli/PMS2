# P1 跨研究细胞类型标签映射审计报告

日期：2026-12-04。数据状态：REAL_DATA_LABEL_MAPPING。分析记录，不是论文 Results/Conclusions。

## 预注册与数据
- `PREREG_label_mapping.md`，写于结果计算前；只读 obs 元数据，不用表达矩阵。
- 研究 A：IBD and HC 10x（5 种细胞类型）；研究 B：colon stromal（7 种细胞类型，DOI 10.1016/j.immuni.2023.01.002）。
- 下载经 16 段并行校验，B 文件 189,675,480 字节，与服务器 Content-Length 一致。

## 结果
| 指标 | 值 |
|---|---|
| A / B 标签数 | 5 / 7 |
| A / B 唯一 CL ID 数 | 5 / 7 |
| 精确 CL ID 交集 | 0 |
| Jaccard | **0.000** |
| A→B / B→A 覆盖率 | 0.000 / 0.000 |
| 同名不同 ID（命名歧义） | 0 |
| 不同名同 ID（同义合并） | 0 |
| 祖先层匹配（本地 OBO，OLS4 复核） | A→B 3/5=**0.600**；B→A 0/7=**0.000**；共享祖先 15 个（OLS 14 个，差 1 为自身项） |

祖先层已用两条独立路径完成并交叉验证：

1. **本地 OBO 文件（最终采用）**：purl 源不可稳定获取，改由 GitHub raw 镜像 `obophenotype/cell-ontology/master/cl.obo` 经 16 段 Range 下载，逐段校验通过。文件 19,846,560 字节、21,069 个 term、SHA-256 `f6c5911182da822693ac55e5cc3ca240301ac93e9a0b2494e87909705c852941`。脚本 `scripts/fetch_cl_obo.py`。
2. **EBI OLS4 接口（交叉验证）**：按 `PREREG_label_mapping_clarification.md`（写于祖先层结果之前）查询同一 Cell Ontology（载入 2026-12-03），12/12 CL ID 成功。

两条路径的 A→B 覆盖（0.600）与 B→A 覆盖（0）完全一致。按同一"共享祖先"定义比较：OBO 15 个、OLS 14 个；差异为 OBO 闭包含查询词自身、OLS 祖先接口不含自身，逐 ID 祖先集合 Jaccard 为 0.857–0.937，且每个 OBO 集合恰好多 1 项。交叉验证结果见 `results/P1_obo_vs_ols_result.json`。

## 判读
1. 两项研究的标签集合没有共享 CL ID。但 A 以免疫细胞/上皮/基质为主，B 全部为基质相关类型（endothelial、fibroblast、glial、lymphocyte、myofibroblast、pericyte、stromal），组成差异本身即可产生零交集。
2. 没有发现"同名不同 ID"或"不同名同 ID"，说明在这个有限标签集合内，命名歧义不是主要问题；但这不等于跨研究语义一致。
3. 祖先层呈明显非对称：A 中 3 个标签可通过祖先关系命中 B 的标签，反向为 0；共享祖先仅 2 个。这与"A 含较宽泛免疫/基质标签、B 以具体基质亚型为主"的粒度差异一致，不能解释为某一研究的注释错误。
4. 该结果是元数据层审计，不能回答"相同 CL ID 是否代表相同细胞状态"，也不能把零 Jaccard 归因于某一研究注释错误。

## 产物
- `PREREG_label_mapping.md`、`PREREG_label_mapping_clarification.md`
- `scripts/p1_label_mapping.py`、`scripts/p1_label_mapping_ancestors.py`、`scripts/fetch_cl_obo.py`、`scripts/p1_obo_vs_ols.py`
- `results/P1_label_mapping_result.json/.csv`、`results/P1_label_mapping_stdout.txt`、`results/P1_label_mapping_ancestors_stdout.txt`、`results/P1_obo_vs_ols_result.json/.txt`
- `data/raw/CellOntology/cl.obo`（完整文件，SHA-256 见上）
- `data/raw/CELLxGENE_colon_stromal/colon_stromal.h5ad`
