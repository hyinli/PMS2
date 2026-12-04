# P1 阶段一报告（真实数据试点）

日期：2026-12-04。状态：CONDITIONAL PASS。未生成论文 Results/Conclusions。

## 真实数据获取与校验
- Zenodo 14007626（CC BY 4.0，修正版）下载：`paired_sample_list.csv`、`ilc_final.h5ad`、`UMAP_combined_objects.txt.gz`。
- MD5 与 Zenodo API 记录完全一致：3300a538…、df390b48…、6b45dba5…。
- SHA-256：paired_sample_list.csv=2f40e364…1582f4；ilc_final.h5ad=5ae8febf…491e34；UMAP_combined_objects.txt.gz=74b896ca…f9425。

## 元数据核验
- `ilc_final.h5ad`：3,680 细胞 × 33,075 基因；obs 含 `Patient`(41)、`sample_id`(216)、`Disease`、`Treatment`、`Remission_status`、`major/minor` 等字段。
- 配对样本表 110 行，字段为 `sample_id` 与 `Category`（制表符分隔）。
- `myeloid_final.h5ad` 下载 397 MB 时在第 9 MB 处被服务器提前结束（curl error 18）；已重命名为 `.partial`，禁止进入分析。

## 预注册试点结果（PREREG_real_pilot.md）
- 干扰素模块 10 基因全部可用；CD 患者 pre 700 细胞、post 507 细胞；配对患者 15 例（≥3，达标）。
- 细胞级 Mann–Whitney p=0.0367；供体级配对 Wilcoxon p=0.0215；显著性保留 = 是。
- 患者内 post−pre 模块评分差：mean=−0.120，median=−0.107。

## 解释与边界
- 该试点**不支持**“本模块在本区室必然出现显著性膨胀”；不可外推为总体结论。
- 仅 1 个基因集、1 个细胞区室、1 个疾病；不能检验 H1/H3。
- 未下载完整髓系对象；标签映射主要终点仍未启动。

## 下一步
1. 用 CELLxGENE API 或小体积 GEO 对象获取第二套带供体与细胞类型标签的数据，进入标签映射一致性检验。
2. 扩展多个预设模块，计算“细胞级显著但供体级不显著”的比例。
3. 髓系对象仅在带宽允许时续传，不作为当前阻塞项。
