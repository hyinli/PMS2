# P1 标签映射祖先层的数据源澄清（写于任何祖先层结果之前）

时间：2026-12-04 14:14。本澄清只改变祖先关系的获取途径，不改变预注册的标签集合、匹配规则、主要终点或禁止事项。

## 触发原因
- `PREREG_label_mapping.md` 规定：只有在本地或线上可稳定获得 CL OBO 时才执行祖先层匹配，否则标记不可评估，且不得用字符串近似替代。
- 实际尝试：purl.obolibrary.org HEAD/GET 超时；GitHub release asset 经代理返回 502；本地缓存文件仅 10,141,696 字节且不完整，不能作为本体依据。

## 澄清
- 祖先关系改由 **EBI Ontology Lookup Service（OLS4）** 的 Cell Ontology 接口获取：`https://www.ebi.ac.uk/ols4/api/ontologies/cl`，其 CL 本体载入时间为 2026-12-03。
- 对 12 个 CL ID 分别查询 `/terms/{双重编码 IRI}/ancestors`，取返回 `iri` 集合作为祖先集合。
- 这不改变 CL 本体来源，也不是字符串近似；若接口返回失败，则该 ID 的祖先集合记为空并在结果中标注失败数。
- 精确 ID 匹配、Jaccard、命名歧义等已产生的终点不重算、不修改。

## 不修改
- 两项研究、标签字段、精确匹配规则、主要终点与限制均不变。
