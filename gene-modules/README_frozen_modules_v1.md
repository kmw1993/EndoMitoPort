# 内皮线粒体模块库 v1.0.0 冻结说明

冻结日期：2026-08-03  
适用物种：Homo sapiens  
主要用途：人类内皮单细胞、单核和供体伪批量转录组的先验模块评分与状态解释。

## 1. 冻结范围

本库完整覆盖计划规定的16类生物学模块。由于ROS生成与清除、以及内皮屏障、促凝和抗凝具有相反方向，16类在评分层展开为19个方向更清楚的模块。这个展开不增加计划外的生物学主张，而是避免把相反过程平均后得到不可解释的分数。

1. 氧化磷酸化与呼吸链能力：`EMMA_OXPHOS_RC_V1`
2. 线粒体TCA循环与丙酮酸输入：`EMMA_TCA_CARBON_V1`
3. 线粒体钙摄取、门控与外排：`EMMA_MITO_CA_HOMEOSTASIS_V1`
4. ROS生成倾向：`EMMA_ROS_GENERATION_V1`
5. ROS清除与硫氧还防御：`EMMA_ROS_DETOX_V1`
6. 谷胱甘肽与CoQ脂质抗氧化防御：`EMMA_GSH_COQ_DEFENSE_V1`
7. 多不饱和脂质过氧化易感性：`EMMA_LIPID_PEROX_SUSCEPTIBILITY_V1`
8. OPA1-MICOS线粒体嵴与膜结构：`EMMA_CRISTAE_MICOS_V1`
9. PHB-OPA1内膜支架与蛋白酶轴：`EMMA_PHB_COMPLEX_AXIS_V1`
10. ATAD3A-TFAM线粒体核样体组织：`EMMA_MTDNA_NUCLEOID_V1`
11. mtDNA复制、转录与损伤处理：`EMMA_MTDNA_MAINTENANCE_V1`
12. 线粒体外膜通透化与孔道应激：`EMMA_MOMP_PERMEABILITY_V1`
13. 线粒体融合、分裂与微管运输：`EMMA_MITO_DYNAMICS_TRANSPORT_V1`
14. 选择性线粒体自噬与损伤识别：`EMMA_MITOPHAGY_QC_V1`
15. 通用自噬体形成与溶酶体降解：`EMMA_AUTOPHAGY_LYSOSOME_V1`
16. mtDNA相关DNA感知与先天免疫激活：`EMMA_INNATE_MTDNA_IMMUNITY_V1`
17. 内皮连接与屏障完整性：`EMMA_ENDOTHELIAL_BARRIER_V1`
18. 内皮炎症活化、白细胞黏附与促凝：`EMMA_ENDOTHELIAL_PROCOAG_ACTIVATION_V1`
19. 内皮抗凝与纤溶保护：`EMMA_ENDOTHELIAL_ANTITHROMBOTIC_V1`

计划第4类对应评分模块4和5；计划第16类对应评分模块17至19。其余计划类各对应一个评分模块。

## 2. 明确分开的概念

- **Mitochondrial structure**：由 `EMMA_CRISTAE_MICOS_V1` 与PHB功能轴描述，关注嵴、内膜支架和OPA1加工。
- **mtDNA nucleoid**：由 `EMMA_MTDNA_NUCLEOID_V1` 描述，关注ATAD3A、TFAM、mtDNA包装和核样体锚定；复制/转录机器另列。
- **Quality control**：由 `EMMA_MITOPHAGY_QC_V1` 描述，关注损伤识别与选择性线粒体清除；通用自噬/溶酶体另列。
- **Innate immunity**：由 `EMMA_INNATE_MTDNA_IMMUNITY_V1` 描述；它不是线粒体结构或核样体模块，且转录激活不能证明mtDNA是触发配体。
- **Endothelial barrier/coagulation**：屏障完整性、促凝活化和保护性抗凝分开评分，避免内皮身份与功能方向混合。

本库**没有构造、命名或隐含任何 mitoxyperiosis gene set**。脂质过氧化易感性只表示相关底物装载、氧化和铁可用性倾向，不能证明特定死亡形式，更不能证明亚细胞接触或局灶膜事件。

## 3. 证据来源与成员筛选

优先级如下：

1. MitoCarta 3.0人类线粒体蛋白及MitoPathways直接注释；
2. Reactome人工整理的人类反应与通路；
3. Gene Ontology直接过程或细胞组分注释；
4. MSigDB Hallmark、C2和C5集合用于交叉核对；
5. 权威原始机制文献用于MICOS/OPA1、PHB、ATAD3A/TFAM、MCU/MICU1、mitophagy、mtDNA免疫、铁死亡和内皮凝血边界。

核心基因控制在9至30个，优先选择标准HGNC符号、机制直接、跨平台较易检测、方向可解释的成员。OXPHOS为避免线粒体转录比例和RNA质量直接驱动，主模块仅保留核编码亚基。

## 4. 文件说明

- `frozen_modules_v1.csv`：每个评分模块一行；包含自然语言名称、机器标识、核心基因、预期方向、来源、证据类型和重要边界。基因与来源用竖线分隔，可直接转换。
- `frozen_module_members_v1.csv`：长表；每个模块-基因一行，便于数据库、R/Python和审计使用。
- `frozen_modules_v1.gmt`：标准GMT，制表符分隔，可直接用于GSEA、GSVA和其他兼容工具。
- `frozen_modules_v1.json`：保留数组结构和完整元数据，避免CSV分隔符歧义。
- `module_sources_v1.csv`：每个模块-来源一行。
- `module_overlap_audit_v1.csv`：所有跨模块重叠基因及其模块映射。
- `freeze_validation_v1.json`：自动验证摘要。
- `build_frozen_modules_v1.py`：可复现生成脚本。

## 5. 评分和解释规则

- 主分析应在每个队列内使用冻结成员，不因疾病差异、相关方向或显著性调整成员。
- 单细胞层先计算覆盖率；建议模块至少检测到30%冻结成员且至少5个基因，低于阈值只报告不可可靠评分，不做补基因。
- 统计推断以供体或供体×内皮亚型伪批量为单位；不得把细胞当独立生物学重复。
- 对方向混合的装置模块，如Ca2+稳态、动力学和通透性，应解释为装置丰度或易感性，不强制标记为“好”或“坏”。
- ROS生成与清除分别评分；可预先定义标准化对比值，但必须同时保留两个原始分量。
- 促凝活化与抗凝保护分别评分；不得把二者和屏障完整性无权重平均成单个“内皮功能”分。
- 内皮屏障模块含内皮身份成分，跨器官和血管床分析必须控制内皮亚型、组织与纯度。
- 高mitophagy或自噬表达既可能反映有效保护，也可能是损伤负荷导致的代偿；转录组不能测量自噬通量。
- 先天免疫模块升高不能证明mtDNA泄漏。需要胞质mtDNA、亚细胞定位、遗传/药理扰动或独立机制证据支撑来源性主张。

## 6. 重叠处理

v1.0.0共19个评分模块、308个成员关系、273个唯一基因，31个基因跨模块重叠。重叠不是自动删除理由，因为部分基因确属多个直接机制，但必须显式审计。

重点重叠如下：

- `OPA1`、`OMA1`、`YME1L1`：嵴结构、PHB功能轴与动力学；
- `VDAC1`：Ca2+稳态、通透性和mitophagy；
- `POLG`、`POLG2`、`TWNK`、`MGME1`、`TOP3A`：核样体与mtDNA维护；
- `ULK1`、`ATG13`、`RB1CC1`、`SQSTM1`：mitophagy与通用自噬；
- `GPX4`、`GSR`、`PRDX3`、`TXN2`、`TXNRD2`：ROS清除与谷胱甘肽/CoQ防御；
- `SDHA`、`SDHB`：TCA与呼吸链复合体II；
- `NDUFV1`、`NDUFS2`、`NDUFS7`、`UQCRFS1`：呼吸链与ROS生成来源；
- `TBK1`：mitophagy受体磷酸化与先天免疫信号。

分析时保留原始冻结模块，同时进行：模块相关矩阵、共享基因删除敏感性、逐模块消融、匹配随机基因集和条件模型。不得为了降低相关性而事后修改主模块。

## 7. 版本治理

v1.0.0用于正式发现后即冻结。任何成员变更必须形成新版本并记录：变更原因、外部证据、受影响模块、旧新差异和是否在任何结果揭盲后提出。揭盲后的修订只能进入次要或验证性分析，不得替换v1主分析。
