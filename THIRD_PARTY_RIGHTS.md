# 仓库权属与许可核查

本候选按作者选择为清单内的权属清晰原创代码准备 MIT 授权，范围以 LICENSING_SCOPE.md 和 MIT_LICENSED_FILES.csv 为准。公开访问本身不会赋予任意再许可权限。原公开固定提交为 `bcbc2d2e318e43cfb1bc290154504a23adf60c19`。本目录的更新为本地提案。

| 选择 | 使用及分发 | 义务和边界 | 作者需要决定的事项 |
| --- | --- | --- | --- |
| MIT | 允许使用、修改、商业利用与再分发 | 保留版权及许可证文字，附免责条款 | 是否明确授予原创代码的广泛复用权限 |
| Apache 2.0 | 允许使用、修改和分发，明确涵盖贡献者相关专利授权 | 保留许可证、相关 NOTICE 和修改声明，含专利诉讼终止条款 | 是否采用更完整的专利与通知条款 |
| 现有查阅条件 | 保持公开核查，另行复用权利依现有授权、平台条款及适用法律确定 | 对编辑和读者说明限制，避免称为开放源代码许可 | 是否满足期刊要求，由作者向编辑确认 |

MIT 或 Apache 2.0 只能由权利人授权应用到原创代码。公共数据、第三方软件、字库与基因集的许可仍按各自来源处理。 [MIT 原文](https://choosealicense.com/licenses/mit/) · [Apache 官方许可](https://www.apache.org/licenses/LICENSE-2.0)

## 数据和第三方资源

TCGA/cBioPortal、GEO 和 Liu 来源的版本、文件路径、哈希及来源见 recovered_input_manifest.csv。可公开的分析结果和汇总数据继续提供来源说明。临床表即使使用公开去标识编号，也须逐字段审查，不在这一轮将全量临床原表加入拟发布目录。来源声明并不构成可任意再分发所有第三方文件的证明。

MSigDB 2025.1.Hs 本次使用 Hallmark 和 Reactome 子集。官方许可说明将 2022.1 之后版本置于 CC BY 4.0，并列有特定来源子集例外。若作者决定分发所用 GMT，需保留准确版本、来源及归属说明，并检查相应子集条款。本地复现工作区已保存原始字节，本轮发布提案保留外部获取指引与哈希。 [MSigDB 官方许可](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)

MCP-counter、xCell、EPIC 及 R/Python 依赖按第三方许可证处理。下载缓存和本机安装库仅用于本地验证。Arial 字体文件不列入发布材料。患者病理原图、实验记录、伦理签名和可识别资料不属于本次仓库提案内容。

Scientific Reports 要求说明关键代码的访问方式和限制，编辑可索取支持结果的代码。Nature Portfolio 鼓励使用开放代码许可及固定归档。维持查阅许可的接受性需要投稿时确认。 [期刊政策](https://www.nature.com/srep/journal-policies/editorial-policies) · [Nature Portfolio 报告标准](https://www.nature.com/nature-portfolio/editorial-policies/reporting-standards)

## Release 与归档

建议先由作者批准本地文件差异和许可方案，再建立真实新提交并记录 SHA，随后对该提交创建 v1.0.0。Zenodo 可作为独立归档选择，需另行确认元数据、许可证、公开范围和最终文件。当前没有生成或预填 DOI。归档时应保存完整运行报告及未解决差异，以免把部分重算标记为完整复现。
