# 上传到GitHub

本文件夹是公开仓库内容，不是完整私有项目备份。没有上传到网络，也没有创建远程仓库。

1. 登录您自己的GitHub账号，点击“+ → New repository”，可命名为 `SQLE-melanoma-reproducibility`。
2. 如果现在希望公开供核查，选择Public；若选择Private，论文中暂不能声称公众可访问。作者已选择暂不授予代码复用许可证，因此不要在创建页面选择MIT等许可证。保留本包RIGHTS_AND_REUSE.md。
3. 在新仓库中选择Add file → Upload files，上传本目录的内容，保留层级。不要只把整个ZIP作为唯一仓库文件。
4. 网页每次最多上传100个文件、单文件25 MiB。所有本包文件均检查为小于25 MiB；文件较多时按文件夹/批次上传。`provenance/upload_batches.csv`提供每批不超过80个文件的路径索引。能使用GitHub Desktop时可直接添加整个文件夹，避免浏览器批次数量问题。
5. 上传后对照FILE_MANIFEST.csv确认文件齐全；从仓库重新下载一份，在新目录执行 `python run.py verify`。SHA256SUMS.txt用于核对本地内容与发布版本。Git工具若转换换行，哈希会变化；不应把这种变化当成科学结果变化，但要重新生成发布清单并记录。建议保留原始文件字节。
6. 正式冻结时建立v1.0.0 Release。公开仓库不会自动生成DOI；如需DOI，可连接Zenodo并归档对应Release。完成并验证真实可访问地址后，才填入论文Data/Code availability。

## 上传前后边界

Frontiers允许投稿前通过仓库或预印本分享研究，并要求底层数据可获得；这不代表所有期刊、机构或第三方数据采用相同规则。公开前仍应落实作者共识、机构共享要求和来源条款。本包未包含Word手稿、伦理批件、项目申请书、签名/联系电话、原始病理PPT或未核实组织图片。公共数据中的TCGA/GSM/细胞/样本标识保留用于科学追溯，不把样本标签认定为独立患者。

## 参考说明（核查于2026-12-02）

- GitHub上传规则：https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository
- GitHub/Zenodo归档：https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content
- Frontiers开放数据及预印本政策：https://www.frontiersin.org/guidelines/policies-and-publication-ethics

这些是官方政策入口；实际投稿时再核查目标期刊的适用版本。
