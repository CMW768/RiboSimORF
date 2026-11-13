# RiboSimORF: 数据来源与构建追溯 / Data Provenance

> 状态 / Status: **内部测试资料；第三方数据再分发许可尚未核实（2026-10-10）**。本文档记录项目服务器中的可核查输入、构建脚本及 SHA256；**不是**软件或参考数据库的许可文件，也不能作为公开分发授权。

## 1. 数据库版本和组成

- 使用物种与参考组装：*Homo sapiens*，GRCh38；注释：GENCODE release 35（官方页面标记 GRCh38.p13）。
- 统一候选库：`reference/human/human_orf_catalog.tsv.gz`，**54,856** 条ORF。
- 经典ORF：`canonical_orf_catalog.tsv.gz`，**47,592** 条；以GENCODE v35注释转录本的完整CDS（含终止密码子）为基础进行校验与去重。它们不是每个基因只保留一个MANE Select转录本。
- 非经典ORF：`noncanonical_orf_catalog.tsv.gz`，**7,264** 条；来源归于Mudge等2022年的共识Ribo-seq ORF数据，按照本项目流程进行坐标、剪接序列与翻译验证。
- 数据库中标注的 `riboseq_evidence` 来源于参考数据，**不等于**RiboSimORF模拟输出中的 `active/inactive` 真值标签；后者由软件依据模拟方案生成。

## 2. 外部原始来源

### 2.1 GENCODE v35 / GRCh38

- 官方版本页面：https://www.gencodegenes.org/human/release_35.html
- 服务器本地原始输入：
  - `reference/human/gencode.v35.annotation.gtf.gz`
  - `reference/human/gencode.v35.transcripts.fa.gz`
- 另有参考基因组 `reference/human/GRCh38.primary_assembly.genome.fa.gz` 用于相关参考检验；不应未经验证地表述为以下两个catalog构建脚本的必需输入。
- 实际初次下载URL、日期、发布镜像与来源文件SHA256的官方对应关系：**尚未通过下载记录独立核实**。GENCODE网站提供相应类型的数据，但仅凭文件名及本地摘要不能证明与官方发布文件逐字节相同。

### 2.2 Mudge 等的非经典ORF来源

- Mudge JM, Ruiz-Orera J, Prensner JR, et al. **Standardized annotation of translated open reading frames.** *Nature Biotechnology*. 2022;40:994–999. DOI: https://doi.org/10.1038/s41587-022-01369-0
- 论文原始补充表格（Supplementary Tables 1–11）官方链接：https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-022-01369-0/MediaObjects/41587_2022_1369_MOESM2_ESM.xlsx
- 项目本地输入：`reference/human/非经典ORF_原始.xlsx`。
- 服务器脚本 `src/build_noncanonical_catalog.py` 将该文件标记为Mudge等（2022）来源，数据读入函数为 `validate_orf_reference.py` 中的 `parse_book`，并使用 `.audit/noncanonical_reference_check/all_orfs_check.tsv.gz` 的先期审核状态。
- **待核实：**将本地工作簿与官方补充表格直接比较工作表、记录和SHA256；目前不能声称两者逐字节相同。

## 3. 项目构建链条

```text
reference/human/非经典ORF_原始.xlsx
GENCODE v35 GTF + transcripts FASTA
       | 
       +--> src/validate_orf_reference.py
       |     --> .audit/noncanonical_reference_check/all_orfs_check.tsv.gz
       +--> src/build_noncanonical_catalog.py
       |     --> noncanonical_orf_catalog.tsv.gz (7,264)
       +--> src/build_canonical_catalog.py
             --> canonical_orf_catalog.tsv.gz (47,592)
                      |
           src/09_merge_human_catalog_fixed.py
                      |
             human_orf_catalog.tsv.gz (54,856)
```

依据当前脚本文件的头部说明：候选ORF的基因组外显子块为**1-based闭区间**，核苷酸序列为转录本方向 **5′→3′ 剪接后序列**。经典ORF筛选的是完整的标准ATG-to-STOP编码区。合并脚本逐行检查ORF坐标、序列与参考版本。关于其他QC规则，以所存版本的源代码为准。

## 4. SHA256校验值（来自服务器实际执行记录）

这些是**本地文件指纹**，可以检验内部副本是否发生变化；未经与官方原始下载文件比较，不构成官方来源同一性的独立证明。

| 文件（相对 `ORF1009/`） | SHA256 |
|---|---|
| `reference/human/非经典ORF_原始.xlsx` | `202ced85a01ccaf66cf8f6c6058c89974b46222dd853850987bc1db49ed24da8` |
| `reference/human/gencode.v35.annotation.gtf.gz` | `4f5e3bf7e9873cf73525d0b6d1ca222da84a6a5d54973065f4c206e8b8ad1583` |
| `reference/human/gencode.v35.transcripts.fa.gz` | `4b73fe682c181bbcaefc2350dfd77bc03072823e8b43db9dae71eac318488f85` |
| `reference/human/canonical_orf_catalog.tsv.gz` | `48039c1b58787714adb11b7a20e0fe23414a40c8b1ab203dd2474fc59c04de27` |
| `reference/human/noncanonical_orf_catalog.tsv.gz` | `c10977862753c374d6fe039db7fc60540e6e6eb64ef197248584f79dddf14716` |
| `reference/human/human_orf_catalog.tsv.gz` | `96f8ef8848efbb112a34d59f75b85e4c800363fa25bdea6dcd00538c5781a89f` |

## 5. 可重复性与软件发行关系

- 旧版项目保留构建及审计脚本；当前可安装的RiboSimORF Wheel内嵌生成后的统一候选库，并**不等于**已经包含从官方原始数据重建该候选库所需的全部脚本、审计中间文件和下载记录。
- `v0.1.0rc1` 的10,000条ORF回归结果与先前已验证的模拟输出逐字节一致；该项说明模拟流程的回归一致性，**不替代**对来源数据真实性及许可状态的确认。
- 可安装Wheel包含派生序列数据库，发布者需分别确认：代码版权/开源许可证、原始参考注释使用条款、论文补充数据的再分发条件以及适当署名。

## 6. 再分发许可与待办清单

- EMBL-EBI使用条款：https://www.ebi.ac.uk/about/terms-of-use/ — EMBL-EBI原则上不额外限制其托管数据的使用及再分发，但原始数据所有者权利和第三方权益仍适用。**此条款不等于对本Wheel中所有派生数据的统一许可。**
- Mudge论文的Supplementary Tables权利、再分发条件及其适用于处理后的ORF序列的范围：**待核实**。
- 本地Excel与官网补充表对照（包括SHA256和工作表/内容差异）：**待完成**。
- GENCODE本地文件与实际下载源和正式版本文件的对应关系：**待完成**。
- 软件实际贡献者、作者署名、所属单位、代码版权和拟选开源许可证：**待团队确认**。
- 缺失的审核中间文件或构建脚本正式归档与校验：**待完成**。

**公开发布状态：HOLD**。在上述授权事项确认前，不公开上传包含数据库的Wheel到PyPI、GitHub Releases或Zenodo。可先在获得授权的范围内继续内部测试；若确认无法再分发，则应另行开发、测试“用户自行取得参考数据”的安装方式。
