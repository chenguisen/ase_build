# Ultramicroscopy 投稿材料清单（Revision R1，2026-12-27）

- 目标期刊：Ultramicroscopy（Elsevier）；主编 Prof. Angus I. Kirkland
- 稿件编号：ULTRAM-D-26-00176（Reviewer 1 五条意见）
- 本清单对应修订版文件，历史版本保留在 `paper/` 与 `revision/original/`。

## A. 修订交付文件

| 文件 | 路径 | 状态 |
|---|---|---|
| 修订主稿 PDF | `paper/ULTRAM-R1-manuscript.pdf` | 21 页 |
| 修订主稿 LaTeX | `paper/saed_orthogonalization.tex` | 已更新 |
| 修订补充材料 PDF | `paper/ULTRAM-R1-supplementary.pdf` | 6 页，Table S1–S4、Fig. S1–S2 |
| 修订补充材料 LaTeX | `paper/ULTRAM-R1-supplementary.tex` | 已更新 |
| 修订 cover letter | `paper/ULTRAM-R1-cover_letter.pdf` | 3 页 |
| 修订 highlights | `paper/ULTRAM-R1-highlights.pdf` | 1 页 |
| 修改记录 HTML | `revision_changes.html` | 含 C01–C16、第二轮复核、前后对照、验证清单；本地维护，不进入公开仓库（含审稿意见原文） |
| 分析代码与数据 | `revision/` | RAEO、survey、raw SAED、noise test、CIF、JSON、图 |

## B. 稿件声明核对

| 声明 | 状态 | 说明 |
|---|---|---|
| 标题 | 已更新 | 不再限定 abTEM：Certified orthogonal slabs for multislice simulations: a rotation-aware integer-supercell method |
| 方法库无关性 | 已补强 | §2.5 Proposition 1 + 证明；abTEM 仅为实现与验证平台 |
| 数据与代码可用性 | 已更新 | 指向 `revision/` 及公开仓库；代码以 GPL-3.0-or-later 发布；仓库主分支已包含修订与许可 |
| 开源许可 | 已补充 | 根目录 `LICENSE`（GPL-3.0-or-later，与依赖 abTEM 的 GPL-3.0 兼容）；README、`pyproject.toml` 与正文 Data availability 同步；论文文字与图不在代码许可范围 |
| 利益冲突声明 | 已保留 | 无已知竞争性利益 |
| 基金致谢 | 已保留 | NSFC 12304007；海南 524RC471；湖南 2026JJ90060 |
| CRediT | 已保留 | J. Yan / Y.T. He / G.S. Chen |
| 生成式 AI 声明 | 已保留 | Deepseek 用于代码、排版、语言等；作者负责 |
| 补充材料引用 | 已更新 | 正文引用 Table S4、Fig. S2，补充材料编号一致 |

## C. 投稿系统需人工完成

- [ ] 选择文章类型（Research Paper）
- [ ] 说明此前 Micron 投稿情况（JMIC-D-26-00205）
- [ ] 上传 cover letter、主稿、补充材料、highlights
- [ ] 确认所有作者同意投稿
- [ ] 确认利益冲突政策
- [ ] 确认公开仓库包含修订 commit（或按数据可用性声明调整）

## D. 历史文件说明

- `paper/chinese_abstract.txt` 已按修订版重写。
- `paper/paper_creation_process.md`、`paper/reviewer_candidates.md`、旧 `cover_letter.tex` 历史记录与旧 PDF 仅作过程留档，不作为本次投稿依据。
- 旧版 `supplementary.tex`、旧 `ULTRAM-S-26-00235.pdf`、`manuscript.pdf` 为历史版本，不再作为修订版交付。
