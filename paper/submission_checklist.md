# Ultramicroscopy 投稿材料清单（Revision R1，2026-12-27）

- 目标期刊：Ultramicroscopy（Elsevier）；主编 Prof. Angus I. Kirkland
- 稿件编号：ULTRAM-D-26-00176（Reviewer 1 五条意见）
- 本清单对应修订版文件，历史版本保留在 `paper/` 与 `revision/original/`。

## A. 修订交付文件

| 文件 | 路径 | 状态 |
|---|---|---|
| 修订主稿 PDF | `paper/ULTRAM-R1-manuscript.pdf` | 22 页 |
| 修订主稿 LaTeX | `paper/saed_orthogonalization.tex` | 已更新 |
| 修订补充材料 PDF | `paper/ULTRAM-R1-supplementary.pdf` | 12 页，Table S1–S5、Fig. S1–S6（含 Appendix A 结构图版） |
| 修订补充材料 LaTeX | `paper/ULTRAM-R1-supplementary.tex` | 已更新 |
| 修订 cover letter | `paper/ULTRAM-R1-cover_letter.pdf` | 3 页 |
| 修订 highlights | `paper/ULTRAM-R1-highlights.pdf` | 1 页 |
| Response to Reviewers | `paper/ULTRAM-R1-response_to_reviewers.pdf` | 7 页，逐条回应 5 点；含审稿意见原文，仅本地/投稿系统，不进入公开仓库 |
| 修改记录 HTML | `revision_changes.html` | 含 C01–C31、第二轮复核、预旋转对照、前后对照、验证清单；本地留档，不进入公开仓库、不作为投稿附件（含审稿意见原文） |
| 分析代码与数据 | `revision/` | RAEO、survey、raw SAED、noise test（含 1.1.0）、pre-rotation control、structural atlas、CIF、JSON、图 |

## B. 稿件声明核对

| 声明 | 状态 | 说明 |
|---|---|---|
| 标题 | 已更新 | 不再限定 abTEM：Certified orthogonal slabs for multislice simulations: a rotation-aware integer-supercell method |
| 方法库无关性 | 已补强 | §2.5 Proposition 1 + 证明；abTEM 仅为实现与验证平台 |
| 数据与代码可用性 | 已更新 | 指向 `revision/` 及公开仓库；代码以 GPL-3.0-or-later 发布；仓库主分支已包含修订与许可 |
| 开源许可 | 已补充 | 根目录 `LICENSE`（GPL-3.0-or-later，与依赖 abTEM 的 GPL-3.0 兼容）；README、`pyproject.toml` 与正文 Data availability 同步；论文文字与图不在代码许可范围 |
| 作者单位 | 已更新 | G.S. Chen：Materials and Structural Analysis, Thermo Fisher Scientific, Shanghai 201203, China；主稿标题页、cover letter、PDF 与修改记录同步 |
| 通讯邮箱 | 已更新 | G.S. Chen：`guisen.chen@thermofisher.com`；主稿标题页 Email addresses、cover letter 与修改记录同步；另一通讯作者 `heyutao@hainanu.edu.cn` 不变 |
| cover letter 作者信息 | 已补充 | J. Yan：School of Intelligent Manufacturing and Mechanical Engineering, Hunan Institute of Technology, Hengyang 421000, Hunan Province, China；`yanjun123@hnit.edu.cn`；与 G.S. Chen、Y.T. He 的信息并列列出 |
| 利益冲突声明 | 已更新 | G.S. Chen 与 Thermo Fisher Scientific 的关联（电子显微镜制造商）已披露；其余作者声明无已知竞争性利益；PR #291 作者身份继续披露 |
| 基金致谢 | 已保留 | NSFC 12304007；海南 524RC471；湖南 2026JJ90060 |
| CRediT | 已保留 | J. Yan / Y.T. He / G.S. Chen |
| 生成式 AI 声明 | 已保留 | DeepSeek 用于代码、排版、语言等；作者负责 |
| 预旋转对照 | 已补充 | §4.1 L355（p.17）+ 补充材料 §8（p.7–8）/Table S5（p.8）；`revision/prerotation_test.py` 与 `revision/data/prerotation_*.json`；38 slab 以 1.0.11 默认失败为选择集；1.1.0 的 16 个 early-exit 已默认 exact，剩余 22 个应变胞可由 RAEO 角度在 N=14 恢复 |
| Zn 应变/原子丢失分类 | 已修正 | 1.0.9/1.0.10：21 全原子应变 + 1 atom-loss（Zn (1,−2,2)，25/30，密度 0.833）；1.0.11–1.1.0：22 全原子应变（最差 0.897）；图 1/表 1/表 S2/S3/表 4 已同步 |
| 1.1.0 行为纠正 | 已修正 | 1.0.11/1.0.12 拒绝 16 个 early-exit；1.1.0 修复该分支，默认返回 Al 49/49 exact、Zn 27/49 exact + 22 strained + 0 refused；survey/summary/Fig.1/Table 1/Table 4/摘要/Highlights/cover/Response 全部同步 |
| 结构图版 | 已补充 | 补充材料 Appendix A、Figures S3–S6：abTEM 1.1.0 Al/Zn 与 RAEO Al/Zn 的 49+49+49+49 个胞；1.1.0 无 refusal（0/98），故无 refused 占位；每个 panel 标注 hkl、原子数、exact/strained |
| 最新 abTEM 对照统一 | 已修正 | 所有直接 abTEM–RAEO 对照改用 abTEM 1.1.0：主稿 Fig. 2/3、Table 2、补充 Fig. S1；噪声测试主对比改为 1.1.0（Fig. S2/Table S4），1.0.10 保留为历史；版本审计（Fig. 1/Table 1/Table 4/Tables S2/S3/S5）明确标为历史 |
| 主稿措辞 | 已清理 | 正文不含 reviewer/referee 等审稿人指称；仅 cover letter 与 Response 保留致编辑/审稿人的必要表述 |
| 版本历史措辞 | 已清理 | 删除关于 fallback “included in v1.0.10 and later / hardened” 的旧声称、incorrect 与 corrected statement 等元话语；§2.3/§3.4 直接客观陈述 v1.0.10 含 GS、v1.0.11 移除、1.1.0 修复 early-exit 但保留 22 个 Zn 应变胞 |
| 图版文件命名 | 已修正 | Fig. S3/S4 的 abTEM 图版文件名由 `atlas_abtem111` 改为 `atlas_abtem1100`，避免被误读为 1.0.11；图内容为 1.1.0，TeX 引用与日志一致 |
| 结果展示一致性 | 已加强 | 结构图统一编码：蓝/青原子表示 Al/Zn，绿色轮廓表示 exact，紫色轮廓+浅紫底表示 strained；主稿 §3.2、Fig. 2/3 与补充 Fig. S1、Appendix A 一致；所有直接对照为 1.1.0 |
| 扩展 RAEO 鲁棒性测试 | 已完成 | 22 个真实晶体 + 3 个 P1 模型，3,147 个 slab/rotation 任务；报告 `revision/RAEO-robustness-report.pdf`（13 页）；发现并修复超胞 patch 覆盖缺陷，原 98-slab 回归无变化；RAEO 拒绝的 153 个 slab 上，abTEM 默认全为 strained，abTEM N≤50 仅 8 exact（均被 RAEO N=30 覆盖）；RAEO N=30 解决 37/41 真实晶体拒绝；非投稿附件 |
| 复现环境 | 已更新 | 主环境 abTEM 1.1.0；1.0.9–1.0.12 仅隔离用于版本审计；`requirements-revision.txt`、README、补充 §6、Response 同步 |
| 补充材料引用 | 已更新 | 正文引用 Table S5、Section 8、Appendix A、Figures S3–S6；Table S4、Fig. S2 保持一致 |
| SAED 重算 | 已完成 | 改用 abTEM 1.1.0 默认设置（exact propagator、commensurate grids/slicing）重跑；3 个 Al {112} 胞全图 L2 ≤0.0017%、掩去中心 5 px ≤0.0218%；60-vs-60 对照 21.34%、radial r=0.99999988；主稿 §2.7/§2.8/§3.3/§4.4/结论、补充材料 §6、摘要、cover letter、highlights 与中文摘要全部同步 |
| Highlights | 已更新 | 以最新 abTEM 1.1.0 的默认结果衡量：修复 16 个 refusal，但仍保留 22 个 Zn 应变胞；SAED 条为 1.1.0 的 ≤0.0017% / ≤0.0218%；5 条 ≤85 字符（54/74/76/66/77） |
| 期刊格式合规 | 已核对 | 摘要 231 词（PDF 文本计数；源文件 227 词；Ultramicroscopy 上限 250）；highlights 5 条（54/74/76/66/77 字符）；参考文献按正文首次引用顺序编号；三位作者信息与邮箱均已列出（两位通讯作者见主稿，J. Yan 见 cover letter）；LaTeX 无 overfull box、无 undefined reference/citation |
| 参考文献元数据 | 已核对 | ASE DOI `10.1088/1361-648X/aa680e`；Ophus 为 Adv. Struct. Chem. Imaging 3 (2017) 13, DOI `10.1186/s40679-017-0046-1`；Madsen 为 Open Research Europe 1 (2021) 24；PR #282 标为 open |

## C. 投稿系统需人工完成

- [ ] 选择文章类型（Research Paper）
- [ ] 说明此前 Micron 投稿情况（JMIC-D-26-00205）
- [ ] 上传 cover letter、主稿、补充材料、highlights（PDF；同时准备可编辑 LaTeX：主稿、补充材料、cover letter、`highlights.tex`）
- [ ] 上传 Response to Reviewers（`paper/ULTRAM-R1-response_to_reviewers.pdf`；本地 HTML 不作提交附件）
- [ ] 确认所有作者同意投稿
- [ ] 确认利益冲突政策
- [ ] 确认公开仓库包含修订 commit（推送前已核对；最终 hash 见收尾记录）

## D. 历史文件说明

- `paper/chinese_abstract.txt` 已按修订版重写。
- `paper/paper_creation_process.md`、`paper/reviewer_candidates.md`、旧 `cover_letter.tex` 历史记录与旧 PDF 仅作过程留档，不作为本次投稿依据。
- 旧版 `supplementary.tex`、旧 `ULTRAM-S-26-00235.pdf`、`manuscript.pdf`、旧中文稿 `saed_orthogonalization_zh.tex/.pdf`、`JMIC-D-26-00205.pdf`、`manuscript_micron.pdf` 等仅作历史留档，不再作为修订版交付。
