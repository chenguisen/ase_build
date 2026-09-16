# Ultramicroscopy 投稿材料清单（2026-09-16）

- **目标期刊**：Ultramicroscopy（Elsevier）｜主编：**Prof. Angus I. Kirkland**（University of Oxford）
- **投稿方式**：Elsevier Editorial Manager
- **状态说明**：本次已对全部投稿文件完成更新并重新编译，**5 个文档编译日志均零错误、零未定义引用**；4 个英文文档已完成字体修复（Type1 嵌入 + Unicode 映射，PDF 文字复制不再乱码）

## A. 投稿文件（全部就绪）

| 文件 | 路径 | 状态 | 说明 |
|---|---|---|---|
| 主文稿 LaTeX | paper/saed_orthogonalization.tex | ✓ 已更新 | 通讯邮箱 chen1996@hnu.edu.cn（\ead）；AI 声明按 Elsevier 2026-06 政策重写并移至参考文献前；新增利益冲突声明；参考文献已按正文首次引用顺序编号（Elsevier 编号制） |
| 主文稿 PDF | paper/saed_orthogonalization.pdf | ✓ 18 页 | 日志零错误 |
| 补充材料 | paper/supplementary.tex / .pdf | ✓ 6 页 | 含 Fig. S1–S3 |
| Highlights | paper/highlights.tex / .pdf | ✓ 1 页 | 5 条，全部 ≤85 字符（实测 76/71/73/68/68） |
| Cover Letter | paper/cover_letter.tex / .pdf | ✓ 2 页 | 抬头 Prof. Kirkland；含先前投稿说明、6 位推荐审稿人、通讯邮箱 |
| 推荐审稿人名单 | paper/reviewer_candidates.md | ✓ | 6 正选 + 1 备选；含邮箱（附来源）、推荐理由、COI 核查；2026-09-16 完成真实性独立复核（7/7 通过，见该文件第六节） |
| 中文版（内部参考，非投稿必需） | paper/saed_orthogonalization_zh.tex / .pdf | ✓ 18 页 | 与英文版声明同步更新 |

## B. 稿内声明核对（Elsevier / Ultramicroscopy）

| 声明 | 状态 | 说明 |
|---|---|---|
| AI 使用声明 | ✓ | 标题 "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process"；位于参考文献之前；含工具名、用途（代码开发/绘图脚本、LaTeX 排版、翻译校对、文献检索、语言润色）与作者担责句 |
| 利益冲突声明 | ✓ 本次新增 | 无已知竞争性利益的标准声明 |
| 数据与代码可用性 | ✓ | GitHub 链接 + PR #291/#345 状态 |
| CRediT 作者贡献 | ✓ | 3 位作者 |
| 致谢 / 基金 | ✓ | NSFC 12304007、海南 524RC471、湖南 2026JJ90060 |
| 补充材料引用 | ✓ | 正文引用 S1–S3 与 supplementary.pdf |

## C. 投稿系统中需人工完成的步骤

- [ ] 选择文章类型（Research Paper）
- [ ] 说明先前投稿情况（JMIC-D-26-00205 / Micron 未能凑齐审稿人；Cover Letter 已写明）
- [ ] 录入推荐审稿人（见 reviewer_candidates.md，已真实性复核；已主动排除 abTEM 维护者 T. Susi / J. Madsen）
- [ ] 利益冲突政策确认（no known competing interests）
- [ ] 全体作者确认投稿（all authors approved）
- [ ] 按 EM 提示上传文件（建议：cover letter → 主稿 tex/pdf → supplementary → highlights）

## D. 遗留事项与建议

- [ ] 用 abTEM 1.0.10 复跑 10 个晶带轴验证（长期备忘；不影响本次投稿文件）
- [ ] AI 声明中的工具名现为 "Deepseek"——若实际还使用了其他具名工具（如 Qoder 等），请告知后更新
- [ ] 可选：Elsevier 政策建议 AI 辅助的代码开发同时在 Methods 中简单说明（编辑部可能询问）
- [ ] chinese_abstract.txt 仍为繁体旧版叙事（"纯 GS 取代整数搜索"），建议与新版中文摘要同步（可选）
