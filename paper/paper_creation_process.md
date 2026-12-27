# 论文创作过程记录（历史文件）

> 说明：本文件记录 2026-09-16 前后的早期创作过程，标题、方法（hybrid GS）和图表均已被 Revision R1 取代。当前版本请以 `paper/ULTRAM-R1-manuscript.pdf` 和 `revision_changes.html` 为准。

## 论文信息

- **标题**: A hybrid integer-search and Gram–Schmidt orthogonalization strategy for abTEM slab construction in SAED simulation
- **目标期刊**: Micron (Elsevier)
- **最终交付物**: LaTeX 论文 + 6 张主图 + 2 张附加材料图 + 可复现脚本 + supplementary PDF

---

## 逐阶段过程

### Stage 2.5: 完整性验证

**输入**: 原始论文 LaTeX + 数据 + 图表

**发现的问题**:
- 参考文献 [2] Madsen & Susi DOI 指向不相关的 HR-EBSD 论文 → 已修正为 Open Research Europe
- 参考文献 [7] Loffler et al. 无法验证 → 已删除（孤引用）
- 中英文摘要叙事不一致 → 统一聚焦 early-exit bug

**用户关键决策**: 确认修正方案。

---

### Stage 3: 论文改写 + 图表重构

用户要求基于 `abtem_nonorthogonal_analysis.html` 重写论文，并彻底改善排版质量。

**关键迭代**:

| 轮次 | 用户反馈 | 修改内容 |
|------|---------|---------|
| 1 | "排版混乱，相当丑陋" | 完全重写 LaTeX：booktabs 表格、lstlistings 代码块 |
| 2 | "表1右侧是啥" | 简化阈值表从 7 列到 3 列 |
| 3 | "每个表格右侧都有多出来的文字" | 删除所有表底 `\footnotesize` 注释 |
| 4 | "Figure 1 都是表格和代码，完全不用做成图" | 移除 fig1 图片，内容内联展示 |
| 5 | "图2和图3中存在表格" | 移除图中嵌入式表格，改为独立 LaTeX 表格 |
| 6 | "图6和图7应该组成一张图" | 合并 Zn (110)+(101) 为一张图 |
| 7 | "panel a,b都与图叠在一起了" | 改为 `set_title` 放置 panel 标签 |
| 8 | "字体增大" + "图的内容完全变了" | 用 MP API 重建所有图 + 恢复 git 原图 |
| 9 | "创建编译环境" | 搭建 conda + tectonic 环境，清华源 |

**用户关键决策**: 创建独立 `scripts/` 目录，每图对应一个脚本。

---

### 附加分析: Bug 根因探究

用户连续追问 abTEM 为何对 (112)/(121) 正交化失败：

| 问题 | 发现 |
|------|------|
| "为什么 n=1 不工作？" | `orthogonalize_cell` 第 88 行用 `diag(cell)==box` 判断是否跳过正交化 |
| "GS 为啥对 211 失败？" | 纯 GS 改变原子排列，`orthogonalize_gs` 对 (211) 回退 abTEM |
| "修复后能工作吗？" | 验证修复代码，生成 S1/S2 附加材料 |

**输出**: `supplementary.pdf` + S1/S2 图 + `gen_fig0*.py`

---

### Stage 3: 同行评审

5 位审稿人（EIC + 3 领域审稿人 + Devil's Advocate）：

| 审稿人 | 裁决 | 核心意见 |
|--------|------|---------|
| EIC | Minor Revision | 适合 Micron，但贡献偏技术报告 |
| R1 (Methodology) | Minor Revision | Table 3 vs Fig 2 不一致、(211) 原子数 |
| R2 (Domain) | Minor Revision | Zn 验证薄弱 |
| R3 (Perspective) | Minor Revision | 可做 abTEM PR |
| Devil's Advocate | Major Revision | "orientation-independent" 过度声称 |

**关键修订**: 弱化声称、Abstract 重写、Table 3 列标签 GS→Hybrid、(211) 12→60at

---

## 交互模式总结

| 指标 | 数值 |
|------|------|
| 对话轮次 | 约 150+ |
| 用户干预次数 | 约 40 次（含排版、内容、逻辑修正） |
| 图表重生成次数 | 6+ 轮 |
| LaTeX 编译次数 | 30+ 次 |
| bug 根因追问深度 | 4 层（abTEM 代码→box 计算→n=1→cut 边界） |
| 新增文件 | `scripts/` (8 个) + `supplementary.tex/pdf` + `pyproject.toml` |

---

## 用户关键决策

1. 用 HTML 叙事结构重写论文
2. 创建 conda 环境 + 清华源
3. Figure 1 改为内联代码和表格
4. Zn 图合并为 panel 大图
5. 移除 Fig 6/7(112/211 3×3)
6. 图片重新编号（fig_0→fig_1/fig_2, 其余+2）
7. 创建独立 supplementary PDF
8. 回应 DA 审稿：弱化声称，聚焦 universal coverage

---

## 协作质量评估

| 维度 | 分数 | 说明 |
|------|------|------|
| **方向设定** | 85/100 | 目标明确——从"修 bug"逐步深化到"算法取向依赖性问题" |
| **智力贡献** | 90/100 | 用户连续追问 bug 根因（"为啥 n=1 不工作？"），引导出 4 层深度的分析 |
| **质量把关** | 88/100 | 反复检查文字重叠、表格右侧冗余、图片编号一致性 |
| **迭代纪律** | 92/100 | 不满足于"差不多"，要求重新编译、重新生成直至满意 |
| **授权效率** | 75/100 | 部分指令过于简略（"继续"），需要 AI 推测意图 |
| **元学习** | 70/100 | 最终建立了可复现的脚本体系，但过程中未主动要求记录经验 |

**总分**: 85/100 — 用户深度参与了论文的每个层面，从排版到算法分析，特别在 bug 根因探究上展现了出色的追问能力。

### 人类 vs AI 价值区分

| 贡献 | 来源 |
|------|------|
| Early-exit bug 定位和代码分析 | AI 主导，用户确认 |
| GS 局限性（非整数 v₂ₓ/v₁ₓ 破坏周期性） | AI 发现，用户确认 |
| abTEM 内部 box 计算机制 → 根因 | **用户追问驱动**，AI 辅助验证 |
| "n=1 不工作"的深层原因 | **用户追问驱动** |
| 论文排版和图表质量 | **用户反复把关** |
| 混合策略 `orthogonalize_gs` 设计 | 已有代码（`orthogonalize.py`） |

---

## AI 自我反思报告

### 行为总结

本次协作中，AI 主要承担了代码分析、论文撰写、图表生成和脚本组织的角色。在 bug 根因分析阶段表现较好，但在排版细节上需要多次纠正。

### 示弱风险评估

- **DA 让步率**: 低（对 DA 核心批评进行了实质性论文修改而非简单让步）
- **健康检查**: 无触发

**判定**: 低风险。

### AI 的错误

1. 多次在图片文字重叠问题上需要用户反复指出才能修正
2. 初期未理解"独立 supplementary PDF"的要求，错误地将内容嵌入主论文
3. 在图片重命名时给脚本和文件取了不匹配的名称
4. 使用 `constrained_layout` 和手动 `subplots_adjust` 之间的切换造成了多次重生成

### 失败模式审计日志

| 模式 | 最终状态 | 备注 |
|------|---------|------|
| 模式 1: 实现错误自审 | CLEAR | — |
| 模式 2: 幻觉引用 | CLEAR | Stage 2.5 已修正 |
| 模式 3: 幻觉实验结果 | CLEAR | — |
| 模式 4: 捷径依赖 | CLEAR | — |
| 模式 5: 错误重构为洞见 | CLEAR | — |
| 模式 6: 方法学捏造 | CLEAR | — |
| 模式 7: 早期框架锁定 | CLEAR | — |

---

*本记录由 Claude 生成。AI 自我反思由同一 AI 撰写，用户应以该认知阅读。*
*生成日期: 2026-06-13*
