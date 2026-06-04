# ASE Surface Orthogonalization Investigation

本仓库用于复现实验：比较原始正交化方法与 Gram-Schmidt 正交化在 SAED/CBED 模拟中的表现，并输出论文图表与量化数据。

## 项目内容

- FCC Al 案例：验证等价晶带轴下的结果一致性
- HCP Zn 案例：验证不同晶带轴下的真实差异是否被保留
- 论文产物生成：图像、JSON、LaTeX 相关文件

## 目录结构

- run_all.py：一键运行核心调查流程（FCC + HCP）
- investigate_fcc.py：FCC Al 调查
- investigate_hcp.py：HCP Zn 调查
- orthogonalize.py：正交化方法实现
- simulate.py：SAED / CBED 模拟封装
- paper/：论文图表与数据脚本
- results/：运行输出与分析结果

## 环境准备

建议 Python 3.10+。

安装依赖（示例）：

```bash
python -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install numpy matplotlib scipy ase abtem
```

如果你在完整包结构 saed_agent/ase_build 下使用，可直接按下面命令运行。

如果你只单独使用本目录，需要保证 Python 能找到上层 saed_agent 包（例如设置 PYTHONPATH 到仓库根目录）。

## 运行方式

### 1) 一键运行核心流程

```bash
python run_all.py
```

### 2) 分别运行

```bash
python investigate_fcc.py
python investigate_hcp.py
```

### 3) 生成论文图表与数据

```bash
python paper/generate_paper_artifacts.py
python paper/gen_all_figures.py
```

## 输出说明

主要输出目录：results/

常见产物包括：

- results/fcc/*.json、results/fcc/*.txt
- results/*.png
- results/abtem_nonorthogonal_analysis.html
- paper/quantitative_data.json

## 备注

- 本项目使用 abtem 进行电子衍射模拟，建议在具备可用计算资源（CPU/GPU）的环境下运行。
- 若出现导入路径错误，请优先检查当前工作目录与 PYTHONPATH。
