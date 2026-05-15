# EasyDFT

**From SMILES to a Gaussian/ORCA input you can actually run.**

EasyDFT 是一个把计算化学常用任务做成"一键入口"的小工具。给它一个 SMILES，它给你一份可以直接拖进 Gaussian 或 ORCA 运行的输入文件 —— 不替代专业软件，只是把"写输入文件"这个对入门用户最痛苦的环节自动化。

## 谁会用到

- 想跑 DFT 但不会写 Gaussian 输入文件的研究生 / 本科生
- 偶尔需要算一下结构 / 频率 / NMR / 紫外的实验组同学
- 教学场景下的计算化学课程

## 现阶段能算什么（Stage 1 + 2 + 3 + 5）

| 任务 | CLI 关键字 | 说明 |
|---|---|---|
| 几何优化 | `opt` | 找稳定结构 |
| 单点能 | `sp` | 在已有结构上算能量 |
| 频率 | `freq` | 振动频率 + 热化学 |
| 优化 + 频率（最常用）| `opt_freq` | 二合一，先 Opt 再 Freq 验证 |
| **TD-DFT (紫外光谱)** | `td` | 激发态 + 振子强度，预测 UV-Vis |
| **NMR 化学位移** | `nmr` | GIAO 屏蔽张量，预测 ¹H/¹³C 位移 |
| **势能面扫描 (键长)** | `scan` | 沿一根键拉伸，每步松弛优化 |
| **过渡态 (TS)** | `ts` | 反应 SMILES → TS 初猜 → OptTS 输入文件 |
| **IRC 反应路径** | `irc` | 从 TS 沿反应坐标追踪验证 |

**还提供**：
- xTB 半经验级别几何预优化（装好 xtb 后自动启用）
- 12 种常见溶剂的 SMD/CPCM 隐式溶剂模型
- 7 个常用泛函预设（含 Gaussian/ORCA 关键字翻译）+ 10 个常用基组
- TS 任务的自动原子映射（装了 RXNMapper 时；没装就要求手写）
- Streamlit Web GUI

未来阶段：LLM 报错解读、桌面 / 网页版打包。

## 安装

```powershell
# 1. 装 Python 依赖
pip install -r requirements.txt

# 2. 跑一遍测试确认环境
pytest tests/
```

### 可选：装 xTB（强烈建议）

xTB 是免费的半经验量化软件，EasyDFT 会自动用它做几何预优化，让产出的 Gaussian/ORCA 输入文件质量大幅提升。**没装也能用 EasyDFT**，只是初始结构只来自 RDKit 力场。

**Windows 装法**（5 分钟）：

1. 去 https://github.com/grimme-lab/xtb/releases 下载最新的 `xtb-X.X.X-windows-x86_64.zip`
2. 解压到一个固定位置，比如 `C:\xtb`
3. 把 `C:\xtb\bin` 加到系统 PATH：
   - 控制面板 → 系统 → 高级系统设置 → 环境变量 → 编辑 "Path" → 新建 → 粘贴 `C:\xtb\bin`
4. 关闭并重开 PowerShell / Command Prompt
5. 验证：`xtb --version` 应该输出版本号

装好后跑 `python -m easydft check-env` 应该看到 `xtb: OK`。

## 怎么用

### 💡 推荐：用 Web GUI

```powershell
python -m easydft gui
```

浏览器会自动打开 http://localhost:8501，你可以：

- 输入 SMILES → 看到 3D 结构预览
- 用左侧表单选任务（⭐ 是常用任务）、软件、目标系统、溶剂、计算级别
- **泛函下拉框**：7 个常用泛函（B3LYP / M06-2X / PBE0 / CAM-B3LYP / ωB97X-D / TPSS / HF），自动按软件翻译关键字（比如 M06-2X 在 Gaussian 文件里会变成 M062X）
- **基组下拉框**：10 个常用基组（def2-* / Pople / cc-* 系列）
- 两个下拉都有"自定义..."兜底，可以手写任意关键字
- 看到实时渲染的输入文件预览
- 一键下载完整 job 包（zip）或单独下载 `.gjf` / `.inp` / 提交脚本

### 命令行：基本用法

```powershell
python -m easydft run --task opt_freq --smiles "CCO" --software gaussian --out ./jobs/etoh
```

跑完后 `jobs/etoh/` 里有：

```
molecule.xyz           # RDKit 生成的 3D 结构
gaussian_input.gjf     # 拖进 Gaussian 直接跑
submit.bat / submit.sh # 命令行启动脚本
README.txt             # 中文说明这些文件干嘛的
```

### 切换软件 / 系统

```powershell
# ORCA + Linux
python -m easydft run --task opt_freq --smiles "CCO" --software orca --os linux --out ./jobs/etoh_orca

# Gaussian + Windows（你的本机环境，默认就是这个）
python -m easydft run --task opt_freq --smiles "c1ccccc1" --software gaussian --os windows --out ./jobs/benzene
```

### 自定义计算级别

```powershell
python -m easydft run --task opt_freq --smiles "CCO" `
  --functional B3LYP --basis "def2-TZVP" `
  --charge 0 --mult 1 `
  --software gaussian --out ./jobs/etoh_tzvp
```

默认值：B3LYP / def2-SVP / charge=0 / mult=1。

### 加溶剂（隐式溶剂模型）

```powershell
# 在水里优化乙醇（Gaussian SMD）
python -m easydft run --task opt_freq --smiles "CCO" --solvent water --out ./jobs/etoh_aq

# 在 DCM 里跑 SP（ORCA CPCM）
python -m easydft run --task sp --smiles "c1ccccc1" --solvent dcm --software orca --out ./jobs/benz_dcm
```

支持的溶剂列表：`python -m easydft list-solvents`

### 强制 / 关闭 xTB 预优化

```powershell
# 强制用 xtb（没装直接报错，提示装法）
python -m easydft run --task opt --smiles "CCO" --preopt xtb --out ./jobs/etoh

# 只用 RDKit 力场，跳过 xtb（即使装了）
python -m easydft run --task opt --smiles "CCO" --preopt rdkit --out ./jobs/etoh
```

默认 `--preopt auto`：xtb 装了就用它，没装就退回 RDKit 力场。

### 看环境状态

```powershell
python -m easydft check-env
```

### Stage 6: 接续上一步计算（用优化好的几何）

这是 EasyDFT 最常用的"链式"工作流——优化完了想做 NMR 或 TD-DFT，不必从 SMILES 重新开始：

```powershell
# 步骤 1：从 SMILES 优化
python -m easydft run --task opt_freq --smiles "CC(=O)c1ccccc1" --out ./step1
# ... 用 Gaussian/ORCA 跑完 step1，得到 step1/gaussian_output.log

# 步骤 2：直接拿优化后的几何算 NMR (不用人工复制坐标)
python -m easydft run --task nmr --from-output ./step1/gaussian_output.log `
  --solvent chloroform --out ./step2

# 步骤 3：再用同一个几何算 UV-Vis
python -m easydft run --task td --from-output ./step1/gaussian_output.log `
  --n-states 20 --out ./step3
```

**支持的输入文件格式**：
| 文件 | 说明 | CLI flag |
|---|---|---|
| `.xyz` | 标准 XYZ 几何 | `--xyz path.xyz` |
| `.log` / `.out` | Gaussian / ORCA 输出（自动提取最终几何，用 cclib） | `--from-output path.log` |
| `.mol` / `.sdf` | ChemDraw / RDKit 等的 MOL/SDF | `--mol-file path.mol` |
| `.smi` (SMILES 字符串) | 像之前一样 | `--smiles "..."` |

**用 GUI 上传**：在左侧"输入方式"选 "上传 .xyz 文件"、"上传 Gaussian .log / ORCA .out（接续上一步）" 等。

### 开壳层 / 自由基

`mult > 1` 时 EasyDFT 自动加 unrestricted 关键字：
- Gaussian → `UB3LYP` (而不是 `B3LYP`)
- ORCA → `! UKS B3LYP`

```powershell
# 甲基自由基（doublet）
python -m easydft run --task opt_freq --smiles "[CH3]" --charge 0 --mult 2 --out ./jobs/ch3_radical
# → 输入文件里是 `UB3LYP/def2-SVP opt freq`
```

电子数 / 自旋多重度**会自动校验**：写错（比如自由基设成单重态）会直接报错并提示正确的 mult。

### 色散校正

```powershell
# B3LYP + D3(BJ) — 现代有机化学计算推荐起点
python -m easydft run --task opt_freq --smiles "c1ccccc1" --functional "B3LYP-D3(BJ)" --out ./jobs/benz_d3
# → 输入文件里是 `B3LYP/def2-SVP opt freq EmpiricalDispersion=GD3BJ`
```

GUI 泛函下拉里也加了 `B3LYP-D3(BJ)`、`PBE0-D3(BJ)`、`TPSS-D3(BJ)`。Gaussian 用 `EmpiricalDispersion=GD3BJ`，ORCA 用 `D3BJ`，自动翻译。

### 批量处理：一次跑一堆分子

CSV 输入：
```csv
name,smiles,charge,mult
acetone,CC(=O)C,0,1
ethanol,CCO,0,1
methylamine,CN,0,1
phenol,Oc1ccccc1,0,1
```

```powershell
python -m easydft batch --csv mols.csv --task opt_freq --software gaussian --out ./batch_jobs/
```

每行产出一个独立 job 文件夹，外加一份 `batch_jobs/index.csv` 汇总成功/失败。**失败的行不会拖累其他行**。

CSV 支持的列：
- 必需：`name` + 一个输入列（`smiles` / `reaction` / `xyz` / `from_output` / `mol_file`）
- 可选（每行覆盖 CLI 默认）：`charge`, `mult`, `functional`, `basis`, `solvent`, `n_states`, ...

**GUI 上**：「📋 批量处理」标签——粘贴 SMILES 列表或上传 CSV，进度条 + 一键打包下载 zip。

### Stage 6: 分析跑完的输出文件

```powershell
# 简单摘要：收敛了吗？多少虚频？激发态？
python -m easydft analyze ./step1/gaussian_output.log

# 同时画 IR 谱图
python -m easydft analyze ./step1/gaussian_output.log --plot ir --out ir.png

# TD-DFT 输出画 UV-Vis
python -m easydft analyze ./step3/gaussian_output.log --plot uv-vis --out uv.png
```

**GUI 上的"🔍 分析输出文件"标签**：

**子模块 1：📊 输出文件摘要** — 上传 `.log` / `.out` 后显示：
- 收敛状态（几何 / SCF）
- 虚频数（自动判断是否最小点 / TS）
- 最终能量
- **HOMO / LUMO 能量 + Gap**（含 α/β 自旋区分）
- **NMR 屏蔽张量**表（每个原子的 σ_iso，前 20 个）
- **热化学**：ZPVE / H(298K) / G(298K)
- 激发态列表 + 振子强度
- IR / UV-Vis 谱图（按钮触发）

**子模块 2：🌀 MO / 轨道可视化** — 上传 `.cube` 文件 + 对应 XYZ：
- 看 HOMO/LUMO/任意 MO 的 3D 等值面（红蓝双瓣）
- 可调等值面阈值（0.005~0.10）
- Cube 文件来源：
  - Gaussian：input 加 `pop=full`，跑完后 `cubegen 0 MO=Homo molecule.chk homo.cube 80 h`
  - ORCA：input 加 `! KeepDens`，跑完后 `orca_plot molecule.gbw -i` 选 MO

### 画分子（不会写 SMILES？）

GUI 左侧"输入方式"里选 `✏️ 画分子 (Ketcher 编辑器)` → 主区域出现化学编辑器，画好后自动同步成 SMILES。装了 `streamlit-ketcher` 才有这个选项（`pip install -r requirements.txt` 已经包含）。

### Stage 5 任务示例：过渡态 + IRC

```powershell
# SN2 反应：Cl- + CH3Br → ClCH3 + Br-
# 注意 atom map ([X:n]) — 装了 RXNMapper 可以省略，否则必须手写
python -m easydft run --task ts `
  --reaction "[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]" `
  --charge -1 --mult 1 `
  --software gaussian --out ./jobs/sn2_ts

# IRC（从 TS 出发追踪反应路径，验证 TS 连通的是不是预期的反应物/产物）
python -m easydft run --task irc --smiles "CCO" --out ./jobs/etoh_irc
```

**RXNMapper（可选）**：装了之后可以省略手写 `[:n]` atom map：
```powershell
pip install rxnmapper   # 注意会拉 ~200 MB 的 PyTorch / Transformers
python -m easydft run --task ts --reaction "[Cl-].CBr>>ClC.[Br-]" --charge -1 --out ./jobs/sn2
```

**TS 任务的诚实告知**：
- 没装 xtb：取插值中点作粗略 TS 初猜，**线性插值不会给出真正的 TS**，但能给 Gaussian/ORCA 的 OptTS 一个起点
- 装了 xtb：扫描所有插值帧的单点能，取最高能量帧 → 起点质量更高
- **不管哪种**，产出的输入文件需要你在 Gaussian/ORCA 里真正跑 OptTS 才能拿到收敛的鞍点。EasyDFT 只做"前置入口"，不替代专业 TS 优化

### Stage 3 任务示例

**紫外光谱 (TD-DFT)**：
```powershell
# 苯的前 15 个激发态
python -m easydft run --task td --smiles "c1ccccc1" --n-states 15 --out ./jobs/benz_uv

# 在乙腈里算（极性溶剂红移）
python -m easydft run --task td --smiles "c1ccccc1" --n-states 15 --solvent acetonitrile --out ./jobs/benz_uv_mecn
```

**NMR 化学位移**：
```powershell
# 丙酮在氘代氯仿里的 ¹H/¹³C NMR
python -m easydft run --task nmr --smiles "CC(=O)C" --solvent chloroform --out ./jobs/acetone_nmr
```

**势能面扫描 (键长)**：
```powershell
# 拉伸乙醇的 C-C 键：从当前长度起，每步 0.1 Å，共 15 步
python -m easydft run --task scan --smiles "CCO" --scan-bond "1 2 0.1 15" --out ./jobs/etoh_cc_scan

# 反向：压缩 C-O 键
python -m easydft run --task scan --smiles "CCO" --scan-bond "2 3 -0.05 10" --out ./jobs/etoh_co_squeeze
```

`--scan-bond` 格式：`"i j step nsteps"`
- `i`, `j`：原子编号（**从 1 开始数**，跟 `molecule.xyz` 文件顺序一致）
- `step`：每步 Å（正数拉伸，负数压缩）
- `nsteps`：步数

## 项目状态

- [x] Stage 1: 4 个基础任务 + Gaussian/ORCA + Win/Linux 输出
- [x] Stage 2: xTB 预优化 + 溶剂模型（12 种常见溶剂）
- [x] Stage 3: TD-DFT / NMR / 键长扫描
- [x] Stage 4: Streamlit Web GUI（`python -m easydft gui`）
- [x] Stage 5: 过渡态 (TS) + IRC + RXNMapper 自动原子映射
- [x] **Stage 6**: 输入格式扩展 (XYZ / MOL / SDF / Gaussian.log / ORCA.out) + 输出解析 + IR/UV-Vis 谱图
- [x] **Stage 6.5**: 批量处理 + 开壳层 U 前缀 + 色散校正预设 + 电子数 / 自旋校验 + HOMO/LUMO/NMR/热化学 提取 + 分子绘图 (Ketcher) + MO/cube 3D 可视化
- [ ] 打包: PyInstaller 桌面版 + Streamlit Cloud 网页版（Stage 4 / 5 后启动）

## 关于"我不懂计算化学怎么办"

如果你看到默认参数 B3LYP/def2-SVP 觉得陌生 —— 没关系，这是有机化学计算最通用的起点级别。等你跑出第一份输入文件，再去查这两个词是什么意思，效率比先学理论再动手高得多。

EasyDFT 的设计哲学：**让你能动手开始，而不是先逼你看完一本教材**。
