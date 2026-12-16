# CentAtom

<p align="left">
  <a href="README.md"><img src="https://img.shields.io/badge/🌐_Language-Switch_to_English-64748b?style=for-the-badge" alt="Switch to English" /></a>
  <a href="README_zh.md"><img src="https://img.shields.io/badge/🌐_当前语言-简体中文文档_(Current)-1d4ed8?style=for-the-badge" alt="简体中文文档" /></a>
  <a href="https://github.com/CongyangY/CentAtom/releases/latest"><img src="https://img.shields.io/badge/⬇️_Windows_免安装桌面版-下载_Portable_.ZIP-16a34a?style=for-the-badge&logo=windows" alt="下载 Windows 免安装 ZIP" /></a>
</p>

**🌐 文档语言 / Language: [👉 Switch to English Documentation (README.md)](README.md) | 简体中文（当前）**

[![CI](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml/badge.svg)](https://github.com/CongyangY/CentAtom/actions/workflows/ci.yml)
[![Windows Portable Build](https://github.com/CongyangY/CentAtom/actions/workflows/build_windows_portable.yml/badge.svg)](https://github.com/CongyangY/CentAtom/actions/workflows/build_windows_portable.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)
[![DOI](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.35187055-blue)](https://doi.org/10.6084/m9.figshare.35187055)

**CentAtom** 是一个**免注释（annotation-free）**的全染色体着丝粒计算解析框架，可直接从组装好的基因组 FASTA 序列出发，完成完整染色体着丝粒边界精确定位、串联卫星单体（`SAT`）与逆转座子（`REP`）重复序列从头建库、嵌套重复序列的碱基级零重叠拆解，以及跨物种/泛着丝粒序列周转定量比较与交互式出版级可视化。

全流程仅依赖 `minimap2` 作为唯一外部比对器——**无需基因注释模型、无需预先运行 RepeatMasker、无需人工整理的已知重复序列库**——可无缝扩展应用于紧凑的卫星主导型染色体（如拟南芥、水稻、大豆、人类）乃至千兆碱基（Gb）级的逆转座子主导型禾本科大型染色体（如小麦）。

> [!TIP]
> ### 📦 免配置 ZIP 软件包直接下载（无需安装 `git` 或配置环境！）
> * **🪟 Windows 10/11 免安装双击桌面版 & CMD 命令行一体包 (`CentAtom-v1.2.2-Windows-x64-Portable.zip`)**：[**👉 前往 GitHub Releases 直接下载最新 Windows 免安装 `.ZIP` 包**](https://github.com/CongyangY/CentAtom/releases/latest)
>   * **图形界面点选即用（全程无黑框）**：下载解压后直接双击 **`CentAtom.exe`** 即可打开纯图形化工作台。包内已预置官方静态编译 `minimap2.exe` (v2.31) 与 C 语言 k-mer 加速扩展，**无需安装 Python、Conda、WSL，也无需配置任何环境变量**。
>   * **Windows `CMD` / PowerShell 命令行支持**：同目录下附带 **`centatom-cli.exe`**，可在 `CMD` 中直接执行 `centatom-cli.exe run --fasta ...` 等全部子命令。
> * **📁 源码 `.ZIP` 压缩包下载（适合未安装 `git` 的 Linux / macOS / Python 用户）**：[**👉 直接下载源码 `.ZIP` 压缩包**](https://github.com/CongyangY/CentAtom/archive/refs/heads/main.zip) *（或使用下方的 `git clone`、`conda`、`pip` 方式安装）。*

---

## 核心功能

1. **双分支全染色体免注释着丝粒定位 (`centatom refine`)**
   - **单体门控卫星分支（Satellite branch）**：联合高 15-mer 冗余度与 80–2,000 bp 范围内的规范 12-mer 自间距周期支持度，精准识别真正的着丝粒串联卫星单体（如 *CEN178*、人类 $\alpha$-卫星高阶重复 HOR、*CentO*、*CentGm*），彻底滤除染色体臂上的 `(GAA)n` 等微卫星尖峰干扰。
   - **邻域对比逆转座子分支（Retrotransposon branch）**：计算局部（< 5 Mb）相对远端臂部（> 30 Mb）的亚线性 15-mer TF-IDF 余弦相似性净增益，并通过三段式变点模型（changepoint model）与 5–10 kb 边缘精修精确锁定富含逆转座子的着丝粒核心区（如小麦 *Cereba*、*Quinta*、*CRM*）。
2. **无监督双通道从头重复序列建库 (`centatom build-lib`)**
   - 从头重构去相位冗余的多拷贝串联卫星一致性模板（`SAT`）与层次聚类的散在逆转座子代表模板（`REP`），采用确定性输入顺序无关（input-order-invariant）聚类，并支持可选的事后已知家族命名映射（`--annotate-lib`）。
3. **碱基级零重叠嵌套重复拆解 (`centatom atomize`)**
   - 将每条着丝粒严格划分为互不重叠（0-bp overlap）的物理片段；自动切分串联卫星比对内部 ≥ 500 bp 的长片段插入，使嵌套在卫星阵列内部的亲着丝粒逆转座子（如 *ATHILA*、*CRR*）被准确归属到各自的 `REP` 家族，而非被两侧卫星序列吞没掩盖。
4. **家族约束部分流周转定量与出版级图谱 (`centatom compare` & `centatom plot`)**
   - 计算簇 × 分化度（`div_jc`）未归一化物理质量谱、L1 距离矩阵、UPGMA/NJ 进化树、相对宿主核基因树的双侧 Mantel 置换检验、家族内精确最小费用部分流周转（原对偶间隙 < `1e-9`），并按单基因组与泛基因组严格门控自动输出全套发表级图谱（`fig0`–`fig6c`、`locus_portraits/` 45° 自相似肖像图以及 `pangenome_synteny/` 进化树-共线性-散度三联主图，支持 300-DPI PNG、Type-42 可编辑 Arial PDF 及可选 SVG）及中英双语导读文档 `FIGURE_GUIDE.md`。
5. **交互式桌面可视化工作台 (`centatom gui` / `CentAtom.exe`)**
   - 内置中英双语（**English | 中文**）一键切换的图形化工作台：支持单物种与跨物种多文件框选 / 整文件夹一键批量导入、自动锁定本机硬件上限的 CPU 核数滑块、运行时实时进度/耗时/CPU 占用率/内存与四步状态监控、8 套顶刊配色方案、每张图右上角 **`?` 读图指南**、全画布自由拖拽移动与双击原地改字的 **100% Arial 真矢量画布**，以及 **`SVG` / `Type-42 PDF` / `300-DPI PNG` / `300-DPI TIFF` / `Excel (.xlsx)`** 一键导出。

---

## 安装指南

### 方式一：Windows 免安装便携 `.ZIP` 包（双击图形界面 + `CMD` 命令行双用）

1. 从 [**GitHub Releases**](https://github.com/CongyangY/CentAtom/releases/latest) 下载 **`CentAtom-v1.2.2-Windows-x64-Portable.zip`**。
2. 将压缩包完整解压至任意本地目录（例如 `D:\CentAtom`，极简轻量布局，解压后仅约 35 MB）。
3. **图形界面点选运行**：直接双击 **`CentAtom.exe`** 即可启动可视化工作台（瞬间弹出动态进度条加载画面，后台静默初始化单文件引擎，全程零黑框）。
4. **Windows `CMD` 或 PowerShell 命令行运行**：在该文件夹打开 `cmd.exe`，直接运行 `centatom-cli.exe --help` 即可调用全部命令行功能（内置 `bin\minimap2.exe` 会被自动识别）。

### 方式二：`git clone` + Conda / Mamba 安装（推荐用于 Linux / macOS / 超算集群）

一键创建包含 Python、科学计算依赖库、`minimap2` 与 `centatom` 的独立环境：

```bash
git clone https://github.com/CongyangY/CentAtom.git
cd CentAtom
conda env create -f environment.yml
conda activate centatom
```

*（如果机器未安装 `git`，可直接点击下载 [**源码 `.ZIP` 压缩包**](https://github.com/CongyangY/CentAtom/archive/refs/heads/main.zip)，解压后进入目录执行相同的 `conda env create -f environment.yml` 即可。）*

### 方式三：`git clone`（或源码 `.ZIP`）+ `pip` 安装（系统已有 `minimap2`）

需要 **Python ≥ 3.10** 且系统 `PATH` 中已安装 **`minimap2`**（或通过 `--minimap2 /path/to/minimap2` 参数 / `MINIMAP2` 环境变量指定路径）。若系统中存在 C 编译器，安装时会自动编译高速 C 语言 k-mer 编码扩展（`centatom._fast_kmer`）；若无编译器则无缝自动回退至完全等价的 NumPy 实现。

```bash
git clone https://github.com/CongyangY/CentAtom.git
cd CentAtom
python -m pip install -e ".[test]"
```

验证安装并运行单元测试套件：

```bash
centatom --version
centatom --help
python -m pytest -q
```

---

## 10 秒快速上手示例（Quickstart）

仓库在 [`examples/quickstart/`](examples/quickstart/) 目录下内置了一套自包含的 3 品种测试染色体面板（总计仅 520 KB，包含短臂 `(GAA)n` 微卫星干扰峰以及被 5 kb 嵌套逆转座子入侵的 178 bp 串联卫星着丝粒）：

- **Linux / macOS 终端运行**：
  ```bash
  bash examples/quickstart/run_quickstart.sh
  ```
- **Windows `CMD` 命令行运行（使用免安装包 `centatom-cli.exe` 或 `centatom` 命令）**：
  ```cmd
  centatom-cli.exe run --manifest examples\quickstart\panel.tsv --outdir examples\quickstart\output --window-bp 20000 --refine-mode auto --annotate-lib examples\quickstart\known_repeats.fa --reference-samples accA --truth-bed examples\quickstart\truth_centromeres.bed --threads 2
  ```
- **可视化桌面工作台运行（Windows / macOS / Linux）**：
  ```bash
  centatom gui
  ```
  *（Windows 免安装包用户直接双击 `CentAtom.exe` 即可，界面会自动预填内置示例数据路径，点击 **Run** 即可体验完整动态运行与连续出图。）*

上述流程会依次跑完 `refine` → `build-lib` → `atomize` → `compare` → `plot` 全部阶段，并将着丝粒 BED 坐标、从头重复库、碱基级拆解片段、周转统计表及 PNG/PDF 图谱输出至 `examples/quickstart/output/`。

---

## 详细使用指南

### A. 图形化桌面工作台 (`centatom gui` / `CentAtom.exe`)

双击 `CentAtom.exe` 或在终端/CMD 执行 `centatom gui` 启动界面：
- **显眼中英文切换**：默认英文界面，点击右上角醒目的 **`English | 中文`** 开关即可实时切换全界面文字、参数下方小字注释与图表解读说明。
- **单物种 / 跨物种极简输入**：支持一键弹出系统原生文件夹选择单个基因组 FASTA，或在跨物种/泛基因组模式下**按住 `Ctrl/Shift` 一次多选导入几十个 FASTA 文件**，也可**一键导入整个数据文件夹**。
- **硬件上限 CPU 滑块与四维监控**：自动识别本机最高逻辑核心数封顶滑块；运行期间实时展示**总体进度条、消耗时间、CPU 占用率、内存占用以及 4 个步骤的完成状态**。
- **连续流式出图与交互式编辑导出**：生成的全部配图按序连续平铺展示（支持单列大图 / 双列并排切换），支持 **8 套学术期刊配色**、全画布鼠标自由拖拽标题/图例/标注框、双击文字原地悬浮修改（外框自动适配字宽零重叠）、右上角 **`?` 读图说明**，以及一键导出文字与图形均可独立编辑的 **`SVG`、`PDF`（Type-42 字体）、`300-DPI PNG`、`300-DPI TIFF` 与 `Excel (.xlsx)`**。

### B. 命令行运行方式（Linux/macOS 终端 & Windows `CMD`）

#### 1. 完整染色体着丝粒定位与边界精修 (`refine`)

- **Linux / macOS 终端 (`bash` / `zsh`)**：
  ```bash
  # 对完整未裁剪染色体 FASTA 执行自动由粗到精定位
  centatom refine \
    --fasta assembly.fa.gz \
    --coarse-locator native \
    --top-candidates 3 \
    --threads 4 \
    --outdir results_refine

  # 基于外部候选区间或共线性先验区间 (0-based 半开区间 BED) 精修边界
  centatom refine \
    --fasta assembly.fa.gz \
    --coarse-bed candidate_regions.bed \
    --outdir results_hybrid
  ```
- **Windows `CMD` 命令行 (`cmd.exe`)**：
  ```cmd
  centatom-cli.exe refine --fasta D:\Genomes\assembly.fa.gz --coarse-locator native --top-candidates 3 --threads 4 --outdir D:\Results\results_refine
  ```

- `--coarse-locator auto`（默认）在序列长度 > 70 Mb 时自动启用两阶段全染色体扫描；`--coarse-locator native` 在任意序列长度下强制启用全染色体定位；`--coarse-locator none` 直接对预裁剪窗口做精修。
- 在桌面版 **高级分析与论文出图选项 → 着丝粒定位模式** 中选择模式，或在 `refine`、`run` 中设置 `--refine-mode`。全染色体扫描的 `auto` 模式优先选择内部卫星阵列。若仅在两端发现合格阵列（每端取染色体全长的 8%，上限 60 Mb），且内部没有强 TE 峰，则保留端部阵列。可在 `refine_summary.tsv` 中查看 `branch_conflict` 和 `alt_branch`。
- 若小麦等反转录转座子着丝粒基因组的染色体臂内部有大型 rDNA 或卫星带，可用 `--refine-mode te` 在全染色体选峰时屏蔽已确认的串联重复。用 `--refine-mode satellite` 可同时搜索靠近两端和内部的卫星阵列。
- 切换模式时，程序会复用 `.centatom_cache/` 中匹配的扫描和精修结果。沿用同一输出目录，还可复用符合条件的重复序列库和原子化结果。可在 `run_manifest.json` 的 `cache_reuse` 中查看这两步的复用情况。每次运行都会重新比较和出图。
- `--outdir` 主要输出文件：
  - `refined_centromeres.bed`：最终精修后的着丝粒核心物理坐标（`0`-based 半开区间）。
  - `coarse_candidates.bed`：全染色体排名前 `--top-candidates` 的非重叠候选峰（排名第 1 的主峰自动进入精修，次级峰保留备查）。
  - `refine_summary.tsv`：自动判定的架构分支（`satellite` 或 `te`）、信噪比、候选窗口与最终边界坐标汇总。
  - `coarse_window_profiles.tsv.gz` 与 `window_profiles.tsv.gz`：全染色体及精细窗口分辨率下的 k-mer 冗余度与相似性对比度轨迹。

#### 2. 多品种泛着丝粒端到端比较分析 (`run`)

创建以制表符（Tab）分隔的样本清单 `panel.tsv`（其中 `fasta_path` 支持相对 `panel.tsv` 所在目录的相对路径或绝对路径；输入完整染色体时将可选的 `start0` 和 `end0` 留空即可）：

```tsv
sample	chrom	fasta_path	record	start0	end0
accA	Chr1	genomes/accA.fa.gz	Chr1		
accB	Chr1	genomes/accB.fa.gz	Chr1		
accC	Chr1	genomes/accC.fa.gz	Chr1		
```

运行完整比较流水线：

- **Linux / macOS 终端 (`bash` / `zsh`)**：
  ```bash
  centatom run \
    --manifest panel.tsv \
    --outdir pangenome_out \
    --threads 8 \
    --library-records accA/Chr1,accB/Chr1 \
    --sensitivity sensitive \
    --reference-samples accA \
    --annotate-lib optional_known_repeats.fa \
    --truth-bed optional_cenh3_or_reference.bed
  ```
- **Windows `CMD` 命令行 (`cmd.exe`)**：
  ```cmd
  centatom-cli.exe run --manifest panel.tsv --outdir pangenome_out --threads 8 --library-records accA/Chr1,accB/Chr1 --sensitivity sensitive --reference-samples accA
  ```

#### 3. 独立模块化子命令一览

`centatom` 的每一个分析模块也均可独立按需调用：

| 子命令 | 功能说明 | 核心输出文件 |
| :--- | :--- | :--- |
| `centatom gui` | 启动本地交互式可视化桌面工作台（双击 `CentAtom.exe` 默认进入） | 可编辑 Arial `.svg`/`.pdf`、300-DPI `.png`/`.tiff`、`CentAtom_Summary.xlsx` |
| `centatom refine` | 双分支全染色体着丝粒定位与三段变点边界精修 | `refined_centromeres.bed`、`refine_summary.tsv`、`coarse_candidates.bed` |
| `centatom build-lib` | 无监督 `SAT` 串联单体 + `REP` 逆转座子双通道建库 | `centatom_lib.fa`、`centatom_lib_meta.tsv` |
| `centatom atomize` | 调用 `minimap2` 比对、嵌套转座切分与零碱基重叠分配 | `atoms/*.atoms.tsv.gz`、`atomize_summary.tsv` |
| `centatom compare` | 物理分化度谱、L1 距离、UPGMA/NJ 树、Mantel 检验与最小费用部分流 | `pairwise_distances.tsv`、`turnover_by_sample.tsv`、`turnover_by_cluster.tsv` |
| `centatom plot` | 按模式严格把关输出论文同款 300-DPI PNG + 可编辑 Arial 矢量 PDF 图谱与读图指南 | `fig0`–`fig6c`、`locus_portraits/`、`pangenome_synteny/`、`FIGURE_GUIDE.md` |

- 出图格式与单基因座肖像控制参数（适用于 `plot` 与 `run`）：
  - `--figure-formats png,pdf,svg`：自定义逗号分隔的导出格式组合（可选 `png`、`pdf`、`svg`，默认为 `png,pdf`）。
  - `--no-locus-portraits`：跳过单基因座 45° 自相似肖像图（`locus_portraits/`）渲染，以加快超大型基因组出图速度。
  - `--portrait-chromosomes`：仅对逗号分隔的指定染色体绘制 `locus_portraits/` 肖像图。
  - `--max-portraits N` 按染色体和样本的自然顺序轮流选取基因座，每轮每条染色体选一个材料。默认最多绘制 12 张，设为 `0` 绘制全部。
  - `--signal-track FILE --signal-label "CENH3 ChIP/input"` 支持四列 bedGraph 或带表头的 TSV，可用 gzip 压缩。区间采用从 0 开始的左闭右开坐标，样本名和染色体名须与分析结果匹配。同一基因座有多种分辨率时，仅绘制最小窗口。信号与展示区间重叠时，肖像图增加一条实验轨道，并输出信号与重复条形码对齐的 `fig6c_signal_track_overview`。
  - `fig0_whole_chrom_scan` 对照展示全染色体 15-mer 冗余度与定位评分。重新出图时用 `--refine-dir` 指定精修结果。检测到较长周期时，单体周期谱的横轴可扩展至 2,000 bp。

`run`、`refine` 和桌面版逐个判断完整 FASTA 文件。若最长记录达到 2 Mb，`chr9`、`1A` 等标准染色体名称的记录保留至 500 kb，其他记录的长度下限为最长序列的 1%（最低 500 kb，最高 5 Mb）。核序列达到 2 Mb 时排除常见的细胞器及 EBV 记录。使用 `--min-seq-bp N` 指定固定长度下限，或使用 `--min-seq-bp 0` 保留全部记录。指定清单、`--regions-bed` 或 `--coarse-bed` 时跳过过滤。

处理大型基因组时，若未压缩 FASTA 旁有最新的 samtools `.fai` 文件，CentAtom 可直接读取目标区间。没有该文件时，程序在内存中建立记录索引。桌面版在建立索引前检查输出目录，精修时实时显示已完成的记录数。

`low_confidence` 表示在长度 ≥500 kb 的候选区间中，使用 ≥20 kb 的窗口时，TE 模式定位对比度较弱。阵列折叠或组装缺失可造成此现象，使用边界前请核对组装缺口和独立着丝粒证据。过滤与质控统计见 `run_manifest.json` 的 `input_filter` 和 `qc_counts`。大批量图按页输出，有其他可显示区间时默认省略 `no_signal`，可通过 `--plot-chromosomes` 指定显示。三份绘图汇总表保留全部核心区。

`run` 和 `refine` 支持 `--normalize-chroms`，可将 `chr01` 和 `1` 等名称统一为 `Chr1`，保留原始 FASTA 记录名。请先确认染色体对应关系。桌面版会提示样本间的染色体名称不匹配。展开**高级分析与论文出图选项**可设置比对灵敏度、已知重复库、参照 BED 和实验信号。跨物种模式还可设置染色体名称标准化和核基因距离矩阵（NPZ）。

运行 `centatom <子命令> --help`（或 `centatom-cli.exe <子命令> --help`）可查看全部详细参数说明。

### 宿主核基因距离矩阵输入 (`--gene-dist`)

若需检验着丝粒重复序列周转与物种核基因系统发育树之间的一致性（双侧 Mantel 随机置换检验），可通过 `--gene-dist matrix.npz` 传入 NumPy 压缩矩阵：
- 单面板格式：包含字符串数组 `samples` 与对称距离矩阵 `distance`；或
- 多染色体格式：包含 `samples`、`chromosomes` 以及三维数组 `D_gene_chr`（或 `divergence_chr`，维度为 `染色体 × 样本 × 样本`）。

### 结果解读方法学说明

- **序列分配覆盖度（Reported coverage）**：衡量推断出的着丝粒核心区中能比对分配到从头重复库模板的物理碱基比例。
- **序列分化度（`div_jc`）**：衡量各片段相对于所属一致性模板的 Jukes–Cantor 序列散度，综合反映插入年代与家族内部序列异质性。
- **新增与丢失质量（Creation and Destruction）**：定量相对于 `--reference-samples`（未指定时默认采用留一法队列均值）的同家族未匹配物理序列质量（Mb）；若需推断严格的演化扩张或缺失极性，建议结合外群或祖先状态参考系进行极化。

---

## 基准评测与论文复现（Benchmarks & Reproducibility）

为保证用户执行 `git clone https://github.com/CongyangY/CentAtom.git` 时仅下载纯净精简的软件本体（不夹带论文多队列评测与组图脚本），论文全套图表生成代码与预计算评测数据独立托管于配套仓库 **[CongyangY/CentAtom-manuscript](https://github.com/CongyangY/CentAtom-manuscript)**：

- **全染色体与多工具独立评测**：提供 42 条完整未裁剪真核染色体评测集、173 条序列消融实验集以及 6 款主流无监督着丝粒预测工具（CentAtom、EasyCen、CentIER、CentroMiner/quarTeT、CentriVision 与 RepeatOBserver）的预计算结果表、输入序列 SHA256 校验回执与方法学报告：
  - [42 条完整未裁剪染色体评测报告](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/whole_chrom_benchmark/WHOLE_CHROM_REPORT.md)
  - [6 款主流着丝粒预测软件对比评测报告](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/peer_benchmark/PEER_BENCHMARK_REPORT.md)
  - [173 条序列定位与消融实验报告](https://github.com/CongyangY/CentAtom-manuscript/blob/main/benchmarks/localization_benchmark/BENCHMARK_REPORT.md)
- **全套论文正文主图、补充图与补充表生成代码**：用于一键复现论文正文主图 **Fig. 1–6**、补充图 **Fig. S1–S14**、补充表 **Table S1–S9** 及公开泛基因组队列分析的全部原始脚本（`make_main_figures.py`、`make_supp_figures.py`、`make_supp_tables.py`、`style_utils.py` 等）详见 **[https://github.com/CongyangY/CentAtom-manuscript](https://github.com/CongyangY/CentAtom-manuscript)**。（日常分析无需下载该仓库：`centatom run` / `centatom plot` 与桌面版 `CentAtom.exe` 已原生内置论文同款单基因座 45° 三角形肖像图、物理结构条形码、单体周期谱与泛着丝粒进化树-共线性-散度三联主图。）

---

## 文献引用（Citation）

> Yi, C. (2026) Annotation-free resolution of satellite and retrotransposon centromeres across genomes and pangenomes with CentAtom. *Figshare*, https://doi.org/10.6084/m9.figshare.35187055.

---

## 开源许可（License）

本项目基于 [MIT License](LICENSE) 开源发布。基准评测与工作流脚本中所分析的公开基因组组装与实验数据集遵循各原始数据发布方的使用条款。
