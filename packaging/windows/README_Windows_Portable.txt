========================================================================
  CentAtom v1.0.0 — Windows x64 Zero-Install Portable Edition
  CentAtom v1.0.0 — Windows 64位免安装双击便携版（已内置 minimap2.exe）
========================================================================

[English Quick Start]
1. Extract this entire ZIP archive to any local folder (e.g. D:\CentAtom).
   (Do NOT double-click CentAtom.exe directly inside WinRAR/7-Zip without extracting.)
2. Double-click "CentAtom.exe" (or "Start_CentAtom_GUI.bat").
3. The interactive CentAtom Desktop Studio window will open automatically:
   - Built-in minimap2.exe and C k-mer accelerator are pre-bundled (no Python,
     WSL, Conda, or PATH configuration required).
   - Switch between English and 中文 in the top-right corner at any time.
   - Choose "Single Species" or "Cross-Species / Pangenome", pick your local
     FASTA file(s) or import an entire folder, adjust CPU cores, and click Run!
   - Drag labels freely on any plot, double-click text to edit in place, switch
     among 8 journal color palettes, and export editable Arial SVG / PDF / PNG / TIFF.

[中文快速上手指南]
1. 请先将本压缩包完整解压到任意本地文件夹（例如 D:\CentAtom，请勿在压缩包内直接双击）。
2. 双击文件夹中的 "CentAtom.exe"（或 "Start_CentAtom_GUI.bat"）即可启动可视化工作台。
3. 免配置开箱即用：
   - 已内置 Windows 原生 minimap2.exe 与 C 语言加速模块，无需安装 Python 或配置环境变量。
   - 右上角支持一键切换「English | 中文」。
   - 选择「单物种分析」或「跨物种/泛基因组分析」，点击按钮弹出文件夹选择本地 FASTA 数据
     （支持多文件一次框选导入与整个文件夹批量导入），拖动滑块指定 CPU 核数，点击 Run 即可。
   - 生成的全部配图均采用 100% Arial 矢量字体：支持鼠标全图自由拖拽移动元素、双击文字原地修改、
     8 套期刊配色切换、右上角「?」读图说明，以及一键导出可编辑 SVG / PDF / 300-DPI PNG / TIFF。

[Command-Line Usage (Optional)]
You can also call CentAtom.exe directly from PowerShell or CMD:
  .\CentAtom.exe --version
  .\CentAtom.exe run --fasta genome.fa.gz --threads 8 --outdir results_01
