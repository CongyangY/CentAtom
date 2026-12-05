========================================================================
  CentAtom v1.0.0 — Slim Single-File Windows x64 Portable Edition
  CentAtom v1.0.0 — Windows 64位轻量单文件免安装桌面版（已内置 minimap2.exe）
========================================================================

[English Quick Start]
1. Extract this ZIP archive to any local folder (e.g. D:\CentAtom).
   - Lightweight layout: only ~30 MB unzipped (6 files total, fast 1-second unzip).
2. Double-click "CentAtom.exe" to launch CentAtom Desktop Studio:
   - Instant native loading window with live progress bar while the single-file
     engine initializes in the background (zero black console window!).
   - Pre-bundles stripped static Windows minimap2.exe (v2.31) and C k-mer engine.
   - Switch between English and 中文 in the top-right corner at any time.
   - Choose "Single Species" or "Cross-Species / Pangenome", click Select File /
     Import Folder (modern Windows Explorer dialog), set CPU cores, and click Run!
   - Drag labels freely on any plot, double-click text to edit in place, switch
     among 8 journal color palettes, and export editable Arial SVG / PDF / PNG / TIFF.

[中文快速上手指南]
1. 请将本压缩包完整解压到任意本地文件夹（例如 D:\CentAtom，请勿在压缩软件内直接双击）。
   - 极简轻量目录：解压后总体积仅约 30 MB（仅 6 个文件，秒速解压，不残留零碎文件）。
2. 双击文件夹中的 "CentAtom.exe" 即可启动可视化工作台：
   - 双击瞬间弹出带平滑动态进度条的启动加载画面，后台静默初始化单文件核心引擎，
     全程不弹出任何黑色命令行黑框，关闭主界面后后台自动退出清理。
   - 已内置静态编译的 Windows 原生 minimap2.exe (v2.31) 与 C 语言加速模块，零环境配置。
   - 右上角支持一键切换「English | 中文」。
   - 点击选择文件或文件夹即可在窗口最上方弹出原生资源管理器（支持多文件框选与整文件夹批量导入），
     拖动滑块指定 CPU 核数后点击 Run 即可实时查看进度、CPU/内存占用与出版级矢量图。

[Command-Line Usage in CMD / PowerShell (Optional)]
For terminal / batch scripting in CMD or PowerShell, use "centatom-cli.exe":
  .\centatom-cli.exe --version
  .\centatom-cli.exe run --fasta genome.fa.gz --threads 8 --outdir results_01
