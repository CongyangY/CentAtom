========================================================================
  CentAtom v1.0.0 — Windows x64 Zero-Install Portable Edition
  CentAtom v1.0.0 — Windows 64位免安装无黑框桌面版（已内置 minimap2.exe）
========================================================================

[English Quick Start]
1. Extract this entire ZIP archive to any local folder (e.g. D:\CentAtom).
   (Do NOT double-click CentAtom.exe directly inside WinRAR/7-Zip without extracting.)
2. Double-click "CentAtom.exe" to launch the Desktop Visual Studio:
   - Pure GUI desktop application: NO black console box pops up!
   - Pre-bundles static Windows minimap2.exe (v2.31) and C k-mer acceleration.
   - Switch between English and 中文 in the top-right corner at any time.
   - Choose "Single Species" or "Cross-Species / Pangenome", click Select File /
     Import Folder (topmost Windows Explorer dialog), set CPU cores, and click Run!
   - Drag labels freely on any plot, double-click text to edit in place, switch
     among 8 journal color palettes, and export editable Arial SVG / PDF / PNG / TIFF.

[中文快速上手指南]
1. 请先将本压缩包完整解压到任意本地文件夹（例如 D:\CentAtom，请勿在压缩软件内直接双击）。
2. 双击文件夹中的 "CentAtom.exe" 即可打开可视化工作台：
   - 纯图形界面程序：全程不弹出任何黑色命令行黑框，关闭主界面后后台自动退出清理。
   - 已内置静态编译的 Windows 原生 minimap2.exe (v2.31) 与 C 加速模块，零环境配置。
   - 右上角支持一键切换「English | 中文」。
   - 点击选择文件或文件夹即可在窗口最上方弹出资源管理器（支持多文件框选与整文件夹批量导入），
     拖动滑块指定 CPU 核数后点击 Run 即可实时查看进度、CPU/内存占用与连续流式出图。

[Command-Line Usage in CMD / PowerShell (Optional)]
For terminal / batch scripting in CMD or PowerShell, use "centatom-cli.exe":
  .\centatom-cli.exe --version
  .\centatom-cli.exe run --fasta genome.fa.gz --threads 8 --outdir results_01
