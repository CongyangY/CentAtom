$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot  = Resolve-Path (Join-Path $ScriptDir "..\..")
$VendorDir = Join-Path $ScriptDir "vendor"
$VendorBin = Join-Path $VendorDir "bin"
$PkgBin    = Join-Path $RepoRoot "centatom\bin"
$DistDir   = Join-Path $RepoRoot "dist"

New-Item -ItemType Directory -Force -Path $VendorBin | Out-Null
# Ensure centatom\bin has no stale duplicate minimap2.exe before pip install
$StaleMm2 = Join-Path $PkgBin "minimap2.exe"
if (Test-Path $StaleMm2) { Remove-Item -LiteralPath $StaleMm2 -Force }

$MingwBin = "C:\msys64\mingw64\bin"
if (-not (Test-Path (Join-Path $MingwBin "gcc.exe"))) {
    & "C:\msys64\usr\bin\pacman.exe" -Sy --noconfirm mingw-w64-x86_64-gcc mingw-w64-x86_64-zlib make
}

# 1. Build stripped static Windows x64 minimap2.exe (~2 MB) + native Win32 splash launcher & COM dialog DLL
$Mm2Exe = Join-Path $VendorBin "minimap2.exe"
if (-not (Test-Path $Mm2Exe)) {
    $Mm2Ver = "2.31"
    $Mm2Url = "https://github.com/lh3/minimap2/releases/download/v$Mm2Ver/minimap2-$Mm2Ver.tar.bz2"
    $ExtTmp = [IO.Directory]::CreateTempSubdirectory("centatom-mm2-").FullName
    $TarTmp = Join-Path $ExtTmp "minimap2-$Mm2Ver.tar.bz2"
    Write-Host "[1/5] Downloading official minimap2 v$Mm2Ver source and compiling stripped static minimap2.exe..."
    Invoke-WebRequest -Uri $Mm2Url -OutFile $TarTmp
    tar -xjf $TarTmp -C $ExtTmp

    $SrcDir = Join-Path $ExtTmp "minimap2-$Mm2Ver"
    $OldPath = $env:PATH
    $env:PATH = "$MingwBin;C:\msys64\usr\bin;$env:PATH"
    Push-Location $SrcDir
    try {
        $MakeCmd = if (Get-Command mingw32-make -ErrorAction SilentlyContinue) { "mingw32-make" } else { "make" }
        & $MakeCmd CC=gcc CFLAGS="-O2 -s -Wall -Wc++-compat -static" LIBS="-static -lm -lz -lpthread" minimap2.exe
        if (-not (Test-Path (Join-Path $SrcDir "minimap2.exe"))) {
            & $MakeCmd CC=gcc CFLAGS="-O2 -s -Wall -Wc++-compat -static" LIBS="-static -lm -lz -lpthread"
        }
        $BuiltExe = Get-ChildItem -Path $SrcDir -Filter "minimap2*.exe" | Select-Object -First 1
        if (-not $BuiltExe) { throw "Failed to compile static minimap2.exe!" }
        & strip -s $BuiltExe.FullName
        Copy-Item $BuiltExe.FullName -Destination $Mm2Exe -Force
    }
    finally {
        Pop-Location
        $env:PATH = $OldPath
        Remove-Item -LiteralPath $ExtTmp -Recurse -Force
    }
}

Write-Host "[1b/5] Compiling native Win32 loading-bar launcher, CLI forwarder, and COM dialog helper..."
$LauncherExe = Join-Path $VendorDir "CentAtom.exe"
$CliFwdExe   = Join-Path $VendorDir "centatom-cli.exe"
$WinDlgDll   = Join-Path $VendorBin "_win_dialogs.dll"

$OldPath2 = $env:PATH
$env:PATH = "$MingwBin;C:\msys64\usr\bin;$env:PATH"
try {
    & gcc -O2 -s -shared (Join-Path $ScriptDir "win_dialogs.c") -o $WinDlgDll -lole32 -luuid -lshell32 -luser32 -static-libgcc
    if ($LASTEXITCODE -ne 0) { throw "Failed to compile _win_dialogs.dll" }

    & gcc -O2 -s -municode -mwindows (Join-Path $ScriptDir "CentAtom_Launcher.c") -o $LauncherExe -lws2_32 -lgdi32 -luser32 -lshell32 -static-libgcc
    if ($LASTEXITCODE -ne 0) { throw "Failed to compile CentAtom.exe splash launcher" }

    & gcc -O2 -s -municode (Join-Path $ScriptDir "CentAtom_CLI_Forwarder.c") -o $CliFwdExe -luser32 -static-libgcc
    if ($LASTEXITCODE -ne 0) { throw "Failed to compile centatom-cli.exe forwarder" }
}
finally {
    $env:PATH = $OldPath2
}
Write-Host "Bundled minimap2 version:" (& $Mm2Exe --version)

# 2. Build & install CentAtom (compiled C _fast_kmer.pyd) + slim single-file PyInstaller engine
Push-Location $RepoRoot
$BuildTemp = [IO.Directory]::CreateTempSubdirectory("centatom-build-").FullName
try {
    Write-Host "[2/5] Installing CentAtom (with C extension), psutil, Pillow, and PyInstaller..."
    python -m pip install --upgrade pip wheel setuptools pyinstaller Pillow psutil
    python -m pip install .
    python -c "import pathlib, shutil, sysconfig; sp = pathlib.Path(sysconfig.get_paths()['platlib']) / 'centatom'; [shutil.copy2(p, 'centatom') for p in sp.glob('_fast_kmer*.pyd')]; import centatom._fast_kmer as fk; print('Verified compiled C extension:', fk.__file__)"

    Write-Host "[3/5] Building slim single-file centatom-engine.exe via PyInstaller..."
    New-Item -ItemType Directory -Force -Path $DistDir | Out-Null
    python -m PyInstaller "packaging\windows\CentAtom.spec" --distpath $BuildTemp --noconfirm --clean

    $EngineBuilt = Join-Path $BuildTemp "centatom-engine.exe"
    if (-not (Test-Path $EngineBuilt)) { throw "centatom-engine.exe was not produced by PyInstaller!" }

    $BundleDir = Join-Path $BuildTemp "CentAtom"
    $BundleBin = Join-Path $BundleDir "bin"
    New-Item -ItemType Directory -Force -Path $BundleBin | Out-Null

    Move-Item $EngineBuilt -Destination (Join-Path $BundleBin "centatom-engine.exe") -Force
    Copy-Item $Mm2Exe -Destination (Join-Path $BundleBin "minimap2.exe") -Force
    Copy-Item $WinDlgDll -Destination (Join-Path $BundleBin "_win_dialogs.dll") -Force
    Copy-Item $LauncherExe -Destination (Join-Path $BundleDir "CentAtom.exe") -Force
    Copy-Item $CliFwdExe -Destination (Join-Path $BundleDir "centatom-cli.exe") -Force
    Copy-Item (Join-Path $ScriptDir "README_Windows_Portable.txt") -Destination $BundleDir -Force

    $AllFiles = Get-ChildItem -Path $BundleDir -Recurse -File
    $TotalBytes = ($AllFiles | Measure-Object -Property Length -Sum).Sum
    $TotalMB = [math]::Round($TotalBytes / 1MB, 2)
    Write-Host ("=== UNZIPPED BUNDLE STATS: {0} files, {1} MB total ===" -f $AllFiles.Count, $TotalMB)
    $AllFiles | ForEach-Object {
        Write-Host ("  - {0}: {1} MB" -f $_.FullName.Substring($BundleDir.Length + 1), [math]::Round($_.Length / 1MB, 3))
    }

    # 4. Smoke-test centatom-cli.exe + live CentAtom.exe cross-species pipeline (verifies C k-mer + _numerics + standalone emd_wrap!)
    Write-Host "[4/5] Smoke-testing centatom-cli.exe AND live CentAtom.exe cross-species pipeline..."
    $CliExe = Join-Path $BundleDir "centatom-cli.exe"
    $GuiExe = Join-Path $BundleDir "CentAtom.exe"
    $ErrorActionPreference = "Continue"
    & $CliExe --version
    if ($LASTEXITCODE -ne 0) { throw "centatom-cli.exe --version failed with exit code $LASTEXITCODE" }
    $ErrorActionPreference = "Stop"

    $SmokeOut = Join-Path $BuildTemp "gui-smoke"
    $DemoFaA = Join-Path $RepoRoot "examples\quickstart\data\accA_Chr1.fa.gz"
    $DemoFaB = Join-Path $RepoRoot "examples\quickstart\data\accB_Chr1.fa.gz"

    $Listener = [Net.Sockets.TcpListener]::new([Net.IPAddress]::Loopback, 0)
    $Listener.Start()
    $GuiPort = $Listener.LocalEndpoint.Port
    $Listener.Stop()
    $GuiProc = Start-Process -FilePath $GuiExe -ArgumentList @("gui", "--port", "$GuiPort", "--no-browser") -PassThru
    try {
        $SysInfo = $null
        for ($w = 0; $w -lt 40; $w++) {
            Start-Sleep -Milliseconds 400
            try {
                $SysInfo = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/system" -Method Get -TimeoutSec 3
                if ($SysInfo) { break }
            } catch {}
        }
        if (-not $SysInfo) {
            foreach ($lf in @("$env:TEMP\CentAtom_Engine.log", "$env:TEMP\CentAtom_Desktop.log")) {
                if (Test-Path $lf) {
                    Write-Host "=== Contents of $lf ==="
                    Get-Content $lf
                }
            }
            throw "Timed out waiting for single-file CentAtom engine HTTP server!"
        }
        Write-Host "GUI /api/system verified: version=$($SysInfo.version), minimap2_ready=$($SysInfo.minimap2_ready), fast_kmer=$($SysInfo.fast_kmer)"
        if (-not $SysInfo.minimap2_ready) { throw "Bundled minimap2.exe not detected by CentAtom.exe!" }
        if (-not $SysInfo.fast_kmer) { throw "Compiled C _fast_kmer extension not loaded!" }

        $RunBody = @{
            mode = "cross"
            threads = 2
            fastas = @($DemoFaA, $DemoFaB)
            ref_fasta = $DemoFaA
            outdir = $SmokeOut
        } | ConvertTo-Json
        $RunRes = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/run" -Method Post -ContentType "application/json" -Body $RunBody -TimeoutSec 5
        if (-not $RunRes.started) { throw "GUI /api/run failed to start!" }

        $Done = $false
        for ($k = 0; $k -lt 80; $k++) {
            Start-Sleep -Milliseconds 500
            $St = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/status" -Method Get -TimeoutSec 5
            if (-not $St.running) {
                if ($St.error) { throw "GUI cross-species pipeline run failed: $($St.error)" }
                if ($St.overall_pct -eq 100) {
                    $Done = $true
                    break
                }
            }
        }
        if (-not $Done) { throw "GUI cross-species smoke test timed out!" }
        $Pl = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/payload" -Method Get -TimeoutSec 5
        if (-not $Pl.payload -or $Pl.payload.n_cores -lt 2) { throw "GUI /api/payload failed to return cores!" }
        $FirstPortrait = $Pl.payload.cli_figures.locus_portrait[0].stem
        if (-not $FirstPortrait) { throw "No locus_portrait stem returned in cli_figures!" }
        $SvgUri = "http://127.0.0.1:$GuiPort/api/figure_file?path=" + [Uri]::EscapeDataString($FirstPortrait) + "&fmt=svg"
        $SvgRes = Invoke-WebRequest -Uri $SvgUri -Method Get -TimeoutSec 15 -UseBasicParsing
        if ($SvgRes.StatusCode -ne 200 -or $SvgRes.Content -notmatch "<svg") { throw "On-demand vector SVG export failed!" }
        Write-Host "GUI live cross-species /api/run, /api/payload, and on-demand vector SVG verified cleanly!"
    }
    finally {
        if ($GuiProc -and -not $GuiProc.HasExited) {
            $GuiProc.Kill($true)  # Only this launcher and its descendants.
            $GuiProc.WaitForExit()
        }
    }

    # Verify TE boundary refinement (_fine_edge sparse CSR mean) on the SciPy-free engine
    $TeFa = Join-Path $BuildTemp "te-smoke.fa"
    $TeOut = Join-Path $BuildTemp "te-refine"
    python -c "import numpy as np, pathlib; rng = np.random.default_rng(7); b = np.array(list('ACGT')); flkL = ''.join(b[rng.integers(0, 4, 800000)]); flkR = ''.join(b[rng.integers(0, 4, 800000)]); u1 = b[rng.integers(0, 4, 5000)]; u2 = b[rng.integers(0, 4, 5000)]; blks = []; [blks.append(''.join(np.where(rng.random(5000)<0.03, b[rng.integers(0,4,5000)], u1 if i%2==0 else u2))) for i in range(240)]; seq = flkL + ''.join(blks) + flkR; pathlib.Path(r'$TeFa').write_text('>te_chr\n' + seq + '\n', encoding='utf-8')"
    & $CliExe refine --fasta $TeFa --outdir $TeOut --refine-mode te --threads 2
    if ($LASTEXITCODE -ne 0 -or -not (Test-Path (Join-Path $TeOut "refined_centromeres.bed"))) {
        throw "SciPy-free centatom-cli.exe TE refinement smoke test failed!"
    }
    Write-Host "SciPy-free TE boundary refinement smoke test verified cleanly!"

    # 5. Create portable ZIP archive
    $Version = (python -c "import centatom; print(centatom.__version__)").Trim()
    $ZipOut = Join-Path $DistDir "CentAtom-v$Version-Windows-x64-Portable.zip"
    if (Test-Path $ZipOut) { Remove-Item -Force $ZipOut }
    Write-Host "[5/5] Creating $ZipOut ..."
    Compress-Archive -Path "$BundleDir\*" -DestinationPath $ZipOut -CompressionLevel Optimal
    $ZipMB = [math]::Round((Get-Item $ZipOut).Length / 1MB, 2)
    Write-Host ("SUCCESS! Portable Windows ZIP created: {0} ({1} MB; unzipped {2} MB)" -f $ZipOut, $ZipMB, $TotalMB)
}
finally {
    Pop-Location
    Remove-Item -LiteralPath $BuildTemp -Recurse -Force
}
