$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot  = Resolve-Path (Join-Path $ScriptDir "..\..")
$VendorBin = Join-Path $ScriptDir "vendor\bin"
$PkgBin    = Join-Path $RepoRoot "centatom\bin"
$DistDir   = Join-Path $RepoRoot "dist"

New-Item -ItemType Directory -Force -Path $VendorBin | Out-Null
New-Item -ItemType Directory -Force -Path $PkgBin | Out-Null

# 1. Build standalone static Windows x64 minimap2.exe (v2.31) from official release source if not cached
$Mm2Exe = Join-Path $VendorBin "minimap2.exe"
if (-not (Test-Path $Mm2Exe)) {
    $Mm2Ver = "2.31"
    $Mm2Url = "https://github.com/lh3/minimap2/releases/download/v$Mm2Ver/minimap2-$Mm2Ver.tar.bz2"
    $TarTmp = Join-Path $env:TEMP "minimap2-$Mm2Ver.tar.bz2"
    $ExtTmp = Join-Path $env:TEMP "minimap2_src_$Mm2Ver"
    Write-Host "[1/5] Downloading official minimap2 v$Mm2Ver source and compiling static minimap2.exe..."
    Invoke-WebRequest -Uri $Mm2Url -OutFile $TarTmp
    if (Test-Path $ExtTmp) { Remove-Item -Recurse -Force $ExtTmp }
    New-Item -ItemType Directory -Force -Path $ExtTmp | Out-Null
    tar -xjf $TarTmp -C $ExtTmp

    $SrcDir = Join-Path $ExtTmp "minimap2-$Mm2Ver"
    $MingwBin = "C:\msys64\mingw64\bin"
    if (-not (Test-Path (Join-Path $MingwBin "gcc.exe"))) {
        & "C:\msys64\usr\bin\pacman.exe" -Sy --noconfirm mingw-w64-x86_64-gcc mingw-w64-x86_64-zlib make
    }
    $OldPath = $env:PATH
    $env:PATH = "$MingwBin;C:\msys64\usr\bin;$env:PATH"
    Push-Location $SrcDir
    try {
        $MakeCmd = if (Get-Command mingw32-make -ErrorAction SilentlyContinue) { "mingw32-make" } else { "make" }
        & $MakeCmd CC=gcc CFLAGS="-g -Wall -O2 -Wc++-compat -static" LIBS="-static -lm -lz -lpthread" minimap2.exe
        if (-not (Test-Path (Join-Path $SrcDir "minimap2.exe"))) {
            & $MakeCmd CC=gcc CFLAGS="-g -Wall -O2 -Wc++-compat -static" LIBS="-static -lm -lz -lpthread"
        }
    }
    finally {
        Pop-Location
        $env:PATH = $OldPath
    }

    $BuiltExe = Get-ChildItem -Path $SrcDir -Filter "minimap2*.exe" | Select-Object -First 1
    if (-not $BuiltExe) { throw "Failed to compile static minimap2.exe!" }
    Copy-Item $BuiltExe.FullName -Destination $Mm2Exe -Force
    if (Test-Path (Join-Path $SrcDir "LICENSE.txt")) {
        Copy-Item (Join-Path $SrcDir "LICENSE.txt") -Destination (Join-Path $VendorBin "LICENSE.minimap2.txt") -Force
    }
}
Copy-Item $Mm2Exe -Destination (Join-Path $PkgBin "minimap2.exe") -Force
Write-Host "Bundled minimap2 version:" (& $Mm2Exe --version)

# 2. Build & install CentAtom (including compiled C _fast_kmer.pyd) + packaging deps (including psutil & Pillow)
Push-Location $RepoRoot
try {
    Write-Host "[2/5] Installing CentAtom (with C extension), psutil, Pillow, and PyInstaller..."
    python -m pip install --upgrade pip wheel setuptools pyinstaller Pillow psutil
    python -m pip install .

    Write-Host "[3/5] Building windowless CentAtom.exe + console centatom-cli.exe via PyInstaller..."
    python -m PyInstaller "packaging\windows\CentAtom.spec" --noconfirm --clean

    $BundleDir = Join-Path $DistDir "CentAtom"
    $BundleBin = Join-Path $BundleDir "bin"
    New-Item -ItemType Directory -Force -Path $BundleBin | Out-Null
    Copy-Item $Mm2Exe -Destination (Join-Path $BundleBin "minimap2.exe") -Force
    Copy-Item (Join-Path $ScriptDir "Start_CentAtom_GUI.bat") -Destination $BundleDir -Force
    Copy-Item (Join-Path $ScriptDir "README_Windows_Portable.txt") -Destination $BundleDir -Force

    # 4. Smoke-test BOTH centatom-cli.exe AND live windowless CentAtom.exe GUI HTTP server (/api/system, /api/run, /api/status)!
    Write-Host "[4/5] Smoke-testing centatom-cli.exe AND windowless CentAtom.exe GUI server..."
    $CliExe = Join-Path $BundleDir "centatom-cli.exe"
    $GuiExe = Join-Path $BundleDir "CentAtom.exe"
    $ErrorActionPreference = "Continue"
    & $CliExe --version
    if ($LASTEXITCODE -ne 0) { throw "centatom-cli.exe --version failed with exit code $LASTEXITCODE" }
    $ErrorActionPreference = "Stop"

    $SmokeOut = Join-Path $env:TEMP "centatom_win_gui_smoke"
    if (Test-Path $SmokeOut) { Remove-Item -Recurse -Force $SmokeOut }
    $DemoFa = Join-Path $BundleDir "_internal\examples\quickstart\data\accA_Chr1.fa.gz"
    if (-not (Test-Path $DemoFa)) {
        $DemoFa = Join-Path $RepoRoot "examples\quickstart\data\accA_Chr1.fa.gz"
    }

    $GuiPort = 18947
    $GuiProc = Start-Process -FilePath $GuiExe -ArgumentList @("gui", "--port", "$GuiPort", "--no-browser") -PassThru
    try {
        Start-Sleep -Seconds 3
        $SysInfo = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/system" -Method Get -TimeoutSec 5
        Write-Host "GUI /api/system verified: version=$($SysInfo.version), minimap2_ready=$($SysInfo.minimap2_ready), fast_kmer=$($SysInfo.fast_kmer)"
        if (-not $SysInfo.minimap2_ready) { throw "Bundled minimap2.exe not detected by CentAtom.exe GUI!" }

        $RunBody = @{
            mode = "single"
            threads = 2
            fasta = $DemoFa
            outdir = $SmokeOut
        } | ConvertTo-Json
        $RunRes = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/run" -Method Post -ContentType "application/json" -Body $RunBody -TimeoutSec 5
        if (-not $RunRes.started) { throw "GUI /api/run failed to start!" }

        $Done = $false
        for ($k = 0; $k -lt 60; $k++) {
            Start-Sleep -Milliseconds 500
            $St = Invoke-RestMethod -Uri "http://127.0.0.1:$GuiPort/api/status" -Method Get -TimeoutSec 5
            if (-not $St.running) {
                if ($St.error) { throw "GUI pipeline run failed: $($St.error)" }
                if ($St.overall_pct -eq 100) {
                    $Done = $true
                    break
                }
            }
        }
        if (-not $Done) { throw "GUI pipeline smoke test timed out!" }
        Write-Host "GUI live /api/run -> 100% verified cleanly on windowless CentAtom.exe!"
    }
    finally {
        if ($GuiProc -and -not $GuiProc.HasExited) {
            Stop-Process -Id $GuiProc.Id -Force -ErrorAction SilentlyContinue
        }
    }

    # 5. Create portable ZIP archive
    $Version = (python -c "import centatom; print(centatom.__version__)").Trim()
    $ZipOut = Join-Path $DistDir "CentAtom-v$Version-Windows-x64-Portable.zip"
    if (Test-Path $ZipOut) { Remove-Item -Force $ZipOut }
    Write-Host "[5/5] Creating $ZipOut ..."
    Compress-Archive -Path "$BundleDir\*" -DestinationPath $ZipOut -CompressionLevel Optimal
    Write-Host "SUCCESS! Portable Windows package created at: $ZipOut"
}
finally {
    Pop-Location
}
