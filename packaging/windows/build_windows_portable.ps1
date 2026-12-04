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
            # Fallback target name 'minimap2' on MSYS make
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

# 2. Build & install CentAtom (including compiled C _fast_kmer.pyd) + packaging deps
Push-Location $RepoRoot
try {
    Write-Host "[2/5] Installing CentAtom (with C extension) and PyInstaller..."
    python -m pip install --upgrade pip wheel setuptools pyinstaller Pillow
    python -m pip install .

    Write-Host "[3/5] Building standalone Windows bundle via PyInstaller..."
    python -m PyInstaller "packaging\windows\CentAtom.spec" --noconfirm --clean

    $BundleDir = Join-Path $DistDir "CentAtom"
    $BundleBin = Join-Path $BundleDir "bin"
    New-Item -ItemType Directory -Force -Path $BundleBin | Out-Null
    Copy-Item $Mm2Exe -Destination (Join-Path $BundleBin "minimap2.exe") -Force
    Copy-Item (Join-Path $ScriptDir "Start_CentAtom_GUI.bat") -Destination $BundleDir -Force
    Copy-Item (Join-Path $ScriptDir "README_Windows_Portable.txt") -Destination $BundleDir -Force

    # 4. End-to-end smoke test of frozen CentAtom.exe + bundled minimap2.exe
    Write-Host "[4/5] Smoke-testing CentAtom.exe CLI and bundled minimap2.exe..."
    $ExePath = Join-Path $BundleDir "CentAtom.exe"
    $ErrorActionPreference = "Continue"
    & $ExePath --version
    if ($LASTEXITCODE -ne 0) { throw "CentAtom.exe --version failed with exit code $LASTEXITCODE" }
    $SmokeOut = Join-Path $env:TEMP "centatom_win_smoke_out"
    if (Test-Path $SmokeOut) { Remove-Item -Recurse -Force $SmokeOut }
    $DemoFa = Join-Path $RepoRoot "examples\quickstart\data\accA_Chr1.fa.gz"
    & $ExePath run --fasta $DemoFa --threads 2 --outdir $SmokeOut
    if ($LASTEXITCODE -ne 0) { throw "CentAtom.exe smoke run failed with exit code $LASTEXITCODE" }
    $ErrorActionPreference = "Stop"
    if (-not (Test-Path (Join-Path $SmokeOut "refine\refined_centromeres.bed"))) {
        throw "Smoke test failed: refined_centromeres.bed was not generated!"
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
