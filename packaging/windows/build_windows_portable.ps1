$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot  = Resolve-Path (Join-Path $ScriptDir "..\..")
$VendorBin = Join-Path $ScriptDir "vendor\bin"
$PkgBin    = Join-Path $RepoRoot "centatom\bin"
$DistDir   = Join-Path $RepoRoot "dist"

New-Item -ItemType Directory -Force -Path $VendorBin | Out-Null
New-Item -ItemType Directory -Force -Path $PkgBin | Out-Null

# 1. Fetch official Windows x64 minimap2 binary if not already cached
$Mm2Exe = Join-Path $VendorBin "minimap2.exe"
if (-not (Test-Path $Mm2Exe)) {
    $Mm2Ver = "2.28"
    $Mm2Url = "https://github.com/lh3/minimap2/releases/download/v$Mm2Ver/minimap2-$Mm2Ver`_x64-win.zip"
    $ZipTmp = Join-Path $env:TEMP "minimap2_win64.zip"
    $ExtTmp = Join-Path $env:TEMP "minimap2_win64_extract"
    Write-Host "[1/5] Downloading official minimap2 v$Mm2Ver (x64-win)..."
    Invoke-WebRequest -Uri $Mm2Url -OutFile $ZipTmp
    if (Test-Path $ExtTmp) { Remove-Item -Recurse -Force $ExtTmp }
    Expand-Archive -Path $ZipTmp -DestinationPath $ExtTmp -Force
    $FoundExe = Get-ChildItem -Path $ExtTmp -Recurse -Filter "minimap2.exe" | Select-Object -First 1
    if (-not $FoundExe) { throw "minimap2.exe not found in downloaded archive!" }
    Copy-Item $FoundExe.FullName -Destination $Mm2Exe -Force
    $FoundLic = Get-ChildItem -Path $ExtTmp -Recurse -Filter "LICENSE*" | Select-Object -First 1
    if ($FoundLic) {
        Copy-Item $FoundLic.FullName -Destination (Join-Path $VendorBin "LICENSE.minimap2.txt") -Force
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
