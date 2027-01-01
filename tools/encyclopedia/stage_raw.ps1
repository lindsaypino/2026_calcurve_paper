# Stage Bruker .d.tar files from S3 for EncyclopeDIA reintegration.
# Uses the Windows bsdtar (System32\tar.exe) explicitly: a bare "tar" can resolve
# to Git Bash GNU tar, which treats "D:\..." as a remote host.
# Downloads each tarball, extracts it, and renames the .d folder to the bare
# DIA-NN Run name (the tarballs carry an instrument suffix such as
# "_S1-G1_1_685.d" that DIA-NN's Run column does not). Idempotent: a run whose
# raw\<Run>.d\analysis.tdf already exists is skipped.
#
#   powershell -ExecutionPolicy Bypass -File tools\encyclopedia\stage_raw.ps1
#
param(
  [string]$Prefix  = "s3://data-pipeline-raw-bucket/250310_CalCurve_HumanYeast_Desnaux/",
  [string]$Pattern = "250310_Ultra_HumanYeast_Desnaux_100ng_75ms_60SPD_*_DIA.d.tar",
  [string]$Dest    = "D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD",
  [string]$Profile = "wetlabaccess",
  [switch]$KeepTar
)
$ErrorActionPreference = "Stop"
$env:PYTHONIOENCODING = "utf-8"
$tarDir = Join-Path $Dest "tar"
$rawDir = Join-Path $Dest "raw"
New-Item -ItemType Directory -Force $tarDir | Out-Null
New-Item -ItemType Directory -Force $rawDir | Out-Null

$listing = aws s3 ls $Prefix --profile $Profile
if ($LASTEXITCODE -ne 0) { throw "aws s3 ls failed for $Prefix" }
$names = $listing | ForEach-Object { ($_ -split '\s+')[-1] } | Where-Object { $_ -like $Pattern } | Sort-Object
"{0} tarballs match {1}" -f $names.Count, $Pattern

foreach ($name in $names) {
  $run = $name -replace '\.d\.tar$', ''
  $target = Join-Path $rawDir "$run.d"
  if (Test-Path (Join-Path $target "analysis.tdf")) { "skip (already staged): $run"; continue }
  $tar = Join-Path $tarDir $name
  if (-not (Test-Path $tar)) {
    "download: $name"
    aws s3 cp "$Prefix$name" $tar --profile $Profile --only-show-errors
    if ($LASTEXITCODE -ne 0) { throw "download failed: $name" }
  }
  $before = Get-ChildItem $rawDir -Directory | Select-Object -ExpandProperty Name
  "extract: $name"
  & "$env:SystemRoot\System32\tar.exe" -xf $tar -C $rawDir
  if ($LASTEXITCODE -ne 0) { throw "extract failed: $name" }
  $new = Get-ChildItem $rawDir -Directory | Where-Object { $before -notcontains $_.Name }
  if ($new.Count -ne 1) { throw "expected one new folder from $name, found $($new.Count)" }
  Rename-Item $new[0].FullName "$run.d"
  "staged: $target"
  if (-not $KeepTar) { Remove-Item $tar }
}
"done: {0} runs staged under {1}" -f (Get-ChildItem $rawDir -Directory).Count, $rawDir
