# run_all.ps1 -- runs the analysis in order (from the package root):
#   powershell -ExecutionPolicy Bypass -File run_all.ps1 [-Workers 8] [-R <path to Rscript.exe>]
param([int]$Workers = 8, [string]$R = "")
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
if (-not $R) {   # newest installed R
  $cands = @(Get-ChildItem "$env:LOCALAPPDATA\Programs\R\R-*\bin\Rscript.exe", "$env:ProgramFiles\R\R-*\bin\Rscript.exe" -ErrorAction SilentlyContinue)
  $c = Get-Command Rscript -ErrorAction SilentlyContinue
  if ($c) { $cands += Get-Item $c.Source }
  $best = $cands | Sort-Object { [version](($_.FullName -replace '.*R-(\d+\.\d+\.\d+).*', '$1') -replace '[^\d\.]', '') } -Descending | Select-Object -First 1
  if (-not $best) { throw "Rscript not found; pass -R <path to Rscript.exe>" }
  $R = $best.FullName
}
Write-Host "R: $R"
$env:LSLA_DML_ROOT = (Get-Location).Path; $env:N_WORKERS = "$Workers"; $env:N_SIM = "50"; $env:N_REPS = "300"
New-Item -ItemType Directory -Force logs | Out-Null
Get-ChildItem code\[0-9][0-9]_*.R | Where-Object { $_.Name -notlike "00_*" } | Sort-Object Name | ForEach-Object {
  Write-Host (Get-Date -Format HH:mm:ss) $_.Name
  cmd /c "`"$R`" code\$($_.Name) > logs\$($_.BaseName).log 2>&1"   # R warnings on stderr do not stop the run
  if ($LASTEXITCODE -ne 0) { throw "$($_.Name) failed; see logs\$($_.BaseName).log" }
}
