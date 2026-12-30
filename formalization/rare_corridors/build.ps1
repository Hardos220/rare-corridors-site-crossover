$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

$leanBin = "C:\Users\Maksim\AppData\Local\Microsoft\WinGet\Packages\Lean.Lean_Microsoft.Winget.Source_8wekyb3d8bbwe\lean-4.37.1-windows\bin"
$lake = Join-Path $leanBin "lake.exe"

[System.IO.File]::WriteAllText(
  (Join-Path (Get-Location) "lean-toolchain"),
  "leanprover/lean4:v4.37.1"
)

& $lake update
if ($LASTEXITCODE -ne 0) {
  exit $LASTEXITCODE
}

& $lake exe cache get
if ($LASTEXITCODE -ne 0) {
  exit $LASTEXITCODE
}

& $lake build RareCorridors
if ($LASTEXITCODE -ne 0) {
  exit $LASTEXITCODE
}

& $lake env lean RareCorridors\Main.lean
exit $LASTEXITCODE
