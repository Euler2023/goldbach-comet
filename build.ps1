$ErrorActionPreference = 'Stop'
$work = Join-Path $PSScriptRoot '../../../tmp/pdfs/goldbach-comet-quantitative'
$null = New-Item -ItemType Directory -Force $work
$work = (Resolve-Path $work).Path.Replace('\','/')
$source = (Join-Path $PSScriptRoot 'primorial-peaks.tex').Replace('\','/')
foreach ($pass in 1..2) {
    & xelatex -no-pdf -interaction=nonstopmode -halt-on-error "-output-directory=$work" $source
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
$pdf = Join-Path $PSScriptRoot 'primorial-peaks.pdf'
& xdvipdfmx -o $pdf "$work/primorial-peaks.xdv"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
Write-Output $pdf
