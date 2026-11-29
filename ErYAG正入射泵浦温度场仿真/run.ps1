param(
    [string]$ComsolBin = 'D:\Programs Files (x86)\COMSOL\bin\win64',
    [string]$Python = 'python',
    [int]$Cores = 4
)
$ErrorActionPreference = 'Stop'

# Rename an exclusively owned empty directory to reserve a timestamp atomically.
$resultRoot = Join-Path $PSScriptRoot '结果'
[IO.Directory]::CreateDirectory($resultRoot) | Out-Null
$reservation = Join-Path $resultRoot ([guid]::NewGuid().ToString('N'))
[IO.Directory]::CreateDirectory($reservation) | Out-Null
try {
    while ($true) {
        $stamp = [DateTime]::Now.ToString('yyyy-MM-dd HH-mm-ss', [Globalization.CultureInfo]::InvariantCulture)
        $runDir = Join-Path $resultRoot $stamp
        try {
            [IO.Directory]::Move($reservation, $runDir)
            break
        } catch [IO.IOException] {
            if (!(Test-Path -LiteralPath $runDir)) { throw }
            Start-Sleep -Milliseconds 250
        }
    }
} finally {
    if ([IO.Directory]::Exists($reservation)) { [IO.Directory]::Delete($reservation) }
}

Write-Host "本次仿真目录  $runDir"
Push-Location -LiteralPath $runDir
try {
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'parameters.txt'), (Join-Path $PSScriptRoot 'ErYAGHeating.java') -Destination $runDir
    New-Item -ItemType Directory -Path 'runtime_prefs' | Out-Null
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'runtime_prefs\comsol.prefs') -Destination 'runtime_prefs\comsol.prefs'
    & (Join-Path $ComsolBin 'comsolcompile.exe') 'ErYAGHeating.java'
    if ($LASTEXITCODE -ne 0) { throw 'COMSOL Java compilation failed.' }

    $arguments = @('-inputfile', 'ErYAGHeating.class', '-nosave', '-batchlog', 'comsol_run.log', '-prefsdir', 'runtime_prefs', '-np', $Cores)
    & (Join-Path $ComsolBin 'comsolbatch.exe') @arguments
    if ($LASTEXITCODE -ne 0 -or !(Test-Path -LiteralPath 'ErYAG_3pct_normal_incidence.mph' -PathType Leaf)) {
        throw "求解未完成，请查看 $runDir\comsol_run.log"
    }
    & $Python (Join-Path $PSScriptRoot 'render_results.py') $runDir
    if ($LASTEXITCODE -ne 0) { throw "绘图失败，本次求解数据位于 $runDir" }
    Write-Host "仿真完成，模型、数据和图片已保存至  $runDir"
}
finally {
    Pop-Location
}
