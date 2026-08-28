param(
    [Parameter(Mandatory = $true)][string]$NmlPath,
    [Parameter(Mandatory = $true)][string]$ExePath,
    [Parameter(Mandatory = $true)][string]$BuildVersion
)

$ErrorActionPreference = "Stop"
$repoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$resolvedNml = (Resolve-Path $NmlPath).Path
$resolvedExe = (Resolve-Path $ExePath).Path
$caseName = [System.IO.Path]::GetFileNameWithoutExtension($resolvedNml)
if (-not $caseName.StartsWith("$BuildVersion@")) {
    throw "Case '$caseName' does not match development build '$BuildVersion'."
}

$hashLines = & powershell.exe -NoProfile -ExecutionPolicy Bypass -File `
    (Join-Path $PSScriptRoot "get_nml_resource_hashes.ps1") -NmlPath $resolvedNml
if ($LASTEXITCODE -ne 0) {
    throw "NML resource hash preflight failed."
}
foreach ($line in $hashLines) {
    if ($line -match "^([^=]+)=(.*)$") {
        [Environment]::SetEnvironmentVariable($matches[1], $matches[2], "Process")
    }
}
if ($env:HYPIC_RESOURCE_HASH_PREFLIGHT -ne "PASS") {
    throw "NML resource hash preflight did not report PASS."
}

$commit = (& git -C $repoRoot rev-parse HEAD).Trim()
[Environment]::SetEnvironmentVariable("HYPIC_BUILD_VERSION", $BuildVersion, "Process")
[Environment]::SetEnvironmentVariable("HYPIC_BUILD_TAG", "v$BuildVersion", "Process")
[Environment]::SetEnvironmentVariable("HYPIC_BUILD_COMMIT", $commit, "Process")
[Environment]::SetEnvironmentVariable(
    "HYPIC_EXE_SHA256",
    (Get-FileHash -LiteralPath $resolvedExe -Algorithm SHA256).Hash.ToLowerInvariant(),
    "Process"
)
[Environment]::SetEnvironmentVariable("HYPIC_MANIFEST_SHA256", ("a" * 64), "Process")
[Environment]::SetEnvironmentVariable("HYPIC_BUILD_TYPE", "development", "Process")
[Environment]::SetEnvironmentVariable("HYPIC_CASE_NAME", $caseName, "Process")
[Environment]::SetEnvironmentVariable(
    "HYPIC_NML_SHA256",
    (Get-FileHash -LiteralPath $resolvedNml -Algorithm SHA256).Hash.ToLowerInvariant(),
    "Process"
)

foreach ($setting in @{
    OMP_NUM_THREADS = "24"
    MKL_NUM_THREADS = "1"
    OMP_DYNAMIC = "FALSE"
    MKL_DYNAMIC = "FALSE"
    OMP_PROC_BIND = "close"
    OMP_PLACES = "cores"
    KMP_BLOCKTIME = "0"
}.GetEnumerator()) {
    [Environment]::SetEnvironmentVariable($setting.Key, $setting.Value, "Process")
}

$setvars = "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
if (-not (Test-Path -LiteralPath $setvars)) {
    throw "Intel oneAPI setvars.bat not found: $setvars"
}
$command = 'call "' + $setvars + '" >nul 2>&1 && "' + $resolvedExe + '" "' + $resolvedNml + '"'
& $env:ComSpec /d /s /c $command
exit $LASTEXITCODE
