[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [string]$NmlPath,

    [ValidatePattern('^[0-9a-fA-F]{40}$')]
    [string]$BuildCommit
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

function Remove-NmlComments {
    param([Parameter(Mandatory = $true)][string]$Text)

    $builder = [System.Text.StringBuilder]::new($Text.Length)
    [char]$quote = [char]0
    $index = 0
    while ($index -lt $Text.Length) {
        [char]$character = $Text[$index]
        if ($quote -eq [char]0) {
            if ($character -eq "'" -or $character -eq '"') {
                $quote = $character
                [void]$builder.Append($character)
            }
            elseif ($character -eq '!') {
                while ($index -lt $Text.Length -and $Text[$index] -ne "`n") {
                    $index++
                }
                if ($index -lt $Text.Length) {
                    [void]$builder.Append("`n")
                }
            }
            else {
                [void]$builder.Append($character)
            }
        }
        else {
            [void]$builder.Append($character)
            if ($character -eq $quote) {
                if ($index + 1 -lt $Text.Length -and $Text[$index + 1] -eq $quote) {
                    $index++
                    [void]$builder.Append($Text[$index])
                }
                else {
                    $quote = [char]0
                }
            }
        }
        $index++
    }
    return $builder.ToString()
}

function Get-SingleNmlPathValue {
    param(
        [Parameter(Mandatory = $true)][string]$Text,
        [Parameter(Mandatory = $true)][string]$Key
    )

    $escapedKey = [regex]::Escape($Key)
    $pattern = "(?im)\b$escapedKey\b\s*=\s*(?:'((?:''|[^'\r\n])*)'|`"((?:`"`"|[^`"\r\n])*)`"|([^,\s/&!]+))"
    $matches = [regex]::Matches($Text, $pattern)
    if ($matches.Count -ne 1) {
        throw "Expected exactly one $Key assignment; found $($matches.Count)."
    }
    $match = $matches[0]
    if ($match.Groups[1].Success) {
        return $match.Groups[1].Value.Replace("''", "'")
    }
    if ($match.Groups[2].Success) {
        return $match.Groups[2].Value.Replace('""', '"')
    }
    return $match.Groups[3].Value
}

function Get-SingleNmlIntegerValue {
    param(
        [Parameter(Mandatory = $true)][string]$Text,
        [Parameter(Mandatory = $true)][string]$Key
    )

    $escapedKey = [regex]::Escape($Key)
    $matches = [regex]::Matches($Text, "(?im)\b$escapedKey\b\s*=\s*([+-]?\d+)")
    if ($matches.Count -ne 1) {
        throw "Expected exactly one integer $Key assignment; found $($matches.Count)."
    }
    return [int]$matches[0].Groups[1].Value
}

function Assert-B0Shape {
    param(
        [Parameter(Mandatory = $true)][string]$Path,
        [Parameter(Mandatory = $true)][int]$Nr,
        [Parameter(Mandatory = $true)][int]$Nz
    )

    $lines = @(Get-Content -LiteralPath $Path | Where-Object { $_.Trim().Length -gt 0 })
    $expectedLines = 2 * $Nz
    if ($lines.Count -ne $expectedLines) {
        throw "B0 resource shape mismatch: expected $expectedLines nonempty rows, found $($lines.Count): $Path"
    }
    $numberStyle = [Globalization.NumberStyles]::Float
    $culture = [Globalization.CultureInfo]::InvariantCulture
    for ($row = 0; $row -lt $lines.Count; $row++) {
        $tokens = @($lines[$row] -split '\s+' | Where-Object { $_.Length -gt 0 })
        if ($tokens.Count -ne $Nr) {
            throw "B0 resource row $($row + 1) has $($tokens.Count) values; expected ${Nr}: $Path"
        }
        foreach ($token in $tokens) {
            [double]$value = 0.0
            $normalized = $token.Replace('D', 'E').Replace('d', 'e')
            if (-not [double]::TryParse($normalized, $numberStyle, $culture, [ref]$value) -or
                [double]::IsNaN($value) -or [double]::IsInfinity($value)) {
                throw "B0 resource row $($row + 1) contains a non-finite or invalid value '$token': $Path"
            }
        }
    }
}

try {
    $resolvedNml = (Resolve-Path -LiteralPath $NmlPath).Path
    $cleanText = Remove-NmlComments -Text (Get-Content -LiteralPath $resolvedNml -Raw)
    $nr = Get-SingleNmlIntegerValue -Text $cleanText -Key 'nr'
    $nz = Get-SingleNmlIntegerValue -Text $cleanText -Key 'nz'
    $b0Mode = Get-SingleNmlIntegerValue -Text $cleanText -Key 'i_switch_B0'
    $resources = [ordered]@{
        HYPIC_B0_RESOURCE_SHA256 = 'b0Dir'
        HYPIC_KAP_RESOURCE_SHA256 = 'kapDir'
        HYPIC_PLASMA_LOAD_RESOURCE_SHA256 = 'plasmaLoadDir'
    }
    foreach ($entry in $resources.GetEnumerator()) {
        $resourcePath = Get-SingleNmlPathValue -Text $cleanText -Key $entry.Value
        $resolvedResource = (Resolve-Path -LiteralPath $resourcePath).Path
        if (-not (Test-Path -LiteralPath $resolvedResource -PathType Leaf)) {
            throw "$($entry.Value) is not a regular file: $resolvedResource"
        }
        if ($entry.Value -eq 'b0Dir' -and $b0Mode -eq 2) {
            Assert-B0Shape -Path $resolvedResource -Nr $nr -Nz $nz
        }
        $hash = (Get-FileHash -LiteralPath $resolvedResource -Algorithm SHA256).Hash.ToLowerInvariant()
        Write-Output "$($entry.Key)=$hash"
    }
    $solverType = 0
    $physicsLevel = 0
    $solverMatches = [regex]::Matches($cleanText, '(?im)\bsolverType\b\s*=\s*([+-]?\d+)')
    $levelMatches = [regex]::Matches($cleanText, '(?im)\bquanboPhysicsLevel\b\s*=\s*([+-]?\d+)')
    if ($solverMatches.Count -gt 1 -or $levelMatches.Count -gt 1) {
        throw 'Expected at most one solverType and quanboPhysicsLevel assignment.'
    }
    if ($solverMatches.Count -eq 1) { $solverType = [int]$solverMatches[0].Groups[1].Value }
    if ($levelMatches.Count -eq 1) { $physicsLevel = [int]$levelMatches[0].Groups[1].Value }
    if ($solverType -eq 1 -and $physicsLevel -ge 1) {
        $useDefaultFit = $physicsLevel -eq 3 -and $cleanText -notmatch '(?im)\bquanboFitFile\b\s*='
        if ($useDefaultFit) {
            if (-not $BuildCommit) {
                throw 'Omitting quanboFitFile requires a tagged build with a bundled Level 3 fit.'
            }
            $repoRoot = Split-Path -Parent $PSScriptRoot
            $fitResource = 'examples/quanbo/paper_eplus_j8_h8_k2_1000.dat'
            $fitReference = '{0}:{1}' -f $BuildCommit, $fitResource
            $expectedFitBlob = & git -C $repoRoot rev-parse --verify --quiet $fitReference
            if ($LASTEXITCODE -ne 0) {
                throw 'This tagged build requires an explicit quanboFitFile.'
            }
            $fitPath = Join-Path $repoRoot $fitResource
        }
        else {
            $fitPath = Get-SingleNmlPathValue -Text $cleanText -Key 'quanboFitFile'
        }
        $resolvedFit = (Resolve-Path -LiteralPath $fitPath).Path
        if (-not (Test-Path -LiteralPath $resolvedFit -PathType Leaf)) {
            throw "quanboFitFile is not a regular file: $resolvedFit"
        }
        if ($useDefaultFit) {
            $actualFitBlob = & git -C $repoRoot hash-object --no-filters -- $resolvedFit
            if ($LASTEXITCODE -ne 0 -or $actualFitBlob -ne $expectedFitBlob) {
                throw 'The bundled Level 3 fit does not match the tagged build.'
            }
            Write-Output "HYPIC_QUANBO_LEVEL3_DEFAULT_FIT_PATH=$resolvedFit"
        }
        $fitHash = (Get-FileHash -LiteralPath $resolvedFit -Algorithm SHA256).Hash.ToLowerInvariant()
        Write-Output "HYPIC_QUANBO_FIT_SHA256=$fitHash"
    }
    $electronLandau = 0
    $electronMatches = [regex]::Matches(
        $cleanText,
        '(?im)\biswitch_electron_landau\b\s*=\s*([+-]?\d+)'
    )
    if ($electronMatches.Count -gt 1) {
        throw 'Expected at most one iswitch_electron_landau assignment.'
    }
    if ($electronMatches.Count -eq 1) {
        $electronLandau = [int]$electronMatches[0].Groups[1].Value
    }
    if ($solverType -eq 1 -and $physicsLevel -eq 2 -and $electronLandau -eq 1) {
        $electronFitPath = Get-SingleNmlPathValue -Text $cleanText -Key 'quanboElectronLandauFitFile'
        $resolvedElectronFit = (Resolve-Path -LiteralPath $electronFitPath).Path
        if (-not (Test-Path -LiteralPath $resolvedElectronFit -PathType Leaf)) {
            throw "quanboElectronLandauFitFile is not a regular file: $resolvedElectronFit"
        }
        $electronFitHash = (Get-FileHash -LiteralPath $resolvedElectronFit -Algorithm SHA256).Hash.ToLowerInvariant()
        Write-Output "HYPIC_QUANBO_ELECTRON_FIT_SHA256=$electronFitHash"
    }
    $overrideMatches = [regex]::Matches(
        $cleanText,
        '(?im)\bdev_fdfd_moment_override\b\s*=\s*([+-]?\d+)'
    )
    if ($overrideMatches.Count -gt 1) {
        throw "Expected at most one dev_fdfd_moment_override assignment; found $($overrideMatches.Count)."
    }
    $overrideEnabled = $overrideMatches.Count -eq 1 -and [int]$overrideMatches[0].Groups[1].Value -eq 1
    if ($overrideEnabled) {
        $snapshotResources = [ordered]@{
            HYPIC_DEV_FDFD_DENSITY_SNAPSHOT_SHA256 = 'dev_fdfd_density_snapshot'
            HYPIC_DEV_FDFD_TEMPERATURE_SNAPSHOT_SHA256 = 'dev_fdfd_temperature_snapshot'
            HYPIC_DEV_FDFD_VELOCITY_SNAPSHOT_SHA256 = 'dev_fdfd_velocity_snapshot'
        }
        foreach ($entry in $snapshotResources.GetEnumerator()) {
            $resourcePath = Get-SingleNmlPathValue -Text $cleanText -Key $entry.Value
            $resolvedResource = (Resolve-Path -LiteralPath $resourcePath).Path
            if (-not (Test-Path -LiteralPath $resolvedResource -PathType Leaf)) {
                throw "$($entry.Value) is not a regular file: $resolvedResource"
            }
            $hash = (Get-FileHash -LiteralPath $resolvedResource -Algorithm SHA256).Hash.ToLowerInvariant()
            Write-Output "$($entry.Key)=$hash"
        }
    }
    Write-Output 'HYPIC_RESOURCE_HASH_PREFLIGHT=PASS'
    exit 0
}
catch {
    Write-Error $_
    exit 1
}
