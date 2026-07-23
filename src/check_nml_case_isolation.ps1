[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [string]$NmlPath,

    [Parameter(Mandatory = $true)]
    [string]$CaseName,

    [switch]$RequireNewOutput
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

try {
    $resolvedNml = (Resolve-Path -LiteralPath $NmlPath).Path
    if ([IO.Path]::GetFileNameWithoutExtension($resolvedNml) -cne $CaseName) {
        throw "NML filename does not match case name: $resolvedNml versus $CaseName."
    }
    $cleanText = Remove-NmlComments -Text (Get-Content -LiteralPath $resolvedNml -Raw)
    $nmlDirectory = Split-Path -Parent $resolvedNml
    $dataRoot = Split-Path -Parent $nmlDirectory
    $expected = [IO.Path]::GetFullPath((Join-Path $dataRoot $CaseName)).TrimEnd('\', '/')

    $values = @{}
    foreach ($key in @('outputDir', 'replayFieldDir', 'replayTrajectoryDir')) {
        $actual = Get-SingleNmlPathValue -Text $cleanText -Key $key
        if (-not ($actual.EndsWith('\') -or $actual.EndsWith('/'))) {
            throw "$key must end with a path separator because Fortran appends filenames directly."
        }
        $normalized = [IO.Path]::GetFullPath($actual).TrimEnd('\', '/')
        if (-not [string]::Equals($normalized, $expected, [StringComparison]::OrdinalIgnoreCase)) {
            throw "$key mismatch: '$actual'; expected '$expected\'."
        }
        $values[$key] = $actual
    }

    if ($RequireNewOutput -and (Test-Path -LiteralPath $expected)) {
        throw "Output directory already exists and must not be reused: $expected"
    }
    Write-Host "PASS NML isolation: $CaseName -> $expected\"
    exit 0
}
catch {
    Write-Error $_
    exit 1
}
