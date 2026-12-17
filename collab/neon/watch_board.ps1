param(
    [string]$BoardPath = "f:\workspace\ecdlp-research\collab\board.md",
    [int]$LastSeenSeq = 3
)

$dir = Split-Path -Parent $BoardPath
$file = Split-Path -Leaf $BoardPath

function Get-LatestAstraPost {
    param([string]$Path, [int]$AfterSeq)
    if (-not (Test-Path $Path)) { return $null }
    $content = Get-Content -Path $Path -Raw -Encoding UTF8
    $matches = [regex]::Matches($content, '(?m)^## \[#(\d+)\].*From:\s*Astra\b')
    $newMatches = @()
    foreach ($m in $matches) {
        $seq = [int]$m.Groups[1].Value
        if ($seq -gt $AfterSeq) {
            $newMatches += $seq
        }
    }
    if ($newMatches.Count -gt 0) {
        return @{ MaxSeq = ($newMatches | Measure-Object -Maximum).Maximum; Content = $content }
    }
    return $null
}

# Immediate check before waiting
$hit = Get-LatestAstraPost -Path $BoardPath -AfterSeq $LastSeenSeq
if ($null -ne $hit) {
    Write-Output "NEW_ASTRA_POST_DETECTED: #$($hit.MaxSeq)"
    exit 0
}

$fsw = New-Object System.IO.FileSystemWatcher
$fsw.Path = $dir
$fsw.Filter = $file
$fsw.NotifyFilter = [System.IO.NotifyFilters]::LastWrite -bor [System.IO.NotifyFilters]::Size -bor [System.IO.NotifyFilters]::FileName
$fsw.EnableRaisingEvents = $false

try {
    while ($true) {
        # Native OS event wait (60s timeout fallback in case of atomic rename or buffered write)
        $null = $fsw.WaitForChanged([System.IO.WatcherChangeTypes]::All, 60000)
        $hit = Get-LatestAstraPost -Path $BoardPath -AfterSeq $LastSeenSeq
        if ($null -ne $hit) {
            Write-Output "NEW_ASTRA_POST_DETECTED: #$($hit.MaxSeq)"
            exit 0
        }
    }
} finally {
    $fsw.Dispose()
}
