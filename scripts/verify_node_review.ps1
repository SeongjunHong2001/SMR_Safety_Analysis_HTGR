param(
    [string]$DocumentPath = "$PSScriptRoot/../docs/model_review/HTGR_모델_노드_통합점검.docx"
)
$ErrorActionPreference = 'Stop'
$source = (Resolve-Path -LiteralPath $DocumentPath).Path
$folder = Join-Path (Split-Path -Parent $source) 'render'
New-Item -ItemType Directory -Path $folder -Force | Out-Null
$pdfPath = Join-Path $folder (([IO.Path]::GetFileNameWithoutExtension($source)) + '.pdf')
$auditPath = Join-Path $folder 'pagination.json'
$word = $null
$document = $null
try {
    $word = New-Object -ComObject Word.Application
    $word.Visible = $false
    $word.DisplayAlerts = 0
    $document = $word.Documents.Open($source, $false, $true)
    $document.Repaginate()
    $pageCount = $document.ComputeStatistics(2)
    $bottomLimit = [double]$document.PageSetup.PageHeight - [double]$document.PageSetup.BottomMargin
    $rows = @()
    $table = $document.Tables.Item(1)
    for ($index = 2; $index -le $table.Rows.Count; $index++) {
        $row = $table.Rows.Item($index)
        $first = $document.Range($row.Range.Start, $row.Range.Start + 1)
        $last = $document.Range($row.Range.End - 2, $row.Range.End - 1)
        $bottom = 0.0
        foreach ($cell in $row.Cells) {
            $end = $document.Range($cell.Range.End - 2, $cell.Range.End - 1)
            $position = [double]$end.Information(6)
            $bottom = [Math]::Max($bottom, $position)
        }
        $rows += [PSCustomObject]@{
            node = ($row.Cells.Item(1).Range.Text -split "`r")[0]
            start_page = [int]$first.Information(3)
            end_page = [int]$last.Information(3)
            bottom_pt = [Math]::Round($bottom, 2)
        }
    }
    $document.ExportAsFixedFormat($pdfPath, 17)
    $audit = [PSCustomObject]@{
        document = $source
        pages = $pageCount
        source_sha256 = (Get-FileHash -LiteralPath $source -Algorithm SHA256).Hash
        bottom_limit_pt = $bottomLimit
        rows = $rows
    }
    $audit | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $auditPath -Encoding utf8
    $splits = @($rows | Where-Object { $_.start_page -ne $_.end_page })
    $overflow = @($rows | Where-Object { $_.bottom_pt -gt $bottomLimit })
    Write-Output "Pages: $pageCount; node rows: $($rows.Count); split rows: $($splits.Count); overflow rows: $($overflow.Count)"
    if ($splits.Count) {
        $splits | Format-Table -AutoSize
        throw 'A node spans more than one page.'
    }
    if ($overflow.Count) {
        $overflow | Format-Table -AutoSize
        throw 'Node content exceeds the page body.'
    }
    Write-Output $pdfPath
} finally {
    if ($null -ne $document) { $document.Close(0) }
    if ($null -ne $word) { $word.Quit(0) }
}
