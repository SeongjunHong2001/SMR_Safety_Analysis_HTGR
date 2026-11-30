param(
    [string]$DocumentPath = "$PSScriptRoot/../docs/code_guide/HTGR_코드_구조_및_실행흐름_설명서.docx"
)
$ErrorActionPreference = 'Stop'
$source = (Resolve-Path -LiteralPath $DocumentPath).Path
$renderFolder = Join-Path (Split-Path -Parent $source) 'render'
New-Item -ItemType Directory -Path $renderFolder -Force | Out-Null
$pdfPath = Join-Path $renderFolder (([IO.Path]::GetFileNameWithoutExtension($source)) + '.pdf')
$word = $null
$document = $null
try {
    $word = New-Object -ComObject Word.Application
    $word.Visible = $false
    $word.DisplayAlerts = 0
    $document = $word.Documents.Open($source, $false, $false)
    Write-Output 'Opened document.'
    $document.Repaginate()
    $null = $document.Fields.Update()
    $document.Repaginate()
    $null = $document.Fields.Update()
    $document.Save()
    $pageCount = [int]$document.ComputeStatistics(2)
    Write-Output "Updated page fields: $pageCount pages."
    $rows = @()
    for ($ti = 1; $ti -le $document.Tables.Count; $ti++) {
        $table = $document.Tables.Item($ti)
        for ($ri = 1; $ri -le $table.Rows.Count; $ri++) {
            $row = $table.Rows.Item($ri)
            $first = $document.Range($row.Range.Start, $row.Range.Start + 1)
            $last = $document.Range($row.Range.End - 2, $row.Range.End - 1)
            $bottom = [double]$last.Information(6)
            $setup = $last.Sections.Item(1).PageSetup
            $limit = [double]$setup.PageHeight - [double]$setup.BottomMargin
            $rows += [PSCustomObject]@{
                table = $ti; row = $ri
                label = ($row.Cells.Item(1).Range.Text -replace '[\r\a]+', ' ').Trim()
                start_page = [int]$first.Information(3)
                end_page = [int]$last.Information(3)
                bottom_pt = [Math]::Round($bottom, 2)
                bottom_limit_pt = [Math]::Round($limit, 2)
            }
        }
    }
    $headings = @()
    foreach ($mark in $document.Bookmarks) {
        if ($mark.Name -notlike '_*') {
            $range = $document.Range($mark.Range.Start, $mark.Range.Start + 1)
            $headings += [PSCustomObject]@{
                text = $mark.Name
                page = [int]$range.Information(3)
                y_pt = [Math]::Round([double]$range.Information(6), 2)
            }
        }
    }
    Write-Output "Checked table rows: $($rows.Count)."
    $split = @($rows | Where-Object { $_.start_page -ne $_.end_page })
    $overflow = @($rows | Where-Object { $_.bottom_pt -gt $_.bottom_limit_pt })
    $document.ExportAsFixedFormat($pdfPath, 17)
    Write-Output "Exported PDF: $pdfPath"
    $document.Close(0)
    $document = $null
    $word.Quit(0)
    $word = $null
    $audit = [PSCustomObject]@{
        document = $source
        pages = $pageCount
        document_sha256 = (Get-FileHash -LiteralPath $source -Algorithm SHA256).Hash.ToLowerInvariant()
        table_rows = $rows.Count
        split_rows = $split
        overflow_rows = $overflow
        headings = $headings
        rows = $rows
    }
    $audit | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $renderFolder 'pagination.json') -Encoding utf8
    $manifestPath = Join-Path (Split-Path -Parent $source) 'code_guide_manifest.json'
    if (Test-Path -LiteralPath $manifestPath) {
        $manifest = Get-Content -Raw -Encoding UTF8 -LiteralPath $manifestPath | ConvertFrom-Json
        $manifest.document_sha256 = $audit.document_sha256
        $manifest | ConvertTo-Json -Depth 14 | Set-Content -LiteralPath $manifestPath -Encoding utf8
    }
    Write-Output "Pages: $($audit.pages); table rows: $($rows.Count); split rows: $($split.Count); overflow rows: $($overflow.Count)"
    if ($split.Count) { $split | Format-Table -AutoSize }
    if ($overflow.Count) { $overflow | Format-Table -AutoSize }
    if ($split.Count -or $overflow.Count) { throw 'Document pagination needs correction.' }
} catch {
    Write-Output $_.Exception.Message
    throw
} finally {
    if ($null -ne $document) {
        try { $document.Close(0) } catch { Write-Warning $_.Exception.Message }
    }
    if ($null -ne $word) {
        try { $word.Quit(0) } catch { Write-Warning $_.Exception.Message }
    }
}
