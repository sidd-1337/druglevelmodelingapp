# over_miry.ps1
# Porovná výsledky měr v Power BI (kontrolni_dotazy.dax) s kontrolními dotazy v SQL
# (sql/kontrolni_dotazy.sql) a vypíše, kde se shodují.
#
# Předpoklady:
#   * SuklLeky.pbip je otevřený v Power BI Desktopu a data jsou načtená,
#   * běží kontejner sukl-powerbi-db (docker compose -f powerbi/docker-compose.yml up -d).
#
# Použití:  powershell -ExecutionPolicy Bypass -File powerbi\scripts\over_miry.ps1
# Volitelně: -Port 52055 (jinak se port lokálního enginu najde sám), -Vystup cesta.csv

param(
    [int]$Port = 0,
    [string]$Vystup = ''
)

$ErrorActionPreference = 'Stop'
$koren = Split-Path -Parent $PSScriptRoot

# --- najdi Power BI Desktop a jeho knihovnu pro dotazy (ADOMD.NET) ---
$pbi = Get-Process PBIDesktop -ErrorAction SilentlyContinue | Where-Object { $_.MainWindowTitle -like 'SuklLeky*' } | Select-Object -First 1
if (-not $pbi) { throw 'Power BI Desktop s otevřeným SuklLeky.pbip neběží.' }
$bin = Split-Path -Parent $pbi.Path
[void][Reflection.Assembly]::LoadFrom((Join-Path $bin 'Microsoft.PowerBI.AdomdClient.dll'))

if ($Port -eq 0) {
    # msmdsrv.exe je podřízený proces Power BI Desktopu; poslouchá na náhodném lokálním portu
    $engine = Get-CimInstance Win32_Process -Filter "Name='msmdsrv.exe' AND ParentProcessId=$($pbi.Id)" | Select-Object -First 1
    if (-not $engine) { throw 'Nenašel jsem proces msmdsrv.exe patřící k Power BI Desktopu.' }
    $Port = (Get-NetTCPConnection -OwningProcess $engine.ProcessId -State Listen | Select-Object -First 1).LocalPort
}
Write-Host "Power BI engine: localhost:$Port"

# --- DAX ---
$dax = @{}
$text = Get-Content (Join-Path $koren 'kontrolni_dotazy.dax') -Raw -Encoding UTF8
$dotazy = ($text -split '(?m)^// --- .*$') | Select-Object -Skip 1
$conn = New-Object Microsoft.AnalysisServices.AdomdClient.AdomdConnection("Data Source=localhost:$Port")
$conn.Open()
try {
    foreach ($q in $dotazy) {
        $cmd = $conn.CreateCommand(); $cmd.CommandText = $q
        $r = $cmd.ExecuteReader()
        while ($r.Read()) {
            if ($r.IsDBNull(2)) { continue }
            $dax["$($r.GetValue(0))|$($r.GetValue(1))"] = [double]$r.GetValue(2)
        }
        $r.Close()
    }
} finally { $conn.Close() }

# --- SQL ---
$sql = @{}
$radky = docker exec -e PGCLIENTENCODING=UTF8 sukl-powerbi-db psql -U sukl -d sukl -q -f /sql/kontrolni_dotazy.sql
foreach ($radek in $radky) {
    $bajty = [Console]::OutputEncoding.GetBytes($radek)
    $radek = [Text.Encoding]::UTF8.GetString($bajty)
    $c = $radek -split '\|'
    if ($c.Count -ne 3 -or $c[2] -eq '') { continue }
    $sql["$($c[0])|$($c[1])"] = [double]::Parse($c[2], [Globalization.CultureInfo]::InvariantCulture)
}

# --- porovnání ---
$vysledky = foreach ($k in (@($dax.Keys) + @($sql.Keys) | Sort-Object -Unique)) {
    $d = $dax[$k]; $s = $sql[$k]
    $shoda = ($null -ne $d) -and ($null -ne $s) -and ([Math]::Abs($d - $s) -le 1e-9 * [Math]::Max([double]1, [Math]::Abs($s)))
    $casti = $k -split '\|'
    [pscustomobject]@{ kontrola = $casti[0]; klic = $casti[1]; dax = $d; sql = $s; shoda = $shoda }
}

$vysledky | Group-Object kontrola | ForEach-Object {
    [pscustomobject]@{
        kontrola      = $_.Name
        porovnano     = $_.Count
        shodne        = @($_.Group | Where-Object shoda).Count
        vysledek      = if (@($_.Group | Where-Object { -not $_.shoda }).Count -eq 0) { 'OK' } else { 'NESEDÍ' }
    }
} | Format-Table -AutoSize

$nesedi = @($vysledky | Where-Object { -not $_.shoda })
if ($nesedi.Count) { Write-Host 'Rozdíly:'; $nesedi | Format-Table -AutoSize }
if ($Vystup) { $vysledky | Export-Csv -Path $Vystup -NoTypeInformation -Encoding UTF8 }
Write-Host ("Celkem porovnáno {0} hodnot, shodných {1}." -f $vysledky.Count, ($vysledky.Count - $nesedi.Count))
if ($nesedi.Count) { exit 1 }
