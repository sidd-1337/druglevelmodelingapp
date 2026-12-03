# Léky v Česku: ukázka datové analytiky v Power BI

Report nad otevřenými daty SÚKL: co je v registru léčivých přípravků, kolik balení lékárny vydávají a jak často vypadávají dodávky. Ukázka pokrývá celou cestu od surových souborů po ověřené míry.

| Krok | Nástroj | Kde |
|---|---|---|
| Stažení dat | Python | `scripts/stahni_data.py` |
| Načtení, čištění, hvězdicové schéma | PostgreSQL 16, CTE a window funkce | `sql/01` až `sql/05` |
| Kontroly kvality dat | SQL | `sql/kontroly_kvality.sql`, `kvalita_dat.md` |
| Datový model a míry | Power BI Project (TMDL), DAX, Power Query | `SuklLeky.pbip`, `measures.dax` |
| Ověření měr proti SQL | DAX, SQL, PowerShell | `overeni_mer.md`, `scripts/over_miry.ps1` |
| Dokumentace | Markdown | `metriky.md`, `navod_vizualy.md`, `vysvetleni.md` |

## Data

Zdroj: [otevřená data SÚKL](https://opendata.sukl.gov.cz), [podmínky užití](https://opendata.sukl.gov.cz/podminky-uziti-otevrenych-dat). Data jsou stažená 29. 11. 2026 a nejsou součástí repozitáře; skript je stáhne znovu.

| Datová sada | Obsah | Rozsah v ukázce |
|---|---|---|
| DLP, databáze léčivých přípravků | 69 904 balení, číselník ATC, organizace | snímek platný od 1. 12. 2026 |
| Hlášení o uvedení, přerušení, ukončení a obnovení dodávek | 84 566 hlášení držitelů | v modelu 2021 až 2026 |
| LEK-13, výdeje z lékáren | 1 068 971 řádků po měsících | leden 2021 až říjen 2026 |

Co v datech není: výše úhrad a doplatky pacientů. Ceny v LEK-13 jsou vážené průměry z hlášení lékáren a jen u hrazených přípravků.

## Datový model

```mermaid
erDiagram
    dim_datum ||--o{ fact_vydeje : datum
    dim_datum ||--o{ fact_hlaseni : datum
    dim_pripravek ||--o{ fact_vydeje : kod_sukl
    dim_pripravek ||--o{ fact_hlaseni : kod_sukl
    dim_pripravek ||--o{ fact_registr : kod_sukl
    dim_atc ||--o{ fact_vydeje : atc_kod
    dim_atc ||--o{ fact_hlaseni : atc_kod
    dim_atc ||--o{ fact_registr : atc_kod
    dim_drzitel ||--o{ fact_vydeje : drzitel_key
    dim_drzitel ||--o{ fact_hlaseni : drzitel_key
    dim_drzitel ||--o{ fact_registr : drzitel_key
```

| Tabulka | Zrno (jeden řádek) | Řádků |
|---|---|---:|
| `fact_vydeje` | měsíc, balení, typ výdeje | 1 068 971 |
| `fact_hlaseni` | jedno hlášení o dodávkách | 39 666 |
| `fact_registr` | jedno balení v registru ke dni snímku | 69 904 |
| `dim_datum` | den, roky 2021 až 2026 | 2 191 |
| `dim_pripravek` | balení (kód SÚKL) | 81 917 |
| `dim_atc` | kód ATC s nadřazenými úrovněmi | 7 034 |
| `dim_drzitel` | držitel registrace (zkratka a země) | 3 617 |

## Strany reportu

1. **Přehled trhu podle ATC**: velikost registru, podíl dodávaných balení, struktura výdejů, největší držitelé.
2. **Výdeje a ceny v čase**: měsíční výdeje s klouzavým průměrem, meziroční změna, kumulace od začátku roku, průměrná cena.
3. **Výpadky dodávek**: počet a délka výpadků, ATC skupiny a důvody, aktuálně přerušená balení.

Vizuály se přidávají v Power BI Desktopu podle `navod_vizualy.md`.

## Jak to postavit znovu

Potřebuješ Docker, Python 3.11 a Power BI Desktop. Příkazy se pouštějí z kořene repozitáře.

Stažení dat (asi 200 MB po rozbalení):

```powershell
python powerbi\scripts\stahni_data.py
```

Spuštění databáze. Je to samostatný kontejner na portu 5434 a s aplikací v kořeni repozitáře nemá nic společného:

```powershell
docker compose -f powerbi\docker-compose.yml up -d
```

Načtení, transformace a export do `powerbi/data/export`:

```powershell
foreach ($s in '01_raw_nacteni','02_staging','03_dimenze','04_fakta','05_export') { docker exec sukl-powerbi-db psql -U sukl -d sukl -v ON_ERROR_STOP=1 -q -f /sql/$s.sql }
```

Kontroly kvality:

```powershell
docker exec sukl-powerbi-db psql -U sukl -d sukl -f /sql/kontroly_kvality.sql
```

Pak otevři `powerbi\SuklLeky.pbip`, v **Transformovat data > Upravit parametry** nastav `SlozkaDat` na svou cestu k `powerbi\data\export` a klikni na **Aktualizovat**.

Ověření měr proti SQL (Power BI musí mít projekt otevřený):

```powershell
powershell -ExecutionPolicy Bypass -File powerbi\scripts\over_miry.ps1
```

## Soubory

```
powerbi/
├── SuklLeky.pbip                  projekt Power BI (otevírá se tímhle souborem)
├── SuklLeky.SemanticModel/        model v TMDL: tabulky, vztahy, míry, dotazy Power Query
├── SuklLeky.Report/               report se třemi stranami
├── measures.dax                   všech 15 měr v jednom souboru
├── kontrolni_dotazy.dax           kontrolní dotazy v DAX
├── sql/
│   ├── 01_raw_nacteni.sql         CSV do schématu raw
│   ├── 02_staging.sql             typy a čištění
│   ├── 03_dimenze.sql             dimenze včetně kalendáře
│   ├── 04_fakta.sql               faktové tabulky
│   ├── 05_export.sql              export do CSV
│   ├── kontroly_kvality.sql       duplicity, chybějící hodnoty, osiřelé klíče, zdroje
│   └── kontrolni_dotazy.sql       kontrolní dotaz ke každé míře
├── scripts/
│   ├── stahni_data.py             stažení dat SÚKL
│   └── over_miry.ps1              porovnání měr v Power BI se SQL
├── kvalita_dat.md                 co kontroly našly
├── metriky.md                     slovník metrik
├── overeni_mer.md                 kontrolní dotaz a výsledek ke každé míře
├── navod_vizualy.md               jak naklikat vizuály
├── vysvetleni.md                  rozbor měr a otázky k pohovoru
├── docker-compose.yml             lokální PostgreSQL
└── data/                          stažená a exportovaná data (není v gitu)
```

## Omezení

- Registr je jen aktuální snímek. Historické výdeje se řadí podle dnešního ATC a držitele.
- Data výdejů končí říjnem 2026, meziroční srovnání celého roku 2026 proto nedává smysl.
- Průměrná délka výpadku počítá jen ukončené výpadky.
- Podrobnosti jsou v `kvalita_dat.md`.
