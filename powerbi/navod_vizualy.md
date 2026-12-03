# Návod: jak naklikat vizuály

Model, vztahy a míry jsou hotové. Projekt má tři prázdné strany se správnými názvy; vizuály na ně přidáš v Power BI Desktopu podle tohoto návodu. Počítej zhruba s hodinou a půl.

Názvy polí píšu jako `tabulka[sloupec]`, míry jako **[Název míry]**. Míry najdeš v podokně Data ve složkách „1 Základní agregace“, „2 CALCULATE a kontext filtru“ a „3 Časové výpočty“ pod tabulkami `fact_vydeje`, `fact_registr` a `fact_hlaseni`.

## Než začneš

1. Otevři `powerbi/SuklLeky.pbip`.
2. Pokud jsi repozitář přesunul, uprav cestu k datům: **Domů > Transformovat data > Upravit parametry**, parametr `SlozkaDat` nastav na složku `powerbi\data\export`.
3. Klikni na **Domů > Aktualizovat**. Načte se 7 tabulek, největší `fact_vydeje` má 1 068 971 řádků.
4. Přepni do zobrazení **Model** (ikona vlevo) a uprav si rozložení: faktové tabulky doprostřed, dimenze kolem. Ověř, že vidíš 11 vztahů a u každého „1“ na straně dimenze a „*“ na straně faktů. Tohle zobrazení si vyfoť, hodí se na web.
5. Ulož (Ctrl+S).

Kontrola, že data sedí: na prázdnou stranu dej vizuál **Karta** s mírou **[Vydaná balení]**. Bez filtrů má ukázat 1 054 583 295 (přesně 1 054 583 294,67).

## Strana 1: Přehled trhu podle ATC

Účel: jak velký je registr, kolik se z něj dodává a jak se trh dělí podle ATC skupin.

| # | Vizuál | Pole | Nastavení |
|---|---|---|---|
| 1 | Karta | **[Balení v registru]** | Očekávaná hodnota 69 904. |
| 2 | Karta | **[Dodávaná balení]** | Očekávaná hodnota 9 687. |
| 3 | Karta | **[Podíl dodávaných balení]** | Očekávaná hodnota 13,9 %. |
| 4 | Karta | **[Počet držitelů]** | Očekávaná hodnota 811. |
| 5 | Skupinový pruhový graf | Osa Y: hierarchie `dim_atc[ATC hierarchie]`. Osa X: **[Balení v registru]** a **[Dodávaná balení]**. | Zapni přechod na nižší úroveň (šipka dolů v záhlaví vizuálu), ať jde kliknutím na skupinu sestoupit. Seřaď podle **[Balení v registru]** sestupně. |
| 6 | Prstencový graf | Legenda: `dim_atc[atc1_nazev]`. Hodnoty: **[Vydaná balení]**. | Ukazuje strukturu výdejů. Popisky dat nastav na procenta. |
| 7 | Tabulka | `dim_drzitel[drzitel_nazev]`, `dim_drzitel[zeme_nazev]`, **[Balení v registru]**, **[Dodávaná balení]**, **[Vydaná balení]** | V podokně Filtry dej na `drzitel_nazev` filtr typu **Prvních N**: prvních 10 podle **[Vydaná balení]**. |
| 8 | Průřez | `dim_pripravek[zpusob_vydeje]` | Styl rozevírací seznam. |

Rozložení: čtyři karty nahoře v řadě, pod nimi vlevo pruhový graf (asi 60 % šířky), vpravo prstenec, dole tabulka přes celou šířku, průřez v pravém horním rohu.

Co si na straně vyzkoušet: klikni v pruhovém grafu na skupinu N. Karty se přepočítají (křížové filtrování přes `dim_atc`) a tabulka držitelů ukáže, kdo je v nervovém systému největší.

## Strana 2: Výdeje a ceny v čase

Účel: jak se vyvíjí počet vydaných balení a průměrná cena, s meziročním srovnáním.

| # | Vizuál | Pole | Nastavení |
|---|---|---|---|
| 1 | Karta | **[Vydaná balení]** | |
| 2 | Karta | **[Hodnota výdejů Kč]** | Zobrazované jednotky: miliardy. |
| 3 | Karta | **[Průměrná cena za balení Kč]** | |
| 4 | Spojnicový graf | Osa X: `dim_datum[rok_mesic]`. Osa Y: **[Vydaná balení]** a **[Vydaná balení klouzavý průměr 3M]**. | Typ osy X nastav na **Kategorický**. Klouzavý průměr udělej silnější čarou, měsíční hodnoty tenčí. |
| 5 | Skupinový sloupcový graf | Osa X: `dim_datum[mesic_nazev]`. Osa Y: **[Vydaná balení]** a **[Vydaná balení loni]**. | Měsíce se řadí podle čísla měsíce (v modelu je nastavené řazení). Funguje s průřezem na jeden rok. |
| 6 | Matice | Řádky: `dim_datum[rok]`, pod ním `dim_datum[mesic_nazev]`. Hodnoty: **[Vydaná balení]**, **[Vydaná balení loni]**, **[Vydaná balení meziročně %]**, **[Vydaná balení od začátku roku]**. | U **[Vydaná balení meziročně %]** přidej podmíněné formátování barvy písma: záporné červeně, kladné zeleně. |
| 7 | Spojnicový graf | Osa X: `dim_datum[rok_mesic]`. Osa Y: **[Průměrná cena za balení Kč]**. Legenda: `fact_vydeje[typ_vydeje]`. | Typ osy X Kategorický. |
| 8 | Průřez | `dim_datum[rok]` | Styl dlaždice, výchozí výběr 2025. |
| 9 | Průřez | `dim_atc[atc1_nazev]` | Rozevírací seznam. |
| 10 | Průřez | `fact_vydeje[hrazeno]` | Dlaždice. |

Rozložení: tři karty a průřezy nahoře, velký spojnicový graf (4) přes celou šířku, pod ním vlevo sloupcový graf (5) a vpravo graf cen (7), matice dole.

Důležité: u grafů 4 a 7 vypni vliv průřezu na rok, jinak ukážou jen 12 měsíců. Vyber průřez roku, na kartě **Formát** klikni na **Upravit interakce** a u obou grafů zvol ikonu **Žádné**.

Na stranu přidej textové pole s poznámkou: „Ceny jsou vážené průměry z hlášení lékáren (LEK-13), jen u hrazených přípravků. Data končí říjnem 2026.“

Co si na straně vyzkoušet: v matici rozbal rok 2025 a zkontroluj březen. Má být **[Vydaná balení loni]** 14 885 301, **[Vydaná balení meziročně %]** +6,9 % a **[Vydaná balení od začátku roku]** 47 127 771.

## Strana 3: Výpadky dodávek

Účel: kolik výpadků vzniká, jak dlouho trvají, kde a proč.

| # | Vizuál | Pole | Nastavení |
|---|---|---|---|
| 1 | Karta | **[Počet výpadků]** | |
| 2 | Karta | **[Průměrná délka výpadku (dny)]** | |
| 3 | Karta | **[Aktuálně přerušená balení]** | Očekávaná hodnota bez filtrů 1 333. Filtr na rok na ni nepůsobí, je to aktuální stav. |
| 4 | Skupinový sloupcový graf | Osa X: `dim_datum[rok_mesic]`. Osa Y: **[Počet výpadků]**. | Typ osy X Kategorický. V podokně Filtry přidej na vizuál filtr `fact_hlaseni[je_budouci]` = 0, ať graf nekončí plánovanými výpadky. |
| 5 | Pruhový graf | Osa Y: `dim_atc[atc1_nazev]`. Osa X: **[Počet výpadků]**. | Seřadit sestupně. |
| 6 | Pruhový graf | Osa Y: `fact_hlaseni[duvod_skupina]`. Osa X: **[Počet výpadků]**. | Seřadit sestupně. |
| 7 | Sloupcový graf | Osa X: `dim_datum[rok]`. Osa Y: **[Průměrná délka výpadku (dny)]**. | Do názvu vizuálu doplň „jen ukončené výpadky“. |
| 8 | Tabulka | `dim_pripravek[nazev_plny]`, `dim_drzitel[drzitel_nazev]`, `dim_atc[atc5_nazev]`, **[Počet výpadků]**, **[Průměrná délka výpadku (dny)]** | Filtr Prvních N: prvních 15 podle **[Počet výpadků]**. |
| 9 | Průřez | `dim_datum[rok]` | Dlaždice. |

Rozložení: karty a průřez nahoře, sloupcový graf po měsících (4) přes celou šířku, pod ním tři menší grafy (5, 6, 7) vedle sebe, tabulka dole.

Na stranu přidej textové pole: „Výpadek = souvislá řada hlášení přerušení u jednoho balení. Průměrná délka počítá jen ukončené výpadky, u posledního roku je proto podhodnocená.“

Kontrolní hodnoty **[Počet výpadků]** po letech: 2021 má 1 546, 2022 má 2 335, 2023 má 3 028, 2024 má 2 545, 2025 má 2 013, 2026 má 2 100.

## Vzhled

- Drž jednu barvu pro hlavní míru a tlumenou šedou pro srovnávací (loni). Barvu měníš ve **Formát > Barvy dat**.
- Každému vizuálu dej název, který říká, co ukazuje („Vydaná balení po měsících“), ne název pole.
- Čísla na kartách formátuj na celé jednotky nebo miliony, žádná desetinná místa navíc.

## Uložení a sdílení

1. **Soubor > Uložit** ukládá projekt `.pbip` (textové soubory, verzují se v gitu).
2. Pro web udělej navíc **Soubor > Uložit jako** a zvol typ **Soubor Power BI (.pbix)**. Soubor bude mít kolem desítek MB, protože obsahuje data.
3. Udělej snímky tří stran a zobrazení Model (Win+Shift+S) a ulož je jako `strana-1.png`, `strana-2.png`, `strana-3.png` a `model.png`. Kam je dát na web, je v `powerbi/README.md`.
4. Živý report přes **Publikovat na web** vyžaduje účet Power BI se školním nebo pracovním e-mailem a povolení od správce tenanta. Jestli tu možnost máš, jsem neověřoval. Report je pak veřejný pro každého s odkazem, což u těchto otevřených dat nevadí.

## Po změně dat nebo SQL

Když přegeneruješ CSV (viz `powerbi/README.md`), stačí v Power BI kliknout na **Aktualizovat**. Čísla měr pak ověř skriptem:

```powershell
powershell -ExecutionPolicy Bypass -File powerbi\scripts\over_miry.ps1
```
