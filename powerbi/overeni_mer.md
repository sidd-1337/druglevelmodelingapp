# Ověření měr proti SQL

Každá míra v modelu má kontrolní dotaz v SQL nad stejnými tabulkami (`sql/kontrolni_dotazy.sql`) a stejný řez spočítaný v Power BI (`kontrolni_dotazy.dax`). Skript `scripts/over_miry.ps1` oba výsledky porovná řádek po řádku.

Výsledek běhu 29. 11. 2026 proti modelu otevřenému v Power BI Desktopu 2.160: **porovnáno 347 hodnot, shodných 347**. Tolerance je relativních 10⁻⁹ (míry s dělením vracejí v DAX číslo s plovoucí čárkou, v SQL `numeric`).

| Míra | Řez | Porovnaných hodnot | Shodných |
|---|---|---|---|
| Vydaná balení | po letech | 6 | 6 |
| Hodnota výdejů Kč | po letech | 6 | 6 |
| Balení v registru | celkem | 1 | 1 |
| Počet držitelů | celkem | 1 | 1 |
| Průměrná cena za balení Kč | po letech | 6 | 6 |
| Podíl ATC skupiny na výdejích | rok 2025, po hlavních ATC skupinách | 14 | 14 |
| Dodávaná balení | po hlavních ATC skupinách | 14 | 14 |
| Podíl dodávaných balení | po hlavních ATC skupinách | 14 | 14 |
| Aktuálně přerušená balení | po hlavních ATC skupinách | 13 | 13 |
| Počet výpadků | po letech | 6 | 6 |
| Průměrná délka výpadku (dny) | po letech | 6 | 6 |
| Vydaná balení loni | po měsících | 60 | 60 |
| Vydaná balení meziročně % | po měsících | 58 | 58 |
| Vydaná balení od začátku roku | po měsících | 72 | 72 |
| Vydaná balení klouzavý průměr 3M | po měsících | 70 | 70 |

Níže je u každé míry kontrolní dotaz a výsledek. U delších řezů je vypsaný výběr řádků; všechny hodnoty uloží skript s parametrem `-Vystup soubor.csv`.

## 01 Vydaná balení

Kontrolní dotaz v SQL:

```sql
-- 01 Vydaná balení, po letech
SELECT '01 Vydaná balení', d.rok::text, sum(f.pocet_baleni)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok], "v", [Vydaná balení] ),
    "kontrola", "01 Vydaná balení", "klic", dim_datum[rok] & "", "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021 | 169 501 955.09 | 169 501 955.09 | ano |
| 2022 | 172 798 855.45 | 172 798 855.45 | ano |
| 2023 | 176 528 957.11 | 176 528 957.11 | ano |
| 2024 | 183 921 288.48 | 183 921 288.48 | ano |
| 2025 | 189 476 361.68 | 189 476 361.68 | ano |
| 2026 | 162 355 876.86 | 162 355 876.86 | ano |

## 02 Hodnota výdejů Kč

Kontrolní dotaz v SQL:

```sql
-- 02 Hodnota výdejů Kč, po letech
SELECT '02 Hodnota výdejů Kč', d.rok::text, sum(f.hodnota_konecna_kc)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok], "v", [Hodnota výdejů Kč] ),
    "kontrola", "02 Hodnota výdejů Kč", "klic", dim_datum[rok] & "", "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021 | 64 640 484 099.10 | 64 640 484 099.10 | ano |
| 2022 | 69 452 352 718.85 | 69 452 352 718.85 | ano |
| 2023 | 77 760 191 422.21 | 77 760 191 422.21 | ano |
| 2024 | 85 815 595 738.34 | 85 815 595 738.34 | ano |
| 2025 | 96 156 052 744.68 | 96 156 052 744.68 | ano |
| 2026 | 79 753 814 259.89 | 79 753 814 259.89 | ano |

## 03 Balení v registru

Kontrolní dotaz v SQL:

```sql
-- 03 Balení v registru, celkem
SELECT '03 Balení v registru', 'celkem', count(*)
FROM dw.fact_registr;
```

Stejný řez v DAX:

```dax
EVALUATE
ROW ( "kontrola", "03 Balení v registru", "klic", "celkem", "hodnota", [Balení v registru] )
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| celkem | 69 904 | 69 904 | ano |

## 04 Počet držitelů

Kontrolní dotaz v SQL:

```sql
-- 04 Počet držitelů, celkem
SELECT '04 Počet držitelů', 'celkem', count(DISTINCT drzitel_key)
FROM dw.fact_registr;
```

Stejný řez v DAX:

```dax
EVALUATE
ROW ( "kontrola", "04 Počet držitelů", "klic", "celkem", "hodnota", [Počet držitelů] )
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| celkem | 811 | 811 | ano |

## 05 Průměrná cena za balení Kč

Kontrolní dotaz v SQL:

```sql
-- 05 Průměrná cena za balení Kč, po letech
-- vážený průměr: hodnota / počet balení, obojí jen z řádků, kde je cena známá
SELECT '05 Průměrná cena za balení Kč', d.rok::text,
       sum(f.hodnota_konecna_kc)
           / sum(f.pocet_baleni) FILTER (WHERE f.cena_konecna_s_dph IS NOT NULL)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok], "v", [Průměrná cena za balení Kč] ),
    "kontrola", "05 Průměrná cena za balení Kč", "klic", dim_datum[rok] & "", "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021 | 423.06 | 423.06 | ano |
| 2022 | 443.86 | 443.86 | ano |
| 2023 | 484.81 | 484.81 | ano |
| 2024 | 511.91 | 511.91 | ano |
| 2025 | 556.77 | 556.77 | ano |
| 2026 | 541.83 | 541.83 | ano |

## 06 Podíl ATC skupiny na výdejích

Kontrolní dotaz v SQL:

```sql
-- 06 Podíl ATC skupiny na výdejích, rok 2025, po hlavních ATC skupinách
-- window funkce: součet přes všechny skupiny vedle součtu jedné skupiny
SELECT '06 Podíl ATC skupiny na výdejích', a.atc1_kod,
       sum(f.pocet_baleni) / sum(sum(f.pocet_baleni)) OVER ()
FROM dw.fact_vydeje AS f
JOIN dw.dim_atc AS a ON a.atc_kod = f.atc_kod
WHERE f.datum >= date '2025-01-01' AND f.datum < date '2026-01-01'
GROUP BY a.atc1_kod;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS (
        dim_atc[atc1_kod],
        TREATAS ( { 2025 }, dim_datum[rok] ),
        "v", [Podíl ATC skupiny na výdejích]
    ),
    "kontrola", "06 Podíl ATC skupiny na výdejích", "klic", dim_atc[atc1_kod], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| A | 0.157505 | 0.157505 | ano |
| B | 0.057200 | 0.057200 | ano |
| C | 0.234932 | 0.234932 | ano |
| D | 0.028194 | 0.028194 | ano |
| G | 0.033038 | 0.033038 | ano |
| H | 0.033912 | 0.033912 | ano |
| J | 0.056330 | 0.056330 | ano |
| L | 0.016352 | 0.016352 | ano |
| M | 0.058596 | 0.058596 | ano |
| N | 0.190229 | 0.190229 | ano |
| P | 0.003215 | 0.003215 | ano |
| R | 0.081874 | 0.081874 | ano |
| S | 0.026981 | 0.026981 | ano |
| V | 0.021641 | 0.021641 | ano |

## 07 Dodávaná balení

Kontrolní dotaz v SQL:

```sql
-- 07 Dodávaná balení, po hlavních ATC skupinách
SELECT '07 Dodávaná balení', a.atc1_kod, count(*) FILTER (WHERE r.je_dodavan = 1)
FROM dw.fact_registr AS r
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
GROUP BY a.atc1_kod
HAVING count(*) FILTER (WHERE r.je_dodavan = 1) > 0;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_atc[atc1_kod], "v", [Dodávaná balení] ),
    "kontrola", "07 Dodávaná balení", "klic", dim_atc[atc1_kod], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| A | 839 | 839 | ano |
| B | 789 | 789 | ano |
| C | 1 186 | 1 186 | ano |
| D | 251 | 251 | ano |
| G | 613 | 613 | ano |
| H | 168 | 168 | ano |
| J | 568 | 568 | ano |
| L | 983 | 983 | ano |
| M | 331 | 331 | ano |
| N | 1 840 | 1 840 | ano |
| P | 18 | 18 | ano |
| R | 580 | 580 | ano |
| S | 200 | 200 | ano |
| V | 1 321 | 1 321 | ano |

## 08 Podíl dodávaných balení

Kontrolní dotaz v SQL:

```sql
-- 08 Podíl dodávaných balení, po hlavních ATC skupinách
SELECT '08 Podíl dodávaných balení', a.atc1_kod,
       (count(*) FILTER (WHERE r.je_dodavan = 1))::numeric / count(*)
FROM dw.fact_registr AS r
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
GROUP BY a.atc1_kod
HAVING count(*) FILTER (WHERE r.je_dodavan = 1) > 0;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_atc[atc1_kod], "v", [Podíl dodávaných balení] ),
    "kontrola", "08 Podíl dodávaných balení", "klic", dim_atc[atc1_kod], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| A | 0.097865 | 0.097865 | ano |
| B | 0.098391 | 0.098391 | ano |
| C | 0.108054 | 0.108054 | ano |
| D | 0.360115 | 0.360115 | ano |
| G | 0.184305 | 0.184305 | ano |
| H | 0.161383 | 0.161383 | ano |
| J | 0.174447 | 0.174447 | ano |
| L | 0.136206 | 0.136206 | ano |
| M | 0.158297 | 0.158297 | ano |
| N | 0.113342 | 0.113342 | ano |
| P | 0.339623 | 0.339623 | ano |
| R | 0.189728 | 0.189728 | ano |
| S | 0.363636 | 0.363636 | ano |
| V | 0.274408 | 0.274408 | ano |

## 09 Aktuálně přerušená balení

Kontrolní dotaz v SQL:

```sql
-- 09 Aktuálně přerušená balení, po hlavních ATC skupinách
SELECT '09 Aktuálně přerušená balení', a.atc1_kod, count(*)
FROM dw.fact_registr AS r
JOIN dw.dim_pripravek AS p ON p.kod_sukl = r.kod_sukl
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
WHERE p.stav_dodavek = 'Přerušeno'
GROUP BY a.atc1_kod;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_atc[atc1_kod], "v", [Aktuálně přerušená balení] ),
    "kontrola", "09 Aktuálně přerušená balení", "klic", dim_atc[atc1_kod], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| A | 104 | 104 | ano |
| B | 192 | 192 | ano |
| C | 154 | 154 | ano |
| D | 28 | 28 | ano |
| G | 53 | 53 | ano |
| H | 25 | 25 | ano |
| J | 58 | 58 | ano |
| L | 95 | 95 | ano |
| M | 54 | 54 | ano |
| N | 352 | 352 | ano |
| R | 44 | 44 | ano |
| S | 23 | 23 | ano |
| V | 151 | 151 | ano |

## 10 Počet výpadků

Kontrolní dotaz v SQL:

```sql
-- 10 Počet výpadků, po letech
SELECT '10 Počet výpadků', d.rok::text, count(*)
FROM dw.fact_hlaseni AS h
JOIN dw.dim_datum AS d ON d.datum = h.datum
WHERE h.je_zacatek_vypadku = 1
GROUP BY d.rok;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok], "v", [Počet výpadků] ),
    "kontrola", "10 Počet výpadků", "klic", dim_datum[rok] & "", "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021 | 1 546 | 1 546 | ano |
| 2022 | 2 335 | 2 335 | ano |
| 2023 | 3 028 | 3 028 | ano |
| 2024 | 2 545 | 2 545 | ano |
| 2025 | 2 013 | 2 013 | ano |
| 2026 | 2 100 | 2 100 | ano |

## 11 Průměrná délka výpadku (dny)

Kontrolní dotaz v SQL:

```sql
-- 11 Průměrná délka výpadku (dny), po letech
SELECT '11 Průměrná délka výpadku (dny)', d.rok::text, avg(h.delka_vypadku_dny)
FROM dw.fact_hlaseni AS h
JOIN dw.dim_datum AS d ON d.datum = h.datum
WHERE h.je_zacatek_vypadku = 1
GROUP BY d.rok;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok], "v", [Průměrná délka výpadku (dny)] ),
    "kontrola", "11 Průměrná délka výpadku (dny)", "klic", dim_datum[rok] & "", "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021 | 112.82 | 112.82 | ano |
| 2022 | 118.66 | 118.66 | ano |
| 2023 | 81.60 | 81.60 | ano |
| 2024 | 104.17 | 104.17 | ano |
| 2025 | 84.74 | 84.74 | ano |
| 2026 | 57.91 | 57.91 | ano |

## 12 Vydaná balení loni

Kontrolní dotaz v SQL:

```sql
-- 12 až 15 Časové výpočty, po měsících
-- Základ je kalendář (všech 72 měsíců), ne faktová tabulka: i měsíc bez výdejů
-- (listopad a prosinec 2026) má „loni“ a kumulaci od začátku roku, stejně jako v DAX.
WITH mesice AS (
    SELECT d.rok, d.rok_mesic, sum(f.pocet_baleni) AS baleni
    FROM (SELECT DISTINCT rok, rok_mesic, zacatek_mesice FROM dw.dim_datum) AS d
    LEFT JOIN dw.fact_vydeje AS f ON f.datum = d.zacatek_mesice
    GROUP BY d.rok, d.rok_mesic
),
vypocty AS (
    SELECT
        rok_mesic,
        baleni,
        lag(baleni, 12) OVER (ORDER BY rok_mesic)                       AS loni,
        sum(baleni) OVER (PARTITION BY rok ORDER BY rok_mesic)          AS od_zacatku_roku,
        avg(baleni) OVER (ORDER BY rok_mesic
                          ROWS BETWEEN 2 PRECEDING AND CURRENT ROW)     AS klouzavy_prumer_3m
    FROM mesice
)
SELECT '12 Vydaná balení loni', rok_mesic, loni
FROM vypocty WHERE loni IS NOT NULL
UNION ALL
SELECT '13 Vydaná balení meziročně %', rok_mesic, (baleni - loni) / loni
FROM vypocty WHERE loni IS NOT NULL AND baleni IS NOT NULL
UNION ALL
SELECT '14 Vydaná balení od začátku roku', rok_mesic, od_zacatku_roku
FROM vypocty WHERE od_zacatku_roku IS NOT NULL
UNION ALL
SELECT '15 Vydaná balení klouzavý průměr 3M', rok_mesic, klouzavy_prumer_3m
FROM vypocty WHERE baleni IS NOT NULL;
```

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok_mesic], "v", [Vydaná balení loni] ),
    "kontrola", "12 Vydaná balení loni", "klic", dim_datum[rok_mesic], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2022-01 | 13 486 140.55 | 13 486 140.55 | ano |
| 2023-06 | 15 872 982.65 | 15 872 982.65 | ano |
| 2024-12 | 14 044 321.94 | 14 044 321.94 | ano |
| 2025-03 | 14 885 300.66 | 14 885 300.66 | ano |
| 2026-01 | 16 682 944.90 | 16 682 944.90 | ano |
| 2026-10 | 16 927 765.37 | 16 927 765.37 | ano |
| 2026-11 | 16 182 615.95 | 16 182 615.95 | ano |
| 2026-12 | 17 020 383.05 | 17 020 383.05 | ano |

Vypsáno 8 z 60 porovnaných měsíců.

## 13 Vydaná balení meziročně %

Kontrolní dotaz v SQL je společný pro míry 12 až 15 (viz míra 12).

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok_mesic], "v", [Vydaná balení meziročně %] ),
    "kontrola", "13 Vydaná balení meziročně %", "klic", dim_datum[rok_mesic], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2022-01 | 0.027763 | 0.027763 | ano |
| 2023-06 | 0.023142 | 0.023142 | ano |
| 2024-12 | 0.066079 | 0.066079 | ano |
| 2025-03 | 0.069261 | 0.069261 | ano |
| 2026-01 | 0.016898 | 0.016898 | ano |
| 2026-10 | -0.038542 | -0.038542 | ano |

Vypsáno 6 z 58 porovnaných měsíců.

## 14 Vydaná balení od začátku roku

Kontrolní dotaz v SQL je společný pro míry 12 až 15 (viz míra 12).

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok_mesic], "v", [Vydaná balení od začátku roku] ),
    "kontrola", "14 Vydaná balení od začátku roku", "klic", dim_datum[rok_mesic], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021-01 | 13 486 140.55 | 13 486 140.55 | ano |
| 2021-03 | 42 212 062.48 | 42 212 062.48 | ano |
| 2022-01 | 13 860 554.66 | 13 860 554.66 | ano |
| 2023-06 | 92 110 592.77 | 92 110 592.77 | ano |
| 2024-12 | 183 921 288.48 | 183 921 288.48 | ano |
| 2025-03 | 47 127 770.52 | 47 127 770.52 | ano |
| 2026-01 | 16 964 846.87 | 16 964 846.87 | ano |
| 2026-10 | 162 355 876.86 | 162 355 876.86 | ano |
| 2026-11 | 162 355 876.86 | 162 355 876.86 | ano |
| 2026-12 | 162 355 876.86 | 162 355 876.86 | ano |

Vypsáno 10 z 72 porovnaných měsíců.

## 15 Vydaná balení klouzavý průměr 3M

Kontrolní dotaz v SQL je společný pro míry 12 až 15 (viz míra 12).

Stejný řez v DAX:

```dax
EVALUATE
SELECTCOLUMNS (
    SUMMARIZECOLUMNS ( dim_datum[rok_mesic], "v", [Vydaná balení klouzavý průměr 3M] ),
    "kontrola", "15 Vydaná balení klouzavý průměr 3M", "klic", dim_datum[rok_mesic], "hodnota", [v]
)
```

| Řez | Power BI (DAX) | SQL | Shoda |
|---|---:|---:|---|
| 2021-01 | 13 486 140.55 | 13 486 140.55 | ano |
| 2021-03 | 14 070 687.49 | 14 070 687.49 | ano |
| 2022-01 | 14 576 952.80 | 14 576 952.80 | ano |
| 2023-06 | 15 396 542.21 | 15 396 542.21 | ano |
| 2024-12 | 15 820 884.23 | 15 820 884.23 | ano |
| 2025-03 | 15 709 256.84 | 15 709 256.84 | ano |
| 2026-01 | 16 722 615.29 | 16 722 615.29 | ano |
| 2026-10 | 15 220 357.17 | 15 220 357.17 | ano |

Vypsáno 8 z 70 porovnaných měsíců.
