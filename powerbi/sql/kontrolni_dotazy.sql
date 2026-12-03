-- kontrolni_dotazy.sql
-- Ke každé míře v DAX jeden kontrolní dotaz v SQL nad stejnými tabulkami (schéma dw).
-- Každý dotaz vrací tři sloupce: kontrola (číslo a název míry), klic (rok, měsíc nebo
-- ATC skupina) a hodnota. Stejné řezy počítá soubor kontrolni_dotazy.dax v Power BI;
-- skript scripts/over_miry.ps1 oba výsledky porovná řádek po řádku.

\pset pager off
\pset format unaligned
\pset fieldsep '|'
\pset tuples_only on

-- 01 Vydaná balení, po letech
SELECT '01 Vydaná balení', d.rok::text, sum(f.pocet_baleni)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;

-- 02 Hodnota výdejů Kč, po letech
SELECT '02 Hodnota výdejů Kč', d.rok::text, sum(f.hodnota_konecna_kc)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;

-- 03 Balení v registru, celkem
SELECT '03 Balení v registru', 'celkem', count(*)
FROM dw.fact_registr;

-- 04 Počet držitelů, celkem
SELECT '04 Počet držitelů', 'celkem', count(DISTINCT drzitel_key)
FROM dw.fact_registr;

-- 05 Průměrná cena za balení Kč, po letech
-- vážený průměr: hodnota / počet balení, obojí jen z řádků, kde je cena známá
SELECT '05 Průměrná cena za balení Kč', d.rok::text,
       sum(f.hodnota_konecna_kc)
           / sum(f.pocet_baleni) FILTER (WHERE f.cena_konecna_s_dph IS NOT NULL)
FROM dw.fact_vydeje AS f
JOIN dw.dim_datum AS d ON d.datum = f.datum
GROUP BY d.rok;

-- 06 Podíl ATC skupiny na výdejích, rok 2025, po hlavních ATC skupinách
-- window funkce: součet přes všechny skupiny vedle součtu jedné skupiny
SELECT '06 Podíl ATC skupiny na výdejích', a.atc1_kod,
       sum(f.pocet_baleni) / sum(sum(f.pocet_baleni)) OVER ()
FROM dw.fact_vydeje AS f
JOIN dw.dim_atc AS a ON a.atc_kod = f.atc_kod
WHERE f.datum >= date '2025-01-01' AND f.datum < date '2026-01-01'
GROUP BY a.atc1_kod;

-- 07 Dodávaná balení, po hlavních ATC skupinách
SELECT '07 Dodávaná balení', a.atc1_kod, count(*) FILTER (WHERE r.je_dodavan = 1)
FROM dw.fact_registr AS r
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
GROUP BY a.atc1_kod
HAVING count(*) FILTER (WHERE r.je_dodavan = 1) > 0;

-- 08 Podíl dodávaných balení, po hlavních ATC skupinách
SELECT '08 Podíl dodávaných balení', a.atc1_kod,
       (count(*) FILTER (WHERE r.je_dodavan = 1))::numeric / count(*)
FROM dw.fact_registr AS r
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
GROUP BY a.atc1_kod
HAVING count(*) FILTER (WHERE r.je_dodavan = 1) > 0;

-- 09 Aktuálně přerušená balení, po hlavních ATC skupinách
SELECT '09 Aktuálně přerušená balení', a.atc1_kod, count(*)
FROM dw.fact_registr AS r
JOIN dw.dim_pripravek AS p ON p.kod_sukl = r.kod_sukl
JOIN dw.dim_atc AS a ON a.atc_kod = r.atc_kod
WHERE p.stav_dodavek = 'Přerušeno'
GROUP BY a.atc1_kod;

-- 10 Počet výpadků, po letech
SELECT '10 Počet výpadků', d.rok::text, count(*)
FROM dw.fact_hlaseni AS h
JOIN dw.dim_datum AS d ON d.datum = h.datum
WHERE h.je_zacatek_vypadku = 1
GROUP BY d.rok;

-- 11 Průměrná délka výpadku (dny), po letech
SELECT '11 Průměrná délka výpadku (dny)', d.rok::text, avg(h.delka_vypadku_dny)
FROM dw.fact_hlaseni AS h
JOIN dw.dim_datum AS d ON d.datum = h.datum
WHERE h.je_zacatek_vypadku = 1
GROUP BY d.rok;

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
