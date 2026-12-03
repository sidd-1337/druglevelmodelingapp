-- kontroly_kvality.sql
-- Kontroly kvality dat nad surovými daty (raw) a nad hotovým schématem (dw).
-- Každý dotaz vrací: oblast, kontrola, pocet (kolik problémových řádků/kódů našel), poznamka.
-- Spuštění:
--   docker exec sukl-powerbi-db psql -U sukl -d sukl -f /sql/kontroly_kvality.sql
-- Výsledek a jeho výklad je v kvalita_dat.md.

\pset pager off
\echo '=== 1. DUPLICITY ==='

SELECT 'duplicity' AS oblast, 'LEK-13: více řádků pro stejný měsíc + kód + typ výdeje' AS kontrola,
       count(*) AS pocet, 'po doplnění úvodních nul v kódu' AS poznamka
FROM (
    SELECT obdobi, lpad(kod_sukl, 7, '0'), typ_hlaseni
    FROM raw.lek13
    GROUP BY 1, 2, 3
    HAVING count(*) > 1
) AS d
UNION ALL
SELECT 'duplicity', 'MR: úplně shodné řádky (nadbytečné kopie)',
       (SELECT count(*) FROM raw.mr_hlaseni) - (SELECT count(*) FROM (SELECT DISTINCT * FROM raw.mr_hlaseni) AS x),
       'odstraněno v stg.hlaseni pomocí DISTINCT'
UNION ALL
SELECT 'duplicity', 'MR: stejné balení + typ + platnost + datum hlášení, ale jiný obsah',
       count(*), 'ponecháno, liší se důvodem nebo náhradou'
FROM (
    SELECT kod_sukl, typ_oznameni, datum_platnosti, datum_hlaseni
    FROM stg.hlaseni
    GROUP BY 1, 2, 3, 4
    HAVING count(*) > 1
) AS d
UNION ALL
SELECT 'duplicity', 'DLP: opakovaný kód SÚKL', count(*) - count(DISTINCT kod_sukl), ''
FROM raw.dlp_lecivepripravky
UNION ALL
SELECT 'duplicity', 'DLP organizace: zkratka držitele použitá ve více zemích',
       count(*) - count(DISTINCT zkr_org), 'proto je klíč dim_drzitel zkratka + země'
FROM raw.dlp_organizace;

\echo '=== 2. CHYBĚJÍCÍ HODNOTY ==='

SELECT 'chybějící hodnoty' AS oblast, kontrola, pocet,
       round(100.0 * pocet / celkem, 2) || ' % řádků' AS poznamka
FROM (
    SELECT 'LEK-13: chybí konečná cena' AS kontrola,
           count(*) FILTER (WHERE cena_konecna_s_dph IS NULL) AS pocet, count(*) AS celkem FROM raw.lek13
    UNION ALL
    SELECT 'LEK-13: chybí konečná cena u hrazených přípravků',
           count(*) FILTER (WHERE cena_konecna_s_dph IS NULL AND hrazeno = 'Ano'),
           count(*) FILTER (WHERE hrazeno = 'Ano') FROM raw.lek13
    UNION ALL
    SELECT 'LEK-13: cena uvedena u nehrazených přípravků',
           count(*) FILTER (WHERE cena_konecna_s_dph IS NOT NULL AND hrazeno = 'Ne'),
           count(*) FILTER (WHERE hrazeno = 'Ne') FROM raw.lek13
    UNION ALL
    SELECT 'LEK-13: chybí držitel', count(*) FILTER (WHERE drzitel IS NULL), count(*) FROM raw.lek13
    UNION ALL
    SELECT 'LEK-13: chybí počet DDD na balení', count(*) FILTER (WHERE ddd_na_baleni IS NULL), count(*) FROM raw.lek13
    UNION ALL
    SELECT 'LEK-13: chybí ATC', count(*) FILTER (WHERE atc7 IS NULL), count(*) FROM raw.lek13
    UNION ALL
    SELECT 'DLP: chybí držitel', count(*) FILTER (WHERE drz IS NULL), count(*) FROM raw.dlp_lecivepripravky
    UNION ALL
    SELECT 'DLP: chybí způsob výdeje', count(*) FILTER (WHERE vydej IS NULL), count(*) FROM raw.dlp_lecivepripravky
    UNION ALL
    SELECT 'DLP: chybí ATC', count(*) FILTER (WHERE atc_who IS NULL), count(*) FROM raw.dlp_lecivepripravky
    UNION ALL
    SELECT 'MR: přerušení bez uvedeného důvodu',
           count(*) FILTER (WHERE duvod IS NULL), count(*) FROM stg.hlaseni WHERE typ_oznameni = 'preruseni'
    UNION ALL
    SELECT 'MR: přerušení bez termínu obnovení',
           count(*) FILTER (WHERE termin_obnoveni IS NULL), count(*) FROM stg.hlaseni WHERE typ_oznameni = 'preruseni'
    UNION ALL
    SELECT 'MR: přerušení bez náhradního přípravku',
           count(*) FILTER (WHERE NOT ma_nahradu), count(*) FROM stg.hlaseni WHERE typ_oznameni = 'preruseni'
) AS k;

\echo '=== 3. FORMÁT A ROZSAH ==='

SELECT 'formát' AS oblast, 'LEK-13: kód SÚKL kratší než 7 znaků (chybí úvodní nuly)' AS kontrola,
       count(*) AS pocet,
       'soubory ' || min(obdobi) || ' až ' || max(obdobi) || '; opraveno pomocí lpad' AS poznamka
FROM raw.lek13 WHERE length(kod_sukl) < 7
UNION ALL
SELECT 'formát', 'LEK-13: počet balení není celé číslo', count(*), 'necháno jako desetinné číslo'
FROM raw.lek13 WHERE pocet_baleni !~ '^[0-9]+$'
UNION ALL
SELECT 'formát', 'LEK-13: záporný nebo nulový počet balení', count(*), ''
FROM stg.vydeje WHERE pocet_baleni <= 0
UNION ALL
SELECT 'formát', 'LEK-13: chybějící měsíc v řadě 2021-01 až 2026-10',
       70 - count(DISTINCT obdobi), 'očekáváno 70 měsíců'
FROM raw.lek13
UNION ALL
SELECT 'formát', 'MR: hlášení s platností mimo kalendář 2021–2026', count(*),
       'do fact_hlaseni se nedostanou (starší historie a ' ||
       count(*) FILTER (WHERE datum_platnosti > date '2026-12-31') || ' s platností po roce 2026)'
FROM stg.hlaseni WHERE datum_platnosti NOT BETWEEN date '2021-01-01' AND date '2026-12-31'
UNION ALL
SELECT 'formát', 'MR: hlášení s platností v budoucnu (po datu platnosti dat)', count(*),
       've fact_hlaseni označeno je_budouci = 1'
FROM stg.hlaseni
WHERE datum_platnosti > (SELECT mr_platnost FROM stg.platnost) AND datum_platnosti <= date '2026-12-31'
UNION ALL
SELECT 'formát', 'MR: hlášení podané více než 30 dní po začátku platnosti', count(*), ''
FROM stg.hlaseni WHERE datum_hlaseni - datum_platnosti > 30 AND datum_platnosti >= date '2021-01-01'
UNION ALL
SELECT 'formát', 'MR: termín obnovení dřívější než začátek přerušení', count(*), ''
FROM stg.hlaseni WHERE typ_oznameni = 'preruseni' AND termin_obnoveni < datum_platnosti;

\echo '=== 4. OSIŘELÉ KLÍČE (ve zdrojích, před doplněním do dimenzí) ==='

SELECT 'osiřelé klíče' AS oblast, 'LEK-13: kódy SÚKL, které nejsou v aktuálním DLP' AS kontrola,
       count(DISTINCT v.kod_sukl) AS pocet,
       count(*) || ' řádků, ' || round(100.0 * sum(v.pocet_baleni) / (SELECT sum(pocet_baleni) FROM stg.vydeje), 2)
           || ' % vydaných balení; doplněno do dim_pripravek (je_v_dlp = 0)' AS poznamka
FROM stg.vydeje AS v
WHERE NOT EXISTS (SELECT 1 FROM stg.pripravky AS p WHERE p.kod_sukl = v.kod_sukl)
UNION ALL
SELECT 'osiřelé klíče', 'MR: kódy SÚKL, které nejsou v aktuálním DLP',
       count(DISTINCT h.kod_sukl), count(*) || ' hlášení; doplněno do dim_pripravek'
FROM stg.hlaseni AS h
WHERE NOT EXISTS (SELECT 1 FROM stg.pripravky AS p WHERE p.kod_sukl = h.kod_sukl)
UNION ALL
SELECT 'osiřelé klíče', 'LEK-13: kódy ATC, které nejsou v číselníku ATC',
       count(DISTINCT v.atc_kod), count(*) || ' řádků; doplněno do dim_atc bez názvu'
FROM stg.vydeje AS v
WHERE NOT EXISTS (SELECT 1 FROM raw.dlp_atc AS a WHERE a.atc = v.atc_kod)
UNION ALL
SELECT 'osiřelé klíče', 'MR: kódy ATC, které nejsou v číselníku ATC', count(DISTINCT h.atc_kod), count(*) || ' hlášení'
FROM stg.hlaseni AS h
WHERE NOT EXISTS (SELECT 1 FROM raw.dlp_atc AS a WHERE a.atc = h.atc_kod)
UNION ALL
SELECT 'osiřelé klíče', 'LEK-13: držitel + země, který není v číselníku organizací',
       count(DISTINCT (v.drzitel_kod, v.zeme_kod)), count(*) || ' řádků; doplněno do dim_drzitel'
FROM stg.vydeje AS v
WHERE v.drzitel_kod IS NOT NULL
  AND NOT EXISTS (SELECT 1 FROM raw.dlp_organizace AS o WHERE o.zkr_org = v.drzitel_kod AND o.zem = v.zeme_kod)
UNION ALL
SELECT 'osiřelé klíče', 'DLP: držitel + země, který není v číselníku organizací', count(*), ''
FROM stg.pripravky AS p
WHERE p.drzitel_kod IS NOT NULL
  AND NOT EXISTS (SELECT 1 FROM raw.dlp_organizace AS o WHERE o.zkr_org = p.drzitel_kod AND o.zem = p.zeme_kod);

-- Podíl vydaných balení bez záznamu v aktuálním DLP po letech (starší roky jsou horší).
SELECT extract(year FROM v.datum)::int AS rok,
       count(DISTINCT v.kod_sukl) FILTER (WHERE p.kod_sukl IS NULL) AS kodu_mimo_dlp,
       round(100.0 * sum(v.pocet_baleni) FILTER (WHERE p.kod_sukl IS NULL) / sum(v.pocet_baleni), 2) AS pct_baleni_mimo_dlp
FROM stg.vydeje AS v
LEFT JOIN stg.pripravky AS p ON p.kod_sukl = v.kod_sukl
GROUP BY 1 ORDER BY 1;

\echo '=== 5. OSIŘELÉ KLÍČE V HOTOVÉM SCHÉMATU (musí být všude 0) ==='

SELECT 'schéma dw' AS oblast, t.kontrola, t.pocet, 'musí být 0' AS poznamka
FROM (
    SELECT 'fact_vydeje -> dim_pripravek' AS kontrola, count(*) AS pocet FROM dw.fact_vydeje AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_pripravek AS d WHERE d.kod_sukl = f.kod_sukl)
    UNION ALL SELECT 'fact_vydeje -> dim_atc', count(*) FROM dw.fact_vydeje AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_atc AS d WHERE d.atc_kod = f.atc_kod)
    UNION ALL SELECT 'fact_vydeje -> dim_drzitel', count(*) FROM dw.fact_vydeje AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_drzitel AS d WHERE d.drzitel_key = f.drzitel_key)
    UNION ALL SELECT 'fact_vydeje -> dim_datum', count(*) FROM dw.fact_vydeje AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_datum AS d WHERE d.datum = f.datum)
    UNION ALL SELECT 'fact_hlaseni -> dim_pripravek', count(*) FROM dw.fact_hlaseni AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_pripravek AS d WHERE d.kod_sukl = f.kod_sukl)
    UNION ALL SELECT 'fact_hlaseni -> dim_atc', count(*) FROM dw.fact_hlaseni AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_atc AS d WHERE d.atc_kod = f.atc_kod)
    UNION ALL SELECT 'fact_hlaseni -> dim_drzitel', count(*) FROM dw.fact_hlaseni AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_drzitel AS d WHERE d.drzitel_key = f.drzitel_key)
    UNION ALL SELECT 'fact_hlaseni -> dim_datum', count(*) FROM dw.fact_hlaseni AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_datum AS d WHERE d.datum = f.datum)
    UNION ALL SELECT 'fact_registr -> dim_atc', count(*) FROM dw.fact_registr AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_atc AS d WHERE d.atc_kod = f.atc_kod)
    UNION ALL SELECT 'fact_registr -> dim_drzitel', count(*) FROM dw.fact_registr AS f
        WHERE NOT EXISTS (SELECT 1 FROM dw.dim_drzitel AS d WHERE d.drzitel_key = f.drzitel_key)
    UNION ALL SELECT 'dim_atc: řádky bez hlavní skupiny (atc1)', count(*) FROM dw.dim_atc WHERE atc1_kod IS NULL
    UNION ALL SELECT 'fact_vydeje: součet balení se liší od surových dat',
        (SELECT count(*) FROM (SELECT 1) AS x
          WHERE (SELECT sum(pocet_baleni) FROM dw.fact_vydeje)
                <> (SELECT sum(replace(pocet_baleni, ',', '.')::numeric) FROM raw.lek13))
    UNION ALL SELECT 'fact_vydeje: počet řádků se liší od surových dat',
        abs((SELECT count(*) FROM dw.fact_vydeje) - (SELECT count(*) FROM raw.lek13))
) AS t;

\echo '=== 6. NESROVNALOSTI MEZI ZDROJI ==='

SELECT 'mezi zdroji' AS oblast, 'ATC v LEK-13 se liší od ATC v DLP' AS kontrola,
       count(DISTINCT v.kod_sukl) AS pocet,
       count(*) || ' řádků; v modelu platí ATC z DLP' AS poznamka
FROM stg.vydeje AS v
JOIN stg.pripravky AS p ON p.kod_sukl = v.kod_sukl
WHERE v.atc_kod IS DISTINCT FROM p.atc_kod
UNION ALL
SELECT 'mezi zdroji', 'ATC v MR se liší od ATC v DLP', count(DISTINCT h.kod_sukl), count(*) || ' hlášení'
FROM stg.hlaseni AS h
JOIN stg.pripravky AS p ON p.kod_sukl = h.kod_sukl
WHERE h.atc_kod IS DISTINCT FROM p.atc_kod
UNION ALL
SELECT 'mezi zdroji', 'Držitel v LEK-13 se liší od držitele v DLP', count(DISTINCT v.kod_sukl),
       count(*) || ' řádků; držitel se v čase mění, v modelu platí aktuální z DLP'
FROM stg.vydeje AS v
JOIN stg.pripravky AS p ON p.kod_sukl = v.kod_sukl
WHERE v.drzitel_kod IS NOT NULL
  AND (v.drzitel_kod, v.zeme_kod) IS DISTINCT FROM (p.drzitel_kod, p.zeme_kod)
UNION ALL
SELECT 'mezi zdroji', 'Jedno balení má v LEK-13 v čase více různých ATC', count(*), ''
FROM (SELECT kod_sukl FROM stg.vydeje GROUP BY 1 HAVING count(DISTINCT atc_kod) > 1) AS x
UNION ALL
SELECT 'mezi zdroji', 'Výdeje v roce 2026 u balení, které DLP vede jako nedodávané', count(DISTINCT v.kod_sukl),
       round(sum(v.pocet_baleni)) || ' balení; lékárny mohou doprodávat zásoby'
FROM stg.vydeje AS v
JOIN stg.pripravky AS p ON p.kod_sukl = v.kod_sukl
WHERE NOT p.je_dodavan AND v.datum >= date '2026-07-01'
UNION ALL
SELECT 'mezi zdroji', 'DLP říká „dodáván“, ale poslední hlášení v MR je přerušení nebo ukončení', count(*), ''
FROM dw.dim_pripravek
WHERE je_dodavan = 1 AND stav_dodavek IN ('Přerušeno', 'Ukončeno')
UNION ALL
SELECT 'mezi zdroji', 'DLP říká „dodáván“, ale v MR není žádné hlášení', count(*), ''
FROM dw.dim_pripravek
WHERE je_dodavan = 1 AND stav_dodavek = 'Bez hlášení'
UNION ALL
SELECT 'mezi zdroji', 'Příznak „poslední platné hlášení“ SÚKL neodpovídá poslednímu hlášení podle data',
       count(*), 'balení, kde se oba způsoby určení neshodnou'
FROM (
    SELECT kod_sukl,
           bool_or(je_posledni_platne_dle_sukl AND poradi = 1) AS shoda
    FROM (
        SELECT h.*, row_number() OVER (PARTITION BY kod_sukl
                                       ORDER BY datum_platnosti DESC, datum_hlaseni DESC) AS poradi
        FROM stg.hlaseni AS h
    ) AS s
    GROUP BY kod_sukl
) AS x
WHERE NOT shoda
UNION ALL
SELECT 'mezi zdroji', 'Balení s jiným počtem příznaků „poslední platné hlášení“ než 1', count(*), ''
FROM (
    SELECT kod_sukl FROM stg.hlaseni GROUP BY 1
    HAVING count(*) FILTER (WHERE je_posledni_platne_dle_sukl) <> 1
) AS x;

\echo '=== 7. LOGIKA VÝPADKŮ ==='

SELECT 'výpadky' AS oblast, kontrola, pocet, poznamka
FROM (
    SELECT 'Začátky výpadků 2021–2026' AS kontrola, count(*) AS pocet, '' AS poznamka
    FROM dw.fact_hlaseni WHERE je_zacatek_vypadku = 1
    UNION ALL
    SELECT 'Výpadky bez známého konce (stále trvají nebo konec nebyl nahlášen)', count(*),
           'do průměrné délky se nepočítají'
    FROM dw.fact_hlaseni WHERE je_zacatek_vypadku = 1 AND datum_konce_vypadku IS NULL
    UNION ALL
    SELECT 'Výpadky s nulovou délkou (konec ve stejný den)', count(*), ''
    FROM dw.fact_hlaseni WHERE je_zacatek_vypadku = 1 AND delka_vypadku_dny = 0
    UNION ALL
    SELECT 'Výpadky delší než 2 roky', count(*), 'zkontrolovat ručně, mohou být zapomenutá obnovení'
    FROM dw.fact_hlaseni WHERE je_zacatek_vypadku = 1 AND delka_vypadku_dny > 730
    UNION ALL
    SELECT 'Hlášení „přerušení“, která jen prodlužují běžící výpadek', count(*), 'nepočítají se jako nový výpadek'
    FROM dw.fact_hlaseni WHERE typ_oznameni = 'Přerušení' AND je_zacatek_vypadku = 0
) AS t;
