-- 03_dimenze.sql
-- Dimenzní tabulky hvězdicového schématu (schéma dw).
-- Každá dimenze má jeden řádek na jednu hodnotu klíče; na klíč se vážou faktové tabulky.

DROP SCHEMA IF EXISTS dw CASCADE;
CREATE SCHEMA dw;

-- =====================================================================
-- dim_datum: kalendář po dnech, celé roky 2021–2026
-- (časové funkce v DAX potřebují souvislý kalendář bez děr, proto celé roky)
-- =====================================================================
CREATE TABLE dw.dim_datum AS
SELECT
    d::date                                             AS datum,
    extract(year FROM d)::int                           AS rok,
    extract(quarter FROM d)::int                        AS ctvrtleti,
    extract(year FROM d)::int || ' Q' || extract(quarter FROM d)::int AS ctvrtleti_popis,
    extract(month FROM d)::int                          AS mesic,
    (ARRAY['leden','únor','březen','duben','květen','červen','červenec','srpen',
           'září','říjen','listopad','prosinec'])[extract(month FROM d)::int] AS mesic_nazev,
    to_char(d, 'YYYY-MM')                               AS rok_mesic,
    (extract(year FROM d) * 100 + extract(month FROM d))::int AS rok_mesic_cislo,
    date_trunc('month', d)::date                        AS zacatek_mesice,
    extract(day FROM d)::int                            AS den,
    extract(isodow FROM d)::int                         AS den_v_tydnu,
    (ARRAY['pondělí','úterý','středa','čtvrtek','pátek','sobota','neděle'])
        [extract(isodow FROM d)::int]                   AS den_nazev,
    (extract(isodow FROM d) >= 6)::int                  AS je_vikend
FROM generate_series(date '2021-01-01', date '2026-12-31', interval '1 day') AS d;

ALTER TABLE dw.dim_datum ADD PRIMARY KEY (datum);

-- =====================================================================
-- dim_atc: ATC klasifikace rozložená do sloupců po úrovních
-- ATC kód má délku 1, 3, 4, 5 nebo 7 znaků; nadřazená skupina je vždy jeho začátek
-- (N06BA04 -> N06BA -> N06B -> N06 -> N). Díky tomu jde hierarchie složit JOINem
-- na LEFT(kod, n) a není potřeba rekurze.
-- =====================================================================
CREATE TABLE dw.dim_atc AS
WITH kody AS (
    -- číselník DLP ...
    SELECT atc AS atc_kod, nazev AS atc_nazev, 'DLP' AS zdroj
    FROM raw.dlp_atc
    UNION ALL
    -- ... a kódy, které se objevují ve výdejích nebo hlášeních, ale v číselníku chybí.
    -- Název neznáme, tak ho nevymýšlíme.
    SELECT chybejici.atc_kod, 'Kód není v číselníku ATC (DLP 12/2026)', 'doplněno z LEK-13/MR'
    FROM (
        SELECT atc_kod FROM stg.vydeje
        UNION
        SELECT atc_kod FROM stg.hlaseni
    ) AS chybejici
    WHERE chybejici.atc_kod IS NOT NULL
      AND NOT EXISTS (SELECT 1 FROM raw.dlp_atc AS a WHERE a.atc = chybejici.atc_kod)
)
SELECT
    k.atc_kod,
    k.atc_nazev,
    CASE length(k.atc_kod) WHEN 1 THEN 1 WHEN 3 THEN 2 WHEN 4 THEN 3 WHEN 5 THEN 4 ELSE 5 END AS uroven,
    u1.atc                                              AS atc1_kod,
    u1.atc || ' – ' || u1.nazev                         AS atc1_nazev,
    -- Když je přípravek zařazený jen na vyšší úrovni (např. V12), nižší úrovně
    -- neexistují. Doplníme do nich nejnižší známou skupinu, aby v hierarchii
    -- nevznikaly prázdné položky.
    coalesce(u2.atc, u1.atc)                            AS atc2_kod,
    coalesce(u2.atc || ' – ' || u2.nazev, u1.atc || ' – ' || u1.nazev) AS atc2_nazev,
    coalesce(u3.atc, u2.atc, u1.atc)                    AS atc3_kod,
    coalesce(u3.atc || ' – ' || u3.nazev, u2.atc || ' – ' || u2.nazev,
             u1.atc || ' – ' || u1.nazev)               AS atc3_nazev,
    coalesce(u4.atc, u3.atc, u2.atc, u1.atc)            AS atc4_kod,
    coalesce(u4.atc || ' – ' || u4.nazev, u3.atc || ' – ' || u3.nazev,
             u2.atc || ' – ' || u2.nazev, u1.atc || ' – ' || u1.nazev) AS atc4_nazev,
    k.atc_kod || ' – ' || k.atc_nazev                   AS atc5_nazev,
    k.zdroj
FROM kody AS k
LEFT JOIN raw.dlp_atc AS r1 ON r1.atc = left(k.atc_kod, 1)
-- Osm kódů z LEK-13 začíná písmenem Q, které číselník ATC nezná. Aby i ony měly
-- hlavní skupinu, vezme se první písmeno kódu a název se označí jako neznámý.
CROSS JOIN LATERAL (
    SELECT left(k.atc_kod, 1) AS atc,
           coalesce(r1.nazev, 'skupina není v číselníku ATC') AS nazev
) AS u1
LEFT JOIN raw.dlp_atc AS u2 ON u2.atc = left(k.atc_kod, 3) AND length(k.atc_kod) >= 3
LEFT JOIN raw.dlp_atc AS u3 ON u3.atc = left(k.atc_kod, 4) AND length(k.atc_kod) >= 4
LEFT JOIN raw.dlp_atc AS u4 ON u4.atc = left(k.atc_kod, 5) AND length(k.atc_kod) >= 5;

ALTER TABLE dw.dim_atc ADD PRIMARY KEY (atc_kod);

-- =====================================================================
-- dim_drzitel: držitelé rozhodnutí o registraci
-- Zkratka držitele není sama o sobě unikátní (stejná zkratka v různých zemích),
-- klíčem je proto zkratka + země.
-- =====================================================================
CREATE TABLE dw.dim_drzitel AS
WITH chybejici AS (
    -- kombinace zkratka + země, která je ve výdejích, ale v číselníku ne
    SELECT DISTINCT v.drzitel_kod, v.zeme_kod
    FROM stg.vydeje AS v
    WHERE v.drzitel_kod IS NOT NULL
      AND NOT EXISTS (SELECT 1 FROM raw.dlp_organizace AS o
                      WHERE o.zkr_org = v.drzitel_kod AND o.zem = v.zeme_kod)
),
vse AS (
    SELECT o.zkr_org, o.zem, o.nazev, 'DLP' AS zdroj
    FROM raw.dlp_organizace AS o
    UNION ALL
    SELECT c.drzitel_kod, c.zeme_kod,
           'Držitel není v číselníku organizací (' || c.drzitel_kod || ')', 'doplněno z LEK-13'
    FROM chybejici AS c
    UNION ALL
    -- technický řádek pro přípravky bez uvedeného držitele
    SELECT 'NEUVEDENO', '--', 'Držitel neuveden', 'technický řádek'
)
SELECT
    v.zkr_org || '|' || v.zem           AS drzitel_key,
    v.zkr_org                           AS drzitel_kod,
    v.nazev                             AS drzitel_nazev,
    v.zem                               AS zeme_kod,
    coalesce(z.nazev, 'Neuvedeno')      AS zeme_nazev,
    v.zdroj
FROM vse AS v
LEFT JOIN raw.dlp_zeme AS z ON z.zem = v.zem;

ALTER TABLE dw.dim_drzitel ADD PRIMARY KEY (drzitel_key);

-- =====================================================================
-- dim_pripravek: jedno balení léčivého přípravku (kód SÚKL)
-- Základ je aktuální DLP. Kódy, které se vyskytují ve výdejích nebo hlášeních,
-- ale v aktuálním DLP už nejsou (zrušené registrace, specifické léčebné programy),
-- se doplní z posledního známého řádku ve zdroji, aby faktové tabulky neměly
-- osiřelé klíče. Poznají se podle je_v_dlp = 0.
-- =====================================================================
CREATE TABLE dw.dim_pripravek AS
WITH posledni_vydej AS (
    -- ROW_NUMBER: pro každý kód chceme jen nejnovější řádek z LEK-13
    SELECT kod_sukl, nazev, doplnek, atc_kod, drzitel_kod, zeme_kod, zpusob_vydeje_kod
    FROM (
        SELECT v.*,
               row_number() OVER (PARTITION BY v.kod_sukl ORDER BY v.datum DESC, v.typ_vydeje) AS poradi
        FROM stg.vydeje AS v
    ) AS serazeno
    WHERE poradi = 1
),
posledni_hlaseni AS (
    SELECT kod_sukl, nazev, doplnek, atc_kod
    FROM (
        SELECT h.*,
               row_number() OVER (PARTITION BY h.kod_sukl
                                  ORDER BY h.datum_platnosti DESC, h.datum_hlaseni DESC) AS poradi
        FROM stg.hlaseni AS h
    ) AS serazeno
    WHERE poradi = 1
),
vsechny_kody AS (
    SELECT kod_sukl FROM stg.pripravky
    UNION
    SELECT kod_sukl FROM posledni_vydej
    UNION
    SELECT kod_sukl FROM posledni_hlaseni
),
stav_dodavek AS (
    -- Poslední hlášení, které už nabylo platnosti, určuje aktuální stav dodávek.
    SELECT kod_sukl, typ_oznameni
    FROM (
        SELECT h.kod_sukl, h.typ_oznameni,
               row_number() OVER (PARTITION BY h.kod_sukl
                                  ORDER BY h.datum_platnosti DESC, h.datum_hlaseni DESC) AS poradi
        FROM stg.hlaseni AS h
        WHERE h.datum_platnosti <= (SELECT mr_platnost FROM stg.platnost)
    ) AS serazeno
    WHERE poradi = 1
)
SELECT
    k.kod_sukl,
    coalesce(p.nazev, v.nazev, h.nazev)                         AS nazev,
    coalesce(p.doplnek, v.doplnek, h.doplnek)                   AS doplnek,
    coalesce(p.nazev, v.nazev, h.nazev) || ' ' ||
        coalesce(p.doplnek, v.doplnek, h.doplnek, '')           AS nazev_plny,
    p.sila,
    p.forma_kod,
    p.cesta_kod,
    coalesce(p.atc_kod, v.atc_kod, h.atc_kod)                   AS atc_kod,
    coalesce(p.drzitel_kod || '|' || p.zeme_kod,
             v.drzitel_kod || '|' || v.zeme_kod,
             'NEUVEDENO|--')                                    AS drzitel_key,
    p.stav_registrace_kod,
    coalesce(sr.nazev, 'Není v aktuálním DLP')                  AS stav_registrace,
    coalesce(p.zpusob_vydeje_kod, v.zpusob_vydeje_kod)          AS zpusob_vydeje_kod,
    coalesce(vy.nazev, 'Neuvedeno')                             AS zpusob_vydeje,
    coalesce(p.je_dodavan, false)::int                          AS je_dodavan,
    CASE s.typ_oznameni
        WHEN 'preruseni' THEN 'Přerušeno'
        WHEN 'ukonceni'  THEN 'Ukončeno'
        WHEN 'obnoveni'  THEN 'Obnoveno'
        WHEN 'zahajeni'  THEN 'Zahájeno'
        ELSE 'Bez hlášení'
    END                                                         AS stav_dodavek,
    (p.kod_sukl IS NOT NULL)::int                               AS je_v_dlp,
    CASE WHEN p.kod_sukl IS NOT NULL THEN 'DLP'
         WHEN v.kod_sukl IS NOT NULL THEN 'doplněno z LEK-13'
         ELSE 'doplněno z MR' END                               AS zdroj
FROM vsechny_kody AS k
LEFT JOIN stg.pripravky      AS p  ON p.kod_sukl = k.kod_sukl
LEFT JOIN posledni_vydej     AS v  ON v.kod_sukl = k.kod_sukl
LEFT JOIN posledni_hlaseni   AS h  ON h.kod_sukl = k.kod_sukl
LEFT JOIN stav_dodavek       AS s  ON s.kod_sukl = k.kod_sukl
LEFT JOIN raw.dlp_stavyreg   AS sr ON sr.reg = p.stav_registrace_kod
LEFT JOIN raw.dlp_vydej      AS vy ON vy.vydej = coalesce(p.zpusob_vydeje_kod, v.zpusob_vydeje_kod);

ALTER TABLE dw.dim_pripravek ADD PRIMARY KEY (kod_sukl);
ALTER TABLE dw.dim_pripravek
    ADD FOREIGN KEY (atc_kod) REFERENCES dw.dim_atc (atc_kod),
    ADD FOREIGN KEY (drzitel_key) REFERENCES dw.dim_drzitel (drzitel_key);
