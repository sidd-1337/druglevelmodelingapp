-- 04_fakta.sql
-- Faktové tabulky. Každá má jasně dané zrno (co je jeden řádek) a cizí klíče do dimenzí.
-- ATC a držitel se do faktů berou z dim_pripravek, aby měl jeden přípravek ve všech
-- tabulkách stejné zařazení (zdroje se v tom u části kódů liší, viz kvalita_dat.md).

DROP TABLE IF EXISTS dw.fact_vydeje, dw.fact_hlaseni, dw.fact_registr;

-- =====================================================================
-- fact_vydeje: zrno = měsíc x balení (kód SÚKL) x typ výdeje
-- =====================================================================
CREATE TABLE dw.fact_vydeje AS
SELECT
    v.datum,
    v.kod_sukl,
    p.atc_kod,
    p.drzitel_key,
    v.typ_vydeje,                                   -- recept / žádanka / volný
    v.hrazeno,                                      -- Ano / Ne
    v.pocet_baleni,
    v.cena_nakupni_bez_dph,                         -- Kč za balení, jen u hrazených
    v.cena_konecna_s_dph,                           -- Kč za balení, jen u hrazených
    v.ddd_na_baleni,
    -- Cenu za balení nejde sčítat. Sčítat jde hodnota = balení x cena,
    -- proto ji počítáme už tady a průměrnou cenu z ní dopočítá až míra v DAX.
    round(v.pocet_baleni * v.cena_konecna_s_dph, 2)   AS hodnota_konecna_kc,
    round(v.pocet_baleni * v.cena_nakupni_bez_dph, 2) AS hodnota_nakupni_kc,
    round(v.pocet_baleni * v.ddd_na_baleni, 2)        AS pocet_ddd
FROM stg.vydeje AS v
JOIN dw.dim_pripravek AS p ON p.kod_sukl = v.kod_sukl;

ALTER TABLE dw.fact_vydeje
    ADD PRIMARY KEY (datum, kod_sukl, typ_vydeje),
    ADD FOREIGN KEY (datum) REFERENCES dw.dim_datum (datum),
    ADD FOREIGN KEY (kod_sukl) REFERENCES dw.dim_pripravek (kod_sukl),
    ADD FOREIGN KEY (atc_kod) REFERENCES dw.dim_atc (atc_kod),
    ADD FOREIGN KEY (drzitel_key) REFERENCES dw.dim_drzitel (drzitel_key);

-- =====================================================================
-- fact_hlaseni: zrno = jedno hlášení o dodávkách (zahájení, přerušení, obnovení, ukončení)
--
-- Výpadek = souvislá řada hlášení „přerušení“ u jednoho balení. Držitel často pošle
-- několik přerušení po sobě (prodlužuje termín), proto:
--   * začátek výpadku je přerušení, před kterým nebylo jiné přerušení (LAG),
--   * konec výpadku je nejbližší pozdější hlášení jiného typu (MIN ... FILTER přes okno
--     „všechny následující řádky“).
-- Okna se počítají nad celou historií a teprve potom se vybere období 2021–2026.
-- Kdyby se filtrovalo dřív, výpadky začínající před rokem 2021 by se tvářily jako nové.
-- =====================================================================
CREATE TABLE dw.fact_hlaseni AS
WITH serazeno AS (
    SELECT
        h.*,
        lag(h.typ_oznameni) OVER okno_baleni AS predchozi_typ,
        min(h.datum_platnosti) FILTER (WHERE h.typ_oznameni <> 'preruseni')
            OVER (okno_baleni ROWS BETWEEN 1 FOLLOWING AND UNBOUNDED FOLLOWING) AS datum_dalsi_zmeny,
        row_number() OVER (ORDER BY h.datum_platnosti, h.datum_hlaseni, h.kod_sukl, h.typ_oznameni,
                                    h.duvod, h.termin_obnoveni, h.ma_nahradu,
                                    h.je_posledni_platne_dle_sukl) AS hlaseni_id
    FROM stg.hlaseni AS h
    WINDOW okno_baleni AS (PARTITION BY h.kod_sukl
                           ORDER BY h.datum_platnosti, h.datum_hlaseni, h.typ_oznameni)
),
s_vypadky AS (
    SELECT
        s.*,
        (s.typ_oznameni = 'preruseni' AND s.predchozi_typ IS DISTINCT FROM 'preruseni') AS je_zacatek_vypadku
    FROM serazeno AS s
)
SELECT
    s.hlaseni_id,
    s.datum_platnosti                               AS datum,          -- odkdy změna platí
    s.datum_hlaseni,
    s.kod_sukl,
    p.atc_kod,
    p.drzitel_key,
    CASE s.typ_oznameni
        WHEN 'preruseni' THEN 'Přerušení'
        WHEN 'obnoveni'  THEN 'Obnovení'
        WHEN 'zahajeni'  THEN 'Zahájení'
        WHEN 'ukonceni'  THEN 'Ukončení'
    END                                             AS typ_oznameni,
    -- Důvod je ve zdroji volný text se stovkami variant. Čtyři nejčastější jsou
    -- pevné kategorie SÚKL, zbytek sloučíme, původní text necháme vedle.
    CASE
        WHEN s.typ_oznameni NOT IN ('preruseni', 'ukonceni') THEN 'Netýká se'
        WHEN s.duvod IS NULL THEN 'Neuvedeno'
        WHEN s.duvod IN ('Výrobní důvody', 'Kapacitní/distribuční důvody',
                         'Obchodní/marketingové důvody', 'Procesně-registrační důvody') THEN s.duvod
        ELSE 'Jiný důvod (volný text)'
    END                                             AS duvod_skupina,
    s.duvod                                         AS duvod_text,
    s.ma_nahradu::int                               AS ma_nahradu,
    s.termin_obnoveni,
    s.je_zacatek_vypadku::int                       AS je_zacatek_vypadku,
    CASE WHEN s.je_zacatek_vypadku THEN s.datum_dalsi_zmeny END AS datum_konce_vypadku,
    CASE WHEN s.je_zacatek_vypadku
         THEN s.datum_dalsi_zmeny - s.datum_platnosti END       AS delka_vypadku_dny,
    (s.datum_hlaseni - s.datum_platnosti)           AS zpozdeni_hlaseni_dny,
    (s.datum_platnosti > (SELECT mr_platnost FROM stg.platnost))::int AS je_budouci
FROM s_vypadky AS s
JOIN dw.dim_pripravek AS p ON p.kod_sukl = s.kod_sukl
WHERE s.datum_platnosti BETWEEN date '2021-01-01' AND date '2026-12-31';

ALTER TABLE dw.fact_hlaseni
    ADD PRIMARY KEY (hlaseni_id),
    ADD FOREIGN KEY (datum) REFERENCES dw.dim_datum (datum),
    ADD FOREIGN KEY (kod_sukl) REFERENCES dw.dim_pripravek (kod_sukl),
    ADD FOREIGN KEY (atc_kod) REFERENCES dw.dim_atc (atc_kod),
    ADD FOREIGN KEY (drzitel_key) REFERENCES dw.dim_drzitel (drzitel_key);

-- =====================================================================
-- fact_registr: zrno = jedno balení v DLP k datu snímku (stavová faktová tabulka)
-- Nemá žádnou číselnou hodnotu k sečtení, počítají se v ní řádky.
-- =====================================================================
CREATE TABLE dw.fact_registr AS
SELECT
    (SELECT dlp_platnost_od FROM stg.platnost)      AS datum_snimku,
    p.kod_sukl,
    p.atc_kod,
    p.drzitel_key,
    p.je_dodavan
FROM dw.dim_pripravek AS p
WHERE p.je_v_dlp = 1;

ALTER TABLE dw.fact_registr
    ADD PRIMARY KEY (kod_sukl),
    ADD FOREIGN KEY (kod_sukl) REFERENCES dw.dim_pripravek (kod_sukl),
    ADD FOREIGN KEY (atc_kod) REFERENCES dw.dim_atc (atc_kod),
    ADD FOREIGN KEY (drzitel_key) REFERENCES dw.dim_drzitel (drzitel_key);

-- Přehled
SELECT 'dim_datum' AS tabulka, count(*) AS radku FROM dw.dim_datum
UNION ALL SELECT 'dim_atc', count(*) FROM dw.dim_atc
UNION ALL SELECT 'dim_drzitel', count(*) FROM dw.dim_drzitel
UNION ALL SELECT 'dim_pripravek', count(*) FROM dw.dim_pripravek
UNION ALL SELECT 'fact_vydeje', count(*) FROM dw.fact_vydeje
UNION ALL SELECT 'fact_hlaseni', count(*) FROM dw.fact_hlaseni
UNION ALL SELECT 'fact_registr', count(*) FROM dw.fact_registr;
