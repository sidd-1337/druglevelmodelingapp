-- 02_staging.sql
-- Očištěná a otypovaná podoba surových dat (schéma stg). Tady se opravuje to,
-- co našly kontroly kvality (viz kvalita_dat.md):
--   * LEK-13: kódy SÚKL bez úvodních nul, desetinná čárka, období jako text
--   * MR: úplně shodné řádky, datum jako text, mezery místo prázdné hodnoty

DROP SCHEMA IF EXISTS stg CASCADE;
CREATE SCHEMA stg;

-- ---------- Výdeje z lékáren (LEK-13) ----------
CREATE TABLE stg.vydeje AS
SELECT
    to_date(obdobi, 'YYYY.MM')                              AS datum,        -- první den měsíce
    lpad(kod_sukl, 7, '0')                                  AS kod_sukl,     -- "12345" -> "0012345"
    typ_hlaseni                                             AS typ_vydeje,
    atc7                                                    AS atc_kod,
    nazev,
    doplnek,
    drzitel                                                 AS drzitel_kod,
    zeme                                                    AS zeme_kod,
    replace(pocet_baleni, ',', '.')::numeric                AS pocet_baleni,
    replace(cena_nakupni_bez_dph, ',', '.')::numeric        AS cena_nakupni_bez_dph,
    replace(cena_konecna_s_dph, ',', '.')::numeric          AS cena_konecna_s_dph,
    replace(ddd_na_baleni, ',', '.')::numeric               AS ddd_na_baleni,
    zpusob_vydeje                                           AS zpusob_vydeje_kod,
    hrazeno,
    zdroj_soubor
FROM raw.lek13;

CREATE INDEX ON stg.vydeje (kod_sukl);

-- ---------- Hlášení o dodávkách (MR) ----------
-- DISTINCT odstraní řádky, které jsou ve zdroji dvakrát úplně stejně.
CREATE TABLE stg.hlaseni AS
WITH bez_duplicit AS (
    SELECT DISTINCT * FROM raw.mr_hlaseni
)
SELECT
    kod_sukl,
    nazev,
    doplnek,
    atc                                                     AS atc_kod,
    typ_oznameni,
    to_date(platnost_od, 'DD.MM.YYYY')                      AS datum_platnosti,
    to_date(datum_hlaseni, 'DD.MM.YYYY')                    AS datum_hlaseni,
    (posledni_platne_hlaseni = 'ANO')                       AS je_posledni_platne_dle_sukl,
    nullif(btrim(duvod_preruseni_ukonceni), '')             AS duvod,
    (nullif(btrim(nahrazujici_lp), '') IS NOT NULL
        OR nullif(btrim(nahrazujici_lp_poznamka), '') IS NOT NULL) AS ma_nahradu,
    to_date(nullif(btrim(termin_obnoveni), ''), 'DD.MM.YYYY') AS termin_obnoveni
FROM bez_duplicit;

CREATE INDEX ON stg.hlaseni (kod_sukl);

-- ---------- Léčivé přípravky (DLP) ----------
CREATE TABLE stg.pripravky AS
SELECT
    kod_sukl,
    nazev,
    doplnek,
    sila,
    forma                       AS forma_kod,
    cesta                       AS cesta_kod,
    atc_who                     AS atc_kod,
    drz                         AS drzitel_kod,
    zemdrz                      AS zeme_kod,
    reg                         AS stav_registrace_kod,
    vydej                       AS zpusob_vydeje_kod,
    (dodavky = '1')             AS je_dodavan
FROM raw.dlp_lecivepripravky;

ALTER TABLE stg.pripravky ADD PRIMARY KEY (kod_sukl);

-- Datum, ke kterému jsou data platná (použije se pro snímek registru a „aktuální stav“).
CREATE TABLE stg.platnost AS
SELECT
    (SELECT to_date(platnost_od, 'DD.MM.YYYY') FROM raw.dlp_platnost) AS dlp_platnost_od,
    (SELECT to_date(platnost, 'DD.MM.YYYY')    FROM raw.mr_platnost)  AS mr_platnost;
