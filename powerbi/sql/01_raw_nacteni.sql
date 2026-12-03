-- 01_raw_nacteni.sql
-- Načte stažené CSV soubory SÚKL do schématu raw tak, jak jsou: všechny sloupce jako text.
-- Typy a čištění se řeší až v dalších krocích, aby šlo kdykoli porovnat data se zdrojem.
-- Soubory SÚKL jsou v kódování Windows-1250 a oddělené středníkem.

DROP SCHEMA IF EXISTS raw CASCADE;
CREATE SCHEMA raw;

-- ---------- DLP: číselníky a seznam léčivých přípravků ----------
CREATE TABLE raw.dlp_atc (atc text, nt text, nazev text, nazev_en text);
COPY raw.dlp_atc FROM '/data/raw/dlp/dlp_atc.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_organizace (zkr_org text, zem text, nazev text, vyrobce text, drzitel text);
COPY raw.dlp_organizace FROM '/data/raw/dlp/dlp_organizace.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_vydej (vydej text, nazev text);
COPY raw.dlp_vydej FROM '/data/raw/dlp/dlp_vydej.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_stavyreg (reg text, nazev text);
COPY raw.dlp_stavyreg FROM '/data/raw/dlp/dlp_stavyreg.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_zeme (zem text, nazev text, nazev_en text, kod_edqm text);
COPY raw.dlp_zeme FROM '/data/raw/dlp/dlp_zeme.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_platnost(platnost_od text, platnost_do text);
COPY raw.dlp_platnost FROM '/data/raw/dlp/dlp_platnost.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.dlp_lecivepripravky (
    kod_sukl text, h text, nazev text, sila text, forma text, baleni text, cesta text,
    doplnek text, obal text, drz text, zemdrz text, akt_drz text, akt_zem text, reg text,
    v_platdo text, neomez text, uvadenido text, is_ text, atc_who text, rc text, sdov text,
    sdov_dod text, sdov_zem text, reg_proc text, dddamnt_who text, dddun_who text,
    dddp_who text, zdroj_who text, ll text, vydej text, zav text, doping text, narvla text,
    dodavky text, ean text, braillovo_pismo text, exp text, exp_t text, nazev_reg text,
    mrp_cislo text, pravni_zaklad_registrace text, ochranny_prvek text,
    omezeni_preskripce_smp text, typ_lp text
);
COPY raw.dlp_lecivepripravky FROM '/data/raw/dlp/dlp_lecivepripravky.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

-- ---------- MR: hlášení o zahájení, přerušení, obnovení a ukončení dodávek ----------
CREATE TABLE raw.mr_hlaseni (
    posledni_platne_hlaseni text, kod_sukl text, nazev text, doplnek text, reg text, atc text,
    typ_oznameni text, platnost_od text, datum_hlaseni text, nahrazujici_lp text,
    nahrazujici_lp_poznamka text, duvod_preruseni_ukonceni text, termin_obnoveni text
);
COPY raw.mr_hlaseni FROM '/data/raw/mr/mr_hlaseni.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

CREATE TABLE raw.mr_platnost (platnost text);
COPY raw.mr_platnost FROM '/data/raw/mr/mr_hlaseni_platnost.csv'
    WITH (FORMAT csv, DELIMITER ';', HEADER, ENCODING 'WIN1250');

-- ---------- LEK-13: měsíční výdeje z lékáren ----------
-- Každý měsíc je samostatný soubor se stejnými 14 sloupci (názvy dvou sloupců se mezi roky
-- liší, pořadí ne). Soubory načteme ve smyčce a ke každému řádku uložíme název souboru.
CREATE TABLE raw.lek13 (
    obdobi text, typ_hlaseni text, atc7 text, kod_sukl text, nazev text, doplnek text,
    drzitel text, zeme text, pocet_baleni text, cena_nakupni_bez_dph text,
    cena_konecna_s_dph text, ddd_na_baleni text, zpusob_vydeje text, hrazeno text,
    zdroj_soubor text
);

DO $$
DECLARE
    soubor text;
BEGIN
    FOR soubor IN
        SELECT f FROM pg_ls_dir('/data/raw/lek13') AS f
        WHERE f ~ '^LEK13_[0-9]{6}.*\.csv$'
        ORDER BY f
    LOOP
        CREATE TEMP TABLE lek13_jeden_soubor (LIKE raw.lek13) ON COMMIT DROP;
        ALTER TABLE lek13_jeden_soubor DROP COLUMN zdroj_soubor;
        EXECUTE format(
            'COPY lek13_jeden_soubor FROM %L WITH (FORMAT csv, DELIMITER '';'', HEADER, ENCODING ''WIN1250'')',
            '/data/raw/lek13/' || soubor
        );
        INSERT INTO raw.lek13 SELECT j.*, soubor FROM lek13_jeden_soubor AS j;
        DROP TABLE lek13_jeden_soubor;
    END LOOP;
END $$;

-- Přehled načtených řádků
SELECT 'dlp_lecivepripravky' AS tabulka, count(*) AS radku FROM raw.dlp_lecivepripravky
UNION ALL SELECT 'dlp_atc', count(*) FROM raw.dlp_atc
UNION ALL SELECT 'dlp_organizace', count(*) FROM raw.dlp_organizace
UNION ALL SELECT 'mr_hlaseni', count(*) FROM raw.mr_hlaseni
UNION ALL SELECT 'lek13', count(*) FROM raw.lek13
UNION ALL SELECT 'lek13 souborů', count(DISTINCT zdroj_soubor) FROM raw.lek13;
