-- 05_export.sql
-- Export hvězdicového schématu do CSV pro Power BI (UTF-8, čárka jako oddělovač, tečka
-- jako desetinný oddělovač, datum ve tvaru RRRR-MM-DD). Soubory skončí v powerbi/data/export.

COPY (SELECT * FROM dw.dim_datum ORDER BY datum)
    TO '/data/export/dim_datum.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.dim_atc ORDER BY atc_kod)
    TO '/data/export/dim_atc.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.dim_drzitel ORDER BY drzitel_key)
    TO '/data/export/dim_drzitel.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.dim_pripravek ORDER BY kod_sukl)
    TO '/data/export/dim_pripravek.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.fact_vydeje ORDER BY datum, kod_sukl, typ_vydeje)
    TO '/data/export/fact_vydeje.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.fact_hlaseni ORDER BY hlaseni_id)
    TO '/data/export/fact_hlaseni.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
COPY (SELECT * FROM dw.fact_registr ORDER BY kod_sukl)
    TO '/data/export/fact_registr.csv' WITH (FORMAT csv, HEADER, ENCODING 'UTF8');
