# Slovník metrik

Všech 15 měr modelu `SuklLeky`. Vzorce jsou stejné jako v `measures.dax` a v souborech `SuklLeky.SemanticModel/definition/tables/*.tmdl`. Kontrolní dotaz a ověřený výsledek ke každé míře je v `overeni_mer.md`.

Společné pojmy:

- **Balení** je jedna varianta přípravku s vlastním kódem SÚKL (například RITALIN 10MG TBL NOB 30).
- **Výdeje** jsou z hlášení lékáren LEK-13, leden 2021 až říjen 2026.
- **Registr** je snímek databáze léčivých přípravků (DLP) platný od 1. 12. 2026.
- **Hlášení** jsou oznámení držitelů registrace o zahájení, přerušení, obnovení a ukončení dodávek.

## 1. Základní agregace

### Vydaná balení

- **Definice:** kolik balení lékárny vydaly na recept, na žádanku a bez předpisu s omezením.
- **Vzorec:** `SUM ( fact_vydeje[pocet_baleni] )`
- **Z čeho:** `fact_vydeje.pocet_baleni` (LEK-13, sloupec Počet balení).
- **Pozor:** nejsou to celá čísla, lékárny hlásí i části balení. Běžný volný prodej v datech není.

### Hodnota výdejů Kč

- **Definice:** vydaná balení vynásobená konečnou prodejní cenou s DPH.
- **Vzorec:** `SUM ( fact_vydeje[hodnota_konecna_kc] )`
- **Z čeho:** `fact_vydeje.hodnota_konecna_kc`, spočítané v SQL jako `pocet_baleni * cena_konecna_s_dph`.
- **Pozor:** jen hrazené přípravky, u nehrazených SÚKL cenu neuvádí. Cena je vážený průměr z hlášení lékáren, ne oficiální cena. Není to výše úhrady ani doplatek.

### Balení v registru

- **Definice:** počet balení v registru léčivých přípravků.
- **Vzorec:** `COUNTROWS ( fact_registr )`
- **Z čeho:** `fact_registr`, jeden řádek na balení z DLP.
- **Pozor:** stav k prosinci 2026, filtr na datum na něj nepůsobí.

### Počet držitelů

- **Definice:** kolik různých držitelů registrace mají balení v registru.
- **Vzorec:** `DISTINCTCOUNT ( fact_registr[drzitel_key] )`
- **Z čeho:** `fact_registr.drzitel_key` (zkratka držitele a země z DLP).
- **Pozor:** balení bez uvedeného držitele se počítají jako jeden společný „Držitel neuveden“.

## 2. CALCULATE a kontext filtru

### Průměrná cena za balení Kč

- **Definice:** kolik korun průměrně stálo jedno vydané balení, vážené počtem balení.
- **Vzorec:**
  ```dax
  VAR BaleniSCenou =
      CALCULATE (
          [Vydaná balení],
          NOT ISBLANK ( fact_vydeje[cena_konecna_s_dph] )
      )
  RETURN
      DIVIDE ( [Hodnota výdejů Kč], BaleniSCenou )
  ```
- **Z čeho:** `hodnota_konecna_kc`, `pocet_baleni`, `cena_konecna_s_dph` ve `fact_vydeje`.
- **Pozor:** ve jmenovateli jsou jen balení se známou cenou. Jinak by nehrazené přípravky průměr uměle snižovaly.

### Podíl ATC skupiny na výdejích

- **Definice:** jakou část všech vydaných balení tvoří vybraná ATC skupina.
- **Vzorec:**
  ```dax
  VAR VsechnyAtc =
      CALCULATE ( [Vydaná balení], REMOVEFILTERS ( dim_atc ) )
  RETURN
      DIVIDE ( [Vydaná balení], VsechnyAtc )
  ```
- **Z čeho:** `fact_vydeje.pocet_baleni`, dimenze `dim_atc`.
- **Pozor:** ruší jen filtr na ATC. Filtr na rok, držitele nebo typ výdeje zůstává, takže podíl je vždy „v rámci toho, co je vybráno“.

### Dodávaná balení

- **Definice:** balení v registru, která se podle DLP dodávají na český trh.
- **Vzorec:** `CALCULATE ( [Balení v registru], fact_registr[je_dodavan] = 1 )`
- **Z čeho:** `fact_registr.je_dodavan` (DLP, sloupec DODAVKY).

### Podíl dodávaných balení

- **Definice:** kolik procent registrovaných balení se skutečně dodává.
- **Vzorec:** `DIVIDE ( [Dodávaná balení], [Balení v registru] )`
- **Z čeho:** dvě předchozí míry.
- **Pozor:** podíl je nízký (v celém registru kolem 14 %), protože registr obsahuje i balení, která držitel nikdy neuvedl na trh.

### Aktuálně přerušená balení

- **Definice:** balení v registru, jejichž poslední platné hlášení je přerušení dodávek.
- **Vzorec:**
  ```dax
  CALCULATE (
      [Balení v registru],
      dim_pripravek[stav_dodavek] = "Přerušeno"
  )
  ```
- **Z čeho:** `dim_pripravek.stav_dodavek`, odvozený v SQL z posledního hlášení s platností do 29. 11. 2026.
- **Pozor:** filtr je na dimenzi a na faktovou tabulku se přenese vztahem.

### Počet výpadků

- **Definice:** kolik nových výpadků dodávek začalo.
- **Vzorec:** `CALCULATE ( COUNTROWS ( fact_hlaseni ), fact_hlaseni[je_zacatek_vypadku] = 1 )`
- **Z čeho:** `fact_hlaseni.je_zacatek_vypadku`, spočítané v SQL funkcí `LAG`.
- **Pozor:** opakovaná hlášení přerušení u běžícího výpadku se nepočítají. Výpadek se řadí do měsíce, kdy začal platit.

### Průměrná délka výpadku (dny)

- **Definice:** průměrný počet dní od začátku výpadku do obnovení nebo ukončení dodávek.
- **Vzorec:**
  ```dax
  CALCULATE (
      AVERAGE ( fact_hlaseni[delka_vypadku_dny] ),
      fact_hlaseni[je_zacatek_vypadku] = 1
  )
  ```
- **Z čeho:** `fact_hlaseni.delka_vypadku_dny`, rozdíl mezi začátkem výpadku a nejbližším hlášením jiného typu.
- **Pozor:** jen ukončené výpadky. U posledních let je proto podhodnocená, dlouhé běžící výpadky v ní chybí.

## 3. Časové výpočty

Všechny časové míry potřebují kalendář `dim_datum`, který je označený jako tabulka kalendářních dat a má každý den v letech 2021 až 2026.

### Vydaná balení loni

- **Definice:** vydaná balení ve stejném období o rok dřív.
- **Vzorec:** `CALCULATE ( [Vydaná balení], SAMEPERIODLASTYEAR ( dim_datum[datum] ) )`
- **Z čeho:** `Vydaná balení`, `dim_datum.datum`.
- **Pozor:** pro celý rok 2026 vrátí celý rok 2025, i když data za 2026 končí říjnem. Porovnávat po měsících.

### Vydaná balení meziročně %

- **Definice:** o kolik procent se vydaná balení změnila proti stejnému období loni.
- **Vzorec:**
  ```dax
  VAR Letos = [Vydaná balení]
  VAR Loni = [Vydaná balení loni]
  RETURN
      IF (
          NOT ISBLANK ( Letos ) && NOT ISBLANK ( Loni ),
          DIVIDE ( Letos - Loni, Loni )
      )
  ```
- **Z čeho:** dvě předchozí míry.
- **Pozor:** pro rok 2021 a pro měsíce bez dat je prázdná, protože chybí jedna strana srovnání.

### Vydaná balení od začátku roku

- **Definice:** součet vydaných balení od 1. ledna do konce zobrazeného období.
- **Vzorec:** `TOTALYTD ( [Vydaná balení], dim_datum[datum] )`
- **Z čeho:** `Vydaná balení`, `dim_datum.datum`.
- **Pozor:** v listopadu a prosinci 2026 ukazuje stav k říjnu, novější data nejsou.

### Vydaná balení klouzavý průměr 3M

- **Definice:** průměr měsíčních výdejů za zobrazený měsíc a dva předchozí.
- **Vzorec:**
  ```dax
  VAR PosledniDen = MAX ( dim_datum[datum] )
  VAR TriMesice =
      DATESINPERIOD ( dim_datum[datum], PosledniDen, -3, MONTH )
  RETURN
      IF (
          NOT ISBLANK ( [Vydaná balení] ),
          CALCULATE (
              AVERAGEX ( VALUES ( dim_datum[rok_mesic] ), [Vydaná balení] ),
              TriMesice
          )
      )
  ```
- **Z čeho:** `Vydaná balení`, `dim_datum.datum`, `dim_datum.rok_mesic`.
- **Pozor:** v lednu a únoru 2021 je průměr jen z jednoho a ze dvou měsíců, starší data v modelu nejsou.
