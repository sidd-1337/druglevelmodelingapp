# Kvalita dat: co kontroly našly

Kontroly jsou v `sql/kontroly_kvality.sql` a běží nad surovými daty (schéma `raw`) i nad hotovým hvězdicovým schématem (schéma `dw`). Tenhle záznam shrnuje běh z 29. 11. 2026 nad daty staženými téhož dne.

```powershell
docker exec sukl-powerbi-db psql -U sukl -d sukl -f /sql/kontroly_kvality.sql
```

## Zdroje a rozsah

| Zdroj | Soubor | Řádků | Období |
|---|---|---:|---|
| DLP, léčivé přípravky | `dlp_lecivepripravky.csv` | 69 904 | snímek platný od 1. 12. 2026 |
| DLP, číselník ATC | `dlp_atc.csv` | 6 999 | tentýž snímek |
| DLP, organizace | `dlp_organizace.csv` | 3 615 | tentýž snímek |
| MR, hlášení o dodávkách | `mr_hlaseni.csv` | 84 566 | platnost dat 29. 11. 2026, historie od roku 1990 |
| LEK-13, výdeje z lékáren | 70 měsíčních souborů | 1 068 971 | leden 2021 až říjen 2026 |

## Shrnutí

Nejzávažnější nález je formátový: v LEK-13 chybí u 91 % řádků úvodní nuly v kódu SÚKL. Bez opravy by se výdeje nespojily s registrem a 978 612 řádků by vypadalo jako osiřelých. Po opravě zůstává 5 339 kódů, které v aktuálním registru opravdu nejsou. Hotové schéma nemá žádný osiřelý klíč a součet vydaných balení sedí na surová data.

## 1. Duplicity

| Kontrola | Nález | Co s tím |
|---|---:|---|
| LEK-13: více řádků pro stejný měsíc, kód a typ výdeje | 0 | Zrno faktové tabulky je tím potvrzené. |
| MR: úplně shodné řádky | 297 | Odstraněno v `stg.hlaseni` pomocí `SELECT DISTINCT`. |
| MR: stejné balení, typ, platnost a datum hlášení, ale jiný obsah | 90 | Ponecháno. Řádky se liší důvodem nebo náhradním přípravkem a nejde poznat, který je správný. |
| DLP: opakovaný kód SÚKL | 0 | |
| DLP organizace: zkratka držitele použitá ve více zemích | 317 | Zkratka sama není klíč. Klíč `dim_drzitel` je zkratka a země dohromady. |

## 2. Chybějící hodnoty

| Kontrola | Nález | Podíl | Poznámka |
|---|---:|---:|---|
| LEK-13: chybí konečná cena | 324 580 | 30,36 % | SÚKL cenu uvádí jen u hrazených přípravků. |
| LEK-13: chybí cena u hrazených přípravků | 3 326 | 0,44 % | Skutečná mezera v datech. |
| LEK-13: cena u nehrazených přípravků | 0 | 0 % | Odpovídá popisu datového rozhraní. |
| LEK-13: chybí počet DDD na balení | 248 865 | 23,28 % | DDD není pro všechny přípravky definovaná. |
| LEK-13: chybí držitel | 30 530 | 2,86 % | |
| DLP: chybí držitel | 1 652 | 2,36 % | V modelu řádek „Držitel neuveden“. |
| DLP: chybí způsob výdeje | 1 462 | 2,09 % | |
| MR: přerušení bez uvedeného důvodu | 8 544 | 28,51 % | V modelu skupina „Neuvedeno“. |
| MR: přerušení bez termínu obnovení | 16 442 | 54,87 % | |
| MR: přerušení bez náhradního přípravku | 532 | 1,78 % | |

Důsledek pro report: míry s cenou (`Hodnota výdejů Kč`, `Průměrná cena za balení Kč`) popisují jen hrazené přípravky. Počty balení popisují všechny.

## 3. Formát a rozsah

| Kontrola | Nález | Co s tím |
|---|---:|---|
| LEK-13: kód SÚKL kratší než 7 znaků | 975 539 | Soubory 2021.01 až 2026.04 mají kód bez úvodních nul (`12345` místo `0012345`). Opraveno funkcí `lpad`. |
| LEK-13: počet balení není celé číslo | 29 926 | Ponecháno jako desetinné číslo. Jde o výdeje části balení. |
| LEK-13: záporný nebo nulový počet balení | 0 | |
| LEK-13: chybějící měsíc v řadě | 0 | Všech 70 měsíců je přítomných. |
| MR: hlášení s platností mimo roky 2021 až 2026 | 44 603 | Do `fact_hlaseni` nejdou. 108 z nich má platnost až po roce 2026. |
| MR: hlášení s platností po 29. 11. 2026 | 201 | Ve faktové tabulce označeno `je_budouci = 1`. |
| MR: hlášení podané víc než 30 dní po začátku platnosti | 1 683 | Jen informace, držitelé hlásí se zpožděním. |
| MR: termín obnovení dřív než začátek přerušení | 1 | Ponecháno, termín obnovení se v mírách nepoužívá. |

LEK-13 má navíc ve dvou sloupcích jiné názvy v různých letech (`Držitel registrace` proti `Držitel registračního rozhodnutí`, `Počet DDD/balení` proti `Počet definovaných denních dávek/balení`). Pořadí sloupců je stejné, proto se soubory načítají podle pozice.

## 4. Osiřelé klíče ve zdrojích

| Kontrola | Nález | Co s tím |
|---|---:|---|
| LEK-13: kódy SÚKL, které nejsou v aktuálním DLP | 5 339 | 155 748 řádků a 5,50 % vydaných balení. Doplněno do `dim_pripravek` z posledního známého řádku, `je_v_dlp = 0`. |
| MR: kódy SÚKL, které nejsou v aktuálním DLP | 10 429 | 29 604 hlášení. Doplněno stejně. |
| LEK-13: kódy ATC, které nejsou v číselníku | 35 | 2 219 řádků. Doplněno do `dim_atc` s názvem „Kód není v číselníku ATC“. Osm z nich začíná písmenem Q, které číselník nezná vůbec. |
| LEK-13: držitel a země, které nejsou v číselníku | 1 | 3 řádky. Doplněno do `dim_drzitel`. |
| DLP: držitel a země, které nejsou v číselníku | 0 | |

Chybějící kódy jsou hlavně ve starších letech, protože DLP je jen aktuální snímek a zrušené registrace z něj mizí:

| Rok | Kódů mimo DLP | Podíl vydaných balení mimo DLP |
|---|---:|---:|
| 2021 | 4 390 | 15,81 % |
| 2022 | 3 673 | 9,99 % |
| 2023 | 2 906 | 5,57 % |
| 2024 | 2 285 | 1,65 % |
| 2025 | 1 734 | 0,46 % |
| 2026 | 1 129 | 0,12 % |

Důsledek pro report: u starších let má část výdejů jen název a ATC z LEK-13, bez síly, lékové formy a stavu registrace. Počty balení to neovlivní.

## 5. Osiřelé klíče v hotovém schématu

Všech 10 kontrol cizích klíčů z faktových tabulek do dimenzí vrací 0. Počet řádků i součet balení ve `fact_vydeje` se shoduje se surovými daty (1 068 971 řádků).

## 6. Nesrovnalosti mezi zdroji

| Kontrola | Nález | Co s tím |
|---|---:|---|
| ATC v LEK-13 se liší od ATC v DLP | 111 balení | 4 356 řádků. V modelu platí ATC z DLP. |
| Jedno balení má v LEK-13 v čase víc různých ATC | 107 balení | ATC se přečíslovává. Model drží jen aktuální zařazení. |
| ATC v MR se liší od ATC v DLP | 0 | |
| Držitel v LEK-13 se liší od držitele v DLP | 1 749 balení | 83 151 řádků. Držitel se v čase mění, model drží aktuálního. |
| Výdeje od července 2026 u balení, která DLP vede jako nedodávaná | 998 balení | 176 030 vydaných balení. Lékárny mohou doprodávat zásoby. |
| DLP uvádí „dodáván“, ale poslední hlášení je přerušení nebo ukončení | 1 177 balení | Zdroje se aktualizují nezávisle. Míra `Dodávaná balení` čte DLP, míra `Aktuálně přerušená balení` čte hlášení. |
| DLP uvádí „dodáván“, ale v MR není žádné hlášení | 1 354 balení | |
| Příznak SÚKL „poslední platné hlášení“ neodpovídá poslednímu hlášení podle data | 208 balení | Model určuje poslední hlášení podle data platnosti a data podání. |
| Balení s jiným počtem příznaků „poslední platné hlášení“ než 1 | 106 balení | Ze stejného důvodu se na příznak nespoléhám. |

Model tedy ukazuje historické výdeje podle dnešního zařazení přípravku (ATC a držitel). Pro přehled trhu to stačí, pro přesnou historii držitelů by byla potřeba dimenze s historií změn.

## 7. Logika výpadků

Výpadek je souvislá řada hlášení „přerušení“ u jednoho balení. Začíná přerušením, kterému nepředchází jiné přerušení, a končí nejbližším pozdějším hlášením jiného typu.

| Kontrola | Nález | Poznámka |
|---|---:|---|
| Začátky výpadků 2021 až 2026 | 13 567 | |
| Hlášení přerušení, která jen prodlužují běžící výpadek | 3 000 | Nepočítají se jako nový výpadek. |
| Výpadky bez známého konce | 1 141 | Trvají, nebo konec nikdo nenahlásil. Do průměrné délky se nepočítají. |
| Výpadky s nulovou délkou | 68 | Přerušení a obnovení ve stejný den. |
| Výpadky delší než 2 roky | 161 | Pravděpodobně zapomenutá hlášení obnovení, neověřováno ručně. |

Průměrná délka výpadku je u posledních let podhodnocená: dlouhé výpadky, které ještě neskončily, v ní chybí. Rok 2026 proto vychází kratší (58 dní) než starší roky a neznamená to zlepšení.

## Co kontroly nepokrývají

- Věcnou správnost hodnot proti jinému zdroji (například oficiálnímu seznamu cen a úhrad). SÚKL sám uvádí, že ceny v LEK-13 jsou vážené průměry z hlášení lékáren a soubory nezohledňují pozdější opravy hlášení.
- Úplnost hlášení lékáren a držitelů.
- Starší měsíční snímky DLP. Stav registru znám jen k prosinci 2026.
