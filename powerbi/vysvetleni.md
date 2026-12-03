# Vysvětlení pro pohovor

Tenhle soubor je pro tebe, ne pro čtenáře repozitáře. Projdi ho s otevřeným Power BI a každou míru si zkus na kartě nebo v matici, dokud ji neumíš vysvětlit vlastními slovy.

## Tři pojmy, bez kterých DAX nedává smysl

**Kontext filtru.** Každé číslo ve vizuálu se počítá jen z řádků, které projdou filtry: průřezy, řádek a sloupec matice, kliknutí v jiném grafu. Míra `SUM ( fact_vydeje[pocet_baleni] )` je pořád stejná, ale v buňce „2025 / březen“ sečte jen březen 2025.

**Vztahy přenášejí filtr z dimenze na fakta.** Filtr na `dim_atc[atc1_nazev]` se vztahem `atc_kod` přenese na všechny tři faktové tabulky. Opačně ne: vztahy jsou jednosměrné, od strany „1“ ke straně „*“.

**CALCULATE mění kontext filtru.** Vezme výraz a spočítá ho v pozměněných filtrech. Filtr může přidat (`sloupec = hodnota`), odebrat (`REMOVEFILTERS`) nebo nahradit (časové funkce). Je to jediná funkce, která tohle umí, proto je ve většině měr.

## Proč model vypadá takhle

- **Hvězdicové schéma.** Tři faktové tabulky (výdeje, hlášení, registr) a čtyři dimenze (datum, přípravek, ATC, držitel). Fakta obsahují čísla a klíče, dimenze popisy. Filtruje se přes dimenze, sčítá se ve faktech.
- **Tři faktové tabulky** proto, že každá má jiné zrno: výdej je měsíc krát balení krát typ výdeje, hlášení je jedna událost, registr je jedno balení ke dni snímku. Sloučit je do jedné tabulky nejde bez duplikování řádků.
- **Sdílené dimenze.** Všechny tři tabulky faktů se vážou na stejné `dim_atc`, `dim_pripravek` a `dim_drzitel`. Jeden průřez na ATC proto filtruje výdeje i výpadky najednou.
- **ATC a držitel jsou ve faktech i v `dim_pripravek`.** Ve faktech jsou klíče kvůli vztahům na dimenze. Kdyby vedl vztah jen přes `dim_pripravek` dál na `dim_atc`, bylo by to schéma sněhové vločky: funguje, ale filtry jdou přes dva vztahy a model je hůř čitelný.
- **Kalendář má celé roky**, i když data končí říjnem 2026. Časové funkce vyžadují souvislou řadu dnů bez mezer.
- **Automatické datum a čas je vypnuté.** Jinak Power BI vytváří ke každému sloupci s datem skrytou tabulku a model zbytečně roste.

## Míry jednu po druhé

### Vydaná balení

```dax
SUM ( fact_vydeje[pocet_baleni] )
```

Nejjednodušší míra: součet sloupce v aktuálním kontextu filtru. Na pohovoru řekni, proč je to míra a ne přetažený sloupec: míru jde použít uvnitř dalších měr a má jedno místo, kde se definuje.

### Hodnota výdejů Kč

```dax
SUM ( fact_vydeje[hodnota_konecna_kc] )
```

Sloupec `hodnota_konecna_kc` je už v SQL spočítaný jako balení krát cena. Důvod: cenu za kus sčítat nejde, hodnotu ano. Alternativa v DAX by byla `SUMX ( fact_vydeje, fact_vydeje[pocet_baleni] * fact_vydeje[cena_konecna_s_dph] )`, která násobí řádek po řádku. Výsledek je stejný, předpočítaný sloupec je rychlejší a jde zkontrolovat v SQL.

### Balení v registru

```dax
COUNTROWS ( fact_registr )
```

Tabulka `fact_registr` nemá žádné číslo k sečtení, jen řádky. Počet řádků v kontextu filtru je počet balení. `COUNTROWS` je čistší než `COUNT` nad sloupcem, protože nezávisí na tom, jestli má sloupec prázdné hodnoty.

### Počet držitelů

```dax
DISTINCTCOUNT ( fact_registr[drzitel_key] )
```

Počet různých hodnot klíče. Počítám ho nad faktovou tabulkou, ne nad dimenzí: `COUNTROWS ( dim_drzitel )` by vrátil všech 3 617 organizací z číselníku bez ohledu na to, jestli mají nějaké balení a jestli projdou filtrem na ATC. Filtr na ATC se totiž přenáší na fakta, ne na jinou dimenzi.

### Průměrná cena za balení Kč

```dax
VAR BaleniSCenou =
    CALCULATE (
        [Vydaná balení],
        NOT ISBLANK ( fact_vydeje[cena_konecna_s_dph] )
    )
RETURN
    DIVIDE ( [Hodnota výdejů Kč], BaleniSCenou )
```

Dvě věci k vysvětlení:

1. **Proč ne `AVERAGE ( cena )`.** To by byl prostý průměr přes řádky: balení vydané jednou by mělo stejnou váhu jako balení vydané milionkrát. Správně je vážený průměr, tedy celková hodnota dělená celkovým počtem kusů.
2. **Proč CALCULATE ve jmenovateli.** Hodnota existuje jen u řádků s cenou. Kdybych dělil všemi baleními, nehrazené přípravky by průměr stáhly dolů. `CALCULATE` přidá ke stávajícímu kontextu filtr „cena není prázdná“.

`DIVIDE` místo lomítka: při dělení nulou vrátí prázdnou hodnotu místo chyby. `VAR` ukládá mezivýsledek, míra se pak čte shora dolů.

### Podíl ATC skupiny na výdejích

```dax
VAR VsechnyAtc =
    CALCULATE ( [Vydaná balení], REMOVEFILTERS ( dim_atc ) )
RETURN
    DIVIDE ( [Vydaná balení], VsechnyAtc )
```

Učebnicový příklad změny kontextu. V řádku „N – nervový systém“ čitatel vidí jen skupinu N. Jmenovatel je stejná míra, ale `REMOVEFILTERS ( dim_atc )` z kontextu odstraní všechny filtry na tabulce ATC, takže vidí všechny skupiny. Filtr na rok zůstává, proto je to podíl v rámci vybraného roku.

Otázka na doplnění: co kdybych napsal `REMOVEFILTERS ( dim_atc[atc1_nazev] )`? Zrušil by se filtr jen na jednom sloupci. Při sestupu v hierarchii na druhou úroveň by pak podíl byl „v rámci nadřazené skupiny“, ne v rámci celku.

### Dodávaná balení

```dax
CALCULATE ( [Balení v registru], fact_registr[je_dodavan] = 1 )
```

`CALCULATE` s jednoduchým filtrem na sloupec. Pozor na detail: tenhle zápis filtr na sloupci `je_dodavan` **nahrazuje**. Kdyby byl na stránce průřez `je_dodavan = 0`, míra by ho přebila a pořád ukazovala dodávaná balení. Kdybys chtěl průřez respektovat, obalíš podmínku funkcí `KEEPFILTERS`.

### Podíl dodávaných balení

```dax
DIVIDE ( [Dodávaná balení], [Balení v registru] )
```

Míra složená ze dvou měr. Výhoda skládání: když se změní definice „dodávaného balení“, opravíš ji na jednom místě.

### Aktuálně přerušená balení

```dax
CALCULATE (
    [Balení v registru],
    dim_pripravek[stav_dodavek] = "Přerušeno"
)
```

Filtr je na sloupci dimenze, počítají se řádky faktové tabulky. Spojuje je vztah `fact_registr[kod_sukl]` na `dim_pripravek[kod_sukl]`. Dobrá ukázka toho, že filtr z dimenze teče po vztahu do faktů.

Stav dodávek je atribut přípravku, proto je v dimenzi. Počítá se v SQL z posledního hlášení funkcí `ROW_NUMBER`.

### Počet výpadků

```dax
CALCULATE ( COUNTROWS ( fact_hlaseni ), fact_hlaseni[je_zacatek_vypadku] = 1 )
```

Těžká práce je v SQL. Držitel často pošle několik přerušení po sobě, když prodlužuje termín. Kdybych počítal všechna hlášení přerušení, jeden dlouhý výpadek by se započítal třeba pětkrát. V SQL proto funkce `LAG` zjistí typ předchozího hlášení u stejného balení a jako začátek výpadku označí jen přerušení, kterému jiné přerušení nepředchází.

### Průměrná délka výpadku (dny)

```dax
CALCULATE (
    AVERAGE ( fact_hlaseni[delka_vypadku_dny] ),
    fact_hlaseni[je_zacatek_vypadku] = 1
)
```

Tady je prostý `AVERAGE` správně: každý výpadek má stejnou váhu. `AVERAGE` přeskakuje prázdné hodnoty, takže běžící výpadky bez konce se do průměru nepočítají. To je také slabina míry: u posledních let chybí dlouhé výpadky, které ještě neskončily, a průměr vychází kratší. Na pohovoru to řekni sám, je to lepší než čekat na dotaz.

### Vydaná balení loni

```dax
CALCULATE ( [Vydaná balení], SAMEPERIODLASTYEAR ( dim_datum[datum] ) )
```

`SAMEPERIODLASTYEAR` vezme data, která jsou právě v kontextu (třeba 1. až 31. března 2025), a vrátí stejné dny o rok dřív. `CALCULATE` jimi nahradí filtr na kalendáři. Podmínky, aby to fungovalo: kalendář má každý den, je označený jako tabulka kalendářních dat a faktová tabulka je na něj napojená vztahem.

Slabina: pro celý rok 2026 vrátí celý rok 2025, i když data za 2026 končí říjnem. Proto se meziroční srovnání čte po měsících.

### Vydaná balení meziročně %

```dax
VAR Letos = [Vydaná balení]
VAR Loni = [Vydaná balení loni]
RETURN
    IF (
        NOT ISBLANK ( Letos ) && NOT ISBLANK ( Loni ),
        DIVIDE ( Letos - Loni, Loni )
    )
```

Vzorec je (letos minus loni) děleno loni. `IF` hlídá okraje: bez něj by listopad 2026 ukázal −100 %, protože letošní hodnota neexistuje a prázdná hodnota se v odčítání chová jako nula. `IF` bez třetího argumentu vrací prázdnou hodnotu a vizuál takový řádek skryje.

### Vydaná balení od začátku roku

```dax
TOTALYTD ( [Vydaná balení], dim_datum[datum] )
```

Kumulace od 1. ledna do posledního dne v kontextu. Je to zkratka za `CALCULATE ( [Vydaná balení], DATESYTD ( dim_datum[datum] ) )`. V buňce „březen 2025“ sečte leden až březen 2025, každý rok začíná znovu od nuly.

### Vydaná balení klouzavý průměr 3M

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

Nejsložitější míra, čti ji po krocích:

1. `PosledniDen` je poslední den v aktuálním kontextu, v buňce „březen 2025“ tedy 31. 3. 2025.
2. `DATESINPERIOD` vrátí všechny dny tři měsíce zpět od toho dne: 1. 1. až 31. 3. 2025.
3. `CALCULATE` tímhle obdobím nahradí filtr na kalendáři.
4. `VALUES ( dim_datum[rok_mesic] )` v novém kontextu vrátí tři měsíce. `AVERAGEX` pro každý spočítá `[Vydaná balení]` a výsledky zprůměruje.
5. `IF` míru skryje v měsících, kde nejsou žádná data.

Proč `AVERAGEX` a ne součet dělený třemi: na začátku řady (leden 2021) existuje jen jeden měsíc a dělení třemi by dalo nesmysl. `AVERAGEX` dělí počtem měsíců, které mají hodnotu.

V SQL je totéž jedna window funkce: `AVG(baleni) OVER (ORDER BY rok_mesic ROWS BETWEEN 2 PRECEDING AND CURRENT ROW)`.

## Deset otázek, které můžeš dostat

**1. Jaký je rozdíl mezi mírou a počítaným sloupcem?**
Počítaný sloupec se spočítá jednou při načtení dat pro každý řádek a uloží se do modelu. Míra se počítá až ve vizuálu podle aktuálního kontextu filtru. Sloupec použiju, když potřebuju hodnotu na řádku (na osu, do průřezu), míru pro všechno, co se agreguje. V tomhle modelu žádný počítaný sloupec v DAX není, řádkové výpočty jsem udělal už v SQL.

**2. Co je hvězdicové schéma a proč ho Power BI chce?**
Faktové tabulky s čísly a klíči uprostřed, kolem dimenze s popisy, vztahy 1:N z dimenze na fakta. Engine Power BI je sloupcový a nejlíp komprimuje úzké faktové tabulky s málo různými hodnotami. Filtry z dimenzí se šíří jedním směrem, takže DAX je jednoduchý a předvídatelný. U jedné široké tabulky by se popisy opakovaly na každém řádku a míry jako podíl na celku by se psaly hůř.

**3. Co dělá CALCULATE?**
Vyhodnotí výraz v pozměněném kontextu filtru. Filtry v argumentech přidá ke stávajícím, a pokud je na stejném sloupci už filtr, nahradí ho. Příklad z modelu: `Podíl ATC skupiny na výdejích` počítá stejnou míru dvakrát, podruhé s `REMOVEFILTERS ( dim_atc )`.

**4. Jaký je rozdíl mezi kontextem řádku a kontextem filtru?**
Kontext filtru říká, které řádky jsou vidět, a vzniká z vizuálu a průřezů. Kontext řádku říká, na kterém řádku právě jsem, a vzniká v iterátorech jako `SUMX` nebo `AVERAGEX` a v počítaných sloupcích. V klouzavém průměru `AVERAGEX` prochází měsíce jeden po druhém (kontext řádku) a míra uvnitř si z aktuálního měsíce udělá filtr. Tomu se říká přechod kontextu.

**5. Proč potřebuješ samostatnou kalendářní tabulku?**
Časové funkce jako `SAMEPERIODLASTYEAR` nebo `TOTALYTD` posouvají data a potřebují souvislou řadu dnů bez mezer. Faktová tabulka má jen první dny měsíců, kde jsou data. Kalendář navíc slouží oběma faktovým tabulkám s datem, takže jeden průřez na rok filtruje výdeje i výpadky.

**6. Kde jsi použil window funkce a proč?**
Na třech místech. `LAG` a `MIN ... OVER` s rámcem „všechny následující řádky“ při skládání výpadků z jednotlivých hlášení. `ROW_NUMBER` pro výběr posledního známého řádku ke každému balení. A v kontrolních dotazech `LAG(…, 12)`, `SUM OVER (PARTITION BY rok)` a `AVG OVER (ROWS BETWEEN 2 PRECEDING …)` pro ověření časových měr. Společné mají to, že potřebuju hodnotu z jiného řádku a přitom neztratit ten aktuální, což `GROUP BY` neumí.

**7. Na jaké problémy v datech jsi narazil?**
Největší byl formát: v souborech LEK-13 do dubna 2026 chybí u kódu SÚKL úvodní nuly, takže se 91 % řádků nespojilo s registrem. Další: 5 339 kódů z výdejů už v aktuálním registru není, 297 hlášení bylo v datech dvakrát, u 111 balení se liší ATC mezi zdroji a příznak „poslední platné hlášení“ u 208 balení neodpovídá datům. Všechno je v `kvalita_dat.md` včetně toho, jak jsem to vyřešil.

**8. Jak jsi řešil výdeje u přípravků, které nejsou v registru?**
Doplnil jsem je do dimenze přípravků z posledního řádku, kde se kód vyskytl, a označil sloupcem `je_v_dlp = 0`. Alternativy byly horší: zahodit je znamená přijít o 5,5 % vydaných balení, nechat je bez záznamu v dimenzi znamená prázdný řádek ve vizuálech a rozbitou referenční integritu.

**9. Jak víš, že čísla v reportu sedí?**
Ke každé míře mám kontrolní dotaz v SQL nad stejnými tabulkami a skript, který výsledek z Power BI a z SQL porovná. Při posledním běhu se shodlo všech 347 porovnaných hodnot. Kontroluju i mezi vrstvami: součet balení ve faktové tabulce se rovná součtu v surových souborech.

**10. Co bys udělal jinak nebo dál?**
Tři věci. Zaprvé historii změn v dimenzi přípravků (pomalu se měnící dimenze typu 2), protože teď se historické výdeje řadí podle dnešního držitele a ATC. Zadruhé starší snímky registru, aby šel sledovat vývoj počtu registrovaných balení. Zatřetí oficiální seznam cen a úhrad, protože LEK-13 má jen průměrné ceny a doplatky pacientů z něj spočítat nejdou.

## Co o projektu říkat poctivě

- Data jsou veřejná otevřená data SÚKL, nic jsem negeneroval.
- U každé části řekni, co dělá a proč, a že čísla jsou ověřená proti SQL. Na otázku, jak projekt vznikal, odpověz pravdivě.
- Vizuály sis naklikal sám.
- Ceny jsou orientační průměry, ne oficiální ceny. Úhrady a doplatky v datech nejsou.
