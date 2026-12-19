Versio 1.0

## Kääntäminen ja suorittaminen
Ohjelma ratkaisee Peng-Robinsonin tilanyhtälön annettujen parametrien pohjalta. Ohjelma käännetään ja ajetaan komennoilla:

    make
    PR.exe

## Ohjelman moodit
Ohjelmalle voidaan antaa komentorivillä moodi, joka määrittää sen toiminnan.
<ol>
<li>isotermit, oletusarvo</li>
<li>P:n lasku kun (V,T) annettu</li>
<li>V:n lasku kun (P,T) annettu</li>
<li>T:n lasku kun (P,V) annettu</li>
</ol>

## Yksiköt
Muuttujien merkitykset ja yksiköt:
<ul>
<li>n = isotermin pisteiden lukumäärä</li>
<li>P = paine, MPa (tuloksessa joko Psat tai Ppr)</li>
<li>V = moolitilavuus, cm^3/mol</li>
<li>T = lämpötila, K</li>
<li>Pc = kriittinen paine, MPa</li>
<li>Tc = kriittinen lämpötila, K</li>
<li>ω = asentrinen tekijä, ei yksikköä</li>
<li>Vn, Vk = Peng-Robinsonin polynomimuodon juuret, cm^3/mol</li>
<li>Psat = Juuria Vn, Vk vastaava kylläisen höyryn höyrynpaine, MPa</li>
<li>Ppr = Peng-Robinsonin yhtälön laskema paine, MPa</li>
<li>z1, z2, z3 = Peng-Robinsonin polynomimuodon juuret Z-yksiköissä (kompleksilukuja)</li>
<li>q = jakojäännös kun PR-polynomi jaetaan binomilla (z-z1)</li>
</ul>

## Isotermit
Tässä moodissa ohjelma laskee isotermit kun syötetään n tilavuuspistettä vakiolämpötilassa. Ohjelmalla annetaan n+1 syöteriviä, joita ovat muodoltaan:

    n T Tc Pc ω
    V1 
    ...
    Vn

Ohjelma tulostaa n+3 riviä, jotka ovat muotoa:

    n T Tc Pc ω
    Vn Vk Psat
    z1 z2 z3 q
    V1 P1
    ...
    Vn Pn

### Python-ohjelma isotermien plottaukseen
Mukana tulevalla Python-ohjelmalla voidaan plotata lasketut isotermit.

Esimerkkisyöte vpoints.txt voidaan ajaa ja plotata komennoilla:

  PR.exe < vpoints.txt > result.txt
  python plot.py

## P:n ratkaisu
Ohjelman syöterivi on muotoa:

    T V Tc Pc ω

Ja tuloste:

    P V T
    V1 V2 Psat P_pr
    z1 z2 z3 q

## V:n ratkaisu
Ohjelman syöterivi on muotoa:

    P T Tc Pc ω

Ja tuloste:

    P V T
    V1 V2
    z1 z2 z3 q

Jos V:tä ei voida ratkaista yksikäsitteisesti, niin ohjelma tulostaa V = -1.

## T:n ratkaisu
Ohjelman syöterivi on muotoa:

    P V Tc Pc ω

Ja tuloste:

    P V T
    V1 V2


  