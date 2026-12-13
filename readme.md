Versio 1.0

## Kääntöminen ja suorittaminen
Ohjelma ratkaisee Peng-Robinsonin tilanyhtälön annettujen parametrien pohjalta. Ohjelma käännetään ja ajetaan komennoilla:
  make
  pr.exe

## Ohjelman moodit
Ensimmäisenä ohjelma kysyy moodin, joita on neljä:
1 = isotermit
2 = P:n lasku kun (V,T) annettu
3 = V:n lasku kun (P,T) annettu
4 = T:n lasku kun (P,V) annettu

## Yksiköt
Muuttujien merkitykset ja yksiköt:
n = isotermin pisteiden lukumäärä
P = paine, Mpa (tuloksessa joko Psat tai Ppr)
V = moolitilavuus, cm^3/mol
T = lämpötila, K
Pc = kriittinen paine, Mpa
Tc = kriittinen lämpötila, K
ω = asentrinen tekijä, ei yksikköä
Vn, Vk = Peng-Robinsonin polynomimuodon juuret, cm^3/mol
Psat = Juuria Vn, Vk vastaava kylläisen höyryn höyrynpaine, Mpa
Ppr = Peng-Robinsonin yhtälön laskema paine
z1,z2,z3 = Peng-Robinsonin polynomimuodot juuret Z-yksiköissä (kompleksilukuja)
q = jakojäännös kun PR-polynomi jaetaan binomilla (z-z1)

## Isotermit
Tässä moodissa ohjelma laskee isotermit kun syötetään v tilavuuspistettä vakiolämpötilassa. Ohjelmalla annetaan n+1 syöteviä, joita ovat muodoltaan:
  n T Tc Pc ω
  v1 
  ...
  vn

Ohjelma tulostaa n+3 riviä, jotka ovat muotoa:
  n T Tc Pc ω
  Vn Vk Psat
  z1 z2 z3 q
  V1 P1
  ...
  Vn Pn

### Python ohjelma isotermien plottaukseen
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
  P T V1 V2
  z1 z2 z3 q
## T:n ratkaisu
Ohjelman syöterivi on muotoa:
  P V Tc Pc ω
Ja tuloste:
  P V T


  