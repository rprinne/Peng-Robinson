Versio 1.0

Ohjelma käyttää Peng-Robinsonin tilanyhtälöä ja laskee hiilidioksidin isotermin. Ohjelman syöte on n+1 riviä, ja ne ovat muotoa:
  n mode T Tc Pc ω
  v1 
  ...
  vn

Ohjelma tulostaa n+2 riviä, jotka ovat muotoa:
  n mode T Tc Pc ω
  Vn, Vk, Psat
  V1, P1
  ...
  Vn, Pn

Tc, Pc, ω = Peng-Robinsonin yhtälön parametrit
kriittiinen lämpötila (K), kriittinen paine (Mpa) ja asentrisuustekijä
P = paine, Mpa
V = moolitilavuudet, cm^3/mol
T = lämpötila, K
Vn, Vk = isotermin binodaalipisteet
n = v-pisteiden lukumäärä
mode = ei vielä käytössä

Ohjelma käännetään komennolla:
  make

Python ohjelmalla voidaan plotata lasketut isotermit.

Esimerkkisyöte vpoints.txt voidaan ajaa ja plotata komennoila:
  PR.exe < vpoints.txt > result.txt
  plot.py
  