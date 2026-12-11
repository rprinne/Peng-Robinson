Versio 1.0

Ohjelma käyttää Peng-Robinsonin tilanyhtälöä ja laskee hiilidioksidin isotermin. Ohjelman syöte on n+1 riviä, ja ne ovat muotoa:
  n mode T
  v1 
  ...
  vn

Ohjelma tulostaa n+1 riviä, jotka ovat muotoa:
  n mode
  P1, V1, T, Vn, Vk, Psat
  ...
  Pn, Vn, T, Vn, Vk, Psat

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
  