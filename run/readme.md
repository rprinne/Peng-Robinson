Bash-skriptit PR-ohjelman ajoon.

isotherms.sh ajaa PR-ohjelman eri T:n arvoilla ja kirjoittaa tulostukset txt-tiedostoihin kansioon isotherms. Tämän jälkeen skripti piirtää lasketut isotermit pythonilla käyttämällä ohjelmaa plot.py.

testing.sh määrittelee joukon testauskolmikoita (P,V,T) hiilidioksidille. Nämä perustuvat NIST-tietokantaan: webbook.nist.gov/chemistry/fluid/
Tämän jälkeen skripti poista vuoron perään yhden muuttujista ja laskee sen muiden kahden perusteella.

Huom, skriptit tehty ja ajettu Windowsilla. Linuxilla täytyy ehkä muuttaa joitain yksityiskohtia.