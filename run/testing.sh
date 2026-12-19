#!/bin/bash
co2="304.1282  7.3773  0.22394"

# Testikolmikot (P, V, T) NIST-tietokannasta
cases=(
  "2.0     0.5000     253.65"  # 1. Tasapainopiste (V1, V2) = (0.042755, 0.83764) l/mol
  "1.5     1.1733     250.00"  # 2. höyryfaasi
  "2.0     0.042039   250.00"  # 3. nestefaasi
  "7.3770	 0.083991	  304.12"  # 4. Lähellä kriittistä pistettä
  "7.3773  0.10294    304.13"  # 5. Kriittinen piste
  "18.000  0.078397   350.00"  # 6. Ylikriittinen piste
  "794.76  0.037345   870.00"  # 7. Äärimämmäinen paine ja lämpötila
)

i=1
echo "Lasketaan P hiilidioksidille useilla eri (T, V)"
for case in "${cases[@]}"; do
  read -r P V T <<< "$case"
  V=$(echo "(1000*$V)" | bc -l)
  echo ""
  echo "Case $i"
  echo "(Tc, Pc, w) = $co2"
  echo "(P, V, T) = ($P, $V, $T)"
  echo "   P    V    T"
  echo "   V1    V2    Psat    P_pr"
  echo "(T,V) -> P"
  ../PR.exe 2 <<< "$T $V $co2"
  echo ""
  echo "(P,T) -> V"
  ../PR.exe 3 <<< "$P $T $co2"
  echo ""
  echo "(P,V) -> T"
  ../PR.exe 4 <<< "$P $V $co2"
  echo ""
  echo "--------------------------------------------------"
  i=$(expr $i + 1)
done