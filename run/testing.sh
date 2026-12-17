#!/bin/bash
co2="304.13  7.3773  0.22394"

# P (MPa)                V (cm^3/mol)           T (K)    Regime / What it tests
cases=(
  "0.51598361240234680   100.0                  216.59"  # 1. Triple-point two-phase dome (low Tr, Psat/Tsat, V=-1)
  "1.7708501121680418    200.0                  250.00"  # 2. Mid-dome two-phase equilibrium (Psat/Tsat, V=-1)
  "1.5000000000000000    1173.0750593459952     250.00"  # 3. Metastable 3-root vapor (P < Psat, F1 > F2, V > V2)
  "2.0000000000000000    41.092902415883081     250.00"  # 4. Metastable 3-root liquid (P > Psat, F1 < F2, V < V1)
  "7.3763046974481927    105.37                 304.12"  # 5. Near-critical dome (Tc - 0.01 K, root coalescence)
  "7.3779347902108050    105.37                 304.13"  # 6. Critical isotherm (T = Tc, P >= Pc branch)
  "18.744015318245317    80.0                   350.00"  # 7. Supercritical fluid (T > Tc, P > Pc)
  "7595.6636814511130    26.93                  250.00"  # 8. Extreme high-P liquid (V -> b+ co-volume limit)
)

i=1
echo "Lasketaan P hiilidioksidille useilla eri (T, V)"
for case in "${cases[@]}"; do
  read -r P V T <<< "$case"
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