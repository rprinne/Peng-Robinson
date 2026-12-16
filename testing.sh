co2="304.13  7.3773  0.22394"
lines=(
  "216.59  100.0" 
  "250.00  200.0"
  "300.00  105.0"
  "303.83  105.37"
  "304.12  105.37"
  "304.13  105.37"
  "350.00  80.0"
  "250.00  26.93"
)

echo "Lasketaan V hiilidioksidille useilla eri (T, V)"
for line in "${lines[@]}"; do
  echo ""
  echo ""
  echo "(T, V) = $line"
  echo "   P    V    T"
  echo "   V1    V2    Psat    P_pr"
  ./PR.exe 2 <<< "$line $co2"
done