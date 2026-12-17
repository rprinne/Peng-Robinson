#!/bin/bash
co2="304.13  7.3773  0.22394"
n=570

# Kriittisen pisteen lähistö
# Ts=(
#   "304"
#   "304.5"
#   "304.1"
#   "304.11"
#   "304.12"
#   "304.13"
# )

Ts=(
  "260"
  "280"
  "290"
  "304.13"
  "322"
  "350"
)

mkdir -p ./isotherms
rm -f ./isotherms/result*.txt

for T in "${Ts[@]}"; do
  {
    echo "$n $T $co2"

    i=1
    v=30
    while [ $i -le $n ]
    do
      echo "$v"
      ((v++))
      ((i++))
    done
  } | ../PR.exe 1 > "./isotherms/result${T}.txt"
done

python.exe ../plot.py