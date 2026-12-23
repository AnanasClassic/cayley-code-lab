set -eu
mkdir -p build
jobs=()
bash build_rw.sh >rw.log 2>&1 & jobs+=($!)
for solver in geosearch wide modelwide impulse temper historywide;do
 g++ -std=c++17 -O3 -march=native -o build/$solver $solver.cpp & jobs+=($!)
done
for j in "${jobs[@]}"; do wait "$j"; done
sha256sum build/{geosearch,modelwide,wide,rw,impulse,temper,historywide} > binary.sha
echo READY
