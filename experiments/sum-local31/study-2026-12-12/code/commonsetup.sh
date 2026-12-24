set -eu
cd "$HOME/common-v1"
sha256sum --quiet -c docs/COMMON48.sha256
sha256sum --quiet -c common.sha
bash deps.sh >deps.log 2>&1 & dep=$!
sudo -n apt-get update -qq
sudo -n env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends build-essential
bash commonbuild.sh >build.log 2>&1 & b=$!
python3 qpanel.py common48 materialize
wait "$dep"
wait "$b"
export BINDIR=$PWD/build
pids=()
for j in {0..15};do SLURM_PROCID=$j SLURM_NTASKS=16 env/bin/python compareall.py common48 qa >qa$j.log 2>&1 & pids+=($!);done
for pid in "${pids[@]}";do wait "$pid";done
echo QA_OK
exec bash commonstart.sh
