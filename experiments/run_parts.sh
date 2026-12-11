#!/bin/bash
# Run experiments/run.jl <PLAN> split in parts, one process per physical core (Linux), from the root
# of the repository. Env: PLAN (default record), NAME (CSV prefix, default PLAN), JULIA (default
# julia), CPULIST (CPUs to use, default one per physical core), NP (parts run here, default all the
# CPUs of CPULIST), NPARTS (parts of the whole launch, default NP), FIRST (first part run here,
# default 1). Output: results/NAME_part{FIRST..}.{csv,meta.txt}, logs/NAME/part*.log.
set -euo pipefail

PLAN=${PLAN:-record}
NAME=${NAME:-$PLAN}
JULIA=${JULIA:-julia}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1

echo "== $(date -Is) on $(hostname)"
lscpu | grep -E 'Model name|^Socket|Thread|^CPU\(s\)'
echo "commit $(git rev-parse HEAD) dirty $(git status --porcelain -- src experiments | wc -l)"
"$JULIA" --version
"$JULIA" --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

CPUS=(${CPULIST:-$(lscpu -p=CPU,CORE | grep -v '^#' | sort -t, -k2,2n -u | cut -d, -f1)})
NP=${NP:-${#CPUS[@]}}
NPARTS=${NPARTS:-$NP}
FIRST=${FIRST:-1}
echo "plan $PLAN, name $NAME, parts $FIRST..$((FIRST+NP-1)) of $NPARTS (cpus ${CPUS[*]:0:$NP})"
mkdir -p "logs/$NAME"
for j in $(seq 1 "$NP"); do
    i=$((FIRST+j-1))
    taskset -c "${CPUS[$((j-1))]}" "$JULIA" --startup-file=no --project=. \
        experiments/run.jl "$PLAN" "$NAME" "$i" "$NPARTS" > "logs/$NAME/part$i.log" 2>&1 &
done
wait
echo "== $(date -Is) done; csv files: $(ls results/${NAME}_part*.csv | wc -l)"
