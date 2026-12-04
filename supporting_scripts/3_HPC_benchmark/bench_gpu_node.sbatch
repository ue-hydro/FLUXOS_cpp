#!/bin/bash
# FLUXOS CPU vs GPU benchmark on ONE Deucalion A100 node (4 GPUs, 128 cores).
#   sbatch --export=ALL,BASE=/projects/F202608177CPCAA2/diogo/fluxos_perf bench_gpu_node.sbatch
# BASE holds src/ (FLUXOS sources), alc20/ (base case) and this kit.
#SBATCH -J fluxos_bench
#SBATCH -A f202608177cpcaa2g
#SBATCH -p dev-a100-40
#SBATCH -N 1
#SBATCH --gres=gpu:4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=32
#SBATCH -t 02:30:00
#SBATCH -o fluxos_bench_%j.out
set -uo pipefail
BASE=${BASE:?set BASE}
KIT=$BASE/kit
RUN=$BASE/run_$SLURM_JOB_ID
mkdir -p "$RUN"; cd "$RUN"
RES=$RUN/results.csv
echo "case,label,backend,ranks,threads_or_gpus,steps,cells,wall_s,output_s,mcell_steps_s,active_pct,rebalances,status" > "$RES"
nvidia-smi -L; lscpu | grep -E "Model name|^CPU\(s\)"

# ---- build on this node --------------------------------------------------
BUILD_JOBS=64 bash "$KIT/build_deucalion.sh" "$BASE/src" "$RUN/build" || exit 1
CPU=$RUN/build/cpu_mpi/bin/fluxos_mpi
GPU=$RUN/build/gpu_mpi/bin/fluxos_cuda
module purge
module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a HDF5/1.14.0-gompi-2023a \
            Python/3.11.3-GCCcore-12.3.0 SciPy-bundle/2023.07-gfbf-2023a

# ---- cases ---------------------------------------------------------------
cp -r "$BASE/alc20" "$RUN/cases_alc20"
python3 "$KIT/make_cases.py" "$RUN/cases_alc20" "$RUN/cases" \
    --factors 2 4 8 16 32 --minutes 60 30 15 8 4
python3 "$KIT/make_cases.py" "$RUN/cases_alc20" "$RUN/cases" \
    --factors 16 --minutes 4 --rain-mm-h 30
mv "$RUN/cases_alc20" "$RUN/cases/alc20"

# run CASE LABEL NRANKS NTHREADS_OR_GPUS KIND [ENV...]
run () {
  local c=$1 label=$2 n=$3 t=$4 kind=$5; shift 5
  local d=$RUN/cases/$c od=out_$label
  cd "$d"; rm -rf "$od"; mkdir -p "$od"
  sed "s/\"OUTPUT_FOLDER\": \"out\"/\"OUTPUT_FOLDER\": \"$od\"/" modset.json > modset_$label.json
  local log=$d/$label.log st=ok
  if [ "$kind" = gpu ]; then
    env "$@" timeout 1200 srun --overlap -n "$n" --gpus-per-task=1 -c 32 --cpu-bind=cores \
        "$GPU" modset_$label.json > "$log" 2>&1 || st=fail
  else
    env OMP_NUM_THREADS="$t" OMP_PROC_BIND=close OMP_PLACES=cores "$@" timeout 1200 \
        srun --overlap -n "$n" -c "$t" --cpu-bind=cores "$CPU" modset_$label.json > "$log" 2>&1 || st=fail
  fi
  local p; p=$(grep Performance "$log" | tail -1)
  local steps cells wall outp mcs act
  steps=$(sed -E 's/.*Performance: ([0-9]+) steps.*/\1/' <<<"$p")
  cells=$(sed -E 's/.* \| ([0-9]+) cells.*/\1/' <<<"$p")
  wall=$(sed -E 's/.*wall ([0-9.]+) s.*/\1/' <<<"$p")
  outp=$(sed -E 's/.*output ([0-9.]+) s.*/\1/' <<<"$p")
  mcs=$(sed -E 's/.* ([0-9.]+) Mcell-steps.*/\1/' <<<"$p")
  act=$(sed -E 's/.*active tiles ([0-9.]+)%.*/\1/' <<<"$p")
  [ -z "$p" ] && st=fail
  local nrb; nrb=$(grep -c "^Rebalance" "$log")
  echo "$c,$label,$kind,$n,$t,$steps,$cells,$wall,$outp,$mcs,$act,$nrb,$st" >> "$RES"
  echo "[$(date +%T)] $c $label: ${p:-FAILED (see $log)}"
}
cmp_out () { python3 "$KIT/compare_outputs.py" "$RUN/cases/$1/out_$2" "$RUN/cases/$1/out_$3" | tail -4; }

# ---- 1. correctness: CPU vs GPU, 1 vs 4 GPUs, CPU 1 vs 4 ranks -----------
for c in alc20 alc10; do
  run $c cpu1x32 1 32 cpu
  run $c cpu4x8 4 8 cpu
  run $c gpu1 1 1 gpu
  run $c gpu4 4 4 gpu
  echo "== $c CPU 1 rank vs 4 ranks";   cmp_out $c cpu1x32 cpu4x8
  echo "== $c GPU 1 vs 4 GPUs";          cmp_out $c gpu1 gpu4
  echo "== $c CPU vs GPU";               cmp_out $c cpu1x32 gpu1
done

# ---- 2. scaling ------------------------------------------------------------
for c in alc5 alc2p5 alc1p25 alc0p625 alc1p25_rain; do
  run $c cpu1x128 1 128 cpu
  run $c cpu4x32 4 32 cpu
  run $c gpu1 1 1 gpu
  run $c gpu2 2 2 gpu
  run $c gpu4 4 4 gpu
done
run alc1p25 gpu1_noskip 1 1 gpu FLUXOS_DRY_SKIP=0
run alc1p25 cpu1x128_noskip 1 128 cpu FLUXOS_DRY_SKIP=0
# load balancing off (equal-width strips) for comparison
for c in alc2p5 alc1p25 alc0p625; do
  run $c gpu4_norebal 4 4 gpu FLUXOS_REBALANCE_STEPS=0
  run $c cpu4x32_norebal 4 32 cpu FLUXOS_REBALANCE_STEPS=0
done
echo "== alc2p5 GPU 4 balanced vs not (must be identical)"; cmp_out alc2p5 gpu4 gpu4_norebal
echo "== alc1p25 GPU 1 vs 4 GPUs"; cmp_out alc1p25 gpu1 gpu4

# keep the logs and the table, drop the model outputs of the big cases
find "$RUN/cases" -name "dem.asc" -size +100M -delete
echo "done: $RES"; column -s, -t < "$RES"
