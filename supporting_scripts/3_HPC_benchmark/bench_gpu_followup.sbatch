#!/bin/bash
# Follow-up to bench_gpu_node.sbatch: GPU timings on every grid with the
# current defaults (no load balancing on GPUs, parallel result writer),
# GPU 1 vs 2 vs 4 identity, CPU vs GPU on the coarse grids.
#   sbatch --export=ALL,BASE=/projects/F202608177CPCAA2/diogo/fluxos_perf,SRC=$BASE/src2 bench_gpu_followup.sbatch
#SBATCH -J fluxos_bench2
#SBATCH -A f202608177cpcaa2g
#SBATCH -p dev-a100-40
#SBATCH -N 1
#SBATCH --gres=gpu:4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=32
#SBATCH -t 00:30:00
#SBATCH -o fluxos_bench2_%j.out
set -uo pipefail
BASE=${BASE:?set BASE}
SRC=${SRC:-$BASE/src}
KIT=$BASE/kit
RUN=$BASE/run_$SLURM_JOB_ID
mkdir -p "$RUN"; cd "$RUN"
RES=$RUN/results.csv
echo "case,label,backend,ranks,threads_or_gpus,steps,cells,wall_s,output_s,mcell_steps_s,active_pct,rebalances,status" > "$RES"
nvidia-smi -L

BUILD_JOBS=64 bash "$KIT/build_deucalion.sh" "$SRC" "$RUN/build" || exit 1
CPU=$RUN/build/cpu_mpi/bin/fluxos_mpi
GPU=$RUN/build/gpu_mpi/bin/fluxos_cuda
module purge
module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a HDF5/1.14.0-gompi-2023a \
            Python/3.11.3-GCCcore-12.3.0 SciPy-bundle/2023.07-gfbf-2023a

cp -r "$BASE/alc20" "$RUN/cases_alc20"
python3 "$KIT/make_cases.py" "$RUN/cases_alc20" "$RUN/cases" \
    --factors 4 8 16 32 --minutes 30 15 8 4
python3 "$KIT/make_cases.py" "$RUN/cases_alc20" "$RUN/cases" \
    --factors 16 --minutes 4 --rain-mm-h 30
mv "$RUN/cases_alc20" "$RUN/cases/alc20"

run () {
  local c=$1 label=$2 n=$3 t=$4 kind=$5; shift 5
  local d=$RUN/cases/$c od=out_$label
  cd "$d"; rm -rf "$od"; mkdir -p "$od"
  sed "s/\"OUTPUT_FOLDER\": \"out\"/\"OUTPUT_FOLDER\": \"$od\"/" modset.json > modset_$label.json
  local log=$d/$label.log st=ok
  if [ "$kind" = gpu ]; then
    env "$@" timeout 900 srun --overlap -n "$n" --gpus-per-task=1 -c 32 --cpu-bind=cores \
        "$GPU" modset_$label.json > "$log" 2>&1 || st=fail
  else
    env OMP_NUM_THREADS="$t" OMP_PROC_BIND=close OMP_PLACES=cores "$@" timeout 900 \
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
cmp_out () { python3 "$KIT/compare_outputs.py" "$RUN/cases/$1/out_$2" "$RUN/cases/$1/out_$3" | tail -2; }
# byte identity (fast, for the big outputs)
cmp_bytes () {
  local a=$RUN/cases/$1/out_$2 b=$RUN/cases/$1/out_$3 n=0 m=0
  for f in "$a"/*; do m=$((m+1)); cmp -s "$f" "$b/$(basename "$f")" || n=$((n+1)); done
  echo "== $1 $2 vs $3: $n of $m files differ"
}

# coarse grids: CPU vs GPU, GPU scaling
for c in alc20 alc5 alc2p5; do
  run $c cpu4x32 4 32 cpu
  run $c gpu1 1 1 gpu
  run $c gpu2 2 2 gpu
  run $c gpu4 4 4 gpu
  echo "== $c CPU vs GPU"; cmp_out $c cpu4x32 gpu1
  cmp_bytes $c gpu1 gpu2; cmp_bytes $c gpu1 gpu4
done
# fine grids and the all-wet rain case: GPU only (CPU timed in job 2296444)
run alc1p25 cpu4x32 4 32 cpu
for c in alc1p25 alc0p625 alc1p25_rain; do
  run $c gpu1 1 1 gpu
  [ $c = alc1p25_rain ] && run $c gpu2 2 2 gpu
  run $c gpu4 4 4 gpu
  cmp_bytes $c gpu1 gpu4
done

# keep logs and the table; drop the big model outputs and DEMs
for c in alc1p25 alc0p625 alc1p25_rain; do rm -rf "$RUN/cases/$c"/out_*; done
find "$RUN/cases" -name "dem.asc" -size +100M -delete
echo "done: $RES"; column -s, -t < "$RES"
