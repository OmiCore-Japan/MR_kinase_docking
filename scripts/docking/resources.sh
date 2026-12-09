# Resource policy for the MR/TB/AA/AW kinome screen.
# The workstation is shared: another project holds the GPU (OpenMM, crc-md) and
# a CPU job floats around 20-30 cores. Everything here must yield to those.
#
#   source scripts/resources.sh
#   run_throttled <command ...>

export SCREEN_NCORE=96          # of 128. nice +15 means we yield instantly if your other jobs return.
export SCREEN_USE_GPU=0         # 1 only when the GPU is free (nvidia-smi check)
export SCREEN_NICE=15           # lowest practical priority
export SCREEN_IONICE="-c2 -n7"  # idle-ish disk priority

# Keep numeric libraries from grabbing every core behind our back.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export CUDA_VISIBLE_DEVICES=""  # hard block on GPU use; unset deliberately later

run_throttled() {
    nice -n "$SCREEN_NICE" ionice $SCREEN_IONICE "$@"
}

gpu_is_free() {
    local used
    used=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)
    [ "$used" -eq 0 ]
}
