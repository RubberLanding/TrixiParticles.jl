#!/bin/bash
# usage: run.sh <name> <extra trixi_include kwargs>
cd "$(dirname "$0")/.."
name=$1; kw=$2
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader,nounits -l 2 > logs_gpu_staged/$name.vram.csv &
M=$!
julia --project=run -t 8 -e "using TrixiParticles, CUDA;
trixi_include(\"validation/vortex_street_two_cylinders_2d_refinement/validation_vortex_street_two_cylinders_2d_refinement.jl\", $kw, parallelization_backend=CUDABackend(), output_directory=\"out_staged_$name\")" > logs_gpu_staged/$name.log 2>&1
echo "JULIA_EXIT=$?" >> logs_gpu_staged/$name.log
kill $M
