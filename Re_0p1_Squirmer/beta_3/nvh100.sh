#!/bin/sh
#SBATCH --job-name=compile_and_run_job      # Job name
#SBATCH --ntasks=1                          # Single CPU task
#SBATCH --time=24:00:00                     # Time limit
#SBATCH --output=job_output.out             # Standard output
#SBATCH --error=job_error.err               # Error log
#SBATCH --gres=gpu:1                        # Request 1 GPU
#SBATCH --partition=q_1day-1G               # Queue/partition
#SBATCH --mem=20GB                          # Memory allocation

# Load environment details
pwd; hostname; date | tee result

# Run the Docker container
docker run -t --gpus "device=$CUDA_VISIBLE_DEVICES" \
    --name $SLURM_JOB_ID \
    --ipc=host --shm-size=20GB \
    --user $(id -u $USER):$(id -g $USER) \
    -v /raid/mecshu:/workspace/raid/mecshu \
    nvidia/cuda:12.2.0-devel-ubuntu20.04 \
    /bin/bash -c "
        cd /workspace/raid/mecshu/SAJI/y_0p2 && \
        make && \
        ./main"
