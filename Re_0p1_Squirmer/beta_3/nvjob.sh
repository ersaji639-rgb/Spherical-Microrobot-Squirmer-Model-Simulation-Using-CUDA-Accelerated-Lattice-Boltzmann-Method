#!/bin/bash
#SBATCH --job-name=MPCD_Trail       # Job name
#SBATCH --ntasks=1                  # Number of tasks (1 task)
#SBATCH --time=48:00:00             # Time limit (24 hours)
#SBATCH --cpus-per-task=1           # Number of CPU cores per task
#SBATCH --gres=gpu:1                # Request 1 GPU
#SBATCH --mem=32GB                  # Memory allocation
#SBATCH --partition=q_2day-1G       # Partition to run on
#SBATCH --output=output_%j.txt      # Output file
#SBATCH --error=error_%j.txt        # Error file


docker run -t --gpus ""device="$CUDA_VISIBLE_DEVICES""" --name $SLURM_JOB_ID --ipc=host --shm-size=20GB --user $(id -u $USER):$(id -g $USER) -v /localscratch/mecmsaj:/workspace/localscratch/mecmsaj nvidia/cuda:11.0.3-devel-ubuntu20.04 bash -c "cd /workspace/localscratch/mecmsaj/NVDGX_SAJI_SHEAR_FLOW_RERUN/y_0p8/Cu_0_shear_flow_hig_REC_y_0p8/Rec_75/y_0p8 && ./main > program_output.log 2> program_error.log" | tee -a log_out.txt
