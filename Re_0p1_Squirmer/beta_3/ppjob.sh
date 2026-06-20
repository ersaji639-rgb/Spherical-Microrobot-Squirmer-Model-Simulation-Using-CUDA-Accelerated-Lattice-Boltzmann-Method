#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:2
#SBATCH --time=48:00:00
#SBATCH --output=out.slurm-%A
#SBATCH --error=err.slurm-%A
#SBATCH --partition=gpusinglenode
##SBATCH --exclude=gpu004
.  /opt/ohpc/admin/lmod/lmod/init/sh
ulimit -s unlimited
ulimit -c unlimited

module load cuda/9.0

cd $SLURM_SUBMIT_DIR

srun ./main > output.log

