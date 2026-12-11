#!/bin/bash
#SBATCH --account=ees250064
#SBATCH --partition=wholenode
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=frank.han1@ucalgary.ca
#SBATCH --job-name=runB_shape1
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=50        # 1 coordinator + 49 workers per run, as in October
#SBATCH --time=96:00:00
#SBATCH --output=/anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/runB_shape1-%j.out

set -euo pipefail
export OMP_NUM_THREADS=1
export SUMMA_DDS_DEFAULT_START=1   # trial 1 = default parameters
module list 2>&1 || true
ldd /anvil/projects/x-ees250064/summa-codes-test/summa-develop-pr671/bin/summa_mizuroute_opt.exe | grep -E 'summa|not found' || true

mpirun -np $SLURM_NTASKS /anvil/projects/x-ees250064/summa-codes-test/summa-develop-pr671/bin/summa_mizuroute_opt.exe --manifest /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/runB_shape1/manifest.toml
