#!/bin/bash
#SBATCH -J profile_s43 -A ees250064 -p shared -N 1 -n 1 -c 1 --mem=16G -t 04:00:00
#SBATCH -o /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/profile_s43/profile_s43-%j.out
# 14 model runs one after another on 1 core (~10-12 min each, ~2.5 h). Shared partition: charged for 1 core only.
module load gcc/14.2.0 openmpi/4.1.6 openblas/0.3.17 netcdf-fortran/4.5.3 conda/2024.09
source /anvil/projects/x-ees250064/summa-codes-test/venv-arman-wrapper/bin/activate
cd /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/profile_s43
mpirun -np 1 python -u profile_eval.py /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/profile_s43/profile_s43.toml /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/profile_s43/profile_params.csv /anvil/projects/x-ees250064/summa-codes-test/summa-spotpy/my_work_athabasca/fortran_dds_pr671/profile_s43/profile_results.csv
