#!/bin/sh
set -eu
cd /home/qzj/tb_reproduction_20261207_run01
test ! -e run_status.json
export PYTHONPATH="$PWD/python_packages"
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export MPLCONFIGDIR="$PWD/.mplconfig"
python3 -c 'import numpy,pandas,matplotlib; print(numpy.__version__, pandas.__version__, matplotlib.__version__)'
nohup nice -n 10 python3 -u server_run.py > console.log 2>&1 < /dev/null &
echo "RUNNER_PID=$!"
