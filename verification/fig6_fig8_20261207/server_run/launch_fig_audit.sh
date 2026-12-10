#!/bin/sh
set -eu
cd /home/qzj/tb_figure_audit_20261207_run01
test ! -e audit_status.json
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
nohup nice -n 10 timeout -k 10s 1800s python3 -u audit_fig6_fig8.py > audit_console.log 2>&1 < /dev/null &
echo "AUDIT_PID=$!"
