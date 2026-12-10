"""Execute the unchanged packaged scripts in an isolated run directory."""
from pathlib import Path
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parent
DATA = Path('/home/qzj/tb_revision_windows_upload/tb_revision_downloads/extracted')


def stamp():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, value):
    temporary = path.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(value, indent=2), encoding='utf-8')
    temporary.replace(path)


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def main():
    status_path = ROOT / 'run_status.json'
    if status_path.exists():
        raise RuntimeError('This run already has a status record; do not overwrite it.')
    status = {'started_utc': stamp(), 'pid': os.getpid(), 'state': 'preflight', 'steps': []}
    write_json(status_path, status)
    expected = json.loads((ROOT / 'expected_inputs.json').read_text())
    input_checks = []
    for record in expected:
        path = DATA / record['path']
        actual = digest(path) if path.is_file() else None
        input_checks.append({**record, 'server_sha256': actual, 'match': actual == record['sha256']})
    write_json(ROOT / 'input_checks.json', input_checks)
    if not all(row['match'] for row in input_checks):
        status.update(state='input_mismatch', finished_utc=stamp())
        write_json(status_path, status)
        return 2
    import numpy
    import pandas as pd
    import matplotlib
    write_json(ROOT / 'environment.json', {'python': sys.version, 'executable': sys.executable,
               'platform': platform.platform(), 'numpy': numpy.__version__, 'pandas': pd.__version__,
               'matplotlib': matplotlib.__version__, 'data_root': str(DATA),
               'threads': {key: os.environ.get(key) for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']}})
    (ROOT / 'logs').mkdir(exist_ok=True)
    comparisons = []
    for name, script in [('normal_approx', 'fixed_scores_normal_approx.py'),
                         ('exact', 'fixed_scores_exact.py'), ('pca', 'pca_before_after.py')]:
        command = [sys.executable, '-u', str(ROOT / 'scripts' / script),
                   '--data-root', str(DATA), '--output-dir', str(ROOT / 'outputs' / name)]
        step = {'name': name, 'command': command, 'started_utc': stamp(),
                'script_sha256': digest(ROOT / 'scripts' / script)}
        status['steps'].append(step)
        status.update(state='running', current_step=name)
        start = time.monotonic()
        with (ROOT / 'logs' / (name + '.log')).open('w') as log:
            process = subprocess.Popen(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
            step['pid'] = process.pid
            write_json(status_path, status)
            try:
                code = process.wait(timeout=1800)
            except subprocess.TimeoutExpired:
                process.terminate()
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
                code = 124
        step.update(exit_code=code, elapsed_seconds=time.monotonic() - start, finished_utc=stamp())
        step['outputs'] = [{'path': p.relative_to(ROOT).as_posix(), 'bytes': p.stat().st_size,
                            'sha256': digest(p)} for p in sorted((ROOT / 'outputs' / name).glob('*')) if p.is_file()]
        write_json(status_path, status)
        if code != 0:
            status.update(state='failed', finished_utc=stamp())
            write_json(status_path, status)
            return code
        if name != 'pca':
            for actual in sorted((ROOT / 'outputs' / name).glob('*.csv')):
                reference = ROOT / 'reference' / name / actual.name
                item = {'variant': name, 'file': actual.name, 'reference_exists': reference.exists()}
                if reference.exists():
                    item['byte_equal'] = digest(actual) == digest(reference)
                    try:
                        new, old = pd.read_csv(actual), pd.read_csv(reference)
                        item['rows'] = len(new)
                        pd.testing.assert_frame_equal(new, old, check_exact=False, rtol=1e-12, atol=1e-12)
                        item['numeric_equivalent_1e_minus12'] = True
                    except Exception as error:
                        item['numeric_equivalent_1e_minus12'] = False
                        item['detail'] = str(error)
                comparisons.append(item)
            write_json(ROOT / 'comparison_report.json', comparisons)
    status.update(state='completed', finished_utc=stamp())
    write_json(status_path, status)
    print(json.dumps(status, indent=2), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
