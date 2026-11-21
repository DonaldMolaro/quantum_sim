"""Check exported educational states against independently known outcomes."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def close(actual, expected):
    assert math.isclose(actual, expected, abs_tol=1e-9), (actual, expected)


def probability(snapshot, basis):
    return sum(v*v for v in snapshot['amplitudes'][basis])


exe = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as directory:
    target = Path(directory) / 'lessons.js'
    subprocess.run([exe, str(target)], check=True)
    text = target.read_text()
    lessons = json.loads(text.split('window.QSIM_LESSONS = ', 1)[1].rsplit(';', 1)[0])
    assert len(lessons) == 3
    for lesson in lessons:
        for branch in lesson['branches']:
            assert len(branch) == len(lesson['steps']) + 1
            for snapshot in branch:
                assert len(snapshot['amplitudes']) == 2**lesson['qubits']
                close(sum(probability(snapshot,b) for b in range(2**lesson['qubits'])),1)
                assert len(snapshot['bloch']) == lesson['qubits']
                for vector in snapshot['bloch']:
                    assert all(math.isfinite(v) for v in vector)
                    assert sum(v*v for v in vector) <= 1 + 1e-9

    superposition, interference, bell = lessons
    for index, branch in enumerate(superposition['branches']):
        close(probability(branch[1],0),0.5)
        close(probability(branch[1],1),0.5)
        close(probability(branch[-1],index),1)
        assert branch[-1]['classical'] == [index]
    for branch in interference['branches']:
        close(branch[1]['amplitudes'][1][0],1/math.sqrt(2))
        # Z is implemented as RZ(pi): test the relative sign, allowing global phase.
        for component in range(2):
            close(branch[2]['amplitudes'][1][component],-branch[2]['amplitudes'][0][component])
        close(probability(branch[1],1),probability(branch[2],1))
        close(probability(branch[3],1),1)
        close(probability(branch[-1],1),1)
    for index, branch in enumerate(bell['branches']):
        close(probability(branch[2],0),0.5)
        close(probability(branch[2],3),0.5)
        close(probability(branch[2],1),0)
        close(probability(branch[2],2),0)
        for vector in branch[2]['bloch']:
            for component in vector:
                close(component,0)
        close(probability(branch[-1],index*3),1)
        assert branch[-1]['classical'] == [index,index]
    assert subprocess.run([exe], capture_output=True).returncode != 0
    assert subprocess.run([exe,str(Path(directory)/'missing'/'data.js')], capture_output=True).returncode != 0
print('Visualization snapshots: normalization, interference, Bell correlations, both measurement branches, and exporter errors passed.')
