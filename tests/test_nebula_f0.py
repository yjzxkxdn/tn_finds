# SPDX-License-Identifier: GPL-3.0-only
"""Exercise Nebula's native source grid, the fast default, and OTO time origin."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import soundfile as sf


def run(exe, *args):
    return subprocess.run([str(exe), *map(str, args)], check=True, capture_output=True, text=True, timeout=30)


def hop_of(rate, backend):
    # Nebula uses OpenMoresampler's 5 ms lattice; the fast estimator uses the
    # 200 Hz window grid that the rest of tn_finds assumes.
    return 1 << int(np.ceil(np.log2(rate/200))) if backend == 'nebula' else (rate+100)//200


def analyze(exe, source, output, signal, rate, backend='nebula'):
    sf.write(source, signal, rate, 'FLOAT')
    run(exe, '--estimate-f0', source, output, '--f0-backend', backend)
    time, hz = np.loadtxt(output, delimiter=',', skiprows=1, ndmin=2).T
    np.testing.assert_allclose(time, np.arange(len(hz))*hop_of(rate, backend)/rate, atol=1e-14, rtol=0)
    assert np.isfinite(hz).all() and (hz >= 0).all()
    return time, hz


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    args = parser.parse_args()
    exe = args.exe.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='tn-f0-regression-') as tmp:
        source, csv, output = (Path(tmp)/name for name in ('source.wav', 'source.csv', 'output.wav'))
        for rate in (8000, 16000, 44100, 48000, 96000):
            time = np.arange(int(rate*.72))/rate
            x = .12*np.sin(2*np.pi*196*time)+.06*np.sin(4*np.pi*196*time+.2)
            t, hz = analyze(exe, source, csv, x, rate)
            keep = (.12 < t) & (t < .61)
            assert np.count_nonzero(keep) > 40
            np.testing.assert_allclose(hz[keep], 196., atol=1., rtol=0.)
            for signal in (np.ones(len(x))*.2, x[:int(.02*rate)]):
                _, hz = analyze(exe, source, csv, signal, rate)
                assert not np.any(hz)

        rate = 44100
        time = np.arange(rate)/rate
        freq = np.where(time < .40, 139., 280.)
        theta = 2*np.pi*np.cumsum(freq)/rate
        x = .17*np.sin(theta)+.07*np.sin(2*theta+.6)
        t, hz = analyze(exe, source, csv, x, rate)
        for left, right, f0 in ((.12, .29, 139.), (.60, .85, 280.)):
            np.testing.assert_allclose(hz[(left < t) & (t < right)], f0, atol=1., rtol=0.)
        # Nebula is opt-in: without the flag the fast estimator and its grid run.
        t_fast, hz_fast = analyze(exe, source, csv, x, rate, 'fast')
        assert len(t_fast) != len(t) and np.allclose(hz_fast[(.12 < t_fast) & (t_fast < .29)], 139., atol=1.)
        run(exe, '--estimate-f0', source, csv)
        t_default = np.loadtxt(csv, delimiter=',', skiprows=1, ndmin=2)[:, 0]
        assert abs((t_default[1]-t_default[0])*rate - hop_of(rate, 'fast')) < 1e-6
        # Select a 50 ms OTO segment, below the whole-file guard. Rendering
        # still has the full file's positive F0 and the correct time origin,
        # and the measurement is stored beside the recording.
        result = run(exe, '--render', source, output, '--target-hz', '370', '--offset-ms', '700',
                     '--cutoff-ms', '-50', '--length-ms', '580', '--residual-mix', '100',
                     '--f0-backend', 'nebula', '--report')
        r = json.loads(result.stdout)
        assert abs(r['source_pitch_hz']-280.) < 2., r
        assert r['f0_backend'] == 'nebula' and r['mrq_written'], r
        assert (Path(tmp)/'desc.mrq').is_file()
        assert sf.info(output).frames == round(.580*rate)


if __name__ == '__main__':
    main()
