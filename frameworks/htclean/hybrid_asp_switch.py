#!/usr/bin/env python3
"""Prepare Hummbee parameters using normalized major-cycle residual history.

Runs in CASA with -c, or in Python with casatools installed. A JSON
history file tracks major-cycle peak and RMS convergence for hybrid switching.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import traceback

def read_parameters(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        key, separator, value = line.partition('#')[0].partition('=')
        if separator:
            result[key.strip()] = value.strip().strip('"\'')
    return result


def atomic_write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f'.{path.name}.', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as stream:
            stream.write(text)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def relative_change(previous, current):
    if previous == 0:
        return 0.0 if current == 0 else math.inf
    return abs(current - previous) / previous


def observe(state, cycle, peak, rms, signature):
    """Observe one completed major cycle. Two qualifying transitions switch once."""
    if cycle < 0 or not all(math.isfinite(x) and x >= 0 for x in (peak, rms)):
        raise ValueError('Major-cycle peak and RMS must be finite and nonnegative')
    if state['phase'] == 'asp':
        return
    history = state['history']
    # Compatible with existing version-1 JSON histories.
    state.setdefault('rising_peak_transitions', 0)
    if history and cycle <= history[-1]['cycle']:
        if cycle == history[-1]['cycle']:
            return  # restarting preparation must not count a transition twice
        raise ValueError('Major-cycle observations must be ordered')
    peak_change = rms_change = None
    cumulative_increase = 0.0
    if history:
        previous = history[-1]
        comparable = cycle == previous['cycle'] + 1 and signature == previous['signature']
        peak_change = relative_change(previous['peak'], peak)
        rms_change = relative_change(previous['rms'], rms)
        stable = comparable and peak_change < 0.02 and rms_change < 0.01
        state['stable_transitions'] = state['stable_transitions'] + 1 if stable else 0

        # B: Two successive increases in the absolute residual peak.
        rising = comparable and peak > previous['peak']
        state['rising_peak_transitions'] = (state['rising_peak_transitions'] + 1
                                            if rising else 0)

        # Compare with the best peak in the contiguous history segment,
        # without crossing a gap in cycles or a change of mask/geometry.
        if comparable:
            best_peak = previous['peak']
            next_cycle = previous['cycle']
            for entry in reversed(history[:-1]):
                if (entry['cycle'] != next_cycle - 1 or
                        entry['signature'] != signature):
                    break
                best_peak = min(best_peak, entry['peak'])
                next_cycle = entry['cycle']
            if best_peak > 0.0:
                cumulative_increase = (peak - best_peak) / best_peak
            elif peak > 0.0:
                cumulative_increase = math.inf
        else:
            # Reset both counters across noncomparable observations.
            state['rising_peak_transitions'] = 0
    history.append(dict(cycle=cycle, peak=peak, rms=rms, signature=signature,
                        peak_change=peak_change if peak_change is None or math.isfinite(peak_change) else None,
                        rms_change=rms_change if rms_change is None or math.isfinite(rms_change) else None))
    if state['stable_transitions'] >= 2:
        state['phase'] = 'asp'
        state['reason'] = 'two consecutive transitions: peak <2%, masked RMS <1%'
    elif (state['rising_peak_transitions'] >= 2 and
          cumulative_increase > 0.01):
        state['phase'] = 'asp'
        state['reason'] = ('two consecutive peak increases; '
                           'peak >1% above best comparable peak')


def measure(parameters):
    """Read the freshly normalized residual, using the generated Hummbee mask."""
    name = parameters['imagename']
    mask_path = Path(f'{name}.mask')
    explicit_mask = parameters.get('mask', '')
    if not mask_path.exists() and explicit_mask:
        if not Path(explicit_mask).exists():
            # Hummbee has not yet rasterized the requested region expression.
            return None
        mask_path = Path(explicit_mask)
    import numpy as np
    from casatools import image

    residual = image()
    coords = None
    try:
        residual.open(f'{name}.residual')
        shape = residual.shape()
        if len(shape) > 2 and any(size != 1 for size in shape[2:]):
            raise ValueError('Hybrid Asp currently requires a single continuum/Stokes plane')
        pixels = residual.getchunk()
        selected = residual.getchunk(getmask=True).astype(bool)
        coords = residual.coordsys()
        grid = str(coords.torecord())
    finally:
        if coords is not None:
            coords.done()
        residual.done()
    if mask_path.exists():
        mask = image()
        try:
            mask.open(str(mask_path))
            window = mask.getchunk()
            if window.shape != pixels.shape:
                raise ValueError('CLEAN mask and residual shapes differ')
            # Match the branch's Asp2026 CLEAN-window threshold.
            selected &= (window >= 0.99) & mask.getchunk(getmask=True).astype(bool)
        finally:
            mask.done()
    values = np.asarray(pixels[selected], dtype=np.float64)
    if values.size == 0 or not np.isfinite(values).all():
        raise ValueError('CLEAN window is empty or contains non-finite residuals')
    fingerprint = hashlib.sha256()
    fingerprint.update(str(shape).encode())
    fingerprint.update(grid.encode())
    fingerprint.update(np.packbits(selected).tobytes())
    return float(np.max(np.abs(values))), float(np.sqrt(np.mean(values * values))), fingerprint.hexdigest()


def prepare(input_file, output_file, history_file, cycle,
            reset=False, no_observe=False):
    if cycle < 1:
        raise ValueError('Minor-cycle index must be positive')
    if Path(input_file).resolve() == Path(output_file).resolve():
        raise ValueError('Output parameters must not overwrite the original input')
    parameters = read_parameters(input_file)
    original = parameters.get('deconvolver', '')
    selected = original
    if original == 'asp2026':
        if int(parameters.get('nterms', '1')) != 1 or parameters.get('specmode', 'mfs') != 'mfs':
            raise ValueError('Hybrid Asp requires nterms=1 and specmode=mfs')
        history_path = Path(history_file)
        identity = str(Path(parameters['imagename']).resolve())
        if reset or not history_path.exists():
            state = dict(version=1, image=identity, phase='asp2026',
                         stable_transitions=0, rising_peak_transitions=0,
                         history=[], reason='initial')
        else:
            state = json.loads(history_path.read_text())
            if state['version'] != 1 or state['image'] != identity:
                raise ValueError('Hybrid history belongs to a different image or version')
        if state['phase'] == 'asp2026' and not no_observe:
            metrics = measure(parameters)
            if metrics is not None:
                observe(state, cycle - 1, *metrics)
        selected = state['phase']
        atomic_write(history_path, json.dumps(state, indent=2, allow_nan=False) + '\n')
        print(f"[HybridAsp] next_cycle={cycle} deconvolver={selected} "
              f"stable_transitions={state['stable_transitions']} "
              f"rising_peak_transitions={state.get('rising_peak_transitions', 0)} "
              f"reason={state['reason']}", flush=True)
        if state['history']:
            print('[HybridAsp metrics] ' + json.dumps(state['history'][-1]), flush=True)
    
    lines = [line for line in Path(input_file).read_text().splitlines()
             if line.partition('#')[0].partition('=')[0].strip() != 'deconvolver']
    lines.append(f'deconvolver = {selected}')
    
    ''' TO DO: implement this later since this adds complexity not only 
        for asp2026 -> asp, but also asp -> hogbom
    if original == 'asp2026' and selected == 'asp':
        # Replace the original gain instead of duplicating it.
        lines = [line for line in lines
            if line.partition('#')[0].partition('=')[0].strip() != 'gain']
        lines.append('gain = 0.2')
    '''
    atomic_write(output_file, '\n'.join(lines) + '\n')


def main():
    argv = sys.argv[1:]
    # CASA retains launcher options before -c SCRIPT on some releases.
    for index, argument in enumerate(sys.argv):
        if Path(argument).name == 'hybrid_asp_switch.py':
            argv = sys.argv[index + 1:]
            break
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--history', required=True)
    parser.add_argument('--cycle', required=True, type=int)
    parser.add_argument('--reset', action='store_true')
    parser.add_argument('--no-observe', action='store_true')
    args = parser.parse_args(argv)
    prepare(args.input, args.output, args.history, args.cycle,
            args.reset, args.no_observe)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
    sys.exit(0)

