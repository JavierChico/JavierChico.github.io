#!/usr/bin/env python3
"""Combine the simulator modules for previews opened directly from disk."""
from pathlib import Path
p = Path(__file__).resolve().parent / 'spectral-fluids'
parts = []
for name in ('fft.js', 'solver.js', 'app.js'):
    text = (p / name).read_text(encoding='utf-8')
    text = '\n'.join(line for line in text.splitlines() if not line.startswith('import '))
    parts.append(text.replace('export class ', 'class '))
(p / 'bundle.js').write_text('// Generated from fft.js, solver.js and app.js for local file previews.\n' + '\n'.join(parts), encoding='utf-8')
