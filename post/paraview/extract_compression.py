#!/usr/bin/env python3
"""Extract the grid compression ratio of each export from a WAVETRISK log.

Usage: python extract_compression.py <log file>

Each export prints "Saving field <n> at time [day] = <t>" and then
"... compression ratio = <r>". Writes the pairs (t, r), one per line in
scientific notation, to <log file without extension>_compression.
Checkpoint lines ("Saving checkpoint ... at time [day] =") are ignored.
"""
import os
import re
import sys

if len(sys.argv) != 2:
    print("Usage: python extract_compression.py <log file>")
    sys.exit(1)

input_filename = sys.argv[1]
output_filename = f"{os.path.splitext(input_filename)[0]}_compression"

time_pattern = re.compile(r'Saving field\s+\d+\s+at time \[day\] =\s*([\d.Ee+-]+)')
compression_pattern = re.compile(r'compression ratio =\s*([\d.]+)')

times = []
ratios = []
pending = None  # time of the export whose compression ratio is not yet read

with open(input_filename, 'r') as file:
    for number, line in enumerate(file, start=1):
        time_match = time_pattern.search(line)
        if time_match:
            if pending is not None:
                print(f"Warning: no compression ratio for the export at line {pending[1]}.")
            pending = (float(time_match.group(1)), number)
            continue
        ratio_match = compression_pattern.search(line)
        if ratio_match and pending is not None:
            times.append(pending[0])
            ratios.append(float(ratio_match.group(1)))
            pending = None

if pending is not None:
    print(f"Warning: no compression ratio for the export at line {pending[1]}.")

with open(output_filename, 'w') as out:
    for t, r in zip(times, ratios):
        out.write(f"{t:.6e} {r:.2e}\n")

print(f"Wrote {len(times)} entries to '{output_filename}'")
