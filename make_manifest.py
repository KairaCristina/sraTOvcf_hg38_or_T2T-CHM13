#!/usr/bin/env python3
"""Build the pipeline manifest (run, source_dir, sample) for the runs found on this cluster.

Usage: python3 make_manifest.py runs.txt /path/to/data > manifest.tsv
runs.txt has one SRR per line. Runs without a local folder are listed on stderr;
they can be added later with an empty source folder to be downloaded with prefetch.
"""
import os
import re
import sys

runs_file, search_root = sys.argv[1], os.path.expanduser(sys.argv[2])
runs = [line.strip() for line in open(runs_file) if line.strip()]
wanted = set(runs)
found = {}

for current, dirs, _ in os.walk(search_root):
    for name in dirs:
        # Exact SRR folder names only: "_CORROMPIDO" folders are left out on purpose
        if name in wanted and name not in found:
            found[name] = os.path.join(current, name)
    # Do not descend into sample or reference folders
    dirs[:] = [d for d in dirs if not re.match(r"(SRR\d+|NC_|GL0)", d)]

print("run\tsource_dir\tsample")
for run in runs:
    if run in found:
        print(f"{run}\t{found[run]}\t{run}")
missing = [run for run in runs if run not in found]
print(f"{len(found)} runs found, {len(missing)} without a local folder", file=sys.stderr)
if missing:
    print("Missing: " + " ".join(missing), file=sys.stderr)
