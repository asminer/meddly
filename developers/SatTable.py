#!/usr/bin/env python3

import sys
from pathlib import Path

#
# Loop over arguments and pull off valid directories
#

if len(sys.argv) < 2:
    print("Usage:", sys.argv[0], " dir dir ...")
    print("  Directories should contain text files with output from running")
    print("  some reachability set generation program.")

dirs=[]

for i in range(1, len(sys.argv)):
    d=Path(sys.argv[i])
    if d.is_dir():
        dirs.append(d)
    else:
        print(d, "does not seem to be a directory, skipping it.")

#
# Get list of files on those directories
#

rsfiles=set([])
dffiles=set([])
for d in dirs:
    for f in d.glob('*.reach.*'):
        if f.is_file():
            rsfiles.add(f.name)
    for f in d.glob('*.evdist.*'):
        if f.is_file():
            dffiles.add(f.name)

rsfiles=sorted(rsfiles)
dffiles=sorted(dffiles)

print("Built rs file list: ", rsfiles)
print("Built df file list: ", dffiles)

