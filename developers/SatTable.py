#!/usr/bin/env python3

import sys
from pathlib import Path


#
# Information pulled from each file
#
class mystats:
    def __init__(self, fn):
        print("In constructor")
        self._timedout = False
        self._fileerr = False
        self._gentime = None
        self._peakmdd = None
        self._finalmdd = None
        in_mdd_stats = False
        with open(fn, "r") as infile:
            for line in infile:
                if "Timeout exceeded" in line:
                    self._timeout = True
                    break
                if "Reachability set construction" in line:
                    print(line)
                    continue
                if "Distance function construction" in line:
                    print(line)
                    continue
                if "Reachability set uses" in line:
                    print(line)
                    continue
                if "Distance function uses" in line:
                    print(line)
                    continue
                if "MDD stats:" in line:
                    in_mdd_stats = True
                    continue
                if "peak nodes" in line:
                    if in_mdd_stats:
                        print(line)



    def showGenTime(self):
        print("time")

    def timedOut(self):
        return self._timedout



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

s = mystats(str(dirs[0]) + "/" + str(rsfiles[0]))
s = mystats(str(dirs[0]) + "/" + str(dffiles[0]))
