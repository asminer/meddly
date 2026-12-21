#!/usr/bin/env python3

import sys
from pathlib import Path

#
# Information pulled from each file
#
class mystats:
    def __init__(self, fn):
        self._timedout = False
        self._memout = False
        self._fileerr = False
        self._gentime = None
        self._peakmdd = None
        self._finalmdd = None
        in_mdd_stats = False
        try:
            with open(fn, "r") as infile:
                for line in infile:
                    if "Timeout exceeded" in line:
                        self._timedout = True
                        break
                    if "Insufficient memory" in line:
                        self._memout = True
                        break
                    if "Reachability set construction" in line:
                        self._gentime = float(line.split()[4])
                        continue
                    if "Distance function construction" in line:
                        self._gentime = float(line.split()[4])
                        continue
                    if "Reachability set uses" in line:
                        self._finalmdd = int(line.split()[3])
                        continue
                    if "Distance function uses" in line:
                        self._finalmdd = int(line.split()[3])
                        continue
                    if "MDD stats:" in line:
                        in_mdd_stats = True
                        continue
                    if "peak nodes" in line:
                        if in_mdd_stats:
                            self._peakmdd = int(line.split()[0])
        except:
            self._fileerr = True



    def genTime(self):
        if self._timedout:
            return "TO"
        if self._memout:
            return "MO"
        if self._fileerr or (None==self._gentime):
            return "--"
        return f"{self._gentime:.2f}"


    def peakNodes(self):
        if self._timedout:
            return "TO"
        if self._memout:
            return "TO"
        if self._fileerr or (None==self._peakmdd):
            return "--"
        return f"{self._peakmdd:,}"


    def finalNodes(self):
        if self._timedout:
            return "timeout"
        if self._memout:
            return "TO"
        if self._fileerr:
            return "--"
        return f"{self._finalmdd:,}"

    def normal(self):
        return not (self._timedout or self._fileerr)




def separator(n):
    print("-"*25, "| ", end="")
    for i in range(n):
        if i: print(" ", end="")
        print("-"*8, end="")
    print(" | ", end="")
    for i in range(n):
        if i: print(" ", end="")
        print("-"*11, end="")
    print(" |")


#
# Print header rows
#
def header(dirs):
    print(" "*25, "|", f"{'Gentime':^{len(dirs)*9-1}}", "|", f"{'Peak nodes':^{len(dirs)*12-1}}", "|")

    print("Model" + " "*20, "| ", end="")
    for i in range(len(dirs)):
        if i: print(" ", end="")
        print(f"{dirs[i].name:8}", end="")
    print(" | ", end="")
    for i in range(len(dirs)):
        if i: print(" ", end="")
        print(f"{dirs[i].name:11}", end="")
    print(" |")

    separator(len(dirs))

#
# Print rows for list of files
#
def rowsfor(dirs, files):
    stats=[ ]
    for i in range(len(dirs)):
        stats.append(None)

    for f in files:
        for i in range(len(dirs)):
            stats[i] = mystats(str(dirs[i]) + "/" + str(f))

        print(f"{f[0:-4]:25} | ", end="")
        for i in range(len(dirs)):
            if i: print(" ", end="")
            print(f"{stats[i].genTime():>8}", end="")

        print(" | ", end="")
        for i in range(len(dirs)):
            if i: print(" ", end="")
            print(f"{stats[i].peakNodes():>11}", end="")

        print(" |")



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

#
# Print header rows
#
header(dirs)

#
# Go through the files
#
rowsfor(dirs, rsfiles)
separator(len(dirs))
rowsfor(dirs, dffiles)

