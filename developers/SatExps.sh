#!/bin/bash

declare -r TIMEOUT=9990
declare -r TIMECHK=10

models=(
    'hanoi -reach 1000'
    'kanban -reach 500'
    'knight -reach 5x6'
    'knight -reach 6x6'
    'phils -reach 10000'
    'slot -reach 100'
    'swaps -reach -array 14'
    'swaps -reach -array 15'
    'swaps -reach -array 16'
    'swaps -reach -array 17'
    'swaps -reach -array 18'
    'swaps -reach -number 14'
    'swaps -reach -number 15'
    'swaps -reach -number 16'
    'swaps -reach -number 17'
    'swaps -reach -number 18'
    'tiles -reach -pos 3x3'
    'tiles -reach -pos 3x4'
    'tiles -reach -pos 4x4'
    'tiles -reach -tile 3x3'
    'tiles -reach -tile 3x4'
    'tiles -reach -tile 4x4'
    'rubik -reach -piece -2'
    'rubik -reach -piece -3'
    ''
    'hanoi -evdist 22'
    'kanban -evdist 500'
    'knight -evdist 5x6'
    'phils -evdist 10000'
    'slot -evdist 25'
    'swaps -evdist -array 10'
    'swaps -evdist -array 11'
    'swaps -evdist -array 12'
    'swaps -evdist -array 13'
    'swaps -evdist -array 14'
    'swaps -evdist -number 14'
    'swaps -evdist -number 15'
    'swaps -evdist -number 16'
    'swaps -evdist -number 17'
    'swaps -evdist -number 18'
    'tiles -evdist -pos 3x3'
    'tiles -evdist -pos 3x4'
    'tiles -evdist -pos 4x4'
    'tiles -evdist -tile 3x3'
    'tiles -evdist -tile 3x4'
    'tiles -evdist -tile 4x4'
    'rubik -evdist -piece -2'
    'rubik -evdist -piece -3'
)

#
# Convert model to output filename
#
outfilename()
{
    for args
    do
        if [ "-" == "${args:0:1}" ]
        then
            printf "%s." "${args:1}"
        else
            printf "%s." "$args"
        fi
    done
    printf "txt\n"
}

#
# Run with a timeout
#
# Arg1: output file
# Arg2: executable
# Remaining args: args to executable
#
#
runWithTimeout()
{
    local outf="$1"
    shift
    local exe="$1"
    shift

    echo "Running $exe $@ > $outf"

    nice examples/$exe $@ > $outf 2>&1 &
    PID=$!

    SECONDS=0
    if [ -t 1 ]
    then
        printf "  %4d seconds" "0"
    fi
    while true; do
        sleep $TIMECHK
        if [ -t 1 ]
        then
            printf "\r  %4d seconds" "$SECONDS"
        fi
        if ps $PID > /dev/null; then
            #
            # still running
            if [ $SECONDS -ge $TIMEOUT ]; then
                echo "  Timeout exceeded ($TIMEOUT seconds), terminating"
                kill -9 $PID
                sleep 1
                echo >> $outf
                echo "Timeout exceeded ($TIMEOUT seconds)" >> $outf

                return 1
            fi
        else
            echo "  Completed!"

            return 0
        fi
    done
}

# Sanity check: which directory are we in
#
rundir=$(basename $(pwd))
if [ "$rundir" != "build-release" ]
then
    echo "Run this in the build-release directory"
    exit 1
fi

if [ "$#" -ne 1 ]
then
    echo "Usage: $0 method"
    echo
    echo "Method should be sat1, sat2, etc, without leading dash."
    echo
    exit 1
fi

method="$1"
mkdir -p $method


echo "Running with extra args passed: $@"

for i in ${!models[@]}
do
    if [ ! "${models[$i]}" ]
    then
        continue
    fi

    outname="$method/$(outfilename ${models[$i]})"

    runWithTimeout $outname ${models[$i]} -$method

done



