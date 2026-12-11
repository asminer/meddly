#!/bin/bash

models=(
    'hanoi -reach 1000'
    'kanban -reach 500'
    'knight -reach 5x6'
    'phils -reach 10000'
    'slot -reach 100'
    'swaps -reach -array 14'
    'swaps -reach -number 14'
    'tiles -reach -pos 3x4'
    'tiles -reach -tile 3x4'
    ''
    'hanoi -evdist 22'
    'kanban -evdist 500'
    'knight -evdist 5x6'
    'phils -evdist 10000'
    'slot -evdist 25'
    'swaps -evdist -array 10'
    'swaps -evdist -number 14'
    'tiles -evdist -pos 3x3'
    'tiles -evdist -tile 3x3'
)

# Sanity check: which directory are we in
#
rundir=$(basename $(pwd))
if [ "$rundir" != "build-release" ]
then
    echo "Run this in the build-release directory"
    exit 1
fi

echo "Running with extra args passed: $@"

#
# Print a line between table rows
#
row_line()
{
    printf -- "-------------------------   --------- | ---------  ----------- | ---------  -----------\n"
}

#
# Pull table lines from output file
#
#   @arg1: output file
#   @arg2: command
#
get_row()
{
    if [ ! "$1" ]
    then
        # print header rows
        printf "                            Gen  time |    MDD/EV+MDD nodes    |  MxD (relation) nodes\n"
        printf "%-25s  %10s | %9s  %11s | %9s  %11s\n" "Model" "(seconds)" "Final" "Peak" "Final" "Peak"
        row_line
        return 0
    fi

    #
    # Generation time
    #
    gentime="$(awk '/Reachability set construction took/ {print $5}' $1)$(awk '/Distance function construction took/ {print $5}' $1)"

    #
    # Final MDD/EV+MDD nodes
    #
    mddfinal="$(awk '/Reachability set uses/ {print $4}' $1)$(awk '/Distance function uses/ {print $4}' $1)"

    #
    # Peak MDD/EV+MDD nodes
    #
    mddpeak=$(sed -n '/MDD stats/,/peak nodes/p' $1 | tail -n 1 | awk '{print $1}')

    #
    # Final MxD nodes
    #
    mxdfinal="$(awk '/MxD for relation requires/ {print $5}' $1)"

    #
    # Peak MxD nodes
    #
    mxdpeak=$(sed -n '/MxD stats/,/peak nodes/p' $1 | tail -n 1 | awk '{print $1}')

    printf "%-25s  %10.4f | %'9d  %'11d | %'9d  %'11d\n" "$2" "$gentime" "$mddfinal" "$mddpeak" "$mxdfinal" "$mxdpeak"
}


get_row
for i in ${!models[@]}
do
    if [ ! "${models[$i]}" ]
    then
        row_line
    else
        mdl="${models[$i]}"
        examples/$mdl $@ > out.txt
        get_row out.txt "$mdl"
    fi
done
row_line
rm out.txt



