#!/bin/bash
set -e

subid="$1"
curr_path1="$2"
curr_path2="$3"
curr_path3="$4"
root_ds="$5"

echo "Subject:      $subid"
echo "Input path 1: $curr_path1"
echo "Input path 2: $curr_path2"
echo "Input path 3: $curr_path3"
echo "Root dataset: $root_ds"

# MATLAB executable must be supplied through the environment.
if [[ -z "${MATLAB_CMD:-}" ]]; then
    echo "ERROR: MATLAB_CMD is not defined." >&2
    exit 1
fi

echo "MATLAB command: ${MATLAB_CMD}"

"${MATLAB_CMD}" -nodisplay -nosplash -batch \
    "addpath('$(pwd)/code/pipeline'); wrapper_bolds('$subid','$curr_path1','$curr_path2','$curr_path3','$root_ds');"
    
