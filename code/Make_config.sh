#!/bin/bash

echo "To make right config file, you should give right answer for each question!"
if [ -n "$APPTAINER_CONTAINER" ] || [ -n "$SINGULARITY_CONTAINER" ]; then
    echo "Running inside a container"
    conda_path="/opt/conda/envs/splice-decoder"
else
    echo "Running inside a conda"
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate splice-decoder 2>/dev/null
    conda_path="$CONDA_PREFIX"
fi

export PATH="$(pwd):$PATH"
toy_key="${1:-data}"

python "$(pwd)/config_maker.py" "${conda_path}" "${toy_key}"
