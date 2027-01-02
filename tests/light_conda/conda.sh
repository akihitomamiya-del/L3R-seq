# `conda activate` and `conda deactivate` for the tests, see the file `conda` beside this one.
# The real ones start Python for every call, which takes 0.4 s. The Snakefile reads this file
# when L3RSEQ_CONDA_SH names it.
declare -ga _light_before=()    # for each `activate`: the environment, its folder and PATH before it

_light_scripts() {              # what the packages of an environment want to run, for example to set variables
    local script
    for script in "${CONDA_PREFIX:-/none}/etc/conda/$1.d/"*.sh; do
        if [ -f "$script" ]; then . "$script"; fi
    done
}

conda() {
    local folder before
    case "${1:-}" in
        activate)
            folder=/opt/miniforge/envs/$2
            if [ "$2" = base ]; then folder=/opt/miniforge; fi
            if [ ! -d "$folder/bin" ]; then
                echo "EnvironmentNameNotFound: Could not find conda environment: $2" >&2
                return 1
            fi
            _light_before+=("${CONDA_DEFAULT_ENV:-}|${CONDA_PREFIX:-}|$PATH")
            _light_scripts deactivate
            if [ -n "${CONDA_PREFIX:-}" ]; then    # the folder of the environment before goes out of PATH
                PATH=":$PATH:"; PATH=${PATH//":$CONDA_PREFIX/bin:"/:}; PATH=${PATH#:}; PATH=${PATH%:}
            fi
            export PATH="$folder/bin:$PATH" CONDA_PREFIX="$folder" CONDA_DEFAULT_ENV="$2"
            _light_scripts activate ;;
        deactivate)
            if [ "${#_light_before[@]}" -eq 0 ]; then return 0; fi
            _light_scripts deactivate
            before=${_light_before[-1]}
            unset '_light_before[-1]'
            export CONDA_DEFAULT_ENV="${before%%|*}"; before=${before#*|}
            export CONDA_PREFIX="${before%%|*}" PATH="${before#*|}"
            if [ -z "$CONDA_PREFIX" ]; then unset CONDA_PREFIX CONDA_DEFAULT_ENV; fi
            _light_scripts activate ;;
        *)
            command conda "$@" ;;
    esac
    hash -r
}
