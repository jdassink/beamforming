#!/usr/bin/env bash
#
# Run one or more algorithms on one of the example datasets
#
# Usage: ./run_example.sh [-n] [-v] <dataset> [<method> ...]
#
# The settings of a dataset are in <dataset>/config.sh, the output is written to
# <dataset>/results/<method>/. See README.md.

examples=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
script="${examples}/../python/array_process.py"

# tfreqfisher uses the results of timefisher, so it has to come later
all_methods='timefisher timefisherCDF ccts tdoa freqfisher tfreqfisher'

usage() {
    echo 'Usage: ./run_example.sh [-n] [-v] <dataset> [<method> ...]'
    echo ''
    echo '  -n        : only print the commands'
    echo '  -v        : also print the commands of the Fortran programs'
    echo "  <method>  : ${all_methods}"
    echo '              (default: all that are compiled)'
    echo '  <dataset> :'
    for config in "${examples}"/*/config.sh; do
        echo "              $(basename "$(dirname "${config}")")"
    done
    exit "$1"
}

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

# Value of a parameter for the current method: <method>_<parameter> if the
# config file has it, otherwise <parameter>
setting() {
    local specific="${method}_$1"
    if [ -n "${!specific+x}" ]; then
        echo "${!specific}"
    else
        echo "${!1}"
    fi
}

# Set the command for the current method, as an array
build_command() {
    local bands decon skip
    case ${method} in
        freqfisher|tfreqfisher) bands=$(setting spectral_band) ;;
        *)                      bands=$(setting bandpass) ;;
    esac
    decon=$(setting deconvolution)
    skip=$(setting skip_elements)

    command=("${script}" -n "${array_name}" -m "${method}"
             -st "${starttime}" -et "${endtime}"
             -bs "$(setting binsize)" -ov "$(setting overlap)"
             -fr "${bands}" -inv "${inventory}"
             -dr "${data}" -fs "$(setting srate)" -decon "${decon:-gain}")
    if [ -n "${skip}" ]; then
        command+=(-el "${skip}")
    fi

    # The = is needed for grids that start with a negative number
    case ${method} in
        timefisher|timefisherCDF|ccts|freqfisher)
            command+=("-th=$(setting azimuth_range)" "-ct=$(setting appvel_range)"
                      -gt "$(setting grid_type)" -gr "$(setting grid_return)") ;;
        tfreqfisher)
            command+=(-tdm timefisher) ;;
    esac

    # Other options of array_process.py, e.g. ccts_options='--sponge 1.5'
    command+=($(setting options))
    if [ "${verbose}" = yes ]; then
        command+=(-v)
    fi
}

run_method() {
    local results="${folder}/results/${method}" status=0

    build_command
    echo ''
    echo "=== ${dataset}: ${method} ==="
    printf '%q ' "${command[@]}"
    echo ''
    if [ "${dry_run}" = yes ]; then
        return
    fi

    rm -rf "${results}"
    mkdir -p "${results}"
    if [ "${method}" = tfreqfisher ]; then
        cp "${folder}"/results/timefisher/timefisher_*.dat "${results}" || status=1
    fi
    if [ ${status} -eq 0 ]; then
        (cd "${results}" && "${command[@]}") 2>&1 | tee "${results}/log.txt"
        status=${PIPESTATUS[0]}
    fi

    if [ ${status} -eq 0 ]; then
        summary+=("$(printf '%-14s ok      %s' "${method}" \
                     "$(sed -n 's/^ - \(Run time\) of [^:]*/\1/p' "${results}/log.txt" | tail -1)")")
    else
        summary+=("$(printf '%-14s FAILED' "${method}")")
        n_failed=$((n_failed + 1))
    fi
}

# Command line

dry_run=no
verbose=no
while getopts 'nvh' option; do
    case ${option} in
        n) dry_run=yes ;;
        v) verbose=yes ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done
shift $((OPTIND - 1))
[ $# -ge 1 ] || usage 1

dataset=$(basename "$1")
folder="${examples}/${dataset}"
shift
[ -f "${folder}/config.sh" ] || fail "no dataset ${dataset}. Run ./run_example.sh -h for a list"

for method in "$@"; do
    case " ${all_methods} " in
        *" ${method} "*) ;;
        *) fail "no method ${method}. Choose from: ${all_methods}" ;;
    esac
done

# Settings; paths in the config file are relative to the folder of the dataset
cd "${folder}" || exit 1
. ./config.sh
[ -f "${inventory}" ] || fail "inventory ${inventory} not found, see ${dataset}/README.md"
[ -d "${data}" ] || fail "data directory ${data} not found, see ${dataset}/README.md"
inventory="$(cd "$(dirname "${inventory}")" && pwd)/$(basename "${inventory}")"
data="$(cd "${data}" && pwd)"

# Methods to run, in the order of all_methods
selection=" $* "
if [ $# -eq 0 ]; then
    selection=" ${all_methods} "
elif [[ ${selection} == *' tfreqfisher '* ]] && \
     ! ls "${folder}"/results/timefisher/timefisher_*.dat > /dev/null 2>&1; then
    echo 'NOTE: tfreqfisher needs the results of timefisher, so timefisher runs first'
    selection="${selection}timefisher "
fi

n_compiled=0
for method in ${all_methods}; do
    [ -x "${examples}/../${method}" ] && n_compiled=$((n_compiled + 1))
done
[ ${n_compiled} -gt 0 ] || fail 'no programs found. Run ./configure and make in the main folder first'

summary=()
n_failed=0
for method in ${all_methods}; do
    [[ ${selection} == *" ${method} "* ]] || continue
    if [ $# -eq 0 ] && [ ! -x "${examples}/../${method}" ]; then
        summary+=("$(printf '%-14s skipped (not compiled)' "${method}")")
        continue
    fi
    run_method
done

if [ "${dry_run}" = no ]; then
    echo ''
    echo "Summary of ${dataset} (output in ${folder}/results)"
    echo '----------------------------------------------------------------------'
    printf '%s\n' "${summary[@]}"
fi
[ ${n_failed} -eq 0 ]
