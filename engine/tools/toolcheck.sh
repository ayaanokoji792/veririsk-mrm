#!/usr/bin/env bash
# toolcheck.sh versions.txt: every tool of `make reproduce`, at its minimum version.
# TOOLCHECK_SCOPE=engine checks only what the engine needs, so that `make engine` works on a machine
# without uv or LaTeX.
set -euo pipefail
scope=${TOOLCHECK_SCOPE:-all}
status=0
while read -r tool minimum needed _; do
    [[ -z ${tool} || ${tool} == \#* ]] && continue
    [[ ${scope} == engine && ${needed} != engine ]] && continue
    if ! path=$(command -v "${tool}"); then
        echo "toolcheck: ${tool} is missing (needs ${minimum} or later)" >&2
        status=1
        continue
    fi
    [[ ${minimum} == 0 ]] && { echo "toolcheck: ${tool} found at ${path}"; continue; }
    if [[ ${tool} == g++ ]]; then
        version=$(g++ -dumpfullversion)
    else
        # Read all of it first: with pipefail, a reader that stops early would fail the pipeline.
        text=$("${tool}" --version)
        version=$(grep -oE '[0-9]+(\.[0-9]+)+' <<<"${text}" | sed -n 1p)
    fi
    if [[ $(printf '%s\n%s\n' "${minimum}" "${version}" | sort -V | sed -n 1p) != "${minimum}" ]]; then
        echo "toolcheck: ${tool} ${version} is older than ${minimum}" >&2
        status=1
    else
        echo "toolcheck: ${tool} ${version}"
    fi
done < "${1:?usage: toolcheck.sh versions.txt}"
exit "${status}"
