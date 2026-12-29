#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0

prog=./preseq
infile=data/SRR1301329_1M_hist.txt
outdir=bound_pop_hist_out_$(uname)
if [[ -e "${infile}" ]]; then
    mkdir -p ${outdir}
    ${prog} bound_pop --seed 0 -o ${outdir}/out.txt ${infile}
    x=$(md5sum --ignore-missing -c tests/md5sum.txt | \
            grep "${outdir}" | \
            grep -c "OK$")
    if [[ "${x}" != "1" ]]; then
        exit 1;
    fi
    rm -r ${outdir}
else
    echo "${infile} not found; skipping remaining tests";
    exit 77;
fi
