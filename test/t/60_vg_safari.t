#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 22

# Indexes of the small test graph
vg construct -a -r small/x.fa -v small/x.vcf.gz > x.vg
vg index -x x.xg x.vg
vg gbwt -o x.gbwt -x x.vg -v small/x.vcf.gz
vg gbwt -x x.xg -g x.gbz x.gbwt
vg index -j x.dist x.vg
vg minimizer -k 29 -w 11 -d x.dist -o x.min -z x.zipcodes x.gbz

INDEXES=(-Z x.gbz -d x.dist -m x.min -z x.zipcodes)
PROFILES=(--deam-5p safari/damage_5p.prof --deam-3p safari/damage_3p.prof)
READ_COUNT=$(( $(wc -l < reads/small.middle.ref.fq) / 4 ))

vg rymer -k 29 -w 11 -o x.ry x.gbz
is "${?}" "0" "vg rymer builds an RYmer index"

vg rymer 2>&1 | grep -q "10.1093/nargab/lqaf170"
is "${?}" "0" "vg rymer help asks to cite the SAFARI paper"

vg safari 2>&1 | grep -q "@article{rubin2025safari"
is "${?}" "0" "vg safari help gives the BibTeX entry of the SAFARI paper"

vg safari -h 2>&1 | grep -q -- "--posterior-threshold"
is "${?}" "0" "vg safari full help describes the SAFARI options"

vg safari -h 2>&1 | grep -q -- "--hit-cap"
is "${?}" "0" "vg safari full help describes the Giraffe options"

vg safari "${INDEXES[@]}" -q x.ry "${PROFILES[@]}" -f reads/small.middle.ref.fq > safari.gam 2> safari.log
is "${?}" "0" "vg safari maps reads"
is "$(vg view -aj safari.gam | wc -l)" "${READ_COUNT}" "vg safari writes one alignment per read"
grep -q "please cite" safari.log
is "${?}" "0" "vg safari asks to be cited when it maps"

vg giraffe -h 2>&1 | grep -q -i "safari\|rymer\|deam"
isnt "${?}" "0" "vg giraffe help does not mention SAFARI"

vg giraffe "${INDEXES[@]}" -q x.ry -f reads/small.middle.ref.fq > /dev/null 2>&1
isnt "${?}" "0" "vg giraffe refuses vg safari options"

# GAF has no timings, so the same mapping gives the same GAF.
vg safari "${INDEXES[@]}" -q x.ry "${PROFILES[@]}" -f reads/small.middle.ref.fq -o gaf > safari.gaf 2> /dev/null

rm -f x.ry
vg safari "${INDEXES[@]}" "${PROFILES[@]}" -f reads/small.middle.ref.fq -o gaf > built.gaf 2> /dev/null
is "${?}" "0" "vg safari builds an RYmer index when given none"
is "$(md5sum < built.gaf)" "$(md5sum < safari.gaf)" "the RYmer index vg safari builds is the one vg rymer builds"

vg safari "${INDEXES[@]}" -q x.ry -f reads/small.middle.ref.fq > /dev/null 2>&1
isnt "${?}" "0" "vg safari needs deamination profiles"

vg safari "${INDEXES[@]}" -q x.min "${PROFILES[@]}" -f reads/small.middle.ref.fq > /dev/null 2>&1
isnt "${?}" "0" "vg safari refuses an ordinary minimizer index as the RYmer index"

vg rymer -k 25 -w 11 -o x.k25.ry x.gbz
vg safari "${INDEXES[@]}" -q x.k25.ry "${PROFILES[@]}" -f reads/small.middle.ref.fq > /dev/null 2>&1
isnt "${?}" "0" "vg safari refuses an RYmer index whose k-mers are not the length of the minimizers"

vg safari "${INDEXES[@]}" -q x.ry "${PROFILES[@]}" -j 2 -f reads/small.middle.ref.fq > /dev/null 2>&1
isnt "${?}" "0" "vg safari refuses a posterior threshold above 1"

# Short reads damaged as the profiles say
vg sim -s 7 -n 300 -l 45 -x x.xg -a > sim.gam
vg view -X sim.gam > sim.fq
python3 -B ../scripts/deaminate_reads.py "${PROFILES[@]}" --seed 7 sim.fq > damaged.fq

vg giraffe "${INDEXES[@]}" -f damaged.fq > giraffe_damaged.gam
vg safari "${INDEXES[@]}" -q x.ry "${PROFILES[@]}" -f damaged.fq > safari_damaged.gam 2> /dev/null
is "${?}" "0" "vg safari maps damaged reads"
GIRAFFE_ALIGNED="$(vg stats -a giraffe_damaged.gam | grep '^Total aligned' | cut -f2 -d':' | tr -d ' ')"
SAFARI_ALIGNED="$(vg stats -a safari_damaged.gam | grep '^Total aligned' | cut -f2 -d':' | tr -d ' ')"
is "$(( SAFARI_ALIGNED >= GIRAFFE_ALIGNED ))" "1" "vg safari aligns at least as many damaged reads as vg giraffe (${SAFARI_ALIGNED} vs ${GIRAFFE_ALIGNED})"

vg sim -s 8 -n 100 -l 45 -p 120 -v 10 -x x.xg -a > pairs.gam
vg view -X pairs.gam > pairs.fq
vg safari "${INDEXES[@]}" -q x.ry "${PROFILES[@]}" -f pairs.fq -i > safari_pairs.gam 2> /dev/null
is "$(vg view -aj safari_pairs.gam | wc -l)" "200" "vg safari maps read pairs"

# Haplotype sampling builds the indexes, the RYmer index included, for the sampled graph.
vg gbwt -G haplotype-sampling/micb-kir3dl1.gfa --gbz-format -g sampling.gbz -r sampling.ri
vg index -j sampling.dist sampling.gbz
vg haplotypes --subchain-length 300 -H sampling.hapl sampling.gbz
vg safari -Z sampling.gbz --haplotype-name sampling.hapl --kff-name haplotype-sampling/HG003.kff -N HG003 \
    "${PROFILES[@]}" -f haplotype-sampling/HG003.fq.gz > sampled.gam 2> /dev/null
is "${?}" "0" "vg safari maps with haplotype sampling"
is "$(vg describe sampling.HG003.ry | grep -c 'rymer_index')" "1" "haplotype sampling builds an RYmer index for the sampled graph"

vg giraffe "${INDEXES[@]}" -f reads/small.middle.ref.fq > giraffe.gam
is "$(vg view -aj giraffe.gam | wc -l)" "${READ_COUNT}" "vg giraffe still maps reads"

rm -f x.vg x.xg x.gbwt x.gbz x.dist x.min x.zipcodes x.ry x.k25.ry
rm -f safari.gam safari.log safari.gaf built.gaf x.ry sim.gam sim.fq damaged.fq
rm -f giraffe_damaged.gam safari_damaged.gam pairs.gam pairs.fq safari_pairs.gam giraffe.gam
rm -f sampling.gbz sampling.ri sampling.dist sampling.hapl sampling.HG003.* sampled.gam
