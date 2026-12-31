#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 18


# Indexing a single graph
vg construct -r small/xy.fa -v small/xy2.vcf.gz -R x -C -a > x.vg 2> /dev/null
vg gbwt -x x.vg -v small/xy2.vcf.gz -g x.gbz
vg index -j x.dist x.gbz

# Default construction
vg minimizer --no-dist -o x.mi x.gbz
is $? 0 "default parameters"
is "$(vg describe x.mi | grep 'pggname =')" "$(vg describe x.gbz | grep 'pggname =')" "Graph name was copied to minimizer index"

# Construction fails without a distance index
vg minimizer -o x.mi x.gbz 2> /dev/null
is $? 1 "distance index or --no-dist is required"

# Single-threaded for deterministic results
vg minimizer --no-dist -t 1 -o x.mi x.gbz
is $? 0 "single-threaded construction"
is $(md5sum x.mi | cut -f 1 -d\ ) 24adbb7f775cda2117828fa13b228ca7 "construction is deterministic"

# Indexing syncmers
vg minimizer --no-dist -t 1 -o x.mi -c x.gbz
is $? 0 "syncmer index"
is $(md5sum x.mi | cut -f 1 -d\ ) 97d6424471bf6aff43ec6ed43add762e "construction is deterministic"

# Minimizer parameters
vg minimizer --no-dist -t 1 -k 7 -w 3 -o x.mi x.gbz
is $? 0 "minimizer parameters"
is $(md5sum x.mi | cut -f 1 -d\ ) 2cf6a0fdf9d4fe6ee9b42ae2f093971b "setting -k -w works correctly"

# Weighted minimizers with both kmer counting algorithms
# With the default threshold, this graph has no frequent kmers
vg minimizer --no-dist -t 1 -k 7 -w 3 -W --threshold 2 --fast-counting -o x.mi x.gbz
is $? 0 "weighted minimizers"
is $(md5sum x.mi | cut -f 1 -d\ ) 69c344b336db759cceab4d898463246b "construction is deterministic"
vg minimizer --no-dist -t 1 -k 7 -w 3 -W --threshold 2 --save-memory -o x.mi x.gbz
is $? 0 "space-efficient kmer counting"
is $(md5sum x.mi | cut -f 1 -d\ ) 69c344b336db759cceab4d898463246b "both kmer counting algorithms build the same index"

# Store zipcode payload in the index
# Construction will not be deterministic because the snarls are not deterministic
vg minimizer -t 1 -o x.mi -z x.zipcodes -d x.dist x.gbz
is $? 0 "construction with zipcode payload"

# Make sure the default is to include path information; we know this graph has
# few enough paths
is "$(vg describe x.mi | grep 'payload =' | cut -f2 -d'=' | sed 's/^ *//')" "zipcodes with paths" "zipcodes include paths by default"

# Store zipcode payload and path information in the index
# Construction will not be deterministic because the snarls are not deterministic
vg minimizer -t 1 -o x.mi -z x.zipcodes --rec-mode -d x.dist x.gbz
is $? 0 "construction with zipcode payload and mandatory path information"

# Build a path cover index
vg gbwt -P -x x.vg -g x_cover.gbz
vg minimizer -t 1 -o x.mi -z x.zipcodes --rec-mode -d x.dist x_cover.gbz 2>error.txt
is $? "1" "construction with mandatory path information fails on a path cover GBZ"
is $(grep 'path cover' error.txt | wc -l) "1" "error message references path cover as the problem"

rm -f x.vg x.dist x.mi x.zipcodes x.gbz x_cover.gbz error.txt
