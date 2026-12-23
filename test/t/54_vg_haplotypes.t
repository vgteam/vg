#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 152

# The test graph consists of two subgraphs of the HPRC Minigraph-Cactus v1.1 graph:
# - GRCh38#chr6:31498145-31511124 (micb)
# - GRCh38#chr19:54816468-54830778 (kir3dl1)
# The reads are 50x novaseq reads for HG003 mapping to those regions.

# Build indexes for the full graph.
vg gbwt -G haplotype-sampling/micb-kir3dl1.gfa --gbz-format -g full.gbz -r full.ri
vg index -j full.dist full.gbz

# Generate haplotype information
vg haplotypes --validate --subchain-length 300 -H full.hapl full.gbz
is $? 0 "generating haplotype information"
is "$(vg describe full.hapl | grep 'pggname = ')" "$(vg describe full.gbz | grep 'pggname = ')" "graph name was copied to haplotype information"

# Sample haplotypes separately
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --include-reference -g indirect.gbz full.gbz
is $? 0 "sampling from existing haplotype information"
is $(vg gbwt -S -Z indirect.gbz) 3 "1 generated + 2 reference samples"
is $(vg gbwt -C -Z indirect.gbz) 2 "2 contigs"
is $(vg gbwt -H -Z indirect.gbz) 6 "4 generated + 2 reference haplotypes"
is "$(vg describe indirect.gbz | grep -c 'pggname = ')" 1 "sampled GBZ contains graph name"
is "$(vg describe indirect.gbz | grep -c 'subgraph = ')" 1 "sampled GBZ contains a subgraph relationship"

# Sample the haplotypes directly
vg haplotypes --validate --subchain-length 300 -k haplotype-sampling/HG003.kff --include-reference -g direct.gbz full.gbz
is $? 0 "sampling the haplotypes directly"
cmp indirect.gbz direct.gbz
is $? 0 "the outputs are identical"

# Ignore homopolymers of length 3 or more
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --ignore-homopolymers 3 -g ignored.gbz full.gbz
is $? 0 "sampling with ignore homopolymers"
cmp ignored.gbz direct.gbz
is $? 1 "the output changes when ignoring homopolymers"

# Sample without reference
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff -g no_ref.gbz full.gbz
is $? 0 "sampling without adding reference"
is $(vg gbwt -S -Z no_ref.gbz) 1 "1 sample"
is $(vg gbwt -C -Z no_ref.gbz) 2 "2 contigs"
is $(vg gbwt -H -Z no_ref.gbz) 4 "4 haplotypes"

# Sample banning the selection of CHM13
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --ban-sample CHM13 -g ban_ref.gbz full.gbz
is $? 0 "sampling banning the selection of CHM13"
cmp ban_ref.gbz no_ref.gbz > /dev/null
is $? 1 "the output changes"

# Record where only reference paths could be chosen
is "$(vg gbwt -Z indirect.gbz --tags | grep -c '^reference_only')" 0 "no reference-only intervals when panel haplotypes can be chosen"
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --include-reference \
    $(vg gbwt -Z full.gbz -S --list-names | grep -v -e CHM13 -e GRCh38 | sed 's/^/--ban-sample /') -g ban_panel.gbz full.gbz
is $? 0 "sampling banning every panel sample"
is "$(vg gbwt -Z ban_panel.gbz --tags | awk '$1 == "reference_only" {print $2}')" \
    "$(vg paths -E -x ban_panel.gbz | grep -v '^recombination' | LC_ALL=C sort | awk '{printf "%s%s:0-%s", (NR > 1 ? "," : ""), $1, $2}')" \
    "every reference path is reference-only over its whole length"
BAN_ALL_BUT_ONE=$(vg gbwt -Z full.gbz -S --list-names | grep -v -e CHM13 -e GRCh38 -e HG00621 | sed 's/^/--ban-sample /')
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --diploid-sampling \
    $BAN_ALL_BUT_ONE -g one_panel.gbz full.gbz
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --diploid-sampling \
    --extra-fragments --badness 0.01 $BAN_ALL_BUT_ONE -g one_panel_extra.gbz full.gbz
is "$(vg gbwt -Z one_panel.gbz --tags | grep -c '^reference_only'):$(vg gbwt -Z one_panel_extra.gbz --tags | grep -c '^reference_only')" "1:0" \
    "extra fragments from the panel make subchains not reference-only"
rm -f one_panel.gbz one_panel_extra.gbz

# A panel haplotype (A) identical to the reference and another (B) differing by N bases
printf 'H\tVN:Z:1.1\tRS:Z:CHM13\n' > refonly.gfa
printf 'S\t1\tGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGT\n' >> refonly.gfa
printf 'S\t2\tA\nS\t3\tN\n' >> refonly.gfa
printf 'S\t4\tGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATT\n' >> refonly.gfa
printf 'S\t5\tC\nS\t6\tN\n' >> refonly.gfa
printf 'S\t7\tTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAA\n' >> refonly.gfa
for edge in "1 2" "1 3" "2 4" "3 4" "4 5" "4 6" "5 7" "6 7"; do
    set -- $edge
    printf 'L\t%s\t+\t%s\t+\t0M\n' $1 $2 >> refonly.gfa
done
printf 'W\tCHM13\t0\tchr1\t0\t242\t>1>2>4>5>7\n' >> refonly.gfa
printf 'W\tA\t1\tchr1\t0\t242\t>1>2>4>5>7\n' >> refonly.gfa
printf 'W\tB\t1\tchr1\t0\t242\t>1>3>4>6>7\n' >> refonly.gfa
vg gbwt -G refonly.gfa --gbz-format -g refonly.gbz -r refonly.ri
vg index -j refonly.dist refonly.gbz
vg haplotypes --subchain-length 30 -H refonly.hapl refonly.gbz
vg haplotypes -i refonly.hapl -k haplotype-sampling/HG003.kff --include-reference --ban-sample B -g refonly_out.gbz refonly.gbz
is "$(vg gbwt -Z refonly_out.gbz --tags | grep -c '^reference_only')" 0 "no reference-only intervals where a panel haplotype spells the reference"
vg haplotypes -i refonly.hapl -k haplotype-sampling/HG003.kff --include-reference --ban-sample A --ban-sample B -g refonly_out.gbz refonly.gbz
is "$(vg gbwt -Z refonly_out.gbz --tags | awk '$1 == "reference_only" {print $2}')" "CHM13#0#chr1:0-242" "the reference is reference-only when its panel copy is banned"
vg haplotypes -i refonly.hapl -k haplotype-sampling/HG003.kff --include-reference --ban-sample A -g refonly_out.gbz refonly.gbz
is "$(vg gbwt -Z refonly_out.gbz --tags | grep -c '^reference_only')" 0 "no reference-only intervals when a differing panel haplotype is selected"
vg haplotypes -i refonly.hapl -k haplotype-sampling/HG003.kff --include-reference --ban-sample A --max-n-bp 0 -g refonly_out.gbz refonly.gbz
is "$(vg gbwt -Z refonly_out.gbz --tags | awk '$1 == "reference_only" {print $2}')" "CHM13#0#chr1:0-242" "the reference is reference-only when the N-base limit rejects the panel"
rm -f refonly.gfa refonly.gbz refonly.ri refonly.dist refonly.hapl refonly_out.gbz

# Chains without snarls are sampled as full haplotypes: chr1 has only the reference, chr2 also a panel haplotype
printf 'H\tVN:Z:1.1\tRS:Z:CHM13\n' > fullhap.gfa
printf 'S\t1\tGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGT\n' >> fullhap.gfa
printf 'S\t2\tGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATT\n' >> fullhap.gfa
printf 'W\tCHM13\t0\tchr1\t0\t80\t>1\n' >> fullhap.gfa
printf 'W\tCHM13\t0\tchr2\t0\t80\t>2\n' >> fullhap.gfa
printf 'W\tA\t1\tchr2\t0\t80\t>2\n' >> fullhap.gfa
vg gbwt -G fullhap.gfa --gbz-format -g fullhap.gbz -r fullhap.ri
vg index -j fullhap.dist fullhap.gbz
vg haplotypes -H fullhap.hapl fullhap.gbz
vg haplotypes -i fullhap.hapl -k haplotype-sampling/HG003.kff --include-reference -g fullhap_out.gbz fullhap.gbz
is "$(vg gbwt -Z fullhap_out.gbz --tags | awk '$1 == "reference_only" {print $2}')" "CHM13#0#chr1:0-80" "a full-haplotype chain is reference-only when it has only reference paths"
rm -f fullhap.gfa fullhap.gbz fullhap.ri fullhap.dist fullhap.hapl fullhap_out.gbz

# Sample a contig using the high-coverage model
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --high-cov-contig chr6 -g hicov.gbz full.gbz
is $? 0 "sampling with a high-coverage contig"
cmp hicov.gbz no_ref.gbz
is $? 1 "the high-coverage model changes the output"

# The high-coverage haplotype count applies to high-coverage contigs
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --high-cov-contig chr6 --high-cov-num-haps 8 -g hicov8.gbz full.gbz
is $? 0 "sampling with a high-coverage contig and 8 haplotypes"
is $([ $(vg gbwt -H -Z hicov8.gbz) -gt $(vg gbwt -H -Z no_ref.gbz) ] && echo 1 || echo 0) 1 "more haplotypes are generated for the high-coverage contig"

# A high-coverage contig can be selected by PanSN-style name
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --high-cov-contig GRCh38#0#chr6 -g hicov_pansn.gbz full.gbz
is $? 0 "sampling with a high-coverage contig by PanSN name"
cmp hicov_pansn.gbz hicov.gbz
is $? 0 "plain and PanSN contig names produce identical output"

# Selecting an unknown high-coverage contig fails
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --high-cov-contig no_such_contig -g /dev/null full.gbz 2> hicov_log.txt
is $? 1 "an unknown high-coverage contig fails"
is $(grep -c "found 0 chains for contig" hicov_log.txt) 1 "an appropriate error message is printed"

# Sample a contig using the half-coverage model
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --half-cov-contig chr6 -g halfcov.gbz full.gbz
is $? 0 "sampling with a half-coverage contig"
cmp halfcov.gbz no_ref.gbz
is $? 1 "the half-coverage model changes the output"

# The half-coverage haplotype count applies to half-coverage contigs
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --half-cov-contig chr6 --half-cov-num-haps 6 -g halfcov6.gbz full.gbz
is $? 0 "sampling with a half-coverage contig and 6 haplotypes"
is $([ $(vg gbwt -H -Z halfcov6.gbz) -gt $(vg gbwt -H -Z no_ref.gbz) ] && echo 1 || echo 0) 1 "more haplotypes are generated for the half-coverage contig"

# A half-coverage contig can be selected by PanSN-style name
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --half-cov-contig GRCh38#0#chr6 -g halfcov_pansn.gbz full.gbz
is $? 0 "sampling with a half-coverage contig by PanSN name"
cmp halfcov_pansn.gbz halfcov.gbz
is $? 0 "plain and PanSN contig names produce identical output for half-coverage"

# A contig cannot be both high-coverage and half-coverage
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --high-cov-contig chr6 --half-cov-contig chr6 -g /dev/null full.gbz 2> bothcov_log.txt
is $? 1 "a contig cannot be both high-coverage and half-coverage"
is $(grep -c "both high-coverage and half-coverage" bothcov_log.txt) 1 "an appropriate error message is printed"

# Exclude a contig from personalization using a plain contig name.
# The excluded chain is copied through verbatim, preserving all of its original
# haplotypes, so the output has more haplotypes than plain sampling.
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --exclude-contig chr6 -g exclude.gbz full.gbz
is $? 0 "sampling with an excluded contig"
cmp exclude.gbz no_ref.gbz
is $? 1 "excluding a contig changes the output"
is $([ $(vg gbwt -C -Z exclude.gbz) -gt $(vg gbwt -C -Z no_ref.gbz) ] && echo 1 || echo 0) 1 "excluding a contig preserves its original contig names"
is $([ $(vg gbwt -H -Z exclude.gbz) -gt $(vg gbwt -H -Z no_ref.gbz) ] && echo 1 || echo 0) 1 "excluding a contig preserves its original haplotypes"

# Excluding a contig by PanSN-style name resolves to the same chain
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --exclude-contig GRCh38#0#chr6 -g exclude_pansn.gbz full.gbz
is $? 0 "sampling with an excluded contig by PanSN name"
cmp exclude_pansn.gbz exclude.gbz
is $? 0 "plain and PanSN contig names produce identical output"

# Excluding an unknown contig fails
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --exclude-contig no_such_contig -g /dev/null full.gbz 2> exclude_log.txt
is $? 1 "excluding an unknown contig fails"
is $(grep -c "found 0 chains for contig" exclude_log.txt) 1 "an appropriate error message is printed"

# Wrapping a contig appends each generated haplotype's origin fragment onto its
# last fragment. The chr6 haplotypes here are unfragmented, so the origin and the
# last fragment coincide and the path is exactly doubled. Build a
# reference-including baseline so we can also check the reference path is intact.
# --validate is not used here: wrapping intentionally adds an origin-spanning
# edge that is absent from the source graph, which the validator would reject.
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference -g wrap_base.gbz full.gbz
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --wrap chr6 -g wrap.gbz full.gbz
is $? 0 "sampling with a wrapped contig"
cmp wrap.gbz wrap_base.gbz
is $? 1 "wrapping a contig changes the output"
is $(vg paths -E -x wrap.gbz | awk '$1 == "recombination#1#chr6#0" {print $2}') $(echo "2 * $(vg paths -E -x wrap_base.gbz | awk '$1 == "recombination#1#chr6#0" {print $2}')" | bc) "the wrapped haplotype is exactly doubled"
is "$(vg paths -E -x wrap.gbz | grep 'recombination.*chr19')" "$(vg paths -E -x wrap_base.gbz | grep 'recombination.*chr19')" "haplotypes on an unwrapped contig are unchanged"
is "$(vg paths -E -x wrap.gbz | grep 'GRCh38#0#chr6')" "$(vg paths -E -x wrap_base.gbz | grep 'GRCh38#0#chr6')" "the reference path on the wrapped contig is unchanged"

# Wrapping a contig by PanSN-style name resolves to the same chain
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --wrap GRCh38#0#chr6 -g wrap_pansn.gbz full.gbz
is $? 0 "sampling with a wrapped contig by PanSN name"
cmp wrap_pansn.gbz wrap.gbz
is $? 0 "plain and PanSN wrap contig names produce identical output"

# Wrapping an unknown contig fails
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --wrap no_such_contig -g /dev/null full.gbz 2> wrap_log.txt
is $? 1 "wrapping an unknown contig fails"
is $(grep -c "found 0 chains for contig" wrap_log.txt) 1 "an appropriate error message is printed"

# Wrapping and excluding the same contig fails
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --wrap chr6 --exclude-contig chr6 -g /dev/null full.gbz 2> wrap_exclude_log.txt
is $? 1 "wrapping and excluding the same contig fails"
is $(grep -c "cannot be both wrapped and excluded" wrap_exclude_log.txt) 1 "an appropriate error message is printed"

# Diploid sampling
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --diploid-sampling -g diploid.gbz full.gbz
is $? 0 "diploid sampling"
is $(vg gbwt -S -Z diploid.gbz) 3 "1 generated + 2 reference samples"
is $(vg gbwt -C -Z diploid.gbz) 2 "2 contigs"
is $(vg gbwt -H -Z diploid.gbz) 4 "2 generated + 2 reference haplotypes"

# Diploid sampling using a preset
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --preset diploid -g diploid2.gbz full.gbz
is $? 0 "diploid sampling using a preset"
cmp diploid.gbz diploid2.gbz
is $? 0 "the outputs are identical"

# Diploid sampling with a specified reference sample
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --diploid-sampling --set-reference GRCh38 -g diploid3.gbz full.gbz
is $? 0 "diploid sampling with a specified reference sample"
is $(vg gbwt -S -Z diploid3.gbz) 2 "1 generated + 1 reference samples"
is $(vg gbwt -C -Z diploid3.gbz) 2 "2 contigs"
is $(vg gbwt -H -Z diploid3.gbz) 3 "2 generated + 1 reference haplotypes"

# Compare --preset ont to explicit parameters
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --include-reference --diploid-sampling --ignore-homopolymers 8 -g diploid_ignore.gbz full.gbz
is $? 0 "diploid sampling with --ignore-homopolymers 8"
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --preset ont -g diploid_ont.gbz full.gbz
is $? 0 "diploid sampling with --preset ont"
cmp diploid_ignore.gbz diploid_ont.gbz
is $? 0 "the outputs are identical"

# Subchain kmers, the selection limits, threading by similarity, and the model pair
vg haplotypes --validate --subchain-length 300 --subchain-kmers -H subchain.hapl full.gbz
is $? 0 "generating haplotype information with subchain kmers"
SUBCHAIN_SAMPLING="-i subchain.hapl -k haplotype-sampling/HG003.kff --num-haplotypes 8"
# What --preset model sets, apart from the number of haplotypes.
MODEL_OPTIONS="--include-reference --continuity-bonus 2 --max-new-bp 1000 --bp-escape 300 --max-n-bp 0 --similar-threading --model-pair"
vg haplotypes --validate -t 4 ${SUBCHAIN_SAMPLING} ${MODEL_OPTIONS} -g model_pair.gbz full.gbz
is $? 0 "sampling with the model pair"
is $(vg gbwt -C -Z model_pair.gbz) 2 "2 contigs"
is $(vg gbwt -H -Z model_pair.gbz) 10 "8 generated + 2 reference haplotypes"
vg haplotypes -t 1 ${SUBCHAIN_SAMPLING} ${MODEL_OPTIONS} -g model_pair_t1.gbz full.gbz
cmp -s model_pair.gbz model_pair_t1.gbz
is $? 0 "the model pair does not depend on the number of threads"
vg haplotypes --preset model ${SUBCHAIN_SAMPLING} -g preset_model.gbz full.gbz
cmp -s model_pair.gbz preset_model.gbz
is $? 0 "the model preset sets the model pair options"
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --preset model -g /dev/null full.gbz 2> preset_log.txt
is $? 1 "the model preset needs an index with subchain kmers"
is $(grep -c "the model preset needs haplotype information built with --subchain-kmers" preset_log.txt) 1 "an appropriate error message is printed"
# The next three runs each leave out one of the model options.
vg haplotypes ${SUBCHAIN_SAMPLING} ${MODEL_OPTIONS/ --model-pair} -g no_model_pair.gbz full.gbz
cmp -s model_pair.gbz no_model_pair.gbz
is $? 1 "the model pair changes the output"
vg haplotypes ${SUBCHAIN_SAMPLING} ${MODEL_OPTIONS/ --similar-threading} -g no_similar.gbz full.gbz
cmp -s model_pair.gbz no_similar.gbz
is $? 1 "threading by similarity changes the output"
vg haplotypes ${SUBCHAIN_SAMPLING} ${MODEL_OPTIONS/ --continuity-bonus 2} -g no_bonus.gbz full.gbz
cmp -s model_pair.gbz no_bonus.gbz
is $? 1 "the continuity bonus changes the output"
vg haplotypes ${SUBCHAIN_SAMPLING} --include-reference -g no_limit.gbz full.gbz
vg haplotypes ${SUBCHAIN_SAMPLING} --include-reference --max-new-bp 10 -g bp_limit.gbz full.gbz
cmp -s no_limit.gbz bp_limit.gbz
is $? 1 "the new-bp limit changes the output"
vg haplotypes ${SUBCHAIN_SAMPLING} --include-reference --max-new-bp 10 --bp-escape 10 -g bp_escape.gbz full.gbz
cmp -s bp_limit.gbz bp_escape.gbz
is $? 1 "the bp escape changes the output"
vg haplotypes ${SUBCHAIN_SAMPLING} --max-new-bp 10 -g bp_limit_no_ref.gbz full.gbz
cmp -s <(vg paths -F -x bp_limit.gbz -Q recombination) <(vg paths -F -x bp_limit_no_ref.gbz -Q recombination)
is $? 0 "the reference paths do not change the generated haplotypes"
# The generated haplotypes on chr6 in FASTA.
generated_on_chr6() { vg paths -F -x "$1" -Q recombination | awk '/^>/ { keep = /#chr6/ } keep'; }
vg haplotypes ${SUBCHAIN_SAMPLING} --high-cov-contig chr6 -g hicov_subchain.gbz full.gbz
vg haplotypes ${SUBCHAIN_SAMPLING} --high-cov-contig chr6 --model-pair -g hicov_model_pair.gbz full.gbz
cmp -s <(generated_on_chr6 hicov_subchain.gbz) <(generated_on_chr6 hicov_model_pair.gbz)
is $? 0 "a high-coverage contig gets no model pairs"
vg haplotypes --validate -i full.hapl -k haplotype-sampling/HG003.kff --num-haplotypes 4 --model-pair -g model_pair_unique.gbz full.gbz
is $? 0 "the model pair works with minimizers with a single occurrence"
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff --bp-escape 300 -g /dev/null full.gbz 2> escape_log.txt
is $? 1 "the bp escape needs a new-bp limit"
is $(grep -c "bp escape needs a new-bp limit" escape_log.txt) 1 "an appropriate error message is printed"

# Tree pieces. With short subchains, three snarls of the test graph with nested chains
# are giant snarls of at least 20 bp and subchains of their own.
TREE_INDEX="--subchain-length 10 --subchain-kmers -H tree.hapl"
vg haplotypes ${TREE_INDEX} --giant-snarl-length 20 --tree-output tree.pieces full.gbz
is $? 0 "generating tree pieces"
is $(vg describe tree.pieces | grep "giant_snarls = " | tr ',' '\n' | wc -l) 3 "the tree pieces list three giant snarls"
vg haplotypes ${TREE_INDEX} --tree-output no_giants.pieces full.gbz
is "$(vg describe no_giants.pieces | grep -c '0 subchains')" 1 "no giant snarls with the default length"
TREE_SAMPLING="--preset model --num-haplotypes 8 -i tree.hapl -k haplotype-sampling/HG003.kff"
OMP_NUM_THREADS=4 vg haplotypes --validate -t 4 ${TREE_SAMPLING} --tree-pieces tree.pieces -g tree_t4.gbz full.gbz
is $? 0 "sampling with tree pieces"
is $(vg gbwt -H -Z tree_t4.gbz) 10 "8 generated + 2 reference haplotypes"
vg haplotypes -t 1 ${TREE_SAMPLING} --tree-pieces tree.pieces -g tree_t1.gbz full.gbz
cmp -s tree_t1.gbz tree_t4.gbz
is $? 0 "sampling with tree pieces does not depend on the number of threads"
vg haplotypes -t 1 ${TREE_SAMPLING} -g no_tree.gbz full.gbz
cmp -s tree_t1.gbz no_tree.gbz
is $? 1 "tree pieces change the output"
vg haplotypes --subchain-length 30 --subchain-kmers -H other.hapl --giant-snarl-length 20 --tree-output other.pieces full.gbz
vg haplotypes ${TREE_SAMPLING} --tree-pieces other.pieces -g /dev/null full.gbz 2> tree_log.txt
is $? 1 "tree pieces must match the haplotype information"
is $(grep -c "do not match the haplotype information" tree_log.txt) 1 "an appropriate error message is printed"
vg haplotypes -i tree.hapl -k haplotype-sampling/HG003.kff --diploid-sampling --tree-pieces tree.pieces -g /dev/null full.gbz 2> tree_log.txt
is $? 1 "tree pieces cannot be used with diploid sampling"
is $(grep -c "cannot be used with --diploid-sampling" tree_log.txt) 1 "an appropriate error message is printed"
vg haplotypes -i tree.hapl --tree-output again.pieces -k haplotype-sampling/HG003.kff -g /dev/null full.gbz 2> tree_log.txt
is $? 1 "tree pieces are built with the haplotype information"
is $(grep -c "needs haplotype information to be generated" tree_log.txt) 1 "an appropriate error message is printed"

# The subchains of all chains are built as one set of tasks, and a large subchain uses
# all threads by itself. Selection without a continuity bonus is parallel as well. None of
# it may depend on the number of threads. OMP_NUM_THREADS lets vg use 4 threads on a
# machine with fewer cores.
vg haplotypes -t 1 --subchain-length 300 --subchain-kmers -H full_t1.hapl full.gbz
OMP_NUM_THREADS=4 vg haplotypes -t 4 --subchain-length 300 --subchain-kmers -H full_t4.hapl full.gbz
cmp -s full_t1.hapl full_t4.hapl
is $? 0 "subchain kmers do not depend on the number of threads"
vg haplotypes -t 1 --subchain-length 300 -H full_unique_t1.hapl full.gbz
OMP_NUM_THREADS=4 vg haplotypes -t 4 --subchain-length 300 -H full_unique_t4.hapl full.gbz
cmp -s full_unique_t1.hapl full_unique_t4.hapl
is $? 0 "minimizers with a single occurrence do not depend on the number of threads"
# The nodes up to 61718199 are the micb component of the test graph. With long
# subchains, some of its subchains are large enough to use all threads.
awk -F '\t' '{ split($7, w, /[<>]/) } $1 == "H" || ($1 == "S" && $2 <= 61718199) || ($1 == "L" && $2 <= 61718199) || ($1 == "W" && w[2] <= 61718199)' \
    haplotype-sampling/micb-kir3dl1.gfa > micb.gfa
vg gbwt -G micb.gfa --gbz-format -g micb.gbz -r micb.ri
vg index -j micb.dist micb.gbz
vg haplotypes -t 1 --subchain-length 5000 --subchain-kmers -H micb_t1.hapl micb.gbz
OMP_NUM_THREADS=4 vg haplotypes -v 2 -t 4 --subchain-length 5000 --subchain-kmers -H micb_t4.hapl micb.gbz 2> micb_log.txt
is $(grep -c "large subchains with all threads" micb_log.txt) 1 "some subchains are built with all threads"
cmp -s micb_t1.hapl micb_t4.hapl
is $? 0 "large subchains with subchain kmers do not depend on the number of threads"
vg haplotypes -t 1 --subchain-length 5000 -H micb_unique_t1.hapl micb.gbz
OMP_NUM_THREADS=4 vg haplotypes -t 4 --subchain-length 5000 -H micb_unique_t4.hapl micb.gbz
cmp -s micb_unique_t1.hapl micb_unique_t4.hapl
is $? 0 "large subchains with minimizers with a single occurrence do not depend on the number of threads"
vg haplotypes -t 1 ${SUBCHAIN_SAMPLING} --include-reference -g parallel_t1.gbz full.gbz
OMP_NUM_THREADS=4 vg haplotypes -t 4 ${SUBCHAIN_SAMPLING} --include-reference -g parallel_t4.gbz full.gbz
cmp -s parallel_t1.gbz parallel_t4.gbz
is $? 0 "selection without a continuity bonus does not depend on the number of threads"
vg haplotypes -t 1 -i full.hapl -k haplotype-sampling/HG003.kff --diploid-sampling -g diploid_t1.gbz full.gbz
OMP_NUM_THREADS=4 vg haplotypes -t 4 -i full.hapl -k haplotype-sampling/HG003.kff --diploid-sampling -g diploid_t4.gbz full.gbz
cmp -s diploid_t1.gbz diploid_t4.gbz
is $? 0 "diploid sampling does not depend on the number of threads"

# An index with subchain kmers stores the N bases of the walk of each sequence. Node
# 61717542, which more than one but not every haplotype visits, is all N, so the stored counts
# differ between sequences, and validation checks that each count is stored with its
# sequence.
awk -F '\t' -v OFS='\t' '$1 == "S" && $2 == "61717542" { gsub(/./, "N", $3); found = 1 } { print } END { exit !found }' micb.gfa > micb_n.gfa &&
    vg gbwt -G micb_n.gfa --gbz-format -g micb_n.gbz -r micb_n.ri &&
    vg index -j micb_n.dist micb_n.gbz &&
    vg haplotypes --validate --subchain-length 300 --subchain-kmers -H micb_n.hapl micb_n.gbz
is $? 0 "the N bases of the walks are stored with their sequences"

# Sampling with a gref reference. Build a gref version of the test graph; -l 1 keeps
# every fragment so the length filter has something to act on.
vg paths -x haplotype-sampling/micb-kir3dl1.gfa --compute-gref -Q GRCh38 -l 1 > gref.pg
is $? 0 "computing a gref cover on the test graph"
vg convert -f gref.pg > gref.gfa
vg gbwt -G gref.gfa --gbz-format -g gref.gbz -r gref.ri
vg index -j gref.dist gref.gbz
vg haplotypes --validate --subchain-length 300 -H gref.hapl gref.gbz
is $? 0 "generating haplotype information for the gref graph"

# Same GBZ, same haplotype information, same kmers: only the reference sample differs.
vg haplotypes --validate -i gref.hapl -k haplotype-sampling/HG003.kff --include-reference \
    --set-reference GRCh38 -g gref_base.gbz gref.gbz
is $? 0 "sampling the gref graph with the base reference"
vg haplotypes --validate -i gref.hapl -k haplotype-sampling/HG003.kff --include-reference \
    --set-reference gref_GRCh38 --min-gref-len 1 -g gref_ref.gbz gref.gbz
is $? 0 "sampling the gref graph with the gref reference"

# The gref reference must not change the topology: same nodes and same edges.
topology() { vg convert --no-translation -f "$1" | awk '$1=="S" || $1=="L"' | sort; }
cmp -s <(topology gref_base.gbz) <(topology gref_ref.gbz)
is $? 0 "the gref reference gives the same nodes and edges as the base reference"

# Prints the gref pieces in FASTA $2 that do not spell their fragment in FASTA $1 from
# their subrange start.
bad_gref_pieces() {
    awk '/^>/ { n = substr($0, 2); next } FNR == NR { full[n] = full[n] $0; next } n ~ /_alt/ { piece[n] = piece[n] $0 }
        END { for (p in piece) { b = p; o = 0; if (match(p, /\[[0-9]+\]$/)) { b = substr(p, 1, RSTART - 1); o = substr(p, RSTART + 1, RLENGTH - 2) }
              if (substr(full[b], o + 1, length(piece[p])) != piece[p]) print p } }' "$1" "$2"
}

# The gref fragments survive, clipped, and only with the gref reference.
is $(vg paths -L -x gref_base.gbz | grep -c '_alt') 0 "no gref fragments without the gref reference"
is $([ $(vg paths -L -x gref_ref.gbz | grep -c '_alt\[') -gt 0 ] && echo 1 || echo 0) 1 "gref fragments are clipped into subranges"
vg paths -F -x gref.gbz -Q gref_ > gref.fa
vg paths -F -x gref_ref.gbz -Q gref_ > gref_ref.fa
is "$(bad_gref_pieces gref.fa gref_ref.fa)" "" "every gref piece spells its fragment from its subrange start"

# Re-sampling keeps the offsets relative to the original fragment.
vg gbwt -Z gref_ref.gbz -r gref_ref.ri
vg index -j gref_ref.dist gref_ref.gbz
vg haplotypes -k haplotype-sampling/HG003.kff --include-reference --num-haplotypes 2 --min-gref-len 1 -g gref_ref2.gbz gref_ref.gbz
is $? 0 "re-sampling the gref-sampled graph"
vg paths -F -x gref_ref2.gbz -Q gref_ > gref_ref2.fa
is "$(bad_gref_pieces gref.fa gref_ref2.fa)" "" "re-sampled gref pieces keep offsets relative to the original fragment"

# The length filter drops fragments without touching the topology.
vg haplotypes --validate -i gref.hapl -k haplotype-sampling/HG003.kff --include-reference \
    --set-reference gref_GRCh38 --min-gref-len 1000000 -g gref_long.gbz gref.gbz
is $(vg paths -L -x gref_long.gbz | grep -c '_alt') 0 "--min-gref-len drops short gref fragments"
cmp -s <(topology gref_base.gbz) <(topology gref_long.gbz)
is $? 0 "dropping gref fragments keeps the topology"

# A non-PanSN reference whose gref copy comes first in path order (gref_x6 before x6): the
# chains, and so the generated haplotypes, must still be named after the reference, and the
# reference paths must keep their subranges.
vg convert -W -f haplotype-sampling/micb-kir3dl1.gfa | sed -e '/^H/d' -e 's/^\(P.\)GRCh38#0#chr/\1x/' > generic.gfa
vg paths -x generic.gfa --compute-gref -Q x -l 1 > generic.pg
vg convert -f generic.pg > generic_gref.gfa
vg gbwt -G generic_gref.gfa --gbz-format -g generic.gbz -r generic.ri
vg index -j generic.dist generic.gbz
vg haplotypes --validate --subchain-length 300 -k haplotype-sampling/HG003.kff --include-reference --min-gref-len 1 -g generic_out.gbz generic.gbz
is $(vg paths -L -x generic_out.gbz | grep -c '^recombination#[0-9]*#x[0-9]*#') 8 "a generic gref reference does not rename the generated haplotypes"
is "$(vg paths -L -x generic_out.gbz | grep -v '_alt' | grep -v '^recombination' | sort)" "$(vg paths -L -x generic.gbz | grep -v '_alt' | grep -v '#' | sort)" "generic reference paths keep their subranges"

# A gref cover is never a haplotype candidate, as its copy of the reference would take slots
# from real haplotypes. Reads tiling GRCh38 make the reference the first pick, and would make
# its copy the next, so a gref graph must sample the same nodes and edges as the graph it was
# computed from. Giraffe counts the kmers, as it has no way to ban the gref sample.
vg paths -F -x full.gbz -Q GRCh38 | awk '/^>/ { if (s) tile(); s = ""; next } { s = s $0 }
    function tile() { for (i = 1; i + 149 <= length(s); i += 5) { r = substr(s, i, 150); q = r; gsub(/./, "I", q); print "@r" ++n "\n" r "\n+\n" q } }
    END { tile() }' > grch38.fq
vg gbwt -G generic.gfa --gbz-format -g generic_base.gbz -r generic_base.ri
vg index -j generic_base.dist generic_base.gbz
vg haplotypes --subchain-length 300 -H generic_base.hapl generic_base.gbz
vg haplotypes --subchain-length 300 -H generic.hapl generic.gbz
rm -f cand_*
for graph in full gref generic_base generic; do
    vg giraffe -Z ${graph}.gbz --haplotype-name ${graph}.hapl --no-diploid-sampling --num-haplotypes 4 \
        --index-basename cand_${graph} -N GRCH -f grch38.fq > /dev/null 2> /dev/null
done
cmp -s <(topology cand_full.GRCH.gbz) <(topology cand_gref.GRCH.gbz)
is $? 0 "the gref graph samples the same nodes and edges as the base graph"
cmp -s <(topology cand_generic_base.GRCH.gbz) <(topology cand_generic.GRCH.gbz)
is $? 0 "the same holds for a generic gref reference"

# Giraffe integration, guessed output name
rm -f full.HG003.* default.gam
vg giraffe --progress -Z full.gbz --haplotype-name full.hapl --kff-name haplotype-sampling/HG003.kff \
    -f haplotype-sampling/HG003.fq.gz > default.gam 2> /dev/null
is $? 0 "Giraffe integration with a guessed output name"
cmp diploid.gbz full.HG003.gbz
is $? 0 "the sampled graph is identical to a manually sampled one"

# Giraffe integration, specified output name
rm -f sampled.003HG.* specified.gam
vg giraffe --progress -Z full.gbz --haplotype-name full.hapl --kff-name haplotype-sampling/HG003.kff \
    --index-basename sampled -N 003HG \
    -f haplotype-sampling/HG003.fq.gz > specified.gam 2> /dev/null
is $? 0 "Giraffe integration with a specified output name"
cmp full.HG003.gbz sampled.003HG.gbz
is $? 0 "the sampled graphs are identical"

# Giraffe integration, specified reference sample
rm -f GRCh38.HG003.* HG003_GRCh38.gam
vg giraffe --progress -Z full.gbz --haplotype-name full.hapl --kff-name haplotype-sampling/HG003.kff \
    --index-basename GRCh38 -N HG003 --set-reference GRCh38 \
    -f haplotype-sampling/HG003.fq.gz > HG003_GRCh38.gam 2> /dev/null
is $? 0 "Giraffe integration with a specified reference sample"
cmp diploid3.gbz GRCh38.HG003.gbz
is $? 0 "the sampled graph is identical to a manually sampled one"

# Giraffe integration, haplotype index built automatically from the GBZ.
# Providing --kff-name without --haplotype-name implies haplotype sampling;
# the haplotype index (.hapl) is built by the IndexRegistry from the GBZ.
rm -f auto_hapl.HG003.* auto_hapl.gam auto_hapl.dist
vg giraffe --progress -Z full.gbz --kff-name haplotype-sampling/HG003.kff \
    --index-basename auto_hapl -N HG003 \
    -f haplotype-sampling/HG003.fq.gz > auto_hapl.gam 2> /dev/null
is $? 0 "Giraffe builds haplotype index automatically"
is "$(vg gbwt -H -Z auto_hapl.HG003.gbz)" 4 "auto-built hapl produces 2 diploid + 2 reference haplotypes"

# Giraffe integration, kmer counting done automatically from reads.
# Providing --haplotype-name without --kff-name implies haplotype sampling;
# the kmer counts (.kff) are built by the IndexRegistry from the reads using kmc.
rm -f auto_kff.HG003.* auto_kff.gam auto_kff.dist
vg giraffe --progress -Z full.gbz --haplotype-name full.hapl \
    --index-basename auto_kff -N HG003 \
    -f haplotype-sampling/HG003.fq.gz -o gaf > auto_kff.gaf 2> /dev/null
is $? 0 "Giraffe counts kmers from reads automatically"
is "$(vg gbwt -H -Z auto_kff.HG003.gbz)" 4 "auto kmer counting produces 2 diploid + 2 reference haplotypes"

# KMC prints statistics to stdout.
# Check that the stats are not included in the alignment output.
is "$(head -n 1 auto_kff.gaf | cut -f 1)" "@HD" "auto kmer counting does not output KMC stats"
rm -f auto_kff.gaf

# Prepare multi-line FASTA to test on
rm -f auto_fasta.HG003.* auto_fasta.gam auto_fasta.dist
samtools fasta haplotype-sampling/HG003.fq.gz 2> /dev/null | fold -w 60 | gzip > HG003.fa.gz
vg giraffe --progress -Z full.gbz --haplotype-name full.hapl \
    --index-basename auto_fasta -N HG003 \
    -f HG003.fa.gz > auto_fasta.gam 2> /dev/null
is $? 0 "Giraffe counts kmers from FASTA reads automatically"
cmp auto_fasta.HG003.gbz auto_kff.HG003.gbz
is $? 0 "haplotype sampling from FASTA reads matches sampling from the same reads as FASTQ"

# Giraffe integration, fully automatic: both hapl and kff are built by the
# IndexRegistry. Triggered by --haplotype-sampling without either input file.
rm -f auto_all.HG003.* auto_all.gam auto_all.dist
vg giraffe --progress -Z full.gbz --haplotype-sampling \
    --index-basename auto_all -N HG003 \
    -f haplotype-sampling/HG003.fq.gz > auto_all.gam 2> /dev/null
is $? 0 "Giraffe does fully automatic haplotype sampling"
is "$(vg gbwt -H -Z auto_all.HG003.gbz)" 4 "fully automatic haplotype sampling produces 2 diploid + 2 reference haplotypes"

# Giraffe integration, non-diploid
rm -f auto_nondip.HG003.* auto_nondip.gam auto_nondip.dist
vg giraffe --progress -Z full.gbz --haplotype-sampling --no-diploid-sampling --num-haplotypes 3 \
    --index-basename auto_nondip -N HG003 \
    -f haplotype-sampling/HG003.fq.gz > auto_nondip.gam 2> /dev/null
is $? 0 "Giraffe does non-diploid haplotype sampling"
is "$(vg gbwt -H -Z auto_nondip.HG003.gbz)" 5 "non-diploid haplotype sampling sampling produces 3 requested + 2 reference haplotypes"

# Giraffe integration, single reference
rm -f auto_oneref.HG003.* auto_oneref.gam auto_oneref.dist
vg giraffe --progress -Z full.gbz --haplotype-sampling --set-reference GRCh38 \
    --index-basename auto_oneref -N HG003 \
    -f haplotype-sampling/HG003.fq.gz > auto_oneref.gam 2> /dev/null
is $? 0 "Giraffe does haplotype sampling when setting reference"
is "$(vg gbwt -H -Z auto_oneref.HG003.gbz)" 3 "setting reference produces 2 diploid + 1 reference haplotypes"

# Attempts to use mismatched files fail
vg haplotypes -i full.hapl -k haplotype-sampling/HG003.kff -g /dev/null diploid.gbz 2> log.txt
is $? 1 "sampling with mismatched GBZ and haplotype information fails"
is $(grep -c "error.*are not compatible" log.txt) 1 "an appropriate error message is printed"

# A top-level chain can contain a snarl that no walk crosses. The reference ends
# at node 6, and node 6 and the chain 20-21-22 both enter node 10 from the same
# side, so a walk into the snarl between 6 and 22 can only end at node 11.
{
    printf 'H\tVN:Z:1.1\tRS:Z:REF\n'
    printf 'S\t%s\t%s\n' 1 GCTAAAGACAATTACATAACATACACGTCA 2 GCACGAAACTTGTTGGCCCAGTGTGAATCG \
        3 CTTAAGGGTTAAGTAAGTGTGATGCATACG 4 CCTTTACTTGCTGTGTCCACCCCATCGGAC 5 TGGCATTTTTATTACACTCAGAAACAGAAC \
        6 TCGGGTAATTTTGACAGGTCACGCAGAGGC 10 GCGCCCTCCTGAAGTGCGTGGACACTCGCT 11 ATGAATCTCTGATTTACCCACTCTGCCAAA \
        20 CTCCAGCGCGGTCAGTTCCATCACCCTAAG 21 TAACCGAATAATGCGTTCGCTCTATTGACT 22 ACGACGCGCTCATTCCCTTGTCGGAGAGTT
    printf 'L\t%s\t+\t%s\t+\t0M\n' 1 2 1 3 2 4 3 4 4 5 5 6 6 10 10 11 22 10 20 21 21 22
    printf 'W\t%s\t%s\t%s\t0\t%s\t%s\n' REF 0 chr1 150 '>1>2>4>5>6' H1 1 c0 210 '>1>3>4>5>6>10>11' \
        H2 1 c1 210 '>1>2>4>5>6>10>11' S1 1 c3 150 '>20>21>22>10>11'
} > uncrossable.gfa
vg gbwt -G uncrossable.gfa --gbz-format -g uncrossable.gbz -r uncrossable.ri
vg index -j uncrossable.dist uncrossable.gbz
vg haplotypes --validate -H uncrossable.hapl uncrossable.gbz
is $? 0 "haplotype information for a chain with a snarl that no walk crosses"

# Cleanup
rm -r full.gbz full.ri full.dist full.hapl
rm -f indirect.gbz direct.gbz ignored.gbz no_ref.gbz ban_ref.gbz ban_panel.gbz
rm -f hicov.gbz hicov8.gbz hicov_pansn.gbz hicov_log.txt
rm -f halfcov.gbz halfcov6.gbz halfcov_pansn.gbz bothcov_log.txt
rm -f exclude.gbz exclude_pansn.gbz exclude_log.txt
rm -f wrap.gbz wrap_base.gbz wrap_pansn.gbz wrap_log.txt wrap_exclude_log.txt
rm -f diploid.gbz diploid2.gbz diploid3.gbz
rm -f diploid_ignore.gbz diploid_ont.gbz
rm -f subchain.hapl model_pair.gbz model_pair_t1.gbz preset_model.gbz no_model_pair.gbz no_similar.gbz no_bonus.gbz
rm -f no_limit.gbz bp_limit.gbz bp_escape.gbz bp_limit_no_ref.gbz model_pair_unique.gbz
rm -f hicov_subchain.gbz hicov_model_pair.gbz preset_log.txt escape_log.txt
rm -f tree.hapl tree.pieces no_giants.pieces tree_t4.gbz tree_t1.gbz no_tree.gbz other.hapl other.pieces again.pieces tree_log.txt
rm -f micb.gfa micb.gbz micb.ri micb.dist micb_t1.hapl micb_t4.hapl micb_log.txt micb_unique_t1.hapl micb_unique_t4.hapl
rm -f full_t1.hapl full_t4.hapl full_unique_t1.hapl full_unique_t4.hapl parallel_t1.gbz parallel_t4.gbz diploid_t1.gbz diploid_t4.gbz
rm -f micb_n.gfa micb_n.gbz micb_n.ri micb_n.dist micb_n.hapl
rm -f gref.pg gref.gfa gref.gbz gref.ri gref.dist gref.hapl gref.fa
rm -f gref_base.gbz gref_ref.gbz gref_ref.fa gref_long.gbz
rm -f gref_ref.ri gref_ref.dist gref_ref2.gbz gref_ref2.fa
rm -f generic.gfa generic.pg generic_gref.gfa generic.gbz generic.ri generic.dist generic_out.gbz
rm -f grch38.fq generic.hapl generic_base.gbz generic_base.ri generic_base.dist generic_base.hapl cand_*
rm -f full.HG003.* default.gam
rm -f sampled.003HG.* specified.gam
rm -f GRCh38.HG003.* HG003_GRCh38.gam
rm -f auto_hapl.HG003.* auto_hapl.gam auto_hapl.dist
rm -f auto_kff.HG003.* auto_kff.gam auto_kff.dist
rm -f auto_all.HG003.* auto_all.gam auto_all.dist
rm -f auto_fasta.HG003.* auto_fasta.gam auto_fasta.dist HG003.fa.gz
rm -f auto_nondip.HG003.* auto_nondip.gam auto_nondip.dist
rm -f auto_oneref.HG003.* auto_oneref.gam auto_oneref.dist
rm -f log.txt
rm -f uncrossable.gfa uncrossable.gbz uncrossable.ri uncrossable.dist uncrossable.hapl
