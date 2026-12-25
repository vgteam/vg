#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

# Never index a FORMAT sub-field by position; find it by name in column 9 first. Adding a
# FORMAT field shifts every later one, which broke four assertions here that were not
# testing field order at all -- one of them silently compared BL against a GQ threshold.

plan tests 264

# Toy example of hand-made pileup (and hand inspected truth) to make sure some
# obvious (and only obvious) SNPs are detected by vg call
vg view -J -v call/tiny.json > tiny.vg

# With an empty pileup and loci mode we should assert the primery path.
true > empty.gam
vg augment tiny.vg empty.gam -A empty_aug.gam > tiny_aug.vg
vg index tiny_aug.vg -x tiny_aug.xg
vg pack -x tiny_aug.xg -g empty_aug.gam -o tiny_aug.pack
vg call tiny_aug.xg -k tiny_aug.pack > tiny_aug.vcf

is $(grep -v '#' tiny_aug.vcf | wc -l | tr -d ' ') 0 "calling empty gam gives empty VCF"

rm -f tiny.vg tiny_aug.vg tiny_aug.xg empty_aug.gam tiny_aug.pack tiny_aug.vcf empty.gam

# No ref paths test
vg convert --gfa-in graphs/three_samples.gfa > only_haps.vg
vg sim --sample sample2 -n 20 -l 5 --align-out --random-seed 79 --xg-name only_haps.vg > sample2.gam
vg augment only_haps.vg sample2.gam -A sample2.aug.gam > only_haps.aug.vg
vg index only_haps.aug.vg -x only_haps.aug.xg
vg pack -x only_haps.aug.xg -g sample2.aug.gam -o sample2.aug.pack

vg call only_haps.aug.xg -k sample2.aug.pack 2> error.txt
is "$?" 1 "If no path is specified, there must be a reference path to fall back to"
grep "REFERENCE or GENERIC" error.txt
is "$?" 0 "Problem is explained in some detail"
grep "Changing-References" error.txt
is "$?" 0 "Hint towards solution provided"

vg call only_haps.aug.xg -k sample2.aug.pack -p "sample1#1#A#0" > sample2.vcf
is $(fgrep -v "#" sample2.vcf | wc -l | tr -d ' ') 2 "can call against a HAPLOTYPE sense -p path"

vg call only_haps.aug.xg -k sample2.aug.pack -P "sample1#1" > sample2.vcf
is $(fgrep -v "#" sample2.vcf | wc -l | tr -d ' ') 2 "can call against HAPLOTYPE sense -P paths"

vg call only_haps.aug.xg -k sample2.aug.pack -S "sample1" > sample2.vcf
is $(fgrep -v "#" sample2.vcf | wc -l | tr -d ' ') 2 "can call against HAPLOTYPE sense -S paths"

vg call only_haps.aug.xg -k sample2.aug.pack -S "missing" 2> error.txt
is "$?" 1 "-S sample must have usable paths"
grep "REFERENCE or HAPLOTYPE" error.txt
is "$?" 0 "Problem is explained in some detail"
grep "Changing-References" error.txt
is "$?" 0 "Hint towards solution provided"

rm -f only_haps.vg only_haps.xg only_haps.aug.vg only_haps.aug.xg error.txt sample2.gam sample2.vcf sample2.aug.gam sample2.aug.pack

vg construct -r inverting/miniFasta.fa -v inverting/miniFasta_VCFinversion.vcf.gz -S > miniFastaGraph.vg
vg index -x miniFastaGraph.xg -g miniFastaGraph.gcsa miniFastaGraph.vg
vg sim -x miniFastaGraph.xg -n 1000 -l 30 -a -s 1 > miniFasta.gam
vg map -G miniFasta.gam -g miniFastaGraph.gcsa -x miniFastaGraph.xg > miniFastaGraph.gam
vg augment  miniFastaGraph.vg miniFastaGraph.gam -A mappedminitest_aug.gam > mappedminitest_aug.vg
vg index mappedminitest_aug.vg -x mappedminitest_aug.xg
vg pack -x mappedminitest_aug.xg -g mappedminitest_aug.gam -o mappedminitest_aug.pack
vg call  mappedminitest_aug.xg -k mappedminitest_aug.pack > calledminitest.vcf

L_COUNT=$(cat calledminitest.vcf | grep "#" -v | wc -l | tr -d ' ')
is "${L_COUNT}" "1" "Called microinversion"

rm -f miniFastaGraph.vg miniFasta.gam miniFastaGraph.gam calledminitest.vcf  miniFastaGraph.xg miniFastaGraph.gcsa mappedminitest_aug.vg mappedminitest_aug.gam mappedminitest_aug.xg mappedminitest_aug.pack miniFastaGraph.gcsa.lcp

vg construct -r inverting/miniFasta.fa -v inverting/miniFasta_VCFinversion.vcf.gz -S > miniFastaGraph.vg
vg index -x miniFastaGraph.xg -g miniFastaGraph.gcsa miniFastaGraph.vg
vg sim -x miniFastaGraph.xg -n 1000 -l 30 -a -s 1 > miniFasta.gam
vg construct -r inverting/miniFasta.fa > miniFastaFlat.vg
vg sim -x  miniFastaFlat.vg -n 500 -l 30 -a -s 1 >> miniFasta.gam
vg map -G miniFasta.gam -g miniFastaGraph.gcsa -x miniFastaGraph.xg > miniFastaGraph.gam
vg augment  miniFastaGraph.vg miniFastaGraph.gam -A mappedminitest_aug.gam > mappedminitest_aug.vg
vg index mappedminitest_aug.vg -x mappedminitest_aug.xg
vg pack -x mappedminitest_aug.xg -g mappedminitest_aug.gam -o mappedminitest_aug.pack
vg call  mappedminitest_aug.xg -k mappedminitest_aug.pack -d 1 > calledminitest.vcf

L_COUNT=$(cat calledminitest.vcf | grep "#" -v | wc -l | tr -d ' ')
is "${L_COUNT}" "0" "Called no microinversion with haploid setting"

rm -f miniFastaGraph.vg miniFastaFlat.vg miniFasta.gam miniFastaGraph.gam calledminitest.vcf calledminitest1.vcf miniFastaGraph.xg miniFastaGraph.gcsa mappedminitest_aug.vg mappedminitest_aug.gam mappedminitest_aug.xg mappedminitest_aug.pack miniFastaGraph.gcsa.lcp

## SV Genotyping test
# augment the graph with the alt paths
vg augment -i call/HGSVC_chr22_17119590_17880307.vg call/HGSVC_chr22_17119590_17880307_alts.gam > HGSVC_alts.vg
# compute the xg-index with alts!
vg index HGSVC_alts.vg -x HGSVC_alts.xg -L
# get the support
vg pack -x HGSVC_alts.xg -g call/HGSVC_chr22_17119590_17880307.gam -o HGSVC_alts.pack
# genotype the VCF
vg call HGSVC_alts.xg -k HGSVC_alts.pack -v call/HGSVC_chr22_17200000_17800000.vcf.gz -s HG00514 > HGSVC.vcf
# extract the "true" calls
gzip -dc call/HGSVC_chr22_17200000_17800000.vcf.gz | grep -v '#' | awk '{print $10}' | awk -F ':' '{print $1}' > baseline_gts.txt
# extract the called genotypes
grep -v '#' HGSVC.vcf | sort -k1,1d -k2,2n | awk '{print $10}' | awk -F ':' '{print $1}' | sed 's/\//\|/g' > gts.txt
DIFF_COUNT=$(diff -U1000 <(nl baseline_gts.txt) <(nl gts.txt) | tail -n +4 | grep '^+' | wc -l | tr -d ' ')
LESS_EIGHT=$(if (( $DIFF_COUNT < 8 )); then echo 1; else echo 0; fi)
is "${LESS_EIGHT}" "1" "Fewer than 8 differences between called and true SV genotypes"

# genotype the VCF in haploid mode
vg call HGSVC_alts.xg -k HGSVC_alts.pack -v call/HGSVC_chr22_17200000_17800000.vcf.gz -s HG00514 -d 1 > HGSVC1.vcf
# extract the "true" calls
gzip -dc call/HGSVC_chr22_17200000_17800000.vcf.gz | grep -v '#' | awk '{print $10}' | awk -F ':' '{print $1}' | awk -F '|' '{print $1}'  > baseline_gts1.txt
# extract the called genotypes
grep -v '#' HGSVC1.vcf | sort -k1,1d -k2,2n | awk '{print $10}' | awk -F ':' '{print $1}' | sed 's/\//\|/g' > gts1.txt
DIFF_COUNT=$(diff -U1000 <(nl baseline_gts1.txt) <(nl gts1.txt) | tail -n +4 | grep '^+' | wc -l | tr -d ' ')
LESS_EIGHT=$(if (( $DIFF_COUNT <= 8 )); then echo 1; else echo 0; fi)
is "${LESS_EIGHT}" "1" "Fewer than 8 differences between called haploid and truncated true SV genotypes"

# call all the snarls with -a
vg call HGSVC_alts.xg -k HGSVC_alts.pack -s HG00514 -a > HGSVC2.vcf
REF_COUNT_V=$(grep "0/0" HGSVC.vcf | wc -l | tr -d ' ')
REF_COUNT_A=$(grep "0/0" HGSVC2.vcf | wc -l | tr -d ' ')
# this probably doesn't need to be exact (coincidence?), but it works now
is "${REF_COUNT_V}" "${REF_COUNT_A}" "Same number of reference calls with -a as with -v"

# Output snarl traversals into a GBWT then genotype that
vg call HGSVC_alts.xg -k HGSVC_alts.pack -s HG00514 -T | gzip > HGSVC_travs.gaf.gz
vg gbwt -o HGSVC_travs.gbwt -x HGSVC_alts.xg -A HGSVC_travs.gaf.gz
vg call HGSVC_alts.xg -k HGSVC_alts.pack  -g HGSVC_travs.gbwt -s HG00514 > HGSVC_travs.vcf
vg call HGSVC_alts.xg -k HGSVC_alts.pack -s HG00514 > HGSVC_direct.vcf
# extract the called genotypes
grep -v '#' HGSVC_travs.vcf | sort -k1,1d -k2,2n | awk '{print $10}' | awk -F ':' '{print $1}' | sed 's/1\/0/0\/1/g' | sed 's/\//\|/g' > gts-travs.txt
grep -v '#' HGSVC_direct.vcf | sort -k1,1d -k2,2n | awk '{print $10}' | awk -F ':' '{print $1}' | sed 's/1\/0/0\/1/g' | sed 's/\//\|/g' > gts-direct.txt
diff gts-travs.txt gts-direct.txt
is "$?" "0" "Calling from extracted traversals by way of GBWT produces same genotypes as calling directly"

grep -v '#' HGSVC_travs.vcf | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5}' > calls-travs.txt
grep -v '#' HGSVC_direct.vcf | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5}' > calls-direct.txt
DIFF_COUNT=$(diff -U1000 <(nl calls-travs.txt) <(nl calls-direct.txt) | tail -n +4 | grep '^+' | wc -l | tr -d ' ')
LESS_THREE=$(if (( $DIFF_COUNT < 3 )); then echo 1; else echo 0; fi)
# because call makes an attempt to call multiple snarls at once when outputting traversals (to make bigger traversals)
# there is some wobble here
is "${LESS_THREE}" "1" "Fewer than 3 differences between allales called via traversals or directly"

rm -f HGSVC_alts.vg HGSVC_alts.xg HGSVC_alts.pack HGSVC.vcf baseline_gts.txt gts.txt HGSVC1.vcf HGSVC2.vcf HGSVC_travs.gaf.gz HGSVC_travs.gbwt HGSVC_travs.vcf HGSVC_direct.vcf baseline_gts1.txt gts1.txt gts-travs.txt gts-direct.txt calls-travs.txt calls-direct.txt

## Read-level genotyping (--read-likelihood)
vg index call/HGSVC_chr22_17119590_17880307.vg -x HGSVC_rl.xg
vg pack -x HGSVC_rl.xg -g call/HGSVC_chr22_17119590_17880307.gam -o HGSVC_rl.pack
vg call HGSVC_rl.xg -k HGSVC_rl.pack --read-likelihood --gam call/HGSVC_chr22_17119590_17880307.gam -t 1 > HGSVC_rl.vcf 2>/dev/null
is "$?" "0" "vg call --read-likelihood runs"
# A ploidy BED that makes all of chr22 haploid.
vg call HGSVC_rl.xg -k HGSVC_rl.pack --read-likelihood --ploidy-bed call/haploid_chr22.bed --gam call/HGSVC_chr22_17119590_17880307.gam -t 1 2>/dev/null > rl_haploid.vcf
is $(grep -v "^#" rl_haploid.vcf | cut -f10 | cut -d: -f1 | grep -c "[/|]") "0" "--ploidy-bed makes every call in a haploid region haploid"
# Read-likelihood genotyping without reads is an error.
vg call HGSVC_rl.xg -k HGSVC_rl.pack --read-likelihood -t 1 > /dev/null 2> rl_err.txt
is "$?" "1" "--read-likelihood without --gam/--gaf is an error"
is $(grep -c "requires reads" rl_err.txt) "1" "the error explains that reads are required"
# The same reads from an indexed GAM give the same calls. With small windows, some windows of the
# reference hold no site, and their off-panel candidates are found only if they are fetched too.
vg gamsort -i HGSVC_rl.sorted.gam.gai call/HGSVC_chr22_17119590_17880307.gam > HGSVC_rl.sorted.gam 2>/dev/null
vg call HGSVC_rl.xg -k HGSVC_rl.pack --read-likelihood --gam HGSVC_rl.sorted.gam --gam-index HGSVC_rl.sorted.gam.gai \
    --read-window 512 -t 1 > HGSVC_rl_ix.vcf 2>/dev/null
is "$(/usr/bin/cmp HGSVC_rl.vcf HGSVC_rl_ix.vcf && echo same)" "same" \
   "an indexed GAM gives the calls the in-memory GAM gives"
rm -f HGSVC_rl.xg HGSVC_rl.pack HGSVC_rl.vcf rl_err.txt rl_haploid.vcf HGSVC_rl.sorted.gam HGSVC_rl.sorted.gam.gai HGSVC_rl_ix.vcf
vg construct -a -r small/x.fa -v small/x.vcf.gz > x.vg
vg index -x x.xg x.vg -L
vg sim -s 1 -n 1000 -l 150 -x x.xg -a > sim.gam
vg pack -x x.xg -g sim.gam -o x.xg.cx
vg pack -x x.vg -g sim.gam -o x.vg.cx
vg snarls x.xg > x.snarls
vg call x.xg -k x.xg.cx -r x.snarls -t 1 > x.xg.vcf
vg call x.vg -k x.vg.cx -r x.snarls -t 1 > x.vg.vcf
diff x.xg.vcf x.vg.vcf
is "$?" 0 "call output same on vg as xg"

# -N alone, on a graph that has no translation of its own, renames the nodes in the snarls' names.
vg convert -f x.vg | awk -F'\t' '$1 == "S" { print "T\tseg" $2 "\t" $2 }' > x.trans
vg call x.vg -k x.vg.cx -r x.snarls -t 1 -N x.trans > x.trans.vcf
is "$?" 0 "-N works without -O"
is "$(grep -v '^#' x.trans.vcf | cut -f3 | sed 's/seg//g')" "$(grep -v '^#' x.vg.vcf | cut -f3)" \
   "and names each record's snarl by the translated nodes"
rm -f x.trans x.trans.vcf

vg call x.xg -k x.xg.cx -r x.snarls -t 1 -v tiny/tiny.vcf.gz > x.xg.gt.vcf
vg call x.vg -k x.vg.cx -r x.snarls -t 1 -v tiny/tiny.vcf.gz > x.vg.gt.vcf

diff x.xg.gt.vcf x.vg.gt.vcf
is "$?" 0 "call output same on vg as xg"

rm -f x.vg x.xg sim.gam x.xg.cx x.vg.cx x.xg.vcf x.vg.vcf x.xg.gt.vcf x.vg.gt.vcf x.snarls

vg index -x c.xg -g c.gcsa msgas/c1.vg
# True alignment has 3 variants:
# TCCCTCCTCAAGGGCTTCTAACTACTCCACATCAAAGCTACCCAGGCCATTTTAAGTTTC
# TCCCTCCTCAAAGGCTTCTCACTACTCCA-ATCAAAGCTACCCAGGCCATTTTAAGTTTC
#            *       *
cat cyclic/cycle.fa | sed s/TCCCTCCTCAAGGGCTTCTAACTACTCCACATCAAAGCTACCCAGGCCATTTTAAGTTTC/TCCCTCCTCAAAGGCTTCTCACTACTCCAATCAAAGCTACCCAGGCCATTTTAAGTTTC/ >m.fa
vg construct -r m.fa >m.vg
vg index -x m.xg m.vg
vg sim -n 200 -s 23823 -l 50 -x m.xg -a >m.sim
vg map -x c.xg -g c.gcsa -G m.sim >m.gam
vg augment msgas/c1.vg m.gam -A m.aug.gam >c.aug.vg
vg index -x c.aug.xg c.aug.vg
vg pack -x c.aug.xg -g m.aug.gam -o m.aug.pack
vg call c.aug.xg -k m.aug.pack -p s1 >m.vcf
is $(cat m.vcf | grep -v "^#" | grep -v "0/0" | wc -l | tr -d ' ') 3 "vg call finds true homozygous variants in a cyclic graph"
rm -f c.xg c.gcsa c.gcsa.lcp m.fa m.vg m.xg m.sim m.gam m.aug.gam c.aug.vg c.aug.xg m.aug.pack m.vcf

# simple gbwt
vg autoindex -r small/x.fa -v small/x.vcf.gz -w giraffe -p x
rm -f x.min x.dist x.shortread.withzip.min x.shortread.zipcodes
mv x.giraffe.gbz x.gbz
vg gbwt -o x.gbwt -Z x.gbz
vg convert x.gbz -p > x.vg
# simulate 500 reads from each thread path
vg sim -x x.vg -P 1#0#x#0 -n 500 -a -s 23 > sim.gam
vg sim -x x.vg -P 1#1#x#0 -n 500 -a -s 23 >> sim.gam
# call some hets
vg pack -x x.vg -o x.pack -g sim.gam
vg call x.vg -k x.pack -a > call.vcf
vg call x.vg -k x.pack -g x.gbwt > callg.vcf
is "$(grep -v 0/0 callg.vcf | grep -v lowad | wc -l | tr -d ' ')" "$(grep -v 0/0 call.vcf | grep -v lowad | wc -l | tr -d ' ')" "vg call finds same variants when using gbwt to enumerate traversals"
# try with gbz
vg call x.gbz -k x.pack -z > callz.vcf
cat callg.vcf | grep -v lowad | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $6}' > callg.6
cat callz.vcf | grep -v lowad | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $6}' > callz.6
diff callg.6 callz.6
is $? 0 "call produces same output with gbwt and gbz"

# Read-likelihood genotyping from the haplotype panel needs no pack file.
vg call x.vg --read-likelihood --gam sim.gam -g x.gbwt > callrl_nopack.vcf 2>/dev/null
is "$?" "0" "--read-likelihood works with -g and no pack file"
vg call x.gbz --read-likelihood --gam sim.gam -z > callrl_nopack_z.vcf 2>/dev/null
# Panel enumeration is the default on a GBZ with haplotypes, and is the same as -z.
vg call x.gbz --read-likelihood --gam sim.gam > rl_autoz_full.vcf 2>/dev/null
is "$?" "0" "--read-likelihood defaults to panel enumeration, so it needs neither -z nor a pack"
grep -v "^#" rl_autoz_full.vcf > rl_autoz.vcf
grep -v "^#" callrl_nopack_z.vcf > rl_explicit_z.vcf
is $(diff rl_explicit_z.vcf rl_autoz.vcf | wc -l | tr -d ' ') "0" \
   "the default enumeration mode is identical to an explicit -z"
# With neither reads nor a pack there is nothing to call from, and the error names both.
vg call x.gbz > /dev/null 2> noinput_err.txt
is "$?" "1" "vg call with neither reads nor a pack is an error"
is "$(grep -c -- '--gaf-reads, --gam or --gaf-base) for the read-likelihood path, or a pack (-k)' noinput_err.txt)" "1" \
   "the error names reads and a pack"
# Reads choose the read-likelihood path, so --read-likelihood is not needed.
vg call x.gbz --gam sim.gam > rl_noflag_full.vcf 2>/dev/null
is "$(diff <(grep -v "^##" rl_noflag_full.vcf) <(grep -v "^##" rl_autoz_full.vcf) | wc -l | tr -d ' ')" "0" \
   "reads alone choose the read-likelihood path, with the output of --read-likelihood"
# The thread count does not change the output.
vg call x.gbz --read-likelihood --gam sim.gam -z -t 1 2>/dev/null | grep -v "^#" > rl_t1.vcf
vg call x.gbz --read-likelihood --gam sim.gam -z -t 4 2>/dev/null | grep -v "^#" > rl_t4.vcf
is $(diff rl_t1.vcf rl_t4.vcf | wc -l | tr -d ' ') "0" "--read-likelihood output does not depend on thread count"
# Reads fetched through the tabix index of a sorted GAF give the calls of the same GAF in memory.
# A difference means that a fetch loses, repeats or misreads a read.
vg convert -G sim.gam x.gbz 2>/dev/null | grep -v "^@" > sim.unsorted.gaf
vg gamsort -G sim.unsorted.gaf 2>/dev/null | bgzip > sim.gaf.gz
tabix -p gaf sim.gaf.gz
vg call x.gbz --read-likelihood --gaf-reads sim.gaf.gz -t 1 > rl_gaf_memory.vcf 2>/dev/null
vg call x.gbz --read-likelihood --gaf-reads sim.gaf.gz --gaf-index sim.gaf.gz.tbi -t 1 --progress \
    > rl_gaf_index.vcf 2> rl_gaf_index.err
is "$(cmp -s rl_gaf_memory.vcf rl_gaf_index.vcf && grep -vc "^#" rl_gaf_index.vcf | awk '$1 > 0 {print "same"}')" "same" \
   "--gaf-index gives the calls of the same GAF read into memory"
is "$(tr -s ' \n' ' ' < rl_gaf_index.err | grep -c "Indexed GAF: .* index lookups")" "1" "and fetched the reads through the index"
# Narrow windows make sites span windows, whose reads are merged by their place in the file.
vg call x.gbz --read-likelihood --gaf-reads sim.gaf.gz --gaf-index sim.gaf.gz.tbi --read-window 8 -t 4 \
    > rl_gaf_narrow.vcf 2>/dev/null
is "$(cmp -s rl_gaf_memory.vcf rl_gaf_narrow.vcf && echo same)" "same" \
   "whatever the read window and the thread count"
rm -f sim.unsorted.gaf sim.gaf.gz sim.gaf.gz.tbi rl_gaf_memory.vcf rl_gaf_index.vcf rl_gaf_index.err rl_gaf_narrow.vcf
# The linkage layer is on by default, and changes calls.
vg call x.gbz --read-likelihood --gam sim.gam -z --linkage-weight 0 2>/dev/null | grep -v "^#" > rl_link_off.vcf
grep -v "^#" callrl_nopack_z.vcf > rl_link_default.vcf
diff -q rl_link_default.vcf rl_link_off.vcf > /dev/null
is "$?" "1" "the default --linkage-weight changes calls that --linkage-weight 0 leaves alone"
# Keeping every haplotype is the default where the panel is narrower than --linkage-haps.
vg call x.gbz --read-likelihood --gam sim.gam -z --linkage-haps 0 2>/dev/null | grep -v "^#" > rl_keep_all.vcf
is "$(/usr/bin/cmp rl_link_default.vcf rl_keep_all.vcf && echo same)" "same" \
   "--linkage-haps 0 keeps the whole panel, as the default does on a narrow one"
# The panel has 3 haplotypes, so keeping 1 per site prunes the pair model and changes calls.
vg call x.gbz --read-likelihood --gam sim.gam -z --linkage-haps 1 2>/dev/null | grep -v "^#" > rl_keep_1.vcf
is "$(test -s rl_keep_1.vcf && echo nonempty)" "nonempty" "--linkage-haps 1 calls variants"
is "$(/usr/bin/cmp -s rl_keep_all.vcf rl_keep_1.vcf || echo differ)" "differ" \
   "--linkage-haps 1 prunes the pair model on a 3-haplotype panel"
vg call x.gbz --read-likelihood --gam sim.gam -z --linkage-haps -1 > /dev/null 2> rl_keep_negative.err
is $(grep -c -- "--linkage-haps takes a count >= 0" rl_keep_negative.err) "1" "a negative --linkage-haps is refused"
vg call x.vg -k x.pack --linkage-haps 2 > /dev/null 2> rl_keep_refused.err
is $(grep -c -- "--linkage-haps only applies to the read-likelihood genotyper" rl_keep_refused.err) "1" \
   "--linkage-haps without --read-likelihood is refused"
# --preset illumina calls variants, and its output is that of the options the help lists for it.
# Two empty outputs would also compare equal, so the preset's output must be non-empty.
vg call x.gbz --read-likelihood --gam sim.gam -z --preset illumina 2>/dev/null | grep -v "^#" > rl_illumina.vcf
vg call x.gbz --read-likelihood --gam sim.gam -z --read-phasing --regenotype --linkage-prior 2 --sv-prior 4 2>/dev/null | grep -v "^#" > rl_illumina_explicit.vcf
is "$(test -s rl_illumina.vcf && echo nonempty)" "nonempty" "--preset illumina calls variants"
is $(diff rl_illumina.vcf rl_illumina_explicit.vcf | wc -l | tr -d ' ') "0" "--preset illumina is --read-phasing --regenotype --linkage-prior 2 --sv-prior 4"
is $(vg call --help 2>&1 | grep -A1 "illumina: --read-phasing --regenotype$" | grep -c -- "--linkage-prior 2 --sv-prior 4$") "1" "the help lists the illumina preset's settings"
vg call x.gbz --read-likelihood --gam sim.gam 2>/dev/null > rl_default.vcf
is $(grep -c "FORMAT=<ID=PS" rl_default.vcf) "1" "phasing is on by default"
is $(grep -v "^#" rl_default.vcf | cut -f10 | cut -d: -f1 | grep -c "/") "0" \
   "and the default genotypes are phased"
# The snarls can come from a distance index made from the same graph, with the ends of the
# reference paths weighted as call weights them. Two empty outputs would also compare equal.
vg index -j x.call.dist -P x x.gbz 2>/dev/null
vg call x.gbz --read-likelihood --gam sim.gam --dist-name x.call.dist 2>/dev/null > rl_dist.vcf
is "$(cmp -s <(grep -v "^##" rl_default.vcf) <(grep -v "^##" rl_dist.vcf) && grep -vc "^#" rl_dist.vcf | awk '$1 > 0 {print "same"}')" "same" \
   "--dist-name gives the records of the snarls call finds itself"
vg snarls x.gbz > x.call.snarls 2>/dev/null
vg call x.gbz --read-likelihood --gam sim.gam --dist-name x.call.dist -r x.call.snarls > /dev/null 2> rl_dist_bad.err
is "$?" "1" "--dist-name with --snarls is an error"
is "$(grep -c -- '--dist-name cannot be used with -r, -k, -v or --legacy' rl_dist_bad.err)" "1" \
   "and the error names what --dist-name cannot be used with"
vg call x.gbz -k x.pack --dist-name x.call.dist > /dev/null 2> rl_dist_pack.err
is "$?" "1" "--dist-name on the pack-based path is an error"
# A distance index of another graph, here one with other node IDs, is refused.
vg ids -i 100000 x.vg > x.shifted.vg
vg index -j x.shifted.dist x.shifted.vg 2>/dev/null
vg call x.gbz --read-likelihood --gam sim.gam --dist-name x.shifted.dist > /dev/null 2> rl_dist_other.err
is "$?" "1" "--dist-name with the distance index of another graph is an error"
is "$(grep -c "was made from another graph: of its 215 nodes, 215 are not in the graph" rl_dist_other.err)" "1" \
   "and the error says the index is of another graph"
# So is the index of a graph with one node less, the last of the reference path, which the index
# has no record for, and that of a graph with one node more.
vg view x.vg | awk -F'\t' '($1 == "S" && $2 != "215") || ($1 == "L" && $2 != "215" && $4 != "215")' > x.smaller.gfa
vg index -j x.smaller.dist x.smaller.gfa 2>/dev/null
vg call x.gbz --read-likelihood --gam sim.gam --dist-name x.smaller.dist > /dev/null 2> rl_dist_smaller.err
is "$?" "1" "--dist-name with the distance index of a smaller graph is an error"
is "$(grep -c "of its 214 nodes, 0 are not in the graph, which has 215 nodes" rl_dist_smaller.err)" "1" \
   "and the error counts the index's nodes and the graph's"
(vg view x.vg | awk -F'\t' '$1 == "S" || $1 == "L"'; printf 'S\t216\tACGT\nL\t215\t+\t216\t+\t0M\n') > x.larger.gfa
vg index -j x.larger.dist x.larger.gfa 2>/dev/null
vg call x.gbz --read-likelihood --gam sim.gam --dist-name x.larger.dist > /dev/null 2> rl_dist_larger.err
is "$?" "1" "--dist-name with the distance index of a larger graph is an error"
is "$(grep -c "of its 216 nodes, 1 is not in the graph, which has 215 nodes" rl_dist_larger.err)" "1" \
   "and the error counts the index's nodes that are not in the graph"
# The index of a graph with two components and a looping chain of several components is accepted:
# each of its nodes is counted once.
vg gbwt -G graphs/components_paths_walks.gfa --gbz-format -g rl_dist_cpw.gbz 2>/dev/null
vg index -j rl_dist_cpw.dist rl_dist_cpw.gbz 2>/dev/null
touch rl_dist_cpw.gam
vg call rl_dist_cpw.gbz --read-likelihood --gam rl_dist_cpw.gam --dist-name rl_dist_cpw.dist > /dev/null 2> rl_dist_cpw.err
is "$?" "0" "--dist-name accepts the index of a graph with a looping chain and two components"
is "$(grep -c "was made from another graph" rl_dist_cpw.err)" "0" "and does not take it for that of another graph"
rm -f x.call.dist x.call.snarls rl_dist.vcf rl_dist_bad.err rl_dist_pack.err x.shifted.vg x.shifted.dist \
      rl_dist_other.err x.smaller.gfa x.smaller.dist rl_dist_smaller.err x.larger.gfa x.larger.dist \
      rl_dist_larger.err rl_dist_cpw.gbz rl_dist_cpw.dist rl_dist_cpw.gam rl_dist_cpw.err
# A stretch the GBWT tag reference_only lists has no panel haplotype but the reference: it gets a
# block record with a missing genotype, and the records in it get FILTER nopanel.
vg gbwt -Z x.gbz --set-tag reference_only=x:100-300 --gbz-format -g rl_nopanel.gbz 2>/dev/null
is "$(vg gbwt -Z rl_nopanel.gbz --tags 2>/dev/null | grep -c '^reference_only	x:100-300$')" "1" \
   "the reference_only tag is in the GBZ's GBWT"
vg call rl_nopanel.gbz --read-likelihood --gam sim.gam 2>/dev/null > rl_nopanel.vcf
is "$(grep -v '^#' rl_nopanel.vcf | grep -c '<\*>')" "1" "a tagged stretch gets one block record"
is "$(grep -v '^#' rl_nopanel.vcf | awk -F'\t' '$5 == "<*>" {print $1, $2, $3, $4, $6, $7, $8, $9, $10}')" \
   "x 101 . T . nopanel END=300 GT ./." \
   "the block record starts at the stretch's first base, ends at its last, and has no genotype"
# A record is in the stretch where its reference span, POS to POS + length of REF - 1, overlaps it.
in_stretch='$2 + length($4) - 1 >= 101 && $2 <= 300'
is "$(grep -v '^#' rl_nopanel.vcf | awk -F'\t' "\$5 != \"<*>\" && $in_stretch" | wc -l | awk '{print ($1 > 0)}')" "1" \
   "the stretch holds records"
is "$(grep -v '^#' rl_nopanel.vcf | awk -F'\t' "\$5 != \"<*>\" && $in_stretch && \$7 != \"nopanel\"" | wc -l | tr -d ' ')" "0" \
   "every record in the stretch has FILTER nopanel"
is "$(grep -v '^#' rl_default.vcf | awk -F'\t' "$in_stretch" | wc -l | awk '{print ($1 > 0)}')" "1" \
   "the stretch holds records without the tag"
is "$(grep -v '^#' rl_nopanel.vcf | awk -F'\t' "\$5 != \"<*>\" && $in_stretch" | wc -l | tr -d ' ')" \
   "$(grep -v '^#' rl_default.vcf | awk -F'\t' "$in_stretch" | wc -l | tr -d ' ')" \
   "and there are as many as without the tag"
is "$(diff <(grep -v '^#' rl_default.vcf | awk -F'\t' "!($in_stretch)") \
           <(grep -v '^#' rl_nopanel.vcf | awk -F'\t' "!($in_stretch)") | wc -l | tr -d ' ')" "0" \
   "records outside the stretch are unchanged"
# A stretch that starts at the second base of a record's REF marks that record too.
span_record="$(grep -v '^#' rl_default.vcf | awk -F'\t' 'length($4) > 1 {print $2, $4; exit}')"
is "$(echo "$span_record" | wc -w | tr -d ' ')" "2" "the fixture has a record with a REF of more than one base"
span_pos="${span_record%% *}"
span_ref="${span_record##* }"
vg gbwt -Z x.gbz --set-tag reference_only=x:${span_pos}-$((span_pos + 1)) --gbz-format -g rl_nopanel_span.gbz 2>/dev/null
vg call rl_nopanel_span.gbz --read-likelihood --gam sim.gam 2>/dev/null > rl_nopanel_span.vcf
is "$(grep -v '^#' rl_nopanel_span.vcf | awk -F'\t' -v pos="$span_pos" -v ref="$span_ref" '$2 == pos && $4 == ref {print $7}')" \
   "nopanel" "a record that starts before a stretch and runs into it has FILTER nopanel"
# A stretch is split into one block record per run of constant ploidy, and a run of ploidy 0 gets
# none.
printf 'x\t150\t200\t1\nx\t250\t300\t0\n' > rl_nopanel_ploidy.bed
vg call rl_nopanel.gbz --read-likelihood --gam sim.gam --ploidy-bed rl_nopanel_ploidy.bed 2>/dev/null > rl_nopanel_ploidy.vcf
is "$(grep -v '^#' rl_nopanel_ploidy.vcf | awk -F'\t' '$5 == "<*>" {printf "%s %s %s;", $2, $8, $10}')" \
   "101 END=150 ./.;151 END=200 .;201 END=250 ./.;" \
   "a stretch gets one block record per run of constant ploidy, none at ploidy 0"
is "$(grep -c '^##FILTER=<ID=nopanel\|^##INFO=<ID=END,\|^##ALT=<ID=\*,' rl_nopanel.vcf)" "3" \
   "the tag adds the FILTER, END and ALT header lines"
is "$(grep -c 'nopanel\|^##ALT\|ID=END' rl_default.vcf)" "0" "without the tag there are no marks"
# The table of marks holds the tagged stretch, and writing it changes nothing in the VCF.
vg call rl_nopanel.gbz --read-likelihood --gam sim.gam --marks-out rl_nopanel.marks 2>/dev/null > rl_nopanel_marks.vcf
is "$(cat rl_nopanel.marks)" "$(printf '#path\tstart\tend\tkind\tdetail\nx\t100\t300\tnopanel\t.')" \
   "--marks-out writes the tagged stretch as a nopanel mark, 0-based"
is "$(cmp rl_nopanel.vcf rl_nopanel_marks.vcf && echo same)" "same" "--marks-out does not change the VCF"
# The marks are written once the call ends, so a path that cannot be written stops the run first.
vg call rl_nopanel.gbz --read-likelihood --gam sim.gam --marks-out no_such_dir/x.marks > /dev/null 2> rl_marks_bad.err
is "$?" "1" "an unwritable --marks-out path stops the run"
is "$(grep -c 'cannot write --marks-out to no_such_dir/x.marks' rl_marks_bad.err)" "1" \
   "and says which path cannot be written"
vg gbwt -Z x.gbz --set-tag reference_only=x:300-100 --gbz-format -g rl_nopanel_bad.gbz 2>/dev/null
vg call rl_nopanel_bad.gbz --read-likelihood --gam sim.gam > /dev/null 2> rl_nopanel_bad.err
is "$?" "1" "a malformed reference_only tag stops the run"
is "$(grep -c 'reference_only.*malformed.*x:300-100' rl_nopanel_bad.err)" "1" \
   "and the error names the tag and the entry"
# The mosaic, expanded into one path per thread, walks only edges of the graph.
vg call x.gbz --read-likelihood --gam sim.gam --mosaic-out rl_mosaic.tsv 2>/dev/null >/dev/null
is "$?" "0" "--mosaic-out produces output"
vg paths -x x.gbz -A > rl_paths.gaf 2>/dev/null
vg view -g x.gbz > rl_graph.gfa 2>/dev/null
is $(python3 -B ../artifacts/scripts/mosaic_to_path.py --mosaic rl_mosaic.tsv --gaf rl_paths.gaf --gfa rl_graph.gfa --quiet >rl_expand.txt 2>&1; echo $?) "0" \
   "every thread in the mosaic expands to an exact path in the graph"
# A panel with variants only in x:400-800: the called paths still run from the reference path's
# first node to its last.
gzip -dc small/x.vcf.gz | awk -F'\t' '/^#/ || ($2 >= 400 && $2 <= 800)' | bgzip > rl_mid.vcf.gz
tabix -p vcf rl_mid.vcf.gz
vg autoindex -r small/x.fa -v rl_mid.vcf.gz -w giraffe -p rl_mid 2>/dev/null
vg convert rl_mid.giraffe.gbz -p > rl_mid.vg
vg sim -x rl_mid.vg -P 1#0#x#0 -n 200 -a -s 23 > rl_mid.gam
vg sim -x rl_mid.vg -P 1#1#x#0 -n 200 -a -s 23 >> rl_mid.gam
vg call rl_mid.giraffe.gbz --read-likelihood --gam rl_mid.gam --phased -t 1 --graph-out rl_mid.gfa \
    --graph-out-uncompressed --check-output > /dev/null 2> rl_mid.err
ref_ends="$(vg paths -x rl_mid.giraffe.gbz -A -Q x 2>/dev/null | grep -v "^@" | cut -f6 | sed -E 's/^[<>]([0-9]+).*[<>]([0-9]+)$/\1 \2/' | head -1)"
is "$(awk -F'\t' '$1 == "W" && $2 == "SAMPLE.vgcall" {w = $7; f = w; sub(/^[<>]/, "", f); sub(/[<>].*/, "", f);
                                                       n = split(w, s, /[<>]/); print f, s[n]}' rl_mid.gfa | sort -u)" \
   "$ref_ends" "the called paths run to both ends of the reference path"
is "$(grep -c 'graph-out check: .* 0 FAILED' rl_mid.err)" "1" "and the output check passes"
# --fasta-out writes the bases of each called path under the path's name, as vg paths -F spells
# them from the output graph, and needs no --graph-out.
vg call rl_mid.giraffe.gbz --read-likelihood --gam rl_mid.gam --phased -t 1 --fasta-out rl_mid.fa \
    > /dev/null 2> rl_mid.fa.err
vg gbwt -G rl_mid.gfa --max-node 0 --gbz-format -g rl_mid.out.gbz 2>/dev/null
vg paths -x rl_mid.out.gbz -F -S SAMPLE.vgcall > rl_mid.paths.fa 2>/dev/null
fasta_records() {
    awk '/^>/ {if (name != "") print name "\t" bases; name = $0; bases = ""; next} {bases = bases $0}
         END {if (name != "") print name "\t" bases}' "$1" | LC_ALL=C sort
}
is "$(grep -c '^>' rl_mid.fa | awk '{print ($1 > 0)}') $(fasta_records rl_mid.fa | md5sum)" \
   "1 $(fasta_records rl_mid.paths.fa | md5sum)" \
   "--fasta-out alone writes the called paths as vg paths -F spells them from the output graph"
vg call rl_mid.giraffe.gbz --read-likelihood --gam rl_mid.gam --phased -t 1 --graph-out rl_mid.2.gfa \
    --graph-out-uncompressed --check-output --fasta-out rl_mid.2.fa.gz > /dev/null 2> rl_mid.2.err
is "$(gzip -dc rl_mid.2.fa.gz | md5sum) $(md5sum < rl_mid.2.gfa)" "$(md5sum < rl_mid.fa) $(md5sum < rl_mid.gfa)" \
   "and with --graph-out it is the same FASTA, compressed for a .gz name, beside the same graph"
# The same graph with its reference path named as a haplotype, CHM13#0#x, whose records are on
# contig x: the called paths still run to both ends of it.
vg convert -f rl_mid.giraffe.gbz | awk -F'\t' -v OFS='\t' '$1 == "S" {len[$2] = length($3)}
    $1 == "H" && $2 == "VN:Z:1.1" {$3 = "RS:Z:CHM13"}
    $1 == "P" && $2 == "x" {n = split($3, s, ","); w = ""; b = 0
        for (i = 1; i <= n; i++) {id = substr(s[i], 1, length(s[i]) - 1)
            w = w (s[i] ~ /\+$/ ? ">" : "<") id; b += len[id]}
        $0 = "W\tCHM13\t0\tx\t0\t" b "\t" w}
    {print}' > rl_ren.gfa
vg gbwt -G rl_ren.gfa --gbz-format -g rl_ren.gbz 2>/dev/null
vg call rl_ren.gbz -p 'CHM13#0#x' --read-likelihood --gam rl_mid.gam --phased -t 1 \
    --graph-out rl_ren.out.gfa --graph-out-uncompressed > /dev/null 2> rl_ren.err
is "$(awk -F'\t' '$1 == "W" && $2 == "SAMPLE.vgcall" {w = $7; f = w; sub(/^[<>]/, "", f); sub(/[<>].*/, "", f);
                                                       n = split(w, s, /[<>]/); print f, s[n]}' rl_ren.out.gfa | sort -u)" \
   "$ref_ends" "the called paths run to both ends of a reference path not named as its contig"
is "$(grep -c 'not run to the end of the reference path' rl_ren.err)" "0" "and no path end is reported left short"
vg call x.gbz --read-likelihood --gam sim.gam --anchors-out rl_anchors.tsv -t 1 \
    > rl_anchors.vcf 2> rl_anchors.err
is "$?" "0" "--anchors-out produces output"
# Fill anchors pin points spaced evenly inside runs of nodes with no branch. They are on by default
# with --anchors-out, at a spacing longer than any run in this graph, so the default places no point
# here and --anchors-fill 20 is used to make some.
vg call x.gbz --read-likelihood --gam sim.gam --anchors-out rl_fill0.tsv --anchors-fill 0 -t 1 \
    > rl_fill0.vcf 2>/dev/null
is "$(/usr/bin/cmp rl_anchors.vcf rl_fill0.vcf && echo same)" "same" \
   "the default spacing, which places no fill point in this graph, leaves the VCF as --anchors-fill 0 writes it"
is $(awk -F'\t' '$1 == "A" && $3 ~ /^fill/' rl_fill0.tsv | wc -l | tr -d ' ') "0" \
   "--anchors-fill 0 writes no fill anchors"
is "$(grep '^#filters' rl_fill0.tsv | awk '{print $NF}') $(grep '^#filters' rl_anchors.tsv | awk '{print $NF}')" \
   "fill=0 fill=1000" "the anchor file records the fill spacing, 0 for none and 1000 by default"
vg call x.gbz --read-likelihood --gam sim.gam --anchors-out rl_fill20.tsv --anchors-fill 20 -t 1 \
    > rl_fill20.vcf 2>/dev/null
is "$(/usr/bin/cmp rl_fill0.vcf rl_fill20.vcf && echo same)" "same" \
   "fill anchors 20 bp apart leave the VCF unchanged"
is $(awk -F'\t' '$1 == "A" && $3 ~ /^fill/' rl_fill20.tsv | wc -l | awk '{print ($1 > 0)}') "1" \
   "--anchors-fill 20 writes fill anchors"
# A read point is the read and the number of read bases before the point: offset + 1 on strand 0,
# and offset on strand 1.
is $(awk -F'\t' '$1 == "R" {print $2 "\t" ($3 == 0 ? $4 + 1 : $4)}' rl_fill20.tsv | sort | uniq -d \
     | wc -l | tr -d ' ') "0" "no read point is in two anchors"
is $(awk -F'\t' '$1 == "A" && !(NF == 10 && $10 ~ /^(het|hom|hom-split|haploid|fill-shared|fill-strand|fill-off-call)$/)' \
     rl_fill20.tsv | wc -l | tr -d ' ') "0" "every anchor row ends with its kind"
vg call x.gbz --read-likelihood --gam sim.gam --anchors-out rl_fill20_t4.tsv --anchors-fill 20 -t 4 \
    > /dev/null 2>&1
is "$(/usr/bin/cmp rl_fill20.tsv rl_fill20_t4.tsv && echo same)" "same" \
   "the anchor file with fill anchors does not depend on the thread count"
vg call x.gbz --read-likelihood --gam sim.gam --anchors-fill 20 -t 1 > /dev/null 2> rl_fill_alone.err
is $(grep -c -- "--anchors-fill only applies to the anchor file" rl_fill_alone.err) "1" \
   "--anchors-fill without --anchors-out is refused"
# --base-coverage lowers the off-panel call bar as well as setting allele assembly's genome size,
# so it is taken without assembly; at a coverage high enough that the bar keeps its floors the calls
# are those of a run without it.
vg call x.gbz --read-likelihood --gam sim.gam --base-coverage 100 -t 1 > rl_bc100.vcf 2>/dev/null
is "$?" "0" "--base-coverage is taken without allele assembly"
vg call x.gbz --read-likelihood --gam sim.gam -t 1 > rl_bc_none.vcf 2>/dev/null
is "$(grep -vq '^#' rl_bc_none.vcf && /usr/bin/cmp <(grep -v '^##' rl_bc_none.vcf) <(grep -v '^##' rl_bc100.vcf) && echo same)" \
   "same" "a --base-coverage that leaves the off-panel bar at its floors leaves the calls unchanged"
vg call x.gbz --read-likelihood --gam sim.gam --no-off-panel --base-coverage 20 -t 1 > /dev/null 2> rl_bc_alone.err
is $(grep -c -- "--base-coverage sets the off-panel call bar" rl_bc_alone.err) "1" \
   "--base-coverage with off-panel calling and allele assembly both off is refused"
# The same reads, fetched from an indexed GAM a window of 8 node IDs at a time, so that the fill
# points lie in several windows.
vg gamsort -i rl_sorted.gam.gai sim.gam > rl_sorted.gam 2>/dev/null
for arm in 0_1 20_1 20_4; do
    vg call x.gbz --read-likelihood --gam rl_sorted.gam --gam-index rl_sorted.gam.gai \
        --read-window 8 --anchors-out rl_ix_${arm}.tsv \
        --anchors-fill ${arm%_*} -t ${arm#*_} > rl_ix_${arm}.vcf 2> rl_ix_${arm}.err
done
is "$(/usr/bin/cmp rl_ix_0_1.vcf rl_ix_20_1.vcf \
        && /usr/bin/cmp <(grep "off-panel:" rl_ix_0_1.err) <(grep "off-panel:" rl_ix_20_1.err) && echo same)" \
   "same" "fill anchors from an indexed GAM leave the VCF and the off-panel counts unchanged"
is $(awk -F'\t' '$1 == "A" && $3 ~ /^fill/' rl_ix_20_1.tsv | wc -l | awk '{print ($1 > 0)}') "1" \
   "fill anchors are found from an indexed GAM"
is $(grep -c "fill anchors: reads placed from [1-9][0-9]* windows" rl_ix_20_1.err) "1" \
   "fill anchors place reads from the windows the sites fetch"
is "$(/usr/bin/cmp rl_ix_20_1.tsv rl_ix_20_4.tsv && echo same)" "same" \
   "the anchor file from an indexed GAM does not depend on the thread count"

# Nested calling: a parent snarl with a deletion edge over a chain of two SNP snarls.
vg gbwt -G nesting/deletion_over_snp_chain.gfa --gbz-format -g nest.gbz --set-reference GRCh 2>/dev/null
vg sim -x nest.gbz -n 300 -l 40 -a -s 17 --path "p1#0#chr1#0" > nest.gam 2>/dev/null
vg sim -x nest.gbz -n 300 -l 40 -a -s 23 --path "p1#1#chr1#0" >> nest.gam 2>/dev/null
vg call nest.gbz --read-likelihood --gam nest.gam -t 1 -s samp --no-nested 2>/dev/null > nest_default.vcf
vg call nest.gbz --read-likelihood --gam nest.gam -t 1 -s samp 2>/dev/null > nest_nested.vcf
is $(grep -vc "^#" nest_nested.vcf) "2" \
   "the default emits one record per nested SNP instead"
is $(grep -v "^#" nest_nested.vcf | awk 'length($4) == 1 && length($5) == 1' | wc -l | tr -d ' ') "2" \
   "and emits them as single-base records, not as one compensating substitution"
# Reads from one haplotype that deletes the chain and one that crosses it: the parent is het,
# and the nested site is haploid on the strand that crosses the chain.
vg sim -x nest.gbz -n 300 -l 40 -a -s 31 --path "p2#0#chr1#0" > nest_hap.gam 2>/dev/null
vg sim -x nest.gbz -n 300 -l 40 -a -s 37 --path "p2#1#chr1#0" >> nest_hap.gam 2>/dev/null
vg call nest.gbz --read-likelihood --gam nest_hap.gam -t 1 -s samp --nested --phased 2>nest_hap_err.txt > nest_hap.vcf
is $(grep -v "^#" nest_hap.vcf | awk '$2 == 30' | cut -f10 | cut -d: -f1) "1|2" \
   "the deletion that spans the nested chain is on strand 0, and strand 1 is * for its SNP there"
is $(grep -v "^#" nest_hap.vcf | awk '$2 == 51' | cut -f10 | cut -d: -f1) "2|1" \
   "the nested SNP is on strand 1 only, and strand 0 is * since it deletes the chain"
# The nested check applies the written lines to each strand: the parent's deletion and the nested
# SNP spell both strands of the one top-level site.
vg call nest.gbz --check-output --read-likelihood --gam nest_hap.gam -t 1 -s samp --nested --phased \
    2> nest_check_err.txt > /dev/null
is "$(grep -o "nested check: 2 lines, 0 FAILED" nest_check_err.txt)" \
   "nested check: 2 lines, 0 FAILED" "the nested check finds that the lines spell each strand"
# Fill anchors 10 bp apart, each printed as its ID, slot and kind. fill1 is outside the parent, where
# both strands pass. fill2, fill5 and fill9 are on the chain, where only strand 1 passes.
vg call nest.gbz --read-likelihood --gam nest_hap.gam -t 1 -s samp --nested --phased \
    --anchors-out nest_hap_anchors.tsv --anchors-fill 10 > /dev/null 2>&1
is "$(awk -F'\t' '$1 == "A" && $3 ~ /^fill[1259][.]10$/ {printf "%s %s %s,", $3, $4, $10}' nest_hap_anchors.tsv)" \
   "fill1.10 0 fill-shared,fill2.10 1 fill-strand,fill5.10 1 fill-strand,fill9.10 1 fill-strand," \
   "a fill anchor both strands pass is fill-shared in slot 0, and one only strand 1 passes is fill-strand in slot 1"

# By default a site's genotype is chosen among groups of its walks, where walks that differ only
# inside child chains are one group. With --no-group-candidates each walk is a candidate by itself.
# The sample has the insertion >2>10..13>5 on both strands. The strands differ inside the insertion,
# at node 11 or 12, and one strand has the SNP at node 7 or 8. The correct call is the insertion on
# both strands and the SNP on one; calling a deletion is wrong.
# vg sim gives every read MAPQ 0, and vg call then gives each read the mismapping probability
# --mismap-max. Without groups the site is called wrongly only when that is at least 0.95, so it is
# set to 0.95.
vg gbwt -G nesting/deletion_over_insertion_and_snp.gfa --gbz-format -g nest_off.gbz --set-reference GRCh 2>/dev/null
vg sim -x nest_off.gbz -n 200 -l 60 -a -s 71 --path "p1#0#chr1#0" > nest_off.gam 2>/dev/null
vg sim -x nest_off.gbz -n 200 -l 60 -a -s 73 --path "p1#1#chr1#0" >> nest_off.gam 2>/dev/null
# Each record as POS:GT.
calls_of() {
  grep -v '^#' "$1" | cut -f 2,10 | cut -d: -f 1 | tr '\t\n' ': '
}
vg call nest_off.gbz --read-likelihood --gam nest_off.gam -t 1 -s samp --mismap-max 0.95 \
    2>/dev/null > nest_off.vcf
is "$(calls_of nest_off.vcf)" "47:1|2 71:0|1 " \
   "by default the insertion is called on both strands, and the SNP on one"
vg call nest_off.gbz --read-likelihood --gam nest_off.gam -t 1 -s samp --mismap-max 0.95 \
    --no-group-candidates 2>/dev/null > nest_off_walks.vcf
is "$(calls_of nest_off_walks.vcf)" "29:2|1 47:1|2 71:1|2 " \
   "with --no-group-candidates a deletion is called on one strand, which is * in the other's records"

rm -f x.vg x.gbz x.gbwt sim.gam x.pack call.vcf callg.vcf callz.vcf callg.6 callz.6 \
      callrl_nopack.vcf callrl_nopack_z.vcf rl_autoz_full.vcf rl_autoz.vcf rl_explicit_z.vcf rl_noflag_full.vcf noinput_err.txt \
      rl_t1.vcf rl_t4.vcf rl_link_off.vcf rl_link_default.vcf rl_keep_all.vcf rl_keep_1.vcf rl_keep_refused.err rl_keep_negative.err rl_illumina.vcf rl_illumina_explicit.vcf \
      rl_default.vcf rl_nopanel.gbz rl_nopanel.vcf rl_nopanel_bad.gbz rl_nopanel_bad.err rl_marks_bad.err \
      rl_nopanel.marks rl_nopanel_marks.vcf \
      rl_nopanel_span.gbz rl_nopanel_span.vcf rl_nopanel_ploidy.bed rl_nopanel_ploidy.vcf \
      rl_mosaic.tsv rl_paths.gaf rl_graph.gfa rl_expand.txt rl_mid.* rl_ren.* \
      rl_anchors.tsv rl_anchors.vcf rl_anchors.err rl_fill0.tsv rl_fill0.vcf rl_fill20.tsv \
      rl_fill20.vcf rl_fill20_t4.tsv rl_fill_alone.err rl_bc100.vcf rl_bc_none.vcf rl_bc_alone.err rl_sorted.gam rl_sorted.gam.gai \
      rl_ix_0_1.* rl_ix_20_1.* rl_ix_20_4.* \
      nest.gbz nest.gam nest_default.vcf nest_nested.vcf nest_hap.gam nest_hap.vcf nest_hap_err.txt nest_check_err.txt \
      nest_hap_anchors.tsv \
      nest_off.gbz nest_off.gam nest_off.vcf nest_off_walks.vcf


# subpath test
sed -e 's/x/x[100]/g' small/x.fa > x_sub1.fa
sed -e 's/x/x[10000]/g' small/x.fa > x_sub2.fa
gzip -dc small/x.vcf.gz | sed -e 's/x/x[100]/g' | bgzip > x_sub1.vcf.gz && tabix -fp vcf x_sub1.vcf.gz
gzip -dc small/x.vcf.gz | sed -e 's/x/x[10000]/g' | bgzip > x_sub2.vcf.gz && tabix -fp vcf x_sub2.vcf.gz
vg construct -r x_sub1.fa -v x_sub1.vcf.gz -r x_sub2.fa -v x_sub2.vcf.gz > x_subs.vg
vg sim -x x_subs.vg -n 1000 -a -s 23 > sim.gam
vg pack -x x_subs.vg -o x_subs.pack -g sim.gam
vg call x_subs.vg -k x_subs.pack > x_subs.vcf
is $(grep "^##contig=<ID=x,length=11001>" x_subs.vcf | wc -l | tr -d ' ') 1 "vg call makes currect base path header with subpath input"
is $(grep "^##contig" x_subs.vcf | wc -l | tr -d ' ') 1 "vg call makes only currect base path header with subpath input"
is "$(grep -v "^#" x_subs.vcf | wc -l | tr -d ' ')" "$(grep "^x" x_subs.vcf | grep -v "\[" | wc -l | tr -d ' ')" "vg call only reports base paths with subpath input"
vg call x_subs.vg -k x_subs.pack -p x -l 50000 > x_subs_override.vcf
is $(grep "^##contig=<ID=x,length=50000>" x_subs_override.vcf | wc -l | tr -d ' ') 1 "vg call makes currect base path header with subpath input and override"
is $(grep "^##contig" x_subs_override.vcf | wc -l | tr -d ' ') 1 "vg call makes only currect base path header with subpath input and override"
grep -v "##contig" x_subs.vcf > x_subs_nocontig.vcf
grep -v "##contig" x_subs_override.vcf > x_subs_override_nocontig.vcf
diff x_subs_nocontig.vcf x_subs_override_nocontig.vcf
is $? 0 "overriding contig length does not change calls"

rm -f x_sub1.fa x_sub1.fa.fai x_sub2.fa x_sub2.fa.fai x_sub1.vcf.gz x_sub1.vcf.gz.tbi  x_sub2.vcf.gz x_sub2.vcf.gz.tbi sim.gam x_subs.vg x_subs.pack x_subs.vcf x_subs_override.vcf x_subs_nocontig.vcf x_subs_override_nocontig.vcf

# Test: -L/--cluster merges near-identical called alt alleles after genotyping, so a 1/2 call of two
# effectively-identical alleles becomes 1/1.  Two alt paths differing by one 1bp node; reads are
# simulated from each separately so both alleles get support and the site really is called 1/2.
vg construct -r small/x.fa -v small/x.vcf.gz | vg view -g - > small_cluster_call.gfa
printf "L\t1\t+\t9\t+\t0M\n" >> small_cluster_call.gfa
printf "P\tyA\t1+,2+,4+,6+,7+,9+\t*\n" >> small_cluster_call.gfa
printf "P\tyB\t1+,2+,4+,6+,8+,9+\t*\n" >> small_cluster_call.gfa
vg view -Fv small_cluster_call.gfa > small_cluster_call.vg
vg sim -x small_cluster_call.vg -P yA -n 40 -l 20 -a -s 1 > call_a.gam
vg sim -x small_cluster_call.vg -P yB -n 40 -l 20 -a -s 2 > call_b.gam
cat call_a.gam call_b.gam > small_cluster_call.gam
vg pack -x small_cluster_call.vg -g small_cluster_call.gam -o small_cluster_call.pack

call_site() { awk -F'\t' -v c="$2" '$2 == 9 {print $c}' "$1"; }

vg call small_cluster_call.vg -k small_cluster_call.pack -p x > call_no_cluster.vcf 2>/dev/null
is "$(call_site call_no_cluster.vcf 5)"  "ATTTGA,ATTTGG" "vg call emits two near-identical alts without -L"
is "$(call_site call_no_cluster.vcf 10 | cut -f1 -d:)" "1/2" "vg call genotypes them 1/2 without -L"

# -L 1.0 is the default, so this pins that the merge is off there and that the MAT header line the
# feature adds does not appear.  (The diff alone would be a tautology: there is no "was -L given"
# flag, so -L 1.0 and no -L are the same internal state.)
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 1.0 > call_cluster_off.vcf 2>/dev/null
diff call_no_cluster.vcf call_cluster_off.vcf
is "$?" 0 "-L 1.0 is byte-identical to no -L"
is "$(grep -c 'ID=MAT' call_cluster_off.vcf)" "0" "-L 1.0 does not declare MAT in the header"

vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 --cluster-min-len 0 > call_cluster.vcf 2>/dev/null
is "$(call_site call_cluster.vcf 5)" "ATTTGA" "-L merges the near-identical alt alleles"
is "$(call_site call_cluster.vcf 10 | cut -f1 -d:)" "1/1" "-L turns the 1/2 call into 1/1"
is "$(call_site call_cluster.vcf 10 | cut -f3 -d:)" "0,47" "-L sums AD onto the surviving allele"
is "$(call_site call_cluster.vcf 10 | cut -f8 -d:)" "47" "-L recomputes MAD from the folded AD"
# the whole point of merging after update_vcf_info: the genotyper saw every candidate, so the
# site-level evidence is identical to the unmerged run
is "$(call_site call_cluster.vcf 6)" "$(call_site call_no_cluster.vcf 6)" "-L leaves QUAL unchanged"
is "$(echo "$(call_site call_cluster.vcf 8)" | grep -o 'DP=[0-9]*')" "$(echo "$(call_site call_no_cluster.vcf 8)" | grep -o 'DP=[0-9]*')" "-L leaves DP unchanged"
# merging after flatten_common_allele_ends keeps the surviving allele anchored where it was
is "$(call_site call_cluster.vcf 4)" "$(call_site call_no_cluster.vcf 4)" "-L leaves REF unchanged"
is "$(awk -F'\t' '$3==">1>9"{print $2}' call_cluster.vcf)" "$(awk -F'\t' '$3==">1>9"{print $2}' call_no_cluster.vcf)" "-L leaves POS unchanged"
# assert the VALUES, not just the count: vg emits GL i-major, and a spec-ordered fold would
# still produce three fields while putting the wrong number in the middle
is "$(call_site call_cluster.vcf 10 | cut -f4 -d:)" "-111.563773,-26.511924,-4.458384" "-L folds GL by max over the merged genotype classes"
is "$(grep -v '^#' call_cluster.vcf | grep -c '')" "$(grep -v '^#' call_no_cluster.vcf | grep -c '')" "-L never deletes a variant record"
is "$(call_site call_cluster.vcf 8 | grep -o 'MAT=[^;]*')" "MAT=2>1:0.714" "-L records what it merged in MAT"
is "$(grep -c 'ID=MAT' call_no_cluster.vcf)" "0" "the MAT header is absent when -L is not used"
is "$(grep -c 'ID=MAT' call_cluster.vcf)" "1" "and present when it is"

# the threshold is the same weighted-Jaccard as vg deconstruct -L: these two alts score 5/7
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.7143 --cluster-min-len 0 > call_cluster_hi.vcf 2>/dev/null
is "$(call_site call_cluster_hi.vcf 5)" "ATTTGA,ATTTGG" "-L just above the Jaccard does not merge"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.7142 --cluster-min-len 0 > call_cluster_lo.vcf 2>/dev/null
is "$(call_site call_cluster_lo.vcf 5)" "ATTTGA" "-L just below the Jaccard merges"
# and vg deconstruct flips at the same place on the same graph.  Assert the merge DECISION -- how
# many alts survive -- not which one survives: the two tools pick a cluster's survivor by different
# rules (vg call by allele depth, vg deconstruct by get_traversal_order's ranking), so pinning the
# sequence here would make an unrelated path rename in the fixture fail this test with a message
# blaming the threshold.
n_alts() { awk -F'\t' '$2==9{print split($5,a,",")}' "$1"; }
vg deconstruct small_cluster_call.gfa -p x -L 0.7143 --cluster-min-len 0 2>/dev/null > decon_hi.vcf
vg deconstruct small_cluster_call.gfa -p x -L 0.7142 --cluster-min-len 0 2>/dev/null > decon_lo.vcf
is "$(n_alts decon_hi.vcf)" "$(n_alts call_cluster_hi.vcf)" "vg call and vg deconstruct agree above the threshold"
is "$(n_alts decon_lo.vcf)" "$(n_alts call_cluster_lo.vcf)" "vg call and vg deconstruct agree below the threshold"

# Alleles merge only at a site whose core length is at least --cluster-min-len, exactly as in
# vg deconstruct.  This site's core length is 6 bp.
for N in 0 6 7 50 ; do
    vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 --cluster-min-len $N > call_minlen_$N.vcf 2>/dev/null
done
is "$(call_site call_minlen_0.vcf 5)"  "ATTTGA"        "--cluster-min-len 0 merges everywhere"
is "$(call_site call_minlen_6.vcf 5)"  "ATTTGA"        "--cluster-min-len at the site length still merges"
is "$(call_site call_minlen_7.vcf 5)"  "ATTTGA,ATTTGG" "--cluster-min-len above the site length prevents merging"
is "$(call_site call_minlen_50.vcf 5)" "ATTTGA,ATTTGG" "--cluster-min-len 50 restricts merging to SVs"
# 50 is the DEFAULT, so -L on its own must behave like --cluster-min-len 50 and leave this 6bp site
# alone.  Every merge assertion above has to pass --cluster-min-len 0 for exactly this reason.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 > call_minlen_default.vcf 2>/dev/null
diff call_minlen_50.vcf call_minlen_default.vcf
is "$?" 0 "-L alone behaves like --cluster-min-len 50, the default"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --cluster-min-len 50 > call_minlen_only.vcf 2>/dev/null
diff call_no_cluster.vcf call_minlen_only.vcf
is "$?" 0 "--cluster-min-len without -L is a no-op"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --cluster-min-len 50 2>&1 >/dev/null | grep -q "no effect without -L"
is "$?" 0 "--cluster-min-len without -L warns"

# The core length must be measured on the alleles the record emits, not on the traversal finder's
# candidate list.
# Adding a long branch with no reads -- absent from the genotype and from every AT entry -- must not
# change whether merging happens.
cp small_cluster_call.gfa minlen_ghost.gfa
printf "S\t9999\t%s\n" "$(printf 'ACGT%.0s' $(seq 1 50))" >> minlen_ghost.gfa
printf "L\t1\t+\t9999\t+\t0M\n" >> minlen_ghost.gfa
printf "L\t9999\t+\t9\t+\t0M\n" >> minlen_ghost.gfa
vg view -Fv minlen_ghost.gfa > minlen_ghost.vg
vg pack -x minlen_ghost.vg -g small_cluster_call.gam -o minlen_ghost.pack
vg call minlen_ghost.vg -k minlen_ghost.pack -p x -L 0.6 --cluster-min-len 50 > call_minlen_ghost.vcf 2>/dev/null
is "$(call_site call_minlen_ghost.vcf 5)" "ATTTGA,ATTTGG" "--cluster-min-len ignores uncalled candidate traversals"

# When two alleles merge, the surviving sequence must be the better-supported one: the finder ranks
# by length-weighted average flow on large snarls, which can put a short lightly-supported allele
# first, and merging into it would emit the minority sequence as a hom-alt carrying the pooled depth.
vg view -Fv nesting/merge_support.gfa > merge_support.vg
vg sim -x merge_support.vg -P hapA -n 40  -l 120 -a -s 5 > merge_a.gam
vg sim -x merge_support.vg -P hapB -n 120 -l 120 -a -s 6 > merge_b.gam
cat merge_a.gam merge_b.gam > merge_support.gam
vg pack -x merge_support.vg -g merge_support.gam -o merge_support.pack
vg call merge_support.vg -k merge_support.pack -p x > merge_plain.vcf 2>/dev/null
vg call merge_support.vg -k merge_support.pack -p x -L 0.4 --cluster-min-len 0 > merge_L.vcf 2>/dev/null
is "$(grep -v '^#' merge_plain.vcf | cut -f10 | cut -f3 -d:)" "0,20,62" "the unmerged call has a clear minority and majority allele"
is "$(grep -v '^#' merge_L.vcf | cut -f5)" "$(grep -v '^#' merge_plain.vcf | cut -f5 | cut -f2 -d,)" "the merge keeps the better-supported allele's sequence"
is "$(grep -v '^#' merge_L.vcf | cut -f10 | cut -f3 -d:)" "0,82" "the merge folds both alleles' depth onto the survivor"

rm -f minlen_ghost.gfa minlen_ghost.vg minlen_ghost.pack call_minlen_ghost.vcf
rm -f merge_support.vg merge_support.gam merge_support.pack merge_a.gam merge_b.gam merge_plain.vcf merge_L.vcf

# -L must be rejected rather than silently ignored: -v and -G/-T never reach
# SiteEmitter::emit at all, while -B reaches it but reports QUAL/XADL/lowxadl for a
# het the merge would erase.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 -v small/x.vcf.gz >/dev/null 2>&1
is "$?" 1 "-L is rejected when genotyping a VCF"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 -G >/dev/null 2>&1
is "$?" 1 "-L is rejected with GAF output"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 -B >/dev/null 2>&1
is "$?" 1 "-L is rejected with the ratio caller"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 --legacy >/dev/null 2>&1
is "$?" 1 "-L is rejected with the legacy caller"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 -d 1 2>&1 >/dev/null | grep -q "no effect at ploidy 1"
is "$?" 0 "-L warns at ploidy 1"
# -R sets ploidy per contig and the contig list is not known until the graph is loaded, so a -R rule
# does not trigger the warning -- and must not fail the run either
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 0.6 -R 'nosuchcontig:1' >/dev/null 2>&1
is "$?" 0 "-L accepts a -R rule that matches no called contig"
# unlike vg deconstruct, which clamps, we reject: -L 5 is a plausible typo for -L 0.5
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -L 5 >/dev/null 2>&1
is "$?" 1 "-L out of range is an error"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --cluster-min-len=-1 >/dev/null 2>&1
is "$?" 1 "negative --cluster-min-len is an error"
# --cluster-post shipped through v1.76 as an accepted no-op.  It stays accepted for one release so
# pipelines carrying it do not die on an unrecognized option, but it now says so.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --cluster-post >/dev/null 2>&1
is "$?" 0 "the deprecated --cluster-post option is still accepted"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --cluster-post 2>&1 >/dev/null | grep -q "deprecated and ignored"
is "$?" 0 "--cluster-post warns that it is ignored"

# In a nested run a merged parent deliberately disagrees with its own child records: the parent
# gives the collapsed view of a large variant, the children give the precise one.  MAT records it.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --top-down -L 0.6 --cluster-min-len 0 > call_cluster_td.vcf 2>/dev/null
is "$(call_site call_cluster_td.vcf 5)" "ATTTGA" "-L merges under --top-down"
# -Y is the one nested combination refused: it writes "*" in a child record to mean "an upstream
# deletion covers this site", and the merge can absorb the parent allele that deletion came from,
# leaving the "*" referring to nothing in the file.  Malformed, not merely lossy.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x --top-down -Y -L 0.6 >/dev/null 2>&1
is "$?" 1 "-L is rejected with -Y/--star-allele"

# The gref workflow, which is what nested -L is for: the reference bypasses a 121bp insertion, so
# the insertion's interior is only reachable as a gref fragment contig.  The insertion is an SV by
# the --cluster-min-len 50 default, so it merges without --cluster-min-len 0.
A20=$(printf 'A%.0s' $(seq 20)); C60=$(printf 'C%.0s' $(seq 60))
A60=$(printf 'A%.0s' $(seq 60)); T20=$(printf 'T%.0s' $(seq 20))
{ printf "H\tVN:Z:1.0\n"
  printf "S\t1\t$A20\nS\t2\t$C60\nS\t3\tG\nS\t4\tT\nS\t5\t$A60\nS\t6\t$T20\n"
  printf "L\t1\t+\t6\t+\t0M\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t2\t+\t4\t+\t0M\n"
  printf "L\t3\t+\t5\t+\t0M\nL\t4\t+\t5\t+\t0M\nL\t5\t+\t6\t+\t0M\n"
  printf "P\tx\t1+,6+\t*,*\n"
  printf "P\ts#1#hapA\t1+,2+,3+,5+,6+\t*,*,*,*,*\n"
  printf "P\ts#2#hapB\t1+,2+,4+,5+,6+\t*,*,*,*,*\n"; } > nlg.gfa
vg paths --compute-gref -Q x --min-gref-len 1 -x nlg.gfa > nlg.pg 2>/dev/null
vg sim -x nlg.pg -P "s#1#hapA#0" -n 200 -l 30 -a -s 3 > nlg_a.gam 2>/dev/null
vg sim -x nlg.pg -P "s#2#hapB#0" -n 200 -l 30 -a -s 4 > nlg_b.gam 2>/dev/null
cat nlg_a.gam nlg_b.gam > nlg.gam
vg pack -x nlg.pg -g nlg.gam -o nlg.pack 2>/dev/null
nlg_field() { awk -F'\t' -v c="$2" -v f="$3" '$1==c && $1!~/^#/{print $f}' "$1"; }
vg call nlg.pg -k nlg.pack -P gref_x -A > nlg_plain.vcf 2>/dev/null
vg call nlg.pg -k nlg.pack -P gref_x -A -L 0.9 > nlg_L.vcf 2>/dev/null
is "$(nlg_field nlg_plain.vcf gref_x 5 | awk '{print split($0,a,",")}')" "2" "the unmerged gref parent has both insertion alleles"
is "$(nlg_field nlg_L.vcf gref_x 5 | awk '{print split($0,a,",")}')" "1" "-L merges them at the default --cluster-min-len, the insertion being an SV"
is "$(nlg_field nlg_L.vcf gref_x 8 | grep -c 'MAT=')" "1" "and says so in MAT"
# the merge is parent-only: the nested record on the gref fragment keeps the precise variant
is "$(nlg_field nlg_L.vcf gref_x_1_alt 1-11)" "$(nlg_field nlg_plain.vcf gref_x_1_alt 1-11)" "the child record on the gref fragment is untouched by the merge"
rm -f nlg.gfa nlg.pg nlg_a.gam nlg_b.gam nlg.gam nlg.pack nlg_plain.vcf nlg_L.vcf

# --bottom-up had zero coverage anywhere in the suite.  It aborted on any nested graph whose
# reference traversal crosses a child snarl, because a child-snarl Visit carries no node.
vg view -Fv nesting/nested_snp_in_del.gfa > bu.vg
vg sim -x bu.vg -n 30 -l 4 -a -s 1 > bu.gam
vg pack -x bu.vg -g bu.gam -o bu.pack
vg call bu.vg -k bu.pack -p x --bottom-up > bu.vcf 2>/dev/null
is "$?" 0 "--bottom-up does not abort on a nested graph"
is "$(grep -vc '^#' bu.vcf)" "1" "--bottom-up emits a record"
# NestedFlowCaller's Snarl-carrying Visits break the GAF emitters: -T aborted in to_mapping and -G
# emitted a header with no records.  Rejected rather than left silently inert.
vg call bu.vg -k bu.pack -p x --bottom-up -T >/dev/null 2>&1
is "$?" 1 "--bottom-up is rejected with -T"
vg call bu.vg -k bu.pack -p x --bottom-up -G >/dev/null 2>&1
is "$?" 1 "--bottom-up is rejected with -G"
rm -f bu.vg bu.gam bu.pack bu.vcf

# --cluster-min-len is compared with the core length: the length of the longest allele once the
# prefix and suffix shared by every allele are stripped.  vg deconstruct uses the same rule and the
# same helper.  With the raw snarl interior instead, whether a 1bp SNP merges would depend on the
# size of the snarl that contains it.
core_pack() {
    vg view -Fv nesting/$1.gfa > core_$1.vg
    vg sim -x core_$1.vg -P hapA -n 40 -l 60 -a -s 5 > core_a.gam
    vg sim -x core_$1.vg -P hapB -n 40 -l 60 -a -s 6 > core_b.gam
    cat core_a.gam core_b.gam > core_$1.gam
    vg pack -x core_$1.vg -g core_$1.gam -o core_$1.pack
}
core_nalt() { vg call core_$1.vg -k core_$1.pack -p x -L 0.6 --cluster-min-len $2 2>/dev/null | awk -F'\t' '$1!~/^#/{printf "%d", split($5,a,",")}'; }
for g in core_snp_in_flanks core_sv60 core_del61 core_ins49 core_ins50 ; do core_pack $g ; done

is "$(core_nalt core_snp_in_flanks 50)" "2" "a 1bp SNP in a large snarl is not merged at --cluster-min-len 50"
is "$(core_nalt core_snp_in_flanks 1)"  "1" "the same SNP is merged at --cluster-min-len 1"
is "$(core_nalt core_sv60 50)"          "1" "a 60bp SV is still merged at --cluster-min-len 50"
is "$(core_nalt core_del61 50)"         "1" "a 61bp deletion is still merged (the reference allele is measured)"
is "$(core_nalt core_ins49 50)"         "2" "a 49bp insertion is not merged at 50 (the anchor base is not counted)"
is "$(core_nalt core_ins50 50)"         "1" "a 50bp insertion is merged at 50"

# Pure deletions: see the matching block in 26_deconstruct.t.  Both tools must make the SAME merge
# decision, so the ladders are compared directly.  Compare COUNTS, never sequences -- vg call keeps
# the highest-depth allele and vg deconstruct keeps whichever get_traversal_order ranks first, so the
# surviving sequence legitimately differs.
for g in del59_vs_del60 del60_vs_del59ins1 del60_vs_snp inv60_vs_del60 inv60_in_2kb unrelated10_in_2kb ; do core_pack $g ; done
cladder() { for L in 0.99 0.983334 0.983333 0.6 0.1 ; do
    vg call core_$1.vg -k core_$1.pack -p x -L $L 2>/dev/null |
      awk -F'\t' '$1!~/^#/{n=split($5,a,","); if($5=="."||$5=="")n=0; printf "%d",n}' ; done ; }
dladder2() { for L in 0.99 0.983334 0.983333 0.6 0.1 ; do
    vg deconstruct nesting/$1.gfa -p x -L $L 2>/dev/null |
      awk -F'\t' '$1!~/^#/{n=split($5,a,","); if($5=="."||$5=="")n=0; printf "%d",n}' ; done ; }

is "$(cladder del59_vs_del60)"     "22111" "a 59bp and a 60bp deletion merge, flipping at 59/60"
is "$(cladder del60_vs_del59ins1)" "22111" "a deletion merges with a deletion carrying a novel base"
is "$(cladder del60_vs_snp)"       "22222" "a 60bp deletion never merges with a 60bp substitution"
is "$(cladder inv60_vs_del60)"     "22222" "a 60bp inversion never merges with a 60bp deletion"
is "$(cladder inv60_in_2kb)"       "22222" "a 2kb snarl does not make an inversion mergeable"
is "$(cladder unrelated10_in_2kb)" "22222" "a 2kb snarl does not make two unrelated 10bp alleles mergeable"
is "$(cladder del59_vs_del60)"     "$(dladder2 del59_vs_del60)"     "vg call and vg deconstruct agree on deletions"
is "$(cladder inv60_in_2kb)"       "$(dladder2 inv60_in_2kb)"       "vg call and vg deconstruct agree on non-merges"

rm -f core_*.vg core_*.gam core_*.pack

# Crash regressions.  None of these modes had any coverage, which is how all three survived.
# -R/--ploidy-regex bypassed the {1,2} ploidy check that -d gets, and reached the caller as an
# unsupported ploidy.  The check runs where the rule is applied, so a rule that matches none of the
# called contigs is still accepted.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -R 'x:3' >/dev/null 2>&1
is "$?" 1 "-R rejects a ploidy the callers do not implement"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -R 'x:2' >/dev/null 2>&1
is "$?" 0 "-R still accepts ploidy 2"
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -R 'chrY:3' >/dev/null 2>&1
is "$?" 0 "-R accepts an unsupported ploidy on a contig that is not being called"
# -G built a re-indexed traversal vector but kept the original reference index, then indexed the
# small vector with it.
vg call small_cluster_call.vg -k small_cluster_call.pack -p x -G > call_gaf.gaf 2>/dev/null
is "$?" 0 "-G does not crash"
is "$(grep -c . call_gaf.gaf)" "11" "-G emits a GAF record per called traversal"
rm -f call_gaf.gaf

rm -f small_cluster_call.gfa small_cluster_call.vg small_cluster_call.gam small_cluster_call.pack call_a.gam call_b.gam
rm -f call_no_cluster.vcf call_cluster.vcf call_cluster_off.vcf call_cluster_hi.vcf call_cluster_lo.vcf call_cluster_td.vcf
rm -f call_minlen_0.vcf call_minlen_6.vcf call_minlen_7.vcf call_minlen_50.vcf call_minlen_only.vcf call_minlen_default.vcf decon_hi.vcf decon_lo.vcf

# Test: Nested calling with vg call --top-down (basic test)
# Use a larger graph with clear variants
vg construct -r small/x.fa -v small/x.vcf.gz -a > nested_call_test.vg
vg sim -x nested_call_test.vg -n 500 -l 50 -a -s 42 > nested_call_test.gam
vg pack -x nested_call_test.vg -g nested_call_test.gam -o nested_call_test.pack
vg call nested_call_test.vg -k nested_call_test.pack -p x --top-down > nested_call_test.vcf 2>/dev/null
# Should produce at least one variant (the small/x graph has multiple variants)
NESTED_VARIANT_COUNT=$(grep -v "^#" nested_call_test.vcf | wc -l | tr -d ' ')
is $(if [ "$NESTED_VARIANT_COUNT" -ge 1 ]; then echo "1"; else echo "0"; fi) "1" "nested vg call produces at least one variant"

rm -f nested_call_test.vg nested_call_test.gam nested_call_test.pack nested_call_test.vcf

# Test: Nested calling emits both top-level and child snarls
# This tests the fix for nested snarl VCF emission where genotypes propagate to children
vg view -Fv nesting/nested_snp_in_del.gfa > nested_snp.vg
vg sim -x nested_snp.vg -n 100 -l 5 -a -s 42 > nested_snp.gam
vg pack -x nested_snp.vg -g nested_snp.gam -o nested_snp.pack
vg call nested_snp.vg -k nested_snp.pack --top-down -p x 2>/dev/null > nested_snp.vcf
# Should have exactly 2 variant lines: one for top-level snarl (1->6) and one for nested snarl (2->5)
NESTED_LINE_COUNT=$(grep -v "^#" nested_snp.vcf | wc -l | tr -d ' ')
is "$NESTED_LINE_COUNT" "2" "nested vg call emits both top-level and child snarl variants"

rm -f nested_snp.vg nested_snp.gam nested_snp.pack nested_snp.vcf

## Read-likelihood genotyping of a deletion over a nested site
# x = 1>2>3>5>6 and y1 = 1>6, which deletes the nested SNP: a het deletion over a haploid nested site.
vg view -Fv nesting/nested_snp_in_del.gfa > ns.vg 2>/dev/null
vg sim -x ns.vg -P x -n 150 -l 4 -a -s 7 > ns_het.gam 2>/dev/null
vg sim -x ns.vg -P 'a#2#y1#0' -n 150 -l 2 -a -s 8 >> ns_het.gam 2>/dev/null
vg pack -x ns.vg -g ns_het.gam -o ns_het.pack 2>/dev/null
vg call ns.vg -k ns_het.pack -p x --read-likelihood --mismap-max 0.7 --gam ns_het.gam 2>/dev/null > ns_rl.vcf
is $(grep -v "^#" ns_rl.vcf | awk '$4=="CATG" && $5=="C"' | wc -l | tr -d ' ') "1" "the parent deletion is called from boundary-to-boundary reads"
rm -f ns.vg ns_het.gam ns_het.pack ns_rl.vcf
# Test: Star allele option validation (-Y requires --top-down)
vg construct -r small/x.fa -v small/x.vcf.gz > star_test.vg
vg sim -x star_test.vg -n 100 -l 20 -a -s 1 > star_test.gam
vg pack -x star_test.vg -g star_test.gam -o star_test.pack
vg call star_test.vg -k star_test.pack -Y 2>&1 | grep -q "requires --top-down"
is "$?" 0 "star allele option requires top-down mode"

rm -f star_test.vg star_test.gam star_test.pack

# =============================================================================
# Nested genotype propagation tests
# These tests verify correct genotype propagation from parent to child snarls
# Graph: nested_snp_in_del.gfa
#   x (ref):  1->2->3->5->6  (allele 0 at top-level, allele 0 at nested)
#   y0:       1->2->4->5->6  (allele 0 at top-level with SNP, allele 1 at nested)
#   y1:       1->6           (allele 1 = deletion at top-level, star at nested)
# =============================================================================

# Test 0/0: homozygous reference - reads only from x path
vg sim -x nesting/nested_snp_in_del.gfa -P x -n 100 -l 2 -a -s 1 > nd_00.gam
vg pack -x nesting/nested_snp_in_del.gfa -g nd_00.gam -o nd_00.pack
vg call nesting/nested_snp_in_del.gfa -k nd_00.pack --top-down -p x 2>/dev/null > nd_00.vcf
# 0/0 should produce no non-ref variants
ND_00_NONREF=$(grep -v "^#" nd_00.vcf | grep -v "0/0" | wc -l | tr -d ' ')
is "$ND_00_NONREF" "0" "nested_snp_in_del 0/0: homozygous ref produces no non-ref variants"

# Test 0/1: het ref/SNP - reads from x and y0 (both traverse nested snarl)
vg sim -x nesting/nested_snp_in_del.gfa -P x -n 50 -l 2 -a -s 10 > nd_01.gam
vg sim -x nesting/nested_snp_in_del.gfa -m a -n 50 -l 2 -a -s 11 >> nd_01.gam
vg pack -x nesting/nested_snp_in_del.gfa -g nd_01.gam -o nd_01.pack
vg call nesting/nested_snp_in_del.gfa -k nd_01.pack --top-down -p x 2>/dev/null > nd_01.vcf
# Should have 2 variants (top-level and nested), both het
ND_01_COUNT=$(grep -v "^#" nd_01.vcf | wc -l | tr -d ' ')
is "$ND_01_COUNT" "2" "nested_snp_in_del 0/1: produces both top-level and nested variants"

# Test 1/1: homozygous alt SNP - reads only from y0 path (via sample a haplotype 1)
# We need to simulate specifically from haplotype 1 (y0) not from both haplotypes
# Since -m a gives both haplotypes, we use -A and rely on the path structure
vg sim -x nesting/nested_snp_in_del.gfa -A -n 100 -l 2 -a -s 20 > nd_11.gam
vg pack -x nesting/nested_snp_in_del.gfa -g nd_11.gam -o nd_11.pack
vg call nesting/nested_snp_in_del.gfa -k nd_11.pack --top-down -p x 2>/dev/null > nd_11.vcf
# Should produce variants (exact genotype depends on path coverage)
ND_11_EXIT=$?
is "$ND_11_EXIT" "0" "nested_snp_in_del 1/1: vg call completes without error"

# Test 1/2: het SNP/deletion - reads from y0 and y1 (sample a has both)
vg sim -x nesting/nested_snp_in_del.gfa -m a -n 100 -l 2 -a -s 30 > nd_12.gam
vg pack -x nesting/nested_snp_in_del.gfa -g nd_12.gam -o nd_12.pack
vg call nesting/nested_snp_in_del.gfa -k nd_12.pack --top-down -p x 2>/dev/null > nd_12.vcf
# Should have 2 variants, nested one should have missing allele
ND_12_COUNT=$(grep -v "^#" nd_12.vcf | wc -l | tr -d ' ')
is "$ND_12_COUNT" "2" "nested_snp_in_del 1/2: het SNP/del produces both variants"
# Nested snarl should have missing allele (.) for deletion parent
ND_12_MISSING=$(grep ">2>5" nd_12.vcf | grep -c "\./")
is "$ND_12_MISSING" "1" "nested_snp_in_del 1/2: nested snarl shows missing allele for deletion"

rm -f nd_00.gam nd_00.pack nd_00.vcf nd_01.gam nd_01.pack nd_01.vcf
rm -f nd_11.gam nd_11.pack nd_11.vcf nd_12.gam nd_12.pack nd_12.vcf

# =============================================================================
# Star allele tests (-Y flag)
# When parent allele doesn't traverse child, output * instead of .
# =============================================================================

# Test star allele output with -Y flag
vg sim -x nesting/nested_snp_in_del.gfa -m a -n 100 -l 2 -a -s 40 > star.gam
vg pack -x nesting/nested_snp_in_del.gfa -g star.gam -o star.pack
vg call nesting/nested_snp_in_del.gfa -k star.pack --top-down -Y -p x 2>/dev/null > star.vcf
# With -Y, nested snarl should have * in ALT instead of . in GT
# The genotype will use numeric index (e.g. 1/2) where one allele is *
STAR_IN_ALT=$(grep ">2>5" star.vcf | cut -f5 | grep -c "\*")
is "$STAR_IN_ALT" "1" "star allele: -Y flag produces * in ALT for spanning deletion"
# Verify the genotype doesn't have . when -Y is used (it uses indexed * instead)
# Extract just the GT field (first colon-separated field in SAMPLE column)
NO_MISSING_GT=$(grep ">2>5" star.vcf | cut -f10 | cut -d: -f1 | grep -v "\." | wc -l | tr -d ' ')
is "$NO_MISSING_GT" "1" "star allele: genotype uses indexed * instead of . with -Y"

rm -f star.gam star.pack star.vcf

# =============================================================================
# Nested quality metrics tests
# Verify QUAL, GQ, GL are computed for nested variant calls
# =============================================================================

# Test: nested calls should have non-zero QUAL
vg sim -x nesting/nested_snp_in_del.gfa -m a -n 100 -l 2 -a -s 50 > nq.gam
vg pack -x nesting/nested_snp_in_del.gfa -g nq.gam -o nq.pack
vg call nesting/nested_snp_in_del.gfa -k nq.pack --top-down -p x 2>/dev/null > nq.vcf

# Check that nested snarl (>2>5) has non-zero QUAL
NQ_QUAL=$(grep ">2>5" nq.vcf | cut -f6)
NQ_HAS_QUAL=$(if [ "$NQ_QUAL" != "0" ] && [ "$NQ_QUAL" != "." ]; then echo "1"; else echo "0"; fi)
is "$NQ_HAS_QUAL" "1" "nested call has non-zero QUAL"

# Check that nested snarl has GQ in FORMAT
NQ_FORMAT=$(grep ">2>5" nq.vcf | cut -f9)
NQ_HAS_GQ=$(echo "$NQ_FORMAT" | grep -c "GQ")
is "$NQ_HAS_GQ" "1" "nested call has GQ field"

# Check that top-level snarl also has quality (unaffected)
TL_QUAL=$(grep ">1>6" nq.vcf | cut -f6)
TL_HAS_QUAL=$(if [ "$TL_QUAL" != "0" ] && [ "$TL_QUAL" != "." ]; then echo "1"; else echo "0"; fi)
is "$TL_HAS_QUAL" "1" "top-level call still has non-zero QUAL"

rm -f nq.gam nq.pack nq.vcf

# Test: triple nested with gref paths should all have quality
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/triple_nested.gfa > tnq_ap.gfa 2>/dev/null
vg sim -x tnq_ap.gfa -P "a#1#y0#0" -n 200 -l 2 -a -s 51 > tnq.gam
vg sim -x tnq_ap.gfa -P "a#2#y1#0" -n 200 -l 2 -a -s 52 >> tnq.gam
vg pack -x tnq_ap.gfa -g tnq.gam -o tnq.pack
vg call tnq_ap.gfa -k tnq.pack --top-down -P gref_x 2>/dev/null > tnq.vcf

# All variant lines should have non-zero QUAL
TNQ_ZERO_QUAL=$(grep -v "^#" tnq.vcf | awk -F'\t' '$6 == "0" || $6 == "."' | wc -l | tr -d ' ')
is "$TNQ_ZERO_QUAL" "0" "triple nested calls all have non-zero QUAL"

# All variant lines should have GQ in FORMAT
TNQ_ALL_GQ=$(grep -v "^#" tnq.vcf | cut -f9 | grep -v "GQ" | wc -l | tr -d ' ')
is "$TNQ_ALL_GQ" "0" "triple nested calls all have GQ field"

# All variant lines should have GL (Genotype Likelihood) in FORMAT
TNQ_ALL_GL=$(grep -v "^#" tnq.vcf | cut -f9 | grep -v "GL" | wc -l | tr -d ' ')
is "$TNQ_ALL_GL" "0" "triple nested calls all have GL field"

# All variant lines should have GP (Genotype Posterior) in FORMAT
TNQ_ALL_GP=$(grep -v "^#" tnq.vcf | cut -f9 | grep -v "GP" | wc -l | tr -d ' ')
is "$TNQ_ALL_GP" "0" "triple nested calls all have GP field"

# All variant lines should have XD (Expected Depth) in FORMAT
TNQ_ALL_XD=$(grep -v "^#" tnq.vcf | cut -f9 | grep -v "XD" | wc -l | tr -d ' ')
is "$TNQ_ALL_XD" "0" "triple nested calls all have XD field"

# All variant lines should have AD (Allelic Depth) in FORMAT
TNQ_ALL_AD=$(grep -v "^#" tnq.vcf | cut -f9 | grep -v "AD" | wc -l | tr -d ' ')
is "$TNQ_ALL_AD" "0" "triple nested calls all have AD field"

# GQ values should be in valid range (0-256, integers)
TNQ_INVALID_GQ=$(grep -v "^#" tnq.vcf | awk -F'\t' '{
    split($9, fmt, ":");
    split($10, val, ":");
    for (i=1; i<=length(fmt); i++) {
        if (fmt[i] == "GQ") {
            gq = val[i];
            if (gq !~ /^[0-9]+$/ || gq < 0 || gq > 256) print "invalid";
        }
    }
}' | wc -l | tr -d ' ')
is "$TNQ_INVALID_GQ" "0" "triple nested calls have valid GQ values (0-256)"

# All variant lines should have LV (nesting level) in INFO
TNQ_ALL_LV=$(grep -v "^#" tnq.vcf | cut -f8 | grep -v "LV=" | wc -l | tr -d ' ')
is "$TNQ_ALL_LV" "0" "triple nested calls all have LV tag"

# Nested variants (LV > 0) should have PS (parent snarl) in INFO
TNQ_NESTED_NO_PS=$(grep -v "^#" tnq.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/ && $8 !~ /PS=/' | wc -l | tr -d ' ')
is "$TNQ_NESTED_NO_PS" "0" "nested calls (LV>0) all have PS tag"

# A record with no ancestor anywhere is LV=0 with no contig hop, and has no PS tag.
TNQ_TOPLEVEL_HAS_PS=$(grep -v "^#" tnq.vcf | awk -F'\t' '$8 ~ /LV=0/ && $8 ~ /CH=0/ && $8 ~ /PS=/' | wc -l | tr -d ' ')
is "$TNQ_TOPLEVEL_HAS_PS" "0" "calls with no ancestor at all (LV=0, CH=0) do not have PS tag"

# gref_x_2_alt is in the cover but carries no call, so vg call does not declare it either.
is $(grep -c "^##contig" tnq.vcf) 2 "vg call does not declare reference contigs with no records"
is $(grep -v "^#" tnq.vcf | cut -f1 | sort -u | wc -l | tr -d ' ') 2 "every contig with a call is declared"

# But a record that is top-level on its OWN contig (LV=0) while being nested in the snarl
# tree (CH>0) MUST keep PS.  It is the only in-VCF link back to the enclosing base-contig
# site, and vcfbub's rescue of the children of popped bubbles is keyed on it.
TNQ_PERCONTIG_TOP_HAS_PS=$(grep -v "^#" tnq.vcf | awk -F'\t' '$8 ~ /LV=0/ && $8 !~ /CH=0/ && $8 !~ /PS=/' | wc -l | tr -d ' ')
is "$TNQ_PERCONTIG_TOP_HAS_PS" "0" "per-contig top-level calls nested in the tree still carry PS"

rm -f tnq_ap.gfa tnq.gam tnq.pack tnq.vcf

# =============================================================================
# nested_snp_in_ins.gfa tests
# Graph structure:
#   x (ref):  1->6                    (short ref, allele 0 at top-level)
#   y0 (a#1): 1->2->4->5->6           (insertion with SNP A, allele 1 at top, allele 1 at nested)
#   y1 (a#2): 1->2->3->5->6           (insertion with SNP T, allele 2 at top, allele 0 at nested)
# Top-level snarl: 1->6, Nested snarl: 2->5
# NOTE: ref path x bypasses the nested snarl, so we need gref covers to call nested variants
# =============================================================================

# Compute gref cover first (creates gref_x plus gref_x_1_alt, gref_x_2_alt, ... covering nodes not on x)
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/nested_snp_in_ins.gfa > ni_ap.gfa

# Test 0/0: homozygous reference - reads only from x path (short ref)
vg sim -x ni_ap.gfa -P x -n 100 -l 2 -a -s 70 > ni_00.gam
vg pack -x ni_ap.gfa -g ni_00.gam -o ni_00.pack
vg call ni_ap.gfa -k ni_00.pack --top-down -P gref_x 2>/dev/null > ni_00.vcf
# 0/0 should produce no non-ref variants (or only ref calls)
NI_00_NONREF=$(grep -v "^#" ni_00.vcf | grep -v "0/0" | wc -l | tr -d ' ')
is "$NI_00_NONREF" "0" "nested_snp_in_ins 0/0: homozygous ref produces no non-ref variants"

# Test 0/1: het ref/insertion - reads from x and y1 (a#2 haplotype)
# Note: y1 path is 5bp vs x path 2bp, so need ~2x more y1 reads for balanced boundary coverage
vg sim -x ni_ap.gfa -P x -n 50 -l 2 -a -s 71 > ni_01.gam
vg sim -x ni_ap.gfa -P "a#2#y1#0" -n 200 -l 2 -a -s 72 >> ni_01.gam
vg pack -x ni_ap.gfa -g ni_01.gam -o ni_01.pack
vg call ni_ap.gfa -k ni_01.pack --top-down -P gref_x 2>/dev/null > ni_01.vcf
# With gref paths: both top-level and nested variants emitted
NI_01_COUNT=$(grep -v "^#" ni_01.vcf | wc -l | tr -d ' ')
is "$NI_01_COUNT" "2" "nested_snp_in_ins 0/1: het ref/ins produces top-level and nested variants with gref paths"

# Test 1/1: homozygous insertion - reads only from y1 path
vg sim -x ni_ap.gfa -P "a#2#y1#0" -n 100 -l 2 -a -s 73 > ni_11.gam
vg pack -x ni_ap.gfa -g ni_11.gam -o ni_11.pack
vg call ni_ap.gfa -k ni_11.pack --top-down -P gref_x 2>/dev/null > ni_11.vcf
# With gref paths: both top-level and nested variants emitted
NI_11_COUNT=$(grep -v "^#" ni_11.vcf | wc -l | tr -d ' ')
is "$NI_11_COUNT" "2" "nested_snp_in_ins 1/1: homozygous ins produces top-level and nested variants with gref paths"

# Test 1/2: het between two insertion alleles - reads from both y0 and y1
vg sim -x ni_ap.gfa -m a -n 200 -l 2 -a -s 74 > ni_12.gam
vg pack -x ni_ap.gfa -g ni_12.gam -o ni_12.pack
vg call ni_ap.gfa -k ni_12.pack --top-down -P gref_x 2>/dev/null > ni_12.vcf
# With gref paths: both top-level and nested variants emitted
NI_12_COUNT=$(grep -v "^#" ni_12.vcf | wc -l | tr -d ' ')
is "$NI_12_COUNT" "2" "nested_snp_in_ins 1/2: het ins/ins produces top-level and nested variants with gref paths"

rm -f ni_ap.gfa ni_00.gam ni_00.pack ni_00.vcf ni_01.gam ni_01.pack ni_01.vcf
rm -f ni_11.gam ni_11.pack ni_11.vcf ni_12.gam ni_12.pack ni_12.vcf

# =============================================================================
# Triple nested graph tests
# Graph structure:
#   x (ref):  1->5 (short ref, bypasses all nesting)
#   y0 (a#1): 1->2->3->31->311->313->32->33->34->4->5 (deep insertion)
#   y1 (a#2): 1->2->3->31->311->312->32->33->34->4->5 (different at deepest level)
#   y2 (a#3): same as y0
# Top-level snarl: 1->5, with 4 levels of nesting inside
# NOTE: ref path x bypasses all nesting, so we need gref covers to call nested variants
# =============================================================================

# Compute gref cover first (creates gref_x plus gref_x_1_alt, gref_x_2_alt, ... covering nested nodes)
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/triple_nested.gfa > tn_ap.gfa

# Test 0/0: homozygous reference - reads only from x path
vg sim -x tn_ap.gfa -P x -n 100 -l 2 -a -s 80 > tn_00.gam
vg pack -x tn_ap.gfa -g tn_00.gam -o tn_00.pack
vg call tn_ap.gfa -k tn_00.pack --top-down -P gref_x 2>/dev/null > tn_00.vcf
TN_00_NONREF=$(grep -v "^#" tn_00.vcf | grep -v "0/0" | wc -l | tr -d ' ')
is "$TN_00_NONREF" "0" "triple_nested 0/0: homozygous ref produces no non-ref variants"

# Test 0/1: het ref/insertion - reads from x and y0
# Note: y0 path is 11bp vs x path 2bp, so need ~5x more y0 reads for balanced boundary coverage
vg sim -x tn_ap.gfa -P x -n 50 -l 2 -a -s 81 > tn_01.gam
vg sim -x tn_ap.gfa -P "a#1#y0#0" -n 500 -l 2 -a -s 82 >> tn_01.gam
vg pack -x tn_ap.gfa -g tn_01.gam -o tn_01.pack
vg call tn_ap.gfa -k tn_01.pack --top-down -P gref_x 2>/dev/null > tn_01.vcf
# With gref paths: all 5 nesting levels can be emitted
TN_01_COUNT=$(grep -v "^#" tn_01.vcf | wc -l | tr -d ' ')
is "$TN_01_COUNT" "5" "triple_nested 0/1: het ref/ins produces all 5 nesting level variants with gref paths"

# Test 1/1: homozygous insertion - reads only from y0 path
vg sim -x tn_ap.gfa -P "a#1#y0#0" -n 200 -l 2 -a -s 83 > tn_11.gam
vg pack -x tn_ap.gfa -g tn_11.gam -o tn_11.pack
vg call tn_ap.gfa -k tn_11.pack --top-down -P gref_x 2>/dev/null > tn_11.vcf
# With gref paths: 1 variant emitted (top-level insertion only)
# All nested snarls are 0/0 because y0 matches gref_x_1_alt reference at all levels
# (y0 goes through 313, and gref_x_1_alt also goes through 313)
TN_11_COUNT=$(grep -v "^#" tn_11.vcf | wc -l | tr -d ' ')
is "$TN_11_COUNT" "1" "triple_nested 1/1: homozygous ins produces only top-level variant"

# Test 1/2: het between insertion alleles - reads from y0 and y1 (differ at deepest SNP)
vg sim -x tn_ap.gfa -P "a#1#y0#0" -n 200 -l 2 -a -s 84 > tn_12.gam
vg sim -x tn_ap.gfa -P "a#2#y1#0" -n 200 -l 2 -a -s 85 >> tn_12.gam
vg pack -x tn_ap.gfa -g tn_12.gam -o tn_12.pack
vg call tn_ap.gfa -k tn_12.pack --top-down -P gref_x 2>/dev/null > tn_12.vcf
# With gref paths: all 5 nesting levels can be emitted
TN_12_COUNT=$(grep -v "^#" tn_12.vcf | wc -l | tr -d ' ')
is "$TN_12_COUNT" "5" "triple_nested 1/2: het ins/ins produces all 5 nesting level variants with gref paths"

rm -f tn_ap.gfa tn_00.gam tn_00.pack tn_00.vcf tn_01.gam tn_01.pack tn_01.vcf
rm -f tn_11.gam tn_11.pack tn_11.vcf tn_12.gam tn_12.pack tn_12.vcf

# =============================================================================
# Multi-level SNP test (triple_nested_multisnp.gfa)
# This graph has SNPs at multiple nesting levels:
# - y0 matches gref_x_1_alt at all levels (will be chosen as gref reference)
# - y1 differs from gref_x_1_alt at all nested levels
# When simulating from y1, we should get variants at all 4 nesting levels
# =============================================================================

vg paths -x nesting/triple_nested_multisnp.gfa -Q x --compute-gref --min-gref-len 1 > tn_ms_ap.gfa
vg sim -x tn_ms_ap.gfa -P "a#2#y1#0" -n 200 -l 2 -a -s 100 > tn_ms.gam
vg pack -x tn_ms_ap.gfa -g tn_ms.gam -o tn_ms.pack
vg call tn_ms_ap.gfa -k tn_ms.pack --top-down -P gref_x 2>/dev/null > tn_ms.vcf
# Should get 4 variants: top-level + 3 nested SNPs (all at 1/1)
TN_MS_COUNT=$(grep -v "^#" tn_ms.vcf | wc -l | tr -d ' ')
is "$TN_MS_COUNT" "4" "triple_nested_multisnp 1/1: homozygous alt produces variants at all 4 nesting levels"
# Verify all variants are 1/1 (homozygous alt)
TN_MS_HOM=$(grep -v "^#" tn_ms.vcf | cut -f10 | cut -d: -f1 | grep -c "1/1")
is "$TN_MS_HOM" "4" "triple_nested_multisnp 1/1: all 4 variants are homozygous alt"
# Verify LV tags span levels 0-3
TN_MS_TOP=$(grep -v "^#" tn_ms.vcf | awk -F'\t' '$8 ~ /LV=0/ && $8 ~ /CH=0/' | wc -l | tr -d ' ')
TN_MS_NESTED=$(grep -v "^#" tn_ms.vcf | awk -F'\t' '$8 !~ /LV=0/ || $8 !~ /CH=0/' | wc -l | tr -d ' ')
is "$TN_MS_TOP" "1" "triple_nested_multisnp: one variant with no ancestor at all"
is "$TN_MS_NESTED" "3" "triple_nested_multisnp: three nested variants"

rm -f tn_ms_ap.gfa tn_ms.gam tn_ms.pack tn_ms.vcf

# =============================================================================
# Short reference bypass tests
# NOTE: ref path x bypasses nested structures, so we need gref covers to call nested variants
# =============================================================================

# Test nested_snp_in_nested_ins.gfa - ref bypasses all nested structures
# Compute gref cover first (creates gref_x plus gref_x_1_alt, ... covering nested nodes)
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/nested_snp_in_nested_ins.gfa > bypass_ap.gfa
vg sim -x bypass_ap.gfa -m a -n 100 -l 2 -a -s 60 > bypass.gam
vg pack -x bypass_ap.gfa -g bypass.gam -o bypass.pack
vg call bypass_ap.gfa -k bypass.pack --top-down -P gref_x 2>/dev/null > bypass.vcf
BYPASS_EXIT=$?
is "$BYPASS_EXIT" "0" "nested_snp_in_nested_ins: vg call handles short-ref nested graph with gref paths without crashing"

rm -f bypass_ap.gfa bypass.gam bypass.pack bypass.vcf

# =============================================================================
# --top-down -a interaction tests
# Verify nested calling with reference output (-a) works correctly
# =============================================================================

# Test 1: nested_snp_in_del 0/0 with --top-down -a
# When ref traverses nested snarl, both levels should get 0/0
vg sim -x nesting/nested_snp_in_del.gfa -P x -n 100 -l 2 -a -s 200 > na_del.gam
vg pack -x nesting/nested_snp_in_del.gfa -g na_del.gam -o na_del.pack
vg call nesting/nested_snp_in_del.gfa -k na_del.pack --top-down -a -p x 2>/dev/null > na_del.vcf

# Count variant lines (should be 2: top-level + nested)
NA_DEL_COUNT=$(grep -v "^#" na_del.vcf | wc -l | tr -d ' ')
is "$NA_DEL_COUNT" "2" "--top-down -a: nested_snp_in_del 0/0 emits both snarls"

# Verify top-level is 0/0 (use awk to match ID column exactly)
NA_DEL_TOP_GT=$(awk -F'\t' '$3 == ">1>6" {print $10}' na_del.vcf | cut -d: -f1)
is "$NA_DEL_TOP_GT" "0/0" "--top-down -a: nested_snp_in_del top-level is 0/0"

# Verify nested is 0/0 (use awk to match ID column exactly)
NA_DEL_NEST_GT=$(awk -F'\t' '$3 == ">2>5" {print $10}' na_del.vcf | cut -d: -f1)
is "$NA_DEL_NEST_GT" "0/0" "--top-down -a: nested_snp_in_del nested is 0/0"

rm -f na_del.gam na_del.pack na_del.vcf

# Test 2: nested_snp_in_ins 0/0 with --top-down -a (with gref paths)
# When ref bypasses nested snarl and both alleles are ref, nested NOT emitted
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/nested_snp_in_ins.gfa > na_ins_ap.gfa 2>/dev/null
vg sim -x na_ins_ap.gfa -P x -n 100 -l 2 -a -s 200 > na_ins_00.gam
vg pack -x na_ins_ap.gfa -g na_ins_00.gam -o na_ins_00.pack
vg call na_ins_ap.gfa -k na_ins_00.pack --top-down -a -P gref_x 2>/dev/null > na_ins_00.vcf

# Count variant lines (should be 1: only top-level, nested not emitted)
NA_INS_00_COUNT=$(grep -v "^#" na_ins_00.vcf | wc -l | tr -d ' ')
is "$NA_INS_00_COUNT" "1" "--top-down -a: nested_snp_in_ins 0/0 emits only top-level (ref spans nested)"

rm -f na_ins_00.gam na_ins_00.pack na_ins_00.vcf

# Test 3: nested_snp_in_ins 0/1 with --top-down -a (with gref paths)
# When ref bypasses nested but alt traverses, nested should have ./X genotype
vg sim -x na_ins_ap.gfa -P x -n 50 -l 2 -a -s 200 > na_ins_01.gam
vg sim -x na_ins_ap.gfa -P "a#1#y0#0" -n 100 -l 2 -a -s 201 >> na_ins_01.gam
vg pack -x na_ins_ap.gfa -g na_ins_01.gam -o na_ins_01.pack
vg call na_ins_ap.gfa -k na_ins_01.pack --top-down -a -P gref_x 2>/dev/null > na_ins_01.vcf

# Count variant lines (should be 2: top-level + nested)
NA_INS_01_COUNT=$(grep -v "^#" na_ins_01.vcf | wc -l | tr -d ' ')
is "$NA_INS_01_COUNT" "2" "--top-down -a: nested_snp_in_ins 0/1 emits both snarls"

# Verify nested has missing allele marker (.)
NA_INS_01_NEST_GT=$(grep ">2>5" na_ins_01.vcf | cut -f10 | cut -d: -f1)
NA_INS_01_HAS_MISSING=$(echo "$NA_INS_01_NEST_GT" | grep -c "\.")
is "$NA_INS_01_HAS_MISSING" "1" "--top-down -a: nested_snp_in_ins 0/1 nested has missing allele (.)"

rm -f na_ins_ap.gfa na_ins_01.gam na_ins_01.pack na_ins_01.vcf

# Test 4: triple_nested 0/0 with --top-down -a (with gref paths)
# When ref bypasses all nested snarls and genotype is 0/0, only top-level emitted
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/triple_nested.gfa > na_tn_ap.gfa 2>/dev/null
vg sim -x na_tn_ap.gfa -P x -n 100 -l 2 -a -s 210 > na_tn_00.gam
vg pack -x na_tn_ap.gfa -g na_tn_00.gam -o na_tn_00.pack
vg call na_tn_ap.gfa -k na_tn_00.pack --top-down -a -P gref_x 2>/dev/null > na_tn_00.vcf

# Count variant lines (should be 1: only top-level, nested not emitted since ref spans them)
NA_TN_00_COUNT=$(grep -v "^#" na_tn_00.vcf | wc -l | tr -d ' ')
is "$NA_TN_00_COUNT" "1" "--top-down -a: triple_nested 0/0 emits only top-level (ref spans all nested)"

# Verify top-level is 0/0
NA_TN_00_GT=$(grep -v "^#" na_tn_00.vcf | cut -f10 | cut -d: -f1)
is "$NA_TN_00_GT" "0/0" "--top-down -a: triple_nested 0/0 top-level is 0/0"

rm -f na_tn_00.gam na_tn_00.pack na_tn_00.vcf

# Test 5: triple_nested 0/1 with --top-down -a (with gref paths)
# When ref bypasses nested but alt traverses, nested snarls should have ./X genotype
vg sim -x na_tn_ap.gfa -P x -n 50 -l 2 -a -s 211 > na_tn_01.gam
vg sim -x na_tn_ap.gfa -P "a#1#y0#0" -n 500 -l 2 -a -s 212 >> na_tn_01.gam
vg pack -x na_tn_ap.gfa -g na_tn_01.gam -o na_tn_01.pack
vg call na_tn_ap.gfa -k na_tn_01.pack --top-down -a -P gref_x 2>/dev/null > na_tn_01.vcf

# Count variant lines (should be 5: all nesting levels emitted with -a)
NA_TN_01_COUNT=$(grep -v "^#" na_tn_01.vcf | wc -l | tr -d ' ')
is "$NA_TN_01_COUNT" "5" "--top-down -a: triple_nested 0/1 emits all 5 nesting levels"

# Nested snarls (LV > 0) should have missing allele (.) for the spanning ref
NA_TN_01_NESTED_MISSING=$(grep -v "^#" na_tn_01.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/ {print $10}' | cut -d: -f1 | grep -c "\.")
NA_TN_01_NESTED_COUNT=$(grep -v "^#" na_tn_01.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/' | wc -l | tr -d ' ')
is "$NA_TN_01_NESTED_MISSING" "$NA_TN_01_NESTED_COUNT" "--top-down -a: triple_nested 0/1 all nested snarls have missing allele (.)"

rm -f na_tn_ap.gfa na_tn_01.gam na_tn_01.pack na_tn_01.vcf

# =============================================================================
# -A (all-snarls) flag tests
# Verify that -A flag:
# 1. Includes LV/PS header tags in VCF output
# 2. Calls all snarls including nested ones (each independently)
# 3. Produces consistent results
# =============================================================================

# Test: -A flag includes LV and PS header lines
vg construct -r small/x.fa -v small/x.vcf.gz -a > all_snarls_test.vg
vg sim -x all_snarls_test.vg -n 200 -l 30 -a -s 300 > all_snarls_test.gam
vg pack -x all_snarls_test.vg -g all_snarls_test.gam -o all_snarls_test.pack
vg call all_snarls_test.vg -k all_snarls_test.pack -A > all_snarls_test.vcf

# Check for LV header
AS_HAS_LV_HEADER=$(grep -c "##INFO=<ID=LV" all_snarls_test.vcf)
is "$AS_HAS_LV_HEADER" "1" "-A flag: VCF includes LV header line"

# Check for PS header
AS_HAS_PS_HEADER=$(grep -c "##INFO=<ID=PS" all_snarls_test.vcf)
is "$AS_HAS_PS_HEADER" "1" "-A flag: VCF includes PS header line"

# Check that variants have LV tags
AS_VARIANT_COUNT=$(grep -v "^#" all_snarls_test.vcf | wc -l | tr -d ' ')
AS_LV_COUNT=$(grep -v "^#" all_snarls_test.vcf | grep -c "LV=")
is "$AS_LV_COUNT" "$AS_VARIANT_COUNT" "-A flag: all variants have LV tag"

rm -f all_snarls_test.vg all_snarls_test.gam all_snarls_test.pack all_snarls_test.vcf

# Test: -A flag on nested graph produces variants at all nesting levels
vg view -Fv nesting/nested_snp_in_del.gfa > as_nested.vg
vg sim -x as_nested.vg -m a -n 100 -l 2 -a -s 301 > as_nested.gam
vg pack -x as_nested.vg -g as_nested.gam -o as_nested.pack
vg call as_nested.vg -k as_nested.pack -A -p x > as_nested.vcf 2>/dev/null

# Should produce variants at both nesting levels
AS_NESTED_COUNT=$(grep -v "^#" as_nested.vcf | wc -l | tr -d ' ')
is "$AS_NESTED_COUNT" "2" "-A flag: nested graph produces both top-level and nested variants"

# Verify LV tags present
AS_NESTED_LV=$(grep -v "^#" as_nested.vcf | grep -c "LV=")
is "$AS_NESTED_LV" "2" "-A flag: nested variants have LV tags"

# Verify LV=0 exists (top-level)
AS_NESTED_LV0=$(grep -v "^#" as_nested.vcf | grep -c "LV=0")
is "$AS_NESTED_LV0" "1" "-A flag: has top-level variant (LV=0)"

# Verify LV=1 exists (nested)
AS_NESTED_LV1=$(grep -v "^#" as_nested.vcf | grep -c "LV=1")
is "$AS_NESTED_LV1" "1" "-A flag: has nested variant (LV=1)"

# Verify nested variant has PS tag pointing to parent
AS_NESTED_PS=$(grep -v "^#" as_nested.vcf | awk -F'\t' '$8 ~ /LV=1/ && $8 ~ /PS=/' | wc -l | tr -d ' ')
is "$AS_NESTED_PS" "1" "-A flag: nested variant has PS tag"

rm -f as_nested.vg as_nested.gam as_nested.pack as_nested.vcf

# Test: -A flag on triple nested graph with gref paths
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/triple_nested.gfa > as_triple.gfa 2>/dev/null
vg sim -x as_triple.gfa -P "a#1#y0#0" -n 200 -l 2 -a -s 302 > as_triple.gam
vg sim -x as_triple.gfa -P "a#2#y1#0" -n 200 -l 2 -a -s 303 >> as_triple.gam
vg pack -x as_triple.gfa -g as_triple.gam -o as_triple.pack
vg call as_triple.gfa -k as_triple.pack -A -P gref_x > as_triple.vcf 2>/dev/null

# Should produce variants at multiple nesting levels
AS_TRIPLE_COUNT=$(grep -v "^#" as_triple.vcf | wc -l | tr -d ' ')
AS_TRIPLE_HAS_VARIANTS=$(if [ "$AS_TRIPLE_COUNT" -ge 3 ]; then echo "1"; else echo "0"; fi)
is "$AS_TRIPLE_HAS_VARIANTS" "1" "-A flag: triple nested produces at least 3 variants"

# Verify all variants have LV tags
AS_TRIPLE_LV=$(grep -v "^#" as_triple.vcf | grep -c "LV=")
is "$AS_TRIPLE_LV" "$AS_TRIPLE_COUNT" "-A flag: all triple nested variants have LV tags"

# Verify PS tags on nested variants (LV > 0)
AS_TRIPLE_NESTED=$(grep -v "^#" as_triple.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/' | wc -l | tr -d ' ')
AS_TRIPLE_NESTED_PS=$(grep -v "^#" as_triple.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/ && $8 ~ /PS=/' | wc -l | tr -d ' ')
is "$AS_TRIPLE_NESTED_PS" "$AS_TRIPLE_NESTED" "-A flag: all nested variants (LV>0) have PS tags"

rm -f as_triple.gfa as_triple.gam as_triple.pack as_triple.vcf

# =============================================================================
# RC, RS, RD tag tests (reference coordinate tags for nested snarls)
# =============================================================================

# Test: RC, RS, RD headers are present
vg paths --compute-gref -Q x --min-gref-len 1 -x nesting/triple_nested.gfa > rc_test.gfa 2>/dev/null
vg sim -x rc_test.gfa -P "a#1#y0#0" -n 100 -l 2 -a -s 400 > rc_test.gam 2>/dev/null
vg sim -x rc_test.gfa -P "a#2#y1#0" -n 100 -l 2 -a -s 401 >> rc_test.gam 2>/dev/null
vg pack -x rc_test.gfa -g rc_test.gam -o rc_test.pack 2>/dev/null
vg call rc_test.gfa -k rc_test.pack --top-down -P gref_x > rc_test.vcf 2>/dev/null

# Check for RC, RS, RD headers
RC_HEADER=$(grep -c "##INFO=<ID=RC" rc_test.vcf)
is "$RC_HEADER" "1" "RC header is present in VCF"

RS_HEADER=$(grep -c "##INFO=<ID=RS" rc_test.vcf)
is "$RS_HEADER" "1" "RS header is present in VCF"

RD_HEADER=$(grep -c "##INFO=<ID=RD" rc_test.vcf)
is "$RD_HEADER" "1" "RD header is present in VCF"

# Check that all variants have RC, RS, RD tags
RC_COUNT=$(grep -v "^#" rc_test.vcf | wc -l | tr -d ' ')
RC_TAG_COUNT=$(grep -v "^#" rc_test.vcf | grep -c "RC=")
is "$RC_TAG_COUNT" "$RC_COUNT" "All variants have RC tag"

RS_TAG_COUNT=$(grep -v "^#" rc_test.vcf | grep -c "RS=")
is "$RS_TAG_COUNT" "$RC_COUNT" "All variants have RS tag"

RD_TAG_COUNT=$(grep -v "^#" rc_test.vcf | grep -c "RD=")
is "$RD_TAG_COUNT" "$RC_COUNT" "All variants have RD tag"

# Check that top-level variant has RC pointing to its own contig
TOP_RC=$(grep -v "^#" rc_test.vcf | awk -F'\t' '$8 ~ /LV=0/ && $8 ~ /CH=0/' | grep -o "RC=[^;]*" | cut -d= -f2)
TOP_CHROM=$(grep -v "^#" rc_test.vcf | awk -F'\t' '$8 ~ /LV=0/ && $8 ~ /CH=0/ {print $1}')
is "$TOP_RC" "$TOP_CHROM" "Top-level variant RC equals its own CHROM"

# Check that nested variants point to top-level's coordinates
# All nested variants should have RC=gref_x (the top-level reference)
NESTED_RC_X=$(grep -v "^#" rc_test.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/' | grep -c "RC=gref_x")
NESTED_COUNT=$(grep -v "^#" rc_test.vcf | awk -F'\t' '$8 ~ /LV=[1-9]/' | wc -l | tr -d ' ')
is "$NESTED_RC_X" "$NESTED_COUNT" "All nested variants have RC=x (top-level contig)"

rm -f rc_test.gfa rc_test.gam rc_test.pack rc_test.vcf

# Same case as in 26_deconstruct.t: a gref fragment whose enclosing snarl produces no record, so
# there is no ancestor in the VCF to take RC/RS/RD from.  vg call reaches it less often than
# deconstruct does, because it builds traversals from the graph rather than from the embedded
# paths, so the parent usually has something to report -- here support is given only along the
# island, which leaves the parent with no alt.  Both tools have to answer with the reference
# coordinate rather than the record's own gref contig.
vg paths --compute-gref --min-gref-len 1 -x nesting/gref_island_no_parent_record.gfa -Q REF > island_call.pg
vg paths -x island_call.pg -X -Q SAMP > island_call.gam
vg pack -x island_call.pg -g island_call.gam -o island_call.pack
vg call island_call.pg -k island_call.pack -A -p gref_REF#0#chr1 -p gref_REF#0#chr1_1_alt -p gref_REF#0#chr1_2_alt > island_call.vcf 2>/dev/null
# CH=1, not 0: this branch takes CH as the greater of the in-VCF ancestor hops and the record's own
# gref contig level.  Counting only emitted ancestors put a record whose parent produced no line at
# CH=0 -- indistinguishable from one on the linear reference -- which on a gref-covered chr20 was
# 29,843 of 41,669 off-reference records and made the documented `bcftools view -i 'INFO/CH==1'`
# filter select a quarter of what it should.  The island is one coordinate-system step out, and now
# says so.  LV=0 is unchanged: it is still the level within the record's own contig.
is "$(grep -v "^#" island_call.vcf | awk '$8 ~ /LV=0/ && $8 ~ /CH=1/ {print $1}')" "chr1_1_alt" "call: the island record is one contig hop out and has no ancestor in the VCF"
is $(grep -v "^#" island_call.vcf | grep -c "RC=chr1;") 1 "call: a suppressed parent still gives its child a reference coordinate"
is $(grep -v "^#" island_call.vcf | grep -c "RC=chr1_1_alt") 0 "call: no record names its own gref contig as its reference"

rm -f island_call.pg island_call.gam island_call.pack island_call.vcf

# Reads choose the read-likelihood path, so --read-likelihood changes nothing, with read consensus
# as without it.
RCN1=CCTAGGCTTAGGACCTGATCGGATCCAGTATTGACCAGTT; RCN4=GGCATTAGCCTTAGACCGATCAGGACTTAC
RCN7=AACCGGTTACGTTGCAATCGTGCAAGTCCA; RCN10=GGATCCTAGCATTCGGATCCAAGTTCCAGATTCAGGCATA
RCNOVEL=TGCATGCAAGTCGATCGGATTACAGCTAGCTAGGATCCATGCAATGCCGTAAGCTTGCAT
{
  printf 'H\tVN:Z:1.1\n'
  printf 'S\t1\t%s\nS\t2\tA\nS\t3\tT\nS\t4\t%s\nS\t5\tC\nS\t6\tG\nS\t7\t%s\nS\t8\tA\nS\t9\tC\nS\t10\t%s\n' \
    $RCN1 $RCN4 $RCN7 $RCN10
  printf 'L\t1\t+\t2\t+\t0M\nL\t1\t+\t3\t+\t0M\nL\t2\t+\t4\t+\t0M\nL\t3\t+\t4\t+\t0M\n'
  printf 'L\t4\t+\t5\t+\t0M\nL\t4\t+\t6\t+\t0M\nL\t5\t+\t7\t+\t0M\nL\t6\t+\t7\t+\t0M\n'
  printf 'L\t7\t+\t8\t+\t0M\nL\t7\t+\t9\t+\t0M\nL\t8\t+\t10\t+\t0M\nL\t9\t+\t10\t+\t0M\n'
  printf 'P\tGRCh#0#chr1\t1+,2+,4+,5+,7+,8+,10+\t*\n'
  printf 'W\tp1\t0\tchr1\t0\t143\t>1>2>4>5>7>8>10\n'
  printf 'W\tp1\t1\tchr1\t0\t143\t>1>3>4>6>7>9>10\n'
  printf 'W\tp2\t0\tchr1\t0\t143\t>1>2>4>5>7>8>10\n'
  printf 'W\tp2\t1\tchr1\t0\t143\t>1>3>4>5>7>9>10\n'
} > rcn.gfa
vg gbwt -G rcn.gfa --gbz-format -g rcn.gbz --set-reference GRCh 2>/dev/null
rcn_match() { printf '{"position":{"node_id":"%s"},"edit":[{"from_length":%s,"to_length":%s}]}' $1 $2 $2; }
for i in 1 2 3 4 5 6 7 8 9 10 11 12; do
  printf '{"name":"x%s","mapping_quality":60,"sequence":"%sA%sC%sA%s","path":{"mapping":[%s,%s,%s,%s,%s,%s,%s]}}\n' \
    $i $RCN1 $RCN4 $RCN7 $RCN10 "$(rcn_match 1 40)" "$(rcn_match 2 1)" "$(rcn_match 4 30)" \
    "$(rcn_match 5 1)" "$(rcn_match 7 30)" "$(rcn_match 8 1)" "$(rcn_match 10 40)"
  printf '{"name":"y%s","mapping_quality":60,"sequence":"%sT%s%s%sC%s","path":{"mapping":[%s,%s,{"position":{"node_id":"4"},"edit":[{"from_length":30,"to_length":30},{"to_length":60,"sequence":"%s"}]},%s,%s,%s]}}\n' \
    $i $RCN1 $RCN4 $RCNOVEL $RCN7 $RCN10 "$(rcn_match 1 40)" "$(rcn_match 3 1)" $RCNOVEL \
    "$(rcn_match 7 30)" "$(rcn_match 9 1)" "$(rcn_match 10 40)"
done > rcn.json
vg view -JaG rcn.json > rcn.gam
vg call rcn.gbz --gam rcn.gam -t 1 -s samp --read-consensus 2>/dev/null > rcn.implied.vcf
vg call rcn.gbz --read-likelihood --gam rcn.gam -t 1 -s samp --read-consensus 2>/dev/null > rcn.explicit.vcf
is "$(cmp -s rcn.implied.vcf rcn.explicit.vcf && grep -vc '^#' rcn.explicit.vcf)" "2" \
   "call: --read-consensus gives the same calls with and without --read-likelihood"
rm -f rcn.gfa rcn.gbz rcn.json rcn.gam rcn.implied.vcf rcn.explicit.vcf
