#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

export LC_ALL="C" # force a consistent sort order 

plan tests 145

vg construct -r small/x.fa -v small/x.vcf.gz -a > x.vg
vg construct -r small/x.fa -v small/x.vcf.gz > x2.vg
vg index -x x.xg x.vg
vg gbwt -v small/x.vcf.gz -o x.gbwt -x x.vg

# List path/thread names from various input formats
is "$(vg paths --list -v x2.vg)" "x" "path listing works from vg"
is "$(vg paths --list -x x.xg)" "x" "path listing works from XG"
is "$(vg paths --list -x x.xg -G)" "x" "generic path listing works from XG"
is $(vg paths --list -g x.gbwt | wc -l) 2 "thread listing works from GBWT"
is $(vg paths --list -g x.gbwt -H | wc -l) 2 "haplotype thread listing works from GBWT"

# Select threads by name
is $(vg paths --list -Q "1#0#x#" -g x.gbwt | wc -l) 1 "thread selection by name prefix works correctly"
is $(vg paths --list -S 1 -g x.gbwt | wc -l) 2 "thread selection by sample name works correctly"
vg paths --list -S 2 -g x.gbwt > out.txt 2> err.txt
is $(cat out.txt | wc -l) 0 "no threads are reported for invalid samples"
is $(grep "no matching" err.txt | wc -l) 1 "warning provided when 0 threads are matched"

# Exclude sample from selection
is $(vg paths --list -g x.gbwt --exclude-sample 1 2>/dev/null | wc -l) 0 "excluding sample removes all matching threads from GBWT listing"
is $(vg paths --list -g x.gbwt --exclude-sample nonexistent | wc -l) 2 "excluding nonexistent sample has no effect on GBWT listing"
is $(vg paths --list -Q "1#0#x#" -g x.gbwt --exclude-sample 1 2>/dev/null | wc -l) 0 "exclude-sample combined with -Q prefix selection works"
is $(vg paths --list -x x.xg --exclude-sample nonexistent | wc -l) 1 "excluding nonexistent sample has no effect on graph path listing"

# Extract threads as alignments
is $(vg paths -x x.xg -g x.gbwt -X | vg view -a -  | wc -l) 2 "vg paths may be used to extract threads"

# Extract threads as GAF alignments
is $(vg paths -x x.xg -g x.gbwt -A | grep -v "^@" | wc -l) 2 "vg paths may be used to extract threads as GAF"

# Extract paths as fasta
vg paths -x x.xg -Q x -F > x_from_xg.fa
diff x_from_xg.fa small/x.fa
is $? 0 "Fasta extracted from xg is the same as the input fasta"
vg paths -v x.vg -Q x -F > x_from_vg.fa
diff x_from_vg.fa small/x.fa
is $? 0 "Fasta extracted from vg is the same as the input fasta"
is $(vg paths -x x.xg -g x.gbwt -F | wc -l) 28 "Fasta extracted from threads has correct number of lines"
vg paths --paths-by fakename -v x.vg -F > out.txt 2> err.txt
is $(cat out.txt | wc -l) 0 "no paths are reported for invalid path name"
is $(grep "no matching" err.txt | wc -l) 1 "warning provided when 0 paths are matched"

touch empty.fa
vg construct -r empty.fa > empty.vg
vg gbwt --index-paths -x empty.vg -o empty.gbwt

vg paths --list -g empty.gbwt 2> err.txt
is $? 1 "vg paths exits with error when no paths are found"
is $(grep "does not contain" err.txt | wc -l) 1 "useful error provided when no paths are found in gbwt"

vg paths --list -x empty.vg 2> err.txt
is $? 1 "vg paths exits with error when no paths are found"
is $(grep "does not contain" err.txt | wc -l) 1 "useful error provided when no paths are found in vg"

is $(vg paths -v msgas/s.vg -r -Q s1 | vg view - | grep ^P | cut -f 3 | sort | uniq | wc -l) 1 "a single path may be retained"

is $(vg paths -v msgas/s.vg -r -Q s1 | vg view - | grep -v ^P | md5sum | cut -f 1 -d\ ) $(vg view msgas/s.vg | grep -v ^P | md5sum | cut -f 1 -d\ ) "path filtering does not modify the graph"

is $(vg construct -a -r tiny/tiny.fa -v tiny/tiny.vcf.gz | vg paths -d -a -v - | vg paths -L -v - | wc -l) 1 "alt allele paths can be dropped"

rm -f x.xg x.gbwt x.vg x2.vg x_from_xg.fa x_from_vg.fa

is $(vg paths -cv msgas/q.vg | awk '{print NF; exit}') 4 "vg path coverage has correct number of columns"
is $(vg paths -cv msgas/q.vg | wc -l) 4 "vg path coverage has correct number of rows"

# note: coverage doesn't include cycles at moment, so s2 path will not have full length
vg paths -Q s2 -v msgas/q.vg -d | vg paths -cv - | grep -v ^Path | awk '{print $1 "\t" $2}' > q.cov.len
vg paths -Q s2 -v msgas/q.vg -d | vg paths -Ev - > q.len
is $(cat q.len | wc -l) 2 "vg paths found correct number of lengths"
diff q.cov.len q.len
is $? 0 "vg path coverage reports correct lengths in first column"

rm -f q.cov.len q.len

# redundant paths are x2,x3,x4,x5 but not x1
vg paths -x graphs/path_norm_test.gfa -n -Q x2 > norm_x2.gfa
vg validate norm_x2.gfa
is $? 0 "path normalizer produces valid graph"

vg paths -x graphs/path_norm_test.gfa -F | sort > original.fa
vg paths -x norm_x2.gfa -F | sort > norm_x2.fa
diff original.fa norm_x2.fa
is $? 0 "path normalizer doesnt alter path sequences"

grep x2 norm_x2.gfa | awk '{print $3}' > x2.path
grep x2 norm_x2.gfa | awk '{print $3}' >> x2.path
grep x3 norm_x2.gfa | awk '{print $3}'> x2.norm.path
grep x5 norm_x2.gfa | awk '{print $3}' >> x2.norm.path
diff x2.path x2.norm.path
is $? 0 "path normalizer correctly snapped all equivalent paths to x2"

rm -f norm_x2.gfa original.fa norm_x2.fa x2.path x2.norm.path

vg paths -x graphs/path_norm_test.gfa -n -Q x4 > norm_x4.gfa
vg validate norm_x4.gfa
is $? 0 "path normalizer produces valid graph"

vg paths -x graphs/path_norm_test.gfa -F | sort > original.fa
vg paths -x norm_x4.gfa -F | sort > norm_x4.fa
diff original.fa norm_x4.fa
is $? 0 "path normalizer doesn't alter path sequences"

# note: x3 is x4 in reverse, so we key on that
grep x3 norm_x4.gfa | awk '{print $3}' > x4.path
grep x3 norm_x4.gfa | awk '{print $3}' >> x4.path
grep x3 norm_x4.gfa | awk '{print $3}'> x4.norm.path
grep x5 norm_x4.gfa | awk '{print $3}' >> x4.norm.path
diff x4.path x4.norm.path
is $? 0 "path normalizer correctly snapped all equivalent paths to x4"

vg convert --gfa-in graphs/named_with_walk.gfa > x.pg
vg gbwt --index-paths -x x.pg -o x.gbwt
vg gbwt --gbz-format -x x.pg x.gbwt -g x.gbz
vg paths --list -x x.gbz >out.txt

is "${?}" "0" "vg paths can list paths from a GBZ with only haplotypes"
is "$(cat out.txt | wc -l)" "1" "vg paths sees the haplotype path in a GBZ with only haplotypes"
diff <(vg paths -x tiny/tiny.gfa -F | sort) <(vg paths -x tiny/tiny.gfaz -F | sort)
is "${?}" "0" "vg paths emits matching path FASTA for equivalent GFA and GFAZ inputs"

rm -f norm_x4.gfa original.fa norm_x4.fa x4.path x4.norm.path out.txt err.txt
rm -f empty.vg empty.gbwt empty.fa

# Gref (graph reference path) computation tests
vg paths -x nesting/nested_snp_in_ins.gfa -Q x --compute-gref --min-gref-len 1 > gref_test.vg
vg validate gref_test.vg
is $? 0 "gref computation produces valid graph"

is $(vg paths -x gref_test.vg -L | grep "_alt$" | wc -l) 2 "gref computation creates expected number of gref paths"

is $(vg paths -x gref_test.vg -L | grep "^x$" | wc -l) 1 "original reference path is preserved after gref computation"

is $(vg paths -x gref_test.vg -L | grep -c "^gref_x$") 1 "reference path is copied into the gref namespace"

# Test gref naming convention matches pattern gref_x_{N}_alt
is $(vg paths -x gref_test.vg -L | grep -E "^gref_x_[0-9]+_alt$" | wc -l) 2 "gref paths follow naming convention gref_{path}_{N}_alt"

# --exclude-sample keeps a sample's paths out of the gref cover's sources, though not out of the graph
printf "S\t1\tAAAA\nS\t2\tCC\nS\t3\tGG\nS\t4\tTTTT\nS\t5\tGGGG\n" > gref-ex.gfa
for e in "1 2" "1 3" "1 5" "2 4" "3 4" "5 4"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> gref-ex.gfa
printf "P\tx\t1+,2+,4+\t*\nP\ta#1#ctg\t1+,3+,4+\t*\nP\tmg#0#s1\t1+,5+,4+\t*\n" >> gref-ex.gfa
vg paths -x gref-ex.gfa -Q x --compute-gref --min-gref-len 1 --exclude-sample mg --gref-segs gref-ex.tsv > gref-ex.vg 2> /dev/null
is "$(vg paths -x gref-ex.vg -L | grep -c '_alt$')" "1" "--exclude-sample leaves a node only that sample covers out of the gref"
is "$(vg paths -x gref-ex.vg -L | grep -c '^mg#')" "1" "--exclude-sample leaves the sample's paths in the graph"
is "$(grep -v '^#' gref-ex.tsv | cut -f 1)" "a#1#ctg" "--exclude-sample takes the gref fragments from the other samples only"
rm -f gref-ex.gfa gref-ex.vg gref-ex.tsv

# In two_sample_alts.gfa node 4 is SAMPLEA's alone, node 5 is SAMPLEB's alone, and both
# samples visit node 6.  Each of these off-reference nodes becomes a fragment of its own.
vg paths -x nesting/two_sample_alts.gfa -Q CHM13 --compute-gref --min-gref-len 1 --exclude-sample SAMPLEB --gref-segs excl_one.segs > excl_one.vg
is "$(vg paths -x excl_one.vg -L | grep -c '_alt$')" "2" "--exclude-sample drops the node only that sample visits and keeps the node another sample visits too"
is "$(grep -v '^#' excl_one.segs | cut -f 1 | sort -u)" "SAMPLEA#1#chr1" "the fragments left after --exclude-sample come from the other sample"
vg paths -x nesting/two_sample_alts.gfa -Q CHM13 --compute-gref --min-gref-len 1 --exclude-sample SAMPLEB --exclude-sample SAMPLEA > excl_both.vg
is "$(vg paths -x excl_both.vg -L | grep -c '_alt$')" "0" "--exclude-sample can be repeated to keep several samples out of the gref cover"
is "$(vg paths -x nesting/two_sample_alts.gfa -L --exclude-sample SAMPLEA --exclude-sample SAMPLEB)" "CHM13#0#chr1" "--exclude-sample can be repeated to exclude several samples from a listing"
is "$(vg paths -x nesting/two_sample_alts.gfa -Q CHM13 --compute-gref --min-gref-len 1 --exclude-sample SAMPLEB --exclude-sample SAMPLEC 2>&1 > /dev/null | grep -o -- '--exclude-sample .* matches no path')" "--exclude-sample SAMPLEC matches no path" "--exclude-sample warns about a sample with no paths, and only about that one"
vg paths -x nesting/two_sample_alts.gfa -L --exclude-sample "" > /dev/null 2>&1
is $? 1 "--exclude-sample refuses an empty sample name"
rm -f excl_one.vg excl_one.segs excl_both.vg

# Test with triple_nested.gfa which has more complex structure
vg paths -x nesting/triple_nested.gfa -Q x --compute-gref --min-gref-len 1 > triple_gref.vg
vg validate triple_gref.vg
is $? 0 "gref computation works on complex nested structure"

is $(vg paths -x triple_gref.vg -L | grep "_alt$" | wc -l) 2 "correct number of gref paths for triple nested graph"

# Test minimum length filter
vg paths -x nesting/triple_nested.gfa -Q x --compute-gref --min-gref-len 100 > triple_gref_long.vg
is $(vg paths -x triple_gref_long.vg -L | grep "_alt$" | wc -l) 0 "min-gref-len filters out short fragments"

# The cover of cross_path_merge.gfa has two fragments: nodes 2,3,4,9 (20 bp) from a#3#y2,
# which is kept, and nodes 5,6,7 (12 bp) from a#2#y1, which is too short.
is "$(vg paths -x nesting/cross_path_merge.gfa -Q x --compute-gref --min-gref-len 13 --progress 2>&1 > /dev/null | grep -c 'Length filter (min 13 bp): dropped 1 fragments (3 nodes, 12 bp)')" "1" "progress output counts what min-gref-len drops"

# Test second pass coverage of dangling nodes (nodes outside snarls but on haplotype paths)
vg paths -x nesting/dangling_node.gfa -Q x --compute-gref --min-gref-len 1 > dangling_gref.vg
vg validate dangling_gref.vg
is $? 0 "gref computation handles dangling nodes outside snarls"

is $(vg paths -x dangling_gref.vg -L | grep "_alt$" | wc -l) 2 "gref second pass covers dangling nodes"

# Verify the dangling node (node 5, 8bp) is covered by checking gref path lengths include 8bp
# Note: use -E with grep instead of -Q since gref paths are filtered from prefix matching
is $(vg paths -x dangling_gref.vg -E | grep "_alt" | awk '{sum+=$2} END {print sum}') 12 "gref paths cover both snarl node and dangling node"

# Test --gref-segs option for writing segment table
vg paths -x nesting/nested_snp_in_ins.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs gref_test.segs > gref_segs_test.vg
is $? 0 "gref-segs option produces no error"

is $(grep -vc "^#" gref_test.segs) 2 "gref-segs produces correct number of lines"

is $(cut -f4 gref_test.segs | grep -cE "^gref_x_[0-9]+_alt$") 2 "gref-segs contains gref path names"

is $(grep -v "^#" gref_test.segs | cut -f1 | grep -c "#") 2 "gref-segs contains source path names with metadata"

is $(cut -f7 gref_test.segs | grep -c "^x$") 2 "gref-segs contains reference path name"

# Test that gref-segs requires compute-gref
vg paths -x nesting/nested_snp_in_ins.gfa -Q x -L --gref-segs gref_test.segs 2>&1 | grep -q "requires --compute-gref"
is $? 0 "gref-segs requires compute-gref option"

# The gref namespace is a convention, not an option: --compute-gref always writes it
vg paths -x nesting/nested_snp_in_ins.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs gref_sample_test.segs > gref_sample_test.vg
is $(grep -v "^#" gref_sample_test.segs | cut -f4 | grep -c "^gref_") 2 "gref-segs names are all in the gref namespace"

is $(vg paths -x gref_sample_test.vg -L | grep -c "^gref_") 3 "compute-gref writes the base copy and its fragments together"

# Test cross-path interval merging (left merge: new interval absorbs previous from different path)
vg paths -x nesting/cross_path_merge.gfa -Q x --compute-gref --min-gref-len 1 > cross_merge_test.vg
vg validate cross_merge_test.vg
is $? 0 "cross-path merge: gref computation produces valid graph"

# Cross-path merge should combine snarl interval [2,3,4] + dangling [9] into one path on hap3
# Without merging: 3 gref paths. With merging: 2 gref paths.
is $(vg paths -x cross_merge_test.vg -L | grep "_alt$" | wc -l) 2 "cross-path left merge reduces gref path count"

# Test cross-path interval merging (right merge: new interval absorbs following from different path)
vg paths -x nesting/cross_path_merge_right.gfa -Q x --compute-gref --min-gref-len 1 > cross_merge_right_test.vg
vg validate cross_merge_right_test.vg
is $? 0 "cross-path right merge: gref computation produces valid graph"

# Cross-path merge should combine dangling [9] + snarl interval [2,3,4] into one path on hap3
is $(vg paths -x cross_merge_right_test.vg -L | grep "_alt$" | wc -l) 2 "cross-path right merge reduces gref path count"

# A haplotype that walks the whole reference path with extra sequence before it must not
# be able to swallow the rank-0 reference interval during cross-path merging.  When it
# did, the reference slot was taken over by the haplotype: fragments got named after it
# (a#1#y0#0_1_alt) and the extra sequence lost its cover entirely.
vg paths -x nesting/hap_extends_ref_start.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs ref_start.segs > ref_start_test.vg
vg validate ref_start_test.vg
is $? 0 "haplotype extending past reference start: gref computation produces valid graph"

is $(vg paths -x ref_start_test.vg -L | grep "_alt$" | wc -l) 2 "haplotype extending past reference start covers both off-reference nodes"

is $(vg paths -x ref_start_test.vg -L | grep -cE "^gref_x_[0-9]+_alt$") 2 "gref paths stay named after the reference, not the haplotype that spans it"

is "$(vg paths -x ref_start_test.vg -E | grep "_alt" | awk '{sum+=$2} END {print sum+0}')" "16" "gref cover includes the sequence before the reference start"

is $(cut -f7 ref_start.segs | grep -c "^x$") 2 "gref-segs reference column stays on the reference path"

# Same, with the extra sequence after the reference path's last node (the other merge branch)
vg paths -x nesting/hap_extends_ref_end.gfa -Q x --compute-gref --min-gref-len 1 > ref_end_test.vg
vg validate ref_end_test.vg
is $? 0 "haplotype extending past reference end: gref computation produces valid graph"

is $(vg paths -x ref_end_test.vg -L | grep "_alt$" | wc -l) 2 "haplotype extending past reference end covers both off-reference nodes"

is $(vg paths -x ref_end_test.vg -L | grep -cE "^gref_x_[0-9]+_alt$") 2 "gref paths after reference end stay named after the reference"

# 16bp = the two off-reference nodes only.  A gref path that had absorbed the reference
# interval would span it too and come to 24bp.
is "$(vg paths -x ref_end_test.vg -E | grep "_alt" | awk '{sum+=$2} END {print sum+0}')" "16" "gref paths do not absorb the reference path itself"

# Intervals that abut across an orientation flip must not be merged: the result would be a
# mixed-orientation interval, which apply() and write_gref_segments() both skip, silently
# dropping sequence that the cover still counts as covered.
vg paths -x nesting/orientation_flip.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs flip.segs > flip_test.vg
vg validate flip_test.vg
is $? 0 "orientation flip: gref computation produces valid graph"

is $(vg paths -x flip_test.vg -L | grep "_alt$" | wc -l) 2 "intervals on either side of an orientation flip are kept separate"

is "$(vg paths -x flip_test.vg -E | grep "_alt" | awk '{sum+=$2} END {print sum+0}')" "32" "no sequence is dropped at an orientation flip"

is $(grep -vc "^#" flip.segs) 2 "gref-segs describes every emitted fragment at an orientation flip"

# Fragments in a component with no reference path get named after their source path.  The
# name still has to be a valid path name: the "_{N}_alt" suffix must land on the locus, not
# after a phase block, or the result parses as GENERIC with a '#' inside the locus and drops
# out of the gref sample entirely.
vg paths -x nesting/unanchored_component.gfa -Q GRCh38 --compute-gref --min-gref-len 1 --gref-segs unanchored.segs > unanchored_test.vg
vg validate unanchored_test.vg
is $? 0 "reference-disconnected component: gref computation produces valid graph"

is $(vg paths -x unanchored_test.vg -M | grep "_alt" | cut -f2 | sort -u) "REFERENCE" "gref paths in a reference-disconnected component are still reference sense"

is $(vg paths -x unanchored_test.vg -M | grep "_alt" | cut -f5 | grep -c "#") 0 "gref path names never leave a separator inside the locus"

is $(vg paths -x unanchored_test.vg -S gref_GRCh38 -L | wc -l) 2 "the anchored fragment and its base copy share the reference's gref sample"

is $(vg paths -x unanchored_test.vg -L | grep -cE "^gref_HG[12]#1#ctgZ_[0-9]+_alt$") 2 "fragments with no reference to reach are namespaced under the path they came from"

diff <(grep -v "^#" unanchored.segs | cut -f4 | sort) <(vg paths -x unanchored_test.vg -L | grep "_alt" | sort)
is $? 0 "gref-segs names match the gref paths that were created"

rm -f unanchored_test.vg unanchored.segs

# A top-level snarl whose two bounds are on DIFFERENT reference contigs.  Both bounds are
# reference nodes, so requiring merely "anchored on the reference" would accept it; only the
# same-contig requirement rejects it.  Sequence inside such a snarl has no well-defined
# containing contig, so it is withheld from the cover rather than assigned to one arbitrarily.
# Observed for real on chrOther-v2.1, where unplaced contigs are joined through shared rDNA
# and segmental duplication (GL000220/KI270733, the two chr17 randoms).
vg paths -x nesting/bridged_ref_contigs.gfa -Q GRCh38 --compute-gref --min-gref-len 1 > bridged_test.vg 2> bridged.err
is $? 0 "a snarl bridging two reference contigs does not abort the cover"

is $(grep -c "bridge two reference contigs" bridged.err) 1 "the bridging snarl is reported"

is $(grep -c "GRCh38#0#chrB#0 .. GRCh38#0#chrA#0" bridged.err) 1 "the warning names both contigs it bridges"

# Would be 1 if the sequence were covered anyway, so this fails if enforcement stops working.
is $(vg paths -x bridged_test.vg -L | grep -c "_alt$") 0 "sequence inside a bridging snarl is withheld from the cover"

rm -f bridged_test.vg bridged.err

# A reference contig whose gref copy would itself be a fragment name.  apply() and
# write_gref_segments() used to each scan for the highest existing gref index, on opposite
# sides of copy_base_paths_to_gref(), so the segments table named the base copy while the
# graph held the fragment under a different name.  Both scans are gone; this is refused up
# front instead.
vg paths -x nesting/gref_name_collision.gfa -Q CHM13 --compute-gref --min-gref-len 1 > collision_test.vg 2> collision.err
is $? 1 "a reference contig named like a gref fragment is refused"

is $(grep -c "would be copied to gref_CHM13#0#chr1_1_alt" collision.err) 1 "the error names the colliding gref path"

rm -f collision_test.vg collision.err

# The same collision on a subranged reference, whose copy name does not end in _alt.
sed 's/chr1_1_alt/chr1_1_alt[100-200]/' nesting/gref_name_collision.gfa > collision_subrange.gfa
vg paths -x collision_subrange.gfa -Q CHM13 --compute-gref --min-gref-len 1 > collision_sub.vg 2> collision_sub.err
is $? 1 "a subranged reference contig named like a gref fragment is refused"

is $(grep -c "would be copied to gref_CHM13#0#chr1_1_alt\[100-200\]" collision_sub.err) 1 "the error names the subranged gref copy"

rm -f collision_subrange.gfa collision_sub.vg collision_sub.err

# A PanSN reference read from a GFA without an RS header comes in as haplotype sense, so its
# name carries a phase block (GRCh38#0#chr1#0) that must not survive into the gref name.
vg paths -x nesting/haplotype_sense_ref.gfa -Q GRCh38 --compute-gref --min-gref-len 1 > hap_sense_test.vg
is $(vg paths -x hap_sense_test.vg -L | grep -c "^gref_GRCh38#0#chr1_[0-9]*_alt$") 2 "gref names off a haplotype-sense reference drop the phase block"

is $(vg paths -x hap_sense_test.vg -M | grep "_alt" | cut -f2 | sort -u) "REFERENCE" "gref paths off a haplotype-sense reference are reference sense"

# Subpaths of one contig must stay distinct in the gref namespace.  The fragment base
# name drops the subrange (the "_{N}_alt" suffix has to land on the locus), but the copy
# keeps it: collapsing the copies would publish only one subpath and silently drop the
# other one's sequence.
vg paths -x nesting/subranged_ref.gfa -Q GRCh38 --compute-gref --min-gref-len 1 > subranged_test.vg
vg validate subranged_test.vg
is $? 0 "subranged reference: gref computation produces valid graph"

is $(vg paths -x subranged_test.vg -L | grep -cE "^gref_GRCh38#0#chr1\[[0-9]+-[0-9]+\]$") 2 "each reference subpath gets its own gref copy"

is $(vg paths -x subranged_test.vg -L | grep -cE "^gref_GRCh38#0#chr1_[0-9]+_alt$") 2 "fragments off different subpaths get distinct names from the shared counter"

rm -f subranged_test.vg

# An inverted allele that another haplotype walks partly forward must still be covered in
# one piece.  Preferring a forward fragment over a longer reverse one shatters it into two
# sub-minimum pieces, and --min-gref-len then deletes both, so the sequence disappears from
# the cover entirely -- and adding a haplotype to a graph would remove sequence from it.
vg paths -x nesting/inverted_allele.gfa -Q GRCh38 --compute-gref --min-gref-len 50 > inverted_test.vg
is $(vg paths -x inverted_test.vg -L | grep -c "_alt$") 1 "an inverted allele survives the length filter as one fragment"

is "$(vg paths -x inverted_test.vg -E | grep "_alt" | cut -f2)" "60" "the whole inverted allele is covered, not just the part one haplotype walks forward"

# Same graph with no length filter: still one piece, and every gref path is nodes-forward
vg paths -x nesting/inverted_allele.gfa -Q GRCh38 --compute-gref --min-gref-len 1 > inverted_l1.vg
is $(vg convert -f inverted_l1.vg 2>/dev/null | grep -E "^[PW]" | grep "gref_" | grep -c "<") 0 "gref paths never walk a node backwards"

rm -f inverted_test.vg inverted_l1.vg

# --- Characterization tests -------------------------------------------------
# These pin gref cover behaviour that previously existed only in code, ahead of
# the interval-merging refactor (plan-gref-cover-refactor.md).  They are written
# against the current implementation and must keep passing through it.

# A cyclic reference path is a hard error, not a corrupt cover.  The cover
# requires disjoint acyclic reference paths, and a path visiting a node twice
# would give one node two rank-0 owners.
vg paths -x nesting/cyclic_ref_multiple_variants.gfa -Q x --compute-gref --min-gref-len 1 > cyclic_ref.vg 2> cyclic_ref.err
is $? 1 "a cyclic reference path is rejected rather than producing a bad cover"

is $(grep -c "disjoint acyclic reference paths" cyclic_ref.err) 1 "the cyclic reference error explains the requirement"

rm -f cyclic_ref.vg cyclic_ref.err

# Recomputing the cover on a graph that already has one must reproduce it
# exactly: clear() drops every gref path first, and gref paths are never used as
# fragment sources.  Idempotence is what makes the cover safe to recompute.
vg paths -x nesting/triple_nested.gfa -Q x --compute-gref --min-gref-len 1 > idem_1.vg
vg paths -x idem_1.vg -Q x --compute-gref --min-gref-len 1 > idem_2.vg
is $? 0 "recomputing a gref cover over an existing one succeeds"

is $(vg paths -x idem_2.vg -L | grep -c "^gref_") $(vg paths -x idem_1.vg -L | grep -c "^gref_") "recomputing the cover does not accumulate gref paths"

diff <(vg paths -x idem_1.vg -L | grep "^gref_" | sort) <(vg paths -x idem_2.vg -L | grep "^gref_" | sort)
is $? 0 "recomputing the cover reproduces the same gref path names"

diff <(vg paths -x idem_1.vg -E | grep "_alt" | cut -f2 | sort) <(vg paths -x idem_2.vg -E | grep "_alt" | cut -f2 | sort)
is $? 0 "recomputing the cover reproduces the same fragment lengths"

rm -f idem_1.vg idem_2.vg

# A node on no path at all cannot be covered -- the cover only ever emits
# substrings of existing paths.  It must warn and carry on, not crash or drop
# the rest of the cover.
vg paths -x nesting/unpathed_node.gfa -Q x --compute-gref --min-gref-len 1 > unpathed.vg 2> unpathed.err
is $? 0 "a node on no path does not stop the cover"

vg validate unpathed.vg
is $? 0 "a graph with an unpathed node still produces a valid cover"

is $(grep -c "not covered by gref paths" unpathed.err) 1 "an unpathed node is reported as uncovered"

is $(vg paths -x unpathed.vg -L | grep -c "_alt$") 1 "the pathed off-reference node is still covered"

# With a minimum length above 1 there is no warning, and the progress output is the only
# report.  The 8 bp fragment on node 2 is dropped as too short, and is not counted here.
is "$(vg paths -x nesting/unpathed_node.gfa -Q x --compute-gref --min-gref-len 9 --progress 2>&1 > /dev/null | grep -c '1 nodes (8 bp) are on no source path$')" "1" "progress output counts the sequence on no source path"

rm -f unpathed.vg unpathed.err

# One haplotype with five insertions of the same length.  The cover claims runs longest
# first, then forward before reverse, then by path name, and these five tie on all three.
# They are numbered in the order the haplotype visits them.  The check sorts the rows of
# the fragment table by where they start on the haplotype (column 2) and lists the fragment
# names (column 4).
vg paths -x nesting/equal_runs.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs equal_runs.segs > /dev/null
is "$(grep -v '^#' equal_runs.segs | sort -k2,2n | cut -f4 | tr '\n' ' ')" "gref_x_1_alt gref_x_2_alt gref_x_3_alt gref_x_4_alt gref_x_5_alt " "runs of one path that tie are numbered in path order"

# The same for the pieces of a run that another path has partly claimed.  The run of big
# over nodes 3,10,5,11,7 is 56 bp, longer than the 40 bp run of hap over nodes 2 to 8, so it
# is claimed first.  That leaves hap the four 4 bp nodes 2, 4, 6 and 8, which tie.
vg paths -x nesting/chopped_equal_runs.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs chopped_runs.segs > /dev/null
is "$(grep '^hap' chopped_runs.segs | sort -k2,2n | cut -f4 | tr '\n' ' ')" "gref_x_2_alt gref_x_3_alt gref_x_4_alt gref_x_5_alt " "pieces of one run that tie are numbered in path order"

rm -f equal_runs.segs chopped_runs.segs

# A source path may itself have a name with the _{N}_alt suffix of a fragment name.  It is
# still a source.  Only paths in the gref namespace are left out.
is "$(vg paths -x nesting/source_named_like_fragment.gfa -Q x --compute-gref --min-gref-len 1 | vg paths -x - -L | grep -c '^gref_x_1_alt$')" "1" "a path named like a gref fragment can still source a fragment"

# Cross-path merging must be refused when the two paths diverge inside the
# stretch being merged.  cross_path_merge.gfa covers the accept case; here
# a#3#y2 reaches node 9 through 5,3 while a#1#y0 reaches 3 through 2, so no fragment may
# span both routes: that would emit a path which is not a substring of any haplotype.
# Selecting longest-first takes a#3#y2's whole 5,3,9 run (16 bp) and then a#1#y0's leftover
# node 2, so the four off-reference nodes are covered in two real walks.  Name-ordered
# greedy selection used to take a#1#y0's 2,3 first and strand 5 and 9 as singletons, giving
# three.  Either way nothing is spliced; the count is what changed.
vg paths -x nesting/cross_path_merge_reject.gfa -Q x --compute-gref --min-gref-len 1 > reject_test.vg
vg validate reject_test.vg
is $? 0 "cross-path merge reject: gref computation produces valid graph"

is $(vg paths -x reject_test.vg -L | grep -c "_alt$") 2 "diverging paths are covered by whole runs, not spliced together"
# The real invariant: every fragment is a contiguous walk of one source path.  5+,3+,9+ is
# a#3#y2's own walk and 2+ is a#1#y0's remainder; a fragment holding both 2 and 5 would be
# the splice this guards against.  Pin the walks exactly -- a count of splices would pass
# vacuously if the fragments ever stopped being emitted at all.
is "$(vg convert -f reject_test.vg 2>/dev/null | grep "^P" | grep "_alt" | cut -f3 | sort | tr '\n' ' ')" "2+ 5+,3+,9+ " "each fragment is one contiguous walk of a single source path"

is "$(vg paths -x reject_test.vg -E | grep "_alt" | awk '{sum+=$2} END {print sum+0}')" "20" "refusing the merge still covers every off-reference node"

rm -f reject_test.vg

# A fragment that coalesces candidates from more than one snarl still gets one
# segment line, with reference coordinates spanning the enclosing snarl.
vg paths -x nesting/consecutive_nested.gfa -Q x --compute-gref --min-gref-len 1 --gref-segs consec.segs > consec.vg
is $(vg paths -x consec.vg -L | grep -c "_alt$") 1 "consecutive nested snarls are covered by a single fragment"

is $(grep -vc "^#" consec.segs) 1 "a fragment spanning two nested snarls gets one segment line"

is "$(grep -v "^#" consec.segs | cut -f7,8,9)" "$(printf 'x\t0\t2')" "the segment reference interval spans the enclosing snarl"

rm -f consec.vg consec.segs

# --compute-gref writes paths into the graph, so a read-only input has to say so
# and say what to do about it, rather than reporting a generic failure.
vg convert -p nesting/nested_snp_in_ins.gfa > gref_mut.pg
vg gbwt -G nesting/nested_snp_in_ins.gfa --gbz-format -g gref_ro.gbz 2>/dev/null
vg paths -x gref_ro.gbz -Q x --compute-gref --min-gref-len 1 > /dev/null 2> ro.err
is $? 1 "--compute-gref refuses a read-only graph format"

is $(grep -c "read-only format" ro.err) 1 "the read-only error names the problem"

is $(grep -c "vg convert -p" ro.err) 1 "the read-only error says how to fix it"

vg paths -x gref_mut.pg -o -Q x --compute-gref --min-gref-len 1 > /dev/null 2> ov.err
is $? 1 "--compute-gref refuses -o/--overlay rather than blaming the input"

is $(grep -c "overlay" ov.err) 1 "the overlay error names the overlay"

rm -f gref_mut.pg gref_ro.gbz ro.err ov.err

# --- Thread determinism -----------------------------------------------------
# The cover is computed by an OMP task loop over top-level snarls
# (SnarlManager::for_each_top_level_snarl_parallel), so which thread sees which
# snarl is picked by the runtime task scheduler and varies between thread counts
# *and* between runs at a fixed thread count.  The per-thread interval lists
# therefore reach the fold in a different order every time, and the sort at the
# top of the fold in GrefCover::compute() is the only thing that makes the
# result canonical.  apply() then numbers the fragments in fold order, so a
# broken sort renames every fragment -- it does not fail quietly.
#
# thread_determinism.gfa exists because none of the fixtures above can catch
# that.  They have one or two top-level snarls, so there is nothing to spread
# over threads; a graph built from small/x.vcf.gz has 70, but each is an
# isolated bubble contributing one interval, so its cover comes out the same
# whatever order the fold sees.  This graph chains 32 star clusters (three
# competing traversals each, every other one inverted) along a reference that
# skips all of them, giving 32 independently scheduled snarls whose intervals
# do compete.  Neutering the sort comparator to a constant leaves the graph from
# x.vcf.gz byte-identical at every thread count; this graph then comes out
# differently at nearly every thread count, and differently between runs at the
# same one.
vg paths -x nesting/thread_determinism.gfa -Q x --compute-gref --min-gref-len 1 -t 1 --gref-segs det_t1.segs > det_t1.vg 2>/dev/null
vg validate det_t1.vg
is $? 0 "the thread determinism graph produces a valid cover"

is $(vg paths -x det_t1.vg -L | grep -c "_alt$") 112 "the thread determinism graph covers enough snarls to schedule across threads"

# The same binary on the same input at a different thread count has to write the
# same bytes, so compare the serialized graphs directly.  That covers fragment
# contents, fragment names, and the order they were added to the graph in one
# shot, and it stays honest under refactoring: a change to the cover shifts every
# thread count together, only a thread-order dependence splits them apart.
for t in 2 4 8; do
    vg paths -x nesting/thread_determinism.gfa -Q x --compute-gref --min-gref-len 1 -t $t --gref-segs det_t$t.segs > det_t$t.vg 2>/dev/null

    cmp -s det_t1.vg det_t$t.vg
    is $? 0 "the gref cover at -t $t is identical to the one at -t 1"

    cmp -s det_t1.segs det_t$t.segs
    is $? 0 "the gref segments at -t $t are identical to those at -t 1"
done

# If the byte comparison above ever fails, this one says which fragment moved
# instead of just that some byte did.
diff <(vg convert -f det_t1.vg 2>/dev/null | awk '$1=="P"||$1=="W"' | grep gref_ | sort) \
     <(vg convert -f det_t8.vg 2>/dev/null | awk '$1=="P"||$1=="W"' | grep gref_ | sort)
is $? 0 "every gref path at -t 8 walks the same nodes as its -t 1 counterpart"

# Same thread count, run again.  OMP hands the snarl tasks out afresh on every
# run, so this catches order dependence that a fixed thread count would hide.
vg paths -x nesting/thread_determinism.gfa -Q x --compute-gref --min-gref-len 1 -t 8 --gref-segs det_rep.segs > det_rep.vg 2>/dev/null

cmp -s det_t8.vg det_rep.vg
is $? 0 "repeating the same -t 8 run reproduces the cover exactly"

cmp -s det_t8.segs det_rep.segs
is $? 0 "repeating the same -t 8 run reproduces the same segments"

rm -f det_t1.vg det_t2.vg det_t4.vg det_t8.vg det_rep.vg
rm -f det_t1.segs det_t2.segs det_t4.segs det_t8.segs det_rep.segs

rm -f gref_test.vg triple_gref.vg triple_gref_long.vg dangling_gref.vg x.pg x.gbwt x.gbz
rm -f gref_test.segs gref_segs_test.vg gref_sample_test.segs gref_sample_test.vg
rm -f cross_merge_test.vg cross_merge_right_test.vg
rm -f ref_start_test.vg ref_start.segs ref_end_test.vg flip_test.vg flip.segs
rm -f unanchored_test.vg unanchored.segs hap_sense_test.vg



