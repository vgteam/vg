#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 38

vg construct -m 10 -r tiny/tiny.fa >flat.vg
vg view flat.vg| sed 's/CAAATAAGGCTTGGAAATTTTCTGGAGTTCTATTATATTCCAACTCTCTG/CAAATAAGGCTTGGAAATTTTCTGGAGATCTATTATACTCCAACTCTCTG/' | vg view -Fv - >2snp.vg
vg sim -l 30 -x 2snp.vg -n 30 -a -s 1 >2snp.sim
vg index -x flat.xg -g flat.gcsa -k 16 flat.vg
vg map -g flat.gcsa -x flat.xg -G 2snp.sim -k 8 >2snp.gam
vg pack -x flat.xg -o 2snp.gam.cx -g 2snp.gam
# total read bases (30 * 30) / total graph bases 50 = 18
is $(vg depth flat.vg -g 2snp.gam | awk '{print $1}') 18 "vg depth gets correct depth from gam"
is $(vg depth flat.xg -k 2snp.gam.cx -b 100000 | awk '{print int($4)}') 18 "vg depth gets correct depth from pack"
is $(vg depth flat.xg -k 2snp.gam.cx -b 10 | wc -l) 5 "vg depth gets correct number of bins"
is "$(vg depth flat.xg -k 2snp.gam.cx -b 10 | cut -f 2,3 | tr '\t\n' '- ')" "1-10 11-20 21-30 31-40 41-50 " "vg depth bins of the pack are 1-based and inclusive, and end at the end of the path"
is "$(vg depth flat.xg -k 2snp.gam.cx -d 2>&1 >/dev/null | grep -c 'requires a --bin-size')" "1" "vg depth refuses to count deletions without bins"
vg convert flat.vg -G 2snp.gam | gzip > 2snp.gaf.gz
is $(vg depth flat.vg -a 2snp.gaf.gz | awk '{print $1}') 18 "vg depth gets correct depth from gaf"
vg augment flat.vg 2snp.gam -i > flat-aug.vg
is $(vg depth flat-aug.vg | awk '{print $1}' | uniq | wc -l) $(vg paths -Lv flat-aug.vg | wc -l) "vg depth of paths reports all paths"
is $(vg depth flat-aug.vg -P x | awk '{print $1}' | uniq | wc -l) 1 "vg depth of paths reports just path with selected prefix"
vg depth flat.xg -k 2snp.gam.cx -c 2>&1 | grep -q "only supported for path coverage"
is $? 0 "vg depth rejects counting cycles in pack coverage"
rm -f flat.vg flat.gcsa flat.xg 2snp.vg 2snp.sim 2snp.gam 2snp.gam.cx 2snp.gaf.gz flat-aug.vg

# A graph of five 10 bp nodes and three reads. Two reads cover all of node 1 (depth 2).
# One read covers half of node 2 (depth 0.5).
vg construct -m 10 -r tiny/tiny.fa > known.vg
vg view -JaG - > known.gam <<'EOF'
{"name": "r1", "sequence": "CAAATAAGGC", "mapping_quality": 60, "path": {"mapping": [{"position": {"node_id": "1"}, "edit": [{"from_length": 10, "to_length": 10}]}]}}
{"name": "r2", "sequence": "CAAATAAGGC", "mapping_quality": 60, "path": {"mapping": [{"position": {"node_id": "1"}, "edit": [{"from_length": 10, "to_length": 10}]}]}}
{"name": "r3", "sequence": "TTGGA", "mapping_quality": 60, "path": {"mapping": [{"position": {"node_id": "2"}, "edit": [{"from_length": 5, "to_length": 5}]}]}}
EOF
# With no nodes to average, the mean and standard deviation print as nan.
is "$(vg depth known.vg -g known.gam -n 0 | grep -c -i nan)" "1" "vg depth of a GAM considers no nodes when asked for none"
# The default node limit keeps all five nodes, so no node is sampled out.
is "$(vg depth known.vg -g known.gam -m 1 | tr '\t' ' ')" "2 0" "vg depth of a GAM leaves out nodes below the minimum depth, here half-covered node 2"
rm -f known.vg known.gam

# A full path x and a subrange x[0-4] of it start at the same place, and each gets its own rows,
# at positions 1 to 8 and 1 to 4. They share a base name, so they count as one path toward
# depth, and y gives every position depth 1.
cat > same_start.gfa <<'EOF'
H	VN:Z:1.0
S	1	AAAA
S	2	CCCC
L	1	+	2	+	0M
P	x	1+,2+	*
P	x[0-4]	1+	*
P	y	1+,2+	*
EOF
is "$(vg depth same_start.gfa -p x | cut -f 2 | tr '\n' ' ')" "1 2 3 4 5 6 7 8 1 2 3 4 " "vg depth reports a full path and a subrange of it with the same start"
is "$(vg depth same_start.gfa -p x | cut -f 3 | uniq | tr '\n' ' ')" "1 " "vg depth counts a path and its subrange as one path"
rm -f same_start.gfa

# Give the nodes IDs more than 2^20 apart, so that the counts go in a hash map rather than an array
# indexed by ID.
cat > sparse_ids.gfa <<'EOF'
H	VN:Z:1.0
S	1	AAAA
S	5000000	CCCC
L	1	+	5000000	+	0M
P	x	1+,5000000+	*
P	y	1+	*
EOF
is "$(vg depth sparse_ids.gfa -p x -m 0 | cut -f 2,3 | tr '\t\n' ' ;')" "1 1;2 1;3 1;4 1;5 0;6 0;7 0;8 0;" "vg depth counts the paths on nodes whose IDs are far apart"
is "$(vg depth sparse_ids.gfa -p x -m 0 -b 4 | tr '\t\n' ' ;')" "x 1 4 1 0;x 5 8 0 0;" "vg depth bins the path coverage"
rm -f sparse_ids.gfa

# Make x visit node 11 twice, with node 12 between the visits, and y visit it once. The IDs
# start above 1, so the counts indexed by ID are offset by the smallest ID.
cat > two_visits.gfa <<'EOF'
H	VN:Z:1.0
S	11	AAAA
S	12	CCCC
L	11	+	12	+	0M
L	12	+	11	+	0M
P	x	11+,12+,11+	*
P	y	11+	*
EOF
is "$(vg depth two_visits.gfa -p x -m 0 | cut -f 3 | uniq | tr '\n' ' ')" "1 0 1 " "vg depth counts a path once at a node it visits twice, with another node between"
is "$(vg depth two_visits.gfa -c -p x -m 0 | cut -f 3 | uniq | tr '\n' ' ')" "2 0 2 " "vg depth counts both visits of a path to a node when counting cycles"
rm -f two_visits.gfa

# Build a GBZ with a generic reference 'x' and two haplotype paths from x.vcf samples
vg autoindex -r small/x.fa -v small/x.vcf.gz -w giraffe -p depth_x 2>/dev/null
mv depth_x.giraffe.gbz depth_x.gbz

# Path coverage on a GBZ counts haplotype paths.  'x' is the only generic path,
# so without haplotype counting max coverage on x would be 0; with the two
# haplotypes from the VCF, positions shared by both report coverage 2.
is $(vg depth -p x depth_x.gbz | awk '{print $3}' | sort -nr | head -1) 2 "vg depth path coverage on a GBZ counts haplotype paths"

# Pack coverage on a GBZ uses pack values, not path counts.  Sim 100 30bp reads
# from x giving ~3x mean coverage; a path-count-based result would be 2 instead.
vg convert depth_x.gbz -p > depth_x.pg
vg sim -x depth_x.pg -l 30 -n 100 -a -s 1 -P x > depth_x.sim.gam
vg pack -x depth_x.pg -o depth_x.pack -g depth_x.sim.gam
is $(vg depth depth_x.gbz -k depth_x.pack -b 100000 -p x | awk '{print int($4)}') 3 "vg depth pack coverage on a GBZ is unaffected by haplotype paths"

# Parallel path depth must be deterministic: -t 1 and -t 4 should produce
# byte-identical output (the outer ordered parallel for preserves path order).
vg depth -t 1 depth_x.gbz > depth_x.t1.out
vg depth -t 4 depth_x.gbz > depth_x.t4.out
cmp depth_x.t1.out depth_x.t4.out
is $? 0 "vg depth path coverage is deterministic across thread counts"

rm -f depth_x.gbz depth_x.pg depth_x.sim.gam depth_x.pack depth_x.dist depth_x.shortread.withzip.min depth_x.shortread.zipcodes depth_x.t1.out depth_x.t4.out

# Haplotype depth. A triallelic SNP with the haplotypes stored as W lines at offset 1000 of
# contig c, as Minigraph-Cactus stores haplotype fragments. Both haplotypes skip the
# reference's SNP base.
{ grep -v $'^P\thap' nesting/core_snp_in_flanks.gfa; printf 'W\ts\t1\tc\t1000\t1201\t>1>2>4>6>7\nW\ts\t2\tc\t1000\t1201\t>1>2>5>6>7\n'; } > hapdepth.gfa
vg paths -x hapdepth.gfa -Q x --compute-gref > hapdepth.gref.vg
vg convert -f hapdepth.gref.vg > hapdepth.gref.gfa
vg gbwt -G hapdepth.gref.gfa --gbz-format -g hapdepth.gbz

is "$(vg depth --haplotypes hapdepth.gbz | tr '\t\n' ' ;')" "gref_x 0 100 2;gref_x 100 101 0;gref_x 101 201 2;" "the haplotype depth counts the haplotypes that read each gref base, with runs of depth 0"

printf 's#1#c\t1000\t1050\n' > hapdepth.bed
is "$(vg depth --haplotypes --regions hapdepth.bed hapdepth.gbz | tr '\t\n' ' ;')" "gref_x 0 50 1;gref_x 50 201 0;" "regions limit the depth to their bases, and a haplotype without regions counts nothing"

vg depth --haplotypes --regions hapdepth.bed hapdepth.gbz 2>&1 > /dev/null | grep -q "1 of the 2 counted haplotypes have no regions"
is $? 0 "the haplotype depth says how many haplotypes have no regions"

is "$(vg depth --haplotypes -P 's#2' --regions hapdepth.bed hapdepth.gbz | tr '\t\n' ' ;')" "s#2#c 1000 1050 1;s#2#c 1050 1201 0;" "-P writes the haplotype depth along other paths, in contig coordinates"

is "$(vg depth --haplotypes -p 's#1#c' hapdepth.gbz | cut -f 1 | sort -u) $(vg depth --haplotypes -p s hapdepth.gbz 2>&1 > /dev/null | grep -c 'not found')" "s#1#c 1" "-p chooses a path for the haplotype depth by its whole name"

printf 'zz#1#c\t0\t10\n' >> hapdepth.bed
vg depth --haplotypes --regions hapdepth.bed hapdepth.gbz 2>&1 > /dev/null | grep -q "1 paths in hapdepth.bed, such as zz#1#c, are not counted paths"
is $? 0 "regions on paths that are not counted get a warning"

vg depth --haplotypes -b 10 hapdepth.gbz 2>&1 | grep -q "cannot be used with -b"
is $? 0 "the haplotype depth rejects the options of the other modes"

vg depth --references hapdepth.gbz 2>&1 | grep -q "need --haplotypes"
is $? 0 "the options of the haplotype depth need it"

vg depth --haplotypes hapdepth.gref.vg 2>&1 | grep -q "needs a GBZ"
is $? 0 "the haplotype depth needs a GBZ"

is "$(vg depth --haplotypes <(cat hapdepth.gbz) | tr '\t\n' ' ;')" "gref_x 0 100 2;gref_x 100 101 0;gref_x 101 201 2;" "the haplotype depth reads a GBZ from a pipe"

vg depth --haplotypes hapdepth.gbz hapdepth.bed 2>&1 | grep -q "expected one graph file"
is $? 0 "vg depth takes one graph file and no other arguments"

vg depth --haplotypes hapdepth.gbz 2>&1 > /dev/null | grep -q "2 of the 402 haplotype bases counted are on nodes that no output path visits"
is $? 0 "the haplotype depth says how many haplotype bases the rows leave out, such as SNP alleles too short for the gref"

# A haplotype that reads node 2 twice, a haplotype that reads the graph in reverse, and a
# reference path
printf 'H\tVN:Z:1.1\tRS:Z:ref\nS\t1\tAAAAAAAAAA\nS\t2\tCCCC\nS\t3\tGGGGGGGGGG\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\n' > hapdepth.loop.gfa
printf 'W\tref\t0\tx\t0\t24\t>1>2>3\nW\ts\t1\tc\t0\t28\t>1>2>2>3\nW\ts\t2\tc\t0\t24\t<3<2<1\n' >> hapdepth.loop.gfa
is "$(vg depth -p 'ref#0#x' hapdepth.loop.gfa | cut -f 3 | uniq | tr '\n' ' ')" "2 " "path coverage counts a path once at a base it visits twice"
is "$(vg depth -c -p 'ref#0#x' hapdepth.loop.gfa | cut -f 3 | uniq | tr '\n' ' ')" "2 3 2 " "path coverage counts each visit when counting cycles"

vg paths -x hapdepth.loop.gfa -Q ref --compute-gref > hapdepth.loop.gref.vg
vg convert -f hapdepth.loop.gref.vg > hapdepth.loop.gref.gfa
vg gbwt -G hapdepth.loop.gref.gfa --gbz-format -g hapdepth.loop.gbz
is "$(vg depth --haplotypes hapdepth.loop.gbz | tr '\t\n' ' ;') $(vg depth --haplotypes -c hapdepth.loop.gbz | cut -f 4 | tr '\n' ' ')" "gref_ref#0#x 0 24 2; 2 3 2 " "a haplotype that reads a node twice counts once, and twice as visits"

is "$(vg depth --haplotypes --references hapdepth.loop.gbz | cut -f 4)" "3" "--references counts reference paths too"

printf 's#2#c\t0\t5\n' > hapdepth.loop.bed
is "$(vg depth --haplotypes --regions hapdepth.loop.bed hapdepth.loop.gbz | tr '\t\n' ' ;')" "gref_ref#0#x 0 19 0;gref_ref#0#x 19 24 1;" "regions on a haplotype that reads the gref in reverse count the gref bases it reads"

printf 's#1#c\t11\t13\ns#1#c\t15\t17\n' > hapdepth.loop.bed
is "$(vg depth --haplotypes --regions hapdepth.loop.bed hapdepth.loop.gbz | cut -f 2-4 | tr '\t\n' ' ;') $(vg depth --haplotypes -c --regions hapdepth.loop.bed hapdepth.loop.gbz | cut -f 4 | tr '\n' ' ')" "0 11 0;11 13 1;13 24 0; 0 2 0 " "regions that cut a node count each of its bases once per haplotype"

rm -f hapdepth.gfa hapdepth.gref.vg hapdepth.gref.gfa hapdepth.gbz hapdepth.bed
rm -f hapdepth.loop.gfa hapdepth.loop.gref.vg hapdepth.loop.gref.gfa hapdepth.loop.gbz hapdepth.loop.bed
