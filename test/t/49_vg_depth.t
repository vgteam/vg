#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 14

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
rm -f same_start.gfa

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
