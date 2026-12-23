#!/usr/bin/env bash

BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 28

vg construct -m 1000 -r tiny/tiny.fa >flat.vg
vg view flat.vg| sed 's/CAAATAAGGCTTGGAAATTTTCTGGAGTTCTATTATATTCCAACTCTCTG/CAAATAAGGCTTGGAAATTTTCTGGAGATCTATTATACTCCAACTCTCTG/' | vg view -Fv - >2snp.vg
vg index -x 2snp.xg 2snp.vg
vg sim -l 30 -x 2snp.xg -n 30 -a >2snp.sim
vg index -x flat.xg -g flat.gcsa -k 16 flat.vg
vg map -g flat.gcsa -x flat.xg -G 2snp.sim -k 8 >2snp.gam
vg pack -x flat.xg -o 2snp.gam.cx -g 2snp.gam -e
is $(vg pack -x flat.xg -di 2snp.gam.cx -e | tail -n+2 | cut -f 5 | grep -v ^0$ | wc -l) 2 "allele observation packing detects 2 SNPs"

# we replace the comparison to the pileup output, to a snapshot of what it used to be (as pileup is gone)
vg pack -x flat.xg -o 2snp.gam.snapshot.cx -g pileup/2snp.gam -e
is $(cat pileup/2snp.gam.vgpu.json | jq '.node_pileups[].base_pileup[] | (.num_bases // 0)' | awk '{ print NR-1, $0 }' | head | md5sum | cut -f 1 -d\ )\
   $(vg pack -x flat.xg -di 2snp.gam.snapshot.cx -e | awk '{ print $3, $4 }' | tail -n+2 | head | md5sum | cut -f 1 -d\ ) "pileup packs agree with graph coverage"
rm -f 2snp.gam.snapshot.cx
   
vg pack -x flat.xg -i 2snp.gam.cx -i 2snp.gam.cx -i 2snp.gam.cx -o 2snp.gam.cx.3x

is $(echo "("$(vg pack -x 2snp.xg -di 2snp.gam.cx.3x | tail -n+2 | awk '{ print $4 }' | paste -sd+ - )")"/3 | bc) $(echo "("$(vg pack -x 2snp.xg -di 2snp.gam.cx | tail -n+2 | awk '{ print $4 }' | paste -sd+ - )")" | bc) "graph coverages are merged from multiple .cx indexes"

is $(echo "("$(vg pack -x 2snp.xg -di 2snp.gam.cx.3x | tail -n+2 | awk '{ print $4 }' | paste -sd+ - )")"/3 | bc) $(echo "("$(vg pack -x 2snp.xg -di 2snp.gam.cx | tail -n+2 | awk '{ print $4 }' | paste -sd+ - )")" | bc) "edit records are merged from multiple .cx indexes"

x=$(vg pack -x flat.xg -di 2snp.gam.cx | wc -c )
vg pack -x flat.xg -o 2snp.gam.cx -b 10 -g 2snp.gam
y=$(vg pack -x flat.xg -di 2snp.gam.cx | wc -c )
is $x $y "binned edit accumulation does not affect the result"

x=$(vg pack -x flat.xg -di 2snp.gam.cx -n 1 | wc -c)
y=$(vg pack -x flat.xg -di 2snp.gam.cx | wc -c)
is $x $y "pack records are filtered by node id"

x=$(vg pack -x flat.xg -di 2snp.gam.cx -n 1 | cut -f 2 | grep -v "1" | wc -c)
y=$(vg pack -x flat.xg -di 2snp.gam.cx | cut -f 2 | head -n 1 | wc -c)
is $x $y "pack records are filtered by node id"

vg pack -x flat.xg -o 2snp.gam.cx -g 2snp.gam
vg pack -x flat.xg -o 2snp.gam.cx.3x -i 2snp.gam.cx -i 2snp.gam.cx -i 2snp.gam.cx
x=$(vg pack -x flat.xg -di 2snp.gam.cx.3x | wc -c)
cat 2snp.gam 2snp.gam 2snp.gam | vg pack -x flat.xg -o 2snp.gam.cx -g -
y=$(vg pack -x flat.xg -di 2snp.gam.cx.3x | wc -c)

is $x $y "pack index merging produces the expected result"

vg pack -x flat.xg -o 2snp.gam.cx -g 2snp.gam
vg pack -x flat.xg -o 2snp.gam.cx.3x -i 2snp.gam.cx -i 2snp.gam.cx -i 2snp.gam.cx
x=$(vg pack -x flat.xg -Di 2snp.gam.cx.3x | wc -c)
cat 2snp.gam 2snp.gam 2snp.gam | vg pack -x flat.xg -o 2snp.gam.cx -g -
y=$(vg pack -x flat.xg -Di 2snp.gam.cx.3x | wc -c)

is $x $y "pack index merging produces the expected result for edges"

rm -f flat.vg 2snp.vg 2snp.xg 2snp.sim flat.gcsa flat.gcsa.lcp flat.xg 2snp.xg 2snp.gam 2snp.gam.cx 2snp.gam.cx.3x 2snp.gam.vgpu

vg construct -r tiny/tiny.fa -v tiny/tiny.vcf.gz > tiny.vg
vg index tiny.vg -x tiny.xg
# now that pileup doesnt exist, we use the snapshots in pileup/ instead of recomputing
x=$(cat pileup/tiny.vgpu.json | jq  '.edge_pileups' | grep num_reads | awk '{print $2}' | sed -e 's/\,//' | awk '{sum+=$1} END {print sum}')
y=$(vg pack -x tiny.xg -g pileup/tiny.gam -D -o tiny.pack | grep -v from | awk '{sum+=$5} END {print sum}')
is $x $y "pack computes the same total edge coverage as pileup"
x=$(vg pack -x tiny.xg -i tiny.pack -D | grep -v from | awk '{sum+=$5} END {print sum}')
is $x $y "pack stores the correct edge pileup to disk"

rm -f tiny.vg tiny.xg tiny.gam tiny.vgpu tiny.pack

vg construct -r small/x.fa -v small/x.vcf.gz > x.vg
vg index -x x.xg x.vg
# Simulate substitutions and insertions. Pack reads GAF without looking up
# matched bases, so these reads arrive with only part of their sequence. The
# GAF and GAM tables below agree only if pack measures reads along their paths.
vg sim -s 1 -n 1000 -l 150 -e 0.01 -i 0.002 -x x.xg -a > sim.gam
vg pack -x x.xg -g sim.gam -o x.xg.cx
vg pack -x x.vg -g sim.gam -o x.vg.cx -t 1
vg pack -x x.xg -i x.xg.cx -d | awk '!($1="")' | sort > node-table.xg.tsv
vg pack -x x.vg -i x.vg.cx -d | awk '!($1="")' | sort > node-table.vg.tsv
diff node-table.xg.tsv node-table.vg.tsv
is "$?" 0 "node packs on vg same as xg"

vg pack -x x.xg -i x.xg.cx -D | sort > edge-table.xg.tsv
vg pack -x x.vg -i x.vg.cx -D | sort > edge-table.vg.tsv
diff edge-table.xg.tsv edge-table.vg.tsv
is "$?" 0 "edge packs on vg same as xg"

vg pack -x x.vg -g sim.gam -d -t 3 | awk '!($1="")' | sort > node-table.vg.t3.tsv
diff node-table.vg.tsv node-table.vg.t3.tsv
is "$?" 0 "node packs same on vg when using 3 threads as when using 1"

vg pack -x x.vg -g sim.gam -D -t 2 | sort > edge-table.vg.t3.tsv
diff edge-table.vg.tsv edge-table.vg.t3.tsv
is "$?" 0 "edge packs same on vg when using 2 threads as when using 1"

vg convert x.vg -G sim.gam > sim.gaf
bgzip -c sim.gaf | vg pack -x x.vg -a - -o x.vg.gaf.cx
vg pack -x x.vg -i x.vg.gaf.cx -d | awk '!($1="")' | sort > node-table.vg.gaf.tsv
diff node-table.vg.gaf.tsv node-table.vg.tsv
is "$?" 0 "node packs on gaf same as gam"

vg pack -x x.vg -i x.vg.gaf.cx -D | sort > edge-table.vg.gaf.tsv
diff edge-table.vg.gaf.tsv edge-table.vg.tsv
is "$?" 0 "edge packs on gaf same as gam"

vg pack -x x.vg -g sim.gam -s 5 -d | awk '!($1="")' | sort > node-table.vg.s5.tsv
vg pack -x x.vg -a sim.gaf -s 5 -d | awk '!($1="")' | sort > node-table.vg.gaf.s5.tsv
diff node-table.vg.gaf.s5.tsv node-table.vg.s5.tsv
is "$?" 0 "node packs on gaf same as gam when ignoring read ends"

vg pack -x x.vg -g sim.gam -s 5 -D | sort > edge-table.vg.s5.tsv
vg pack -x x.vg -a sim.gaf -s 5 -D | sort > edge-table.vg.gaf.s5.tsv
diff edge-table.vg.gaf.s5.tsv edge-table.vg.s5.tsv
is "$?" 0 "edge packs on gaf same as gam when ignoring read ends"

rm -f x.vg x.xg sim.gam sim.gaf x.xg.cx x.vg.cx node-table.vg.tsv node-table.xg.tsv edge-table.vg.tsv edge-table.xg.tsv edge-table.vg.t3.tsv node-table.vg.t3.tsv x.vg.gaf.cx node-table.vg.gaf.tsv edge-table.vg.gaf.tsv node-table.vg.s5.tsv node-table.vg.gaf.s5.tsv edge-table.vg.s5.tsv edge-table.vg.gaf.s5.tsv

vg construct -m 5 -r tiny/tiny.fa >flat.vg
vg index flat.vg -g flat.gcsa
# add a 20 mapq to nodes 1 and 2
vg map -x flat.vg -g flat.gcsa -s CAAATAAGG | vg view -a - | sed -e 's/60/20/g' | vg view -JaG - > flat.gam
# add a 10 mapq to nodes 2 and 3 and 4
vg map -x flat.vg -g flat.gcsa -s GGCTTGGAA | vg view -a - | sed -e 's/60/10/g' | vg view -JaG - >> flat.gam
# add a 60 mapq to node 9 and 10
vg map -x flat.vg -g flat.gcsa -s AACTCTCTG | vg view -a - | vg view -JaG - >> flat.gam
vg pack -x flat.vg -o flat.cx -g flat.gam
is $(vg pack -x flat.vg -i flat.cx -u | awk ' NR>1 {print $2 "\t" $3}' | sort -g | awk '{print $2}' | tr '\n' '-') 20-15-10-10-0-0-0-0-60-60- "average node qualities are correct"

rm -f flat.gam flat.cx 

vg map -x flat.vg -g flat.gcsa -s CAAATAAGGCTTGGAAATTTTCTGGAGTTCTATTATATTCCAACTCTCTG > span2.gam
vg map -x flat.vg -g flat.gcsa -s CAGAGAGTTGGAATATAATAGAACTCCAGAAAATTTCCAAGCCTTATTTG >> span2.gam
vg pack -x flat.vg -g span2.gam -o span2.pack
vg pack -x flat.vg -g span2.gam -s 10 -o span2.s10.pack
rm -f span2.tsv
for i in `seq 10`; do echo 0 >> span2.tsv ; done
vg pack -x flat.vg -i span2.pack -d | sort -n -k 2 | tail -40 | head -30 | awk '{print $4}' >> span2.tsv
for i in `seq 10`; do echo 0 >> span2.tsv ; done
vg pack -x flat.vg -i span2.s10.pack -d | sort -n -k 2 | awk '{print $4}' | grep -v coverage >  span2.s10.tsv
diff span2.tsv span2.s10.tsv
is "$?" 0 "pack -s 10 sets fist and last 10bp of coverage to 0 like expected"

# another quick test to check if results consisten when node size deoesn't exactly divide length
vg pack -x flat.vg -g span2.gam -s 9 -o span2.s9.pack
rm -f span2.tsv
for i in `seq 9`; do echo 0 >> span2.tsv ; done
vg pack -x flat.vg -i span2.pack -d | sort -n -k 2 | tail -41 | head -32 | awk '{print $4}' >> span2.tsv
for i in `seq 9`; do echo 0 >> span2.tsv ; done
vg pack -x flat.vg -i span2.s9.pack -d | sort -n -k 2 | awk '{print $4}' | grep -v coverage >  span2.s9.tsv
diff span2.tsv span2.s9.tsv
is "$?" 0 "pack -s 9 sets fist and last 9bp of coverage to 0 like expected"

rm -f flat.vg flat.gcsa span2.gam span2.pack span2.s10.pack span2.tsv span2.s10.tsv span2.s9.tsv

# Adding alignments to an existing pack must give the same result as packing
# all of them at once. The graph has more than 16384 edges, so that pack uses
# several coverage bins with one thread.
vg construct -r 1mb1kgp/z.fa -m 32 > z.vg
vg index -x z.xg z.vg
vg sim -s 1 -n 2000 -l 150 -x z.xg -a > z1.gam
vg sim -s 2 -n 3000 -l 150 -x z.xg -a > z2.gam
# Simulated reads have no mapping quality, so set one.
vg convert z.xg -G z1.gam | awk 'BEGIN {FS=OFS="\t"} {$12=60; print}' > z1.gaf
vg convert z.xg -G z2.gam | awk 'BEGIN {FS=OFS="\t"} {$12=60; print}' > z2.gaf
vg convert z.xg -F z2.gaf > z2.gam
cat z1.gaf z2.gaf > z12.gaf
pack_tables() { vg pack -x z.xg -i "$1" -d; vg pack -x z.xg -i "$1" -D; vg pack -x z.xg -i "$1" -u; }

vg pack -t 1 -x z.xg -a z1.gaf -o z1.pack
vg pack -t 1 -x z.xg -a z2.gaf -o z2.pack
vg pack -t 1 -x z.xg -a z12.gaf -o z12.pack
pack_tables z12.pack > z12.tsv
is "$(vg pack -x z.xg -i z12.pack -u | awk 'NR > 1 && $3 == 60' | wc -l | awk '{print ($1 > 1000)}')" "1" "test reads give nodes a mapping quality"

vg pack -t 1 -x z.xg -i z1.pack -a z2.gaf -o z.added.pack
pack_tables z.added.pack > z.added.tsv
cmp z12.tsv z.added.tsv
is "$?" 0 "GAF alignments are added to an existing pack"

vg pack -t 1 -x z.xg -i z1.pack -g z2.gam -o z.added.pack
pack_tables z.added.pack > z.added.tsv
cmp z12.tsv z.added.tsv
is "$?" 0 "GAM alignments are added to an existing pack"

vg pack -t 1 -x z.xg -i z1.pack -i z2.pack -o z.merged.pack
pack_tables z.merged.pack > z.merged.tsv
cmp z12.tsv z.merged.tsv
is "$?" 0 "packs are merged on a graph that needs several coverage bins"

# The same with edits, where the bin size comes from the existing pack
vg construct -r small/x.fa -v small/x.vcf.gz > x.vg
vg sim -s 1 -n 200 -l 100 -e 0.02 -x x.vg -a > x1.gam
vg sim -s 2 -n 300 -l 100 -e 0.02 -x x.vg -a > x2.gam
cat x1.gam x2.gam > x12.gam
# One thread, because packing edits into several bins in parallel can crash
vg pack -t 1 -x x.vg -g x1.gam -e -b 100 -o x1.pack
vg pack -t 1 -x x.vg -g x12.gam -e -b 100 -d | cut -f 1-5 | cut -d " " -f 1 > x12.tsv
is "$(awk 'NR > 1 {sum += $5} END {print (sum > 0)}' x12.tsv)" "1" "test reads have edits"
vg pack -t 1 -x x.vg -i x1.pack -g x2.gam -e -d | cut -f 1-5 | cut -d " " -f 1 > x.added.tsv
cmp x12.tsv x.added.tsv
is "$?" 0 "edits are added to an existing pack that has bins"

rm -f z.vg z.xg z1.gam z2.gam z1.gaf z2.gaf z12.gaf z1.pack z2.pack z12.pack z.added.pack z.merged.pack z12.tsv z.added.tsv z.merged.tsv
rm -f x.vg x1.gam x2.gam x12.gam x1.pack x12.tsv x.added.tsv
