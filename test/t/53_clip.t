#!/usr/bin/env bash
#
BASH_TAP_ROOT=../deps/bash-tap
. ../deps/bash-tap/bash-tap-bootstrap

PATH=../bin:$PATH # for vg

plan tests 95

vg mod -U 10 msgas/hla_v.vg | vg mod -c - > hla_v.vg

#flatten it to one path
printf "gi|568815551:1054737-1055734\t0\t1000\n" > region.bed
vg clip hla_v.vg -b region.bed > clip_flat.vg
vg validate clip_flat.vg
is "$?" 0 "clipped graph is valid"
for i in `vg view clip_flat.vg | grep '^S' | awk '{print $1}'` ; do vg view clip_flat.vg -n $i | grep ^P | grep "gi|568815551:1054737-1055734"; done | wc -l > step_count
vg view clip_flat.vg | grep ^S | wc -l > node_count
diff step_count node_count
is "$?" 0 "every step in clipped graph belongs to reference path"
is "$(vg paths -Ev hla_v.vg -Q "gi|568815551:1054737-1055734" | awk '{ print $2 }')" "$(vg stats -l clip_flat.vg | awk '{ print $2 }')" "clipped graph has same length as ref path"

rm -f region.bed step_count node_count

#clip out one snarl
printf "gi|157734152:29563108-29564082\t90\t92\n" > region.bed
vg clip hla_v.vg -b region.bed > clip.vg
vg validate clip.vg
is "$?" 0 "clipped graph is valid"
is "$(vg view clip.vg | grep ^S | wc -l)" "49" "Just one node filtered"

rm -f region.bed clip.vg

# clip out one edge
printf "gi|568815564:1054403-1055400\t150\t153\n" > region.bed
vg clip hla_v.vg -b region.bed > clip.vg
vg validate clip.vg
is "$?" 0 "clipped graph is valid"
is "$(vg view clip.vg | grep ^L | wc -l)" "65" "Just one edge filtered"

rm -f region.bed clip.vg

# clip out low coverage node
vg clip hla_v.vg -d 4 -P "gi|568815551:1054737-1055734" > clip.vg
vg validate clip.vg
is "$?" 0 "clipped graph is valid"
is "$(vg view clip.vg | grep ^S | wc -l)" "49" "Just one node filtered"

rm -f clip.vg

# clip out out-of-bounds low coverage node
printf "gi|568815551:1054737-1055734\t5\t25\n" > region.bed
vg clip hla_v.vg -b region.bed -d 4 > clip.vg
vg validate clip.vg
is "$?" 0 "clipped graph is valid"
vg view hla_v.vg | sort > hla.gfa
vg view clip.vg | sort > clip.gfa
diff hla.gfa clip.gfa
is "$?" 0 "clipping bad region changes nothing"

rm -f clip.vg hla.gfa clip.gfa

# clip out in-bounds low coverage node
printf "gi|568815551:1054737-1055734\t600\t650\n" > region.bed
vg clip hla_v.vg -b region.bed -d 4 > clip.vg
vg validate clip.vg
is "$?" 0 "clipped graph is valid"
is "$(vg view clip.vg | grep ^S | wc -l)" "49" "Just one node filtered"

rm -f region.bed clip.vg

rm -f hla_v.vg

vg construct -v tiny/tiny.vcf.gz -r tiny/tiny.fa | vg view - | sort  >  tiny.gfa
cp tiny.gfa tiny-stubs.gfa
printf "S\t0\tA\n" >> tiny-stubs.gfa
printf "L\t0\t+\t1\t+\t0M\n" >> tiny-stubs.gfa
printf "S\t100\tA\n" >> tiny-stubs.gfa
printf "L\t0\t+\t100\t+\t0M\n" >> tiny-stubs.gfa
printf "S\t200\tA\n" >> tiny-stubs.gfa
printf "L\t5\t+\t200\t+\t0M\n" >> tiny-stubs.gfa
printf "S\t300\tA\n" >> tiny-stubs.gfa
printf "L\t200\t+\t300\t+\t0M\n" >> tiny-stubs.gfa
vg clip tiny.gfa -s -P x | sort > tiny-nostubs.gfa
diff tiny.gfa tiny-nostubs.gfa
is "$?" 0 "stub clipping removed all stubs"
diff <(vg clip tiny/tiny.gfa -s -P x | vg paths -v - -E | sort) <(vg clip tiny/tiny.gfaz -s -P x | vg paths -v - -E | sort)
is "$?" 0 "clip preserves path sequences for matching GFA and GFAZ inputs"

printf "x\t5\t25\n" > region.bed
is "$(vg clip tiny-stubs.gfa -s -b region.bed | vg stats -N -)" "17" "region clipping filtered out only 2 / 4 stub nodes"

printf "L\t100\t+\t2\t-\t0M\n" >> tiny-stubs.gfa
printf "L\t15\t+\t13\t-\t0M\n" >> tiny-stubs.gfa
is "$(vg clip tiny-stubs.gfa -sS -P x | vg stats -HT - | sort -nk 2 | awk '{print $2}' | head -1)" "1" "Correct head after path stubbification"
is "$(vg clip tiny-stubs.gfa -sS -P x | vg stats -HT - | sort -nk 2 | awk '{print $2}' | tail -1)" "15" "Correct tail after path stubbification"


rm -f tiny.gfa tiny-stubs.gfa region.bed tiny-nostubs.gfa

# a reference path that starts on the reverse strand: its outer side is the node's right side
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t9\tTTTT\n" > rev-stub.gfa
printf "L\t1\t-\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t9\t+\t1\t-\t0M\nP\tx\t1-,2+,3+\t*\n" >> rev-stub.gfa
is "$(vg clip rev-stub.gfa -S -P x | vg paths -L -x -)" "x" "path stubbification leaves a reverse-strand reference path whole"
is "$(vg clip rev-stub.gfa -S -P x | vg view - | grep -c $'^L\t9\t')" "0" "path stubbification cuts the stub off a reverse-strand reference start"

# a reference path that ends on the reverse strand: its outer side is the node's left side
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t9\tTTTT\n" > rev-end.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t-\t0M\nL\t3\t-\t9\t+\t0M\nP\tx\t1+,2+,3-\t*\n" >> rev-end.gfa
is "$(vg clip rev-end.gfa -S -P x | vg paths -L -x -)" "x" "path stubbification leaves a path ending on the reverse strand whole"
is "$(vg clip rev-end.gfa -S -P x | vg view - | grep -c $'^L\t3\t-\t9\t')" "0" "path stubbification cuts the stub off a reverse-strand reference end"

# reference x is 1 2 3 4.  10 hangs off 1 but also enters 3, 11 hangs off 1, 12-13 hang off 4, and
# 14 runs off 4 and back into 1
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\n" > ends.gfa
printf "S\t10\tA\nS\t11\tC\nS\t12\tG\nS\t13\tT\nS\t14\tA\n" >> ends.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t10\t+\t1\t+\t0M\nL\t10\t+\t3\t+\t0M\n" >> ends.gfa
printf "L\t11\t+\t1\t+\t0M\nL\t4\t+\t12\t+\t0M\nL\t12\t+\t13\t+\t0M\nL\t4\t+\t14\t+\t0M\nL\t14\t+\t1\t+\t0M\n" >> ends.gfa
printf "P\tx\t1+,2+,3+,4+\t*\nP\th1\t10+,1+,2+\t*\nP\th2\t10+,3+\t*\nP\th3\t11+,1+\t*\n" >> ends.gfa
printf "P\th4\t4+,12+,13+\t*\nP\th5\t3+,4+,14+,1+,2+\t*\n" >> ends.gfa
is "$(vg clip ends.gfa -S -P x | vg stats -s - | wc -l)" "4" "path stubbification cuts off everything hanging off the ends"
is "$(vg clip ends.gfa -Sk -P x | vg stats -s - | wc -l)" "1" "connected path stubbification keeps one component"
is "$(vg clip ends.gfa -Sk -P x | vg stats -E -)" "8" "connected path stubbification only cuts the edges that close cycles through the ends"
is "$(vg clip ends.gfa -Sk -P x | vg view - | grep -c $'^L\t10\t+\t1\t')" "0" "connected path stubbification cuts a re-entering stub off the end"

# 20 hangs off 1 with a self loop and no tip: it stays attached, without the loop
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t20\tTTA\n" > loop-stub.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t20\t+\t20\t+\t0M\nL\t20\t+\t1\t+\t0M\nP\tx\t1+,2+\t*\nP\th\t20+,20+,20+,1+,2+\t*\n" >> loop-stub.gfa
is "$(vg clip loop-stub.gfa -Sk -P x | vg stats -s - | wc -l)" "1" "connected path stubbification keeps a looped stub attached"
is "$(vg clip loop-stub.gfa -Sk -P x | vg stats -E -)" "2" "connected path stubbification cuts a tipless stub's loop to give it a tip"
vg clip loop-stub.gfa -sSk -P x > /dev/null 2>&1
is "$?" "1" "connected path stubbification cannot be combined with stub clipping"

# x and y both start at 1, so 20's one edge to them is on both their ends
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t20\tTTA\n" > shared-end.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t4\t+\t0M\nL\t20\t+\t20\t+\t0M\nL\t20\t+\t1\t+\t0M\n" >> shared-end.gfa
printf "P\tx\t1+,2+,3+\t*\nP\ty\t1+,4+\t*\nP\th\t20+,20+,1+,2+\t*\n" >> shared-end.gfa
is "$(vg clip shared-end.gfa -Sk -P x -P y | vg stats -s - | wc -l)" "1" "connected path stubbification keeps a looped stub on an end two paths share"

# the reference comes back through its last node, and y runs inside x
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGG\nS\t4\tTTTT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\n" > ref-ends.gfa
printf "L\t3\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nP\tx\t1+,2+,3+,3+,3+,4+\t*\nP\ty\t2+,3+\t*\n" >> ref-ends.gfa
is "$(vg clip ref-ends.gfa -S -P x -P y | vg paths -L -x - | sort | tr '\n' ' ')" "x y " "path stubbification never cuts an edge a reference path walks"

# 14 hangs off both ends of x, but most haplotypes run from 4 into it
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t14\tCATCAT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\n" > two-ends.gfa
printf "L\t3\t+\t4\t+\t0M\nL\t4\t+\t14\t+\t0M\nL\t14\t+\t1\t+\t0M\nP\tx\t1+,2+,3+,4+\t*\nP\th1\t3+,4+,14+\t*\n" >> two-ends.gfa
printf "P\th2\t3+,4+,14+\t*\nP\th3\t3+,4+,14+,1+,2+\t*\n" >> two-ends.gfa
is "$(vg clip two-ends.gfa -Sk -P x | vg view - | grep -c $'^L\t4\t+\t14\t')" "1" "connected path stubbification keeps a piece on the end most haplotypes use"

# a ring with a bubble and no tips off 3: only the least used edge, 13 back to 10, needs to go
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t10\tCA\nS\t11\tG\nS\t12\tT\nS\t13\tAC\n" > ring.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t10\t+\t0M\nL\t10\t+\t11\t+\t0M\nL\t10\t+\t12\t+\t0M\n" >> ring.gfa
printf "L\t11\t+\t13\t+\t0M\nL\t12\t+\t13\t+\t0M\nL\t13\t+\t10\t+\t0M\nP\tx\t1+,2+,3+\t*\n" >> ring.gfa
printf "P\th1\t2+,3+,10+,11+,13+\t*\nP\th2\t2+,3+,10+,12+,13+\t*\nP\th3\t3+,10+,11+,13+,10+,12+,13+\t*\n" >> ring.gfa
is "$(vg clip ring.gfa -Sk -P x | vg view - | grep ^L | cut -f 2-5 | LC_ALL=C sort | tr '\t\n' ': ')" "1:+:2:+ 10:+:11:+ 10:+:12:+ 11:+:13:+ 12:+:13:+ 2:+:3:+ 3:+:10:+ " "connected path stubbification makes a tip with the cheapest cut that keeps the piece attached"

# 10-11 hangs off both ends, and once its edge from 4 goes, 10 is a tip: 11's loop can stay
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t10\tCA\nS\t11\tGT\n" > bridge.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t10\t+\t0M\nL\t10\t+\t11\t+\t0M\n" >> bridge.gfa
printf "L\t11\t+\t11\t+\t0M\nL\t11\t+\t1\t+\t0M\nP\tx\t1+,2+,3+,4+\t*\nP\th1\t3+,4+,10+,11+,11+,11+,1+,2+\t*\nP\th2\t11+,11+,11+,1+,2+\t*\n" >> bridge.gfa
is "$(vg clip bridge.gfa -Sk -P x | vg paths -L -x - | grep -c '^h2$')" "1" "connected path stubbification only makes tips for pieces that have none left"

# off 4, 8 leads to a tip at 10 but also to 9, a dead end that only loops: 9 needs a tip too
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t8\tCA\nS\t9\tGT\nS\t10\tAC\n" > dead-end.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t8\t+\t0M\nL\t8\t+\t10\t+\t0M\nL\t8\t+\t9\t+\t0M\n" >> dead-end.gfa
printf "L\t9\t+\t9\t+\t0M\nP\tx\t1+,2+,3+,4+\t*\nP\th1\t1+,2+,3+,4+,8+,10+\t*\nP\th2\t3+,4+,8+,9+,9+,9+\t*\n" >> dead-end.gfa
is "$(vg clip dead-end.gfa -Sk -P x | vg view - | grep ^L | cut -f 2-5 | LC_ALL=C sort | tr '\t\n' ': ')" "1:+:2:+ 2:+:3:+ 3:+:4:+ 4:+:8:+ 8:+:10:+ 8:+:9:+ " "connected path stubbification gives a looped dead end a tip"

# off 4, 18 hangs off the right side of 17 by both its sides: a dead end at 17's right side that only loops
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t16\tCA\nS\t17\tGT\nS\t18\tAC\n" > side-loop.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t17\t+\t0M\nL\t16\t+\t17\t+\t0M\nL\t17\t+\t18\t+\t0M\n" >> side-loop.gfa
printf "L\t17\t+\t18\t-\t0M\nP\tx\t1+,2+,3+,4+\t*\nP\th1\t1+,2+,3+,4+,17+,18+\t*\nP\th2\t16+,17+,18-,17-,4-,3-\t*\n" >> side-loop.gfa
is "$(vg clip side-loop.gfa -Sk -P x | vg stats -E -) $(vg clip side-loop.gfa -Sk -P x | vg stats -s - | wc -l)" "6 1" "connected path stubbification gives a dead end on one side of a node a tip"

# loops chained off the end of x through shared nodes (10 11 12, 11 13 14, 13 15 16): cutting the last one is enough
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\n" > necklace.gfa
for i in 10 11 12 13 14 15 16; do printf "S\t$i\tACGT\n"; done >> necklace.gfa
for e in "1 2" "2 3" "3 4" "4 10" "10 11" "11 12" "12 10" "11 13" "13 14" "14 11" "13 15" "15 16" "16 13"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> necklace.gfa
printf "P\tx\t1+,2+,3+,4+\t*\nP\th\t4+,10+,11+,12+,10+,11+,13+,14+,11+,13+,15+,16+,13+,15+\t*\n" >> necklace.gfa
is "$(vg clip necklace.gfa -Sk -P x | vg view - | grep -c $'^L\t15\t+\t16\t') $(vg clip necklace.gfa -Sk -P x | vg stats -E -)" "0 12" "connected path stubbification cuts a chain of loops once, at its far end"

# two pieces on the end of x: 4 has a tip once 4-5 is cut, and 5 then only loops through the end
printf "H\tVN:Z:1.0\nS\t1\tACGTAC\nS\t2\tCCTTGA\nS\t3\tTTGACA\nS\t4\tGATTACA\nS\t5\tCATCAT\n" > two-pieces.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t-\t0M\nL\t3\t+\t5\t+\t0M\nL\t3\t+\t5\t-\t0M\nL\t4\t-\t5\t+\t0M\nP\tx\t1+,2+,3+\t*\n" >> two-pieces.gfa
is "$(vg clip two-pieces.gfa -Sk -P x | vg stats -E -) $(vg clip two-pieces.gfa -Sk -P x | vg clip - -Sk -P x | vg stats -E -)" "5 5" "connected path stubbification leaves nothing for a second run"

rm -f rev-stub.gfa rev-end.gfa ends.gfa loop-stub.gfa shared-end.gfa ref-ends.gfa two-ends.gfa ring.gfa bridge.gfa dead-end.gfa side-loop.gfa necklace.gfa two-pieces.gfa

# clipping A's private node 3 leaves two 8 bp pieces of A
printf "H\tVN:Z:1.0\nS\t1\tAAAA\nS\t2\tCCCC\nS\t3\tGGGG\nS\t4\tTTTT\nS\t5\tACGT\n" > frag.gfa
printf "L\t1\t+\t2\t+\t0M\nL\t2\t+\t4\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t5\t+\t0M\n" >> frag.gfa
printf "P\tREF#0#chr1\t1+,2+,4+,5+\t*\nP\tA#1#chr1\t1+,2+,3+,4+,5+\t*\nP\tB#1#chr1\t1+,2+,4+,5+\t*\n" >> frag.gfa
is "$(vg clip frag.gfa -d 2 -P REF | vg paths -L -x - | grep -c '^A#')" "2" "depth clipping keeps both pieces of a chopped path"
is "$(vg clip frag.gfa -d 2 -P REF -m 9 | vg paths -L -x - | grep -c '^A#')" "0" "min fragment length drops pieces that end at a clipped node"

rm -f frag.gfa

# long joins (-D): REF is 1-10, of 10 bp nodes. --span-only cuts every join, as -D did before joins (with -c)
for i in 1 2 3 4 5 6 7 8 9 10; do printf "S\t$i\tAAAAAAAAAA\n"; done > del-ref.gfa
for i in 1 2 3 4 5 6 7 8 9; do printf "L\t$i\t+\t$((i+1))\t+\t0M\n"; done >> del-ref.gfa
printf "P\tREF\t1+,2+,3+,4+,5+,6+,7+,8+,9+,10+\t*\n" >> del-ref.gfa

# 20 is an allele of 2 that H1 and H2 use, and BAD jumps from it to 9
cp del-ref.gfa del-allele.gfa
printf "S\t20\tCCCCCCCCCC\nL\t1\t+\t20\t+\t0M\nL\t20\t+\t3\t+\t0M\nL\t20\t+\t9\t+\t0M\n" >> del-allele.gfa
printf "P\tH1\t1+,20+,3+,4+,5+,6+,7+,8+,9+,10+\t*\nP\tH2\t1+,20+,3+,4+,5+,6+,7+,8+,9+,10+\t*\nP\tBAD\t1+,20+,9+,10+\t*\n" >> del-allele.gfa
is "$(vg clip del-allele.gfa -D 50 -P REF --span-only | vg view - | grep $'^L.*\t20\t' | cut -f 2-5 | LC_ALL=C sort | tr '\t\n' ': ')" "1:+:20:+ 20:+:3:+ " "long join clipping cuts the jump, not the allele it leaves from"

# three haplotypes leave REF (15 4 9 8 13 6 7 5) at 4 and run through two bubbles to 5: one cut is enough
for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15; do printf "S\t$i\tACGTTGCAAC\n"; done > del-bubble.gfa
for e in "15 4" "4 9" "9 8" "8 13" "13 6" "6 7" "7 5" "4 3" "4 2" "3 10" "3 1" "2 10" "2 1" "10 11" "10 12" "1 11" "1 12" "11 14" "12 14" "14 5"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> del-bubble.gfa
printf "P\tREF\t15+,4+,9+,8+,13+,6+,7+,5+\t*\nP\tH1\t15+,4+,3+,10+,11+,14+,5+\t*\nP\tH2\t15+,4+,2+,1+,12+,14+,5+\t*\nP\tH3\t15+,4+,2+,1+,12+,14+,5+\t*\n" >> del-bubble.gfa
is "$(vg clip del-bubble.gfa -D 20 -P REF --span-only | vg stats -E -)" "19" "long join clipping makes one cut across a run of bubbles"

# 20-21 is an insertion H1-H10 share between 1 and 2, and X1 jumps through it from 9 to 10: its place is 1-2, so
# X1 has a join into it and one out of it, each cut at X1's own edge
cp del-ref.gfa del-shared.gfa
printf "S\t20\tCCCCC\nS\t21\tGGGGG\nL\t1\t+\t20\t+\t0M\nL\t20\t+\t21\t+\t0M\nL\t21\t+\t2\t+\t0M\nL\t9\t+\t20\t+\t0M\nL\t21\t+\t10\t+\t0M\n" >> del-shared.gfa
for i in 1 2 3 4 5 6 7 8 9 10; do printf "P\tH$i\t1+,20+,21+,2+\t*\n"; done >> del-shared.gfa
printf "P\tX1\t9+,20+,21+,10+\t*\n" >> del-shared.gfa
is "$(vg clip del-shared.gfa -D 50 -P REF --span-only | vg paths -L -x - | grep -c '^H.*\[')" "0" "long join clipping leaves an insertion shared with a jump to the haplotypes that stay local"
is "$(vg clip del-shared.gfa -D 50 -P REF --span-only | vg paths -L -x - | grep -c '^X1')" "3" "long join clipping cuts a jump into and out of shared sequence at both ends"

# BAD jumps from 1 to 10 through a hairpin at 20, whose two sides reach the same reference nodes
cp del-ref.gfa del-hairpin.gfa
printf "S\t20\tCCCCC\nL\t1\t+\t20\t+\t0M\nL\t10\t+\t20\t+\t0M\nL\t20\t+\t20\t-\t0M\nP\tBAD\t1+,20+,20-,10-\t*\n" >> del-hairpin.gfa
is "$(vg clip del-hairpin.gfa -D 50 -P REF --span-only | vg stats -E -)" "11" "long join clipping cuts a jump through a hairpin"

# J jumps from 2 to 9, turning around in a hairpin at 30 that L1 and L2 use. C1 and C2 jump from 4 to 10 through 30
# on an edge F uses too: -d 3 keeps every cut off edges 3 or more paths use
cp del-ref.gfa del-hairpin-d.gfa
printf "S\t30\tCCCCC\nL\t30\t+\t2\t+\t0M\nL\t30\t+\t9\t+\t0M\nL\t30\t-\t30\t+\t0M\nL\t30\t-\t4\t+\t0M\nL\t30\t+\t10\t+\t0M\n" >> del-hairpin-d.gfa
printf "P\tJ\t2-,30-,30+,9+\t*\nP\tL1\t30-,30+\t*\nP\tL2\t30-,30+\t*\nP\tC1\t4-,30+,10+\t*\nP\tC2\t4-,30+,10+\t*\nP\tF\t30+,10+\t*\n" >> del-hairpin-d.gfa
is "$(vg clip del-hairpin-d.gfa -D 50 -d 3 -P REF --span-only | vg paths -L -x - | grep -c '^J$')" "0" "long join clipping cuts a jump that turns around in a hairpin too deep to cut"
is "$(vg clip del-hairpin-d.gfa -D 50 -d 3 -P REF --span-only --rule-edge | vg view - | grep -c $'^L\t30\t+\t10\t')" "1" "long join clipping with -d leaves an edge 3 paths use"

# a collapsed reference visits 20 twice, 70 bp apart: H1's joins are on reference edges, which are never cut
printf "S\t1\tAAAAAAAAAA\nS\t2\tCCCCCCCCCC\nS\t20\tGGGGGGGGGG\nS\t3\tTTTTTTTTTT\nS\t4\tAAAAAAAAAA\nS\t5\tCCCCCCCCCC\n" > del-collapse.gfa
printf "S\t6\tGGGGGGGGGG\nS\t7\tTTTTTTTTTT\nS\t8\tAAAAAAAAAA\nS\t9\tCCCCCCCCCC\nS\t30\tA\n" >> del-collapse.gfa
for e in "1 2" "2 20" "20 3" "3 4" "4 5" "5 6" "6 7" "7 8" "8 20" "20 9" "1 30" "30 20"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> del-collapse.gfa
printf "P\tREF\t1+,2+,20+,3+,4+,5+,6+,7+,8+,20+,9+\t*\nP\tH1\t1+,30+,20+,3+,4+,5+,6+,7+,8+,20+,9+\t*\n" >> del-collapse.gfa
is "$(vg clip del-collapse.gfa -D 50 -P REF --span-only --join-table del-collapse.tsv | vg stats -E -)" "12" "long join clipping leaves a collapsed reference alone"
is "$(cut -f 27,45 del-collapse.tsv | grep -c $'^refused_ref_edge\trefused_ref_edge$')" "2" "long join clipping refuses joins on reference edges"

# reference paths that share nodes: GRCh38#0#chr6 is 1-10 and its alt GRCh38#0#chr6_alt is 3 4 50 6 7, of 10 bp
# nodes. H goes 4 60 50 6, close on the alt; K jumps from 50, only on the alt, to 9, only on chr6
for i in 1 2 3 4 5 6 7 8 9 10 50; do printf "S\t$i\tACGTACGTAC\n"; done > del-share.gfa
printf "S\t60\tGGGGG\n" >> del-share.gfa
for e in "1 2" "2 3" "3 4" "4 5" "5 6" "6 7" "7 8" "8 9" "9 10" "4 50" "50 6" "4 60" "60 50" "50 9"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> del-share.gfa
cp del-share.gfa del-alt.gfa
printf "W\tGRCh38\t0\tchr6\t0\t100\t>1>2>3>4>5>6>7>8>9>10\nW\tGRCh38\t0\tchr6_alt\t0\t50\t>3>4>50>6>7\n" >> del-alt.gfa
printf "W\tH\t1\tchr6\t0\t105\t>1>2>3>4>60>50>6>7>8>9>10\nW\tK\t1\tchr6\t0\t70\t>1>2>3>4>50>9>10\n" >> del-alt.gfa
vg clip del-alt.gfa -D 50 -P GRCh38 --span-only > del-alt.cut.vg
is "$(vg paths -L -x del-alt.cut.vg | grep -c '^H') $(vg paths -L -x del-alt.cut.vg | grep -c '^K')" "1 2" "long join clipping measures anchors on a reference contig they share"
# the same with two haplotypes of the reference: A#1#chr1 is 1-10, and A#2#chr1 has 50 for 5
cp del-share.gfa del-dip.gfa
printf "W\tA\t1\tchr1\t0\t100\t>1>2>3>4>5>6>7>8>9>10\nW\tA\t2\tchr1\t0\t100\t>1>2>3>4>50>6>7>8>9>10\n" >> del-dip.gfa
printf "W\tH\t1\tchr1\t0\t105\t>1>2>3>4>60>50>6>7>8>9>10\n" >> del-dip.gfa
is "$(vg clip del-dip.gfa -D 50 -P A --span-only --join-table del-dip.tsv | vg paths -L -x - | grep -c '^H') $(awk 'NR > 2' del-dip.tsv | wc -l)" "1 0" "long join clipping finds no join along two haplotypes of the reference"

# cactus's call: the graph on stdin, the default rules, and -c, which -D ignores
vg clip - -D 1000000 -P GRCh38 -c 100 < del-alt.gfa > del-alt.cactus.vg 2> del-alt.cactus.err
status=$?
is "$status $(wc -l < del-alt.cactus.err) $(grep -c 'warning.*-c is ignored' del-alt.cactus.err) $(vg paths -L -x del-alt.cactus.vg | grep -c '^K')" "0 1 1 2" "long join clipping takes cactus's call"

# circular paths: C (1 20 9) and C2 (1-9) close on 9 to 1, and D jumps from 9 to 1. a circular path is taken from
# its first step to its last, so C is cut once, and C2, whose closing edge goes, is no collateral and stays whole
cp del-ref.gfa del-circ.gfa
printf "S\t20\tCCCCC\nL\t1\t+\t20\t+\t0M\nL\t20\t+\t9\t+\t0M\nL\t9\t+\t1\t+\t0M\n" >> del-circ.gfa
printf "P\tC\t1+,20+,9+\t*\nP\tC2\t1+,2+,3+,4+,5+,6+,7+,8+,9+\t*\nP\tD\t8+,9+,1+,2+\t*\n" >> del-circ.gfa
vg convert -g del-circ.gfa -v 2> /dev/null | vg circularize -p C -p C2 - > del-circ.vg
vg clip del-circ.vg -D 50 -P REF --span-only --max-collateral 0 > del-circ.cut.vg
is "$(vg paths -L -x del-circ.cut.vg | LC_ALL=C sort | tr '\n' ' ')" "C2 C[0-15] C[15-25] D[0-20] D[20-40] REF " "long join clipping splits a circular path into linear pieces"
is "$(vg view -j del-circ.cut.vg | jq -c '.path[] | select(.is_circular)' | wc -l) $(vg validate del-circ.cut.vg 2>&1)" "0 graph: valid" "long join clipping leaves no path closing on a cut edge"
is "$(vg clip del-circ.vg -d 2 -P REF | vg paths -L -x - | grep -c '^C\[')" "2" "clipping by depth splits a circular path"
# a protected circular path walks its closing edge too: D's jump on it is refused, and C2 stays circular
vg clip del-circ.vg -D 50 -P REF --span-only --protect-prefix C2 --join-table del-circ.tsv > del-circ.prot.vg
is "$(vg paths -L -x del-circ.prot.vg | LC_ALL=C sort | tr '\n' ' ')$(vg view -j del-circ.prot.vg | jq -r '.path[] | select(.is_circular) | .name') $(awk -F'\t' '$1 == 1 && $2 == "D" { print $45 }' del-circ.tsv)" "C2 C[0-15] C[15-25] D REF C2 refused_protected_edge" "long join clipping cuts no edge of a protected circular path"

vg clip del-ref.gfa -D 549755813888 -P REF > /dev/null 2>&1
is $? 1 "long join clipping refuses a -D of 2^39 or more"
vg clip del-ref.gfa -D 50 -P REF --span 0 > /dev/null 2>&1
status=$?
vg clip del-ref.gfa -D 50 -P REF --span 0 --gap-span 0 > /dev/null 2>&1
is "$status $?" "1 1" "long join clipping refuses to turn both rules off"
echo '{"node":[{"id":"1","sequence":"AAAA"},{"id":"5000000000","sequence":"CCCC"}],"edge":[{"from":"1","to":"5000000000"}],"path":[{"name":"REF","mapping":[{"position":{"node_id":"1"},"rank":"1"},{"position":{"node_id":"5000000000"},"rank":"2"}]}]}' | vg view -Jv - 2> /dev/null > del-bigid.vg
vg clip del-bigid.vg -D 50 -P REF > /dev/null 2>&1
is $? 1 "long join clipping refuses node ids that span 2^32 or more"

rm -f del-ref.gfa del-allele.gfa del-bubble.gfa del-collapse.gfa del-collapse.tsv del-shared.gfa del-hairpin.gfa del-hairpin-d.gfa
rm -f del-share.gfa del-alt.gfa del-alt.cut.vg del-dip.gfa del-dip.tsv del-alt.cactus.vg del-alt.cactus.err del-circ.gfa del-circ.vg del-circ.cut.vg del-bigid.vg
rm -f del-circ.tsv del-circ.prot.vg

# bridges: REF#0#chr1 is 1-60, of 100 bp nodes, and each haplotype is a W line "sample contig nodes...". 304 and
# 305 are all N
bridge() {
    local out=$1
    shift
    { echo "REF 0 chr1 $(seq -s ' ' 1 60)"; for w in "$@"; do echo "${w%% *} 1 ${w#* }"; done; } | awk -v OFS='\t' '
        { w[NR] = $0; for (i = 4; i <= NF; ++i) { node[$i] = 1; if (i > 4 && !(($(i-1) " " $i) in edge)) { edge[$(i-1) " " $i] = 1; e[++ne] = $(i-1) } } }
        END { a = ""; n = ""; for (k = 0; k < 25; ++k) { a = a "ACGT"; n = n "NNNN" }
              print "H", "VN:Z:1.1"
              for (k = 1; k <= 1000; ++k) if (k in node) print "S", k, (k == 304 || k == 305 ? n : a)
              for (r = 1; r <= NR; ++r) { split(w[r], f, " "); for (i = 5; i <= length(f); ++i) if (!((f[i-1] " " f[i]) in done)) { done[f[i-1] " " f[i]] = 1; print "L", f[i-1], "+", f[i], "+", "0M" } }
              for (r = 1; r <= NR; ++r) { split(w[r], f, " "); s = ""; for (i = 4; i <= length(f); ++i) s = s ">" f[i]; print "W", f[1], f[2], f[3], 0, 100 * (length(f) - 3), s } }' > $out
}
# the walks of a sample's W lines, as "contig:walk" in name order
walks() {
    vg view $1 | awk -v s=$2 '$1 == "W" && $2 == s { print $4 ":" $5 ":" $7 }' | LC_ALL=C sort | tr '\n' ' '
}
LJ="-P REF --support-window 50 --gap-flank 150 --exposure-support 2 --min-exposure 0"

# a clear majority: H1 (two W lines), H2 and H3 carry 201-203 between 10 and 11, X between 40 and 41. X's
# bridge is placed at 10-11 by the others, so X has a join into it and one out of it
bridge maj.gfa "H1 ctgA 9 10 201 202 203 11 12" "H2 ctgA 9 10 201 202 203 11 12" "H1 ctgB 8 9 10 201 202 203 11" "H3 ctgA 10 201 202 203 11" "X ctgX 39 40 201 202 203 41 42"
vg clip maj.gfa -D 1000 $LJ --join-table maj.tsv > maj.cut.vg
is "$(walks maj.cut.vg X)" "ctgX:0:>39>40 ctgX:200:>201>202>203 ctgX:500:>41>42 " "long join clipping cuts a bridge out of the haplotype that carries it elsewhere"
is "$(vg paths -L -x maj.cut.vg | grep -c '^H')" "4" "long join clipping leaves the bridge to the majority"
is "$(vg clip maj.gfa -D 1000 $LJ --no-projection | vg stats -E -)" "$(vg stats -E maj.gfa)" "long join clipping with only reference anchors does not see a bridge"
is "$(vg clip maj.gfa -D 1000 $LJ --join-table maj.t1.tsv -t 1 > /dev/null; vg clip maj.gfa -D 1000 $LJ --join-table maj.t4.tsv -t 4 > /dev/null; cmp maj.t1.tsv maj.t4.tsv && cmp maj.t1.tsv maj.tsv && echo same)" "same" "long join clipping writes the same table with any number of threads"
is "$(vg clip maj.gfa -D 1000 -P REF 2>&1 > /dev/null | grep -c 'min-exposure')" "1" "long join clipping warns when --min-exposure is above the support rule's span"

# a gref passenger: gref_REF#1#chr1_9_alt walks 40 201-203, so X's cut splits it. it keeps its 100 bp piece under
# -m, and the graph is cut as if it were not there
bridge gref.gfa "H1 ctgA 9 10 201 202 203 11 12" "H2 ctgA 9 10 201 202 203 11 12" "H1 ctgB 8 9 10 201 202 203 11" "H3 ctgA 10 201 202 203 11" "X ctgX 39 40 201 202 203 41 42" "gref_REF chr1_9_alt 40 201 202 203"
vg clip gref.gfa -D 1000 $LJ -m 150 > gref.cut.vg
vg paths -d -Q gref_ -x gref.cut.vg | vg view - | grep -v '^H' | LC_ALL=C sort > gref.rest.gfa
vg clip maj.gfa -D 1000 $LJ -m 150 | vg view - | grep -v '^H' | LC_ALL=C sort > maj.m.gfa
is "$(vg paths -L -x gref.cut.vg | grep -c '^gref_') $(cmp gref.rest.gfa maj.m.gfa && echo same)" "2 same" "long join clipping splits a gref path but counts it for nothing"

# a gap, then a shared stretch: A1-A3 carry 301-303 between 20 and 21. Z goes 22, N, 301-303, 350, 50: cut where
# its place jumps, after the stretch. Z2 goes 6, N, 301-303, 351, 45: cut at the N and after the stretch
bridge gap.gfa "A1 ctgA 19 20 301 302 303 21 22" "A2 ctgA 19 20 301 302 303 21 22" "A3 ctgA 19 20 301 302 303 21 22" "Z ctgZ 21 22 304 301 302 303 350 50 51" "Z2 ctgZ2 5 6 305 301 302 303 351 45 46"
vg clip gap.gfa -D 1000 $LJ --gap-span 1000 > gap.cut.vg
is "$(walks gap.cut.vg Z)" "ctgZ:0:>21>22>304>301>302>303>350 ctgZ:700:>50>51 " "long join clipping cuts after shared sequence a path reaches through N"
is "$(walks gap.cut.vg Z2)" "ctgZ2:0:>5>6 ctgZ2:200:>305>301>302>303>351 ctgZ2:700:>45>46 " "long join clipping cuts at N before shared sequence when the place jumps there too"
vg clip gap.gfa -D 1000 $LJ --gap-span 1000 --no-projection > gap.off.vg
is "$(walks gap.off.vg Z; walks gap.off.vg Z2)" "ctgZ:0:>21>22 ctgZ:200:>304>301>302>303>350>50>51 ctgZ2:0:>5>6 ctgZ2:200:>305>301>302>303>351>45>46 " "long join clipping with only reference anchors cuts at the N"

# 1 vs 1: P carries 401-402 between 10 and 11, Q between 40 and 41. the tie goes to the lower place
bridge tie.gfa "P ctgP 9 10 401 402 11 12" "Q ctgQ 39 40 401 402 41 42"
vg clip tie.gfa -D 1000 $LJ > tie.cut.vg
is "$(walks tie.cut.vg P; walks tie.cut.vg Q)" "ctgP:0:>9>10>401>402>11>12 ctgQ:0:>39>40 ctgQ:200:>401>402 ctgQ:400:>41>42 " "long join clipping breaks a tie for the lower place"

# a common structure: M1-M4 carry 501-502 between 10 and 11, N1-N3 between 40 and 41. the N joins have support 3
bridge common.gfa "M1 ctgM 9 10 501 502 11 12" "M2 ctgM 9 10 501 502 11 12" "M3 ctgM 9 10 501 502 11 12" "M4 ctgM 9 10 501 502 11 12" "N1 ctgN 39 40 501 502 41 42" "N2 ctgN 39 40 501 502 41 42" "N3 ctgN 39 40 501 502 41 42"
is "$(vg clip common.gfa -D 1000 $LJ --join-table common.tsv | vg stats -E -) $(awk -F'\t' '$1 == 1 && $17 == 3 && $45 == "."' common.tsv | wc -l)" "$(vg stats -E common.gfa) 6" "long join clipping leaves a structure 3 haplotypes share"
is "$(vg clip common.gfa -D 1000 $LJ --span-only | vg paths -L -x - | grep -c '^N')" "9" "long join clipping with --span-only cuts what 3 haplotypes share"

# collateral: BAD jumps from 10 to 50 through 601-602. a minigraph path also uses 602-50, with no join there: the
# cut goes to 601-602, unless --rule-edge, which -max-collateral 0 then refuses
bridge alt.gfa "BAD ctgB 9 10 601 602 50 51" "_MINIGRAPH_ s1 602 50 51"
is "$(vg clip alt.gfa -D 1000 $LJ | vg view - | awk '$1 == "L"' | grep -c '^L.601.+.602')" "0" "long join clipping cuts at the edge with the least collateral"
is "$(vg clip alt.gfa -D 1000 $LJ --rule-edge | vg paths -L -x - | grep -c '_MINIGRAPH_')" "2" "long join clipping at the rule's edge splits the paths that use it"
is "$(vg clip alt.gfa -D 1000 $LJ --rule-edge --max-collateral 0 --join-table alt.tsv | vg stats -E -) $(cut -f 45 alt.tsv | tail -1)" "$(vg stats -E alt.gfa) max_collateral" "long join clipping keeps to --max-collateral"
is "$(vg clip alt.gfa -D 1000 $LJ --rule-edge --max-collateral 0 --span-only --join-table alt.tsv | vg stats -E -) $(cut -f 45 alt.tsv | tail -1)" "$(vg stats -E alt.gfa) max_collateral" "long join clipping lets an option win over --span-only, before or after it"
# -d 3 rules out the alternative edge 601-602, which B1, B2 and B3 use, but not B1's rule edge 602-50: cut there.
# B2 and B3 make the same join (support 2), which the default (--max-support 1) leaves
bridge dfall.gfa "B1 ctgB 9 10 601 602 50 51" "B2 ctgC 9 10 601 602 30 31" "B3 ctgD 9 10 601 602 30 31" "_MINIGRAPH_ s1 602 50 51"
is "$(vg clip dfall.gfa -D 1000 $LJ --max-support 2 | vg paths -L -x - | grep -c _MINIGRAPH_) $(vg clip dfall.gfa -D 1000 $LJ --max-support 2 -d 3 --join-table dfall.tsv | vg paths -L -x - | grep -c _MINIGRAPH_) $(awk -F'\t' 'NR > 2 { print $1 ":" substr($2, 1, 2) ":" $44 ":" $45 }' dfall.tsv | tr '\n' ' ')" "1 2 1:B1:rule:chosen 1:B2:rule:chosen 1:B3:rule:chosen " "long join clipping cuts at the rule's edge when -d rules out the alternative"
is "$(vg clip dfall.gfa -D 1000 $LJ --join-table dfall1.tsv | vg paths -L -x - | grep -c '^B[23]\[') $(awk -F'\t' '$1 == 1 { print substr($2, 1, 2) ":" $17 ":" $45 }' dfall1.tsv | tr '\n' ' ')" "0 B1:1:chosen B2:2:. B3:2:. " "long join clipping leaves a join two haplotypes share by default"

# protection: GRC (say a second reference) jumps from 6 to 40 through N, Q shares that jump, and R leaves it at 304
# for 701 (support 3). with GRC protected, its join is listed but not chosen, and still counts for support; Q's is
# refused, as GRC walks both its edges; and R is cut at 304-701, the edge nearest the rule's that GRC does not walk
bridge prot.gfa "GRC ctgG 5 6 304 40 41" "Q ctgQ 5 6 304 40 41" "R ctgR 5 6 304 701 40 41"
PO="$LJ --gap-span 1000 --gap-max-support 0"
vg clip prot.gfa -D 1000 $PO --join-table prot.off.tsv > prot.off.vg
is "$(vg paths -L -x prot.off.vg | grep -c '\[') $(awk -F'\t' 'NR > 2 { print $1 ":" substr($2, 1, 3) ":" $44 ":" $45 }' prot.off.tsv | tr '\n' ' ')" "3 1:GRC:rule:chosen 1:Q#1:rule:chosen 1:R#1:rule:chosen " "long join clipping cuts a path it is not told to protect"
vg clip prot.gfa -D 1000 $PO --protect-prefix GRC --join-table prot.tsv > prot.vg
is "$(walks prot.vg GRC; walks prot.vg Q; walks prot.vg R)" "ctgG:0:>5>6>304>40>41 ctgQ:0:>5>6>304>40>41 ctgR:0:>5>6>304 ctgR:300:>701>40>41 " "long join clipping never splits a protected path, or cuts an edge it walks"
is "$(awk -F'\t' '$1 == 1 { print substr($2, 1, 3) ":" $17 ":" $27 ":" $34 ":" $44 ":" $45 }' prot.tsv | tr '\n' ' ')" "GRC:3:refused_protected_edge:2:rule:protected_path Q#1:3:refused_protected_edge:2:rule:refused_protected_edge R#1:3:refused_protected_edge:3:alt:chosen " "long join clipping lists a protected path's joins, which still count for support"
is "$(vg clip prot.gfa -D 1000 $PO --protect-prefix REF --protect-prefix GRC --join-table prot.ref.tsv | vg view - | md5sum) $(tail -n +2 prot.ref.tsv | md5sum)" "$(vg view prot.vg | md5sum) $(tail -n +2 prot.tsv | md5sum)" "long join clipping keeps a -P path a reference when it is protected too"
is "$(vg clip prot.gfa -D 1000 $PO --protect-prefix REF 2>&1 > prot.ref.vg | grep -c 'protects nothing') $(cmp prot.ref.vg prot.off.vg && echo same)" "1 same" "long join clipping protecting only the reference changes nothing"

# rounds: G1 and G2 jump from 6 to 40 through N, S from 20 to 30. the gap rule (any support) cuts G1 and G2 first;
# S is not exposed until they are gone, so the support rule (exposure 500 bp or more) cuts it in round 2
bridge rounds.gfa "G1 ctgG 5 6 304 40 41" "G2 ctgG 5 6 305 40 41" "S ctgS 19 20 701 30 31"
RO="$LJ --gap-span 1000 --gap-max-support 0 --min-exposure 500"
vg clip rounds.gfa -D 1000 $RO --join-table rounds.tsv > rounds.cut.vg
is "$(awk -F'\t' 'NR > 2 { print $1 ":" substr($2, 1, 2) ":" $43 ":" $45 }' rounds.tsv | tr '\n' ' ')" "1:G1:gap:chosen 1:G2:gap:chosen 1:S#:.:. 2:S#:support:chosen " "long join clipping repeats until nothing is chosen"
is "$(walks rounds.cut.vg S)" "ctgS:0:>19>20>701 ctgS:300:>30>31 " "long join clipping cuts what an earlier round exposes"
is "$(vg clip rounds.gfa -D 1000 $RO --max-rounds 1 2>&1 >/dev/null | grep -c 'stopping after 1 rounds')" "1" "long join clipping stops after --max-rounds"
# with -m 250, G1 and G2 lose their 200 bp first pieces in round 1, and S its last in round 2
vg clip rounds.gfa -D 1000 $RO -m 250 > rounds.m.vg
is "$(walks rounds.m.vg G1; walks rounds.m.vg G2; walks rounds.m.vg S)" "ctgG:200:>304>40>41 ctgG:200:>305>40>41 ctgS:0:>19>20>701 " "long join clipping with -m drops short pieces in each round"
# the gap rule is off unless --gap-span is given: G1 and G2 have N at the junction but no exposure, so by default
# nothing is cut (and the N columns are still filled in)
is "$(vg clip rounds.gfa -D 1000 $LJ --min-exposure 500 --join-table rounds.def.tsv | vg stats -E -) $(awk -F'\t' 'NR > 2 { print $1 ":" substr($2, 1, 2) ":" $19 ":" $43 ":" $45 }' rounds.def.tsv | tr '\n' ' ')$(vg clip rounds.gfa -D 1000 $LJ --min-exposure 500 --gap-span 1000 | vg paths -L -x - | grep -c '^G1')" "$(vg stats -E rounds.gfa) 1:G1:100:.:. 1:G2:100:.:. 1:S#:0:.:. 2" "long join clipping leaves the gap rule off unless --gap-span is given"

rm -f maj.gfa maj.cut.vg maj.tsv maj.t1.tsv maj.t4.tsv gap.gfa gap.cut.vg gap.off.vg tie.gfa tie.cut.vg common.gfa common.tsv alt.gfa alt.tsv rounds.gfa rounds.cut.vg rounds.tsv
rm -f gref.gfa gref.cut.vg gref.rest.gfa maj.m.gfa dfall.gfa dfall.tsv dfall1.tsv rounds.m.vg rounds.def.tsv
rm -f prot.gfa prot.off.tsv prot.off.vg prot.tsv prot.vg prot.ref.tsv prot.ref.vg

vg clip graphs/snarl-clip.gfa -A 2 -d 2 -P x > sc-A2d2.gfa
is "$(vg find -x sc-A2d2.gfa -n 4 | wc -l)" "0" "Node 4 correctly clipped with snarl length and depth filter"
is "$(vg stats sc-A2d2.gfa -N)" "14" "No other nodes were clipped with snarl length and depth filter"

rm -f sc-A2d2.gfa

vg clip graphs/chain-clip.gfa -A 2 -d1 -P x -g > sc-A2d1g.gfa
is "$(vg stats -E sc-A2d1g.gfa)" "30" "One net edges clipped"
is "$(vg stats -N sc-A2d1g.gfa)" "22" "No other nodes were clipped with net edge filter"

rm -f sc-A2d1g.gfa

# graph reference (gref) paths ride through clipping: they add no depth, and are cut wherever their
# nodes and edges go.  a and b share an insertion (5 7) that only a lengthens (6).  the gref covers it
# with one fragment, 5 6 7, which -d 2 has to cut around 6 rather than keep 6 for
printf "S\t1\tAAAA\nS\t2\tCC\nS\t3\tGG\nS\t4\tTTTT\nS\t5\tGATTACA\nS\t6\tCCCC\nS\t7\tTTTTTT\nS\t8\tAAAA\n" > gref-clip.gfa
for e in "1 2" "1 3" "2 4" "3 4" "4 8" "4 5" "5 6" "6 7" "5 7" "7 8"; do set -- $e; printf "L\t$1\t+\t$2\t+\t0M\n"; done >> gref-clip.gfa
printf "P\tx\t1+,2+,4+,8+\t*\nP\ta\t1+,3+,4+,5+,6+,7+,8+\t*\nP\tb\t1+,3+,4+,5+,7+,8+\t*\n" >> gref-clip.gfa
vg paths -x gref-clip.gfa -Q x --compute-gref --min-gref-len 1 > gref-clip.vg
vg clip -d 2 -P x gref-clip.vg > gref-clip.d2.vg
is "$(vg view gref-clip.d2.vg | awk '$1=="S" && $2==6' | wc -l | tr -d ' ')" "0" "depth clipping removes a node that only a gref path adds depth to"
is "$(vg paths -E -x gref-clip.d2.vg -Q gref_x_1_alt | sort | tr '\t\n' ': ')" "gref_x_1_alt[0-7]:7 gref_x_1_alt[11-17]:6 " "depth clipping cuts a gref path around the node it removes, in its own coordinates"
diff <(vg clip -d 2 -P x gref-clip.gfa | vg view - | grep -v ^H | sort) <(vg paths -d -Q gref_x -x gref-clip.d2.vg | vg view - | grep -v ^H | sort) > /dev/null
is "$?" "0" "depth clipping a graph with gref paths gives the graph clipping it without them does"
is "$(vg clip -d 2 -P x -m 12 gref-clip.vg | vg paths -E -x - -Q gref_x_1_alt | wc -l | tr -d ' ')" "2" "gref pieces shorter than -m are kept"

rm -f gref-clip.gfa gref-clip.vg gref-clip.d2.vg
