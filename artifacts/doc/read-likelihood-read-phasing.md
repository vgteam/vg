# Read phasing and re-genotyping

`vg call --read-likelihood` phases each linkage chain from the panel, as the linkage model's Viterbi
path (see [Phasing from the panel](read-likelihood-linkage-model.md#phasing-from-the-panel)). Two
optional steps, which every `--preset` turns on, then use the reads' evidence again, with statistics
of their own rather than the linkage model's:

- **Read phasing** (`--read-phasing`) re-decides the phases from reads that span several sites.
- **Re-genotyping** (`--regenotype`) uses the phase to correct each site's likelihoods, so that the
  next linkage pass chooses the genotypes from the corrected likelihoods. It needs read phasing.

Both work from the evidence that direct genotyping keeps for each read of a site: its mismapping
probability $e_r$ and its relative likelihood $p_{ra}$ under each candidate allele $a$ (see [The
direct call](read-likelihood-genotyping.md#the-direct-call)). Read phasing ends every round, and
re-genotyping starts every round after the first (see [Passes and
rounds](read-likelihood-genotyping.md#passes-and-rounds)). The caller as a whole, and the terms used
here, such as phaseable site, phase set, strand and nested haploid chain, are described in
[read-likelihood-genotyping.md](read-likelihood-genotyping.md); how the options turn these steps on
is under [Phasing](read-likelihood-genotyping.md#phasing) there. The code is in `read_phasing.hpp`
and `read_phaser.hpp` (read phasing), `read_strands.hpp` (each read's strand) and `regenotype.hpp`
(the correction).

## Notation

$e_r$, $p_{ra}$ and $\bar L$ are those of the [direct genotyping
page](read-likelihood-direct-genotyping.md#notation). The other symbols are this page's own.

| Symbol | Meaning |
|---|---|
| $r$; $s$, $t$ | a read; phaseable sites |
| $a_0, a_1$ | a site's alleles on strand 0 and strand 1 |
| $v_a$ | the allele-length weight of allele $a$ |
| $q_{rs}$ | the probability that read $r$ carries $a_0$ at $s$, given that it came from one of the two strands |
| $c_{rs}$ | the probability that it came from one of them, rather than being mismapped |
| $\mathrm{link}(s, t)$ | what the reads shared by $s$ and $t$ say of their phases, in $\log_{10}$ units |
| $p(d)$ | the probability that the panel phases two sites $d$ bases apart as the reads would |
| $\lambda$, $f$ | the panel's rate of switches per base, and its probability of a flip at a site |
| $S$ | the sum of the votes at a break of the phase chain |
| $\omega$ | a phase run's correlation with the phase run before it |
| $\Lambda_{rs}$, $y_{rs}$ | read $r$'s strand log-odds at $s$, and the same after tempering |
| $\tau$, $C$ | the temper and the ceiling of the tempering |
| $\pi_{ra}$ | read $r$'s own weight for allele $a$ |

## Read phasing

A read that spans two phaseable sites shows directly whether their alleles lie on the same strand.
Read phasing uses such reads to re-decide the phase of each phaseable site, within the phase sets
the panel gave. It changes phases and keeps every genotype.

Read phasing takes one phase set at a time, and its phaseable sites in order of position. A site of
an off-reference chain is placed at its parent's position plus its offset along an allele of the
parent's chosen genotype (see [Transitions](read-likelihood-linkage-model.md#transitions)).

### What each read says

Take a read $r$ of a phaseable site $s$, and let $a_0$ and $a_1$ be the site's alleles on strand 0
and strand 1 in its current phase. For $k \in \lbrace 0, 1 \rbrace$, let
$x_{rsk} = (1 - e_r) v_{a_k} p_{r a_k}$, where $e_r$ is the read's mismapping probability and
$p_{r a_k}$ its relative likelihood under $a_k$ at $s$ (see [The direct
call](read-likelihood-genotyping.md#the-direct-call)). The **allele-length weights** are

$$
v_{a_k} = \frac{\lvert a_k \rvert + \bar L - 1}{\left(\lvert a_0 \rvert + \bar L - 1\right) +
\left(\lvert a_1 \rvert + \bar L - 1\right)}
$$

where $\lvert a \rvert$ is the total sequence length of allele $a$'s walk, boundary nodes included,
and $\bar L$ is the mean length of the reads that begin in the site's rate window, or of the site's
own reads if none does (see
[Depth term inputs](read-likelihood-direct-genotyping.md#depth-term-inputs)). A read overlapping
$a$ can start at $\lvert a \rvert + \bar L - 1$ positions, so the weights estimate the share of the
site's reads that come from each strand. `--flat-mixture` sets both to $1/2$. A read with
$x_{rs0} + x_{rs1} = 0$ is not used at $s$. For each read used, vg keeps:

- $q_{rs} = x_{rs0} / (x_{rs0} + x_{rs1})$, the probability that the read carries $a_0$, given
  that it came from one of the two strands;
- $c_{rs} = (x_{rs0} + x_{rs1}) / (x_{rs0} + x_{rs1} + e_r)$, the probability that it did come from
  one of them, rather than being mismapped, with a mismapped read taken to fit with relative
  likelihood 1, as in the read term;
- its **confidence**,
  $-10 \log_{10}\left(1 - \max(x_{rs0}, x_{rs1}) / (x_{rs0} + x_{rs1} + e_r)\right)$, the
  phred-scaled probability that its better allele is wrong.

A read is identified by its name, so the two mates of a pair are one read. Where both mates are
used at one site, they come from one molecule and often read the same bases, so the site keeps
only the mate with the higher confidence (on a tie, the larger $q_{rs}$, then the larger $c_{rs}$),
and everything below counts each read once.

### Links between sites

Two sites $s$ and $t$ are **linked** by each read they share that tells both their alleles apart,
that is, whose term in the link below is not 0. For a shared read $r$, let

$$
m_r = q_{rs} q_{rt} + (1 - q_{rs})(1 - q_{rt})
$$

This is the probability that the read carries the same strand's allele at both sites, under the
sites' current phases. The read is assumed to report this relation truly with probability
$\gamma_r = c_{rs} c_{rt}$, and to be a coin flip otherwise. The link is

$$
\mathrm{link}(s, t) = \sum_{r} \log_{10} \frac{\gamma_r m_r + (1 - \gamma_r)/2}{\gamma_r (1 - m_r) + (1 - \gamma_r)/2}
$$

A positive link favours the two sites' current phases. A link's **size** is its absolute value.
`--phase-cap`, when not 0, limits the size of each link, and of each phase run's vote in stage 4
below.

### Reliable sites

A site's **reliability** is the mean confidence of its reads, and the site is **reliable** if this
is at least `--phase-min-q`. Consider a read with $e_r = \epsilon_{\min}$, the floor on $e_r$ set
by `--mismap-min`, at a site whose two alleles have equal length. If the read fits one allele
perfectly and the other not at all, its confidence is
$-10 \log_{10}\left(\epsilon_{\min} / (\epsilon_{\min} + (1 - \epsilon_{\min})/2)\right)$, the
**heterozygous score ceiling**. A read that favours the longer of two unequal alleles can have a
higher confidence. Under read phasing, vg rejects a `--phase-min-q` above the ceiling, since sites
whose alleles are of similar length could not reach it.

Two kinds of site do not follow this rule. A site with an [assembled
allele](read-likelihood-genotyping.md#allele-assembly---assemble-alleles) counts as reliable
whatever its reliability: it can be far longer than a read, so that most of its reads lie where its
alleles are equal, while those at its two ends link it to its neighbours. And a site does not **give
strands** when its chosen genotype is not the best one under the direct pass's likelihoods alone.
Such a site is ordered by the reads like any other, but does not join the phase chain, and tells
nothing about the strands of its reads at other sites.

### Deciding the phases

To **flip** a site is to reverse its phase. For each site, read phasing decides whether to flip it
against the phase the panel gave. It phases the reliable sites first, each relative to the one
before it, and then every other site on its own. A wrong link between reliable sites flips every
site after it, while a wrong decision for another site flips only that site.

Four terms are used throughout:

- The **phase chain** is the series of a phase set's reliable sites that give strands, in order of
  position.
- A **break** is a place in the phase chain where the reads do not firmly link two neighbouring
  sites. Breaks divide the phase chain into **pieces**.
- The **panel's vote** is the weight given to the panel's phase of two sites, in the units of a
  link. It falls with the distance between them (see [The panel's errors](#the-panels-errors)). A
  site is **panel-ordered** if the panel orders its two alleles (see [Phasing from the
  panel](read-likelihood-linkage-model.md#phasing-from-the-panel)). Only such sites have a panel's
  vote.
- A **phase run** is a stretch of one or more pieces that reads join, so that reads fix the phases
  of its sites relative to each other (see [Phase runs](#phase-runs)).

Each phase set goes through five stages.

#### Stage 1: phase chain

Each site of the phase chain is linked to the next. The chain breaks wherever no read links two
neighbouring sites, or the size of their link is below `--phase-break` $\log_{10}$ units. The first
site of each piece keeps its phase. Each later site is flipped relative to the site before it if
their link, taken in the panel's phases, is negative.

#### Stage 2: relink

This stage decides, at each break from left to right, whether to flip the later piece as a whole.

1. Take the last `--phase-relink` sites of the piece before the break and the first `--phase-relink`
   sites of the piece after it, or all of a piece's sites if it has fewer. Sum the links between
   every site on one side and every site on the other, in the current phases.
2. If the panel's error rates are fitted, add the panel's vote for its phase of two sites: the
   nearest panel-ordered sites on either side of the break. The one after must be in the later
   piece. The one before can be in an earlier piece, if every break between it and this one is
   decided.
3. A break is **decided** if this sum, $S$, is not 0. If $S$ is negative, flip every site of the
   later piece.

A series of pieces whose breaks are all decided now has fixed phases within it, but may be reversed
as a whole. It is flipped as a whole if its first panel-ordered site would otherwise not keep the
panel's phase. A series with no such site stays as it is.

#### Stage 3: coherence

This stage removes phase-chain sites whose reads disagree with the rest of the phase chain. Take a
read that spans two or more phase-chain sites, and one of those sites, $s$. The read's other
phase-chain sites $t$ vote for the strand it came from. Strand 0 scores
$\sum_t \log_{10}(c_{rt} q_{rt} + (1 - c_{rt})/2)$, strand 1 scores
$\sum_t \log_{10}(c_{rt}(1 - q_{rt}) + (1 - c_{rt})/2)$, and the higher score wins. The read
**agrees** at $s$ if $q_{rs}$ lies on the winning strand's side of $1/2$. Every $q$ here is taken in
the current phase.

A site's **coherence** is the fraction of its reads that agree, counting only reads that span
another phase-chain site. A site is removed from the phase chain if its coherence is below
`--phase-coherence` and it has at least a fixed number of counted reads (in `read_phase_flips`). If
any site is removed, stages 1 and 2 run again on the sites left, from the panel's phases, and then
this stage runs again. It stops when it removes no site, or after it has removed sites
`--phase-coh-rounds` times (once if that is 0). It runs only on a phase chain of at least 3 sites,
and removes sites only when at least 2 would be left. `--phase-coherence 0` skips it.

#### Stage 4: hang

Each phaseable site $t$ that is not in the phase chain is now **hung** from it: phased on its own,
by votes for keeping its phase (positive) or flipping it (negative). Two kinds of vote are added,
and a tie keeps the phase.

- **Reads.** The voters are the phase-chain sites nearest to $t$, up to $\lfloor H/2 \rfloor + 1$ on
  each side, where $H$ is `--phase-hang`. Each phase run among them has one vote, given below.
- **The panel**, if $t$ is panel-ordered. It votes to keep the phase of $t$ relative to the nearest
  panel-ordered site of the phase chain. So it favours flipping $t$ if that site was flipped, and
  keeping its phase if not. The weight is the panel's vote at the distance between the two, or
  `--phase-prior` where the error rates are not fitted.

For a phase run's vote, let $U$ be the voters of that phase run that read $r$ spans. The read's
alleles there have the likelihoods

$$
L_{r0} = \prod_{u \in U} \left(c_{ru} q_{ru} + \frac{1 - c_{ru}}{2}\right), \qquad L_{r1} = \prod_{u
\in U} \left(c_{ru} (1 - q_{ru}) + \frac{1 - c_{ru}}{2}\right)
$$

if it came from strand 0 and from strand 1, in the current phases. In the phase the panel gave $t$,
the read's allele at $t$ has likelihood $g_r = c_{rt} q_{rt} + (1 - c_{rt})/2$ on strand 0 and
$h_r = c_{rt} (1 - q_{rt}) + (1 - c_{rt})/2$ on strand 1. The vote is

$$
\sum_r \log_{10} \frac{L_{r0} g_r + L_{r1} h_r}{L_{r0} h_r + L_{r1} g_r}
$$

A read thus counts once for each phase run, however many of its sites it spans. Otherwise one long
read could outweigh the panel by counting its allele at $t$ once for each site. With one voter, the
vote is the link between it and $t$.

#### Stage 5: order by reads alone

Some sites that are not panel-ordered share no informative read with their voters in stage 4, so
nothing has ordered them yet. All other sites count as **ordered**. This stage goes over the
unordered sites in order of position, twice. A site's voters are again the nearest ones, up to
$\lfloor H/2 \rfloor + 1$ on a side. Each votes with its link to the site, in the current phases,
and the site is flipped if the sum is negative.

1. **Against ordered sites.** The voters are the nearest ordered sites on each side that give
   strands. The sites that this step has already ordered can vote too. A site that reads link to at
   least one voter becomes ordered.
2. **Against each other.** The voters of each site left are the nearest sites before it that are
   also left. A site with no link to any of them keeps the phase it had, which is arbitrary.

When read phasing flips a site, its alleles change strands, and so does every nested haploid chain
that takes its strand from them, directly or through another nested haploid chain. A diploid
nested site keeps its own phase, which read phasing decides like any other site's.

### Phase runs

Reads fix the phases of one phase run's sites relative to each other, but not relative to another
phase run's. Two neighbouring pieces are in one phase run if reads link across the break between
them and $S$ has the sign of the reads' links alone. So a phase run starts at each break that no
read links, and at each break where the panel's vote outweighed the reads.

Each site is given the phase run its phase is relative to:

| Site | Its phase run |
|---|---|
| in the phase chain | the one it is part of |
| hung in stage 4 | the one whose reads' vote agrees with the phase the site took and is the largest; on a tie, the earlier one |
| hung, where no phase run's vote agrees | that of the site whose panel phase it kept, if the panel's vote agrees; otherwise none |
| ordered in the first step of stage 5 | the one whose links to the site agree with the phase it took and add up to the most |
| ordered in the second step of stage 5 | a new one for each set of sites that reads join |

Each phase run but the first of a phase set has a **run correlation** $\omega$ with the one before
it: $\omega = 2p - 1$, where $p = 1/(1 + 10^{-\vert S \vert})$ is the probability that the decision
at the break between them is right. At a break that no read links, this is the panel's $2 p(d) - 1$.
$\omega$ is 0 for a phase run that nothing related to the one before it, and for one made in stage
5.

Read phasing orients two phase runs of a phase set against each other as the reads would with
probability $(1 + \prod \omega)/2$. The product is over the phase runs after the earlier one, up to
the later one. This treats the errors at different breaks as independent. They are not where one
panel-ordered site is the nearest to two breaks: its flip then counts twice, which understates the
probability. For phase runs of different phase sets the probability is $1/2$.

### The panel's errors

The panel's phase is weighed by how often it is wrong. It errs in two ways. A **switch** reverses
the phase of every site after it, and switches fall at random at a rate $\lambda$ per base. A
**flip** of the panel reverses the phase of one site, with probability $f$ at each site. The panel
then phases two sites $d$ bases apart as the reads would with the probability of an even number of
errors between them,

$$
p(d) = \frac{1 + (1 - 2f)^2 e^{-2 \lambda d}}{2},
$$

which falls to $1/2$ with distance. The panel's vote is $\log_{10}(p(d) / (1 - p(d)))$.

$\lambda$ and $f$ are fitted before any phase set is phased, from the pieces of stage 1 over all
phase sets. Within a piece the reads fix the relative phase of every two sites. So each two
successive panel-ordered sites of a piece show whether the panel phases them as the reads do. The
rates are those that maximise the likelihood of these pairs under $p$, from a fixed grid. With too
few pairs (`PANEL_FIT_MIN_PAIRS` in `read_phasing.cpp`), nothing is fitted. Then only reads decide a
break, and stage 4 weighs the panel's phase by `--phase-prior`.

## Re-genotyping from the phase

In the site likelihood, every read of a site has the same [mixture
weights](read-likelihood-direct-genotyping.md#mixture-weights): the probabilities that it came from
each strand, before its bases at the site are seen. Once sites are phased, a read's alleles at the
other phaseable sites it spans show which strand it more likely came from. Re-genotyping uses this
to give each read its own weights, tilted towards the strand its other sites place it on, and so
corrects each site's likelihoods. The quantities $e_r$, $p_{ra}$, $q_{rt}$, $c_{rt}$ and the
allele-length weights $v$ are those of [Read phasing](#read-phasing). $\sigma$ is the logistic
function, and $\mathrm{logit}$ is its inverse.

### Strand log-odds

A read's **strand log-odds** at site $s$, $\Lambda_{rs}$, measures how strongly its other sites
place it on strand 0. Each other phaseable site $t$ that gives strands, and at which $r$ is used,
adds one term: the natural-log odds that the read came from strand 0, with $q_{rt}$ taken in the
phase read phasing chose, from the mate the site keeps.

$$
\Lambda_{rs} = \sum_{t \neq s} \ln \frac{c_{rt} q_{rt} + (1 - c_{rt})/2}{c_{rt}(1 - q_{rt}) + (1 - c_{rt})/2}
$$

Leaving out $s$ keeps a site from confirming its own genotype. The sum is taken only over sites
whose strands can be compared with each other and with those of $s$. Each phase set labels its
strands independently, and within a phase set, reads do not fix one [phase run](#phase-runs)'s
strands against another's. The first case below that fits gives the value:

| The read's sites | $\Lambda_{rs}$ |
|---|---|
| lie in more than one phase set, or in another than that of $s$ | 0 |
| lie in more than two phase runs, counting $s$ if the read is used there | 0 |
| other than $s$, lie in two phase runs, one of them that of $s$ | the sum over the sites in the phase run of $s$ |
| other than $s$, lie in two phase runs, neither that of $s$ | of the two phase runs' sums, the larger in magnitude |
| other than $s$, lie in one phase run or none | the sum over all of them, those in no phase run included |

The phase run that $\Lambda_{rs}$ comes from is the read's phase run at $s$. A site that the linkage
model did not phase has no phase set, and there the second half of the first case does not apply.

### Tempering

The terms of $\Lambda_{rs}$ are not independent evidence. A wrong phase at some of the read's
sites, or an error that the read makes the same way at several sites, enters several terms at once.
So $\Lambda_{rs}$ overstates how sure the strand is. The **tempered** strand log-odds is

$$
y_{rs} = \mathrm{logit}\left(C \sigma(\tau \Lambda_{rs}) + (1 - C)/2\right)
$$

where $\tau$ is the **temper** (`--regeno-temper`) and $C$ is `--regeno-ceiling`. With $C = 1$,
$y_{rs} = \tau \Lambda_{rs}$. A smaller $C$ keeps the probability of either strand between
$(1 - C)/2$ and $(1 + C)/2$.

Unless `--regeno-temper` is given, $\tau$ is fitted once, from the phase that read phasing gave
before the first correction. The fit uses $\Lambda'_{rs}$, each read's sum over all its other sites
of the phase set, whatever their phase runs. Each read at each phaseable site $s$ gives an
**observation** when $\Lambda'_{rs} \neq 0$ and $q_{rs} \neq 1/2$. Each of the two points to a
strand: $\Lambda'_{rs}$ to strand 0 when it is positive, $q_{rs}$ to strand 0 when it is above
$1/2$, and each to strand 1 otherwise. The observation records whether they point to the same
strand. The observations are sorted by $\vert \Lambda'_{rs} \vert$ and grouped into bins. Every bin
but the last holds the larger of a fixed number and a fixed fraction of the observations, and the
last holds the remainder (`RegenotypeParams::fit_min_per_bin` and `fit_bins`). For each bin, the
tempered probability of the strand, $C \sigma(\tau \vert \Lambda' \vert) + (1 - C)/2$ at the bin's
mean $\vert \Lambda' \vert$, predicts its rate of agreement. $\tau$ is chosen from a fixed grid,
with $C$ held at its given value, to minimise the squared difference between the predicted and
observed rates, with each bin weighted by its size. The fit treats the strand that $q_{rs}$ points
to as true, so errors in $q_{rs}$ lower the fitted $\tau$. With too few observations, $\tau$ is 0
and re-genotyping leaves the likelihoods as they were.

### Likelihood correction

Take a genotype of two different alleles, $a$ on strand 0 and $b$ on strand 1, whose allele-length
weights are $v_a$ and $v_b$. Each read gets its own weights

$$
\pi_{ra} = \frac{v_a e^{y_{rs}}}{v_a e^{y_{rs}} + v_b}, \qquad \pi_{rb} = 1 - \pi_{ra}
$$

The correction added to $\ln \mathcal{L}(G)$ sums over the site's reads $R$:

$$
\sum_{r \in R} \left[ \ln\left((1 - e_r)(\pi_{ra} p_{ra} + \pi_{rb} p_{rb}) + e_r\right) - \ln\left((1 - e_r)(v_a p_{ra} + v_b p_{rb}) + e_r\right) \right]
$$

A genotype other than the chosen one has no phase. So each heterozygous genotype, the chosen one
included, is scored under both assignments of its alleles to the strands, and the larger correction
is kept. Homozygous genotypes are unchanged and have no assignment to choose, so this choice can
only favour heterozygous genotypes.

Where the site's reads take their strands from more than one phase run, the sum is taken by group:

1. The reads are split into groups by their phase run at $s$. The **frame group** is that of the
   site's own phase run if a read with nonzero $\Lambda_{rs}$ comes from it, and otherwise the one
   with the most such reads. It also holds the reads with $\Lambda_{rs} = 0$.
2. For each assignment of the alleles to the frame group's strands, let $A$ be another group's sum
   under the same assignment, and $B$ its sum under the opposite one. The group adds
   $\ln(p e^A + (1 - p) e^B)$, where $p$ is the probability that read phasing orients its phase run
   against the frame group's as the reads would (see [Phase runs](#phase-runs)).
3. The larger of the two assignments' totals is kept.

Both terms of the correction use the allele-length weights $v$, while the site likelihood's read
term uses the mixture weights. The two agree when the alleles have the same length and neither
visits a node twice; otherwise the corrected likelihood only approximates the one with per-read
weights.

### Nested haploid chains

At a site of a nested haploid chain, each genotype is a single allele on one strand, so there are no
weights to tilt. Instead, a read is made less informative when the phase places it on the other
strand. Let $y$ be the read's tempered strand log-odds towards the chain's strand, and
$\eta = \min(1, e^{y})$. Each of the read's relative likelihoods $p$ becomes $\eta p + 1 - \eta$.
$\eta$ is 1 when $\tau = 0$ or when the read points to the chain's strand, so those reads are
unchanged.

The chain lies on one of the two alleles of an enclosing site: the nearest one that is not itself in
a nested haploid chain. If that site is phaseable, the chain's strand is named in its phase run, and
the table under [Strand log-odds](#strand-log-odds) uses that phase run as that of $s$. The reads
are grouped as under [Likelihood correction](#likelihood-correction). The frame group is that of the
chain's phase run or, where that is not known, of the phase run that most reads with nonzero
$\Lambda_{rs}$ come from. For each other group, $A$ is its sum with the chain on the strand the
frame group has it on, and $B$ its sum with the chain on the other strand.

`--no-regeno-haploid` turns this off.
