# A second structure error the two-route protocol caught — menthofuran

3 December 2026. Recorded here because the project's standing rule is that errors found in
curation are written down rather than quietly fixed, and because this one ran in the
*opposite* direction from the terbinafine case and so tests the other half of the protocol.

## What happened

Building the pulegone → menthofuran row, I submitted the IUPAC name

    (7aR)-4,7a-dimethyl-5,6,7,7a-tetrahydro-1-benzofuran

to OPSIN. OPSIN parsed it faithfully and returned

    CC1=C2C=CO[C@]2(C)CCC1        InChIKey BJDCVWBYHKUUHB-SNVBAGLBSA-N

The independent public record (ChEBI:50542, *menthofuran*, IUPAC name
*3,6-dimethyl-4,5,6,7-tetrahydro-1-benzofuran*) gives

    Cc1coc2c1CCC(C)C2             InChIKey YGWKXXYGDYYFJU-UHFFFAOYSA-N

The **first InChIKey block differs** — `BJDCVWBYHKUUHB` against `YGWKXXYGDYYFJU` — so this is
not a stereochemical disagreement. The two names describe different constitutions. My name
placed one methyl on the ring-fusion carbon as a quaternary centre and left the furan ring
non-aromatic; menthofuran is an aromatic 3,6-dimethyl-tetrahydrobenzofuran. **My name was
wrong, and the public record is right.**

## Why it matters, and why it was caught

The name came from my own recall, not from a curated set, and it was wrong in a way that
produced a perfectly valid molecule — so nothing downstream would have complained. A
generator asked to reach it would have missed, the miss would have been scored, and the
benchmark would have carried a species that does not exist in pennyroyal metabolism.

The terbinafine error in v0.3 was caught the other way round: the gold set held a wrong
*name*, and OPSIN rendered it into a visibly wrong structure. Here OPSIN was faithful to a
wrong name, and only the second, independent route exposed it. That is the argument for
running both routes rather than treating them as interchangeable fallbacks: each catches a
class of error the other absorbs.

It is also the third citation-or-structure-from-memory error in this project
(MetabolEx's first author; terbinafine's TBF-A name; this), and the second this run — the
other being diethylene glycol, where I had 2-HEAA as the nephrotoxin and the primary
literature has diglycolic acid. Two in one sitting is worth noticing. The common shape is
a detail that is *almost* right and entirely plausible.

## What was done

`route_a_records.tsv` carries the ChEBI record as the source of truth for menthofuran and
`build_candidates.py` no longer submits the name to OPSIN. The flat (stereochemistry
unspecified) ChEBI entry is used rather than the stereo-specified `(-)`-menthofuran entry
(CHEBI:50544, `(6S)`-), because no source consulted in this run states the configuration of
the menthofuran formed from (R)-(+)-pulegone in humans, and assigning it would be a guess of
exactly the kind this note is about.

## What should change in the protocol

The structure-provenance protocol as written treats Route A and Route B as alternatives,
with Route B available when no public record exists. That is still correct for a name drawn
from a *curated* set, where the name has its own provenance. It is **not** sufficient when
the curator supplies the name, as happened for every new row here. For new entries, where a
public record exists it should be fetched and compared even when OPSIN succeeds, and
agreement of the first InChIKey block should be asserted rather than assumed.

`build_candidates.py` now does assert that, for every Route A row.
