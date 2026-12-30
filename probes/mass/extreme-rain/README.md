# mass/extreme-rain

**More rain cannot mean less runoff, nor more runoff than was added.**

## The physics

Take a record and scale its largest storm by two, five and ten. Ten times
the largest day of a temperate record is usually over half a metre of rain
in a day, outside anything a training record holds. Three things stay exact
along that ladder. Integrated runoff cannot fall when more rain is added.
No rung can add more runoff than it added rain, because runoff has to be
rain or stored water. And across the whole ladder most of the added rain
must run off: evaporation is bounded by demand and storage by capacity,
and a storm several times larger than either has nowhere else to go. On
every rung, what runs off cannot exceed what fell plus what the catchment
could have held.

## What it measures

Four variants of the same weather, with one day scaled: the largest that
falls as rain, outside the last 60 days. When the record ends, an exact model
can still hold a storm below the snow threshold as snow, and a slow store can
still hold a storm from the last days, so both are skipped. The criterion sorts
the variants by rain, checks each rung for a fall in runoff or a rise beyond the
rain added, checks the whole ladder and its last rung alone for at least a
tenth of the added rain returning as runoff, and checks every variant
against the absolute bound.

What fails it: `reference_saturating`, the reference bucket with its daily
runoff capped at 25 mm, which is what a learned response looks like at the
edge of its data. On the first gate seed, scaling the storm from one to ten
adds 997 mm of rain and not a millimetre of its runoff. The in-sample
leaker, which loses just over half of any rain above what it has seen,
passes: there it still returns 0.45 of the added rain on every rung,
monotone and bounded. Extrapolation that loses water is caught by the
closure probes; this one catches responses that flatten, turn down, or
amplify.

The last rung has its own floor because a capped response can hide behind
the lower ones. When the storm falls on dry soil, the soil fills on the way
up the ladder and drains later, so `reference_saturating` returned over a
tenth of the added rain overall and passed version 1 on 214 of 300 fresh
seeds. From five to ten times the storm it returns nothing on most seeds.
On a dry enough start the five-times storm does not fill the soil either, and
it can still pass: it did on 9 of 120 fresh seeds taken one at a time, and on
none of the 40 runs of three seeds.

## Results on the gate seeds

The exact bucket returns 1.00, 0.94 and 0.82 of the rain added over the
whole ladder, and all of the last rung on every seed. On the first seed its
soil is already full on the day of the storm, so every extra millimetre
runs off. The capped bucket returns 0.00, 0.12 and 0.11 over the whole
ladder and nothing on the last rung.

## Criteria

| Criterion | What it asserts |
| --- | --- |
| `monotone_response` | runoff does not fall along the ladder, no rung adds more runoff than rain, at least a tenth of the rain added runs off over the whole ladder and over its last rung, and no variant runs off more than fell plus the storage bound |
| `non_degenerate` | runoff varies with the weather |

## Baselines

- `must_pass: reference_bucket, flex_lumped, flex_topo, sacsma_snow17`
- `must_fail: reference_saturating` on `monotone_response`
