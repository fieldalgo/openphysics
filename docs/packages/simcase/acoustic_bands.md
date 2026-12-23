# Transmission loss and absorption per one-third octave band

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustic_bands.md)

[Documentation home](../../README.md)

A run of [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) or [`acoustics.pressure3d`](acoustics3d.md) gives one value per frequency; a data
sheet gives one per band. Give the frequencies as bands and the run gives both:

```json
"frequency": {"bands": {"from": "100 Hz", "to": "3150 Hz", "frequencies_per_band": 6}}
```

| Key of `frequency.bands` | Meaning |
|---|---|
| `from`, `to` | required: nominal midband frequencies, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000 Hz and so on in every decade |
| `frequencies_per_band` | required, 2 or more: equal steps in each band, the edges shared; at most 100 frequencies in all |
| `accept` | {code: reason} for `W-BAND-RESOLUTION` |

- The document needs `transmission` (2D) or `absorption` (2D and 3D): something to average. The summary gains `bands`, with one row per band, and the run prints them.
- A document with its own list of frequencies gets bands with `"bands": true` in `transmission` or `absorption`. A band that the list does not cover from edge to edge has no value but a reason.
- In Python, `simcase.band_average(frequency, coefficient, amplitude=None, transmission_loss=False)` averages any curve and
  `simcase.band_frequencies(100, 3150, 6)` gives the frequencies.

## What a band value is

The mean of the transmitted or absorbed share of the power between the band's edges, with the same power in every hertz; for the
transmission loss, −10 log₁₀ of that mean, not the mean of the decibels. With the same power in every octave a wall that follows the mass law comes out 0.04 dB lower.

The bands are the base-ten ones: G = 10^(3/10), midband frequencies 1000·G^(x/3) Hz, edges at G^(−1/6) and G^(1/6) of them.
**Edition**: IS 6964:2001, the public Indian adoption of IEC 61260:1995, clauses 3.2, 3.5 and 3.7. The text of the current IEC 61260-1:2014 was not seen.

**No Rw.** The weighted sound reduction index is defined for sound that arrives from all directions at a wall of building size. Here the sound arrives straight on in a duct, so a number formed
from these values would not be Rw. Its reference curve also comes from one paid standard, of which no independent source was found.

## How many frequencies

| Curve | Steps per band | Error of the band value |
|---|---|---|
| mass law | 2 / 4 / 8 | 0.029 / 0.007 / 0.002 dB |
| one resonance | a step half / once / twice its width | 0.03 / 0.4 / 1.9 dB at most |

So 4 for a smooth curve, and for a resonance a step no wider than itself.

## The warning, and what it misses

A resonance between two frequencies makes the band value wrong without a trace in the numbers. Halving the step does not always show it: a peak
midway between two frequencies is passed over by the coarse and by the fine set. So the run fits a rational function of frequency (the AAA algorithm) to
the complex wave amplitude, which carries the resonance in the values around it, and compares its band value with that of the solved frequencies.
`W-BAND-RESOLUTION` comes when they differ by more than 0.5 dB or 0.02, and says what the fit expects, where the resonance is, and how many frequencies would resolve it.
**The value given is always that of the solved frequencies.** "Not judged" is said with fewer than 8 frequencies, when no fit settles, or when the fitted wave is larger than the one that arrives, which no wave is. The run ends with how many bands were resolved, unresolved and not judged.

Checked against formulas:

| Case | Bands | Wrong by more than 0.02 | Warned of these | False warnings |
|---|---|---|---|---|
| one or two narrow resonances, 4 to 8 steps | 2160 | 401 | all | none |
| a chain of side tubes with wall losses, many narrow resonances, 4 steps | 960 | 604 | 387, and 202 not judged | 15, and 36 not judged |
| the same, 6 steps | 960 | 442 | 259, and 162 not judged | 10, and 44 not judged |
| the same, 8 steps | 960 | 284 | 160, and 103 not judged | 5, and 18 not judged |

- **With many narrow resonances the warning is not reliable, and at these steps the band values are often wrong.** 15, 21 and 21 of the wrong bands in the chain are called resolved. The case was set aside before it was run, and nothing was adjusted to it.
- An earlier case of three side tubes, run before the rule about waves that are too large, was registered as no miss above 1.5 times the threshold: not met, with 20 to 40 misses in 960 bands. The rule comes from that case; without it the chain has 43, 44 and 47 misses. Halving the step missed 97, 61 and 51 bands of the three tubes, and warned falsely in 235, 298 and 263.
- In two shipped documents, [`perforated_lined_duct`](../../../examples/simcase/perforated_lined_duct.json) and [`bonded_film_absorber`](../../../examples/simcase/bonded_film_absorber.json), 4 steps are enough in all 21 bands and no warning comes.
- A narrow *peak* of the transmission loss lets almost nothing through and moves the band value little; a very narrow one that a frequency happens to hit moves it by up to 0.6 dB at 4 steps, and then the warning comes.

**Where many modes lie in a band, solve again with more frequencies per band and compare**, warning or not.

## Checks

`tests/simcase/test_acoustic_bands.py`: the band edges to 1e-14; the mass law against its closed band mean; an airtight film in a duct within 0.02 dB of it in 16 bands; a plate before 2.5 mm of air, whose narrow
absorption 3 steps get wrong with a warning whose advice cures it; 180 positions of a resonance; a fit that is larger than the wave that arrives; the 3D kind. `tests/simcase/test_studio_acoustic_bands.py`: the [page](workspace.md#acoustics-with-boundary-layer-losses-on-the-2d-page), the run and the function give one number. No measurement was compared. macOS and Windows are not verified.
