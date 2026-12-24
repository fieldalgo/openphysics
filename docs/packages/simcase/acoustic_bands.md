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

So 4 for a smooth curve, and for a resonance a step no wider than itself. With 2 the value of a smooth curve is good, but nothing vouches for it: every band is then "not judged".

## The warning, and what it misses

A resonance between two frequencies makes the band value wrong without a trace in the numbers. Halving the step does not always show it: a peak
midway between two frequencies is passed over by the coarse and by the fine set. So the run fits a rational function of frequency (the AAA algorithm) to
the complex wave amplitude, which carries the resonance in the values around it, and compares its band value with that of the solved frequencies.
**The value given is always that of the solved frequencies.** Each band is one of three:

| | Meaning |
|---|---|
| resolved | the fit agrees within 0.5 dB or 0.02, and it can be trusted |
| unresolved | the fit differs by more. The message says what it expects, where the resonance is and how many frequencies would resolve it; where the fit cannot be trusted it gives no value, only that |
| not judged | nothing to go by: fewer than 8 frequencies, fewer than 3 per band, no fit settles, or the fit cannot be trusted |

A fit can go through every solved frequency and still be wrong between them. It is not trusted when it
- is larger than the wave that arrives, which no wave is;
- has more than 0.4 terms per frequency;
- **does not predict what it was not shown**: every fifth frequency is left out in turn, and the fit of the others must give it within 1e-3.

"Unresolved" and "not judged" both give `W-BAND-RESOLUTION`, and `--strict` ends with 3 for either. The run ends with how many bands were which. After solving again with the number a message advises, read the warning again: it can come once more.

Checked against formulas. "Wrong" is off by more than 0.5 dB or 0.02. The first set served to choose the fit's settings. The next four were put aside until the rules stood, and nothing was changed by them; the last had been run with earlier rules:

| Case, frequencies per band | Bands | Wrong | Wrong and called resolved | Right but not judged | False warnings |
|---|---|---|---|---|---|
| one or two narrow resonances, 4 / 6 / 8 | 720 each | 167 / 145 / 89 | 0 | 0 | 0 |
| three light films in a duct, 3 / 4 / 6 / 8 | 1920 each | 809 / 726 / 650 / 597 | 0 | 1 / 1 / 0 / 0 | 0 |
| three heavier films, longer gaps, 3 / 4 / 6 / 8 | 1920 each | 1231 / 1146 / 1059 / 1002 | 0 | 148 / 1 / 0 / 1 | 2 / 2 / 1 / 0 |
| a duct with side tubes and a film, 3 / 4 / 6 / 8 | 960 each | 224 / 177 / 88 / 42 | 0 | 498 / 337 / 165 / 118 | 25 / 25 / 16 / 15 |
| chains of side tubes, wall losses, 3 / 4 / 6 / 8 | 960 each | 632 / 577 / 437 / 324 | 0 | 255 / 250 / 182 / 90 | 14 / 19 / 10 / 3 |
| one chain in 60 sizes, 4 / 6 / 8 | 960 each | 604 / 442 / 284 | 0 | 341 / 213 / 82 | 15 / 10 / 5 |

- **At these steps the band values themselves are often wrong when many narrow resonances lie in a band**, by tens of decibels for heavy films. The table counts how often the run fails to say so.
- None of the wrong bands was called resolved. That is no proof: a resonance too narrow to leave a trace of 1e-9 at the solved frequencies cannot be seen by any of these rules.
- Without the last rule, up to 23 wrong bands in one of these sets were called resolved, the worst 49 dB off. Without the rules on terms and on 3 per band, two ducts with three films at 2 per band had bands 57 and 21 dB off and called resolved; an independent review found them.
- An earlier case of three side tubes, run before the rules on trust, was registered as no miss above 1.5 times the threshold and no warning below half of it: not met, with 20 to 40 misses in 960 bands. Run again with the rules it has no miss, but 4 warnings below half the threshold at 4 steps, so it stays not met. Halving the step instead of fitting missed 97, 61 and 51 bands of it.
- That the last rule costs under 12 % of the bands rightly called resolved was expected for every set: not met for the duct with side tubes and a film, where it is 13 to 17 %. They are "not judged" instead.
- The price: with many modes, or with a dozen frequencies in all, much is "not judged" that is right.
- In two shipped documents, [`perforated_lined_duct`](../../../examples/simcase/perforated_lined_duct.json) and [`bonded_film_absorber`](../../../examples/simcase/bonded_film_absorber.json), 4 steps are enough in all 21 bands and no warning comes.
- A narrow *peak* of the transmission loss lets almost nothing through and moves the band value little; a very narrow one that a frequency happens to hit moves it by up to 0.6 dB at 4 steps, and then the warning comes.

**Where many modes lie in a band, solve again with more frequencies per band and compare**, warning or not.

## Checks

`tests/simcase/test_acoustic_bands.py`: the band edges to 1e-14; the mass law against its closed band mean; an airtight film in a duct within 0.02 dB of it in 16 bands; a plate before 2.5 mm of air, whose narrow
absorption 3 steps get wrong with a warning whose advice cures it; 180 positions of a resonance; a fit that is larger than the wave that arrives, one with too many terms, one that predicts nothing; the review's ducts; the 3D kind. No Studio screen. No measurement was compared. macOS and Windows are not verified.
