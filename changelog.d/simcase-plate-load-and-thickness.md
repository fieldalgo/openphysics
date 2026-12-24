# Added

## English

- `simcase` `mechanics.plate2d`: **the report gives the total load of a pressure** in N and kg, and the length of each pair of sides. A pressure kept while the plate grew, and `bottom` read as the underside, gave no sign before. [A shelf](docs/packages/simcase/mechanics_shell.md#a-shelf-the-supports-decide-the-answer).
- `simcase` `mechanics.plate2d`: **the new warning `W-PLATE-THICK`** comes when a plate is thicker than half the length between its held sides, mostly a thickness or a rectangle in the wrong unit. Such a plate gave a tiny deflection without a word. Results do not change.
- `physmat`, `simcase`: `N/m^2`, `kN/m^2` and `N/mm^2` are still not accepted, but the refusal now gives the value in Pa. A plate's `pinned`, `fixed` or `free` side is answered with the word to write.
- docs: a plate with a soft core needs its own `shear_correction_factor`: with the default its deflection comes out several times too small, without a warning. The page gives the formula. [A sandwich panel](docs/packages/simcase/mechanics_shell.md#a-sandwich-panel-give-the-shear-factor).

## 한국어

- `simcase` `mechanics.plate2d`: **압력의 전체 하중을 N과 kg으로 찍고**, 두 쌍의 변 길이도 찍습니다. 전에는 판을 키우고 압력을 그대로 둔 것이나 `bottom`을 밑면으로 읽은 것이 드러나지 않았습니다. [선반](packages/simcase/mechanics_shell.md#선반-받침이-답을-정합니다).
- `simcase` `mechanics.plate2d`: **새 경고 `W-PLATE-THICK`**은 판이 잡은 변 사이 길이의 절반보다 두꺼울 때 나며, 대개 두께나 직사각형의 단위를 잘못 적은 것입니다. 전에는 아주 작은 처짐이 말없이 나왔습니다. 결과는 바뀌지 않습니다.
- `physmat`, `simcase`: `N/m^2`, `kN/m^2`, `N/mm^2`는 여전히 받지 않지만, 거부하는 글이 Pa로 바꾼 값을 알려 줍니다. 판의 변에 `pinned`, `fixed`, `free`를 적으면 무엇이라고 쓸지 알려 줍니다.
- 문서: 무른 심이 있는 판에는 `shear_correction_factor`를 따로 주어야 합니다. 기본값으로는 처짐이 몇 배 작게, 경고 없이 나옵니다. 식은 [샌드위치판](packages/simcase/mechanics_shell.md#샌드위치판-전단-계수를-직접-주십시오)에 있습니다.
