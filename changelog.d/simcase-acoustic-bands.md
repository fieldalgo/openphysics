# Added

## English

- simcase, Studio: transmission loss and absorption per one-third octave band. `"frequency": {"bands": {"from": "100 Hz", "to": "3150 Hz", "frequencies_per_band": 6}}` in `acoustics.thermoviscous2d` and `acoustics.pressure3d` solves the frequencies and adds one value per band to the summary, the printed result and the 2D page. `W-BAND-RESOLUTION` warns where a resonance between the frequencies makes a band value wrong. It says "not judged" where it cannot tell. It is not reliable where many narrow resonances lie in a band; the documentation gives the rates. New functions: `band_average`, `band_frequencies`.

## 한국어

- simcase, Studio: 1/3 옥타브 대역마다 투과 손실과 흡음 값을 냅니다. `acoustics.thermoviscous2d`와 `acoustics.pressure3d`에서 `"frequency": {"bands": {"from": "100 Hz", "to": "3150 Hz", "frequencies_per_band": 6}}`를 쓰면 필요한 주파수를 풀고 요약, 출력, 2D 화면에 대역마다 값을 하나씩 더합니다. 주파수 사이의 공진이 대역 값을 틀리게 만들면 `W-BAND-RESOLUTION`이 경고합니다. 판단할 수 없으면 "not judged"라고 합니다. 한 대역에 좁은 공진이 많으면 이 경고를 믿을 수 없으며, 문서에 그 비율이 있습니다. 새 함수: `band_average`, `band_frequencies`.
