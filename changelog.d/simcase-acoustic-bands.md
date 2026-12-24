# Added

## English

- simcase: transmission loss and absorption per one-third octave band. `"frequency": {"bands": {"from": "100 Hz", "to": "3150 Hz", "frequencies_per_band": 6}}` in `acoustics.thermoviscous2d` and `acoustics.pressure3d` solves the frequencies and adds one value per band to the summary and the printed result. `W-BAND-RESOLUTION` warns where a resonance between the frequencies makes a band value wrong. It says "not judged" where it cannot tell, as with fewer than 3 frequencies per band; `--strict` ends with 3 for both. The documentation gives its rates. New functions: `band_average`, `band_frequencies`.

## 한국어

- simcase: 1/3 옥타브 대역마다 투과 손실과 흡음 값을 냅니다. `acoustics.thermoviscous2d`와 `acoustics.pressure3d`에서 `"frequency": {"bands": {"from": "100 Hz", "to": "3150 Hz", "frequencies_per_band": 6}}`를 쓰면 필요한 주파수를 풀고 요약과 출력에 대역마다 값을 하나씩 더합니다. 주파수 사이의 공진이 대역 값을 틀리게 만들면 `W-BAND-RESOLUTION`이 경고합니다. 대역마다 주파수가 3개보다 적을 때처럼 판단할 수 없으면 "not judged"라고 합니다. `--strict`는 두 경우 모두 3으로 끝납니다. 문서에 경고의 성적이 있습니다. 새 함수: `band_average`, `band_frequencies`.
