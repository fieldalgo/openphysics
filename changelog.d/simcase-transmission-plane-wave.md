# Fixed

## English

- `simcase`: **`acoustics.thermoviscous2d` says when a transmission loss does not stand on plane waves.** Above the first cut-on of the duct at `transmission.from` or `to` the loss changed with the length of the duct and the kind of drive, in silence: 21.6, 2.4 or 1.3 dB for 5.9 dB in a duct of 100 mm that narrows to 50 mm, at 1800 Hz. `W-TRANSMISSION-END` now reports it, also just below the cut-on where another shape of sound still reaches the end, and for band averages. No value changes. [Rule](docs/packages/simcase/acoustics_thermoviscous2d.md#results).

## 한국어

- `simcase`: **`acoustics.thermoviscous2d`가 투과 손실의 바탕인 평면파 가정이 깨지면 알립니다.** `transmission.from`이나 `to` 쪽 덕트의 첫 차단 주파수 위에서는 손실이 덕트의 길이와 구동에 따라 말없이 달라졌습니다. 100 mm에서 50 mm로 좁아지는 덕트는 1800 Hz에서 5.9 dB인데 21.6, 2.4, 1.3 dB가 나왔습니다. 이제 `W-TRANSMISSION-END`가 이를 알리며, 차단 주파수 바로 아래에서 다른 모양의 소리가 아직 끝에 닿을 때와 대역 평균에도 알립니다. 값은 바뀌지 않습니다. [규칙](packages/simcase/acoustics_thermoviscous2d.md#결과).
