# Fixed

## English

- `simcase`: **`run --strict` stops at the warnings of `mechanics.crack3d`.** They were lines of the log only: with loads that close the crack the run said so and ended with 0. They are diagnostics now: `W-CRACK-FACES-OVERLAP`, `W-CRACK-TUBES`, `W-CRACK-END`, and `W-CRACK-GROWTH-SCALE` and `W-CRACK-LENGTHS` of a fatigue life. A reason under `accept` acknowledges them. The numbers are unchanged. [Warnings](docs/packages/simcase/mechanics_crack3d.md#results).

## 한국어

- `simcase`: **`run --strict`가 `mechanics.crack3d`의 경고에서 멈춥니다.** 지금까지는 로그의 글뿐이어서, 균열을 닫는 하중이면 그렇다고 적고도 0으로 끝났습니다. 이제 진단입니다: `W-CRACK-FACES-OVERLAP`, `W-CRACK-TUBES`, `W-CRACK-END`, 피로 수명의 `W-CRACK-GROWTH-SCALE`과 `W-CRACK-LENGTHS`. `accept`에 까닭을 적으면 확인한 것으로 봅니다. 값은 그대로입니다. [경고](packages/simcase/mechanics_crack3d.md#결과).
