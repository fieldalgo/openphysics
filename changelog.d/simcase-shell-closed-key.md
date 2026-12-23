# Added

## English

- `simcase`: **a closed cylinder or sphere no longer needs π to twelve digits.** With `"closed": true` on the `surface`, `ymin` and `ymax` may be rounded (each within 1 % of πR, so ±3.14 for R = 1 m) and are taken as exact, and the seam is joined. It works in `mechanics.shell3d`, `mechanics.shell_modes3d` and `mechanics.shell_buckling3d`. Other documents give the same results as before. [Plates and shells](docs/packages/simcase/mechanics_shell.md).

## 한국어

- `simcase`: **닫힌 원통이나 구면에 π를 열두 자리까지 적지 않아도 됩니다.** `surface`에 `"closed": true`를 주면 `ymin`과 `ymax`를 어림으로 적을 수 있고(끝마다 πR의 1 % 안, R = 1 m이면 ±3.14), 정확한 값으로 보아 이음매를 붙입니다. `mechanics.shell3d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`에서 됩니다. 다른 문서의 결과는 그대로입니다. [판과 쉘](packages/simcase/mechanics_shell.md).
