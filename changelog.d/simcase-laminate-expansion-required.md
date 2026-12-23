# Fixed

## English

- simcase: **a laminate under a temperature load now refuses a ply without `linear_expansion_coefficient`.** `mechanics.plate2d` and `mechanics.shell3d` took 0 for the missing coefficient and said nothing, so the thermal stress of that ply was left out and a reserve factor could come out too high. The refusal is `E-PROPERTY-MISSING` at the material; write 0 for a ply that does not expand. Results of earlier versions are affected only where a ply material gave no coefficient. [Page](docs/packages/simcase/mechanics_shell.md).

## 한국어

- simcase: **온도 하중을 받는 적층판은 이제 `linear_expansion_coefficient`가 없는 층을 거절합니다.** `mechanics.plate2d`와 `mechanics.shell3d`는 빠진 계수를 말없이 0으로 보았고, 그 층의 열응력이 빠져 여유 계수가 너무 크게 나올 수 있었습니다. 재료 자리에서 `E-PROPERTY-MISSING`으로 거절합니다. 팽창하지 않는 층은 0을 적습니다. 앞선 버전의 결과는 계수를 주지 않은 층이 있을 때만 영향을 받습니다. [문서](packages/simcase/mechanics_shell.md).
