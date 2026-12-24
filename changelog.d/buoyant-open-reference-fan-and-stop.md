# Fixed

## English

- `simcase`: **The open-channel reference warning keeps a document's own pressure and is named when a solve stops.** In `thermal.buoyant2d` and `thermal.transient_buoyant2d`, `W-OPEN-REFERENCE` now states the missing hydrostatic column rho beta (T_ref - T_in) |g| dh by itself, with the document's own traction difference beside it, and writes the traction fix as the given traction plus the column, so a fan pressure in the document is kept; a document whose tractions already hold the column and a fan can accept the warning, and must not add the column again. Where a wrong `reference_temperature` stops the solve before the warning (`E-CONTINUATION-STOPPED`, `E-STEP-STOPPED`), the refusal names `reference_temperature` first, with the column. Openings that are not flat across gravity are warned even when their tractions hold the column. [Open channels](docs/packages/simcase/buoyant_flow.md#diagnostics-and-errors).

## 한국어

- `simcase`: **열린 통로의 기준 온도 경고가 문서 자신의 압력을 지키고, 풀이가 멈출 때도 이름을 댑니다.** `thermal.buoyant2d`와 `thermal.transient_buoyant2d`의 `W-OPEN-REFERENCE`는 이제 빠진 정수압 기둥 rho beta (T_ref - T_in) |g| dh를 따로 적고 그 옆에 문서 자신의 견인력 차이를 적으며, 견인력 고침을 주어진 견인력에 기둥을 더한 값으로 적으므로 문서의 팬 압력이 지켜집니다. 견인력이 이미 기둥과 팬을 담은 문서는 경고를 받아들일 수 있고, 기둥을 다시 더하면 안 됩니다. 잘못된 `reference_temperature`가 경고 전에 풀이를 멈추면(`E-CONTINUATION-STOPPED`, `E-STEP-STOPPED`) 거절이 `reference_temperature`를 먼저, 기둥과 함께 댑니다. 중력에 대해 평평하지 않은 열림은 견인력이 기둥을 담아도 경고합니다. [열린 통로](packages/simcase/buoyant_flow.md#진단과-오류).
