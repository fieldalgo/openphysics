# Fixed

## English

- `simcase`: **`thermal.conjugate2d` and `thermal.conjugate3d` no longer warn `W-BACKFLOW-TEMPERATURE` for an inlet whose temperature is given under a selection.** The fluid's side tag (`left`) and a selection of the same edges with the prescribed temperature (`inlet`) were judged as two boundaries, and the side was reported as an inflow without a temperature. A boundary whose edges or faces are all held by prescribed temperatures is now not reported. [Conjugate heat transfer](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`가 선택 아래 온도를 준 입구에 `W-BACKFLOW-TEMPERATURE`를 더는 내지 않습니다.** 유체의 변 태그(`left`)와, 같은 변에 온도를 지정한 선택(`inlet`)을 서로 다른 경계로 보고, 변을 온도 없는 유입으로 알렸습니다. 이제 모든 변이나 면이 지정 온도로 잡힌 경계는 알리지 않습니다. [공액 열전달](packages/simcase/conjugate_heat.md).
