# Added

## English

- `simcase`: **`em.electrostatics3d` says when its mesh is too coarse**, `W-FIELD-RESOLUTION`, with an element size to use. Of 100 random documents 57 had a charge, a capacitance or an energy more than 5 % off without a word; all of them are now warned about. On flat electrodes the estimate is about half of the true error, and errors of up to 3.5 % went untold. After an iterative solve without a capacitance matrix, `W-CHARGE-NOT-JUDGED` names the conductors that were not judged. The summary has `estimated_mesh_error` and `estimated_mesh_error_of`; the results themselves do not change. [3D electrostatics documents](docs/packages/simcase/em_electrostatics3d.md).

## 한국어

- `simcase`: **`em.electrostatics3d`가 메시가 너무 거칠면 알립니다**(`W-FIELD-RESOLUTION`). 쓸 요소 크기도 적습니다. 무작위 문서 100개 가운데 57개가 전하, 정전 용량, 에너지 가운데 하나를 말없이 5 %보다 많이 틀리게 냈고, 이제 모두 알립니다. 납작한 전극에서는 어림이 실제 오차의 절반쯤이라 3.5 %까지 틀린 것을 알리지 못했습니다. 용량 행렬 없이 반복으로 풀면, 판단하지 않은 도체의 이름을 `W-CHARGE-NOT-JUDGED`로 알립니다. 요약에 `estimated_mesh_error`와 `estimated_mesh_error_of`가 생겼고, 결과 자체는 바뀌지 않습니다. [3D 정전기 문서](packages/simcase/em_electrostatics3d.md).
