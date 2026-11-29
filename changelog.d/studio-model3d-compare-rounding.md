# Fixed

## English

- `simcase`: **Studio 3D Compare no longer shows rounding as a change (experimental).**
  - In the values table, a B − A within rounding (|B − A| ≤ 1e-12 × max(|A|, |B|)) reads *0* in the row's unit, for Tmax, Tmin, the heat rates and the total source. Two 4 W sources summed over different meshes read *4 W | 4 W | 0 W*, not *−8.88178e-16 W*.
  - The balance residual and the mesh counts are unchanged.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D Compare가 반올림을 변화로 보이지 않습니다(실험적).**
  - 값 표에서 반올림 안의 B − A(|B − A| ≤ 1e-12 × max(|A|, |B|))는 Tmax, Tmin, 열률, 전체 열원에서 행의 단위로 *0*으로 읽힙니다. 서로 다른 메시에서 합한 4 W 열원 둘은 *−8.88178e-16 W*가 아니라 *4 W | 4 W | 0 W*로 읽힙니다.
  - 수지 잔차와 메시 개수는 그대로입니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
