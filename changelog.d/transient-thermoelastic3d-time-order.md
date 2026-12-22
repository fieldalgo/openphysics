# Added

## English

- `simcase`: **the time order of the transient 3D thermal stress is measured on one mesh.** The registered slope against the closed form stays not met (0.26), because the spatial error hides the time error. Runs with dt and dt/2 on the same mesh, registered before they were compared, give orders 0.91 and 0.95 for the stress and for the temperature. [Transient thermoelasticity](docs/packages/simcase/mechanics_transient_thermoelastic3d.md#validation).

## 한국어

- `simcase`: **3D 과도 열응력의 시간 차수를 한 메시에서 쟀습니다.** 닫힌 식에 대해 등록한 기울기는 공간 오차가 시간 오차를 가려 미충족(0.26) 그대로입니다. 같은 메시에서 dt와 dt/2의 실행을 비교하면(비교 전 등록) 응력과 온도 모두 차수가 0.91과 0.95입니다. [과도 열탄성](packages/simcase/mechanics_transient_thermoelastic3d.md#검증).
