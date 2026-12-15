# Added

## English

- `simcase`: **`mechanics.transient_thermoelastic3d`, transient heat on a 3D component and then quasi-static thermal stress at every study time.** It takes the keys of `thermal.transient3d` (whose temperatures it reproduces to the bit) plus the supports and material constants of `mechanics.thermoelastic3d`, and factors the elastic system once for the whole run. Results hold displacement, strain, stress, von Mises stress and reactions per time, with per-support forces and the peak stress in the summary. Checked before implementation against a series closed form of a heated, laterally constrained bar (errors at most 3.6e-2 in stress, with the truncation bounded by 4.0e-7), the steady kind after 50 diffusion times (5e-13) and scikit-fem with its own backward Euler on the same meshes; registered gates not met are listed with their numbers. [3D transient thermal stress](docs/packages/simcase/mechanics_transient_thermoelastic3d.md).

## 한국어

- `simcase`: **`mechanics.transient_thermoelastic3d`가 3D 구성 요소의 과도 열을 풀고 연구 시각마다 준정적 열응력을 풉니다.** `thermal.transient3d`의 키(그 온도를 비트 단위로 재현)에 `mechanics.thermoelastic3d`의 지지와 재료 상수를 더해 받고, 탄성계는 실행 전체에서 한 번 분해합니다. 결과에는 시각마다 변위, 변형률, 응력, von Mises 응력, 반력이 있고, 요약에는 지지별 힘과 최대 응력이 있습니다. 구현 전에 정한 기준으로, 가열되고 가로로 구속된 막대의 급수 닫힌 해(응력 오차 3.6e-2 이하, 절단 오차 4.0e-7 이하), 확산 시간 50배 뒤의 정상 종류(5e-13), 같은 메시에서 자체 후방 Euler를 쓴 scikit-fem과 비교했습니다. 충족하지 못한 등록 기준은 숫자와 함께 적었습니다. [3D 과도 열응력](packages/simcase/mechanics_transient_thermoelastic3d.md).
