# Changed

## English

- `simcase`: **`element_values` is exported, and `solve_transient_heat3d` takes `interval_iteration`.** Studio's coupled thermo-elastic CAD runs now reach the temperature tables, the electric solve with a conductivity per tetrahedron (`solve_electric3d`'s `element_conductivity`) and the iterated transient heat solve only through simcase's exported API. Records are unchanged. [Steady 3D heat and the mesh-level wrappers](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- `simcase`: **`element_values`를 내보내고 `solve_transient_heat3d`가 `interval_iteration`을 받습니다.** Studio의 결합 열탄성 CAD 실행은 이제 온도 표, 사면체별 전도도를 쓰는 전기 풀이(`solve_electric3d`의 `element_conductivity`), 반복 과도 열 풀이에 simcase가 내보낸 API로만 닿습니다. 기록은 그대로입니다. [정상 3D 열과 메시 수준 래퍼](packages/simcase/thermal_steady3d.md).
