# Changed

## English

- `simcase`: **`record_factorizations` is exported.** It notes the sparse direct factorizations of the solves inside it, as galerkin's `factorizations.record_factorizations` does; Studio's CAD runs measure `measured.factors` through it instead of importing galerkin. `measured` is unchanged. [Steady 3D heat and the mesh-level wrappers](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- `simcase`: **`record_factorizations`를 내보냅니다.** galerkin의 `factorizations.record_factorizations`처럼 안에서 실행한 풀이의 희소 직접 분해를 기록하며, Studio의 CAD 실행은 galerkin을 가져오지 않고 이것으로 `measured.factors`를 잽니다. `measured`는 그대로입니다. [정상 3D 열과 메시 수준 래퍼](packages/simcase/thermal_steady3d.md).
