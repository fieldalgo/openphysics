# Changed

## English

- `simcase`: **a coupled thermo-elastic CAD run without a table of Young's modulus builds and factors its elastic operator once.** `simcase.LinearElastic3D` solves one elastic problem at several temperatures with galerkin's `ThermoelasticOperator3D`, each solve equal to `solve_linear_elastic3d` byte for byte; Studio's structure at every iterate and saved time uses it. Records and coupling iteration counts are unchanged; measured on a steel plate at h 0.6 mm the run took 13.3 s instead of 104.5 s and its resident peak was 440 MB instead of 582 MB. [Steady 3D heat and the mesh-level wrappers](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- `simcase`: **영률 표가 없는 결합 열탄성 CAD 실행은 탄성 연산자를 한 번만 만들고 분해합니다.** `simcase.LinearElastic3D`는 galerkin의 `ThermoelasticOperator3D`로 탄성 문제 하나를 여러 온도에서 풀며, 풀이마다 `solve_linear_elastic3d`와 바이트까지 같습니다. Studio는 반복과 저장 시각마다의 구조 풀이에 이것을 씁니다. 기록과 결합 반복 횟수는 그대로이며, h 0.6 mm 강철 판에서 실행 시간은 104.5 s에서 13.3 s로, 최대 상주 메모리는 582 MB에서 440 MB로 줄었습니다. [정상 3D 열과 메시 수준 래퍼](packages/simcase/thermal_steady3d.md).
