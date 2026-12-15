# Changed

## English

- tests: **on macOS and Windows, the tests pinned to a Linux Gmsh mesh solve on that registered mesh.** The nonlinear toroid core and magnet sphere cross-checks, the hx-pcg wire and S1 solenoid gates and the stranded-coil registered meshes read the registered meshes from `tests/galerkin/platform_values/` there (each asserted to hash to the pinned SHA-256), so they exercise the solver on the Linux mesh, not that platform's Gmsh path, whose counts are recorded, not asserted. Linux keeps every pin and also checks the stored files; no threshold changes. [Development, tests pinned by a Linux hash](docs/development.md#tests-pinned-by-a-linux-hash).

## 한국어

- tests: **macOS와 Windows에서 Linux Gmsh 메시로 고정한 시험은 그 등록 메시에서 풉니다.** 비선형 토로이드 코어·자석 구 교차 검증, hx-pcg 와이어·S1 솔레노이드 관문, 묶음 코일 등록 메시 시험은 그 플랫폼에서 등록 메시를 `tests/galerkin/platform_values/`에서 읽습니다(각각 고정한 SHA-256으로 해시되는지 단언). 그래서 그 플랫폼의 Gmsh 경로가 아니라 Linux 메시로 계산기를 시험하며, 그 플랫폼 메시의 수는 기록만 하고 단언하지 않습니다. Linux는 고정을 모두 유지하고 저장 파일도 확인합니다. 문턱은 바뀌지 않습니다. [개발, Linux 해시로 고정한 시험](development.md#linux-해시로-고정한-시험).
