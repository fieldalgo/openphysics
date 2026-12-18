# Fixed

## English

- Docs: **simcase's overview and README say what Studio runs.** They said coupled runs and mechanics documents are not supported in Studio; Studio's 3D view runs `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d` and `mechanics.thermoelastic3d`, the workspace's multiphysics models couple steady heat to optical modes, and CAD documents carry heat, electric, Joule and structural studies and parameter sweeps. Only the 2D routes refuse cavity and mechanics documents. No behaviour changed. [simcase](docs/packages/simcase/overview.md#supported-documents).

## 한국어

- 문서: **simcase 개요와 README가 Studio가 실행하는 것을 말합니다.** Studio가 연성 실행과 기계해석 문서를 지원하지 않는다고 적혀 있었지만, Studio의 3D 보기는 `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d`, `mechanics.thermoelastic3d`를 실행하고, 작업 공간의 다중물리 모델은 정상 열전도를 광학 모드에 연결하며, CAD 문서는 열·전기·Joule·구조 study와 매개변수 sweep을 갖습니다. 공진기·기계해석 문서를 거절하는 것은 2D 경로뿐입니다. 동작은 바뀌지 않았습니다. [simcase](packages/simcase/overview.md#지원하는-문서).
