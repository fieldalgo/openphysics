# Added

## English

- `simcase`: **CAD stage 4 acceptance cases on curved geometry now run.** The corpus runner checks curved meshes against the chord bounds of the worker's reported sag and the direction of inscribed sampling, steady heat on curved bodies against closed forms and their convergence order (with an error integral exact to degree 5), and the stored independent reference of the plate with an off-centre hole. Twelve more cases are wired (a plate with a hole, a cylinder, a ring and two concentric rings, radial conduction through a cylindrical wall, two bonded walls and a convective outer face, a disc with a source and its convergence, a condition-only change on a ring, an unresolved hole condition, and the reference case); every run on curved geometry logs its smallest sliver ratio. The curved cases with an open finding stay registered. [CAD analysis meshes and steady heat acceptance](docs/packages/simcase/cad_analysis_acceptance.md).

## 한국어

- `simcase`: **곡면 기하의 CAD 4단계 수용 사례를 이제 실행합니다.** 모음 실행기는 곡면 메시를 작업기가 알린 처짐의 현 한도와 내접 표본의 방향으로, 곡면 바디의 정상 열해석을 닫힌 형식과 수렴 차수(5차까지 정확한 오차 적분)로, 편심 구멍 판을 저장된 독립 참조값으로 확인합니다. 열두 사례를 더 연결했습니다(구멍 판, 원기둥, 고리와 동심 고리, 원통 벽의 반경 방향 전도, 접합한 두 벽과 대류 바깥면, 열원이 있는 원판과 그 수렴, 고리의 조건만 바꾼 실행, 풀리지 않은 구멍 조건, 참조 사례). 곡면 기하의 모든 실행은 가장 작은 sliver 비율을 기록합니다. 발견이 열려 있는 곡면 사례는 등록 상태로 남습니다. [CAD 해석용 메시와 정상 열해석 수용 기준](packages/simcase/cad_analysis_acceptance.md).
