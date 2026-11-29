# Added

## English

- `simcase` Studio: **steady Joule heating in the 3D model (J1).** **Add Electric currents** turns a steady heat model into one `joule.steady3d` document. It has electrical conductivity per material, fixed potentials and grounds (0 V) on outer faces, and the Multiphysics coupling J·E per tetrahedron. `POST /api/model3d/run` solves it on a server thread (`run_kinds` gains the row), and a heat run and a Joule run of one geometry share the kept mesh. Refusals use the draft's words: a reader refusal marks its tree row from the check, and a mesh-time refusal marks its rows after the run. The record `joule-steady3d-run-v1` keeps the engine's balance values (currents per terminal, ΔV, R, Joule and supplied power), the steady heat values, and V and |J| on the surface. `surface`, `cut` and the exports take `field=`, the probe answers T, V and J, and Results has a Quantity selector. Compare lists every run, takes pairs of one kind and says why otherwise. Checks JH1 to JH6, PX1, PX6 and PX7 are in the docs. [3D view, electric currents](docs/packages/simcase/studio_3d.md#electric-currents-steady-joule-heating).

## 한국어

- `simcase` Studio: **3D 모델의 정상 줄 가열(J1).** **Add Electric currents**는 정상 열 모델을 `joule.steady3d` 문서 하나로 바꿉니다. 재료마다 전기 전도도, 바깥 면의 고정 전위와 접지(0 V), 사면체마다 J·E인 Multiphysics 결합을 가집니다. `POST /api/model3d/run`이 서버 스레드에서 풀며(`run_kinds`에 행이 늘어남), 한 기하의 열 실행과 줄 실행은 보관 메시를 같이 씁니다. 거부는 초안 문구를 씁니다: 읽기의 거부는 확인에서, 메시 때의 거부는 실행 뒤에 트리 행을 표시합니다. 기록 `joule-steady3d-run-v1`은 엔진의 balance 값(단자별 전류, ΔV, R, 줄 전력과 공급 전력), 정상 열 값, 겉면의 V와 |J|를 보관합니다. `surface`, `cut`, 내보내기는 `field=`를 받고, 탐침은 T, V, J를 응답하며, 결과에는 Quantity 선택이 있습니다. Compare는 모든 실행을 내놓고, 같은 종류의 짝을 받으며, 아니면 그 까닭을 말합니다. 확인 JH1~JH6, PX1, PX6, PX7은 문서에 있습니다. [3D 보기, 전류](packages/simcase/studio_3d.md#전류정상-줄-가열).
