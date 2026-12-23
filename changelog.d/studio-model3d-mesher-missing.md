# Fixed

## English

- Studio: **a 3D model says before Run that meshloom is missing**, in the engine's own words. Every route but extrude meshes through meshloom, which is no simcase dependency; the check's `mesh` now carries the refusal that `run` and `simcase validate` give (`E-CONTRACT`, with the plain box's advice), and Messages adds "Restart Studio once it is installed." The view stays, on the via card too. A lone `layers` feature (the extrude route) runs without meshloom and passes. A meshloom without its compiled kernel is said in Studio's words. The check asks `simcase.need_meshloom`, now a public name. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: **3D 모델이 Run 전에 meshloom이 없다고 엔진의 말로 알립니다.** extrude를 뺀 모든 경로는 simcase의 의존성이 아닌 meshloom을 거쳐 메시합니다. 이제 검사의 `mesh`가 `run`과 `simcase validate`가 주는 거부(`E-CONTRACT`, 평범한 상자의 조언 포함)를 담고, 메시지가 «설치한 뒤 Studio를 다시 시작하세요.»를 덧붙입니다. 보기는 비아 카드에서도 그대로입니다. `layers` 특징 하나(extrude 경로)는 meshloom 없이 실행되고 검사를 통과합니다. 컴파일된 커널이 없는 meshloom은 Studio의 말로 알립니다. 검사는 이제 공개 이름인 `simcase.need_meshloom`에 묻습니다. [작업 공간](packages/simcase/workspace.md).
