# Changed

## English

- `simcase` Studio: **a project's model ids are given per entry, and each 3D component has its own state** (slice S1 of several 3D components). The ids of format F1 (`m1`, `m2`, …) were kept one per kind; they now come from `workspace-project-ids.mjs`, one per entry (`workspace`, `multiphysics`, `model3d:<slot>`), given in the same order as before. The 3D model's view and its saved-runs mark sit in a per-component slot. The UI still holds one 3D component, and project files are byte for byte as before: five saves (version 1, version 2 in either order, 3D only, opened and saved again) at a fixed save time are identical to main's. [Project files](docs/packages/simcase/workspace.md#project-files).

## 한국어

- `simcase` Studio: **프로젝트의 모델 id를 항목마다 주고, 3D 구성 요소마다 상태를 따로 둡니다**(여러 3D 구성 요소의 slice S1). F1 형식의 id(`m1`, `m2`, …)를 종류마다 하나씩 두던 것을 이제 `workspace-project-ids.mjs`가 항목마다(`workspace`, `multiphysics`, `model3d:<자리>`) 예전과 같은 순서로 줍니다. 3D 모델의 보기와 저장한 실행 표시는 구성 요소마다의 자리에 둡니다. UI는 여전히 3D 구성 요소 하나를 두고, 프로젝트 파일은 예전과 바이트까지 같습니다: 저장 시각을 고정한 저장 다섯 가지(버전 1, 어느 순서든 버전 2, 3D만, 열고 다시 저장)가 main과 같습니다. [프로젝트 파일](packages/simcase/workspace.md#프로젝트-파일).
