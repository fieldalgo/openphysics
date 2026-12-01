# Changed

## English

- Studio: the two tests the 3D page uses to light and pick faces only on a view of the current geometry are pure functions with node tests: `meshIsCurrent` (the current document's check meshes the kept mesh's key) and `runIsCurrent` (the shown run's geometry equals the model's, compared canonically). Behaviour is unchanged. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio: 3D 페이지가 현재 형상의 보기에서만 면을 밝히고 고르게 하는 두 검사는 node 테스트가 있는 순수 함수입니다: `meshIsCurrent`(현재 문서의 검사가 보관한 메시의 키로 메시함)와 `runIsCurrent`(보이는 실행의 형상이 모델의 것과 정규화해 같음). 동작은 같습니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
